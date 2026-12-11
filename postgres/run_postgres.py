"""Run the patient-journeys pipeline on PostgreSQL and map the result to OMOP CDM tables.

Steps: link patients -> load the EHR and claims extracts -> build exposures and person facts in SQL ->
derive lines of therapy (same Python algorithm as the DuckDB version) -> endpoints in SQL -> OMOP tables ->
check every endpoint and line against the DuckDB pipeline.

Connection settings come from the standard PostgreSQL environment variables (defaults in brackets):
    PGHOST [localhost]  PGPORT [5432]  PGUSER [postgres]  PGPASSWORD  PGDATABASE [oncology_journeys]

Run from the project root, after python src/generate_journeys.py and python src/run_pipeline.py:
    createdb oncology_journeys
    python postgres/run_postgres.py
"""
import io
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg

ROOT = Path(__file__).resolve().parents[1]
SQL = ROOT / "postgres"
TABLES = ROOT / "outputs/tables"
sys.path.insert(0, str(ROOT / "src"))
import link_patients  # noqa: E402
from run_pipeline import derive_lines  # noqa: E402

LOADS = [  # (table, file)
    ("ehr.patients", "data/synthetic/ehr/patients.csv"),
    ("ehr.diagnoses", "data/synthetic/ehr/diagnoses.csv"),
    ("ehr.medication_administrations", "data/synthetic/ehr/medication_administrations.csv"),
    ("ehr.medication_orders", "data/synthetic/ehr/medication_orders.csv"),
    ("ehr.disease_assessments", "data/synthetic/ehr/disease_assessments.csv"),
    ("ehr.deaths", "data/synthetic/ehr/deaths.csv"),
    ("claims.members", "data/synthetic/claims/members.csv"),
    ("claims.pharmacy_claims", "data/synthetic/claims/pharmacy_claims.csv"),
    ("claims.medical_claims", "data/synthetic/claims/medical_claims.csv"),
    ("ref.regimens", "data/reference/regimens.csv"),
    ("ref.icd10_codes", "data/reference/icd10_codes.csv"),
    ("linkage.person_crosswalk", "data/derived/person_crosswalk.csv"),
]


def connect():
    return psycopg.connect(host=os.environ.get("PGHOST", "localhost"), port=os.environ.get("PGPORT", "5432"),
                           user=os.environ.get("PGUSER", "postgres"), password=os.environ.get("PGPASSWORD"),
                           dbname=os.environ.get("PGDATABASE", "oncology_journeys"), autocommit=True)


def run_sql(con, name):
    con.execute((SQL / name).read_text())
    print(f"  ran {name}")


def copy_csv(con, table, text):
    with con.cursor().copy(f"COPY {table} FROM STDIN WITH (FORMAT csv, HEADER true)") as cp:
        cp.write(text)


def query(con, sql):
    cur = con.execute(sql)
    return pd.DataFrame(cur.fetchall(), columns=[c.name for c in cur.description])


def compare(pg, duck, keys, label):
    """Count rows and cell values that differ between the PostgreSQL and DuckDB results."""
    m = pg.merge(duck, on=keys, how="outer", suffixes=("_pg", "_duck"), indicator=True)
    only = int((m._merge != "both").sum())
    both = m[m._merge == "both"]
    diffs = 0
    for c in [c for c in pg.columns if c not in keys]:
        a, b = both[f"{c}_pg"], both[f"{c}_duck"]
        if pd.api.types.is_numeric_dtype(b):
            diffs += int((~np.isclose(a.astype(float), b.astype(float), rtol=0, atol=1e-6, equal_nan=True)).sum())
        else:
            diffs += int((a.astype(str) != b.astype(str)).sum())
    return dict(check=label, rows_postgres=len(pg), rows_duckdb=len(duck), rows_in_only_one=only, values_differing=diffs)


def main():
    link_patients.main()
    with connect() as con:
        print(f"Connected to {con.info.dbname} on {con.info.host}:{con.info.port}")
        run_sql(con, "01_schema.sql")
        for table, path in LOADS:
            copy_csv(con, table, (ROOT / path).read_text())
        counts = {t: con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t, _ in LOADS}
        print("  loaded " + ", ".join(f"{t} {n:,}" for t, n in counts.items()))
        run_sql(con, "02_exposures.sql")

        exp = query(con, "SELECT * FROM analytics.exposures")
        exp["exposure_date"] = pd.to_datetime(exp.exposure_date)
        enroll = query(con, "SELECT * FROM analytics.enrollment")
        for c in ["enrollment_start", "enrollment_end"]:
            enroll[c] = pd.to_datetime(enroll[c])
        lines = derive_lines(exp, enroll)
        buf = io.StringIO()
        lines[["person_key", "line", "regimen", "start_date", "end_date", "drugs"]].to_csv(buf, index=False)
        copy_csv(con, "analytics.lines", buf.getvalue())
        print(f"  derived {len(lines):,} lines of therapy and loaded analytics.lines")
        run_sql(con, "03_endpoints.sql")
        run_sql(con, "04_omop.sql")

        # ---------- Check against the DuckDB pipeline ----------
        ep_pg = query(con, "SELECT * FROM analytics.endpoints")
        for c in ep_pg.columns:
            if c.endswith("_months"):
                ep_pg[c] = ep_pg[c].astype(float)
        ep_pg["index_date"] = ep_pg.index_date.astype(str)
        ep_duck = pd.read_csv(TABLES / "endpoints.csv", dtype={"index_date": str})
        ln_pg = query(con, "SELECT person_key, line, regimen, start_date::text, end_date::text, drugs FROM analytics.lines")
        ln_duck = pd.read_csv(TABLES / "derived_lines_of_therapy.csv", dtype={"start_date": str, "end_date": str})
        checks = pd.DataFrame([compare(ln_pg, ln_duck, ["person_key", "line"], "Lines of therapy"),
                               compare(ep_pg, ep_duck, ["person_key"], "Endpoints (OS, rwPFS, TTNT, duration)")])
        checks.to_csv(TABLES / "postgres_vs_duckdb_check.csv", index=False)

        omop_tables = ["person", "observation_period", "condition_occurrence", "measurement", "drug_exposure", "death",
                       "episode", "episode_event"]
        omop = pd.DataFrame([dict(omop_table=t, rows=con.execute(f"SELECT COUNT(*) FROM omop.{t}").fetchone()[0])
                             for t in omop_tables])
        omop_checks = {
            "drug exposures outside the person's observation period": """
                SELECT COUNT(*) FROM omop.drug_exposure d JOIN omop.observation_period o USING (person_id)
                WHERE d.drug_exposure_start_date < o.observation_period_start_date
                   OR d.drug_exposure_start_date > o.observation_period_end_date""",
            "deaths before the person's first observation": """
                SELECT COUNT(*) FROM omop.death d JOIN omop.observation_period o USING (person_id)
                WHERE d.death_date < o.observation_period_start_date""",
            "episodes with no linked drug exposure": """
                SELECT COUNT(*) FROM omop.episode e
                WHERE NOT EXISTS (SELECT 1 FROM omop.episode_event ee WHERE ee.episode_id = e.episode_id)""",
            "drug exposures linked to more than one line of therapy": """
                SELECT COUNT(*) FROM (SELECT event_id FROM omop.episode_event GROUP BY event_id HAVING COUNT(*) > 1) d""",
            "people with no observation period": """
                SELECT COUNT(*) FROM omop.person p
                WHERE NOT EXISTS (SELECT 1 FROM omop.observation_period o WHERE o.person_id = p.person_id)""",
        }
        omop_qc = pd.DataFrame([dict(check=k, failures=con.execute(v).fetchone()[0]) for k, v in omop_checks.items()])
        omop.to_csv(TABLES / "omop_table_counts.csv", index=False)
        omop_qc.to_csv(TABLES / "omop_quality_checks.csv", index=False)
        unmapped = query(con, "SELECT cdm_table, vocabulary, COUNT(*) AS distinct_source_values, SUM(records) AS records "
                              "FROM omop.unmapped_source_values GROUP BY 1, 2 ORDER BY 1")

    print("\nPostgreSQL vs DuckDB:")
    print(checks.to_string(index=False))
    print("\nOMOP tables:")
    print(omop.to_string(index=False))
    print("\nOMOP quality checks (all should be 0):")
    print(omop_qc.to_string(index=False))
    print("\nSource values awaiting OMOP concept mapping:")
    print(unmapped.to_string(index=False))
    ok = (checks.rows_in_only_one.sum() == 0 and checks.values_differing.sum() == 0 and omop_qc.failures.sum() == 0)
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
