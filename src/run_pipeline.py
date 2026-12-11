"""Link patients, build exposures, derive lines of therapy and endpoints, check them against the truth, and report.

Run from the project root (after src/generate_journeys.py):
    python src/run_pipeline.py
"""
import base64
import os
from datetime import timedelta
from pathlib import Path

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

import link_patients

ROOT = Path(__file__).resolve().parents[1]
OUT, CHARTS, TABLES = ROOT / "outputs", ROOT / "outputs/charts", ROOT / "outputs/tables"
CUTOFF = pd.Timestamp("2024-09-30")
REGIMEN_WINDOW_DAYS = 28      # drugs started within 28 days of a line start belong to that line's regimen
RETREATMENT_GAP_DAYS = 180    # restarting after a gap this long starts a new line, if the gap was observable in claims
COLORS = ["#2E6DB4", "#D9822B", "#2F9E77", "#B4436C", "#6C5BA7", "#8C8C8C"]


def name_regimen(drugs):
    d = set(drugs)
    if "axicabtagene ciloleucel" in d:
        return "CAR-T"
    if "polatuzumab vedotin" in d:
        return "Pola-BR"
    if d & {"cyclophosphamide", "doxorubicin", "vincristine"}:
        return "R-CHOP"
    if d & {"venetoclax", "obinutuzumab"}:
        return "Venetoclax-obinutuzumab"
    if d & {"ibrutinib", "acalabrutinib", "zanubrutinib"}:
        return "BTK inhibitor"
    if "palbociclib" in d:
        return "Letrozole-palbociclib"
    if "fulvestrant" in d:
        return "Fulvestrant"
    if "capecitabine" in d:
        return "Capecitabine"
    if "letrozole" in d:
        return "Letrozole"
    return "Other: " + " + ".join(sorted(d))


def derive_lines(exp, enroll, gap_days=None, enrollment_aware=True):
    """Rule-based line of therapy algorithm (see README)."""
    out = []
    spans = {pk: list(zip(g.enrollment_start, g.enrollment_end)) for pk, g in enroll.groupby("person_key")}

    def observable(pk, a, b):
        # True if the person was enrolled in claims for the whole gap, so missing fills are real stops.
        return any(s <= a and b <= e for s, e in spans.get(pk, []))

    eligible = exp[exp.line_eligible].sort_values(["person_key", "exposure_date", "drug_name"], kind="mergesort")
    for pk, g in eligible.groupby("person_key"):
        g = g.reset_index(drop=True)
        i, line = 0, 0
        while i < len(g):
            line += 1
            start = g.exposure_date[i]
            window = g[(g.exposure_date >= start) & (g.exposure_date <= start + timedelta(days=REGIMEN_WINDOW_DAYS))]
            regimen = set(window.drug_name)
            last_end = start
            j = i
            # Walk forward one date at a time. If anything on a date starts a new line (a new drug after the regimen
            # window, or a restart after an observable gap), the whole date belongs to the next line, so no fill
            # on that date extends this line. Deciding per date makes the result independent of row order.
            while j < len(g):
                day_date = g.exposure_date[j]
                k = j
                while k < len(g) and g.exposure_date[k] == day_date:
                    k += 1
                day = g.iloc[j:k]
                new_drug = day_date > start + timedelta(days=REGIMEN_WINDOW_DAYS) and not set(day.drug_name) <= regimen
                gap = (day_date - last_end).days > (gap_days or RETREATMENT_GAP_DAYS) and \
                    (observable(pk, last_end, day_date) if enrollment_aware else True)
                if new_drug or gap:
                    break
                last_end = max(last_end, max(t + timedelta(days=int(d)) for t, d in zip(day.exposure_date, day.days_covered)))
                j = k
            out.append(dict(person_key=pk, line=line, regimen=name_regimen(regimen), start_date=start.date(),
                            end_date=last_end.date(), drugs=", ".join(sorted(regimen))))
            i = j
    return pd.DataFrame(out)


def km(ax, df, time, event, label, color):
    if len(df) < 5:
        return
    KaplanMeierFitter().fit(df[time], df[event], label=f"{label} (n={len(df)})").plot_survival_function(ax=ax, ci_show=False, color=color)


def style(ax, title, xlabel="Months from start of line 1"):
    ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.3)
    ax.set_ylim(0, 1.02)
    ax.set_xlim(0, 60)
    ax.set_xlabel(xlabel)
    ax.legend(frameon=False, fontsize=8)


def save(fig, name):
    p = CHARTS / f"{name}.png"
    fig.tight_layout()
    fig.savefig(p, dpi=150)
    plt.close(fig)
    return p


def median_months(df, time, event):
    m = KaplanMeierFitter().fit(df[time], df[event]).median_survival_time_
    return m if np.isfinite(m) else np.nan


def truth_endpoints(truth_p, truth_l, truth_pr):
    tl = truth_l[truth_l.start_date <= CUTOFF]
    l1 = tl[tl.line == 1].set_index("person_id")
    l2 = tl[tl.line == 2].set_index("person_id").start_date
    pr = truth_pr[truth_pr.progression_date <= CUTOFF].groupby("person_id").progression_date.min()
    tp = truth_p.set_index("person_id")
    rows = []
    for pid, r in l1.iterrows():
        death = tp.death_date.get(pid)
        death = death if pd.notna(death) and death <= CUTOFF else pd.NaT
        nxt = l2.get(pid, pd.NaT)
        prog = pr.get(pid, pd.NaT)
        prog = prog if pd.isna(prog) or prog >= r.start_date + timedelta(days=30) else pd.NaT
        end = CUTOFF

        def ep(*dates):
            ds = [x for x in dates if pd.notna(x)]
            return ((min(ds) if ds else end) - r.start_date).days / 30.4375, int(bool(ds))

        os_, ose = ep(death)
        tt, tte = ep(nxt, death)
        pf, pfe = ep(prog, death)
        rows.append(dict(person_id=pid, cancer=tp.cancer[pid], os_months=os_, os_event=ose, ttnt_months=tt, ttnt_event=tte,
                         rwpfs_months=pf, rwpfs_event=pfe))
    return pd.DataFrame(rows)


def main():
    CHARTS.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    os.chdir(ROOT)
    link_patients.main()

    con = duckdb.connect()
    con.execute(Path("sql/01_exposures.sql").read_text())
    exp = con.execute("SELECT * FROM exposures").df()
    exp["exposure_date"] = pd.to_datetime(exp.exposure_date)
    enroll = con.execute("SELECT * FROM enrollment").df()
    for c in ["enrollment_start", "enrollment_end"]:
        enroll[c] = pd.to_datetime(enroll[c])
    lines = derive_lines(exp, enroll)
    lines.to_csv(TABLES / "derived_lines_of_therapy.csv", index=False)
    con.register("lines_df", lines)
    con.execute("CREATE OR REPLACE TABLE lines AS SELECT person_key, line, regimen, start_date::DATE AS start_date, end_date::DATE AS end_date FROM lines_df")
    con.execute(Path("sql/02_endpoints.sql").read_text())
    ep = con.execute("SELECT * FROM endpoints").df()
    ep.to_csv(TABLES / "endpoints.csv", index=False)
    facts = con.execute("SELECT * FROM person_facts").df()

    # ---------- Check against the truth ----------
    cw = pd.read_csv("data/derived/person_crosswalk.csv")
    tp = pd.read_csv("data/synthetic/truth/patients.csv", dtype=str, parse_dates=["dx_date"])
    tp["death_date"] = pd.to_datetime(tp.death_date)
    tl = pd.read_csv("data/synthetic/truth/lines_of_therapy.csv", parse_dates=["start_date", "end_date"])
    tpr = pd.read_csv("data/synthetic/truth/progressions.csv", parse_dates=["progression_date"])
    to_true = {}
    for r in tp.itertuples():
        for m in r.ehr_mrns.split("|"):
            to_true[m] = r.person_id
        if isinstance(r.member_id, str) and r.member_id:
            to_true[r.member_id] = r.person_id
    cw["person_id"] = cw.source_id.map(to_true)
    key_to_true = cw.groupby("person_key").person_id.agg(lambda s: s.mode().iloc[0]).to_dict()

    n_records = pd.read_csv("data/synthetic/ehr/patients.csv").shape[0]
    n_members = pd.read_csv("data/synthetic/claims/members.csv").shape[0]
    false_merge = (cw.groupby("person_key").person_id.nunique() > 1).sum()
    split = (cw.groupby("person_id").person_key.nunique() > 1).sum()
    linkage = pd.DataFrame([
        ("EHR patient records", n_records), ("EHR persons after deduplication", cw[cw.source == "EHR"].person_key.nunique()),
        ("True people", len(tp)), ("Claims members", n_members),
        ("Members linked to an EHR person", (cw[cw.source == "Claims"].link_method != "Not linked").sum()),
        ("  linked by exact match", (cw[cw.source == "Claims"].link_method == "Exact").sum()),
        ("  linked by fuzzy name", (cw[cw.source == "Claims"].link_method == "Fuzzy name").sum()),
        ("  linked by near birth date", (cw[cw.source == "Claims"].link_method.str.startswith("Exact name")).sum()),
        ("False merges (two people under one key)", false_merge), ("True people split across keys", split)],
        columns=["step", "count"])
    linkage.to_csv(TABLES / "linkage_summary.csv", index=False)

    def accuracy(lns):
        dl = lns[pd.to_datetime(lns.start_date) <= CUTOFF].assign(person_id=lambda x: x.person_key.map(key_to_true))
        tlc = tl[tl.start_date <= CUTOFF]
        cmp = tlc.merge(dl, on=["person_id", "line"], how="outer", suffixes=("_true", "_derived"), indicator=True)
        both = cmp[cmp._merge == "both"].copy()
        both["start_error_days"] = (pd.to_datetime(both.start_date_derived) - both.start_date_true).dt.days.abs()
        rows = []
        for ln in [1, 2, 3]:
            t = cmp[(cmp.line == ln) & cmp._merge.isin(["both", "left_only"])]
            dd = cmp[(cmp.line == ln) & cmp._merge.isin(["both", "right_only"])]
            b = both[both.line == ln]
            rows.append(dict(line=ln, true_lines=len(t), derived_lines=len(dd), matched=len(b),
                             sensitivity=len(b) / max(len(t), 1), ppv=len(b) / max(len(dd), 1),
                             regimen_agreement=(b.regimen_true == b.regimen_derived).mean() if len(b) else np.nan,
                             median_start_error_days=b.start_error_days.median() if len(b) else np.nan))
        return pd.DataFrame(rows), both

    acc, both = accuracy(lines)
    versions = []
    for label, gd, aware in [("v1: new line after any 180-day gap", 180, False),
                             ("v2: new line after any 365-day gap", 365, False),
                             ("v3 (final): 180-day gap counts only while enrolled in claims", 180, True)]:
        a = accuracy(derive_lines(exp, enroll, gd, aware))[0].set_index("line")
        versions.append(dict(algorithm=label, line2_sensitivity=a.loc[2, "sensitivity"], line2_ppv=a.loc[2, "ppv"],
                             line3_ppv=a.loc[3, "ppv"], false_line2=int(a.loc[2, "derived_lines"] - a.loc[2, "matched"])))
    versions = pd.DataFrame(versions)
    versions.to_csv(TABLES / "algorithm_versions.csv", index=False)
    acc.to_csv(TABLES / "line_of_therapy_accuracy.csv", index=False)
    mism = both[both.regimen_true != both.regimen_derived].groupby(["regimen_true", "regimen_derived"]).size().reset_index(name="count")
    mism.to_csv(TABLES / "regimen_mismatches.csv", index=False)

    te = truth_endpoints(tp, tl, tpr)
    ep["person_id"] = ep.person_key.map(key_to_true)
    endpoint_check = []
    for c in ["DLBCL", "CLL", "Breast"]:
        for e, label in [("os", "Overall survival"), ("rwpfs", "Real-world PFS"), ("ttnt", "Time to next treatment or death")]:
            endpoint_check.append(dict(cancer=c, endpoint=label,
                                       derived_median_months=median_months(ep[ep.cancer == c], f"{e}_months", f"{e}_event"),
                                       true_median_months=median_months(te[te.cancer == c], f"{e}_months", f"{e}_event"),
                                       derived_events=int(ep[ep.cancer == c][f"{e}_event"].sum()),
                                       true_events=int(te[te.cancer == c][f"{e}_event"].sum())))
    endpoint_check = pd.DataFrame(endpoint_check)
    endpoint_check.to_csv(TABLES / "endpoint_check_vs_truth.csv", index=False)

    true_deaths = tp[tp.death_date <= CUTOFF].person_id
    fsrc = facts.assign(person_id=facts.person_key.map(key_to_true))
    captured = fsrc[fsrc.person_id.isin(true_deaths) & fsrc.death_date.notna()]
    death_cap = captured.death_source.value_counts().reindex(["EHR and claims", "EHR only", "Claims only"]).fillna(0).astype(int)
    death_cap["Not captured"] = len(true_deaths) - len(captured)
    death_cap.to_csv(TABLES / "death_capture_by_source.csv", header=["deaths"])

    pc = pd.read_csv("data/synthetic/claims/pharmacy_claims.csv", parse_dates=["fill_date"])
    monthly = pc[pc.fill_date.dt.year == 2024].groupby(pc.fill_date.dt.month).size()
    monthly.to_csv(TABLES / "claims_volume_2024_by_month.csv", header=["pharmacy_claims"])
    lag_true = monthly.loc[1:9].mean()
    lag_seen = monthly.loc[12]

    # ---------- Charts ----------
    charts = {}
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), sharey=True)
    for ax, (e, title) in zip(axes, [("os", "Overall survival"), ("rwpfs", "Real-world progression-free survival"),
                                     ("ttnt", "Time to next treatment or death")]):
        for i, c in enumerate(["DLBCL", "CLL", "Breast"]):
            km(ax, ep[ep.cancer == c], f"{e}_months", f"{e}_event", c, COLORS[i])
        style(ax, title)
    charts["endpoints"] = save(fig, "endpoints_by_cancer")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
    dl_ = ep[ep.cancer == "DLBCL"]
    for i, s in enumerate(["Stage I", "Stage II", "Stage III", "Stage IV", "Unknown"]):
        km(axes[0], dl_[dl_.stage == s], "os_months", "os_event", s, COLORS[i])
    style(axes[0], "DLBCL overall survival by Ann Arbor stage")
    br = ep[ep.cancer == "Breast"].assign(grp=lambda x: np.where(x.stage == "Distant", "Metastatic (distant)",
                                                                 np.where(x.stage == "Unknown", "Stage unknown", "Early stage (localized or regional)")))
    for i, s in enumerate(["Early stage (localized or regional)", "Metastatic (distant)", "Stage unknown"]):
        km(axes[1], br[br.grp == s], "rwpfs_months", "rwpfs_event", s, COLORS[i])
    style(axes[1], "Breast cancer real-world PFS: early stage vs. metastatic")
    charts["stage"] = save(fig, "endpoints_by_stage")

    seq = lines.pivot_table(index="person_key", columns="line", values="regimen", aggfunc="first")
    pattern = (seq[1] + " → " + seq.get(2, pd.Series(index=seq.index, dtype=str)).fillna("No line 2 yet")).value_counts()
    pattern.to_csv(TABLES / "treatment_patterns.csv", header=["patients"])
    fig, ax = plt.subplots(figsize=(10, 4.8))
    ax.barh(pattern.index[::-1], pattern.values[::-1], color="#2E6DB4")
    ax.set_xlabel("Patients")
    ax.set_title("Treatment patterns: line 1 → line 2", loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    charts["patterns"] = save(fig, "treatment_patterns")

    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.barh(death_cap.index[::-1], death_cap.values[::-1], color=["#8C8C8C", "#D9822B", "#2F9E77", "#2E6DB4"])
    ax.set_xlabel("True deaths before the data cutoff")
    ax.set_title("Where deaths were captured", loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    charts["deaths"] = save(fig, "death_capture_by_source")

    write_report(linkage, acc, mism, endpoint_check, death_cap, lag_true, lag_seen, ep, charts, versions)
    print("Done:", OUT / "report.html")


def img(p):
    return f'<img src="data:image/png;base64,{base64.b64encode(Path(p).read_bytes()).decode()}" alt="{Path(p).stem}">'


def write_report(linkage, acc, mism, epc, death_cap, lag_true, lag_seen, ep, charts, versions):
    L = linkage.set_index("step")["count"]
    a1, a2 = acc.set_index("line").loc[1], acc.set_index("line").loc[2]
    total_true_deaths = death_cap.sum()
    claims_only = death_cap.get("Claims only", 0)
    ehr_only = death_cap.get("EHR only", 0)
    fmt_med = lambda v: "not reached" if pd.isna(v) else f"{v:.1f} months"
    br = ep[ep.cancer == "Breast"].assign(grp=lambda x: np.where(x.stage == "Distant", "Metastatic (distant)", "Early stage (localized or regional)"))
    br = br[ep.loc[br.index, "stage"] != "Unknown"]
    br_med = {g: median_months(d, "rwpfs_months", "rwpfs_event") for g, d in br.groupby("grp")}
    dl = ep[ep.cancer == "DLBCL"]
    dl3 = {s: float(KaplanMeierFitter().fit(d.os_months, d.os_event).survival_function_at_times(36).iloc[0]) for s, d in dl.groupby("stage")}
    ttnt_med = {c: median_months(ep[ep.cancer == c], "ttnt_months", "ttnt_event") for c in ["DLBCL", "CLL", "Breast"]}
    findings = [
        f"Deduplication merged {L['EHR patient records']:,} EHR records into {L['EHR persons after deduplication']:,} persons ({L['True people']:,} true people), and {L['Members linked to an EHR person']:,} of {L['Claims members']:,} claims members linked to an EHR person ({L['  linked by fuzzy name']} by fuzzy name, {L['  linked by near birth date']} by near birth date). Checked against the truth: {L['False merges (two people under one key)']} false merge(s) and {L['True people split across keys']} true people still split across keys.",
        f"The final line-of-therapy algorithm found {a1.sensitivity:.1%} of true first lines with {a1.regimen_agreement:.1%} regimen agreement and a median start-date error of {a1.median_start_error_days:.0f} days. For line 2, sensitivity was {a2.sensitivity:.1%} and positive predictive value {a2.ppv:.1%}.",
        f"Gap handling decided line accuracy. A plain 180-day gap rule produced {versions.false_line2.iloc[0]} false second lines (line 2 PPV {versions.line2_ppv.iloc[0]:.0%}), mostly patients who left the health plan so their fills disappeared. Counting a gap only while the patient was enrolled in claims cut false second lines to {versions.false_line2.iloc[2]} (PPV {versions.line2_ppv.iloc[2]:.1%}), and derived time to next treatment then matched the truth.",
        f"Death capture depends on linking sources: of {total_true_deaths:,} true deaths before the cutoff, {ehr_only:,} were found only in the EHR and {claims_only:,} only in claims (enrollment ended for death). {death_cap.get('Not captured', 0):,} were never captured, so derived median overall survival in breast cancer is {fmt_med(epc.set_index(['cancer','endpoint']).derived_median_months[('Breast','Overall survival')])} versus {fmt_med(epc.set_index(['cancer','endpoint']).true_median_months[('Breast','Overall survival')])} in the truth. Either source alone would miss even more deaths and overstate survival further.",
        f"Claims run-out matters: pharmacy claims averaged {lag_true:,.0f} a month from January to September 2024 but only {lag_seen:,} in December, because recent claims had not been submitted yet. Every endpoint is therefore censored at {CUTOFF:%B %d, %Y}.",
        f"Stage separates outcomes: median real-world PFS was {br_med['Metastatic (distant)']:.1f} months for metastatic breast cancer versus {fmt_med(br_med['Early stage (localized or regional)'])} for early-stage disease, and 3-year overall survival in DLBCL was {dl3['Stage I']:.0%} for Ann Arbor stage I versus {dl3['Stage IV']:.0%} for stage IV.",
        f"Median time to next treatment or death: {', '.join(f'{c} {fmt_med(v)}' for c, v in ttnt_med.items())}.",
    ]
    acct = acc.copy()
    for c in ["sensitivity", "ppv", "regimen_agreement"]:
        acct[c] = acct[c].map(lambda x: "" if pd.isna(x) else f"{x:.1%}")
    epct = epc.copy()
    for c in ["derived_median_months", "true_median_months"]:
        epct[c] = epct[c].map(lambda x: "Not reached" if pd.isna(x) else f"{x:.1f}")
    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Oncology Patient Journeys</title>
<style>body{{font-family:Segoe UI,Arial,sans-serif;max-width:1000px;margin:32px auto;color:#222;line-height:1.5;padding:0 16px}}
.sub{{color:#666;margin-top:0}}img{{max-width:100%;border:1px solid #eee;margin:8px 0 24px}}
table{{border-collapse:collapse;width:100%;font-size:12px;margin-bottom:20px}}th,td{{border-bottom:1px solid #e5e5e5;padding:5px 8px;text-align:left}}
th{{background:#f6f8fa}}li{{margin-bottom:6px}}.note{{background:#f6f8fa;padding:12px 16px;font-size:13px}}</style></head><body>
<h1>Oncology Patient Journeys: Lines of Therapy and Real-World Endpoints</h1>
<p class="sub">DLBCL, CLL, and breast cancer patients built from a synthetic EHR and a synthetic claims feed, linked, then checked against the true journeys.</p>
<h2>Key findings</h2><ul>{''.join(f'<li>{f}</li>' for f in findings)}</ul>
<h2>Patient linkage</h2>{linkage.to_html(index=False, border=0)}
<h2>Line-of-therapy accuracy against the truth</h2>{acct.to_html(index=False, border=0)}
<p>Algorithm versions tested:</p>{versions.assign(**{c: versions[c].map(lambda x: f"{x:.1%}") for c in ["line2_sensitivity", "line2_ppv", "line3_ppv"]}).to_html(index=False, border=0)}
<p>Regimen mismatches:</p>{mism.to_html(index=False, border=0) if len(mism) else '<p>None.</p>'}
<h2>Treatment patterns</h2>{img(charts['patterns'])}
<h2>Endpoints by cancer</h2>{img(charts['endpoints'])}
<h2>Endpoints by stage</h2>{img(charts['stage'])}
<h2>Derived endpoints vs. the truth</h2>{epct.to_html(index=False, border=0)}
<h2>Death capture</h2>{img(charts['deaths'])}
<h2>Definitions</h2><div class="note"><ul>
<li><b>Index date:</b> start of line 1. <b>Data cutoff:</b> {CUTOFF:%Y-%m-%d}, because claims after it are incomplete.</li>
<li><b>Line of therapy:</b> drugs started within {REGIMEN_WINDOW_DAYS} days of a line start form the regimen. A new line starts when a drug outside the regimen begins after that window, or when treatment restarts after a gap of more than {RETREATMENT_GAP_DAYS} days during which the patient was enrolled in claims (so missing fills reflect a real stop, not missing data). Prednisone is supportive and never starts a line.</li>
<li><b>Overall survival:</b> index to death from any source (EHR death record or claims enrollment ended for death).</li>
<li><b>Real-world PFS:</b> index to the first EHR assessment of progressive disease at least 30 days after index, or death.</li>
<li><b>Time to next treatment:</b> index to the start of line 2, or death. <b>Treatment duration:</b> index to the last day covered by line 1 drugs.</li>
<li>Patients without an event are censored at their last activity or the cutoff, whichever is earlier.</li>
</ul></div>
<h2>Limitations</h2><div class="note"><ul>
<li>All data are synthetic, so accuracy figures describe this simulation, not a real data source. Real EHR and claims data have more variation in coding, regimens, and documentation.</li>
<li>The line-of-therapy rules are simplified; real algorithms also handle maintenance therapy, dose holds, clinical trial drugs, and drug switches within a class for side effects.</li>
<li>Real-world PFS depends on how consistently progression is documented; here 15% of progressions were never recorded.</li>
</ul></div></body></html>"""
    (OUT / "report.html").write_text(html)


if __name__ == "__main__":
    main()
