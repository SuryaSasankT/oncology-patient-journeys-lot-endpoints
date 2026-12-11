"""Deduplicate EHR patient records and link EHR patients to claims members.

Step 1: EHR deduplication. Records that share date of birth and sex are compared by name; records whose
        last names are near-identical and whose first names agree on the first letter are merged.
Step 2: EHR to claims linkage, in three passes:
        1. exact match on normalized first name, last name, date of birth, and sex
        2. fuzzy last name (Jaro-Winkler) plus first initial, within the same date of birth and sex
        3. exact normalized names and sex with date of birth within 3 days (catches birth date entry errors)
Writes data/derived/person_crosswalk.csv (one row per MRN or member ID with its person_key).
"""
from pathlib import Path

import pandas as pd
from rapidfuzz.distance import JaroWinkler

ROOT = Path(__file__).resolve().parents[1]
LAST_NAME_MIN = 0.90


def norm(s):
    return s.str.upper().str.replace(r"[^A-Z]", "", regex=True)


def names_match(f1, l1, f2, l2):
    return f1[:1] == f2[:1] and JaroWinkler.similarity(l1, l2) >= LAST_NAME_MIN


def dedupe_ehr(pat):
    pat = pat.assign(fn=norm(pat.first_name), ln=norm(pat.last_name))
    parent = {m: m for m in pat.mrn}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for _, block in pat.groupby(["dob", "sex"]):
        rows = block.to_dict("records")
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                a, b = rows[i], rows[j]
                if names_match(a["fn"], a["ln"], b["fn"], b["ln"]):
                    parent[find(b["mrn"])] = find(a["mrn"])
    pat["ehr_person"] = pat.mrn.map(find)
    return pat


def link(ehr_people, members):
    mem = members.assign(fn=norm(members.first_name), ln=norm(members.last_name))
    # One representative name per EHR person: the record with the longest first name (full name, not an initial).
    rep = ehr_people.assign(flen=ehr_people.fn.str.len()).sort_values("flen", ascending=False) \
                    .drop_duplicates("ehr_person")[["ehr_person", "fn", "ln", "dob", "sex"]]
    exact = rep.merge(mem, on=["fn", "ln", "dob", "sex"], how="inner")[["ehr_person", "member_id"]]
    exact["link_method"] = "Exact"
    used_e, used_m = set(exact.ehr_person), set(exact.member_id)
    left_e = rep[~rep.ehr_person.isin(used_e)]
    left_m = mem[~mem.member_id.isin(used_m)]
    fuzzy = []
    for (dob, sex), block in left_e.groupby(["dob", "sex"]):
        cands = left_m[(left_m.dob == dob) & (left_m.sex == sex)]
        for e in block.itertuples():
            best, best_s = None, 0
            for m in cands.itertuples():
                if m.member_id in used_m or e.fn[:1] != m.fn[:1]:
                    continue
                s = JaroWinkler.similarity(e.ln, m.ln)
                if s >= LAST_NAME_MIN and s > best_s:
                    best, best_s = m.member_id, s
            if best:
                fuzzy.append(dict(ehr_person=e.ehr_person, member_id=best, link_method="Fuzzy name"))
                used_m.add(best)
    near = []
    left_e = left_e[~left_e.ehr_person.isin({f["ehr_person"] for f in fuzzy})]
    left_m = mem[~mem.member_id.isin(used_m)].assign(dob_d=lambda x: pd.to_datetime(x.dob))
    for e in left_e.assign(dob_d=lambda x: pd.to_datetime(x.dob)).itertuples():
        c = left_m[(left_m.fn == e.fn) & (left_m.ln == e.ln) & (left_m.sex == e.sex)
                   & ((left_m.dob_d - e.dob_d).abs().dt.days <= 3) & (~left_m.member_id.isin(used_m))]
        if len(c) == 1:
            near.append(dict(ehr_person=e.ehr_person, member_id=c.member_id.iloc[0], link_method="Exact name, birth date within 3 days"))
            used_m.add(c.member_id.iloc[0])
    return pd.concat([exact, pd.DataFrame(fuzzy), pd.DataFrame(near)], ignore_index=True)


def main():
    syn = ROOT / "data/synthetic"
    pat = pd.read_csv(syn / "ehr/patients.csv", dtype=str)
    members = pd.read_csv(syn / "claims/members.csv", dtype=str)
    ehr = dedupe_ehr(pat)
    links = link(ehr, members)

    persons = sorted(ehr.ehr_person.unique())
    key = {p: f"P{i:05d}" for i, p in enumerate(persons, 1)}
    rows = [dict(source="EHR", source_id=r.mrn, person_key=key[r.ehr_person]) for r in ehr.itertuples()]
    linked = links.set_index("member_id").ehr_person.to_dict()
    n = len(persons)
    for m in members.member_id:
        if m in linked:
            rows.append(dict(source="Claims", source_id=m, person_key=key[linked[m]]))
        else:
            n += 1
            rows.append(dict(source="Claims", source_id=m, person_key=f"P{n:05d}"))
    cw = pd.DataFrame(rows).merge(links.assign(person_key=links.ehr_person.map(key))[["person_key", "link_method"]],
                                  on="person_key", how="left")
    cw["link_method"] = cw.link_method.fillna("Not linked")
    out = ROOT / "data/derived"
    out.mkdir(exist_ok=True)
    cw.to_csv(out / "person_crosswalk.csv", index=False)
    print(f"{len(pat)} EHR records -> {len(persons)} EHR persons; {len(links)} linked to claims "
          f"({links.link_method.value_counts().to_dict()})")


if __name__ == "__main__":
    main()
