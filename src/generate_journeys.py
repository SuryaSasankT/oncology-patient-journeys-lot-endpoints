"""Generate synthetic oncology patient journeys and the EHR and claims data they leave behind.

The generator first simulates the true journey for each patient (diagnosis, lines of therapy, progression,
death), then writes what an EHR and a claims feed would each capture, with realistic data problems:
  - duplicate EHR medical record numbers (MRNs) for the same person, with name variations
  - claims names that differ slightly from EHR names, birth dates off by a day or two, and patients with
    no claims coverage
  - claims run-out lag in the last quarter of the data
  - progression captured only in EHR notes, and deaths captured unevenly across sources
  - missing stage in some EHR diagnoses
The true journeys are saved separately (data/synthetic/truth) so derived endpoints can be checked.

Run from the project root:
    python src/generate_journeys.py
"""
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(31)
DATA_END = date(2024, 12, 31)
FIRST = ["James", "Mary", "Robert", "Patricia", "John", "Jennifer", "Michael", "Linda", "David", "Elizabeth", "William",
         "Barbara", "Richard", "Susan", "Joseph", "Jessica", "Thomas", "Sarah", "Charles", "Karen", "Daniel", "Nancy",
         "Matthew", "Lisa", "Anthony", "Betty", "Mark", "Margaret", "Donald", "Sandra", "Steven", "Ashley", "Paul",
         "Kimberly", "Andrew", "Emily", "Joshua", "Donna", "Kenneth", "Michelle", "Kevin", "Carol", "Brian", "Amanda"]
LAST = ["Smith", "Johnson", "Williams", "Brown", "Jones", "Garcia", "Miller", "Davis", "Rodriguez", "Martinez",
        "Hernandez", "Lopez", "Gonzalez", "Wilson", "Anderson", "Thomas", "Taylor", "Moore", "Jackson", "Martin", "Lee",
        "Perez", "Thompson", "White", "Harris", "Sanchez", "Clark", "Ramirez", "Lewis", "Robinson", "Walker", "Young",
        "Allen", "King", "Wright", "Scott", "Torres", "Nguyen", "Hill", "Flores", "Green", "Adams", "Nelson", "Baker"]
HCPCS = {"rituximab": "J9312", "cyclophosphamide": "J9070", "doxorubicin": "J9000", "vincristine": "J9370",
         "polatuzumab vedotin": "J9309", "bendamustine": "J9034", "axicabtagene ciloleucel": "Q2041",
         "obinutuzumab": "J9301", "fulvestrant": "J9395"}
ORAL = {"prednisone", "ibrutinib", "acalabrutinib", "zanubrutinib", "venetoclax", "letrozole", "palbociclib", "capecitabine"}


def d(x):
    return x + timedelta(days=int(RNG.integers(0, 1))) if isinstance(x, date) else x


def exp_days(mean_days):
    return timedelta(days=int(RNG.exponential(mean_days)))


def cycles(start, n, every, drugs):
    return [(start + timedelta(days=every * k), drug) for k in range(n) for drug in drugs]


def monthly(start, stop, drugs, supply=30):
    out, t = [], start
    while t <= stop:
        out += [(t, dr) for dr in drugs]
        t = t + timedelta(days=supply + int(max(0, RNG.normal(2, 3))))
    return out


def simulate(pid, cancer):
    """Return the true journey: stage, diagnosis date, lines (with dose events), progressions, death."""
    dx = date(2019, 1, 1) + timedelta(days=int(RNG.integers(0, 4 * 365)))
    age = int(np.clip(RNG.normal({"DLBCL": 66, "CLL": 70, "Breast": 62}[cancer], 10), 30, 90))
    sex = "Female" if cancer == "Breast" else RNG.choice(["Female", "Male"])
    lines, progs, death = [], [], None
    background = dx + exp_days(365 * max(4, 40 - (age - 50) * 0.8))

    if cancer == "DLBCL":
        stage = RNG.choice(["Stage I", "Stage II", "Stage III", "Stage IV"], p=[0.2, 0.2, 0.17, 0.43])
        s1 = dx + timedelta(days=int(RNG.integers(10, 40)))
        ev = cycles(s1, 6, 21, ["rituximab", "cyclophosphamide", "doxorubicin", "vincristine", "prednisone"])
        lines.append((1, "R-CHOP", s1, s1 + timedelta(days=126), ev))
        p_prog = {"Stage I": 0.18, "Stage II": 0.22, "Stage III": 0.3, "Stage IV": 0.4}[stage]
        if RNG.random() < p_prog:
            prog = s1 + timedelta(days=126) + exp_days(240)
            progs.append(prog)
            s2 = prog + timedelta(days=int(RNG.integers(14, 45)))
            if RNG.random() < 0.6:
                ev = cycles(s2, 6, 21, ["polatuzumab vedotin", "bendamustine", "rituximab"])
                lines.append((2, "Pola-BR", s2, s2 + timedelta(days=126), ev))
                death = prog + exp_days(500)
            else:
                lines.append((2, "CAR-T", s2, s2 + timedelta(days=1), [(s2, "axicabtagene ciloleucel")]))
                death = prog + exp_days(900)
    elif cancer == "CLL":
        stage = "Not staged (CLL)"
        s1 = dx + timedelta(days=int(RNG.integers(30, 400)))
        btk = RNG.choice(["ibrutinib", "acalabrutinib", "zanubrutinib"], p=[0.35, 0.35, 0.30])
        prog = s1 + exp_days(365 * 12)      # BTK inhibitors keep most patients progression-free for years
        stop_tox = s1 + exp_days(365 * 12)  # some stop for side effects
        stop = min(prog, stop_tox, background, DATA_END)
        lines.append((1, "BTK inhibitor", s1, stop, monthly(s1, stop, [btk])))
        if prog <= min(stop_tox, background, DATA_END):
            progs.append(prog)
        if stop < min(background, DATA_END):
            s2 = stop + timedelta(days=int(RNG.integers(14, 45)))
            ev = monthly(s2, s2 + timedelta(days=360), ["venetoclax"]) + cycles(s2, 6, 28, ["obinutuzumab"])
            lines.append((2, "Venetoclax-obinutuzumab", s2, s2 + timedelta(days=365), ev))
            if prog <= stop:
                death = prog + exp_days(365 * 4)
    else:
        metastatic = RNG.random() < 0.4
        stage = "Distant" if metastatic else RNG.choice(["Localized", "Regional"], p=[0.6, 0.4])
        s1 = dx + timedelta(days=int(RNG.integers(14, 90)))
        if metastatic:
            prog = s1 + exp_days(730)
            stop = min(prog, background, DATA_END)
            lines.append((1, "Letrozole-palbociclib", s1, stop, monthly(s1, stop, ["letrozole", "palbociclib"])))
        else:
            prog = s1 + exp_days(365 * 15)
            stop = min(prog, background, DATA_END, s1 + timedelta(days=5 * 365))
            lines.append((1, "Letrozole", s1, stop, monthly(s1, stop, ["letrozole"])))
        if prog < min(background, DATA_END):
            progs.append(prog)
            s2 = prog + timedelta(days=int(RNG.integers(14, 45)))
            prog2 = s2 + exp_days(240)
            stop2 = min(prog2, background, DATA_END)
            lines.append((2, "Fulvestrant", s2, stop2, monthly(s2, stop2, ["fulvestrant"], supply=28)))
            if prog2 < min(background, DATA_END):
                progs.append(prog2)
                s3 = prog2 + timedelta(days=int(RNG.integers(14, 45)))
                death = prog2 + exp_days(420)
                stop3 = min(death, DATA_END)
                lines.append((3, "Capecitabine", s3, stop3, monthly(s3, stop3, ["capecitabine"], supply=21)))
            else:
                death = prog + exp_days(365 * 3)

    death = min(death, background) if death else background
    death = death if death <= DATA_END else None
    # Drop any events after death or after the data end.
    cutoff = min(death or DATA_END, DATA_END)
    lines = [(n, r, s, min(e, cutoff), [(t, dr) for t, dr in ev if t <= cutoff]) for n, r, s, e, ev in lines if s <= cutoff]
    progs = [p for p in progs if p <= cutoff]
    return dict(pid=pid, cancer=cancer, stage=stage, dx=dx, age=age, sex=sex, lines=lines, progs=progs, death=death)


def name_variant(first, last):
    kind = RNG.integers(0, 3)
    if kind == 0:
        return first.upper(), last.upper()
    if kind == 1:
        i = int(RNG.integers(1, len(last) - 1))
        return first, last[:i] + last[i + 1:]           # dropped letter
    return first[0], last                               # initial only


def main():
    people = []
    pid = 0
    for cancer, n in [("DLBCL", 500), ("CLL", 500), ("Breast", 500)]:
        for _ in range(n):
            pid += 1
            people.append(simulate(f"T{pid:05d}", cancer))

    ehr_pat, ehr_dx, ehr_admin, ehr_orders, ehr_notes, ehr_death = [], [], [], [], [], []
    members, pharm, med = [], [], []
    truth_p, truth_l, truth_pr = [], [], []
    mrn_n, mem_n = 100000, 500000

    for p in people:
        first, last = RNG.choice(FIRST), RNG.choice(LAST)
        dob = p["dx"] - timedelta(days=int(p["age"] * 365.25 + RNG.integers(0, 365)))
        mrn_n += 1
        mrns = [f"M{mrn_n}"]
        ehr_pat.append(dict(mrn=mrns[0], first_name=first, last_name=last, dob=dob, sex=p["sex"]))
        if RNG.random() < 0.05:                          # duplicate registration
            mrn_n += 1
            f2, l2 = name_variant(first, last)
            mrns.append(f"M{mrn_n}")
            ehr_pat.append(dict(mrn=mrns[1], first_name=f2, last_name=l2, dob=dob, sex=p["sex"]))

        def pick_mrn():
            return mrns[1] if len(mrns) > 1 and RNG.random() < 0.3 else mrns[0]

        icd = {"DLBCL": "C83.30", "CLL": "C91.10", "Breast": RNG.choice(["C50.911", "C50.912"])}[p["cancer"]]
        ehr_dx.append(dict(mrn=mrns[0], dx_date=p["dx"], icd10cm=icd, stage=p["stage"] if RNG.random() > 0.1 else ""))
        if p["cancer"] == "Breast" and p["stage"] == "Distant":
            ehr_dx.append(dict(mrn=mrns[0], dx_date=p["dx"], icd10cm="C79.51", stage=""))

        covered = RNG.random() < 0.8
        if covered:
            mem_n += 1
            mid = f"MB{mem_n}"
            cf, cl = (first, last) if RNG.random() > 0.08 else name_variant(first, last)
            enroll_start = min(p["dx"] - timedelta(days=int(RNG.integers(30, 900))), p["dx"])
            enroll_end, reason = DATA_END, "Active"
            if p["death"]:
                enroll_end, reason = p["death"], "Death" if RNG.random() < 0.95 else "Unknown"
            if RNG.random() < 0.08:                          # left the health plan
                leave = p["dx"] + timedelta(days=int(RNG.integers(180, 1500)))
                if leave < enroll_end:
                    enroll_end, reason = leave, "Disenrolled"
            mdob = dob + timedelta(days=int(RNG.choice([-2, -1, 1, 2]))) if RNG.random() < 0.03 else dob  # entry error
            members.append(dict(member_id=mid, first_name=cf, last_name=cl, dob=mdob, sex=p["sex"],
                                enrollment_start=enroll_start, enrollment_end=enroll_end, end_reason=reason))

        def claims_lag_keep(t):
            if t >= date(2024, 12, 1):
                return RNG.random() < 0.15
            if t >= date(2024, 11, 1):
                return RNG.random() < 0.4
            if t >= date(2024, 10, 1):
                return RNG.random() < 0.7
            return True

        for n, regimen, s, e, events in p["lines"]:
            truth_l.append(dict(person_id=p["pid"], line=n, regimen=regimen, start_date=s, end_date=e))
            seen_order = set()
            for t, drug in events:
                oral = drug in ORAL
                if not oral:
                    ehr_admin.append(dict(mrn=pick_mrn(), admin_date=t, drug_name=drug))
                elif drug not in seen_order or (t - min(x for x, dr in events if dr == drug)).days % 90 < 31 and RNG.random() < 0.35:
                    ehr_orders.append(dict(mrn=pick_mrn(), order_date=t, drug_name=drug))
                    seen_order.add(drug)
                if covered and members[-1]["enrollment_start"] <= t <= members[-1]["enrollment_end"] and claims_lag_keep(t):
                    if oral:
                        supply = 5 if drug == "prednisone" else (21 if drug == "capecitabine" else 30)
                        if RNG.random() > 0.03:
                            pharm.append(dict(member_id=mid, fill_date=t, drug_name=drug, days_supply=supply))
                    else:
                        med.append(dict(member_id=mid, service_date=t, hcpcs=HCPCS[drug], drug_name=drug, icd10cm=icd))

        for pr in p["progs"]:
            truth_pr.append(dict(person_id=p["pid"], progression_date=pr))
            if RNG.random() < 0.85:
                ehr_notes.append(dict(mrn=pick_mrn(), note_date=pr + timedelta(days=int(RNG.integers(0, 21))),
                                      assessment="Progressive disease"))
        # Routine response assessments without progression
        for n, regimen, s, e, events in p["lines"]:
            k = s + timedelta(days=90)
            while k < min(e, p["death"] or DATA_END):
                if not any(abs((k - pr).days) < 60 for pr in p["progs"]):
                    ehr_notes.append(dict(mrn=pick_mrn(), note_date=k, assessment=RNG.choice(["Stable disease", "Partial response", "Complete response"])))
                k += timedelta(days=int(RNG.integers(80, 120)))
        # Surveillance visits after the last line, until death or the end of the data
        if p["lines"]:
            k = max(e for _, _, _, e, _ in p["lines"]) + timedelta(days=int(RNG.integers(60, 150)))
            while k < min(p["death"] or DATA_END, DATA_END):
                if not any(abs((k - pr).days) < 60 for pr in p["progs"]):
                    ehr_notes.append(dict(mrn=pick_mrn(), note_date=k, assessment=RNG.choice(["No evidence of disease", "Stable disease"])))
                k += timedelta(days=int(RNG.integers(90, 180)))
        if p["death"] and RNG.random() < 0.65:
            ehr_death.append(dict(mrn=mrns[0], death_date=p["death"]))
        truth_p.append(dict(person_id=p["pid"], ehr_mrns="|".join(mrns), member_id=mid if covered else "",
                            cancer=p["cancer"], stage=p["stage"], dx_date=p["dx"], death_date=p["death"] or ""))

    def w(rows, path):
        (ROOT / "data/synthetic" / path).parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(ROOT / "data/synthetic" / path, index=False)

    w(ehr_pat, "ehr/patients.csv"); w(ehr_dx, "ehr/diagnoses.csv"); w(ehr_admin, "ehr/medication_administrations.csv")
    w(ehr_orders, "ehr/medication_orders.csv"); w(ehr_notes, "ehr/disease_assessments.csv"); w(ehr_death, "ehr/deaths.csv")
    w(members, "claims/members.csv"); w(pharm, "claims/pharmacy_claims.csv"); w(med, "claims/medical_claims.csv")
    w(truth_p, "truth/patients.csv"); w(truth_l, "truth/lines_of_therapy.csv"); w(truth_pr, "truth/progressions.csv")
    print(f"{len(people)} people, {len(ehr_pat)} EHR patient records, {len(members)} members, "
          f"{len(pharm)} pharmacy claims, {len(med)} medical claims, {len(ehr_admin)} administrations")


if __name__ == "__main__":
    main()
