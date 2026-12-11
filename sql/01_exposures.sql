-- Unify EHR and claims into one person-level model using the linkage crosswalk.
CREATE OR REPLACE TABLE xwalk AS SELECT * FROM read_csv_auto('data/derived/person_crosswalk.csv');
CREATE OR REPLACE TABLE regimen_ref AS SELECT * FROM read_csv_auto('data/reference/regimens.csv');

-- Every drug exposure from every source, with the days it covers.
CREATE OR REPLACE TABLE exposures_raw AS
SELECT x.person_key, 'EHR administration' AS source, a.admin_date::DATE AS exposure_date, a.drug_name, 21 AS days_covered
FROM read_csv_auto('data/synthetic/ehr/medication_administrations.csv') a JOIN xwalk x ON x.source_id = a.mrn
UNION ALL
SELECT x.person_key, 'EHR order', o.order_date::DATE, o.drug_name, 30
FROM read_csv_auto('data/synthetic/ehr/medication_orders.csv') o JOIN xwalk x ON x.source_id = o.mrn
UNION ALL
SELECT x.person_key, 'Pharmacy claim', p.fill_date::DATE, p.drug_name, p.days_supply
FROM read_csv_auto('data/synthetic/claims/pharmacy_claims.csv') p JOIN xwalk x ON x.source_id = p.member_id
UNION ALL
SELECT x.person_key, 'Medical claim', m.service_date::DATE, m.drug_name, 21
FROM read_csv_auto('data/synthetic/claims/medical_claims.csv') m JOIN xwalk x ON x.source_id = m.member_id;

-- The same infusion appears in both the EHR and medical claims; keep one row per person, drug, and date.
-- Prednisone is supportive within R-CHOP, so it never starts a new line.
CREATE OR REPLACE TABLE exposures AS
SELECT person_key, exposure_date, drug_name,
       MAX(days_covered) AS days_covered,
       STRING_AGG(DISTINCT source, ', ' ORDER BY source) AS sources,
       drug_name <> 'prednisone' AS line_eligible
FROM exposures_raw
GROUP BY person_key, exposure_date, drug_name;

-- Person facts: cancer and stage from the EHR, death from any source, last activity for censoring.
CREATE OR REPLACE TABLE person_facts AS
WITH dx AS (
    SELECT x.person_key,
           MIN(d.dx_date::DATE) AS dx_date,
           ARG_MIN(CASE WHEN d.icd10cm LIKE 'C83.3%' THEN 'DLBCL' WHEN d.icd10cm LIKE 'C91.1%' THEN 'CLL'
                        WHEN d.icd10cm LIKE 'C50%' THEN 'Breast' END, d.dx_date) AS cancer,
           MAX(NULLIF(d.stage, '')) AS stage,
           MAX(CASE WHEN d.icd10cm = 'C79.51' THEN 1 ELSE 0 END) AS has_bone_metastasis_code
    FROM read_csv_auto('data/synthetic/ehr/diagnoses.csv', all_varchar = true) d
    JOIN xwalk x ON x.source_id = d.mrn
    WHERE d.icd10cm NOT LIKE 'C79%' OR d.icd10cm = 'C79.51'
    GROUP BY x.person_key
),
death_ehr AS (
    SELECT x.person_key, MIN(death_date::DATE) AS death_date
    FROM read_csv_auto('data/synthetic/ehr/deaths.csv') e JOIN xwalk x ON x.source_id = e.mrn GROUP BY 1
),
death_claims AS (
    SELECT x.person_key, MIN(enrollment_end::DATE) AS death_date
    FROM read_csv_auto('data/synthetic/claims/members.csv') m JOIN xwalk x ON x.source_id = m.member_id
    WHERE end_reason = 'Death' GROUP BY 1
),
activity AS (
    SELECT person_key, MAX(exposure_date) AS last_exposure FROM exposures GROUP BY 1
    UNION ALL
    SELECT x.person_key, MAX(note_date::DATE)
    FROM read_csv_auto('data/synthetic/ehr/disease_assessments.csv') n JOIN xwalk x ON x.source_id = n.mrn GROUP BY 1
)
SELECT dx.*,
       COALESCE(de.death_date, dc.death_date) AS death_date,
       CASE WHEN de.death_date IS NOT NULL AND dc.death_date IS NOT NULL THEN 'EHR and claims'
            WHEN de.death_date IS NOT NULL THEN 'EHR only'
            WHEN dc.death_date IS NOT NULL THEN 'Claims only' END AS death_source,
       (SELECT MAX(a.last_exposure) FROM activity a WHERE a.person_key = dx.person_key) AS last_activity
FROM dx
LEFT JOIN death_ehr de USING (person_key)
LEFT JOIN death_claims dc USING (person_key);

-- Claims enrollment periods per person: a gap in fills only means "stopped" if the person was enrolled.
CREATE OR REPLACE TABLE enrollment AS
SELECT x.person_key, m.enrollment_start::DATE AS enrollment_start, m.enrollment_end::DATE AS enrollment_end
FROM read_csv_auto('data/synthetic/claims/members.csv') m
JOIN xwalk x ON x.source_id = m.member_id;
