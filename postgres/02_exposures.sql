-- PostgreSQL version of sql/01_exposures.sql: unify EHR and claims into one person-level model.

-- Every drug exposure from every source, with the days it covers.
CREATE OR REPLACE VIEW analytics.exposures_raw AS
SELECT x.person_key, 'EHR administration' AS source, a.admin_date AS exposure_date, a.drug_name, 21 AS days_covered
FROM ehr.medication_administrations a JOIN linkage.person_crosswalk x ON x.source_id = a.mrn
UNION ALL
SELECT x.person_key, 'EHR order', o.order_date, o.drug_name, 30
FROM ehr.medication_orders o JOIN linkage.person_crosswalk x ON x.source_id = o.mrn
UNION ALL
SELECT x.person_key, 'Pharmacy claim', p.fill_date, p.drug_name, p.days_supply
FROM claims.pharmacy_claims p JOIN linkage.person_crosswalk x ON x.source_id = p.member_id
UNION ALL
SELECT x.person_key, 'Medical claim', m.service_date, m.drug_name, 21
FROM claims.medical_claims m JOIN linkage.person_crosswalk x ON x.source_id = m.member_id;

-- The same infusion appears in both the EHR and medical claims; keep one row per person, drug, and date.
-- Prednisone is supportive within R-CHOP, so it never starts a new line.
DROP TABLE IF EXISTS analytics.exposures CASCADE;
CREATE TABLE analytics.exposures AS
SELECT person_key, exposure_date, drug_name,
       MAX(days_covered) AS days_covered,
       STRING_AGG(DISTINCT source, ', ' ORDER BY source) AS sources,
       drug_name <> 'prednisone' AS line_eligible
FROM analytics.exposures_raw
GROUP BY person_key, exposure_date, drug_name;
ALTER TABLE analytics.exposures ADD PRIMARY KEY (person_key, exposure_date, drug_name);

-- Person facts: cancer and stage from the EHR, death from any source, last activity for censoring.
DROP TABLE IF EXISTS analytics.person_facts CASCADE;
CREATE TABLE analytics.person_facts AS
WITH dx AS (
    SELECT x.person_key,
           MIN(d.dx_date) AS dx_date,
           -- Cancer type from the earliest primary-cancer diagnosis (metastasis codes are not a cancer type)
           (ARRAY_AGG(CASE WHEN d.icd10cm LIKE 'C83.3%' THEN 'DLBCL' WHEN d.icd10cm LIKE 'C91.1%' THEN 'CLL'
                           WHEN d.icd10cm LIKE 'C50%' THEN 'Breast' END ORDER BY d.dx_date)
                FILTER (WHERE d.icd10cm NOT LIKE 'C79%'))[1] AS cancer,
           MAX(NULLIF(d.stage, '')) AS stage,
           MAX(CASE WHEN d.icd10cm = 'C79.51' THEN 1 ELSE 0 END) AS has_bone_metastasis_code
    FROM ehr.diagnoses d
    JOIN linkage.person_crosswalk x ON x.source_id = d.mrn
    WHERE d.icd10cm NOT LIKE 'C79%' OR d.icd10cm = 'C79.51'
    GROUP BY x.person_key
),
death_ehr AS (
    SELECT x.person_key, MIN(e.death_date) AS death_date
    FROM ehr.deaths e JOIN linkage.person_crosswalk x ON x.source_id = e.mrn GROUP BY 1
),
death_claims AS (
    SELECT x.person_key, MIN(m.enrollment_end) AS death_date
    FROM claims.members m JOIN linkage.person_crosswalk x ON x.source_id = m.member_id
    WHERE m.end_reason = 'Death' GROUP BY 1
),
activity AS (
    SELECT person_key, MAX(exposure_date) AS last_date FROM analytics.exposures GROUP BY 1
    UNION ALL
    SELECT x.person_key, MAX(n.note_date)
    FROM ehr.disease_assessments n JOIN linkage.person_crosswalk x ON x.source_id = n.mrn GROUP BY 1
),
last_activity AS (SELECT person_key, MAX(last_date) AS last_activity FROM activity GROUP BY 1)
SELECT dx.*,
       COALESCE(de.death_date, dc.death_date) AS death_date,
       CASE WHEN de.death_date IS NOT NULL AND dc.death_date IS NOT NULL THEN 'EHR and claims'
            WHEN de.death_date IS NOT NULL THEN 'EHR only'
            WHEN dc.death_date IS NOT NULL THEN 'Claims only' END AS death_source,
       la.last_activity
FROM dx
LEFT JOIN death_ehr de USING (person_key)
LEFT JOIN death_claims dc USING (person_key)
LEFT JOIN last_activity la USING (person_key);
ALTER TABLE analytics.person_facts ADD PRIMARY KEY (person_key);

-- Claims enrollment periods per person: a gap in fills only means "stopped" if the person was enrolled.
CREATE OR REPLACE VIEW analytics.enrollment AS
SELECT x.person_key, m.enrollment_start, m.enrollment_end
FROM claims.members m
JOIN linkage.person_crosswalk x ON x.source_id = m.member_id;
