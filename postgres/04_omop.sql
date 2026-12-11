-- Map the linked EHR and claims data to a subset of the OMOP Common Data Model v5.4, including the
-- oncology EPISODE tables for lines of therapy.
--
-- Concept IDs: OMOP standard concepts come from the OHDSI Athena vocabularies, which need a free account
-- to download and are not included here. Every *_source_value column holds the original code (ICD-10-CM,
-- drug name, HCPCS, regimen), and *_concept_id columns are 0 ("no matching concept") except gender,
-- which uses the standard OMOP gender concepts (8507 = male, 8532 = female). omop.unmapped_source_values
-- lists every source value that still needs a concept, ready to join to Athena's CONCEPT table.

DROP TABLE IF EXISTS omop.episode_event, omop.episode, omop.death, omop.measurement, omop.drug_exposure,
    omop.condition_occurrence, omop.observation_period, omop.person CASCADE;

CREATE TABLE omop.person (
    person_id              bigint PRIMARY KEY,
    gender_concept_id      integer NOT NULL,
    year_of_birth          integer NOT NULL,
    month_of_birth         integer,
    day_of_birth           integer,
    birth_datetime         timestamp,
    race_concept_id        integer NOT NULL,
    ethnicity_concept_id   integer NOT NULL,
    person_source_value    text,
    gender_source_value    text
);

CREATE TABLE omop.observation_period (
    observation_period_id          bigint PRIMARY KEY,
    person_id                      bigint NOT NULL REFERENCES omop.person,
    observation_period_start_date  date NOT NULL,
    observation_period_end_date    date NOT NULL,
    period_type_concept_id         integer NOT NULL
);

CREATE TABLE omop.condition_occurrence (
    condition_occurrence_id      bigint PRIMARY KEY,
    person_id                    bigint NOT NULL REFERENCES omop.person,
    condition_concept_id         integer NOT NULL,
    condition_start_date         date NOT NULL,
    condition_type_concept_id    integer NOT NULL,
    condition_source_value       text,
    condition_source_concept_id  integer
);

CREATE TABLE omop.drug_exposure (
    drug_exposure_id             bigint PRIMARY KEY,
    person_id                    bigint NOT NULL REFERENCES omop.person,
    drug_concept_id              integer NOT NULL,
    drug_exposure_start_date     date NOT NULL,
    drug_exposure_end_date       date NOT NULL,
    drug_type_concept_id         integer NOT NULL,
    days_supply                  integer,
    drug_source_value            text,
    drug_source_concept_id       integer
);

CREATE TABLE omop.measurement (
    measurement_id             bigint PRIMARY KEY,
    person_id                  bigint NOT NULL REFERENCES omop.person,
    measurement_concept_id     integer NOT NULL,
    measurement_date           date NOT NULL,
    measurement_type_concept_id integer NOT NULL,
    value_as_concept_id        integer,
    measurement_source_value   text,
    value_source_value         text
);

CREATE TABLE omop.death (
    person_id              bigint PRIMARY KEY REFERENCES omop.person,
    death_date             date NOT NULL,
    death_type_concept_id  integer
);

CREATE TABLE omop.episode (
    episode_id                 bigint PRIMARY KEY,
    person_id                  bigint NOT NULL REFERENCES omop.person,
    episode_concept_id         integer NOT NULL,
    episode_start_date         date NOT NULL,
    episode_end_date           date,
    episode_parent_id          bigint,
    episode_number             integer,
    episode_object_concept_id  integer NOT NULL,
    episode_type_concept_id    integer NOT NULL,
    episode_source_value       text
);

CREATE TABLE omop.episode_event (
    episode_id                      bigint NOT NULL REFERENCES omop.episode,
    event_id                        bigint NOT NULL,
    episode_event_field_concept_id  integer NOT NULL
);

-- PERSON: one row per linked person; birth date and sex from the EHR, else from claims.
INSERT INTO omop.person
SELECT CAST(SUBSTRING(x.person_key FROM 2) AS bigint),
       CASE s.sex WHEN 'Male' THEN 8507 WHEN 'Female' THEN 8532 ELSE 0 END,
       EXTRACT(YEAR FROM s.dob)::int, EXTRACT(MONTH FROM s.dob)::int, EXTRACT(DAY FROM s.dob)::int, s.dob::timestamp,
       0, 0, x.person_key, s.sex
FROM (SELECT DISTINCT person_key FROM linkage.person_crosswalk) x
JOIN LATERAL (
    SELECT dob, sex FROM (
        SELECT 1 AS pri, p.dob, p.sex FROM ehr.patients p JOIN linkage.person_crosswalk c ON c.source_id = p.mrn WHERE c.person_key = x.person_key
        UNION ALL
        SELECT 2, m.dob, m.sex FROM claims.members m JOIN linkage.person_crosswalk c ON c.source_id = m.member_id WHERE c.person_key = x.person_key
    ) both_sources ORDER BY pri, dob LIMIT 1
) s ON true;

-- OBSERVATION_PERIOD: from the first to the last date the person is seen in either source.
INSERT INTO omop.observation_period
SELECT ROW_NUMBER() OVER (ORDER BY person_key), CAST(SUBSTRING(person_key FROM 2) AS bigint), MIN(d), MAX(d), 0
FROM (
    SELECT person_key, dx_date AS d FROM analytics.person_facts
    UNION ALL SELECT person_key, last_activity FROM analytics.person_facts
    UNION ALL SELECT person_key, death_date FROM analytics.person_facts WHERE death_date IS NOT NULL
    UNION ALL SELECT person_key, exposure_date FROM analytics.exposures
    UNION ALL SELECT person_key, enrollment_start FROM analytics.enrollment
    UNION ALL SELECT person_key, LEAST(enrollment_end, DATE '2024-12-31') FROM analytics.enrollment
) dates
GROUP BY person_key;

-- CONDITION_OCCURRENCE: EHR diagnoses (ICD-10-CM).
INSERT INTO omop.condition_occurrence
SELECT ROW_NUMBER() OVER (ORDER BY x.person_key, d.dx_date, d.icd10cm), CAST(SUBSTRING(x.person_key FROM 2) AS bigint),
       0, d.dx_date, 0, d.icd10cm, 0
FROM ehr.diagnoses d JOIN linkage.person_crosswalk x ON x.source_id = d.mrn;

-- MEASUREMENT: recorded cancer stage (Ann Arbor for DLBCL, summary stage for breast).
INSERT INTO omop.measurement
SELECT ROW_NUMBER() OVER (ORDER BY x.person_key, d.dx_date), CAST(SUBSTRING(x.person_key FROM 2) AS bigint),
       0, d.dx_date, 0, 0, 'Cancer stage', d.stage
FROM ehr.diagnoses d JOIN linkage.person_crosswalk x ON x.source_id = d.mrn
WHERE d.stage IS NOT NULL AND d.stage <> '';

-- DRUG_EXPOSURE: the deduplicated exposures (EHR administrations and orders, pharmacy and medical claims).
INSERT INTO omop.drug_exposure
SELECT ROW_NUMBER() OVER (ORDER BY person_key, exposure_date, drug_name), CAST(SUBSTRING(person_key FROM 2) AS bigint),
       0, exposure_date, exposure_date + days_covered - 1, 0, days_covered, drug_name, 0
FROM analytics.exposures;

-- DEATH: from any source (EHR death record, or claims enrollment that ended for death).
INSERT INTO omop.death
SELECT CAST(SUBSTRING(person_key FROM 2) AS bigint), death_date, 0
FROM analytics.person_facts WHERE death_date IS NOT NULL;

-- EPISODE: one row per derived line of therapy (episode_number = line number, source value = regimen).
INSERT INTO omop.episode
SELECT ROW_NUMBER() OVER (ORDER BY person_key, line), CAST(SUBSTRING(person_key FROM 2) AS bigint),
       0, start_date, end_date, NULL, line, 0, 0, regimen
FROM analytics.lines;

-- EPISODE_EVENT: link each line to the drug exposures that fall inside it (prednisone included).
INSERT INTO omop.episode_event
SELECT e.episode_id, de.drug_exposure_id, 0
FROM omop.episode e
JOIN analytics.lines l ON CAST(SUBSTRING(l.person_key FROM 2) AS bigint) = e.person_id AND l.line = e.episode_number
JOIN omop.drug_exposure de ON de.person_id = e.person_id
 AND de.drug_exposure_start_date BETWEEN e.episode_start_date AND e.episode_end_date
 AND POSITION(de.drug_source_value IN l.drugs || ', prednisone') > 0;

-- Source values still waiting for an OMOP standard concept (join these to Athena's CONCEPT table).
CREATE OR REPLACE VIEW omop.unmapped_source_values AS
SELECT 'condition_occurrence' AS cdm_table, 'ICD10CM' AS vocabulary, condition_source_value AS source_value, COUNT(*) AS records
FROM omop.condition_occurrence WHERE condition_concept_id = 0 GROUP BY 1, 2, 3
UNION ALL
SELECT 'drug_exposure', 'RxNorm (ingredient name)', drug_source_value, COUNT(*)
FROM omop.drug_exposure WHERE drug_concept_id = 0 GROUP BY 1, 2, 3
UNION ALL
SELECT 'episode', 'HemOnc (regimen)', episode_source_value, COUNT(*)
FROM omop.episode WHERE episode_concept_id = 0 GROUP BY 1, 2, 3;
