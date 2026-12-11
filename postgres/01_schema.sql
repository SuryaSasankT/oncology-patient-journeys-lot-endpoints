-- Source schemas for the PostgreSQL version of the pipeline.
--   ehr       EHR extract (patients, diagnoses, infusions, oral orders, assessments, deaths)
--   claims    claims extract (members with enrollment, pharmacy claims, medical claims)
--   ref       reference value sets
--   linkage   person crosswalk written by src/link_patients.py
--   analytics exposures, person facts, lines of therapy, endpoints
--   omop      OMOP CDM v5.4 subset (see 04_omop.sql)

DROP SCHEMA IF EXISTS ehr, claims, ref, linkage, analytics, omop CASCADE;
CREATE SCHEMA ehr;
CREATE SCHEMA claims;
CREATE SCHEMA ref;
CREATE SCHEMA linkage;
CREATE SCHEMA analytics;
CREATE SCHEMA omop;

CREATE TABLE ehr.patients (
    mrn         text PRIMARY KEY,
    first_name  text NOT NULL,
    last_name   text NOT NULL,
    dob         date NOT NULL,
    sex         text NOT NULL CHECK (sex IN ('Female', 'Male'))
);

CREATE TABLE ehr.diagnoses (
    mrn       text NOT NULL REFERENCES ehr.patients (mrn),
    dx_date   date NOT NULL,
    icd10cm   text NOT NULL,
    stage     text
);

CREATE TABLE ehr.medication_administrations (
    mrn         text NOT NULL REFERENCES ehr.patients (mrn),
    admin_date  date NOT NULL,
    drug_name   text NOT NULL
);

CREATE TABLE ehr.medication_orders (
    mrn         text NOT NULL REFERENCES ehr.patients (mrn),
    order_date  date NOT NULL,
    drug_name   text NOT NULL
);

CREATE TABLE ehr.disease_assessments (
    mrn         text NOT NULL REFERENCES ehr.patients (mrn),
    note_date   date NOT NULL,
    assessment  text NOT NULL
);

CREATE TABLE ehr.deaths (
    mrn         text NOT NULL REFERENCES ehr.patients (mrn),
    death_date  date NOT NULL
);

CREATE TABLE claims.members (
    member_id         text PRIMARY KEY,
    first_name        text NOT NULL,
    last_name         text NOT NULL,
    dob               date NOT NULL,
    sex               text NOT NULL,
    enrollment_start  date NOT NULL,
    enrollment_end    date NOT NULL,
    end_reason        text NOT NULL,
    CHECK (enrollment_end >= enrollment_start)
);

CREATE TABLE claims.pharmacy_claims (
    member_id    text NOT NULL REFERENCES claims.members (member_id),
    fill_date    date NOT NULL,
    drug_name    text NOT NULL,
    days_supply  integer NOT NULL CHECK (days_supply > 0)
);

CREATE TABLE claims.medical_claims (
    member_id     text NOT NULL REFERENCES claims.members (member_id),
    service_date  date NOT NULL,
    hcpcs         text NOT NULL,
    drug_name     text NOT NULL,
    icd10cm       text NOT NULL
);

CREATE TABLE ref.regimens (
    cancer     text NOT NULL,
    line       integer NOT NULL,
    regimen    text NOT NULL,
    drug_name  text NOT NULL,
    route      text NOT NULL,
    hcpcs      text,
    schedule   text
);

CREATE TABLE ref.icd10_codes (
    cancer       text NOT NULL,
    icd10cm      text PRIMARY KEY,
    description  text NOT NULL
);

CREATE TABLE linkage.person_crosswalk (
    source       text NOT NULL CHECK (source IN ('EHR', 'Claims')),
    source_id    text PRIMARY KEY,
    person_key   text NOT NULL,
    link_method  text NOT NULL
);

CREATE TABLE analytics.lines (
    person_key  text NOT NULL,
    line        integer NOT NULL,
    regimen     text NOT NULL,
    start_date  date NOT NULL,
    end_date    date NOT NULL,
    drugs       text NOT NULL,
    PRIMARY KEY (person_key, line)
);

CREATE INDEX ON ehr.diagnoses (mrn);
CREATE INDEX ON ehr.medication_administrations (mrn);
CREATE INDEX ON ehr.medication_orders (mrn);
CREATE INDEX ON ehr.disease_assessments (mrn, assessment);
CREATE INDEX ON claims.pharmacy_claims (member_id);
CREATE INDEX ON claims.medical_claims (member_id);
CREATE INDEX ON linkage.person_crosswalk (person_key);
