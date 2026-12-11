-- PostgreSQL version of sql/02_endpoints.sql: endpoints anchored on the start of line 1 (the index date).
-- Requires analytics.lines, written by the line-of-therapy step in postgres/run_postgres.py.
-- Data cutoff: claims after 2024-09-30 are incomplete (run-out lag), so events after the cutoff are censored.
-- Date arithmetic: in PostgreSQL, date - date is a whole number of days and date + integer adds days.

DROP TABLE IF EXISTS analytics.endpoints;
CREATE TABLE analytics.endpoints AS
WITH l AS (
    SELECT *, LEAD(start_date) OVER (PARTITION BY person_key ORDER BY line) AS next_line_start
    FROM analytics.lines
),
prog AS (
    SELECT l.person_key, MIN(n.note_date) AS progression_date
    FROM l
    JOIN linkage.person_crosswalk x ON x.person_key = l.person_key
    JOIN ehr.disease_assessments n ON n.mrn = x.source_id
    WHERE l.line = 1 AND n.assessment = 'Progressive disease' AND n.note_date >= l.start_date + 30
    GROUP BY 1
),
base AS (
    SELECT l.person_key, f.cancer, COALESCE(f.stage, 'Unknown') AS stage, l.regimen AS line1_regimen,
           l.start_date AS index_date, l.end_date AS line1_end,
           LEAST(f.last_activity, DATE '2024-09-30') AS censor_date,
           CASE WHEN f.death_date       <= DATE '2024-09-30' THEN f.death_date END       AS death_c,
           CASE WHEN l.next_line_start  <= DATE '2024-09-30' THEN l.next_line_start END  AS next_line_c,
           CASE WHEN p.progression_date <= DATE '2024-09-30' THEN p.progression_date END AS progression_c
    FROM l
    JOIN analytics.person_facts f USING (person_key)
    LEFT JOIN prog p USING (person_key)
    WHERE l.line = 1 AND l.start_date <= DATE '2024-09-30'
)
-- LEAST ignores NULLs in PostgreSQL, so LEAST(a, b) is the earlier of whichever events happened.
SELECT person_key, cancer, stage, line1_regimen, index_date,
       (COALESCE(death_c, censor_date) - index_date) / 30.4375                                 AS os_months,
       (death_c IS NOT NULL)::int                                                              AS os_event,
       (COALESCE(LEAST(next_line_c, death_c), censor_date) - index_date) / 30.4375             AS ttnt_months,
       (next_line_c IS NOT NULL OR death_c IS NOT NULL)::int                                   AS ttnt_event,
       (COALESCE(LEAST(progression_c, death_c), censor_date) - index_date) / 30.4375           AS rwpfs_months,
       (progression_c IS NOT NULL OR death_c IS NOT NULL)::int                                 AS rwpfs_event,
       (LEAST(line1_end, censor_date) - index_date) / 30.4375                                  AS duration_months,
       (line1_end < censor_date - 60 OR next_line_c IS NOT NULL)::int                          AS duration_event
FROM base;
ALTER TABLE analytics.endpoints ADD PRIMARY KEY (person_key);
