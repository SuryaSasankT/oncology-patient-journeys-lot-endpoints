-- Endpoints anchored on the start of line 1 (the index date).
-- Requires table lines(person_key, line, regimen, start_date, end_date) written by the line-of-therapy step.
-- Data cutoff: claims after 2024-09-30 are incomplete (run-out lag), so events after the cutoff are censored.
CREATE OR REPLACE TABLE endpoints AS
WITH l AS (
    SELECT *, LEAD(start_date) OVER (PARTITION BY person_key ORDER BY line) AS next_line_start
    FROM lines
),
prog AS (
    SELECT l.person_key, MIN(n.note_date::DATE) AS progression_date
    FROM l
    JOIN xwalk x ON x.person_key = l.person_key
    JOIN read_csv_auto('data/synthetic/ehr/disease_assessments.csv') n ON n.mrn = x.source_id
    WHERE l.line = 1 AND n.assessment = 'Progressive disease' AND n.note_date::DATE >= l.start_date + INTERVAL 30 DAY
    GROUP BY 1
),
base AS (
    SELECT l.person_key, f.cancer, COALESCE(f.stage, 'Unknown') AS stage, l.regimen AS line1_regimen,
           l.start_date AS index_date, l.end_date AS line1_end,
           LEAST(f.last_activity, DATE '2024-09-30') AS censor_date,
           CASE WHEN f.death_date        <= DATE '2024-09-30' THEN f.death_date END        AS death_c,
           CASE WHEN l.next_line_start   <= DATE '2024-09-30' THEN l.next_line_start END   AS next_line_c,
           CASE WHEN p.progression_date  <= DATE '2024-09-30' THEN p.progression_date END  AS progression_c
    FROM l
    JOIN person_facts f USING (person_key)
    LEFT JOIN prog p USING (person_key)
    WHERE l.line = 1 AND l.start_date <= DATE '2024-09-30'
)
SELECT person_key, cancer, stage, line1_regimen, index_date,
       DATE_DIFF('day', index_date, COALESCE(death_c, censor_date)) / 30.4375                          AS os_months,
       (death_c IS NOT NULL)::INT                                                                       AS os_event,
       DATE_DIFF('day', index_date, COALESCE(LEAST(next_line_c, death_c), next_line_c, death_c, censor_date)) / 30.4375 AS ttnt_months,
       (next_line_c IS NOT NULL OR death_c IS NOT NULL)::INT                                            AS ttnt_event,
       DATE_DIFF('day', index_date, COALESCE(LEAST(progression_c, death_c), progression_c, death_c, censor_date)) / 30.4375 AS rwpfs_months,
       (progression_c IS NOT NULL OR death_c IS NOT NULL)::INT                                          AS rwpfs_event,
       DATE_DIFF('day', index_date, LEAST(line1_end, censor_date)) / 30.4375                            AS duration_months,
       (line1_end < censor_date - INTERVAL 60 DAY OR next_line_c IS NOT NULL)::INT                      AS duration_event
FROM base;
