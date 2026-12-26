-- Supplementary Code 1. Early laxative records after acute kidney injury
-- PostgreSQL 17.2, MIMIC-IV v3.1. Requires authorized access to the
-- mimiciv_hosp, mimiciv_icu and mimiciv_derived schemas, including derived
-- AKI, Charlson, SOFA, SAPS II, RRT and organ support concepts.
-- Run the whole script in a new session. All working tables are temporary.
-- The last statement returns a patient-level extract for authorized local use only.
-- No patient records are distributed. Close the connection to release temporary tables.
-- Part A reproduces the study cohort and primary coding. Part B adds source records
-- for the revision. All windows use the 24-hour post-AKI landmark unless indicated.
-- Do not combine data by row position. Join by stay_id and verify uniqueness.
-- Primary variables retain their historical names. new_krt_* means ANY RRT record
-- for the index stay in the window, not initiation. prd_* tests the last inpatient
-- creatinine against twice the admission reference and defaults to 0 if missing.
-- The bowel indicator uses the first and last ICU records, irrespective of landmark.
-- Days of death are represented by 23:59:59. Handling of tied chart times in Part A
-- is retained as executed. Secondary checks below break creatinine ties using storetime
-- and labevent_id. Alternative tied values did not change the kidney event indicators.
-- The derived tables used for the historical imputation and the replay differed for
-- two admission SAPS II values. The original imputed data were used for primary models.
-- The script covers extraction only. Imputation, matching and modelling were performed in R.
-- Part A. Primary cohort and outcome extraction.
BEGIN;
SET LOCAL statement_timeout = '30min';
SET LOCAL lock_timeout = '5s';
-- Local planner estimate is too small for multi-key joins; choose hash/merge
-- plans instead of repeated full-history scans. This changes execution only.
SET LOCAL enable_nestloop = off;
SET LOCAL idle_in_transaction_session_timeout = '60min';
SET LOCAL application_name = 'PRP AKI study';

-- STEP 1: cohort_icu_adult_first; source batch 1
WITH icu0 AS (
    SELECT
        i.subject_id,
        i.hadm_id,
        i.stay_id,
        i.intime,
        i.outtime,
        
        ROW_NUMBER() OVER (
            PARTITION BY i.subject_id
            ORDER BY i.intime, i.stay_id
        ) AS rn
    FROM mimiciv_icu.icustays i
),
age0 AS (
    SELECT
        a.subject_id,
        a.hadm_id,
        a.admittime,
        a.dischtime,
        p.anchor_age + (CAST(EXTRACT(YEAR FROM (a.admittime)) AS integer) - p.anchor_year) AS age_admit
    FROM mimiciv_hosp.admissions a
    INNER JOIN mimiciv_hosp.patients p
        ON a.subject_id = p.subject_id
)
SELECT
    x.subject_id,
    x.hadm_id,
    x.stay_id,
    x.intime,
    x.outtime,
    ag.age_admit,
    ag.admittime,
    ag.dischtime
INTO TEMP TABLE pg_temp.prp_cohort_icu_adult_first
FROM icu0 x
INNER JOIN age0 ag
    ON x.subject_id = ag.subject_id
   AND x.hadm_id    = ag.hadm_id
WHERE
    x.rn = 1
    AND ag.age_admit >= 18;
CREATE INDEX ON pg_temp.prp_cohort_icu_adult_first (stay_id);
ANALYZE pg_temp.prp_cohort_icu_adult_first;

-- STEP 2: patients_included; source batch 3
WITH esrd_hadm AS (
SELECT DISTINCT hadm_id
FROM mimiciv_hosp.diagnoses_icd
WHERE (icd_code LIKE '5856%' OR icd_code LIKE 'V451%' OR icd_code LIKE 'V56%')
OR (icd_code LIKE 'N186%' OR icd_code LIKE 'Z992%')
),


aki_48h_first AS (
SELECT
c.stay_id,
MIN(k.charttime) AS aki_onset_time
FROM pg_temp.prp_cohort_icu_adult_first c
INNER JOIN mimiciv_derived.kdigo_stages k
ON c.stay_id = k.stay_id
WHERE
k.aki_stage >= 1
AND k.charttime >= c.intime
AND k.charttime <= ((c.intime) + (48) * INTERVAL '1 hour')
GROUP BY c.stay_id
),


pre_aki_med0 AS (
SELECT
c.subject_id,
c.hadm_id,
c.stay_id,
c.intime,
a.aki_onset_time,
e.charttime,
e.medication,
e.event_txt,
LOWER(COALESCE(e.medication, '')) AS med_lc,
LOWER(COALESCE(e.event_txt, '')) AS event_lc
FROM pg_temp.prp_cohort_icu_adult_first c
INNER JOIN aki_48h_first a
ON c.stay_id = a.stay_id
INNER JOIN mimiciv_hosp.emar e
ON c.subject_id = e.subject_id
AND c.hadm_id = e.hadm_id
WHERE
e.charttime IS NOT NULL
AND e.charttime >= c.intime
AND e.charttime < a.aki_onset_time 
),


pre_aki_med1 AS (
SELECT
*,
CASE
WHEN med_lc LIKE '%docusate sodium%' OR med_lc LIKE '%docusate%' THEN 'Docusate'
WHEN med_lc LIKE '%senna%' OR med_lc LIKE '%sennosides%' THEN 'Senna'
WHEN med_lc LIKE '%polyethylene glycol%' OR med_lc LIKE '%peg 3350%' OR med_lc LIKE '%miralax%' THEN 'Polyethylene glycol'


WHEN med_lc LIKE '%lactulose enema%' THEN NULL
WHEN med_lc LIKE '%lactulose%' THEN 'Lactulose'

WHEN med_lc LIKE '%bisacodyl%' OR med_lc LIKE '%dulcolax%' THEN 'Bisacodyl'
WHEN med_lc LIKE '%magnesium hydroxide%' OR med_lc LIKE '%milk of magnesia%' THEN 'Magnesium hydroxide'
WHEN med_lc LIKE '%magnesium citrate%' THEN 'Magnesium citrate'
WHEN med_lc LIKE '%psyllium wafer%' OR med_lc LIKE '%psyllium powder%' 
OR med_lc LIKE '%psyllium%' OR med_lc LIKE '%metamucil%' THEN 'Psyllium'
WHEN med_lc LIKE '%glycerin supp%' OR med_lc LIKE '%glycerin suppos%' 
OR med_lc LIKE '%glycerin suppository%' THEN 'Glycerin suppository'
WHEN med_lc LIKE '%fleet enema (saline)%' OR med_lc LIKE '%fleet enema%' 
OR med_lc LIKE '%sodium phosphate enema%' THEN 'Fleet/sodium phosphate enema'
WHEN med_lc LIKE '%fleet enema (mineral oil)%' OR med_lc LIKE '%mineral oil enema%' 
OR med_lc = 'mineral oil' THEN 'Mineral oil'
ELSE NULL
END AS laxative_class
FROM pre_aki_med0
WHERE
(
event_lc = ''
OR (
event_lc NOT LIKE '%not given%'
AND event_lc NOT LIKE '%not administered%'
AND event_lc NOT LIKE '%held%'
AND event_lc NOT LIKE '%refused%'
AND event_lc NOT LIKE '%omit%'
AND event_lc NOT LIKE '%cancel%'
AND event_lc NOT LIKE '%rescheduled%'
)
)
AND med_lc NOT LIKE '%nitroglycerin%'
AND med_lc NOT LIKE '%vancomycin enema%'
AND med_lc NOT LIKE '%sucralfate enema%'
AND med_lc NOT LIKE '%hydrocortisone enema%'
),


pre_aki_laxative AS (
SELECT DISTINCT
stay_id
FROM pre_aki_med1
WHERE laxative_class IS NOT NULL
)

SELECT
c.*,
a.aki_onset_time
INTO TEMP TABLE pg_temp.prp_patients_included
FROM pg_temp.prp_cohort_icu_adult_first c
INNER JOIN aki_48h_first a
ON c.stay_id = a.stay_id
WHERE
CAST(EXTRACT(EPOCH FROM (date_trunc('hour', (c.outtime)::timestamp) - date_trunc('hour', (c.intime)::timestamp))) / 3600 AS bigint) >= 48
AND c.hadm_id NOT IN (SELECT hadm_id FROM esrd_hadm)
AND c.stay_id NOT IN (SELECT stay_id FROM pre_aki_laxative);
CREATE INDEX ON pg_temp.prp_patients_included (stay_id);
ANALYZE pg_temp.prp_patients_included;

-- STEP 3: temp_esrd_list; source batch 5
SELECT DISTINCT hadm_id
INTO TEMP TABLE pg_temp.prp_temp_esrd_list
FROM mimiciv_hosp.diagnoses_icd
WHERE
    (icd_code LIKE '5856%' OR icd_code LIKE 'V451%' OR icd_code LIKE 'V56%')
    OR
    (icd_code LIKE 'N186%' OR icd_code LIKE 'Z992%');
CREATE INDEX ON pg_temp.prp_temp_esrd_list (hadm_id);
ANALYZE pg_temp.prp_temp_esrd_list;

-- STEP 4: temp_aki_48h_list; source batch 8
SELECT DISTINCT
    c.stay_id
INTO TEMP TABLE pg_temp.prp_temp_aki_48h_list
FROM pg_temp.prp_cohort_icu_adult_first c
INNER JOIN mimiciv_derived.kdigo_stages k
    ON c.stay_id = k.stay_id
WHERE
    k.aki_stage >= 1
    AND k.charttime >= c.intime
    AND k.charttime <= ((c.intime) + (48) * INTERVAL '1 hour');
CREATE INDEX ON pg_temp.prp_temp_aki_48h_list (stay_id);
ANALYZE pg_temp.prp_temp_aki_48h_list;

-- STEP 5: temp_pre_aki_laxative_list; source batch 11
WITH aki_48h_first AS (
    SELECT
        c.stay_id,
        MIN(k.charttime) AS aki_onset_time
    FROM pg_temp.prp_cohort_icu_adult_first c
    INNER JOIN mimiciv_derived.kdigo_stages k
        ON c.stay_id = k.stay_id
    WHERE
        k.aki_stage >= 1
        AND k.charttime >= c.intime
        AND k.charttime <= ((c.intime) + (48) * INTERVAL '1 hour')
    GROUP BY c.stay_id
),
pre_aki_med0 AS (
    SELECT
        c.stay_id,
        e.charttime,
        LOWER(COALESCE(e.medication, '')) AS med_lc,
        LOWER(COALESCE(e.event_txt, '')) AS event_lc
    FROM pg_temp.prp_cohort_icu_adult_first c
    INNER JOIN aki_48h_first a
        ON c.stay_id = a.stay_id
    INNER JOIN mimiciv_hosp.emar e
        ON c.subject_id = e.subject_id
       AND c.hadm_id    = e.hadm_id
    WHERE
        e.charttime IS NOT NULL
        AND e.charttime >= c.intime
        AND e.charttime <  a.aki_onset_time
),
pre_aki_med1 AS (
    SELECT
        stay_id,
        CASE
            WHEN med_lc LIKE '%docusate sodium%' OR med_lc LIKE '%docusate%' THEN 'Docusate'
            WHEN med_lc LIKE '%senna%' OR med_lc LIKE '%sennosides%' THEN 'Senna'
            WHEN med_lc LIKE '%polyethylene glycol%' OR med_lc LIKE '%peg 3350%' OR med_lc LIKE '%miralax%' THEN 'Polyethylene glycol'
            WHEN med_lc LIKE '%lactulose enema%' THEN NULL
            WHEN med_lc LIKE '%lactulose%' THEN 'Lactulose'
            WHEN med_lc LIKE '%bisacodyl%' OR med_lc LIKE '%dulcolax%' THEN 'Bisacodyl'
            WHEN med_lc LIKE '%magnesium hydroxide%' OR med_lc LIKE '%milk of magnesia%' THEN 'Magnesium hydroxide'
            WHEN med_lc LIKE '%magnesium citrate%' THEN 'Magnesium citrate'
            WHEN med_lc LIKE '%psyllium wafer%' OR med_lc LIKE '%psyllium powder%' 
                 OR med_lc LIKE '%psyllium%' OR med_lc LIKE '%metamucil%' THEN 'Psyllium'
            WHEN med_lc LIKE '%glycerin supp%' OR med_lc LIKE '%glycerin suppos%' 
                 OR med_lc LIKE '%glycerin suppository%' THEN 'Glycerin suppository'
            WHEN med_lc LIKE '%fleet enema (saline)%' OR med_lc LIKE '%fleet enema%' 
                 OR med_lc LIKE '%sodium phosphate enema%' THEN 'Fleet/sodium phosphate enema'
            WHEN med_lc LIKE '%fleet enema (mineral oil)%' OR med_lc LIKE '%mineral oil enema%' 
                 OR med_lc = 'mineral oil' THEN 'Mineral oil'
            ELSE NULL
        END AS laxative_class
    FROM pre_aki_med0
    WHERE
        (
            event_lc = ''
            OR (
                event_lc NOT LIKE '%not given%'
                AND event_lc NOT LIKE '%not administered%'
                AND event_lc NOT LIKE '%held%'
                AND event_lc NOT LIKE '%refused%'
                AND event_lc NOT LIKE '%omit%'
                AND event_lc NOT LIKE '%cancel%'
                AND event_lc NOT LIKE '%rescheduled%'
            )
        )
        AND med_lc NOT LIKE '%nitroglycerin%'
        AND med_lc NOT LIKE '%vancomycin enema%'
        AND med_lc NOT LIKE '%sucralfate enema%'
        AND med_lc NOT LIKE '%hydrocortisone enema%'
)

SELECT DISTINCT stay_id
INTO TEMP TABLE pg_temp.prp_temp_pre_aki_laxative_list
FROM pre_aki_med1
WHERE laxative_class IS NOT NULL;
CREATE INDEX ON pg_temp.prp_temp_pre_aki_laxative_list (stay_id);
ANALYZE pg_temp.prp_temp_pre_aki_laxative_list;

-- STEP 6: temp_laxative_emar_postaki_24h; source batch 22
WITH med0 AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.intime,
        c.outtime,
        c.aki_onset_time,
        e.charttime,
        e.medication,
        e.event_txt,
        LOWER(COALESCE(CAST(e.medication AS text), '')) AS med_lc,
        LOWER(COALESCE(CAST(e.event_txt  AS text), '')) AS event_lc
    FROM pg_temp.prp_patients_included c
    INNER JOIN mimiciv_hosp.emar e
        ON c.subject_id = e.subject_id
       AND c.hadm_id    = e.hadm_id
    WHERE
        e.charttime IS NOT NULL
        AND c.aki_onset_time IS NOT NULL
        AND e.charttime >= c.aki_onset_time
        AND e.charttime <  ((c.aki_onset_time) + (24) * INTERVAL '1 hour')
        AND e.charttime <  c.outtime
),

med1 AS (
    SELECT
        *,
        CASE
            WHEN med_lc LIKE '%docusate sodium%' OR med_lc LIKE '%docusate%' THEN 'Docusate'
            WHEN med_lc LIKE '%senna%' OR med_lc LIKE '%sennosides%' THEN 'Senna'
            WHEN med_lc LIKE '%polyethylene glycol%' OR med_lc LIKE '%peg 3350%' OR med_lc LIKE '%miralax%' THEN 'Polyethylene glycol'

            
            WHEN med_lc LIKE '%lactulose enema%' THEN NULL
            WHEN med_lc LIKE '%lactulose%' THEN 'Lactulose'

            WHEN med_lc LIKE '%bisacodyl%' OR med_lc LIKE '%dulcolax%' THEN 'Bisacodyl'
            WHEN med_lc LIKE '%magnesium hydroxide%' OR med_lc LIKE '%milk of magnesia%' THEN 'Magnesium hydroxide'
            WHEN med_lc LIKE '%magnesium citrate%' THEN 'Magnesium citrate'
            WHEN med_lc LIKE '%psyllium wafer%' OR med_lc LIKE '%psyllium powder%'
              OR med_lc LIKE '%psyllium%' OR med_lc LIKE '%metamucil%' THEN 'Psyllium'
            WHEN med_lc LIKE '%glycerin supp%' OR med_lc LIKE '%glycerin suppos%'
              OR med_lc LIKE '%glycerin suppository%' THEN 'Glycerin suppository'
            WHEN med_lc LIKE '%fleet enema (saline)%' OR med_lc LIKE '%fleet enema%'
              OR med_lc LIKE '%sodium phosphate enema%' THEN 'Fleet/sodium phosphate enema'
            WHEN med_lc LIKE '%fleet enema (mineral oil)%' OR med_lc LIKE '%mineral oil enema%'
              OR med_lc = 'mineral oil' THEN 'Mineral oil'
            ELSE NULL
        END AS laxative_class
    FROM med0
    WHERE
        (
            event_lc = ''
            OR (
                event_lc NOT LIKE '%not given%'
                AND event_lc NOT LIKE '%not administered%'
                AND event_lc NOT LIKE '%held%'
                AND event_lc NOT LIKE '%refused%'
                AND event_lc NOT LIKE '%omit%'
                AND event_lc NOT LIKE '%cancel%'
                AND event_lc NOT LIKE '%rescheduled%'
            )
        )
        AND med_lc NOT LIKE '%nitroglycerin%'
        AND med_lc NOT LIKE '%vancomycin enema%'
        AND med_lc NOT LIKE '%sucralfate enema%'
        AND med_lc NOT LIKE '%hydrocortisone enema%'
),

med2 AS (
    SELECT
        *,
        ROW_NUMBER() OVER (
            PARTITION BY stay_id
            ORDER BY charttime, medication
        ) AS rn
    FROM med1
    WHERE laxative_class IS NOT NULL
)

SELECT
    subject_id,
    hadm_id,
    stay_id,
    aki_onset_time,
    charttime  AS first_laxative_time,
    medication AS first_laxative_name,
    laxative_class,
    event_txt  AS first_laxative_event
INTO TEMP TABLE pg_temp.prp_temp_laxative_emar_postaki_24h
FROM med2
WHERE rn = 1;
CREATE INDEX ON pg_temp.prp_temp_laxative_emar_postaki_24h (stay_id);
ANALYZE pg_temp.prp_temp_laxative_emar_postaki_24h;

-- STEP 7: patients_included_lax_postaki_24h; source batch 26
SELECT
    p.*,
    CASE WHEN l.stay_id IS NOT NULL THEN 1 ELSE 0 END AS laxative_use_postaki_24h,
    l.first_laxative_time,
    l.first_laxative_name,
    l.laxative_class
INTO TEMP TABLE pg_temp.prp_patients_included_lax_postaki_24h
FROM pg_temp.prp_patients_included p
LEFT JOIN pg_temp.prp_temp_laxative_emar_postaki_24h l
    ON p.stay_id = l.stay_id;
CREATE INDEX ON pg_temp.prp_patients_included_lax_postaki_24h (stay_id);
ANALYZE pg_temp.prp_patients_included_lax_postaki_24h;

-- STEP 8: cohort_aki_laxative_exposed_postaki_24h; source batch 29
SELECT *
INTO TEMP TABLE pg_temp.prp_cohort_aki_laxative_exposed_postaki_24h
FROM pg_temp.prp_patients_included_lax_postaki_24h
WHERE laxative_use_postaki_24h = 1;
CREATE INDEX ON pg_temp.prp_cohort_aki_laxative_exposed_postaki_24h (stay_id);
ANALYZE pg_temp.prp_cohort_aki_laxative_exposed_postaki_24h;

-- STEP 9: cohort_aki_laxative_unexposed_postaki_24h; source batch 32
SELECT *
INTO TEMP TABLE pg_temp.prp_cohort_aki_laxative_unexposed_postaki_24h
FROM pg_temp.prp_patients_included_lax_postaki_24h
WHERE laxative_use_postaki_24h = 0;
CREATE INDEX ON pg_temp.prp_cohort_aki_laxative_unexposed_postaki_24h (stay_id);
ANALYZE pg_temp.prp_cohort_aki_laxative_unexposed_postaki_24h;

-- STEP 10: cohort_lax_lm_aki24h; source batch 36
SELECT
    c.*,
    a.deathtime,
    ((c.aki_onset_time) + (24) * INTERVAL '1 hour') AS landmark_time
INTO TEMP TABLE pg_temp.prp_cohort_lax_lm_aki24h
FROM pg_temp.prp_patients_included_lax_postaki_24h c
INNER JOIN mimiciv_hosp.admissions a
    ON c.hadm_id = a.hadm_id
WHERE
    c.aki_onset_time IS NOT NULL
    AND c.outtime > ((c.aki_onset_time) + (24) * INTERVAL '1 hour')
    AND c.dischtime > ((c.aki_onset_time) + (24) * INTERVAL '1 hour')
    AND (a.deathtime IS NULL OR a.deathtime > ((c.aki_onset_time) + (24) * INTERVAL '1 hour'));
CREATE INDEX ON pg_temp.prp_cohort_lax_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_cohort_lax_lm_aki24h;

-- STEP 11: cdi_outcome_postaki24h; source batch 39
SELECT 
    c.stay_id,
    MIN(m.charttime) AS cdi_onset_time
INTO TEMP TABLE pg_temp.prp_cdi_outcome_postaki24h
FROM pg_temp.prp_cohort_lax_lm_aki24h c
INNER JOIN mimiciv_hosp.microbiologyevents m
    ON c.subject_id = m.subject_id
   AND (m.hadm_id = c.hadm_id OR m.hadm_id IS NULL)
WHERE 
    m.charttime > c.landmark_time
    AND m.charttime <= c.dischtime
    AND (
        LOWER(CAST(m.spec_type_desc AS text)) LIKE '%stool%'
        OR LOWER(CAST(m.spec_type_desc AS text)) LIKE '%feces%'
    )
    AND (
        m.org_name IS NULL
        OR LOWER(CAST(m.org_name AS text)) NOT LIKE '%cancelled%'
    )
    AND (
        LOWER(CAST(m.org_name AS text)) LIKE '%difficile%'
        OR (
            (
                LOWER(CAST(m.test_name AS text)) LIKE '%difficile%'
                OR LOWER(CAST(m.test_name AS text)) LIKE '%cdiff%'
            )
            AND (
                LOWER(CAST(m.interpretation AS text)) LIKE '%positive%'
                OR LOWER(CAST(m.interpretation AS text)) LIKE '%detected%'
                OR LOWER(CAST(m.comments AS text)) LIKE '%positive%'
            )
            AND NOT (
                LOWER(CAST(m.interpretation AS text)) LIKE '%not detected%'
                OR LOWER(CAST(m.interpretation AS text)) LIKE '%negative%'
            )
        )
    )
GROUP BY c.stay_id;
CREATE INDEX ON pg_temp.prp_cdi_outcome_postaki24h (stay_id);
ANALYZE pg_temp.prp_cdi_outcome_postaki24h;

-- STEP 12: outcome_make_lm_aki24h; source batch 42
WITH base_cr AS (
    SELECT
        c.stay_id,
        MIN(le.valuenum) AS base_creat
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_hosp.labevents le
        ON c.subject_id = le.subject_id
       AND (le.hadm_id = c.hadm_id OR le.hadm_id IS NULL)
    WHERE
        le.itemid = 50912
        AND le.valuenum IS NOT NULL
        AND le.charttime BETWEEN ((c.intime) + (-6) * INTERVAL '1 hour') AND ((c.intime) + (24) * INTERVAL '1 hour')
    GROUP BY c.stay_id
),
 
last_cr_30 AS (
    SELECT
        c.stay_id,
        le.charttime,
        le.valuenum,
        ROW_NUMBER() OVER (
            PARTITION BY c.stay_id
            ORDER BY le.charttime DESC
        ) AS rn
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_hosp.labevents le
        ON c.subject_id = le.subject_id
       AND (le.hadm_id = c.hadm_id OR le.hadm_id IS NULL)
    WHERE
        le.itemid = 50912
        AND le.valuenum IS NOT NULL
        AND le.charttime > c.landmark_time
        AND le.charttime <= c.dischtime
        AND le.charttime <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
),
 
last_cr_90 AS (
    SELECT
        c.stay_id,
        le.charttime,
        le.valuenum,
        ROW_NUMBER() OVER (
            PARTITION BY c.stay_id
            ORDER BY le.charttime DESC
        ) AS rn
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_hosp.labevents le
        ON c.subject_id = le.subject_id
       AND (le.hadm_id = c.hadm_id OR le.hadm_id IS NULL)
    WHERE
        le.itemid = 50912
        AND le.valuenum IS NOT NULL
        AND le.charttime > c.landmark_time
        AND le.charttime <= c.dischtime
        AND le.charttime <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
),
 
rrt_30 AS (
    SELECT
        c.stay_id,
        MIN(rrt.charttime) AS first_rrt_time_30
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_derived.rrt rrt
        ON c.stay_id = rrt.stay_id
    WHERE
        rrt.charttime > c.landmark_time
        AND rrt.charttime <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
    GROUP BY c.stay_id
),
 
rrt_90 AS (
    SELECT
        c.stay_id,
        MIN(rrt.charttime) AS first_rrt_time_90
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_derived.rrt rrt
        ON c.stay_id = rrt.stay_id
    WHERE
        rrt.charttime > c.landmark_time
        AND rrt.charttime <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
    GROUP BY c.stay_id
)
 
SELECT
    c.subject_id,
    c.hadm_id,
    c.stay_id,
    c.intime,
    c.outtime,
    c.admittime,
    c.dischtime,
    c.landmark_time,
 
    
    c.laxative_use_postaki_24h,
    c.first_laxative_time,
    c.first_laxative_name,
    c.laxative_class,
 
    
    CAST(CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (c.outtime)::timestamp) - date_trunc('minute', (c.intime)::timestamp))) / 60 AS bigint) / 1440.0 AS DECIMAL(10,2)) AS los_icu_days,
    CAST(CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (c.dischtime)::timestamp) - date_trunc('minute', (c.admittime)::timestamp))) / 60 AS bigint) / 1440.0 AS DECIMAL(10,2)) AS los_hosp_days,
 
    
    dx.death_time_proxy,
 
    
    CASE
        WHEN dx.death_time_proxy IS NOT NULL
         AND dx.death_time_proxy > c.landmark_time
         AND dx.death_time_proxy <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
        THEN 1 ELSE 0
    END AS death_30d,
 
    
    CASE
        WHEN dx.death_time_proxy IS NOT NULL
         AND dx.death_time_proxy > c.landmark_time
         AND dx.death_time_proxy <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
        THEN 1 ELSE 0
    END AS death_90d,
 
    
    CAST(
        CASE
            WHEN dx.death_time_proxy IS NOT NULL
             AND dx.death_time_proxy > c.landmark_time
             AND dx.death_time_proxy <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
            THEN CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (dx.death_time_proxy)::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0
            ELSE NULL
        END
    AS DECIMAL(10,4)) AS death_30d_time_from_landmark,
 
    CAST(
        CASE
            WHEN dx.death_time_proxy IS NOT NULL
             AND dx.death_time_proxy > c.landmark_time
             AND dx.death_time_proxy <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
            THEN CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (dx.death_time_proxy)::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0
            ELSE NULL
        END
    AS DECIMAL(10,4)) AS death_90d_time_from_landmark,
 
    
    CAST(
        CASE
            WHEN dx.death_time_proxy IS NOT NULL
             AND dx.death_time_proxy > c.landmark_time
             AND dx.death_time_proxy <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
            THEN CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (dx.death_time_proxy)::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0
            ELSE CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (((c.landmark_time) + (30) * INTERVAL '1 day'))::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0 
        END
    AS DECIMAL(10,4)) AS followup_30d_from_landmark,
 
    CAST(
        CASE
            WHEN dx.death_time_proxy IS NOT NULL
             AND dx.death_time_proxy > c.landmark_time
             AND dx.death_time_proxy <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
            THEN CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (dx.death_time_proxy)::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0
            ELSE CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (((c.landmark_time) + (90) * INTERVAL '1 day'))::timestamp) - date_trunc('minute', (c.landmark_time)::timestamp))) / 60 AS bigint) / 1440.0 
        END
    AS DECIMAL(10,4)) AS followup_90d_from_landmark,
 
    
    CASE WHEN r30.first_rrt_time_30 IS NOT NULL THEN 1 ELSE 0 END AS new_krt_30d,
    CASE WHEN r90.first_rrt_time_90 IS NOT NULL THEN 1 ELSE 0 END AS new_krt_90d,
 
    
    CASE
        WHEN b.base_creat IS NOT NULL
         AND l30.valuenum IS NOT NULL
         AND l30.valuenum >= 2.0 * b.base_creat
        THEN 1 ELSE 0
    END AS prd_30d,
 
    CASE
        WHEN b.base_creat IS NOT NULL
         AND l90.valuenum IS NOT NULL
         AND l90.valuenum >= 2.0 * b.base_creat
        THEN 1 ELSE 0
    END AS prd_90d,
 
    
    CASE
        WHEN (
            dx.death_time_proxy IS NOT NULL
            AND dx.death_time_proxy > c.landmark_time
            AND dx.death_time_proxy <= ((c.landmark_time) + (30) * INTERVAL '1 day') 
        ) THEN 1
        WHEN r30.first_rrt_time_30 IS NOT NULL THEN 1
        WHEN (
            b.base_creat IS NOT NULL
            AND l30.valuenum IS NOT NULL
            AND l30.valuenum >= 2.0 * b.base_creat
        ) THEN 1
        ELSE 0
    END AS make30,
 
    CASE
        WHEN (
            dx.death_time_proxy IS NOT NULL
            AND dx.death_time_proxy > c.landmark_time
            AND dx.death_time_proxy <= ((c.landmark_time) + (90) * INTERVAL '1 day') 
        ) THEN 1
        WHEN r90.first_rrt_time_90 IS NOT NULL THEN 1
        WHEN (
            b.base_creat IS NOT NULL
            AND l90.valuenum IS NOT NULL
            AND l90.valuenum >= 2.0 * b.base_creat
        ) THEN 1
        ELSE 0
    END AS make90,
 
       
    pat.dod,
    r30.first_rrt_time_30,
    r90.first_rrt_time_90,
    b.base_creat,
    l30.charttime AS last_creat_time_30,
    l30.valuenum  AS last_creat_value_30,
    l90.charttime AS last_creat_time_90,
    l90.valuenum  AS last_creat_value_90
 
INTO TEMP TABLE pg_temp.prp_outcome_make_lm_aki24h
FROM pg_temp.prp_cohort_lax_lm_aki24h c
INNER JOIN mimiciv_hosp.patients pat
    ON c.subject_id = pat.subject_id
CROSS JOIN LATERAL (
    SELECT
        CASE
            WHEN pat.dod IS NOT NULL
            THEN ((CAST(CAST(pat.dod AS date) AS timestamp)) + (86399) * INTERVAL '1 second')
            ELSE NULL
        END AS death_time_proxy
) dx
LEFT JOIN base_cr b
    ON c.stay_id = b.stay_id
LEFT JOIN last_cr_30 l30
    ON c.stay_id = l30.stay_id
   AND l30.rn = 1
LEFT JOIN last_cr_90 l90
    ON c.stay_id = l90.stay_id
   AND l90.rn = 1
LEFT JOIN rrt_30 r30
    ON c.stay_id = r30.stay_id
LEFT JOIN rrt_90 r90
    ON c.stay_id = r90.stay_id;
CREATE INDEX ON pg_temp.prp_outcome_make_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_outcome_make_lm_aki24h;

-- STEP 13: sepsis_postaki24h; source batch 45
SELECT
    c.stay_id,
    MIN(s.suspected_infection_time) AS sepsis_onset_time
INTO TEMP TABLE pg_temp.prp_sepsis_postaki24h
FROM pg_temp.prp_cohort_lax_lm_aki24h c
INNER JOIN mimiciv_derived.sepsis3 s
    ON c.stay_id = s.stay_id
WHERE
    s.suspected_infection_time > c.landmark_time
    AND s.suspected_infection_time <= c.dischtime
GROUP BY c.stay_id;
CREATE INDEX ON pg_temp.prp_sepsis_postaki24h (stay_id);
ANALYZE pg_temp.prp_sepsis_postaki24h;

-- STEP 14: bowel_sound_recovery_aki24h; source batch 48
WITH bowel_raw AS (
    SELECT
        c.stay_id,
        c.subject_id,
        c.hadm_id,
        c.intime,
        c.outtime,
        ce.charttime,
        ce.itemid,
        CAST(di.label AS text) AS item_label,
        LTRIM(RTRIM(LOWER(COALESCE(CAST(ce.value AS text), '')))) AS value_lc
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    INNER JOIN mimiciv_icu.chartevents ce
        ON c.stay_id = ce.stay_id
    INNER JOIN mimiciv_icu.d_items di
        ON ce.itemid = di.itemid
    WHERE
        ce.itemid = 224004
        AND ce.charttime >= c.intime
        AND ce.charttime <= c.outtime
        AND ce.value IS NOT NULL
),

bowel_valid AS (
    SELECT
        stay_id,
        subject_id,
        hadm_id,
        intime,
        outtime,
        charttime,
        itemid,
        item_label,
        value_lc,
        CASE
            WHEN value_lc = 'present'     THEN 'present'
            WHEN value_lc = 'hypoactive'  THEN 'hypoactive'
            WHEN value_lc = 'absent'      THEN 'absent'
            WHEN value_lc = 'hyperactive' THEN 'hyperactive'
            ELSE NULL
        END AS bowel_status
    FROM bowel_raw
    WHERE value_lc IN ('present', 'hypoactive', 'absent', 'hyperactive')
),

baseline_bowel AS (
    SELECT
        stay_id,
        charttime AS baseline_bowel_time,
        item_label AS baseline_bowel_label,
        value_lc AS baseline_bowel_value,
        bowel_status AS baseline_bowel_status,
        ROW_NUMBER() OVER (
            PARTITION BY stay_id
            ORDER BY charttime ASC, itemid ASC
        ) AS rn
    FROM bowel_valid
),

end_bowel AS (
    SELECT
        stay_id,
        charttime AS end_bowel_time,
        item_label AS end_bowel_label,
        value_lc AS end_bowel_value,
        bowel_status AS end_bowel_status,
        ROW_NUMBER() OVER (
            PARTITION BY stay_id
            ORDER BY charttime DESC, itemid DESC
        ) AS rn
    FROM bowel_valid
)

SELECT
    c.stay_id,
    c.subject_id,
    c.hadm_id,
    c.intime,
    c.outtime,

    b.baseline_bowel_time,
    b.baseline_bowel_label,
    b.baseline_bowel_value,
    b.baseline_bowel_status,

    e.end_bowel_time,
    e.end_bowel_label,
    e.end_bowel_value,
    e.end_bowel_status,

    
    CASE
        WHEN b.baseline_bowel_status IN ('present', 'hyperactive') THEN NULL
        WHEN b.baseline_bowel_status IN ('hypoactive', 'absent')
         AND e.end_bowel_status IN ('present', 'hyperactive') THEN 1
        WHEN b.baseline_bowel_status IN ('hypoactive', 'absent')
         AND e.end_bowel_status IN ('hypoactive', 'absent') THEN 0
        ELSE NULL
    END AS bowel_sound_recovery,

    
    CASE
        WHEN b.baseline_bowel_status IN ('present', 'hyperactive') THEN NULL
        WHEN b.baseline_bowel_status IN ('hypoactive', 'absent')
         AND e.end_bowel_status IN ('hypoactive', 'absent') THEN 1
        WHEN b.baseline_bowel_status IN ('hypoactive', 'absent')
         AND e.end_bowel_status IN ('present', 'hyperactive') THEN 0
        ELSE NULL
    END AS unrecovered_bowel_sounds

INTO TEMP TABLE pg_temp.prp_bowel_sound_recovery_aki24h
FROM pg_temp.prp_cohort_lax_lm_aki24h c
LEFT JOIN baseline_bowel b
    ON c.stay_id = b.stay_id
   AND b.rn = 1
LEFT JOIN end_bowel e
    ON c.stay_id = e.stay_id
   AND e.rn = 1;
CREATE INDEX ON pg_temp.prp_bowel_sound_recovery_aki24h (stay_id);
ANALYZE pg_temp.prp_bowel_sound_recovery_aki24h;

-- STEP 15: analysis_outcomes_lm_aki24h; source batch 54
SELECT
    m.*,

    
    CASE WHEN cdi.stay_id IS NOT NULL THEN 1 ELSE 0 END AS cdi_postaki24h,
    cdi.cdi_onset_time,

    
    CASE WHEN s.stay_id IS NOT NULL THEN 1 ELSE 0 END AS sepsis_postaki24h,
    s.sepsis_onset_time,

    
    b.baseline_bowel_time,
    b.baseline_bowel_label,
    b.baseline_bowel_value,
    b.baseline_bowel_status,

    b.end_bowel_time,
    b.end_bowel_label,
    b.end_bowel_value,
    b.end_bowel_status,

    CASE 
        WHEN b.bowel_sound_recovery = 1 THEN 1
        WHEN b.bowel_sound_recovery = 0 THEN 0
        ELSE NULL
    END AS bowel_sound_recovery

INTO TEMP TABLE pg_temp.prp_analysis_outcomes_lm_aki24h
FROM pg_temp.prp_outcome_make_lm_aki24h m
LEFT JOIN pg_temp.prp_cdi_outcome_postaki24h cdi
    ON m.stay_id = cdi.stay_id
LEFT JOIN pg_temp.prp_sepsis_postaki24h s
    ON m.stay_id = s.stay_id
LEFT JOIN pg_temp.prp_bowel_sound_recovery_aki24h b
    ON m.stay_id = b.stay_id;
CREATE INDEX ON pg_temp.prp_analysis_outcomes_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_analysis_outcomes_lm_aki24h;

-- STEP 16: comorb_hadm_lm_aki24h; source batch 57
WITH hadm_base AS (
    SELECT DISTINCT hadm_id
    FROM pg_temp.prp_cohort_lax_lm_aki24h
    WHERE hadm_id IS NOT NULL
),
dx AS (
    SELECT
        b.hadm_id,
        d.icd_version,
        d.icd_code
    FROM hadm_base b
    LEFT JOIN mimiciv_hosp.diagnoses_icd d
        ON b.hadm_id = d.hadm_id
)
SELECT
    hadm_id,

    
    MAX(CASE
        WHEN icd_version = 9 AND (
               icd_code LIKE '428%'
            OR icd_code LIKE '40201%' OR icd_code LIKE '40211%' OR icd_code LIKE '40291%'
            OR icd_code LIKE '40401%' OR icd_code LIKE '40403%'
            OR icd_code LIKE '40411%' OR icd_code LIKE '40413%'
            OR icd_code LIKE '40491%' OR icd_code LIKE '40493%'
        ) THEN 1
        WHEN icd_version = 10 AND (
               icd_code LIKE 'I50%'
            OR icd_code LIKE 'I110%'
            OR icd_code LIKE 'I130%'
            OR icd_code LIKE 'I132%'
        ) THEN 1
        ELSE 0
    END) AS congestive_heart_failure,

    
    MAX(CASE
        WHEN icd_version = 9 AND (
               icd_code LIKE '570%'
            OR icd_code LIKE '571%'
            OR icd_code LIKE '5722%' OR icd_code LIKE '5723%'
            OR icd_code LIKE '5724%' OR icd_code LIKE '5728%'
            OR icd_code LIKE '4560%' OR icd_code LIKE '4561%' OR icd_code LIKE '4562%'
        ) THEN 1
        WHEN icd_version = 10 AND (
               icd_code LIKE 'K70%'
            OR icd_code LIKE 'K71%'
            OR icd_code LIKE 'K72%'
            OR icd_code LIKE 'K73%'
            OR icd_code LIKE 'K74%'
            OR icd_code LIKE 'K760%' OR icd_code LIKE 'K762%' OR icd_code LIKE 'K763%'
            OR icd_code LIKE 'K764%' OR icd_code LIKE 'K765%' OR icd_code LIKE 'K766%'
            OR icd_code LIKE 'K767%' OR icd_code LIKE 'K768%' OR icd_code LIKE 'K769%'
            OR icd_code LIKE 'I85%'
        ) THEN 1
        ELSE 0
    END) AS liver_disease,

    
    MAX(CASE
        WHEN icd_version = 9  AND icd_code LIKE '250%' THEN 1
        WHEN icd_version = 10 AND (
               icd_code LIKE 'E10%'
            OR icd_code LIKE 'E11%'
            OR icd_code LIKE 'E12%'
            OR icd_code LIKE 'E13%'
            OR icd_code LIKE 'E14%'
        ) THEN 1
        ELSE 0
    END) AS diabetes,

    
    MAX(CASE
        WHEN icd_version = 9 AND (
               icd_code LIKE '140%' OR icd_code LIKE '141%' OR icd_code LIKE '142%'
            OR icd_code LIKE '143%' OR icd_code LIKE '144%' OR icd_code LIKE '145%'
            OR icd_code LIKE '146%' OR icd_code LIKE '147%' OR icd_code LIKE '148%'
            OR icd_code LIKE '149%' OR icd_code LIKE '150%' OR icd_code LIKE '151%'
            OR icd_code LIKE '152%' OR icd_code LIKE '153%' OR icd_code LIKE '154%'
            OR icd_code LIKE '155%' OR icd_code LIKE '156%' OR icd_code LIKE '157%'
            OR icd_code LIKE '158%' OR icd_code LIKE '159%' OR icd_code LIKE '160%'
            OR icd_code LIKE '161%' OR icd_code LIKE '162%' OR icd_code LIKE '163%'
            OR icd_code LIKE '164%' OR icd_code LIKE '165%' OR icd_code LIKE '170%'
            OR icd_code LIKE '171%' OR icd_code LIKE '172%'
            OR icd_code LIKE '174%' OR icd_code LIKE '175%' OR icd_code LIKE '176%'
            OR icd_code LIKE '179%' OR icd_code LIKE '180%' OR icd_code LIKE '181%'
            OR icd_code LIKE '182%' OR icd_code LIKE '183%' OR icd_code LIKE '184%'
            OR icd_code LIKE '185%' OR icd_code LIKE '186%' OR icd_code LIKE '187%'
            OR icd_code LIKE '188%' OR icd_code LIKE '189%' OR icd_code LIKE '190%'
            OR icd_code LIKE '191%' OR icd_code LIKE '192%' OR icd_code LIKE '193%'
            OR icd_code LIKE '194%' OR icd_code LIKE '195%'
            OR icd_code LIKE '200%' OR icd_code LIKE '201%' OR icd_code LIKE '202%'
            OR icd_code LIKE '203%' OR icd_code LIKE '204%' OR icd_code LIKE '205%'
            OR icd_code LIKE '206%' OR icd_code LIKE '207%' OR icd_code LIKE '208%'
        ) THEN 1
        WHEN icd_version = 10 AND icd_code LIKE 'C%' THEN 1
        ELSE 0
    END) AS malignant_cancer,

    
    MAX(CASE
        WHEN icd_version = 9 AND (
               icd_code LIKE '401%'
            OR icd_code LIKE '402%'
            OR icd_code LIKE '403%'
            OR icd_code LIKE '404%'
            OR icd_code LIKE '405%'
        ) THEN 1
        WHEN icd_version = 10 AND (
               icd_code LIKE 'I10%'
            OR icd_code LIKE 'I11%'
            OR icd_code LIKE 'I12%'
            OR icd_code LIKE 'I13%'
            OR icd_code LIKE 'I15%'
        ) THEN 1
        ELSE 0
    END) AS hypertension

INTO TEMP TABLE pg_temp.prp_comorb_hadm_lm_aki24h
FROM dx
GROUP BY hadm_id;
CREATE INDEX ON pg_temp.prp_comorb_hadm_lm_aki24h (hadm_id);
ANALYZE pg_temp.prp_comorb_hadm_lm_aki24h;

-- STEP 17: temp_cci_hadm; source batch 60
SELECT b.hadm_id,
 MAX(CAST(ch.charlson_comorbidity_index AS double precision)) AS cci
INTO TEMP TABLE pg_temp.prp_temp_cci_hadm
FROM (SELECT DISTINCT hadm_id FROM pg_temp.prp_cohort_lax_lm_aki24h
 WHERE hadm_id IS NOT NULL) b
LEFT JOIN mimiciv_derived.charlson ch ON b.hadm_id=ch.hadm_id
GROUP BY b.hadm_id;
CREATE INDEX ON pg_temp.prp_temp_cci_hadm (hadm_id);
ANALYZE pg_temp.prp_temp_cci_hadm;

-- STEP 18: temp_sofa_pre_aki24h; source batch 63
SELECT c.stay_id,
 MAX(CAST(s.sofa_24hours AS double precision)) AS sofa_pre_aki24h_max
INTO TEMP TABLE pg_temp.prp_temp_sofa_pre_aki24h
FROM pg_temp.prp_cohort_lax_lm_aki24h c
CROSS JOIN LATERAL (
 SELECT CASE WHEN ((c.aki_onset_time) + (-24) * INTERVAL '1 hour') <
 CASE WHEN c.admittime <= c.intime THEN c.admittime ELSE c.intime END
 THEN CASE WHEN c.admittime <= c.intime THEN c.admittime ELSE c.intime END
 ELSE ((c.aki_onset_time) + (-24) * INTERVAL '1 hour') END AS pre_aki24h_cov_start,
 c.aki_onset_time AS pre_aki24h_cov_end
) w
INNER JOIN mimiciv_derived.sofa s ON c.stay_id=s.stay_id
 AND s.endtime >= w.pre_aki24h_cov_start AND s.endtime < w.pre_aki24h_cov_end
GROUP BY c.stay_id;
CREATE INDEX ON pg_temp.prp_temp_sofa_pre_aki24h (stay_id);
ANALYZE pg_temp.prp_temp_sofa_pre_aki24h;

-- STEP 19: covariates_pre_aki24h_lm_aki24h; source batch 66
WITH base AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.intime,
        c.outtime,
        c.admittime,
        c.dischtime,
        c.aki_onset_time,
        c.landmark_time,

        c.laxative_use_postaki_24h,
        c.first_laxative_time,
        c.first_laxative_name,
        c.laxative_class,

        CASE
    WHEN ((c.aki_onset_time) + (-24) * INTERVAL '1 hour') <
         CASE
             WHEN c.admittime <= c.intime THEN c.admittime
             ELSE c.intime
         END
    THEN
         CASE
             WHEN c.admittime <= c.intime THEN c.admittime
             ELSE c.intime
         END
    ELSE ((c.aki_onset_time) + (-24) * INTERVAL '1 hour')
END AS pre_aki24h_cov_start,

        c.aki_onset_time AS pre_aki24h_cov_end

    FROM pg_temp.prp_cohort_lax_lm_aki24h c
),

demo AS (
    SELECT
        b.stay_id,
        CAST(p.anchor_age + (CAST(EXTRACT(YEAR FROM (a.admittime)) AS integer) - p.anchor_year) AS INT) AS age,
        p.gender AS sex,
        a.race
    FROM base b
    INNER JOIN mimiciv_hosp.admissions a
        ON b.hadm_id = a.hadm_id
    INNER JOIN mimiciv_hosp.patients p
        ON b.subject_id = p.subject_id
),

aki_stage_onset AS (
    SELECT
        b.stay_id,
        MAX(k.aki_stage) AS aki_stage_at_onset
    FROM base b
    INNER JOIN mimiciv_derived.kdigo_stages k
        ON b.stay_id = k.stay_id
       AND k.charttime = b.aki_onset_time
       AND k.aki_stage >= 1
    GROUP BY b.stay_id
),

saps AS (
    SELECT
        b.stay_id,
        MAX(CAST(s.sapsii AS double precision)) AS sapsii_admission
    FROM base b
    LEFT JOIN mimiciv_derived.sapsii s
        ON b.stay_id = s.stay_id
    GROUP BY b.stay_id
),

mv_pre_aki24h AS (
    SELECT
        b.stay_id,
        CASE
            WHEN MAX(
                CASE
                    WHEN v.stay_id IS NOT NULL
                     AND v.starttime <  b.pre_aki24h_cov_end
                     AND COALESCE(v.endtime, v.starttime) > b.pre_aki24h_cov_start
                     AND v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
                    THEN 1 ELSE 0
                END
            ) = 1 THEN 1 ELSE 0
        END AS mech_vent_pre_aki24h
    FROM base b
    LEFT JOIN mimiciv_derived.ventilation v
        ON b.stay_id = v.stay_id
    GROUP BY b.stay_id
),

vaso_src AS (
    SELECT
        b.stay_id,
        LOWER(CAST(COALESCE(di.label, '') AS text)) AS item_label
    FROM base b
    INNER JOIN mimiciv_icu.inputevents ie
        ON b.stay_id = ie.stay_id
       AND ie.starttime <  b.pre_aki24h_cov_end
       AND COALESCE(ie.endtime, ie.starttime) > b.pre_aki24h_cov_start
    INNER JOIN mimiciv_icu.d_items di
        ON ie.itemid = di.itemid
),

vaso_pre_aki24h AS (
    SELECT
        v.stay_id,
        1 AS vaso_any_pre_aki24h
    FROM vaso_src v
    WHERE v.item_label LIKE '%norepinephrine%'
       OR v.item_label LIKE '%epinephrine%'
       OR v.item_label LIKE '%phenylephrine%'
       OR v.item_label LIKE '%vasopressin%'
       OR v.item_label LIKE '%dopamine%'
    GROUP BY v.stay_id
),

een_src AS (
    SELECT
        b.stay_id,
        LOWER(CAST(COALESCE(di.label, '') AS text)) AS item_label
    FROM base b
    INNER JOIN mimiciv_icu.inputevents ie
        ON b.stay_id = ie.stay_id
       AND ie.starttime <  b.pre_aki24h_cov_end
       AND COALESCE(ie.endtime, ie.starttime) > b.pre_aki24h_cov_start
    LEFT JOIN mimiciv_icu.d_items di
        ON ie.itemid = di.itemid
),

een_pre_aki24h AS (
    SELECT
        e.stay_id,
        1 AS enteral_nutrition_pre_aki24h
    FROM een_src e
    WHERE e.item_label LIKE '%enteral%'
       OR e.item_label LIKE '%tube feed%'
       OR e.item_label LIKE '%nutren%'
       OR e.item_label LIKE '%jevity%'
       OR e.item_label LIKE '%nepro%'
       OR e.item_label LIKE '%pivot%'
       OR e.item_label LIKE '%peptamen%'
       OR e.item_label LIKE '%osmolite%'
       OR e.item_label LIKE '%pulmocare%'
       OR e.item_label LIKE '%promote%'
    GROUP BY e.stay_id
),

lab_raw AS (
    SELECT
        b.stay_id,
        le.charttime,
        le.itemid,
        LOWER(CAST(COALESCE(dl.label, '') AS text)) AS label,
        le.valuenum
    FROM base b
    INNER JOIN mimiciv_hosp.labevents le
        ON b.hadm_id = le.hadm_id
       AND le.charttime >= b.pre_aki24h_cov_start
       AND le.charttime <  b.pre_aki24h_cov_end
    INNER JOIN mimiciv_hosp.d_labitems dl
        ON le.itemid = dl.itemid
    WHERE le.valuenum IS NOT NULL
      AND (
            LOWER(CAST(COALESCE(dl.label, '') AS text)) IN ('white blood cells', 'wbc')
         OR LOWER(CAST(COALESCE(dl.label, '') AS text)) = 'hemoglobin'
         OR LOWER(CAST(COALESCE(dl.label, '') AS text)) IN ('platelet count', 'platelets')
         OR LOWER(CAST(COALESCE(dl.label, '') AS text)) = 'creatinine'
      )
),

baseline_creat_first AS (
    SELECT
        x.stay_id,
        x.valuenum AS baseline_creatinine_pre_aki24h_first
    FROM (
        SELECT
            lr.stay_id,
            lr.valuenum,
            ROW_NUMBER() OVER (
                PARTITION BY lr.stay_id
                ORDER BY lr.charttime ASC, lr.itemid ASC
            ) AS rn
        FROM lab_raw lr
        WHERE lr.label = 'creatinine'
    ) x
    WHERE x.rn = 1
),

lab_extreme AS (
    SELECT
        lr.stay_id,

        AVG(CASE
                WHEN lr.label IN ('white blood cells', 'wbc')
                THEN lr.valuenum
            END) AS wbc_pre_aki24h_mean,

        AVG(CASE
                WHEN lr.label = 'creatinine'
                THEN lr.valuenum
            END) AS creatinine_pre_aki24h_mean,

        AVG(CASE
WHEN lr.label IN ('platelet count', 'platelets')
THEN lr.valuenum
END) AS platelet_pre_aki24h_mean,

        AVG(CASE
                WHEN lr.label = 'hemoglobin'
                THEN lr.valuenum
            END) AS hemoglobin_pre_aki24h_mean

    FROM lab_raw lr
    GROUP BY lr.stay_id
),

vital_src AS (
    SELECT
        b.stay_id,
        ce.charttime,
        ce.itemid,
        ce.valuenum,
        LOWER(CAST(COALESCE(di.label, '') AS text)) AS item_label
    FROM base b
    INNER JOIN mimiciv_icu.chartevents ce
        ON b.stay_id = ce.stay_id
       AND ce.charttime >= b.pre_aki24h_cov_start
       AND ce.charttime <  b.pre_aki24h_cov_end
    INNER JOIN mimiciv_icu.d_items di
        ON ce.itemid = di.itemid
    WHERE ce.valuenum IS NOT NULL
),

vital_mean AS (
    SELECT
        v.stay_id,

        
        AVG(CASE
            WHEN v.item_label LIKE '%temperature%'
             AND v.item_label LIKE '%fahrenheit%'
             AND v.valuenum BETWEEN 77 AND 113
            THEN (v.valuenum - 32.0) * 5.0 / 9.0

            WHEN (
                    v.item_label LIKE '%temperature%'
                 OR v.item_label LIKE '%temp%'
                 )
             AND v.item_label NOT LIKE '%fahrenheit%'
             AND v.valuenum BETWEEN 25 AND 45
            THEN v.valuenum
        END) AS temperature_pre_aki24h_mean,

        AVG(CASE
            WHEN (
                    v.item_label LIKE '%heart rate%'
                 OR v.item_label = 'heart rate'
                 )
             AND v.valuenum BETWEEN 20 AND 250
            THEN v.valuenum
        END) AS heart_rate_pre_aki24h_mean,

        AVG(CASE
            WHEN (
                    v.item_label LIKE '%spo2%'
                 OR v.item_label LIKE '%o2 saturation%'
                 OR v.item_label LIKE '%oxygen saturation%'
                 OR v.item_label LIKE '%pulseox%'
                 )
             AND v.valuenum BETWEEN 50 AND 100
            THEN v.valuenum
        END) AS spo2_pre_aki24h_mean,

        AVG(CASE
            WHEN (
                    v.item_label LIKE '%mean bp%'
                 OR v.item_label LIKE '%mean blood pressure%'
                 OR v.item_label LIKE '%arterial blood pressure mean%'
                 OR v.item_label LIKE '%arterial bp mean%'
                 OR v.item_label LIKE '%non invasive blood pressure mean%'
                 OR v.item_label LIKE '%non-invasive blood pressure mean%'
                 OR v.item_label LIKE '%nbp mean%'
                 )
             AND v.valuenum BETWEEN 20 AND 200
            THEN v.valuenum
        END) AS mbp_pre_aki24h_mean

    FROM vital_src v
    GROUP BY v.stay_id
),

comorb AS (
    SELECT
        b.stay_id,
        COALESCE(c.congestive_heart_failure, 0) AS congestive_heart_failure,
        COALESCE(c.liver_disease, 0)            AS liver_disease,
        COALESCE(c.diabetes, 0)                 AS diabetes,
        COALESCE(c.malignant_cancer, 0)         AS malignant_cancer,
        COALESCE(c.hypertension, 0)             AS hypertension
    FROM base b
    LEFT JOIN pg_temp.prp_comorb_hadm_lm_aki24h c
        ON b.hadm_id = c.hadm_id
),

ckd AS (
    SELECT
        b.stay_id,
        CASE
            WHEN MAX(
                CASE
                    WHEN d.icd_version = 9  AND d.icd_code LIKE '585%' THEN 1
                    WHEN d.icd_version = 10 AND d.icd_code LIKE 'N18%' THEN 1
                    ELSE 0
                END
            ) = 1 THEN 1 ELSE 0
        END AS ckd
    FROM base b
    LEFT JOIN mimiciv_hosp.diagnoses_icd d
        ON b.hadm_id = d.hadm_id
    GROUP BY b.stay_id
),

abx_src AS (
    SELECT
        b.stay_id,
        LOWER(CAST(COALESCE(pr.drug, '') AS text)) AS drug_name
    FROM base b
    INNER JOIN mimiciv_hosp.prescriptions pr
        ON b.hadm_id = pr.hadm_id
       AND pr.starttime <  b.pre_aki24h_cov_end
       AND COALESCE(pr.stoptime, pr.starttime) > b.pre_aki24h_cov_start
),

abx_pre_aki24h AS (
    SELECT
        a.stay_id,
        1 AS antibiotics_pre_aki24h
    FROM abx_src a
    WHERE a.drug_name LIKE '%cillin%'
       OR a.drug_name LIKE '%cef%'
       OR a.drug_name LIKE '%penem%'
       OR a.drug_name LIKE '%floxacin%'
       OR a.drug_name LIKE '%mycin%'
       OR a.drug_name LIKE '%cycline%'
       OR a.drug_name LIKE '%treonam%'
       OR a.drug_name LIKE '%linezolid%'
       OR a.drug_name LIKE '%metronidazole%'
       OR a.drug_name LIKE '%trimethoprim%'
       OR a.drug_name LIKE '%sulfamethoxazole%'
    GROUP BY a.stay_id
),

ppi_src AS (
    SELECT
        b.stay_id,
        LOWER(CAST(COALESCE(pr.drug, '') AS text)) AS drug_name
    FROM base b
    INNER JOIN mimiciv_hosp.prescriptions pr
        ON b.hadm_id = pr.hadm_id
       AND pr.starttime <  b.pre_aki24h_cov_end
       AND COALESCE(pr.stoptime, pr.starttime) > b.pre_aki24h_cov_start
),

ppi_pre_aki24h AS (
    SELECT
        p.stay_id,
        1 AS ppi_any_pre_aki24h
    FROM ppi_src p
    WHERE p.drug_name LIKE '%omeprazole%'
       OR p.drug_name LIKE '%pantoprazole%'
       OR p.drug_name LIKE '%lansoprazole%'
       OR p.drug_name LIKE '%esomeprazole%'
       OR p.drug_name LIKE '%rabeprazole%'
    GROUP BY p.stay_id
)

SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.intime,
    b.outtime,
    b.admittime,
    b.dischtime,
    b.aki_onset_time,
    b.landmark_time,
    b.pre_aki24h_cov_start,
    b.pre_aki24h_cov_end,

    
    b.laxative_use_postaki_24h,
    b.first_laxative_time,
    b.first_laxative_name,
    b.laxative_class,

    
    d.age,
    d.sex,
    d.race,

    
    a.aki_stage_at_onset,
    s.sapsii_admission,
    sf.sofa_pre_aki24h_max,

    
    COALESCE(mv.mech_vent_pre_aki24h, 0)         AS mech_vent_pre_aki24h,
    COALESCE(vs.vaso_any_pre_aki24h, 0)          AS vaso_any_pre_aki24h,
    COALESCE(en.enteral_nutrition_pre_aki24h, 0) AS enteral_nutrition_pre_aki24h,

    
    c.congestive_heart_failure,
    c.liver_disease,
    c.diabetes,
    c.malignant_cancer,
    c.hypertension,
    COALESCE(k.ckd, 0)  AS ckd,
    COALESCE(cc.cci, 0) AS cci,

    
    bcf.baseline_creatinine_pre_aki24h_first,
    l.wbc_pre_aki24h_mean,
    l.hemoglobin_pre_aki24h_mean,
    l.platelet_pre_aki24h_mean,
    l.creatinine_pre_aki24h_mean,

    
    vm.temperature_pre_aki24h_mean,
    vm.heart_rate_pre_aki24h_mean,
    vm.spo2_pre_aki24h_mean,
    vm.mbp_pre_aki24h_mean,

    
    COALESCE(ab.antibiotics_pre_aki24h, 0) AS antibiotics_pre_aki24h,
    COALESCE(pp.ppi_any_pre_aki24h, 0)     AS ppi_any_pre_aki24h

INTO TEMP TABLE pg_temp.prp_covariates_pre_aki24h_lm_aki24h
FROM base b
LEFT JOIN demo d
    ON b.stay_id = d.stay_id
LEFT JOIN aki_stage_onset a
    ON b.stay_id = a.stay_id
LEFT JOIN saps s
    ON b.stay_id = s.stay_id
LEFT JOIN pg_temp.prp_temp_sofa_pre_aki24h sf
    ON b.stay_id = sf.stay_id
LEFT JOIN mv_pre_aki24h mv
    ON b.stay_id = mv.stay_id
LEFT JOIN vaso_pre_aki24h vs
    ON b.stay_id = vs.stay_id
LEFT JOIN een_pre_aki24h en
    ON b.stay_id = en.stay_id
LEFT JOIN comorb c
    ON b.stay_id = c.stay_id
LEFT JOIN ckd k
    ON b.stay_id = k.stay_id
LEFT JOIN pg_temp.prp_temp_cci_hadm cc
    ON b.hadm_id = cc.hadm_id
LEFT JOIN baseline_creat_first bcf
    ON b.stay_id = bcf.stay_id
LEFT JOIN lab_extreme l
    ON b.stay_id = l.stay_id
LEFT JOIN vital_mean vm
    ON b.stay_id = vm.stay_id
LEFT JOIN abx_pre_aki24h ab
    ON b.stay_id = ab.stay_id
LEFT JOIN ppi_pre_aki24h pp
    ON b.stay_id = pp.stay_id;
CREATE INDEX ON pg_temp.prp_covariates_pre_aki24h_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_covariates_pre_aki24h_lm_aki24h;

-- STEP 20: icu_free_day30_lm_aki24h; source batch 71
WITH base AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.intime,
        c.outtime,
        c.landmark_time,

        
        ((c.landmark_time) + (30) * INTERVAL '1 day') AS day30_time,

        
        COALESCE(a.deathtime, p.dod) AS death_time
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    LEFT JOIN mimiciv_hosp.admissions a
        ON c.hadm_id = a.hadm_id
    LEFT JOIN mimiciv_hosp.patients p
        ON c.subject_id = p.subject_id
    WHERE c.landmark_time IS NOT NULL
),


all_icu_stays AS (
    SELECT
        b.subject_id,
        b.hadm_id,
        b.stay_id AS index_stay_id,
        b.landmark_time,
        b.day30_time,
        b.death_time,
        i.stay_id AS source_stay_id,
        i.intime  AS source_icu_intime,
        i.outtime AS source_icu_outtime
    FROM base b
    INNER JOIN mimiciv_icu.icustays i
        ON b.subject_id = i.subject_id
       AND b.hadm_id    = i.hadm_id
),


icu_overlap_each AS (
    SELECT
        s.index_stay_id AS stay_id,
        s.source_stay_id,
        s.source_icu_intime,
        s.source_icu_outtime,

        CASE
            WHEN s.source_icu_intime < s.day30_time
             AND COALESCE(s.source_icu_outtime, s.day30_time) > s.landmark_time
            THEN CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (CASE
                        WHEN COALESCE(s.source_icu_outtime, s.day30_time) < s.day30_time
                            THEN COALESCE(s.source_icu_outtime, s.day30_time)
                        ELSE s.day30_time
                    END)::timestamp) - date_trunc('minute', (CASE
                        WHEN s.source_icu_intime > s.landmark_time
                            THEN s.source_icu_intime
                        ELSE s.landmark_time
                    END)::timestamp))) / 60 AS bigint)
            ELSE 0
        END AS overlap_minutes
    FROM all_icu_stays s
),


icu_overlap_sum AS (
    SELECT
        stay_id,
        SUM(CASE WHEN overlap_minutes > 0 THEN overlap_minutes ELSE 0 END) AS icu_minutes_30
    FROM icu_overlap_each
    GROUP BY stay_id
)

SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.intime,
    b.outtime,
    b.landmark_time,
    b.day30_time,
    b.death_time,

    COALESCE(o.icu_minutes_30, 0) AS icu_minutes_30,

    CAST(COALESCE(o.icu_minutes_30, 0) / 1440.0 AS DECIMAL(10,2)) AS icu_days_30,

    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 1
        ELSE 0
    END AS death_within_30d,

    
    CAST(
        CASE
            WHEN b.death_time IS NOT NULL
             AND b.death_time < b.day30_time
            THEN 0.00
            ELSE
                CASE
                    WHEN 30.0 - (COALESCE(o.icu_minutes_30, 0) / 1440.0) < 0
                    THEN 0.00
                    ELSE 30.0 - (COALESCE(o.icu_minutes_30, 0) / 1440.0)
                END
        END
        AS DECIMAL(10,2)
    ) AS icu_free_days_30,

    
    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 0
        ELSE
            CASE
                WHEN 30 - FLOOR(COALESCE(o.icu_minutes_30, 0) / 1440.0) < 0
                THEN 0
                ELSE 30 - FLOOR(COALESCE(o.icu_minutes_30, 0) / 1440.0)
            END
    END AS icu_free_days_30_int

INTO TEMP TABLE pg_temp.prp_icu_free_day30_lm_aki24h
FROM base b
LEFT JOIN icu_overlap_sum o
    ON b.stay_id = o.stay_id;
CREATE INDEX ON pg_temp.prp_icu_free_day30_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_icu_free_day30_lm_aki24h;

-- STEP 21: vasopressor_free_day30_lm_aki24h; source batch 77
WITH base AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.intime,
        c.outtime,
        c.landmark_time,
        ((c.landmark_time) + (30) * INTERVAL '1 day') AS day30_time,
        COALESCE(a.deathtime, p.dod) AS death_time
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    LEFT JOIN mimiciv_hosp.admissions a
        ON c.hadm_id = a.hadm_id
    LEFT JOIN mimiciv_hosp.patients p
        ON c.subject_id = p.subject_id
    WHERE c.landmark_time IS NOT NULL
),


vaso_items AS (
    SELECT
        di.itemid,
        CAST(di.label AS text) AS item_label
    FROM mimiciv_icu.d_items di
    WHERE
        LOWER(CAST(di.label AS text)) LIKE '%norepinephrine%'
        OR LOWER(CAST(di.label AS text)) LIKE '%epinephrine%'
        OR LOWER(CAST(di.label AS text)) LIKE '%phenylephrine%'
        OR LOWER(CAST(di.label AS text)) LIKE '%vasopressin%'
        OR LOWER(CAST(di.label AS text)) LIKE '%dopamine%'
),


all_icu_stays AS (
    SELECT
        b.subject_id,
        b.hadm_id,
        b.stay_id AS index_stay_id,
        b.landmark_time,
        b.day30_time,
        b.death_time,
        i.stay_id AS source_stay_id
    FROM base b
    INNER JOIN mimiciv_icu.icustays i
        ON b.subject_id = i.subject_id
       AND b.hadm_id    = i.hadm_id
),


vaso_raw AS (
    SELECT
        s.index_stay_id AS stay_id,
        s.source_stay_id,
        vi.itemid,
        vi.item_label,
        ie.starttime,
        COALESCE(ie.endtime, ie.starttime) AS endtime
    FROM all_icu_stays s
    INNER JOIN mimiciv_icu.inputevents ie
        ON s.source_stay_id = ie.stay_id
    INNER JOIN vaso_items vi
        ON ie.itemid = vi.itemid
    WHERE
        ie.starttime IS NOT NULL
        AND COALESCE(ie.endtime, ie.starttime) > s.landmark_time
        AND ie.starttime < s.day30_time
),


vaso_clip AS (
    SELECT
        r.stay_id,
        r.source_stay_id,
        r.itemid,
        r.item_label,
        CASE
            WHEN r.starttime > b.landmark_time THEN r.starttime
            ELSE b.landmark_time
        END AS start_clip,
        CASE
            WHEN r.endtime < b.day30_time THEN r.endtime
            ELSE b.day30_time
        END AS end_clip
    FROM vaso_raw r
    INNER JOIN base b
        ON r.stay_id = b.stay_id
),


vaso_valid AS (
    SELECT
        stay_id,
        source_stay_id,
        itemid,
        item_label,
        start_clip,
        end_clip
    FROM vaso_clip
    WHERE end_clip > start_clip
),


vaso_with_prevmax AS (
    SELECT
        stay_id,
        source_stay_id,
        itemid,
        item_label,
        start_clip,
        end_clip,
        MAX(end_clip) OVER (
            PARTITION BY stay_id
            ORDER BY start_clip, end_clip
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS prev_max_end
    FROM vaso_valid
),


vaso_flag AS (
    SELECT
        stay_id,
        source_stay_id,
        itemid,
        item_label,
        start_clip,
        end_clip,
        CASE
            WHEN prev_max_end IS NULL THEN 1
            WHEN start_clip > prev_max_end THEN 1
            ELSE 0
        END AS new_island
    FROM vaso_with_prevmax
),


vaso_island AS (
    SELECT
        stay_id,
        source_stay_id,
        itemid,
        item_label,
        start_clip,
        end_clip,
        SUM(new_island) OVER (
            PARTITION BY stay_id
            ORDER BY start_clip, end_clip
            ROWS UNBOUNDED PRECEDING
        ) AS island_id
    FROM vaso_flag
),


vaso_merged AS (
    SELECT
        stay_id,
        island_id,
        MIN(start_clip) AS merged_start,
        MAX(end_clip)   AS merged_end
    FROM vaso_island
    GROUP BY
        stay_id,
        island_id
),


vaso_sum AS (
    SELECT
        stay_id,
        SUM(CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (merged_end)::timestamp) - date_trunc('minute', (merged_start)::timestamp))) / 60 AS bigint)) AS vaso_minutes_30
    FROM vaso_merged
    GROUP BY stay_id
)

SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.intime,
    b.outtime,
    b.landmark_time,
    b.day30_time,
    b.death_time,

    COALESCE(v.vaso_minutes_30, 0) AS vaso_minutes_30,
    CAST(COALESCE(v.vaso_minutes_30, 0) / 1440.0 AS DECIMAL(10,2)) AS vaso_days_30,

    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 1
        ELSE 0
    END AS death_within_30d,

    
    CAST(
        CASE
            WHEN b.death_time IS NOT NULL
             AND b.death_time < b.day30_time
            THEN 0.00
            ELSE
                CASE
                    WHEN 30.0 - (COALESCE(v.vaso_minutes_30, 0) / 1440.0) < 0
                    THEN 0.00
                    ELSE 30.0 - (COALESCE(v.vaso_minutes_30, 0) / 1440.0)
                END
        END
        AS DECIMAL(10,2)
    ) AS vasopressor_free_days_30,

    
    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 0
        ELSE
            CASE
                WHEN 30 - FLOOR(COALESCE(v.vaso_minutes_30, 0) / 1440.0) < 0
                THEN 0
                ELSE 30 - FLOOR(COALESCE(v.vaso_minutes_30, 0) / 1440.0)
            END
    END AS vasopressor_free_days_30_int

INTO TEMP TABLE pg_temp.prp_vasopressor_free_day30_lm_aki24h
FROM base b
LEFT JOIN vaso_sum v
    ON b.stay_id = v.stay_id;
CREATE INDEX ON pg_temp.prp_vasopressor_free_day30_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_vasopressor_free_day30_lm_aki24h;

-- STEP 22: ventilator_free_day30_lm_aki24h; source batch 83
WITH base AS (
    SELECT
        c.subject_id,
        c.hadm_id,
        c.stay_id,
        c.intime,
        c.outtime,
        c.landmark_time,
        ((c.landmark_time) + (30) * INTERVAL '1 day') AS day30_time,
        COALESCE(a.deathtime, p.dod) AS death_time
    FROM pg_temp.prp_cohort_lax_lm_aki24h c
    LEFT JOIN mimiciv_hosp.admissions a
        ON c.hadm_id = a.hadm_id
    LEFT JOIN mimiciv_hosp.patients p
        ON c.subject_id = p.subject_id
    WHERE c.landmark_time IS NOT NULL
),


all_icu_stays AS (
    SELECT
        b.subject_id,
        b.hadm_id,
        b.stay_id AS index_stay_id,
        b.landmark_time,
        b.day30_time,
        b.death_time,
        i.stay_id AS source_stay_id
    FROM base b
    INNER JOIN mimiciv_icu.icustays i
        ON b.subject_id = i.subject_id
       AND b.hadm_id    = i.hadm_id
),


vent_raw AS (
    SELECT
        s.index_stay_id AS stay_id,
        s.source_stay_id,
        v.starttime,
        v.endtime,
        v.ventilation_status
    FROM all_icu_stays s
    INNER JOIN mimiciv_derived.ventilation v
        ON s.source_stay_id = v.stay_id
    WHERE
        v.starttime IS NOT NULL
        AND v.endtime   IS NOT NULL
        AND v.endtime > s.landmark_time
        AND v.starttime < s.day30_time
        AND v.ventilation_status IN ('InvasiveVent', 'Tracheostomy')
),


vent_clip AS (
    SELECT
        r.stay_id,
        r.source_stay_id,
        r.ventilation_status,
        CASE
            WHEN r.starttime > b.landmark_time THEN r.starttime
            ELSE b.landmark_time
        END AS start_clip,
        CASE
            WHEN r.endtime < b.day30_time THEN r.endtime
            ELSE b.day30_time
        END AS end_clip
    FROM vent_raw r
    INNER JOIN base b
        ON r.stay_id = b.stay_id
),


vent_valid AS (
    SELECT
        stay_id,
        source_stay_id,
        ventilation_status,
        start_clip,
        end_clip
    FROM vent_clip
    WHERE end_clip > start_clip
),


vent_with_prevmax AS (
    SELECT
        stay_id,
        source_stay_id,
        ventilation_status,
        start_clip,
        end_clip,
        MAX(end_clip) OVER (
            PARTITION BY stay_id
            ORDER BY start_clip, end_clip
            ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING
        ) AS prev_max_end
    FROM vent_valid
),


vent_flag AS (
    SELECT
        stay_id,
        source_stay_id,
        ventilation_status,
        start_clip,
        end_clip,
        CASE
            WHEN prev_max_end IS NULL THEN 1
            WHEN start_clip > prev_max_end THEN 1
            ELSE 0
        END AS new_island
    FROM vent_with_prevmax
),


vent_island AS (
    SELECT
        stay_id,
        source_stay_id,
        ventilation_status,
        start_clip,
        end_clip,
        SUM(new_island) OVER (
            PARTITION BY stay_id
            ORDER BY start_clip, end_clip
            ROWS UNBOUNDED PRECEDING
        ) AS island_id
    FROM vent_flag
),


vent_merged AS (
    SELECT
        stay_id,
        island_id,
        MIN(start_clip) AS merged_start,
        MAX(end_clip)   AS merged_end
    FROM vent_island
    GROUP BY
        stay_id,
        island_id
),


vent_sum AS (
    SELECT
        stay_id,
        SUM(CAST(EXTRACT(EPOCH FROM (date_trunc('minute', (merged_end)::timestamp) - date_trunc('minute', (merged_start)::timestamp))) / 60 AS bigint)) AS vent_minutes_30
    FROM vent_merged
    GROUP BY stay_id
)

SELECT
    b.subject_id,
    b.hadm_id,
    b.stay_id,
    b.intime,
    b.outtime,
    b.landmark_time,
    b.day30_time,
    b.death_time,

    COALESCE(v.vent_minutes_30, 0) AS vent_minutes_30,
    CAST(COALESCE(v.vent_minutes_30, 0) / 1440.0 AS DECIMAL(10,2)) AS vent_days_30,

    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 1
        ELSE 0
    END AS death_within_30d,

    
    CAST(
        CASE
            WHEN b.death_time IS NOT NULL
             AND b.death_time < b.day30_time
            THEN 0.00
            ELSE
                CASE
                    WHEN 30.0 - (COALESCE(v.vent_minutes_30, 0) / 1440.0) < 0
                    THEN 0.00
                    ELSE 30.0 - (COALESCE(v.vent_minutes_30, 0) / 1440.0)
                END
        END
        AS DECIMAL(10,2)
    ) AS ventilator_free_days_30,

    
    CASE
        WHEN b.death_time IS NOT NULL
         AND b.death_time < b.day30_time
        THEN 0
        ELSE
            CASE
                WHEN 30 - FLOOR(COALESCE(v.vent_minutes_30, 0) / 1440.0) < 0
                THEN 0
                ELSE 30 - FLOOR(COALESCE(v.vent_minutes_30, 0) / 1440.0)
            END
    END AS ventilator_free_days_30_int

INTO TEMP TABLE pg_temp.prp_ventilator_free_day30_lm_aki24h
FROM base b
LEFT JOIN vent_sum v
    ON b.stay_id = v.stay_id;
CREATE INDEX ON pg_temp.prp_ventilator_free_day30_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_ventilator_free_day30_lm_aki24h;

-- STEP 23: analysis_final_lm_aki24h; source batch 89
SELECT
    
    o.subject_id,
    o.hadm_id,
    o.stay_id,
    o.intime,
    o.outtime,
    o.admittime,
    o.dischtime,
    o.landmark_time,

    
    o.laxative_use_postaki_24h,
    o.first_laxative_time,
    o.first_laxative_name,
    o.laxative_class,

    
    o.los_icu_days,
    o.los_hosp_days,

    
    o.death_30d,
    o.death_90d,
    o.new_krt_30d,
    o.new_krt_90d,
    o.prd_30d,
    o.prd_90d,
    o.make30,
    o.make90,

    
    ifd.icu_minutes_30,
    ifd.icu_days_30,
    ifd.icu_free_days_30,
    ifd.icu_free_days_30_int,

    vfd.vaso_minutes_30,
    vfd.vaso_days_30,
    vfd.vasopressor_free_days_30,
    vfd.vasopressor_free_days_30_int,

    ventfd.vent_minutes_30,
    ventfd.vent_days_30,
    ventfd.ventilator_free_days_30,
    ventfd.ventilator_free_days_30_int,

    
    o.cdi_postaki24h,
    o.cdi_onset_time,
    o.sepsis_postaki24h,
    o.sepsis_onset_time,

    o.baseline_bowel_time,
    o.baseline_bowel_label,
    o.baseline_bowel_value,
    o.baseline_bowel_status,

    o.end_bowel_time,
    o.end_bowel_label,
    o.end_bowel_value,
    o.end_bowel_status,

    o.bowel_sound_recovery,

    
    o.death_time_proxy,
    o.death_30d_time_from_landmark,
    o.death_90d_time_from_landmark,
    o.followup_30d_from_landmark,
    o.followup_90d_from_landmark,

    o.dod,
    o.first_rrt_time_30,
    o.first_rrt_time_90,
    o.base_creat,
    o.last_creat_time_30,
    o.last_creat_value_30,
    o.last_creat_time_90,
    o.last_creat_value_90,

    
    c.aki_onset_time,
    c.pre_aki24h_cov_start,
    c.pre_aki24h_cov_end,

    
    c.age,
    c.sex,
    c.race,

    
    c.aki_stage_at_onset,
    c.sapsii_admission,
    c.sofa_pre_aki24h_max,

    
    c.mech_vent_pre_aki24h,
    c.vaso_any_pre_aki24h,
    c.enteral_nutrition_pre_aki24h,

    
    c.congestive_heart_failure,
    c.liver_disease,
    c.diabetes,
    c.malignant_cancer,
    c.hypertension,
    c.ckd,
    c.cci,

    
    c.baseline_creatinine_pre_aki24h_first,
    c.wbc_pre_aki24h_mean,
    c.hemoglobin_pre_aki24h_mean,
    c.platelet_pre_aki24h_mean,
    c.creatinine_pre_aki24h_mean,

    
    c.temperature_pre_aki24h_mean,
    c.heart_rate_pre_aki24h_mean,
    c.spo2_pre_aki24h_mean,
    c.mbp_pre_aki24h_mean,

    
    c.antibiotics_pre_aki24h,
c.ppi_any_pre_aki24h

INTO TEMP TABLE pg_temp.prp_analysis_final_lm_aki24h
FROM pg_temp.prp_analysis_outcomes_lm_aki24h o
LEFT JOIN pg_temp.prp_covariates_pre_aki24h_lm_aki24h c
ON o.stay_id = c.stay_id
LEFT JOIN pg_temp.prp_icu_free_day30_lm_aki24h ifd
    ON o.stay_id = ifd.stay_id
LEFT JOIN pg_temp.prp_vasopressor_free_day30_lm_aki24h vfd
    ON o.stay_id = vfd.stay_id
LEFT JOIN pg_temp.prp_ventilator_free_day30_lm_aki24h ventfd
    ON o.stay_id = ventfd.stay_id;
CREATE INDEX ON pg_temp.prp_analysis_final_lm_aki24h (stay_id);
ANALYZE pg_temp.prp_analysis_final_lm_aki24h;

-- Part B. Construct linked checks from the same stays, without an input file.
CREATE TEMP TABLE s1_cohort AS
SELECT subject_id,hadm_id,stay_id,intime,outtime,admittime,dischtime,
aki_onset_time,landmark_time,pre_aki24h_cov_start
FROM pg_temp.prp_analysis_final_lm_aki24h;
CREATE UNIQUE INDEX ON s1_cohort(stay_id);
ANALYZE s1_cohort;
-- Medication and pre-treatment data. Additional local outputs are s1_candidates,
-- s1_detail, s1_coverage, s1_gi, s1_diagnoses and s1_residuals. They have different
-- units of observation. Do not join repeated rows to the main cohort without aggregation.
CREATE TEMP TABLE s1_emar_window AS
 SELECT c.stay_id,e.subject_id,e.hadm_id,e.emar_id,e.emar_seq,e.poe_id,e.pharmacy_id,
 e.charttime,e.medication,e.event_txt,e.scheduletime,e.storetime,
 lower(coalesce(e.medication,'')) AS med_lc,lower(coalesce(e.event_txt,'')) AS event_lc
 FROM pg_temp.s1_cohort c JOIN mimiciv_hosp.emar e
 ON c.subject_id=e.subject_id AND c.hadm_id=e.hadm_id
 WHERE e.charttime>=c.aki_onset_time AND e.charttime<c.landmark_time AND e.charttime<c.outtime;

-- candidates
ANALYZE pg_temp.s1_emar_window;
CREATE TEMP TABLE s1_candidates AS
 WITH x AS (SELECT *,CASE
 WHEN med_lc LIKE '%docusate sodium%' OR med_lc LIKE '%docusate%' THEN 'Docusate'
 WHEN med_lc LIKE '%senna%' OR med_lc LIKE '%sennosides%' THEN 'Senna'
 WHEN med_lc LIKE '%polyethylene glycol%' OR med_lc LIKE '%peg 3350%' OR med_lc LIKE '%miralax%' THEN 'Polyethylene glycol'
 WHEN med_lc LIKE '%lactulose enema%' THEN NULL
 WHEN med_lc LIKE '%lactulose%' THEN 'Lactulose'
 WHEN med_lc LIKE '%bisacodyl%' OR med_lc LIKE '%dulcolax%' THEN 'Bisacodyl'
 WHEN med_lc LIKE '%magnesium hydroxide%' OR med_lc LIKE '%milk of magnesia%' THEN 'Magnesium hydroxide'
 WHEN med_lc LIKE '%magnesium citrate%' THEN 'Magnesium citrate'
 WHEN med_lc LIKE '%psyllium wafer%' OR med_lc LIKE '%psyllium powder%' OR med_lc LIKE '%psyllium%' OR med_lc LIKE '%metamucil%' THEN 'Psyllium'
 WHEN med_lc LIKE '%glycerin supp%' OR med_lc LIKE '%glycerin suppos%' OR med_lc LIKE '%glycerin suppository%' THEN 'Glycerin suppository'
 WHEN med_lc LIKE '%fleet enema (saline)%' OR med_lc LIKE '%fleet enema%' OR med_lc LIKE '%sodium phosphate enema%' THEN 'Fleet/sodium phosphate enema'
 WHEN med_lc LIKE '%fleet enema (mineral oil)%' OR med_lc LIKE '%mineral oil enema%' OR med_lc='mineral oil' THEN 'Mineral oil'
 ELSE NULL END AS laxative_class FROM pg_temp.s1_emar_window)
 SELECT *,CASE WHEN (event_lc='' OR (event_lc NOT LIKE '%not given%' AND event_lc NOT LIKE '%not administered%'
 AND event_lc NOT LIKE '%held%' AND event_lc NOT LIKE '%refused%' AND event_lc NOT LIKE '%omit%'
 AND event_lc NOT LIKE '%cancel%' AND event_lc NOT LIKE '%rescheduled%'))
 AND med_lc NOT LIKE '%nitroglycerin%' AND med_lc NOT LIKE '%vancomycin enema%'
 AND med_lc NOT LIKE '%sucralfate enema%' AND med_lc NOT LIKE '%hydrocortisone enema%'  THEN 1 ELSE 0 END AS eligible_original_rule
 FROM x WHERE laxative_class IS NOT NULL;

-- coverage
CREATE INDEX ON pg_temp.s1_candidates(emar_id);
ANALYZE pg_temp.s1_candidates;
CREATE TEMP TABLE s1_coverage AS
 WITH h AS (
 SELECT c.stay_id,count(e.emar_id) AS n_emar_in_admission,
 min(e.charttime) AS first_emar_admission,max(e.charttime) AS last_emar_admission
 FROM pg_temp.s1_cohort c LEFT JOIN mimiciv_hosp.emar e
 ON c.subject_id=e.subject_id AND c.hadm_id=e.hadm_id GROUP BY c.stay_id
 ), w AS (SELECT stay_id,count(*) AS n_emar_in_exposure_window FROM pg_temp.s1_emar_window GROUP BY stay_id)
 SELECT h.*,coalesce(w.n_emar_in_exposure_window,0) AS n_emar_in_exposure_window
 FROM h LEFT JOIN w USING(stay_id);

-- details
CREATE TEMP TABLE s1_detail AS
 SELECT e.stay_id,d.* FROM pg_temp.s1_candidates e
 JOIN mimiciv_hosp.emar_detail d ON e.emar_id=d.emar_id AND e.subject_id=d.subject_id;

-- gi
CREATE TEMP TABLE s1_gi AS
 SELECT c.stay_id,ce.subject_id,ce.hadm_id,ce.charttime,ce.storetime,ce.itemid,
 di.label,ce.value,ce.valuenum,ce.valueuom
 FROM pg_temp.s1_cohort c JOIN mimiciv_icu.chartevents ce ON c.stay_id=ce.stay_id
 JOIN mimiciv_icu.d_items di ON ce.itemid=di.itemid
 WHERE ce.itemid IN (224003,224004,226226,227510,227511)
 AND ce.charttime>=c.pre_aki24h_cov_start AND ce.charttime<c.landmark_time;

-- diagnoses
CREATE TEMP TABLE s1_diagnoses AS
 WITH dict AS (
 SELECT btrim(icd_code) AS icd_code,icd_version,long_title,
 CASE WHEN (icd_version=9 AND btrim(icd_code)='5722')
 OR (icd_version=10 AND btrim(icd_code)='K7682') THEN 1 ELSE 0 END AS explicit_he_code,
 CASE WHEN lower(long_title) LIKE '%hepatic%' AND
 (lower(long_title) LIKE '%with coma%' OR lower(long_title) LIKE '%with hepatic coma%')
 AND lower(long_title) NOT LIKE '%without%' THEN 1 ELSE 0 END AS hepatic_coma_code,
 CASE WHEN lower(long_title) LIKE '%constipat%' THEN 1 ELSE 0 END AS constipation_code
 FROM mimiciv_hosp.d_icd_diagnoses
 ) SELECT c.stay_id,d.subject_id,d.hadm_id,d.seq_num,btrim(d.icd_code) AS icd_code,d.icd_version,
 k.long_title,k.explicit_he_code,k.hepatic_coma_code,k.constipation_code
 FROM pg_temp.s1_cohort c JOIN mimiciv_hosp.diagnoses_icd d ON c.hadm_id=d.hadm_id
 JOIN dict k ON btrim(d.icd_code)=k.icd_code AND d.icd_version=k.icd_version
 WHERE k.explicit_he_code=1 OR k.hepatic_coma_code=1 OR k.constipation_code=1;
CREATE TEMP TABLE s1_residuals AS
SELECT c.stay_id,o.charttime,o.storetime,o.itemid,o.value,o.valueuom
 FROM s1_cohort c JOIN mimiciv_icu.outputevents o ON c.stay_id=o.stay_id
 WHERE o.itemid IN (227510,227511) AND o.charttime>=c.pre_aki24h_cov_start AND o.charttime<c.landmark_time;

-- Timing checks on RRT and creatinine. first_active_icu requires dialysis_active=1.
CREATE TEMP TABLE prp_renal_check AS
WITH c AS MATERIALIZED (SELECT * FROM pg_temp.s1_cohort
), r AS (
SELECT c.stay_id,
 min(a.charttime) FILTER (WHERE a.charttime<=c.landmark_time) AS prev_time,
 min(a.charttime) FILTER (WHERE a.charttime<=c.landmark_time AND a.dialysis_active=1) AS prev_active,
 min(a.charttime) FILTER (WHERE a.charttime>c.landmark_time) AS first_record,
 min(a.charttime) FILTER (WHERE a.charttime>c.landmark_time AND a.dialysis_active=1) AS first_active,
 min(a.charttime) FILTER (WHERE a.charttime>c.landmark_time AND a.dialysis_active=1 AND a.charttime<=c.outtime) AS first_active_icu
 FROM c JOIN mimiciv_derived.rrt a USING(stay_id)
 WHERE a.charttime<=c.landmark_time+interval '90 days' GROUP BY c.stay_id
), s AS MATERIALIZED (
SELECT c.stay_id,le.valuenum,le.charttime,le.labevent_id,le.storetime,
 (le.charttime BETWEEN c.intime-interval '6 hours' AND c.intime+interval '24 hours') AS ref,
 (le.charttime>c.landmark_time AND le.charttime<=c.dischtime AND le.charttime<=c.landmark_time+interval '30 days') AS ev30,
 (le.charttime>c.landmark_time AND le.charttime<=c.dischtime AND le.charttime<=c.landmark_time+interval '90 days') AS ev90
 FROM c JOIN mimiciv_hosp.labevents le ON le.subject_id=c.subject_id AND (le.hadm_id=c.hadm_id OR le.hadm_id IS NULL)
 WHERE le.itemid=50912 AND le.valuenum IS NOT NULL AND
 ((le.charttime BETWEEN c.intime-interval '6 hours' AND c.intime+interval '24 hours') OR
 (le.charttime>c.landmark_time AND le.charttime<=least(c.dischtime,c.landmark_time+interval '90 days')))
), b AS (
 SELECT stay_id,min(valuenum) FILTER (WHERE ref) AS ref_value, max(charttime) FILTER (WHERE ev30) AS ts30,
 max(charttime) FILTER (WHERE ev90) AS ts90 FROM s GROUP BY stay_id
), f AS (
 SELECT b.stay_id, b.ref_value,b.ts30,b.ts90,
 (array_agg(s.valuenum ORDER BY s.storetime DESC NULLS LAST,s.labevent_id DESC) FILTER (WHERE s.charttime=ts30))[1] AS v30,
 (array_agg(s.valuenum ORDER BY s.storetime DESC NULLS LAST,s.labevent_id DESC) FILTER (WHERE s.charttime=ts90))[1] AS v90,
 min(s.valuenum) FILTER (WHERE s.charttime=ts30) AS low30,max(s.valuenum) FILTER (WHERE s.charttime=ts30) AS high30,
 min(s.valuenum) FILTER (WHERE s.charttime=ts90) AS low90,max(s.valuenum) FILTER (WHERE s.charttime=ts90) AS high90
 FROM b LEFT JOIN s ON b.stay_id=s.stay_id AND s.charttime IN (b.ts30,b.ts90)
 GROUP BY b.stay_id,b.ref_value,b.ts30,b.ts90
)
SELECT c.stay_id,r.prev_time,r.prev_active,r.first_record,r.first_active,r.first_active_icu,
 f.ref_value,f.ts30,f.ts90,f.v30,f.v90,f.low30,f.high30,f.low90,f.high90,pat.dod
 FROM c LEFT JOIN r USING(stay_id) LEFT JOIN f USING(stay_id) JOIN mimiciv_hosp.patients pat ON pat.subject_id=c.subject_id
 ORDER BY c.stay_id;
-- Bowel assessments and stool testing. Positive follows the original assay algorithm.
CREATE TEMP TABLE prp_gi_check AS
WITH c AS MATERIALIZED (SELECT * FROM pg_temp.s1_cohort
), bowel AS (
SELECT c.stay_id,ce.charttime,ce.storetime,lower(btrim(ce.value)) as status,
 (ce.charttime<c.aki_onset_time) as pre_aki, (ce.charttime>c.landmark_time) as post_lm,
 (ce.charttime>c.landmark_time AND ce.charttime<=c.landmark_time+interval '48 hours') as post48
 FROM c JOIN mimiciv_icu.chartevents ce USING(stay_id)
 WHERE ce.itemid=224004 AND ce.charttime BETWEEN c.intime AND c.outtime
 AND lower(btrim(ce.value)) in ('hypoactive','present','absent','hyperactive')
), b AS (
 SELECT stay_id, count(distinct charttime) AS n_times, count(distinct charttime) FILTER (WHERE post_lm) AS n_post,
 count(distinct charttime) FILTER (WHERE post48) AS n48,
 min(charttime) AS first_ts,max(charttime) AS last_ts,
 (array_agg(status ORDER BY charttime,storetime DESC NULLS LAST,status))[1] AS bfirst,
 (array_agg(status ORDER BY charttime DESC,storetime DESC NULLS LAST,status))[1] AS blast,
 (array_agg(status ORDER BY charttime DESC,storetime DESC NULLS LAST,status) FILTER (WHERE pre_aki))[1] AS last_pre,
 (array_agg(status ORDER BY charttime DESC,storetime DESC NULLS LAST,status) FILTER (WHERE post48))[1] AS last_48,
 (array_agg(status ORDER BY charttime,storetime DESC NULLS LAST,status) FILTER (WHERE post48))[1] AS first_48
 FROM bowel GROUP BY stay_id
), micro AS (
 SELECT c.stay_id,m.charttime,c.landmark_time,((LOWER(CAST(m.org_name AS text)) LIKE '%difficile%'OR (
            (
                LOWER(CAST(m.test_name AS text)) LIKE '%difficile%'
                OR LOWER(CAST(m.test_name AS text)) LIKE '%cdiff%'
            )
            AND (
                LOWER(CAST(m.interpretation AS text)) LIKE '%positive%'
                OR LOWER(CAST(m.interpretation AS text)) LIKE '%detected%'
                OR LOWER(CAST(m.comments AS text)) LIKE '%positive%'
            )
            AND NOT (
                LOWER(CAST(m.interpretation AS text)) LIKE '%not detected%'
                OR LOWER(CAST(m.interpretation AS text)) LIKE '%negative%'
            )
        )
    )) AS positive,
 (lower(m.test_name) LIKE '%difficile%' OR lower(m.test_name) LIKE '%cdiff%') AS assay
 FROM c JOIN mimiciv_hosp.microbiologyevents m ON c.subject_id=m.subject_id AND (m.hadm_id=c.hadm_id OR m.hadm_id IS NULL)
 WHERE m.charttime>=least(c.admittime,c.landmark_time) AND m.charttime<=c.dischtime
 AND (lower(m.spec_type_desc) LIKE '%stool%' OR lower(m.spec_type_desc) LIKE '%feces%')
 AND (m.org_name IS NULL OR lower(m.org_name) NOT LIKE '%cancelled%')
), mc AS (
SELECT stay_id, min(charttime) FILTER(WHERE charttime>landmark_time AND positive) AS first_pos,
 min(charttime) FILTER(WHERE charttime<=landmark_time AND positive) AS earlier_pos,
 count(distinct charttime) FILTER(WHERE charttime>landmark_time AND assay) AS test_times
 FROM micro GROUP BY stay_id
)
SELECT c.stay_id,b.n_times,b.n_post,b.n48,b.first_ts,b.last_ts,b.bfirst,b.blast,b.last_pre,b.last_48,b.first_48,
 mc.first_pos, mc.earlier_pos,coalesce(mc.test_times,0) AS test_times, a.deathtime
 FROM c LEFT JOIN b USING(stay_id) LEFT JOIN mc USING(stay_id) JOIN mimiciv_hosp.admissions a USING(hadm_id)
 ORDER BY c.stay_id;
-- Commit only the session-local tables and make results available for authorized review.
COMMIT;
-- The first 90 columns are Part A. To inspect medication sources, query the tables
-- listed above in the same session. Keep patient-level exports in the licensed environment.
SELECT a.*,r.prev_time,r.prev_active,r.first_record,r.first_active,r.first_active_icu,
r.ref_value,r.ts30,r.ts90,r.v30,r.v90,r.low30,r.high30,r.low90,r.high90,
b.n_times,b.n_post,b.n48,b.first_ts,b.last_ts,b.bfirst,b.blast,b.last_pre,b.last_48,
b.first_48,b.first_pos,b.earlier_pos,b.test_times,b.deathtime
FROM pg_temp.prp_analysis_final_lm_aki24h a
JOIN pg_temp.prp_renal_check r USING(stay_id)
JOIN pg_temp.prp_gi_check b USING(stay_id)
ORDER BY a.stay_id;
