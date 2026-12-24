-- ============================================================================
-- MIMIC-IV v3.1 CRS-1 Discovery Cohort Selection & CONSORT Waterfall
-- Module: sql/mimic/01_cohort_selection.sql
--
-- Clinical Criteria:
--   1. Acute Heart Failure (AHF) or Cardiogenic Shock diagnosis on index hospitalization
--   2. Adult patients (Age >= 18 years at hospital admission)
--   3. First-ever ICU stay per patient (`subject_id`)
--   4. ICU length of stay >= 24 hours (`>= 1440` minutes)
--   5. Exclude ESRD, prior maintenance dialysis, kidney transplant status, or pre-ICU RRT
--   6. Preserve Baseline CKD Stage 3-4 as stratification flag (`baseline_ckd_flag`)
--
-- Outputs in active working schema:
--   - `cohort_base`: 1 row per eligible CRS-1 ICU stay
--   - `consort_flow`: Aggregated CONSORT inclusion/exclusion counts (no patient rows)
-- ============================================================================

CREATE OR REPLACE TEMP TABLE _mimic_dx_flags AS
SELECT
    subject_id,
    hadm_id,
    MAX(
        CASE
            WHEN icd_version = 10 AND (
                UPPER(TRIM(icd_code)) IN (
                    'I5021', 'I5023', 'I5031', 'I5033', 'I5041', 'I5043',
                    'I50811', 'I50813', 'I110', 'I130', 'I132', 'R570'
                )
                OR (seq_num <= 2 AND UPPER(TRIM(icd_code)) IN ('I509', 'I5020', 'I5030', 'I5040'))
            ) THEN 1
            WHEN icd_version = 9 AND (
                TRIM(icd_code) IN (
                    '42821', '42823', '42831', '42833', '42841', '42843', '4281', '78551'
                )
                OR (seq_num <= 2 AND TRIM(icd_code) IN ('4280', '4289'))
            ) THEN 1
            ELSE 0
        END
    ) AS has_ahf_or_cshock,
    MAX(
        CASE
            WHEN (icd_version = 10 AND UPPER(TRIM(icd_code)) = 'R570')
              OR (icd_version = 9 AND TRIM(icd_code) = '78551')
            THEN 1 ELSE 0
        END
    ) AS has_cardiogenic_shock,
    MAX(
        CASE
            WHEN icd_version = 10 AND (
                UPPER(TRIM(icd_code)) IN ('N186', 'Z992', 'Z940')
                OR UPPER(TRIM(icd_code)) LIKE 'Z49%'
                OR UPPER(TRIM(icd_code)) LIKE 'T861%'
            ) THEN 1
            WHEN icd_version = 9 AND (
                TRIM(icd_code) IN ('5856', 'V4511', 'V4512', 'V420', '99681')
                OR TRIM(icd_code) LIKE 'V56%'
            ) THEN 1
            ELSE 0
        END
    ) AS has_esrd_dialysis_tx,
    MAX(
        CASE
            WHEN (icd_version = 10 AND UPPER(TRIM(icd_code)) LIKE 'N183%')
              OR (icd_version = 9 AND TRIM(icd_code) = '5853')
            THEN 1 ELSE 0
        END
    ) AS has_ckd_stage3,
    MAX(
        CASE
            WHEN (icd_version = 10 AND UPPER(TRIM(icd_code)) = 'N184')
              OR (icd_version = 9 AND TRIM(icd_code) = '5854')
            THEN 1 ELSE 0
        END
    ) AS has_ckd_stage4,
    MAX(
        CASE
            WHEN (icd_version = 10 AND UPPER(TRIM(icd_code)) = 'N189')
              OR (icd_version = 9 AND TRIM(icd_code) = '5859')
            THEN 1 ELSE 0
        END
    ) AS has_ckd_unspec
FROM mimic_hosp.diagnoses_icd
GROUP BY subject_id, hadm_id;

CREATE OR REPLACE TEMP TABLE _mimic_pre_icu_rrt AS
SELECT DISTINCT
    icu.stay_id,
    1 AS has_pre_icu_rrt
FROM mimic_icu.icustays icu
JOIN mimic_icu.procedureevents pe
  ON icu.stay_id = pe.stay_id
WHERE pe.itemid IN (225802, 225803, 225805, 225809, 225441, 225436)
  AND CAST(pe.starttime AS TIMESTAMP) <= CAST(icu.intime AS TIMESTAMP);

CREATE OR REPLACE TEMP TABLE _mimic_stays_staged AS
SELECT
    icu.stay_id AS cohort_stay_id,
    CAST(icu.subject_id AS VARCHAR) AS patient_id,
    icu.subject_id,
    icu.hadm_id AS hosp_stay_id,
    CASE
        WHEN pat.anchor_age >= 89 THEN 91.0
        ELSE CAST(pat.anchor_age AS DOUBLE)
             + GREATEST(
                 0.0,
                 CAST(EXTRACT(YEAR FROM CAST(adm.admittime AS TIMESTAMP)) - pat.anchor_year AS DOUBLE)
             )
    END AS age_years,
    CASE WHEN UPPER(TRIM(pat.gender)) IN ('M', 'MALE') THEN 'M' ELSE 'F' END AS gender,
    ROW_NUMBER() OVER (
        PARTITION BY icu.subject_id
        ORDER BY CAST(icu.intime AS TIMESTAMP) ASC, icu.stay_id ASC
    ) AS icu_stay_rank,
    ROUND(
        date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(icu.outtime AS TIMESTAMP)) / 60.0,
        3
    ) AS icu_los_hours,
    ROUND(
        date_diff('minute', CAST(adm.admittime AS TIMESTAMP), CAST(adm.dischtime AS TIMESTAMP)) / 60.0,
        3
    ) AS hosp_los_hours,
    COALESCE(dx.has_ahf_or_cshock, 0) AS has_ahf_or_cshock,
    COALESCE(dx.has_cardiogenic_shock, 0) AS has_cardiogenic_shock,
    CASE
        WHEN COALESCE(dx.has_esrd_dialysis_tx, 0) = 1 OR COALESCE(pr.has_pre_icu_rrt, 0) = 1
        THEN 1 ELSE 0
    END AS has_esrd_or_prior_rrt,
    CASE
        WHEN COALESCE(dx.has_ckd_stage4, 0) = 1 THEN 'CKD_Stage_4'
        WHEN COALESCE(dx.has_ckd_stage3, 0) = 1 THEN 'CKD_Stage_3'
        WHEN COALESCE(dx.has_ckd_unspec, 0) = 1 THEN 'CKD_Unspecified'
        ELSE 'No_CKD'
    END AS baseline_ckd_stage,
    CASE
        WHEN COALESCE(dx.has_ckd_stage3, 0) = 1
          OR COALESCE(dx.has_ckd_stage4, 0) = 1
          OR COALESCE(dx.has_ckd_unspec, 0) = 1
        THEN 1 ELSE 0
    END AS baseline_ckd_flag,
    CAST(icu.intime AS TIMESTAMP) AS icu_intime,
    CAST(icu.outtime AS TIMESTAMP) AS icu_outtime,
    CAST(adm.admittime AS TIMESTAMP) AS hosp_admittime,
    CAST(adm.dischtime AS TIMESTAMP) AS hosp_dischtime,
    TRY_CAST(adm.deathtime AS TIMESTAMP) AS hosp_deathtime,
    TRY_CAST(pat.dod AS DATE) AS pat_dod,
    COALESCE(CAST(adm.hospital_expire_flag AS INTEGER), 0) AS hospital_expire_flag
FROM mimic_icu.icustays icu
JOIN mimic_hosp.admissions adm
  ON icu.subject_id = adm.subject_id AND icu.hadm_id = adm.hadm_id
JOIN mimic_hosp.patients pat
  ON icu.subject_id = pat.subject_id
LEFT JOIN _mimic_dx_flags dx
  ON icu.subject_id = dx.subject_id AND icu.hadm_id = dx.hadm_id
LEFT JOIN _mimic_pre_icu_rrt pr
  ON icu.stay_id = pr.stay_id;

-- CONSORT Waterfall Summary Table (strictly aggregated counts)
CREATE OR REPLACE TABLE consort_flow AS
WITH counts AS (
    SELECT
        COUNT(*) AS n0,
        COUNT(*) FILTER (WHERE has_ahf_or_cshock = 1) AS n1,
        COUNT(*) FILTER (WHERE has_ahf_or_cshock = 1 AND age_years >= 18.0) AS n2,
        COUNT(*) FILTER (
            WHERE has_ahf_or_cshock = 1 AND age_years >= 18.0 AND icu_stay_rank = 1
        ) AS n3,
        COUNT(*) FILTER (
            WHERE has_ahf_or_cshock = 1 AND age_years >= 18.0 AND icu_stay_rank = 1
              AND icu_los_hours >= 24.0
        ) AS n4,
        COUNT(*) FILTER (
            WHERE has_ahf_or_cshock = 1 AND age_years >= 18.0 AND icu_stay_rank = 1
              AND icu_los_hours >= 24.0 AND has_esrd_or_prior_rrt = 0
        ) AS n5
    FROM _mimic_stays_staged
)
SELECT 'mimic_iv' AS database_source, 0 AS step_order, 'step0_all_icu_stays' AS step_code,
       'All ICU stays in MIMIC-IV' AS step_label, n0 AS remaining_n, CAST(0 AS BIGINT) AS excluded_n FROM counts
UNION ALL
SELECT 'mimic_iv', 1, 'step1_ahf_or_cshock',
       'Acute heart failure or cardiogenic shock diagnosis', n1, n0 - n1 FROM counts
UNION ALL
SELECT 'mimic_iv', 2, 'step2_age_ge_18',
       'Adult patients aged >= 18 years', n2, n1 - n2 FROM counts
UNION ALL
SELECT 'mimic_iv', 3, 'step3_first_icu_stay',
       'First ICU stay per patient', n3, n2 - n3 FROM counts
UNION ALL
SELECT 'mimic_iv', 4, 'step4_icu_los_ge_24h',
       'ICU length of stay >= 24 hours', n4, n3 - n4 FROM counts
UNION ALL
SELECT 'mimic_iv', 5, 'step5_exclude_esrd_dialysis_tx',
       'Exclude ESRD, prior maintenance dialysis, or renal transplant (retain CKD Stage 3-4)', n5, n4 - n5 FROM counts
ORDER BY step_order;

CREATE OR REPLACE TEMP TABLE _mimic_eligible_ids AS
SELECT cohort_stay_id
FROM _mimic_stays_staged
WHERE has_ahf_or_cshock = 1
  AND age_years >= 18.0
  AND icu_stay_rank = 1
  AND icu_los_hours >= 24.0
  AND has_esrd_or_prior_rrt = 0;

-- Extract admission weight only for eligible stays (avoid full-table scans on excluded patients)
CREATE OR REPLACE TEMP TABLE _mimic_weights AS
WITH wt_candidates AS (
    SELECT
        ce.stay_id AS cohort_stay_id,
        TRY_CAST(ce.valuenum AS DOUBLE) AS wt_kg,
        1 AS priority,
        CAST(ce.charttime AS TIMESTAMP) AS obs_time
    FROM mimic_icu.chartevents ce
    JOIN _mimic_eligible_ids el ON ce.stay_id = el.cohort_stay_id
    WHERE ce.itemid IN (226512, 224639)
      AND TRY_CAST(ce.valuenum AS DOUBLE) BETWEEN 25.0 AND 300.0
    UNION ALL
    SELECT
        ie.stay_id AS cohort_stay_id,
        TRY_CAST(ie.patientweight AS DOUBLE) AS wt_kg,
        2 AS priority,
        CAST(ie.starttime AS TIMESTAMP) AS obs_time
    FROM mimic_icu.inputevents ie
    JOIN _mimic_eligible_ids el ON ie.stay_id = el.cohort_stay_id
    WHERE TRY_CAST(ie.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
),
ranked_wt AS (
    SELECT
        cohort_stay_id,
        wt_kg,
        ROW_NUMBER() OVER (PARTITION BY cohort_stay_id ORDER BY priority ASC, obs_time ASC) AS rn
    FROM wt_candidates
)
SELECT cohort_stay_id, ROUND(wt_kg, 2) AS weight_kg
FROM ranked_wt
WHERE rn = 1;

-- 72h IV loop diuretic exposure flag for prespecified diuretic-resistance subgroup validation
CREATE OR REPLACE TEMP TABLE _mimic_iv_loop_72h AS
SELECT DISTINCT cohort_stay_id, 1 AS iv_loop_diuretic_72h_flag
FROM (
    SELECT s.cohort_stay_id
    FROM _mimic_stays_staged s
    JOIN _mimic_eligible_ids el ON s.cohort_stay_id = el.cohort_stay_id
    JOIN mimic_icu.inputevents ie ON s.cohort_stay_id = ie.stay_id
    WHERE ie.itemid IN (221794, 228340, 221342, 229639)
      AND CAST(ie.starttime AS TIMESTAMP) < (s.icu_intime + INTERVAL 72 HOUR)
      AND COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP) + INTERVAL 1 MINUTE) > s.icu_intime
    UNION
    SELECT s.cohort_stay_id
    FROM _mimic_stays_staged s
    JOIN _mimic_eligible_ids el ON s.cohort_stay_id = el.cohort_stay_id
    JOIN mimic_hosp.prescriptions rx
      ON s.subject_id = rx.subject_id AND s.hosp_stay_id = rx.hadm_id
    WHERE LOWER(COALESCE(rx.route, '')) LIKE '%iv%'
      AND (
          LOWER(COALESCE(rx.drug, '')) LIKE '%furosemide%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%lasix%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%torsemide%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%bumetanide%'
      )
      AND CAST(rx.starttime AS TIMESTAMP) < (s.icu_intime + INTERVAL 72 HOUR)
      AND COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 1 HOUR) > s.icu_intime
);

CREATE OR REPLACE TABLE cohort_base AS
SELECT
    'mimic_iv' AS database_source,
    s.cohort_stay_id,
    s.patient_id,
    s.subject_id,
    s.hosp_stay_id,
    s.age_years,
    s.gender,
    COALESCE(w.weight_kg, CASE WHEN s.gender = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg,
    CASE WHEN w.weight_kg IS NULL THEN 1 ELSE 0 END AS weight_imputed_flag,
    s.icu_los_hours,
    s.hosp_los_hours,
    s.has_cardiogenic_shock,
    s.baseline_ckd_flag,
    s.baseline_ckd_stage,
    1 AS eicu_high_completeness_hosp,
    COALESCE(ivd.iv_loop_diuretic_72h_flag, 0) AS iv_loop_diuretic_72h_flag,
    s.icu_intime,
    s.icu_outtime,
    s.hosp_admittime,
    s.hosp_dischtime,
    s.hosp_deathtime,
    s.pat_dod,
    s.hospital_expire_flag
FROM _mimic_stays_staged s
JOIN _mimic_eligible_ids el
  ON s.cohort_stay_id = el.cohort_stay_id
LEFT JOIN _mimic_weights w
  ON s.cohort_stay_id = w.cohort_stay_id
LEFT JOIN _mimic_iv_loop_72h ivd
  ON s.cohort_stay_id = ivd.cohort_stay_id;
