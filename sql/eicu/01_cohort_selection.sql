-- ============================================================================
-- eICU-CRD v2.0 CRS-1 External Validation Cohort Selection & CONSORT Waterfall
-- Module: sql/eicu/01_cohort_selection.sql
--
-- Clinical Criteria (aligned 1:1 with MIMIC-IV discovery cohort):
--   1. Acute Heart Failure (AHF) or Cardiogenic Shock (`patient.apacheadmissiondx`,
--      `admissionDx`, or `diagnosis`)
--   2. Adult patients aged >= 18 years (`> 89` mapped to `91.0`)
--   3. First ICU stay per `uniquepid` (`unitvisitnumber = 1` & earliest stay)
--   4. ICU length of stay >= 24 hours (`unitdischargeoffset >= 1440` minutes)
--   5. Exclude ESRD, prior maintenance dialysis, renal transplant, or pre-ICU dialysis
--   6. Preserve Baseline CKD Stage 3-4 as stratification flag (`baseline_ckd_flag`)
-- ============================================================================

CREATE OR REPLACE TEMP TABLE _eicu_admdx_flags AS
SELECT
    patientunitstayid,
    MAX(
        CASE
            WHEN LOWER(COALESCE(admitdxpath, '')) LIKE '%heart failure%'
              OR LOWER(COALESCE(admitdxname, '')) LIKE '%heart failure%'
              OR LOWER(COALESCE(admitdxpath, '')) LIKE '%cardiogenic shock%'
              OR LOWER(COALESCE(admitdxname, '')) LIKE '%cardiogenic shock%'
              OR LOWER(COALESCE(admitdxname, '')) LIKE '%pulmonary edema%'
            THEN 1 ELSE 0
        END
    ) AS admdx_ahf_cshock,
    MAX(
        CASE
            WHEN LOWER(COALESCE(admitdxpath, '')) LIKE '%cardiogenic shock%'
              OR LOWER(COALESCE(admitdxname, '')) LIKE '%cardiogenic shock%'
            THEN 1 ELSE 0
        END
    ) AS admdx_cshock
FROM eicu.admissionDx
GROUP BY patientunitstayid;

CREATE OR REPLACE TEMP TABLE _eicu_dx_flags AS
SELECT
    patientunitstayid,
    MAX(
        CASE
            WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%heart failure%'
              OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%cardiogenic shock%'
              OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%pulmonary edema%'
              OR COALESCE(icd9code, '') LIKE '%428.%'
              OR COALESCE(icd9code, '') LIKE '%785.51%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%I50.%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%R57.0%'
            THEN 1 ELSE 0
        END
    ) AS dx_ahf_cshock,
    MAX(
        CASE
            WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%cardiogenic shock%'
              OR COALESCE(icd9code, '') LIKE '%785.51%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%R57.0%'
            THEN 1 ELSE 0
        END
    ) AS dx_cshock,
    MAX(
        CASE
            WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%end stage renal%'
              OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%esrd%'
              OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%renal transplant%'
              OR COALESCE(icd9code, '') LIKE '%585.6%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.6%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%Z99.2%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%Z94.0%'
            THEN 1 ELSE 0
        END
    ) AS dx_esrd_tx,
    MAX(
        CASE
            WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%stage 3%'
              OR COALESCE(icd9code, '') LIKE '%585.3%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.3%'
            THEN 1 ELSE 0
        END
    ) AS dx_ckd3,
    MAX(
        CASE
            WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%stage 4%'
              OR COALESCE(icd9code, '') LIKE '%585.4%'
              OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.4%'
            THEN 1 ELSE 0
        END
    ) AS dx_ckd4,
    MAX(
        CASE
            WHEN (
                LOWER(COALESCE(diagnosisstring, '')) LIKE '%chronic kidney disease%'
                OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%chronic renal insufficiency%'
            )
             AND LOWER(COALESCE(diagnosisstring, '')) NOT LIKE '%stage 5%'
             AND LOWER(COALESCE(diagnosisstring, '')) NOT LIKE '%esrd%'
             AND LOWER(COALESCE(diagnosisstring, '')) NOT LIKE '%end stage%'
            THEN 1 ELSE 0
        END
    ) AS dx_ckd_any
FROM eicu.diagnosis
GROUP BY patientunitstayid;

CREATE OR REPLACE TEMP TABLE _eicu_phx_flags AS
SELECT
    patientunitstayid,
    MAX(
        CASE
            WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%hemodialysis%'
              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%peritoneal dialysis%'
              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%renal transplant%'
            THEN 1 ELSE 0
        END
    ) AS phx_esrd_tx,
    MAX(
        CASE
            WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%chronic kidney disease%stage 3%'
              OR LOWER(COALESCE(pasthistoryvaluetext, '')) LIKE '%stage 3%'
            THEN 1 ELSE 0
        END
    ) AS phx_ckd3,
    MAX(
        CASE
            WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%chronic kidney disease%stage 4%'
              OR LOWER(COALESCE(pasthistoryvaluetext, '')) LIKE '%stage 4%'
            THEN 1 ELSE 0
        END
    ) AS phx_ckd4,
    MAX(
        CASE
            WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%renal insufficiency%'
              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%chronic kidney disease%stage 2%'
            THEN 1 ELSE 0
        END
    ) AS phx_ckd_unspec
FROM eicu.pastHistory
GROUP BY patientunitstayid;

CREATE OR REPLACE TEMP TABLE _eicu_pre_rrt AS
SELECT DISTINCT
    patientunitstayid,
    1 AS has_pre_icu_rrt
FROM eicu.treatment
WHERE (
    LOWER(COALESCE(treatmentstring, '')) LIKE '%dialysis%'
    OR LOWER(COALESCE(treatmentstring, '')) LIKE '%c v v h%'
    OR LOWER(COALESCE(treatmentstring, '')) LIKE '%ultrafiltration%'
)
  AND TRY_CAST(treatmentoffset AS BIGINT) <= 0;

CREATE OR REPLACE TEMP TABLE _eicu_stays_staged AS
SELECT
    p.patientunitstayid AS cohort_stay_id,
    COALESCE(NULLIF(TRIM(CAST(p.uniquepid AS VARCHAR)), ''), CAST(p.patientunitstayid AS VARCHAR)) AS patient_id,
    p.patienthealthsystemstayid AS hosp_stay_id,
    p.hospitalid,
    CASE
        WHEN TRIM(CAST(p.age AS VARCHAR)) LIKE '>%89%' THEN 91.0
        ELSE TRY_CAST(TRIM(CAST(p.age AS VARCHAR)) AS DOUBLE)
    END AS age_years,
    CASE WHEN LOWER(TRIM(COALESCE(p.gender, ''))) IN ('male', 'm') THEN 'M' ELSE 'F' END AS gender,
    COALESCE(TRY_CAST(p.unitvisitnumber AS INTEGER), 1) AS unit_visit_num,
    ROW_NUMBER() OVER (
        PARTITION BY COALESCE(NULLIF(TRIM(CAST(p.uniquepid AS VARCHAR)), ''), CAST(p.patientunitstayid AS VARCHAR))
        ORDER BY
            COALESCE(TRY_CAST(p.hospitaldischargeyear AS INTEGER), 2014) ASC,
            COALESCE(TRY_CAST(p.unitvisitnumber AS INTEGER), 1) ASC,
            COALESCE(TRY_CAST(p.hospitaladmitoffset AS BIGINT), 0) ASC,
            p.patientunitstayid ASC
    ) AS pid_stay_rank,
    ROUND(COALESCE(TRY_CAST(p.unitdischargeoffset AS DOUBLE), 0.0) / 60.0, 3) AS icu_los_hours,
    ROUND(
        (
            COALESCE(TRY_CAST(p.hospitaldischargeoffset AS DOUBLE), 0.0)
            - LEAST(0.0, COALESCE(TRY_CAST(p.hospitaladmitoffset AS DOUBLE), 0.0))
        ) / 60.0,
        3
    ) AS hosp_los_hours,
    CASE
        WHEN LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%heart failure%'
          OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%cardiogenic shock%'
          OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%pulmonary edema%'
          OR COALESCE(ad.admdx_ahf_cshock, 0) = 1
          OR COALESCE(dx.dx_ahf_cshock, 0) = 1
        THEN 1 ELSE 0
    END AS has_ahf_or_cshock,
    CASE
        WHEN LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%cardiogenic shock%'
          OR COALESCE(ad.admdx_cshock, 0) = 1
          OR COALESCE(dx.dx_cshock, 0) = 1
        THEN 1 ELSE 0
    END AS has_cardiogenic_shock,
    CASE
        WHEN COALESCE(dx.dx_esrd_tx, 0) = 1
          OR COALESCE(ph.phx_esrd_tx, 0) = 1
          OR COALESCE(pr.has_pre_icu_rrt, 0) = 1
        THEN 1 ELSE 0
    END AS has_esrd_or_prior_rrt,
    CASE
        WHEN COALESCE(dx.dx_ckd4, 0) = 1 OR COALESCE(ph.phx_ckd4, 0) = 1 THEN 'CKD_Stage_4'
        WHEN COALESCE(dx.dx_ckd3, 0) = 1 OR COALESCE(ph.phx_ckd3, 0) = 1 THEN 'CKD_Stage_3'
        WHEN COALESCE(dx.dx_ckd_any, 0) = 1 OR COALESCE(ph.phx_ckd_unspec, 0) = 1 THEN 'CKD_Unspecified'
        ELSE 'No_CKD'
    END AS baseline_ckd_stage,
    CASE
        WHEN COALESCE(dx.dx_ckd4, 0) = 1 OR COALESCE(ph.phx_ckd4, 0) = 1
          OR COALESCE(dx.dx_ckd3, 0) = 1 OR COALESCE(ph.phx_ckd3, 0) = 1
          OR COALESCE(dx.dx_ckd_any, 0) = 1 OR COALESCE(ph.phx_ckd_unspec, 0) = 1
        THEN 1 ELSE 0
    END AS baseline_ckd_flag,
    TRY_CAST(p.admissionweight AS DOUBLE) AS raw_adm_weight,
    TRY_CAST(p.dischargeweight AS DOUBLE) AS raw_disch_weight,
    COALESCE(TRY_CAST(p.hospitaladmitoffset AS BIGINT), 0) AS hospitaladmitoffset,
    COALESCE(TRY_CAST(p.unitdischargeoffset AS BIGINT), 0) AS unitdischargeoffset,
    COALESCE(TRY_CAST(p.hospitaldischargeoffset AS BIGINT), 0) AS hospitaldischargeoffset,
    COALESCE(TRIM(p.hospitaldischargestatus), 'Alive') AS hospitaldischargestatus,
    COALESCE(TRIM(p.unitdischargestatus), 'Alive') AS unitdischargestatus
FROM eicu.patient p
LEFT JOIN _eicu_admdx_flags ad ON p.patientunitstayid = ad.patientunitstayid
LEFT JOIN _eicu_dx_flags dx ON p.patientunitstayid = dx.patientunitstayid
LEFT JOIN _eicu_phx_flags ph ON p.patientunitstayid = ph.patientunitstayid
LEFT JOIN _eicu_pre_rrt pr ON p.patientunitstayid = pr.patientunitstayid;

-- Pre-hospital-filter clinical candidates (after Step 5) to audit hospital SCr/UO interface completeness
CREATE OR REPLACE TEMP TABLE _eicu_step5_candidates AS
SELECT cohort_stay_id, hospitalid
FROM _eicu_stays_staged
WHERE has_ahf_or_cshock = 1
  AND age_years IS NOT NULL AND age_years >= 18.0
  AND unit_visit_num = 1 AND pid_stay_rank = 1
  AND icu_los_hours >= 24.0
  AND has_esrd_or_prior_rrt = 0;

CREATE OR REPLACE TEMP TABLE _eicu_hosp_qualification AS
WITH cand_scr AS (
    SELECT
        c.cohort_stay_id,
        COUNT(*) FILTER (WHERE TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0) AS scr_72h_n,
        COUNT(*) AS scr_any_n
    FROM _eicu_step5_candidates c
    JOIN eicu.lab l ON c.cohort_stay_id = l.patientunitstayid
    WHERE LOWER(TRIM(COALESCE(l.labname, ''))) = 'creatinine'
      AND TRY_CAST(l.labresult AS DOUBLE) > 0.0
      AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -360.0 AND 4320.0
    GROUP BY c.cohort_stay_id
),
cand_uo AS (
    SELECT
        c.cohort_stay_id,
        COUNT(*) AS uo_72h_n
    FROM _eicu_step5_candidates c
    JOIN eicu.intakeOutput io ON c.cohort_stay_id = io.patientunitstayid
    WHERE (
        LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
        OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
        OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%'
    )
      AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) >= 0.0
      AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
    GROUP BY c.cohort_stay_id
),
per_stay AS (
    SELECT
        c.cohort_stay_id,
        c.hospitalid,
        CASE WHEN COALESCE(s.scr_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_scr_72h,
        CASE WHEN COALESCE(u.uo_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_uo_72h,
        CASE WHEN COALESCE(s.scr_72h_n, 0) >= 2 AND COALESCE(u.uo_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_strict_dual
    FROM _eicu_step5_candidates c
    LEFT JOIN cand_scr s ON c.cohort_stay_id = s.cohort_stay_id
    LEFT JOIN cand_uo u ON c.cohort_stay_id = u.cohort_stay_id
)
SELECT
    hospitalid,
    CASE WHEN SUM(has_scr_72h) > 0 AND SUM(has_uo_72h) > 0 THEN 1 ELSE 0 END AS is_qualified_hosp,
    CASE WHEN AVG(CAST(has_strict_dual AS DOUBLE)) >= 0.50 THEN 1 ELSE 0 END AS eicu_high_completeness_hosp
FROM per_stay
WHERE hospitalid IS NOT NULL
GROUP BY hospitalid;

-- CONSORT Waterfall Summary Table (including Step 6 hospital interface filter: 199 -> 190 hospitals in real data)
CREATE OR REPLACE TABLE consort_flow AS
WITH counts AS (
    SELECT
        COUNT(*) AS n0,
        COUNT(*) FILTER (WHERE s.has_ahf_or_cshock = 1) AS n1,
        COUNT(*) FILTER (
            WHERE s.has_ahf_or_cshock = 1 AND s.age_years IS NOT NULL AND s.age_years >= 18.0
        ) AS n2,
        COUNT(*) FILTER (
            WHERE s.has_ahf_or_cshock = 1 AND s.age_years IS NOT NULL AND s.age_years >= 18.0
              AND s.unit_visit_num = 1 AND s.pid_stay_rank = 1
        ) AS n3,
        COUNT(*) FILTER (
            WHERE s.has_ahf_or_cshock = 1 AND s.age_years IS NOT NULL AND s.age_years >= 18.0
              AND s.unit_visit_num = 1 AND s.pid_stay_rank = 1
              AND s.icu_los_hours >= 24.0
        ) AS n4,
        COUNT(*) FILTER (
            WHERE s.has_ahf_or_cshock = 1 AND s.age_years IS NOT NULL AND s.age_years >= 18.0
              AND s.unit_visit_num = 1 AND s.pid_stay_rank = 1
              AND s.icu_los_hours >= 24.0 AND s.has_esrd_or_prior_rrt = 0
        ) AS n5,
        COUNT(*) FILTER (
            WHERE s.has_ahf_or_cshock = 1 AND s.age_years IS NOT NULL AND s.age_years >= 18.0
              AND s.unit_visit_num = 1 AND s.pid_stay_rank = 1
              AND s.icu_los_hours >= 24.0 AND s.has_esrd_or_prior_rrt = 0
              AND COALESCE(hq.is_qualified_hosp, 0) = 1
        ) AS n6
    FROM _eicu_stays_staged s
    LEFT JOIN _eicu_hosp_qualification hq ON s.hospitalid = hq.hospitalid
)
SELECT 'eicu_crd' AS database_source, 0 AS step_order, 'step0_all_icu_stays' AS step_code,
       'All ICU stays in eICU-CRD' AS step_label, n0 AS remaining_n, CAST(0 AS BIGINT) AS excluded_n FROM counts
UNION ALL
SELECT 'eicu_crd', 1, 'step1_ahf_or_cshock',
       'Acute heart failure or cardiogenic shock diagnosis', n1, n0 - n1 FROM counts
UNION ALL
SELECT 'eicu_crd', 2, 'step2_age_ge_18',
       'Adult patients aged >= 18 years', n2, n1 - n2 FROM counts
UNION ALL
SELECT 'eicu_crd', 3, 'step3_first_icu_stay',
       'First ICU stay per patient', n3, n2 - n3 FROM counts
UNION ALL
SELECT 'eicu_crd', 4, 'step4_icu_los_ge_24h',
       'ICU length of stay >= 24 hours', n4, n3 - n4 FROM counts
UNION ALL
SELECT 'eicu_crd', 5, 'step5_exclude_esrd_dialysis_tx',
       'Exclude ESRD, prior maintenance dialysis, or renal transplant (retain CKD Stage 3-4)', n5, n4 - n5 FROM counts
UNION ALL
SELECT 'eicu_crd', 6, 'step6_exclude_unqualified_hospitals',
       'Exclude hospitals without SCr/urine-output interface reporting (retain qualified hospitals)', n6, n5 - n6 FROM counts
ORDER BY step_order;

CREATE OR REPLACE TEMP TABLE _eicu_eligible_ids AS
SELECT
    c.cohort_stay_id,
    hq.eicu_high_completeness_hosp
FROM _eicu_step5_candidates c
JOIN _eicu_hosp_qualification hq
  ON c.hospitalid = hq.hospitalid
WHERE hq.is_qualified_hosp = 1;

CREATE OR REPLACE TEMP TABLE _eicu_inf_weights AS
SELECT
    inf.patientunitstayid AS cohort_stay_id,
    ROUND(AVG(TRY_CAST(inf.patientweight AS DOUBLE)), 2) AS inf_wt_kg
FROM eicu.infusionDrug inf
JOIN _eicu_eligible_ids el ON inf.patientunitstayid = el.cohort_stay_id
WHERE TRY_CAST(inf.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
GROUP BY inf.patientunitstayid;

-- 72h IV loop diuretic exposure flag for prespecified subgroup validation
CREATE OR REPLACE TEMP TABLE _eicu_iv_loop_72h AS
SELECT DISTINCT cohort_stay_id, 1 AS iv_loop_diuretic_72h_flag
FROM (
    SELECT el.cohort_stay_id
    FROM _eicu_eligible_ids el
    JOIN eicu.medication m ON el.cohort_stay_id = m.patientunitstayid
    WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
      AND LOWER(COALESCE(m.routeadmin, '')) LIKE '%iv%'
      AND (
          LOWER(COALESCE(m.drugname, '')) LIKE '%furosemide%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%lasix%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%torsemide%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%bumetanide%'
      )
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 4320.0
      AND COALESCE(TRY_CAST(m.drugstopoffset AS DOUBLE), TRY_CAST(m.drugstartoffset AS DOUBLE) + 60.0) > 0.0
    UNION
    SELECT el.cohort_stay_id
    FROM _eicu_eligible_ids el
    JOIN eicu.infusionDrug inf ON el.cohort_stay_id = inf.patientunitstayid
    WHERE (
          LOWER(COALESCE(inf.drugname, '')) LIKE '%furosemide%'
          OR LOWER(COALESCE(inf.drugname, '')) LIKE '%lasix%'
          OR LOWER(COALESCE(inf.drugname, '')) LIKE '%torsemide%'
          OR LOWER(COALESCE(inf.drugname, '')) LIKE '%bumetanide%'
      )
      AND TRY_CAST(inf.infusionoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
);

CREATE OR REPLACE TABLE cohort_base AS
SELECT
    'eicu_crd' AS database_source,
    s.cohort_stay_id,
    s.patient_id,
    s.hosp_stay_id,
    s.hospitalid,
    s.age_years,
    s.gender,
    COALESCE(
        CASE WHEN s.raw_adm_weight BETWEEN 25.0 AND 300.0 THEN ROUND(s.raw_adm_weight, 2) END,
        iw.inf_wt_kg,
        CASE WHEN s.raw_disch_weight BETWEEN 25.0 AND 300.0 THEN ROUND(s.raw_disch_weight, 2) END,
        CASE WHEN s.gender = 'M' THEN 78.0 ELSE 66.0 END
    ) AS weight_kg,
    CASE
        WHEN (s.raw_adm_weight BETWEEN 25.0 AND 300.0)
          OR iw.inf_wt_kg IS NOT NULL
          OR (s.raw_disch_weight BETWEEN 25.0 AND 300.0)
        THEN 0 ELSE 1
    END AS weight_imputed_flag,
    s.icu_los_hours,
    s.hosp_los_hours,
    s.has_cardiogenic_shock,
    s.baseline_ckd_flag,
    s.baseline_ckd_stage,
    COALESCE(el.eicu_high_completeness_hosp, 0) AS eicu_high_completeness_hosp,
    COALESCE(ivd.iv_loop_diuretic_72h_flag, 0) AS iv_loop_diuretic_72h_flag,
    s.hospitaladmitoffset,
    s.unitdischargeoffset,
    s.hospitaldischargeoffset,
    s.hospitaldischargestatus,
    s.unitdischargestatus
FROM _eicu_stays_staged s
JOIN _eicu_eligible_ids el ON s.cohort_stay_id = el.cohort_stay_id
LEFT JOIN _eicu_inf_weights iw ON s.cohort_stay_id = iw.cohort_stay_id
LEFT JOIN _eicu_iv_loop_72h ivd ON s.cohort_stay_id = ivd.cohort_stay_id;
