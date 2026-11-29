-- ============================================================================
-- eICU-CRD v2.0 Target Trial Emulation (TTE) Statin Repurposing Module
-- Module: sql/eicu/04_tte_drug_exposure.sql
--
-- Harmonized 1:1 with `sql/mimic/04_tte_drug_exposure.sql`:
--   - Pre-ICU / Outpatient Home Statins: `eicu.admissionDrug` + `eicu.medication`
--     with `drugstartoffset < 0`.
--   - Time Zero (`offset = 0`) to `+48h` (`2880 min`): exact hourly initiation,
--     dose (`mg`), Atorvastatin vs Simvastatin / other statin class markers.
--   - Safety (`[-7d, +12h]`) & Lipid (`[-30d, +24h]`) Baselines from `eicu.lab`:
--     `ALT (SGPT)`, `AST (SGOT)`, `total bilirubin`, `CPK`, `LDL`, `HDL`,
--     `total cholesterol`, `triglycerides`.
--   - Primary Endpoints + 2 Prespecified Negative Control Outcomes (`nco_uti_flag`,
--     `nco_pressure_ulcer_flag`).
--   - Phase 8 Confounders: `enteral_route_48h_flag`, `acs_ami_flag`, `mech_vent_48h_flag`,
--     weighted `charlson_proxy`, first-statin molecule/dose/intensity, `time_to_make28_hr`.
-- ============================================================================

-- 1. Pre-ICU home statins (`admissionDrug`) & in-hospital statin orders (`medication`)
CREATE OR REPLACE TEMP TABLE _eicu_home_statins AS
SELECT
    cb.cohort_stay_id,
    MAX(
        CASE
            WHEN LOWER(COALESCE(ad.drugname, '')) LIKE '%atorvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%lipitor%'
            THEN 1 ELSE 0
        END
    ) AS home_atorva,
    MAX(
        CASE
            WHEN LOWER(COALESCE(ad.drugname, '')) LIKE '%simvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%zocor%'
            THEN 1 ELSE 0
        END
    ) AS home_simva,
    MAX(
        CASE
            WHEN LOWER(COALESCE(ad.drugname, '')) LIKE '%atorvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%lipitor%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%simvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%zocor%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%rosuvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%crestor%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%pravastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%lovastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%fluvastatin%'
              OR LOWER(COALESCE(ad.drugname, '')) LIKE '%pitavastatin%'
            THEN 1 ELSE 0
        END
    ) AS home_any_statin
FROM cohort_base cb
LEFT JOIN eicu.admissionDrug ad
  ON cb.cohort_stay_id = ad.patientunitstayid
GROUP BY cb.cohort_stay_id;

CREATE OR REPLACE TEMP TABLE _eicu_statin_med AS
SELECT
    cb.cohort_stay_id,
    TRY_CAST(m.drugstartoffset AS DOUBLE) / 60.0 AS start_hr,
    CASE
        WHEN LOWER(m.drugname) LIKE '%atorvastatin%' OR LOWER(m.drugname) LIKE '%lipitor%' THEN 'atorvastatin'
        WHEN LOWER(m.drugname) LIKE '%simvastatin%' OR LOWER(m.drugname) LIKE '%zocor%' THEN 'simvastatin'
        ELSE 'other_statin'
    END AS statin_subtype,
    CASE
        WHEN LOWER(m.drugname) LIKE '%atorvastatin%' OR LOWER(m.drugname) LIKE '%lipitor%' THEN 'atorvastatin'
        WHEN LOWER(m.drugname) LIKE '%simvastatin%' OR LOWER(m.drugname) LIKE '%zocor%' THEN 'simvastatin'
        WHEN LOWER(m.drugname) LIKE '%rosuvastatin%' OR LOWER(m.drugname) LIKE '%crestor%' THEN 'rosuvastatin'
        WHEN LOWER(m.drugname) LIKE '%pravastatin%' THEN 'pravastatin'
        WHEN LOWER(m.drugname) LIKE '%lovastatin%' THEN 'lovastatin'
        WHEN LOWER(m.drugname) LIKE '%fluvastatin%' THEN 'fluvastatin'
        ELSE 'pitavastatin'
    END AS statin_molecule,
    TRY_CAST(REGEXP_EXTRACT(CAST(m.dosage AS VARCHAR), '([0-9]+(\.[0-9]+)?)', 1) AS DOUBLE) AS dose_mg
FROM eicu.medication m
JOIN cohort_base cb
  ON m.patientunitstayid = cb.cohort_stay_id
WHERE m.drugname IS NOT NULL
  AND COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
  AND (
      LOWER(m.drugname) LIKE '%atorvastatin%'
      OR LOWER(m.drugname) LIKE '%lipitor%'
      OR LOWER(m.drugname) LIKE '%simvastatin%'
      OR LOWER(m.drugname) LIKE '%zocor%'
      OR LOWER(m.drugname) LIKE '%rosuvastatin%'
      OR LOWER(m.drugname) LIKE '%crestor%'
      OR LOWER(m.drugname) LIKE '%pravastatin%'
      OR LOWER(m.drugname) LIKE '%lovastatin%'
      OR LOWER(m.drugname) LIKE '%fluvastatin%'
      OR LOWER(m.drugname) LIKE '%pitavastatin%'
  )
  AND TRY_CAST(m.drugstartoffset AS DOUBLE) >= -10080.0
  AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 2880.0;

CREATE OR REPLACE TEMP TABLE _eicu_statin_summary AS
SELECT
    cb.cohort_stay_id,
    CASE
        WHEN COALESCE(hs.home_atorva, 0) = 1
          OR MAX(CASE WHEN sm.start_hr < 0.0 AND sm.statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) = 1
        THEN 1 ELSE 0
    END AS pre_icu_atorvastatin_flag,
    CASE
        WHEN COALESCE(hs.home_simva, 0) = 1
          OR MAX(CASE WHEN sm.start_hr < 0.0 AND sm.statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) = 1
        THEN 1 ELSE 0
    END AS pre_icu_simvastatin_flag,
    CASE
        WHEN COALESCE(hs.home_any_statin, 0) = 1
          OR MAX(CASE WHEN sm.start_hr < 0.0 THEN 1 ELSE 0 END) = 1
        THEN 1 ELSE 0
    END AS pre_icu_any_statin_flag,
    MAX(CASE WHEN sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) AS atorva_48h_flag,
    ROUND(
        MIN(sm.start_hr) FILTER (WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'atorvastatin'),
        3
    ) AS first_atorva_hr_48h,
    ARG_MIN(sm.dose_mg, sm.start_hr) FILTER (
        WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'atorvastatin' AND sm.dose_mg IS NOT NULL
    ) AS atorva_first_dose_mg,
    MAX(
        CASE
            WHEN sm.start_hr >= 0.0 AND sm.start_hr < 48.0
              AND sm.statin_subtype = 'atorvastatin' AND COALESCE(sm.dose_mg, 0.0) >= 40.0
            THEN 1 ELSE 0
        END
    ) AS atorva_high_intensity_48h_flag,
    MAX(CASE WHEN sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) AS simva_48h_flag,
    ROUND(
        MIN(sm.start_hr) FILTER (WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'simvastatin'),
        3
    ) AS first_simva_hr_48h,
    ARG_MIN(sm.dose_mg, sm.start_hr) FILTER (
        WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'simvastatin' AND sm.dose_mg IS NOT NULL
    ) AS simva_first_dose_mg,
    MAX(CASE WHEN sm.start_hr >= 0.0 AND sm.start_hr < 48.0 AND sm.statin_subtype = 'other_statin' THEN 1 ELSE 0 END) AS other_statin_48h_flag,
    MAX(CASE WHEN sm.start_hr >= 0.0 AND sm.start_hr < 48.0 THEN 1 ELSE 0 END) AS any_statin_48h_flag,
    ROUND(MIN(sm.start_hr) FILTER (WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0), 3) AS first_any_statin_hr_48h,
    -- Phase 8 Active Comparator: molecule/dose/intensity of the FIRST in-ICU statin order within 48h
    ARG_MIN(sm.statin_molecule, sm.start_hr) FILTER (WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0) AS first_statin_subtype_48h,
    ARG_MIN(sm.dose_mg, sm.start_hr) FILTER (WHERE sm.start_hr >= 0.0 AND sm.start_hr < 48.0) AS first_statin_dose_mg_48h
FROM cohort_base cb
LEFT JOIN _eicu_home_statins hs ON cb.cohort_stay_id = hs.cohort_stay_id
LEFT JOIN _eicu_statin_med sm ON cb.cohort_stay_id = sm.cohort_stay_id
GROUP BY cb.cohort_stay_id, hs.home_atorva, hs.home_simva, hs.home_any_statin;

-- 2. Single-pass scan of `eicu.lab` for Hepatic/CK Safety & Lipid Profile
CREATE OR REPLACE TEMP TABLE _eicu_safety_lipids AS
WITH sl_raw AS (
    SELECT
        cb.cohort_stay_id,
        LOWER(TRIM(COALESCE(l.labname, ''))) AS lname,
        TRY_CAST(l.labresultoffset AS DOUBLE) / 60.0 AS hr_from_icu,
        TRY_CAST(l.labresult AS DOUBLE) AS val
    FROM eicu.lab l
    JOIN cohort_base cb ON l.patientunitstayid = cb.cohort_stay_id
    WHERE LOWER(TRIM(COALESCE(l.labname, ''))) IN (
        'alt (sgpt)', 'ast (sgot)', 'total bilirubin', 'cpk',
        'ldl', 'hdl', 'total cholesterol', 'triglycerides'
    )
      AND TRY_CAST(l.labresult AS DOUBLE) > 0.0
      AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -43200.0 AND 1440.0
)
SELECT
    cb.cohort_stay_id,
    ROUND(MAX(sl.val) FILTER (WHERE sl.lname = 'alt (sgpt)' AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_alt_u_l,
    ROUND(MAX(sl.val) FILTER (WHERE sl.lname = 'ast (sgot)' AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_ast_u_l,
    ROUND(MAX(sl.val) FILTER (WHERE sl.lname = 'total bilirubin' AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 2) AS baseline_bili_mg_dl,
    ROUND(MAX(sl.val) FILTER (WHERE sl.lname = 'cpk' AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_ck_u_l,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.lname = 'ldl'), 1) AS baseline_ldl_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.lname = 'hdl'), 1) AS baseline_hdl_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.lname = 'total cholesterol'), 1) AS baseline_total_chol_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.lname = 'triglycerides'), 1) AS baseline_triglycerides_mg_dl
FROM cohort_base cb
LEFT JOIN sl_raw sl ON cb.cohort_stay_id = sl.cohort_stay_id
GROUP BY cb.cohort_stay_id;

-- 3. Negative Control Outcomes (`nco_uti_flag`, `nco_pressure_ulcer_flag`)
CREATE OR REPLACE TEMP TABLE _eicu_nco_flags AS
SELECT
    cb.cohort_stay_id,
    MAX(
        CASE
            WHEN LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%urinary tract infection%'
              OR COALESCE(dx.icd9code, '') LIKE '%599.0%'
              OR UPPER(COALESCE(dx.icd9code, '')) LIKE '%N39.0%'
            THEN 1 ELSE 0
        END
    ) AS nco_uti_flag,
    MAX(
        CASE
            WHEN LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%decubitus%'
              OR LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%pressure ulcer%'
              OR COALESCE(dx.icd9code, '') LIKE '%707.0%'
              OR UPPER(COALESCE(dx.icd9code, '')) LIKE '%L89%'
            THEN 1 ELSE 0
        END
    ) AS nco_pressure_ulcer_flag
FROM cohort_base cb
LEFT JOIN eicu.diagnosis dx
  ON cb.cohort_stay_id = dx.patientunitstayid
GROUP BY cb.cohort_stay_id;

-- 3b. Phase 8 Confounders harmonized 1:1 with MIMIC-IV
-- Enteral capability: NON-STATIN enteral-route medication (`routeadmin`) in [0, 48h), enteral/tube-feed
-- intake (`intakeOutput`), or enteral-feeds treatment documentation.
CREATE OR REPLACE TEMP TABLE _eicu_enteral_48h AS
WITH ent_events AS (
    SELECT
        cb.cohort_stay_id,
        TRY_CAST(m.drugstartoffset AS DOUBLE) / 60.0 AS ev_hr
    FROM eicu.medication m
    JOIN cohort_base cb ON m.patientunitstayid = cb.cohort_stay_id
    WHERE m.routeadmin IS NOT NULL
      AND REGEXP_MATCHES(
          LOWER(TRIM(CAST(m.routeadmin AS VARCHAR))),
          '(^|[^a-z])(po|oral|orally|ng|og|ngt|peg|enteral|per tube|tube|g-tube|j-tube|g tube|j tube|gt|feeding tube)([^a-z]|$)'
      )
      AND NOT REGEXP_MATCHES(LOWER(TRIM(CAST(m.routeadmin AS VARCHAR))), '(sublingual|inhal|intraven|iv|subcut|topical)')
      AND COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
      AND NOT (
          LOWER(COALESCE(m.drugname, '')) LIKE '%statin%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%lipitor%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%zocor%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%crestor%'
      )
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 2880.0
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0 AS ev_hr
    FROM eicu.intakeOutput io
    JOIN cohort_base cb ON io.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(io.celllabel, '')) LIKE '%enteral%'
        OR LOWER(COALESCE(io.celllabel, '')) LIKE '%tube feed%'
        OR LOWER(COALESCE(io.cellpath, '')) LIKE '%enteral%'
    )
      AND COALESCE(TRY_CAST(io.cellvaluenumeric AS DOUBLE), 0.0) > 0.0
      AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) < 2880.0
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0 AS ev_hr
    FROM eicu.treatment tx
    JOIN cohort_base cb ON tx.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%enteral feeds%'
        OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%tube feeding%'
    )
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) < 2880.0
)
SELECT
    cohort_stay_id,
    1 AS enteral_route_48h_flag,
    ROUND(GREATEST(0.0, MIN(ev_hr)), 3) AS first_enteral_hr_48h
FROM ent_events
GROUP BY cohort_stay_id;

-- Invasive mechanical ventilation in [0, 48h): treatment documentation or ventilator-only respiratory
-- charting labels (timed); APACHE day-1 `intubated = 1` as untimed fallback (onset assigned 0h).
CREATE OR REPLACE TEMP TABLE _eicu_mv_48h AS
WITH mv_events AS (
    SELECT
        cb.cohort_stay_id,
        TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0 AS ev_hr
    FROM eicu.treatment tx
    JOIN cohort_base cb ON tx.patientunitstayid = cb.cohort_stay_id
    WHERE LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%mechanical ventilation%'
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) >= -1440.0
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) < 2880.0
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        TRY_CAST(rc.respchartoffset AS DOUBLE) / 60.0 AS ev_hr
    FROM eicu.respiratoryCharting rc
    JOIN cohort_base cb ON rc.patientunitstayid = cb.cohort_stay_id
    WHERE LOWER(TRIM(COALESCE(rc.respchartvaluelabel, ''))) IN (
        'tidal volume (set)', 'vent rate', 'tv/kg ibw', 'plateau pressure'
    )
      AND TRY_CAST(rc.respchartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(rc.respchartoffset AS DOUBLE) < 2880.0
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        0.0 AS ev_hr
    FROM eicu.apacheApsVar av
    JOIN cohort_base cb ON av.patientunitstayid = cb.cohort_stay_id
    WHERE TRY_CAST(av.intubated AS INTEGER) = 1
)
SELECT
    cohort_stay_id,
    1 AS mech_vent_48h_flag,
    ROUND(GREATEST(0.0, MIN(ev_hr)), 3) AS mech_vent_onset_hr
FROM mv_events
GROUP BY cohort_stay_id;

-- ACS/AMI indication + weighted Charlson proxy (diagnosis strings/ICD + pastHistory paths)
CREATE OR REPLACE TEMP TABLE _eicu_comorb AS
WITH txt AS (
    SELECT
        cb.cohort_stay_id,
        LOWER(COALESCE(dx.diagnosisstring, '')) AS t,
        UPPER(COALESCE(dx.icd9code, '')) AS icd,
        1 AS is_dx
    FROM cohort_base cb
    JOIN eicu.diagnosis dx ON cb.cohort_stay_id = dx.patientunitstayid
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        LOWER(COALESCE(ph.pasthistorypath, '')) AS t,
        '' AS icd,
        0 AS is_dx
    FROM cohort_base cb
    JOIN eicu.pastHistory ph ON cb.cohort_stay_id = ph.patientunitstayid
),
flags AS (
    SELECT
        cohort_stay_id,
        MAX(CASE WHEN is_dx = 1 AND (
                (t LIKE '%acute coronary syndrome%' OR t LIKE '%acute myocardial infarction%'
                 OR t LIKE '%stemi%' OR t LIKE '%non-st elevation%')
                OR REGEXP_MATCHES(icd, '(^|[ ,])(410\.|411\.|I21\.|I22\.|I24\.)')
             ) THEN 1 ELSE 0 END) AS acs_ami_flag,
        MAX(CASE WHEN t LIKE '%diabet%' OR REGEXP_MATCHES(icd, '(^|[ ,])(250\.|E1[0-4]\.)') THEN 1 ELSE 0 END) AS dm_any,
        MAX(CASE WHEN t LIKE '%diabet%' AND (t LIKE '%nephropathy%' OR t LIKE '%ketoacidosis%'
                 OR t LIKE '%retinopathy%' OR t LIKE '%neuropathy%' OR t LIKE '%hyperosmolar%') THEN 1 ELSE 0 END) AS dm_compl,
        MAX(CASE WHEN t LIKE '%coronary artery disease%' OR t LIKE '%myocardial infarction%' OR t LIKE '%/mi - %'
                 OR t LIKE '%angina%' OR t LIKE '%cabg%' OR t LIKE '%ashd%' THEN 1 ELSE 0 END) AS cad,
        MAX(CASE WHEN t LIKE '%stroke%' OR t LIKE '%cerebrovascular%' OR t LIKE '%/cva%' OR t LIKE '%transient ischemic%'
                 OR t LIKE '%/tia%' THEN 1 ELSE 0 END) AS stroke,
        MAX(CASE WHEN t LIKE '%copd%' OR t LIKE '%chronic obstructive%' OR t LIKE '%emphysema%'
                 OR t LIKE '%chronic bronchitis%' THEN 1 ELSE 0 END) AS copd,
        MAX(CASE WHEN t LIKE '%cirrhosis%' OR t LIKE '%chronic hepatitis%' OR t LIKE '%chronic liver%' THEN 1 ELSE 0 END) AS liver_mild,
        MAX(CASE WHEN t LIKE '%varices%' OR t LIKE '%hepatic encephalopathy%' OR t LIKE '%portal hypertension%'
                 OR t LIKE '%hepatorenal%' THEN 1 ELSE 0 END) AS liver_severe,
        MAX(CASE WHEN t LIKE '%cancer%' OR t LIKE '%carcinoma%' OR t LIKE '%malignan%' OR t LIKE '%lymphoma%'
                 OR t LIKE '%leukemia%' OR t LIKE '%myeloma%' THEN 1 ELSE 0 END) AS malig,
        MAX(CASE WHEN t LIKE '%metasta%' THEN 1 ELSE 0 END) AS metast
    FROM txt
    GROUP BY cohort_stay_id
)
SELECT
    cohort_stay_id,
    acs_ami_flag,
    (CASE WHEN dm_compl = 1 THEN 2 WHEN dm_any = 1 THEN 1 ELSE 0 END)
      + cad + stroke + copd
      + (CASE WHEN liver_severe = 1 THEN 3 WHEN liver_mild = 1 THEN 1 ELSE 0 END)
      + (CASE WHEN metast = 1 THEN 6 WHEN malig = 1 THEN 2 ELSE 0 END) AS charlson_proxy
FROM flags;

-- 4. Patient-Level TTE Analytic Table (`tte_cohort`)
CREATE OR REPLACE TABLE tte_cohort AS
WITH w0_sofa AS (
    SELECT cohort_stay_id, non_renal_sofa AS non_renal_sofa_w0
    FROM timeseries_72h
    WHERE window_idx = 0
)
SELECT
    cb.database_source,
    cb.cohort_stay_id,
    cb.age_years,
    cb.gender,
    cb.weight_kg,
    cb.baseline_ckd_flag,
    cb.baseline_ckd_stage,
    cb.has_cardiogenic_shock,
    cb.eicu_high_completeness_hosp,
    cb.iv_loop_diuretic_72h_flag,
    COALESCE(ws.non_renal_sofa_w0, 0) AS non_renal_sofa_w0,
    bb.baseline_lactate_mmol_l,
    bb.lactate_missing_flag,
    bb.baseline_lactate_imputed,
    ss.pre_icu_atorvastatin_flag,
    ss.pre_icu_simvastatin_flag,
    ss.pre_icu_any_statin_flag,
    ss.atorva_48h_flag,
    ss.first_atorva_hr_48h,
    ss.atorva_first_dose_mg,
    ss.atorva_high_intensity_48h_flag,
    ss.simva_48h_flag,
    ss.first_simva_hr_48h,
    ss.simva_first_dose_mg,
    ss.other_statin_48h_flag,
    ss.any_statin_48h_flag,
    ss.first_any_statin_hr_48h,
    CASE WHEN ss.pre_icu_any_statin_flag = 0 AND ss.atorva_48h_flag = 1 THEN 1 ELSE 0 END AS new_initiator_atorva_48h_flag,
    sl.baseline_alt_u_l,
    sl.baseline_ast_u_l,
    sl.baseline_bili_mg_dl,
    sl.baseline_ck_u_l,
    sl.baseline_ldl_mg_dl,
    sl.baseline_hdl_mg_dl,
    sl.baseline_total_chol_mg_dl,
    sl.baseline_triglycerides_mg_dl,
    CASE
        WHEN sl.baseline_alt_u_l IS NOT NULL OR sl.baseline_ast_u_l IS NOT NULL OR sl.baseline_ck_u_l IS NOT NULL
        THEN 1 ELSE 0
    END AS liver_safety_measured_flag,
    CASE
        WHEN sl.baseline_ldl_mg_dl IS NOT NULL OR sl.baseline_total_chol_mg_dl IS NOT NULL OR sl.baseline_triglycerides_mg_dl IS NOT NULL
        THEN 1 ELSE 0
    END AS lipid_panel_measured_flag,
    CASE
        WHEN COALESCE(sl.baseline_alt_u_l, 0.0) > 200.0
          OR COALESCE(sl.baseline_ast_u_l, 0.0) > 200.0
          OR COALESCE(sl.baseline_ck_u_l, 0.0) > 1000.0
        THEN 1 ELSE 0
    END AS statin_safety_contraindication_flag,
    ko.death_28d,
    ko.death_in_hosp_28d,
    ko.death_90d,
    ko.death_in_hosp,
    ko.followup_days,
    ko.aki_stage23_flag,
    ko.aki_stage23_scr_only_7d,
    ko.fg_aki23_status,
    ko.fg_aki23_time_hr,
    ko.fg_aki23_scr_status,
    ko.fg_aki23_scr_time_hr,
    ko.crrt_hosp_flag,
    ko.fg_crrt_status,
    ko.fg_crrt_time_hr,
    ko.make28_in_hosp,
    COALESCE(nco.nco_uti_flag, 0) AS nco_uti_flag,
    COALESCE(nco.nco_pressure_ulcer_flag, 0) AS nco_pressure_ulcer_flag,
    ko.time_to_make28_hr,
    ko.make28_event_flag,
    ko.last_hosp_scr_28d_hr,
    ss.first_statin_subtype_48h,
    ss.first_statin_dose_mg_48h,
    CASE
        WHEN (ss.first_statin_subtype_48h = 'atorvastatin' AND COALESCE(ss.first_statin_dose_mg_48h, 0.0) >= 40.0)
          OR (ss.first_statin_subtype_48h = 'rosuvastatin' AND COALESCE(ss.first_statin_dose_mg_48h, 0.0) >= 20.0)
        THEN 1 ELSE 0
    END AS first_statin_high_intensity_flag,
    COALESCE(en.enteral_route_48h_flag, 0) AS enteral_route_48h_flag,
    en.first_enteral_hr_48h,
    COALESCE(mv.mech_vent_48h_flag, 0) AS mech_vent_48h_flag,
    mv.mech_vent_onset_hr,
    COALESCE(cm.acs_ami_flag, 0) AS acs_ami_flag,
    COALESCE(cm.charlson_proxy, 0) AS charlson_proxy
FROM cohort_base cb
JOIN kdigo_outcomes ko ON cb.cohort_stay_id = ko.cohort_stay_id
JOIN baseline_biomarkers bb ON cb.cohort_stay_id = bb.cohort_stay_id
JOIN _eicu_statin_summary ss ON cb.cohort_stay_id = ss.cohort_stay_id
JOIN _eicu_safety_lipids sl ON cb.cohort_stay_id = sl.cohort_stay_id
LEFT JOIN w0_sofa ws ON cb.cohort_stay_id = ws.cohort_stay_id
LEFT JOIN _eicu_nco_flags nco ON cb.cohort_stay_id = nco.cohort_stay_id
LEFT JOIN _eicu_enteral_48h en ON cb.cohort_stay_id = en.cohort_stay_id
LEFT JOIN _eicu_mv_48h mv ON cb.cohort_stay_id = mv.cohort_stay_id
LEFT JOIN _eicu_comorb cm ON cb.cohort_stay_id = cm.cohort_stay_id
ORDER BY cb.cohort_stay_id;

-- 5. Hourly Grace-Period Exposure Panel (`tte_statin_hourly_48h`, `hour_idx = 0..47`)
CREATE OR REPLACE TABLE tte_statin_hourly_48h AS
WITH hr_grid AS (
    SELECT
        cb.database_source,
        cb.cohort_stay_id,
        LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) AS max_active_hr,
        gs.hour_idx
    FROM cohort_base cb
    JOIN kdigo_outcomes ko ON cb.cohort_stay_id = ko.cohort_stay_id
    CROSS JOIN generate_series(0, 47) AS gs(hour_idx)
    WHERE LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) > gs.hour_idx
),
hr_med AS (
    SELECT
        cohort_stay_id,
        CAST(FLOOR(start_hr) AS INTEGER) AS init_hr_int,
        MAX(CASE WHEN statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) AS atorva_given_hr,
        MAX(CASE WHEN statin_subtype = 'atorvastatin' THEN dose_mg END) AS atorva_dose_mg_hr,
        MAX(CASE WHEN statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) AS simva_given_hr
    FROM _eicu_statin_med
    WHERE start_hr >= 0.0 AND start_hr < 48.0
    GROUP BY cohort_stay_id, 2
)
SELECT
    g.database_source,
    g.cohort_stay_id,
    g.hour_idx,
    COALESCE(r.atorva_given_hr, 0) AS atorva_given_hr,
    r.atorva_dose_mg_hr,
    CASE
        WHEN ss.first_atorva_hr_48h IS NOT NULL AND g.hour_idx >= FLOOR(ss.first_atorva_hr_48h)
        THEN 1 ELSE 0
    END AS atorva_cum_initiated,
    COALESCE(r.simva_given_hr, 0) AS simva_given_hr,
    CASE
        WHEN ss.first_simva_hr_48h IS NOT NULL AND g.hour_idx >= FLOOR(ss.first_simva_hr_48h)
        THEN 1 ELSE 0
    END AS simva_cum_initiated,
    CASE
        WHEN ss.first_any_statin_hr_48h IS NOT NULL AND g.hour_idx >= FLOOR(ss.first_any_statin_hr_48h)
        THEN 1 ELSE 0
    END AS any_statin_cum_initiated,
    CASE WHEN g.max_active_hr >= (g.hour_idx + 1.0) THEN 1 ELSE 0 END AS alive_in_icu_end_of_hr
FROM hr_grid g
JOIN _eicu_statin_summary ss ON g.cohort_stay_id = ss.cohort_stay_id
LEFT JOIN hr_med r ON g.cohort_stay_id = r.cohort_stay_id AND g.hour_idx = r.init_hr_int
ORDER BY g.cohort_stay_id, g.hour_idx;
