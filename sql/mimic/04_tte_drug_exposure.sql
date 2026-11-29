-- ============================================================================
-- MIMIC-IV v3.1 Target Trial Emulation (TTE) Statin Repurposing Module
-- Module: sql/mimic/04_tte_drug_exposure.sql
--
-- Target Repurposing Drug Axis:
--   - Primary Exposure: Atorvastatin (`atorvastatin` / `lipitor`) initiated within
--     48 hours after Time Zero (`icu_intime`), with exact hourly initiation timestamp,
--     mg dose, and high-intensity (>= 40 mg) indicator.
--   - Class-Effect & Prevalent-User Controls:
--       * Simvastatin (`simvastatin` / `zocor`) & other statin class markers
--       * Pre-ICU statin orders (`starttime < icu_intime`) distinguishing New-Users
--         from In-Hospital Continuers.
--   - Positivity / Safety & Lipid Baselines:
--       * Hepatic/Muscle Safety (`[-7d, +12h]`): ALT (`50861`), AST (`50878`),
--         Total Bilirubin (`50885`), Creatine Kinase (`50910`), plus contraindication
--         flag (`ALT > 200` OR `AST > 200` OR `CK > 1000`).
--       * Lipid Profile (`[-30d, +24h]`): LDL (`50905`/`50906`), HDL (`50904`),
--         Total Cholesterol (`50907`), Triglycerides (`51000`).
--   - Endpoints & Negative Control Outcomes (NCOs):
--       * Primary: 28d/90d mortality, KDIGO Stage 2-3 progression, Hospital CRRT.
--       * NCO 1 (`nco_uti_flag`): Urinary tract infection (ICD-10 `N390`/`T8351%`, ICD-9 `5990`/`99664`).
--       * NCO 2 (`nco_pressure_ulcer_flag`): Pressure ulcer (ICD-10 `L89%`, ICD-9 `7070%`/`7072%`).
--   - Phase 8 Confounders: `enteral_route_48h_flag` (+ `first_enteral_hr_48h`), `acs_ami_flag`,
--     `mech_vent_48h_flag` (+ `mech_vent_onset_hr`), weighted `charlson_proxy`, first-statin
--     molecule/dose/intensity (Active Comparator), and `time_to_make28_hr` passthrough.
-- ============================================================================

-- 1. Extract all statin prescriptions around hospitalization (`[-7d, +48h)`)
CREATE OR REPLACE TEMP TABLE _mimic_statin_rx AS
SELECT
    cb.cohort_stay_id,
    date_diff('minute', cb.icu_intime, CAST(rx.starttime AS TIMESTAMP)) / 60.0 AS start_hr,
    date_diff(
        'minute',
        cb.icu_intime,
        COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 24 HOUR)
    ) / 60.0 AS stop_hr,
    CASE
        WHEN LOWER(rx.drug) LIKE '%atorvastatin%' OR LOWER(rx.drug) LIKE '%lipitor%' THEN 'atorvastatin'
        WHEN LOWER(rx.drug) LIKE '%simvastatin%' OR LOWER(rx.drug) LIKE '%zocor%' THEN 'simvastatin'
        ELSE 'other_statin'
    END AS statin_subtype,
    CASE
        WHEN LOWER(rx.drug) LIKE '%atorvastatin%' OR LOWER(rx.drug) LIKE '%lipitor%' THEN 'atorvastatin'
        WHEN LOWER(rx.drug) LIKE '%simvastatin%' OR LOWER(rx.drug) LIKE '%zocor%' THEN 'simvastatin'
        WHEN LOWER(rx.drug) LIKE '%rosuvastatin%' OR LOWER(rx.drug) LIKE '%crestor%' THEN 'rosuvastatin'
        WHEN LOWER(rx.drug) LIKE '%pravastatin%' THEN 'pravastatin'
        WHEN LOWER(rx.drug) LIKE '%lovastatin%' THEN 'lovastatin'
        WHEN LOWER(rx.drug) LIKE '%fluvastatin%' THEN 'fluvastatin'
        ELSE 'pitavastatin'
    END AS statin_molecule,
    TRY_CAST(REGEXP_EXTRACT(CAST(rx.dose_val_rx AS VARCHAR), '([0-9]+(\.[0-9]+)?)', 1) AS DOUBLE) AS dose_mg
FROM mimic_hosp.prescriptions rx
JOIN cohort_base cb
  ON rx.subject_id = cb.subject_id AND rx.hadm_id = cb.hosp_stay_id
WHERE rx.drug IS NOT NULL
  AND (
      LOWER(rx.drug) LIKE '%atorvastatin%'
      OR LOWER(rx.drug) LIKE '%lipitor%'
      OR LOWER(rx.drug) LIKE '%simvastatin%'
      OR LOWER(rx.drug) LIKE '%zocor%'
      OR LOWER(rx.drug) LIKE '%rosuvastatin%'
      OR LOWER(rx.drug) LIKE '%crestor%'
      OR LOWER(rx.drug) LIKE '%pravastatin%'
      OR LOWER(rx.drug) LIKE '%lovastatin%'
      OR LOWER(rx.drug) LIKE '%fluvastatin%'
      OR LOWER(rx.drug) LIKE '%pitavastatin%'
  )
  AND CAST(rx.starttime AS TIMESTAMP) >= (cb.icu_intime - INTERVAL 7 DAY)
  AND CAST(rx.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 48 HOUR);

CREATE OR REPLACE TEMP TABLE _mimic_statin_summary AS
SELECT
    cb.cohort_stay_id,
    MAX(CASE WHEN sr.start_hr < 0.0 AND sr.statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) AS pre_icu_atorvastatin_flag,
    MAX(CASE WHEN sr.start_hr < 0.0 AND sr.statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) AS pre_icu_simvastatin_flag,
    MAX(CASE WHEN sr.start_hr < 0.0 THEN 1 ELSE 0 END) AS pre_icu_any_statin_flag,
    MAX(CASE WHEN sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) AS atorva_48h_flag,
    ROUND(
        MIN(sr.start_hr) FILTER (WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'atorvastatin'),
        3
    ) AS first_atorva_hr_48h,
    ARG_MIN(sr.dose_mg, sr.start_hr) FILTER (
        WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'atorvastatin' AND sr.dose_mg IS NOT NULL
    ) AS atorva_first_dose_mg,
    MAX(
        CASE
            WHEN sr.start_hr >= 0.0 AND sr.start_hr < 48.0
              AND sr.statin_subtype = 'atorvastatin' AND COALESCE(sr.dose_mg, 0.0) >= 40.0
            THEN 1 ELSE 0
        END
    ) AS atorva_high_intensity_48h_flag,
    MAX(CASE WHEN sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) AS simva_48h_flag,
    ROUND(
        MIN(sr.start_hr) FILTER (WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'simvastatin'),
        3
    ) AS first_simva_hr_48h,
    ARG_MIN(sr.dose_mg, sr.start_hr) FILTER (
        WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'simvastatin' AND sr.dose_mg IS NOT NULL
    ) AS simva_first_dose_mg,
    MAX(CASE WHEN sr.start_hr >= 0.0 AND sr.start_hr < 48.0 AND sr.statin_subtype = 'other_statin' THEN 1 ELSE 0 END) AS other_statin_48h_flag,
    MAX(CASE WHEN sr.start_hr >= 0.0 AND sr.start_hr < 48.0 THEN 1 ELSE 0 END) AS any_statin_48h_flag,
    ROUND(MIN(sr.start_hr) FILTER (WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0), 3) AS first_any_statin_hr_48h,
    -- Phase 8 Active Comparator: molecule/dose/intensity of the FIRST in-ICU statin order within 48h
    ARG_MIN(sr.statin_molecule, sr.start_hr) FILTER (WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0) AS first_statin_subtype_48h,
    ARG_MIN(sr.dose_mg, sr.start_hr) FILTER (WHERE sr.start_hr >= 0.0 AND sr.start_hr < 48.0) AS first_statin_dose_mg_48h
FROM cohort_base cb
LEFT JOIN _mimic_statin_rx sr ON cb.cohort_stay_id = sr.cohort_stay_id
GROUP BY cb.cohort_stay_id;

-- 2. Single-pass scan of `labevents` for Hepatic/CK Safety (`[-7d, +12h]`) & Lipid Profile (`[-30d, +24h]`)
CREATE OR REPLACE TEMP TABLE _mimic_safety_lipids AS
WITH sl_raw AS (
    SELECT
        cb.cohort_stay_id,
        le.itemid,
        date_diff('minute', cb.icu_intime, CAST(le.charttime AS TIMESTAMP)) / 60.0 AS hr_from_icu,
        TRY_CAST(le.valuenum AS DOUBLE) AS val
    FROM mimic_hosp.labevents le
    JOIN cohort_base cb ON le.subject_id = cb.subject_id
    WHERE le.itemid IN (50861, 50878, 50885, 50910, 50905, 50906, 50904, 50907, 51000)
      AND TRY_CAST(le.valuenum AS DOUBLE) > 0.0
      AND CAST(le.charttime AS TIMESTAMP) BETWEEN (cb.icu_intime - INTERVAL 30 DAY)
                                              AND (cb.icu_intime + INTERVAL 24 HOUR)
)
SELECT
    cb.cohort_stay_id,
    ROUND(MAX(sl.val) FILTER (WHERE sl.itemid = 50861 AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_alt_u_l,
    ROUND(MAX(sl.val) FILTER (WHERE sl.itemid = 50878 AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_ast_u_l,
    ROUND(MAX(sl.val) FILTER (WHERE sl.itemid = 50885 AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 2) AS baseline_bili_mg_dl,
    ROUND(MAX(sl.val) FILTER (WHERE sl.itemid = 50910 AND sl.hr_from_icu BETWEEN -168.0 AND 12.0), 1) AS baseline_ck_u_l,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.itemid IN (50905, 50906)), 1) AS baseline_ldl_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.itemid = 50904), 1) AS baseline_hdl_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.itemid = 50907), 1) AS baseline_total_chol_mg_dl,
    ROUND(ARG_MIN(sl.val, ABS(sl.hr_from_icu)) FILTER (WHERE sl.itemid = 51000), 1) AS baseline_triglycerides_mg_dl
FROM cohort_base cb
LEFT JOIN sl_raw sl ON cb.cohort_stay_id = sl.cohort_stay_id
GROUP BY cb.cohort_stay_id;

-- 3. Negative Control Outcomes (`nco_uti_flag`, `nco_pressure_ulcer_flag`)
CREATE OR REPLACE TEMP TABLE _mimic_nco_flags AS
SELECT
    cb.cohort_stay_id,
    MAX(
        CASE
            WHEN (dx.icd_version = 10 AND (UPPER(TRIM(dx.icd_code)) = 'N390' OR UPPER(TRIM(dx.icd_code)) LIKE 'T8351%'))
              OR (dx.icd_version = 9 AND TRIM(dx.icd_code) IN ('5990', '99664'))
            THEN 1 ELSE 0
        END
    ) AS nco_uti_flag,
    MAX(
        CASE
            WHEN (dx.icd_version = 10 AND UPPER(TRIM(dx.icd_code)) LIKE 'L89%')
              OR (dx.icd_version = 9 AND (TRIM(dx.icd_code) LIKE '7070%' OR TRIM(dx.icd_code) LIKE '7072%'))
            THEN 1 ELSE 0
        END
    ) AS nco_pressure_ulcer_flag
FROM cohort_base cb
LEFT JOIN mimic_hosp.diagnoses_icd dx
  ON cb.subject_id = dx.subject_id AND cb.hosp_stay_id = dx.hadm_id
GROUP BY cb.cohort_stay_id;

-- 3b. Phase 8 Confounders: Enteral Route Capability (0-48h), ACS/AMI, Invasive MV (0-48h), Charlson Proxy
-- Enteral capability: any NON-STATIN PO/NG/OG/tube prescription started in [0, 48h) or enteral nutrition
-- (`inputevents.ordercategoryname` Enteral Nutrition / Tube Feeding). Statin orders are excluded so the
-- flag is never mechanically determined by the exposure itself.
CREATE OR REPLACE TEMP TABLE _mimic_enteral_48h AS
WITH ent_events AS (
    SELECT
        cb.cohort_stay_id,
        date_diff('minute', cb.icu_intime, CAST(rx.starttime AS TIMESTAMP)) / 60.0 AS ev_hr
    FROM mimic_hosp.prescriptions rx
    JOIN cohort_base cb
      ON rx.subject_id = cb.subject_id AND rx.hadm_id = cb.hosp_stay_id
    WHERE rx.route IS NOT NULL
      AND REGEXP_MATCHES(
          UPPER(TRIM(CAST(rx.route AS VARCHAR))),
          '^(PO|ORAL|NG|OG|PO/NG|NG/PO|PO/OG|NG/OG|PO OR NG|G TUBE|J TUBE|GT|NGT|PEG|PEG-J|TUBE|ENTERAL|DHT)$'
      )
      AND NOT (
          LOWER(COALESCE(rx.drug, '')) LIKE '%statin%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%lipitor%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%zocor%'
          OR LOWER(COALESCE(rx.drug, '')) LIKE '%crestor%'
      )
      AND CAST(rx.starttime AS TIMESTAMP) >= cb.icu_intime
      AND CAST(rx.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 48 HOUR)
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        date_diff('minute', cb.icu_intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0 AS ev_hr
    FROM mimic_icu.inputevents ie
    JOIN cohort_base cb ON ie.stay_id = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(CAST(ie.ordercategoryname AS VARCHAR), '')) LIKE '%enteral%'
        OR LOWER(COALESCE(CAST(ie.ordercategoryname AS VARCHAR), '')) LIKE '%tube feed%'
    )
      AND CAST(ie.starttime AS TIMESTAMP) >= cb.icu_intime
      AND CAST(ie.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 48 HOUR)
)
SELECT
    cohort_stay_id,
    1 AS enteral_route_48h_flag,
    ROUND(GREATEST(0.0, MIN(ev_hr)), 3) AS first_enteral_hr_48h
FROM ent_events
GROUP BY cohort_stay_id;

-- Invasive mechanical ventilation overlapping [0, 48h) (`procedureevents` itemid 225792)
CREATE OR REPLACE TEMP TABLE _mimic_mv_48h AS
SELECT
    cb.cohort_stay_id,
    1 AS mech_vent_48h_flag,
    ROUND(GREATEST(0.0, MIN(date_diff('minute', cb.icu_intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0)), 3) AS mech_vent_onset_hr
FROM mimic_icu.procedureevents pe
JOIN cohort_base cb ON pe.stay_id = cb.cohort_stay_id
WHERE pe.itemid = 225792
  AND CAST(pe.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 48 HOUR)
  AND COALESCE(CAST(pe.endtime AS TIMESTAMP), CAST(pe.starttime AS TIMESTAMP) + INTERVAL 1 HOUR) > cb.icu_intime
GROUP BY cb.cohort_stay_id;

-- ACS/AMI indication + weighted Charlson proxy (Quan-style ICD-9/10 mapping; hospitalization-level codes)
CREATE OR REPLACE TEMP TABLE _mimic_comorb AS
WITH dx AS (
    SELECT
        cb.cohort_stay_id,
        dx.icd_version AS ver,
        UPPER(REPLACE(TRIM(CAST(dx.icd_code AS VARCHAR)), '.', '')) AS code
    FROM cohort_base cb
    JOIN mimic_hosp.diagnoses_icd dx
      ON cb.subject_id = dx.subject_id AND cb.hosp_stay_id = dx.hadm_id
),
flags AS (
    SELECT
        cohort_stay_id,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(I21|I22|I24|I200)'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^(410|411)')) THEN 1 ELSE 0 END) AS acs_ami_flag,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^E1[0-4]'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^250')) THEN 1 ELSE 0 END) AS dm_any,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^E1[0-4][2-57]'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^250[4-7]')) THEN 1 ELSE 0 END) AS dm_compl,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^I2[0-5]'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^41[0-4]')) THEN 1 ELSE 0 END) AS cad,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(G45|G46|I6[0-9])'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^43[0-8]')) THEN 1 ELSE 0 END) AS stroke,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(J4[0-7]|J6[0-7])'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^(49[0-9]|50[0-5])')) THEN 1 ELSE 0 END) AS copd,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(B18|K70|K71|K73|K74|K760|K76[2-4]|K768|K769|Z944)'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^(070|571|5733|5734|5738|5739|V427)')) THEN 1 ELSE 0 END) AS liver_mild,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(I850|I859|I864|I982|K704|K711|K721|K729|K76[5-7])'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^(456[0-2]|572[2-8])')) THEN 1 ELSE 0 END) AS liver_severe,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^(C[0-6][0-9]|C7[0-6]|C8[1-9]|C9[0-7])'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^(1[4-6][0-9]|17[0-2]|17[4-9]|18[0-9]|19[0-5]|20[0-8])')) THEN 1 ELSE 0 END) AS malig,
        MAX(CASE WHEN (ver = 10 AND REGEXP_MATCHES(code, '^C(7[7-9]|80)'))
                   OR (ver = 9 AND REGEXP_MATCHES(code, '^19[6-9]')) THEN 1 ELSE 0 END) AS metast
    FROM dx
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
JOIN _mimic_statin_summary ss ON cb.cohort_stay_id = ss.cohort_stay_id
JOIN _mimic_safety_lipids sl ON cb.cohort_stay_id = sl.cohort_stay_id
LEFT JOIN w0_sofa ws ON cb.cohort_stay_id = ws.cohort_stay_id
LEFT JOIN _mimic_nco_flags nco ON cb.cohort_stay_id = nco.cohort_stay_id
LEFT JOIN _mimic_enteral_48h en ON cb.cohort_stay_id = en.cohort_stay_id
LEFT JOIN _mimic_mv_48h mv ON cb.cohort_stay_id = mv.cohort_stay_id
LEFT JOIN _mimic_comorb cm ON cb.cohort_stay_id = cm.cohort_stay_id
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
hr_rx AS (
    SELECT
        cohort_stay_id,
        CAST(FLOOR(start_hr) AS INTEGER) AS init_hr_int,
        MAX(CASE WHEN statin_subtype = 'atorvastatin' THEN 1 ELSE 0 END) AS atorva_given_hr,
        MAX(CASE WHEN statin_subtype = 'atorvastatin' THEN dose_mg END) AS atorva_dose_mg_hr,
        MAX(CASE WHEN statin_subtype = 'simvastatin' THEN 1 ELSE 0 END) AS simva_given_hr
    FROM _mimic_statin_rx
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
JOIN _mimic_statin_summary ss ON g.cohort_stay_id = ss.cohort_stay_id
LEFT JOIN hr_rx r ON g.cohort_stay_id = r.cohort_stay_id AND g.hour_idx = r.init_hr_int
ORDER BY g.cohort_stay_id, g.hour_idx;
