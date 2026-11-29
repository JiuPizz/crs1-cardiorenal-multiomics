-- ============================================================================
-- eICU-CRD v2.0 72-Hour Longitudinal Feature Engineering (6 x 12h Windows)
-- Module: sql/eicu/03_72h_timeseries.sql
--
-- Harmonized 1:1 with `sql/mimic/03_72h_timeseries.sql`.
-- Key eICU-specific Safeguards:
--   1. `infusionDrug` mixed-unit parser (`mcg/kg/min`, `mcg/min`, `mcg/hr`, `mg/hr`,
--      and `ml/hr` via `drugamount / volumeoffluid` concentration conversion)
--      with `TRY_CAST` protection against non-numeric `drugrate` strings (`'OFF'`, etc.).
--   2. Loop diuretic 40mg IV furosemide equivalence across `medication` & `infusionDrug`.
--   3. Non-renal SOFA (0..20) combining `lab`, `vitalPeriodic`, `vitalAperiodic`,
--      `respiratoryCharting`, `nurseCharting`, and `apacheApsVar`.
-- ============================================================================

CREATE OR REPLACE TEMP TABLE _eicu_win_grid AS
SELECT
    cb.cohort_stay_id,
    cb.weight_kg,
    ko.baseline_scr_mg_dl,
    w.window_idx,
    CAST(w.window_idx * 12.0 AS DOUBLE) AS window_start_hr,
    CAST((w.window_idx + 1) * 12.0 AS DOUBLE) AS window_end_hr,
    ROUND(
        LEAST(
            12.0,
            LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) - w.window_idx * 12.0
        ),
        3
    ) AS observed_window_hours
FROM cohort_base cb
JOIN kdigo_outcomes ko
  ON cb.cohort_stay_id = ko.cohort_stay_id
CROSS JOIN generate_series(0, 5) AS w(window_idx)
WHERE LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) > w.window_idx * 12.0;

-- Single-pass filtered scan of `eicu.lab` in [-24h, +72h)
CREATE OR REPLACE TEMP TABLE _eicu_labs_72h AS
SELECT
    cb.cohort_stay_id,
    TRY_CAST(l.labresultoffset AS DOUBLE) / 60.0 AS hr_from_icu,
    LOWER(TRIM(COALESCE(l.labname, ''))) AS labname_clean,
    TRY_CAST(l.labresult AS DOUBLE) AS valuenum
FROM eicu.lab l
JOIN cohort_base cb
  ON l.patientunitstayid = cb.cohort_stay_id
WHERE (
    LOWER(TRIM(COALESCE(l.labname, ''))) IN (
        'creatinine', 'total bilirubin', 'platelets x 1000', 'pao2', 'lactate',
        'bicarbonate', 'hco3', 'total co2', 'ph'
    )
    OR LOWER(TRIM(COALESCE(l.labname, ''))) LIKE '%bnp%'
)
  AND TRY_CAST(l.labresult AS DOUBLE) IS NOT NULL
  AND TRY_CAST(l.labresultoffset AS DOUBLE) >= -1440.0
  AND TRY_CAST(l.labresultoffset AS DOUBLE) < 4320.0;

-- 1. SCr & 12h Slope
CREATE OR REPLACE TEMP TABLE _eicu_win_scr AS
WITH scr_in_win AS (
    SELECT
        cohort_stay_id,
        CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER) AS window_idx,
        COUNT(*) AS n_scr,
        AVG(valuenum) AS scr_mg_dl,
        ARG_MIN(valuenum, hr_from_icu) AS scr_first,
        ARG_MAX(valuenum, hr_from_icu) AS scr_last,
        MIN(hr_from_icu) AS t_first,
        MAX(hr_from_icu) AS t_last
    FROM _eicu_labs_72h
    WHERE labname_clean = 'creatinine'
      AND valuenum BETWEEN 0.1 AND 25.0
      AND hr_from_icu >= 0.0 AND hr_from_icu < 72.0
    GROUP BY cohort_stay_id, 2
),
grid_scr AS (
    SELECT
        g.cohort_stay_id,
        g.window_idx,
        g.baseline_scr_mg_dl,
        s.n_scr,
        s.scr_mg_dl,
        s.scr_first,
        s.scr_last,
        s.t_first,
        s.t_last,
        COALESCE(
            LAST_VALUE(s.scr_last IGNORE NULLS) OVER (
                PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC
                ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
            ),
            g.baseline_scr_mg_dl
        ) AS scr_locf_mg_dl
    FROM _eicu_win_grid g
    LEFT JOIN scr_in_win s
      ON g.cohort_stay_id = s.cohort_stay_id AND g.window_idx = s.window_idx
),
lagged AS (
    SELECT
        *,
        COALESCE(
            LAG(scr_locf_mg_dl) OVER (PARTITION BY cohort_stay_id ORDER BY window_idx ASC),
            baseline_scr_mg_dl
        ) AS prev_anchor_scr
    FROM grid_scr
)
SELECT
    cohort_stay_id,
    window_idx,
    ROUND(scr_mg_dl, 3) AS scr_mg_dl,
    ROUND(scr_locf_mg_dl, 3) AS scr_locf_mg_dl,
    ROUND(
        CASE
            WHEN n_scr >= 2 AND (t_last - t_first) >= 1.0
                THEN (scr_last - scr_first) * 12.0 / (t_last - t_first)
            WHEN n_scr >= 1 AND prev_anchor_scr IS NOT NULL
                THEN scr_last - prev_anchor_scr
            ELSE NULL
        END,
        4
    ) AS scr_slope_12h
FROM lagged;

-- 2. Urine Output & Net Fluid Balance from `intakeOutput` (NULL preserved if unrecorded!)
CREATE OR REPLACE TEMP TABLE _eicu_win_io AS
WITH io_clean AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        io.intakeoutputoffset,
        MAX(GREATEST(0.0, TRY_CAST(io.intaketotal AS DOUBLE))) AS offset_intake_ml,
        MAX(GREATEST(0.0, TRY_CAST(io.outputtotal AS DOUBLE))) AS offset_output_ml,
        SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) FILTER (
            WHERE LOWER(COALESCE(io.cellpath, '')) LIKE '%intake (ml)%'
              AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) IS NOT NULL
        ) AS cell_intake_ml,
        SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) FILTER (
            WHERE LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%'
              AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) IS NOT NULL
        ) AS cell_output_ml,
        SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) FILTER (
            WHERE (
                LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
                OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
                OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%'
            )
              AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) BETWEEN 0.0 AND 10000.0
        ) AS offset_urine_ml
    FROM eicu.intakeOutput io
    JOIN cohort_base cb
      ON io.patientunitstayid = cb.cohort_stay_id
    WHERE TRY_CAST(io.intakeoutputoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) < 4320.0
    GROUP BY cb.cohort_stay_id, 2, io.intakeoutputoffset
)
SELECT
    cohort_stay_id,
    window_idx,
    SUM(offset_urine_ml) AS urine_output_ml,
    SUM(COALESCE(NULLIF(offset_intake_ml, 0.0), cell_intake_ml, offset_intake_ml)) AS fluid_in_ml,
    SUM(COALESCE(NULLIF(offset_output_ml, 0.0), cell_output_ml, offset_output_ml)) AS fluid_out_ml
FROM io_clean
WHERE window_idx BETWEEN 0 AND 5
GROUP BY cohort_stay_id, window_idx;

-- 3. `infusionDrug` Strict Unit Harmonization & Physiological Caps for VIS & Loop Diuretics
CREATE OR REPLACE TEMP TABLE _eicu_win_infusion AS
WITH inf_parsed AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(inf.infusionoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        LOWER(TRIM(COALESCE(inf.drugname, ''))) AS dname,
        TRY_CAST(TRIM(CAST(inf.drugrate AS VARCHAR)) AS DOUBLE) AS raw_rate,
        TRY_CAST(inf.infusionrate AS DOUBLE) AS inf_rate_ml_hr,
        TRY_CAST(inf.drugamount AS DOUBLE) AS drug_amt,
        TRY_CAST(inf.volumeoffluid AS DOUBLE) AS fluid_vol_ml,
        COALESCE(
            CASE WHEN TRY_CAST(inf.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
                 THEN TRY_CAST(inf.patientweight AS DOUBLE) END,
            cb.weight_kg
        ) AS wt_kg
    FROM eicu.infusionDrug inf
    JOIN cohort_base cb
      ON inf.patientunitstayid = cb.cohort_stay_id
    WHERE TRY_CAST(inf.infusionoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(inf.infusionoffset AS DOUBLE) < 4320.0
),
inf_standardized AS (
    SELECT
        cohort_stay_id,
        window_idx,
        dname,
        raw_rate,
        CASE
            WHEN dname LIKE '%norepinephrine%' OR dname LIKE '%levophed%'
              OR (dname LIKE '%epinephrine%' AND dname NOT LIKE '%norepinephrine%')
              OR dname LIKE '%adrenalin%'
              OR dname LIKE '%dopamine%'
              OR dname LIKE '%dobutamine%'
              OR dname LIKE '%milrinone%' OR dname LIKE '%primacor%'
              OR dname LIKE '%phenylephrine%' OR dname LIKE '%neosynephrine%'
              OR dname LIKE '%vasopressin%' OR dname LIKE '%pitressin%'
            THEN 1 ELSE 0
        END AS is_vaso_drug,
        -- Strictly parse catecholamine/phenylephrine/milrinone rates to mcg/kg/min (NEVER fallback to raw_rate!)
        CASE
            WHEN raw_rate IS NULL OR raw_rate < 0.0 THEN NULL
            WHEN raw_rate = 0.0 THEN 0.0
            WHEN dname LIKE '%mcg/kg/min%' OR dname LIKE '%ug/kg/min%' THEN raw_rate
            WHEN dname LIKE '%mcg/min%' OR dname LIKE '%ug/min%' THEN raw_rate / wt_kg
            WHEN dname LIKE '%mcg/kg/hr%' OR dname LIKE '%ug/kg/hr%' OR dname LIKE '%mcg/kg/h%' THEN raw_rate / 60.0
            WHEN dname LIKE '%mcg/hr%' OR dname LIKE '%ug/hr%' OR dname LIKE '%mcg/h%' THEN raw_rate / (60.0 * wt_kg)
            WHEN dname LIKE '%mg/kg/min%' THEN raw_rate * 1000.0
            WHEN dname LIKE '%mg/min%' THEN (raw_rate * 1000.0) / wt_kg
            WHEN dname LIKE '%mg/hr%' OR dname LIKE '%mg/h%' THEN (raw_rate * 1000.0) / (60.0 * wt_kg)
            WHEN (dname LIKE '%ml/hr%' OR dname LIKE '%ml/h%') AND drug_amt > 0.0 AND fluid_vol_ml > 0.0 THEN
                -- Distinguish `drugamount` recorded in mg (<1 mg/mL for potent amines) vs mcg (>=100 in bag)
                CASE
                    WHEN (dname LIKE '%norepinephrine%' OR dname LIKE '%levophed%' OR dname LIKE '%epinephrine%' OR dname LIKE '%phenylephrine%' OR dname LIKE '%neosynephrine%' OR dname LIKE '%milrinone%')
                     AND (drug_amt / fluid_vol_ml) >= 1.0
                    THEN ((drug_amt / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg)
                    ELSE ((drug_amt * 1000.0 / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg)
                END
            ELSE NULL
        END AS rate_mcg_kg_min,
        -- Strictly parse vasopressin to units/kg/min (unconfirmed mL/hr or unlabeled -> NULL!)
        CASE
            WHEN raw_rate IS NULL OR raw_rate < 0.0 THEN NULL
            WHEN raw_rate = 0.0 THEN 0.0
            WHEN dname LIKE '%vasopressin%' OR dname LIKE '%pitressin%' THEN
                CASE
                    WHEN dname LIKE '%units/kg/min%' OR dname LIKE '%u/kg/min%' THEN raw_rate
                    WHEN dname LIKE '%milliunits/kg/min%' OR dname LIKE '%mu/kg/min%' THEN raw_rate / 1000.0
                    WHEN dname LIKE '%units/kg/hr%' OR dname LIKE '%u/kg/hr%' THEN raw_rate / 60.0
                    WHEN dname LIKE '%milliunits/min%' OR dname LIKE '%mu/min%' THEN (raw_rate / 1000.0) / wt_kg
                    WHEN dname LIKE '%units/min%' OR dname LIKE '%u/min%' THEN raw_rate / wt_kg
                    WHEN dname LIKE '%units/hr%' OR dname LIKE '%u/hr%' THEN raw_rate / (60.0 * wt_kg)
                    WHEN (dname LIKE '%ml/hr%' OR dname LIKE '%ml/h%') AND drug_amt > 0.0 AND fluid_vol_ml > 0.0 THEN
                        ((drug_amt / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg)
                    ELSE NULL
                END
            ELSE NULL
        END AS vaso_u_kg_min,
        -- Continuous IV loop diuretic rate in mg/hr
        CASE
            WHEN raw_rate IS NULL OR raw_rate <= 0.0 THEN 0.0
            WHEN dname LIKE '%furosemide%' OR dname LIKE '%lasix%' OR dname LIKE '%bumetanide%' OR dname LIKE '%torsemide%' THEN
                CASE
                    WHEN dname LIKE '%mg/hr%' OR dname LIKE '%mg/h%' THEN raw_rate
                    WHEN (dname LIKE '%ml/hr%' OR dname LIKE '%ml/h%') AND drug_amt > 0.0 AND fluid_vol_ml > 0.0 THEN (drug_amt / fluid_vol_ml) * raw_rate
                    ELSE 0.0
                END
            ELSE 0.0
        END AS diur_mg_hr
    FROM inf_parsed
    WHERE window_idx BETWEEN 0 AND 5
),
inf_capped AS (
    SELECT
        cohort_stay_id,
        window_idx,
        dname,
        is_vaso_drug,
        raw_rate,
        diur_mg_hr,
        CASE
            WHEN (dname LIKE '%norepinephrine%' OR dname LIKE '%levophed%')
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 5.0
            THEN LEAST(rate_mcg_kg_min, 3.0)
        END AS norepi_clean,
        CASE
            WHEN ((dname LIKE '%epinephrine%' AND dname NOT LIKE '%norepinephrine%') OR dname LIKE '%adrenalin%')
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 5.0
            THEN LEAST(rate_mcg_kg_min, 3.0)
        END AS epi_clean,
        CASE
            WHEN dname LIKE '%dopamine%'
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 60.0
            THEN LEAST(rate_mcg_kg_min, 50.0)
        END AS dopa_clean,
        CASE
            WHEN dname LIKE '%dobutamine%'
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 50.0
            THEN LEAST(rate_mcg_kg_min, 40.0)
        END AS dobut_clean,
        CASE
            WHEN (dname LIKE '%milrinone%' OR dname LIKE '%primacor%')
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 2.5
            THEN LEAST(rate_mcg_kg_min, 1.5)
        END AS milrinone_clean,
        CASE
            WHEN (dname LIKE '%phenylephrine%' OR dname LIKE '%neosynephrine%')
             AND rate_mcg_kg_min IS NOT NULL AND rate_mcg_kg_min <= 15.0
            THEN LEAST(rate_mcg_kg_min, 10.0)
        END AS phenylephrine_clean,
        CASE
            WHEN (dname LIKE '%vasopressin%' OR dname LIKE '%pitressin%')
             AND vaso_u_kg_min IS NOT NULL AND vaso_u_kg_min <= 0.005
            THEN LEAST(vaso_u_kg_min, 0.002)
        END AS vasopressin_clean
    FROM inf_standardized
)
SELECT
    cohort_stay_id,
    window_idx,
    COUNT(*) FILTER (WHERE is_vaso_drug = 1 AND raw_rate > 0.0) AS n_positive_vaso_rows,
    COUNT(*) FILTER (
        WHERE is_vaso_drug = 1 AND raw_rate > 0.0
          AND (
              norepi_clean > 0.0 OR epi_clean > 0.0 OR dopa_clean > 0.0
              OR dobut_clean > 0.0 OR milrinone_clean > 0.0
              OR phenylephrine_clean > 0.0 OR vasopressin_clean > 0.0
          )
    ) AS n_valid_positive_vaso_rows,
    COALESCE(MAX(norepi_clean), 0.0) AS norepi_mcg_kg_min,
    COALESCE(MAX(epi_clean), 0.0) AS epi_mcg_kg_min,
    COALESCE(MAX(dopa_clean), 0.0) AS dopa_mcg_kg_min,
    COALESCE(MAX(dobut_clean), 0.0) AS dobut_mcg_kg_min,
    COALESCE(MAX(milrinone_clean), 0.0) AS milrinone_mcg_kg_min,
    COALESCE(MAX(phenylephrine_clean), 0.0) AS phenylephrine_mcg_kg_min,
    COALESCE(MAX(vasopressin_clean), 0.0) AS vasopressin_u_kg_min,
    SUM(
        CASE
            WHEN dname LIKE '%bumetanide%' THEN diur_mg_hr * 40.0
            WHEN dname LIKE '%torsemide%' THEN diur_mg_hr * 2.0
            ELSE diur_mg_hr * 1.0
        END
    ) AS inf_furosemide_eq_mg
FROM inf_capped
GROUP BY cohort_stay_id, window_idx;

-- Loop Diuretics in `eicu.medication` (IV 1x, PO Furosemide 0.5x, Torsemide 2x, Bumetanide 40x)
CREATE OR REPLACE TEMP TABLE _eicu_win_med_diur AS
WITH med_clean AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(m.drugstartoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        LOWER(COALESCE(m.drugname, '')) AS dname,
        LOWER(COALESCE(m.routeadmin, '')) AS route_clean,
        TRY_CAST(REGEXP_EXTRACT(CAST(m.dosage AS VARCHAR), '([0-9]+(\.[0-9]+)?)', 1) AS DOUBLE) AS dose_mg
    FROM eicu.medication m
    JOIN cohort_base cb
      ON m.patientunitstayid = cb.cohort_stay_id
    WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 4320.0
      AND (
          LOWER(COALESCE(m.drugname, '')) LIKE '%furosemide%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%lasix%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%torsemide%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%bumetanide%'
          OR LOWER(COALESCE(m.drugname, '')) LIKE '%ethacrynic%'
      )
)
SELECT
    cohort_stay_id,
    window_idx,
    SUM(
        COALESCE(dose_mg, 0.0) * CASE
            WHEN dname LIKE '%bumetanide%' THEN 40.0
            WHEN dname LIKE '%torsemide%' THEN 2.0
            WHEN dname LIKE '%ethacrynic%' THEN 0.8
            WHEN route_clean LIKE '%po%' OR route_clean LIKE '%oral%' OR route_clean LIKE '%ng%' THEN 0.5
            ELSE 1.0
        END
    ) AS med_furosemide_eq_mg
FROM med_clean
WHERE window_idx BETWEEN 0 AND 5 AND dose_mg IS NOT NULL
GROUP BY cohort_stay_id, window_idx;

-- 4. Vitals & Non-Renal SOFA Components per 12h Window
CREATE OR REPLACE TEMP TABLE _eicu_win_vitals_labs AS
WITH vp_agg AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(vp.observationoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        AVG(TRY_CAST(vp.systemicmean AS DOUBLE)) FILTER (WHERE TRY_CAST(vp.systemicmean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS sys_map_mean,
        MIN(TRY_CAST(vp.systemicmean AS DOUBLE)) FILTER (WHERE TRY_CAST(vp.systemicmean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS sys_map_min,
        AVG(TRY_CAST(vp.cvp AS DOUBLE)) FILTER (WHERE TRY_CAST(vp.cvp AS DOUBLE) BETWEEN -5.0 AND 40.0) AS cvp_mmhg,
        MIN(TRY_CAST(vp.sao2 AS DOUBLE)) FILTER (WHERE TRY_CAST(vp.sao2 AS DOUBLE) BETWEEN 40.0 AND 100.0) AS spo2_min
    FROM eicu.vitalPeriodic vp
    JOIN cohort_base cb ON vp.patientunitstayid = cb.cohort_stay_id
    WHERE TRY_CAST(vp.observationoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(vp.observationoffset AS DOUBLE) < 4320.0
    GROUP BY cb.cohort_stay_id, 2
),
vap_agg AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(vap.observationoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        AVG(TRY_CAST(vap.noninvasivemean AS DOUBLE)) FILTER (WHERE TRY_CAST(vap.noninvasivemean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS nibp_map_mean,
        MIN(TRY_CAST(vap.noninvasivemean AS DOUBLE)) FILTER (WHERE TRY_CAST(vap.noninvasivemean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS nibp_map_min
    FROM eicu.vitalAperiodic vap
    JOIN cohort_base cb ON vap.patientunitstayid = cb.cohort_stay_id
    WHERE TRY_CAST(vap.observationoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(vap.observationoffset AS DOUBLE) < 4320.0
    GROUP BY cb.cohort_stay_id, 2
),
rc_agg AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(rc.respchartoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        MAX(
            CASE
                WHEN TRY_CAST(rc.respchartvalue AS DOUBLE) > 1.0 AND TRY_CAST(rc.respchartvalue AS DOUBLE) <= 100.0
                    THEN TRY_CAST(rc.respchartvalue AS DOUBLE)
                WHEN TRY_CAST(rc.respchartvalue AS DOUBLE) > 0.20 AND TRY_CAST(rc.respchartvalue AS DOUBLE) <= 1.0
                    THEN TRY_CAST(rc.respchartvalue AS DOUBLE) * 100.0
                ELSE NULL
            END
        ) AS fio2_pct
    FROM eicu.respiratoryCharting rc
    JOIN cohort_base cb ON rc.patientunitstayid = cb.cohort_stay_id
    WHERE LOWER(COALESCE(rc.respchartvaluelabel, '')) LIKE '%fio2%'
      AND TRY_CAST(rc.respchartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(rc.respchartoffset AS DOUBLE) < 4320.0
    GROUP BY cb.cohort_stay_id, 2
),
gcs_agg AS (
    SELECT
        cb.cohort_stay_id,
        CAST(FLOOR(TRY_CAST(nc.nursingchartoffset AS DOUBLE) / 720.0) AS INTEGER) AS window_idx,
        MIN(TRY_CAST(nc.nursingchartvalue AS DOUBLE)) FILTER (
            WHERE TRY_CAST(nc.nursingchartvalue AS DOUBLE) BETWEEN 3.0 AND 15.0
        ) AS gcs_min
    FROM eicu.nurseCharting nc
    JOIN cohort_base cb ON nc.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(nc.nursingchartcelltypevallabel, '')) LIKE '%glasgow%'
        OR LOWER(COALESCE(nc.nursingchartcelltypevalname, '')) LIKE '%gcs total%'
    )
      AND TRY_CAST(nc.nursingchartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(nc.nursingchartoffset AS DOUBLE) < 4320.0
    GROUP BY cb.cohort_stay_id, 2
),
aps_base AS (
    SELECT
        cb.cohort_stay_id,
        MAX(
            CASE
                WHEN TRY_CAST(ap.eyes AS DOUBLE) > 0 AND TRY_CAST(ap.motor AS DOUBLE) > 0 AND TRY_CAST(ap.verbal AS DOUBLE) > 0
                THEN TRY_CAST(ap.eyes AS DOUBLE) + TRY_CAST(ap.motor AS DOUBLE) + TRY_CAST(ap.verbal AS DOUBLE)
                ELSE NULL
            END
        ) AS aps_gcs,
        MAX(CASE WHEN TRY_CAST(ap.fio2 AS DOUBLE) BETWEEN 21.0 AND 100.0 THEN TRY_CAST(ap.fio2 AS DOUBLE) END) AS aps_fio2
    FROM eicu.apacheApsVar ap
    JOIN cohort_base cb ON ap.patientunitstayid = cb.cohort_stay_id
    GROUP BY cb.cohort_stay_id
),
lab_agg AS (
    SELECT
        cohort_stay_id,
        CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER) AS window_idx,
        MAX(valuenum) FILTER (WHERE labname_clean = 'total bilirubin' AND valuenum BETWEEN 0.05 AND 60.0) AS bili_max,
        MIN(valuenum) FILTER (WHERE labname_clean = 'platelets x 1000' AND valuenum BETWEEN 1.0 AND 1500.0) AS plt_min,
        MIN(valuenum) FILTER (WHERE labname_clean = 'pao2' AND valuenum BETWEEN 20.0 AND 600.0) AS pao2_min
    FROM _eicu_labs_72h
    WHERE hr_from_icu >= 0.0 AND hr_from_icu < 72.0
    GROUP BY cohort_stay_id, 2
),
pre_labs AS (
    SELECT
        cohort_stay_id,
        MAX(valuenum) FILTER (WHERE labname_clean = 'total bilirubin' AND valuenum BETWEEN 0.05 AND 60.0) AS pre_bili,
        MIN(valuenum) FILTER (WHERE labname_clean = 'platelets x 1000' AND valuenum BETWEEN 1.0 AND 1500.0) AS pre_plt,
        MIN(valuenum) FILTER (WHERE labname_clean = 'pao2' AND valuenum BETWEEN 20.0 AND 600.0) AS pre_pao2
    FROM _eicu_labs_72h
    WHERE hr_from_icu < 0.0
    GROUP BY cohort_stay_id
)
SELECT
    g.cohort_stay_id,
    g.window_idx,
    ROUND(COALESCE(vp.sys_map_mean, vap.nibp_map_mean), 2) AS map_mmhg,
    LEAST(COALESCE(vp.sys_map_min, 999.0), COALESCE(vap.nibp_map_min, 999.0)) AS map_min_raw,
    ROUND(vp.cvp_mmhg, 2) AS cvp_mmhg,
    CASE WHEN la.pao2_min IS NOT NULL THEN 1 ELSE 0 END AS raw_pao2_present,
    CASE WHEN la.plt_min IS NOT NULL THEN 1 ELSE 0 END AS raw_plt_present,
    CASE WHEN la.bili_max IS NOT NULL THEN 1 ELSE 0 END AS raw_bili_present,
    CASE WHEN gc.gcs_min IS NOT NULL THEN 1 ELSE 0 END AS raw_gcs_present,
    COALESCE(
        LAST_VALUE(la.bili_max IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        pl.pre_bili
    ) AS bili_locf,
    COALESCE(
        LAST_VALUE(la.plt_min IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        pl.pre_plt
    ) AS plt_locf,
    COALESCE(
        LAST_VALUE(la.pao2_min IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        pl.pre_pao2
    ) AS pao2_locf,
    COALESCE(
        LAST_VALUE(rc.fio2_pct IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        ab.aps_fio2,
        21.0
    ) AS fio2_locf,
    vp.spo2_min,
    COALESCE(
        LAST_VALUE(gc.gcs_min IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        ab.aps_gcs
    ) AS gcs_locf
FROM _eicu_win_grid g
LEFT JOIN vp_agg vp ON g.cohort_stay_id = vp.cohort_stay_id AND g.window_idx = vp.window_idx
LEFT JOIN vap_agg vap ON g.cohort_stay_id = vap.cohort_stay_id AND g.window_idx = vap.window_idx
LEFT JOIN rc_agg rc ON g.cohort_stay_id = rc.cohort_stay_id AND g.window_idx = rc.window_idx
LEFT JOIN gcs_agg gc ON g.cohort_stay_id = gc.cohort_stay_id AND g.window_idx = gc.window_idx
LEFT JOIN aps_base ab ON g.cohort_stay_id = ab.cohort_stay_id
LEFT JOIN lab_agg la ON g.cohort_stay_id = la.cohort_stay_id AND g.window_idx = la.window_idx
LEFT JOIN pre_labs pl ON g.cohort_stay_id = pl.cohort_stay_id;

-- 5. Final Harmonized 72h Longitudinal Table (`timeseries_72h`)
CREATE OR REPLACE TABLE timeseries_72h AS
WITH base_panel AS (
    SELECT
        'eicu_crd' AS database_source,
        g.cohort_stay_id,
        g.window_idx,
        g.window_start_hr,
        g.window_end_hr,
        g.observed_window_hours,
        sc.scr_mg_dl,
        sc.scr_locf_mg_dl,
        sc.scr_slope_12h,
        ROUND(io.urine_output_ml, 2) AS urine_output_ml,
        CASE
            WHEN io.urine_output_ml IS NOT NULL
            THEN ROUND(io.urine_output_ml / (g.observed_window_hours * g.weight_kg), 4)
            ELSE NULL
        END AS urine_rate_ml_kg_h,
        ROUND(COALESCE(inf.inf_furosemide_eq_mg, 0.0) + COALESCE(md.med_furosemide_eq_mg, 0.0), 2) AS furosemide_eq_mg,
        vl.map_mmhg,
        vl.cvp_mmhg,
        CASE
            WHEN COALESCE(inf.n_positive_vaso_rows, 0) > 0 AND COALESCE(inf.n_valid_positive_vaso_rows, 0) = 0
            THEN NULL
            ELSE ROUND(
                COALESCE(inf.dopa_mcg_kg_min, 0.0)
                + COALESCE(inf.dobut_mcg_kg_min, 0.0)
                + 100.0 * COALESCE(inf.epi_mcg_kg_min, 0.0)
                + 10.0 * COALESCE(inf.milrinone_mcg_kg_min, 0.0)
                + 10000.0 * COALESCE(inf.vasopressin_u_kg_min, 0.0)
                + 100.0 * COALESCE(inf.norepi_mcg_kg_min, 0.0)
                + 10.0 * COALESCE(inf.phenylephrine_mcg_kg_min, 0.0),
                2
            )
        END AS vis_score,
        ROUND(io.fluid_in_ml, 2) AS fluid_in_ml,
        ROUND(io.fluid_out_ml, 2) AS fluid_out_ml,
        CASE
            WHEN io.fluid_in_ml IS NULL AND io.fluid_out_ml IS NULL THEN NULL
            ELSE ROUND(COALESCE(io.fluid_in_ml, 0.0) - COALESCE(io.fluid_out_ml, 0.0), 2)
        END AS net_fluid_balance_ml,
        CASE
            WHEN vl.pao2_locf IS NOT NULL THEN
                CASE
                    WHEN (vl.pao2_locf / (vl.fio2_locf / 100.0)) < 100.0 THEN 4
                    WHEN (vl.pao2_locf / (vl.fio2_locf / 100.0)) < 200.0 THEN 3
                    WHEN (vl.pao2_locf / (vl.fio2_locf / 100.0)) < 300.0 THEN 2
                    WHEN (vl.pao2_locf / (vl.fio2_locf / 100.0)) < 400.0 THEN 1
                    ELSE 0
                END
            WHEN vl.spo2_min IS NOT NULL THEN
                CASE
                    WHEN (vl.spo2_min / (vl.fio2_locf / 100.0)) < 150.0 THEN 3
                    WHEN (vl.spo2_min / (vl.fio2_locf / 100.0)) < 235.0 THEN 2
                    WHEN (vl.spo2_min / (vl.fio2_locf / 100.0)) < 315.0 THEN 1
                    ELSE 0
                END
            ELSE 0
        END AS sofa_resp,
        CASE
            WHEN vl.plt_locf IS NULL THEN 0
            WHEN vl.plt_locf < 20.0 THEN 4
            WHEN vl.plt_locf < 50.0 THEN 3
            WHEN vl.plt_locf < 100.0 THEN 2
            WHEN vl.plt_locf < 150.0 THEN 1
            ELSE 0
        END AS sofa_coag,
        CASE
            WHEN vl.bili_locf IS NULL THEN 0
            WHEN vl.bili_locf >= 12.0 THEN 4
            WHEN vl.bili_locf >= 6.0 THEN 3
            WHEN vl.bili_locf >= 2.0 THEN 2
            WHEN vl.bili_locf >= 1.2 THEN 1
            ELSE 0
        END AS sofa_liver,
        CASE
            WHEN COALESCE(inf.dopa_mcg_kg_min, 0.0) > 15.0
              OR COALESCE(inf.epi_mcg_kg_min, 0.0) > 0.1
              OR COALESCE(inf.norepi_mcg_kg_min, 0.0) > 0.1 THEN 4
            WHEN COALESCE(inf.dopa_mcg_kg_min, 0.0) > 5.0
              OR (COALESCE(inf.epi_mcg_kg_min, 0.0) > 0.0 AND COALESCE(inf.epi_mcg_kg_min, 0.0) <= 0.1)
              OR (COALESCE(inf.norepi_mcg_kg_min, 0.0) > 0.0 AND COALESCE(inf.norepi_mcg_kg_min, 0.0) <= 0.1) THEN 3
            WHEN (COALESCE(inf.dopa_mcg_kg_min, 0.0) > 0.0 AND COALESCE(inf.dopa_mcg_kg_min, 0.0) <= 5.0)
              OR COALESCE(inf.dobut_mcg_kg_min, 0.0) > 0.0 THEN 2
            WHEN vl.map_min_raw < 70.0 THEN 1
            ELSE 0
        END AS sofa_cardio,
        CASE
            WHEN vl.gcs_locf IS NULL THEN 0
            WHEN vl.gcs_locf < 6.0 THEN 4
            WHEN vl.gcs_locf < 10.0 THEN 3
            WHEN vl.gcs_locf < 13.0 THEN 2
            WHEN vl.gcs_locf < 15.0 THEN 1
            ELSE 0
        END AS sofa_cns,
        vl.raw_pao2_present,
        vl.raw_plt_present,
        vl.raw_bili_present,
        vl.raw_gcs_present
    FROM _eicu_win_grid g
    LEFT JOIN _eicu_win_scr sc ON g.cohort_stay_id = sc.cohort_stay_id AND g.window_idx = sc.window_idx
    LEFT JOIN _eicu_win_io io ON g.cohort_stay_id = io.cohort_stay_id AND g.window_idx = io.window_idx
    LEFT JOIN _eicu_win_infusion inf ON g.cohort_stay_id = inf.cohort_stay_id AND g.window_idx = inf.window_idx
    LEFT JOIN _eicu_win_med_diur md ON g.cohort_stay_id = md.cohort_stay_id AND g.window_idx = md.window_idx
    LEFT JOIN _eicu_win_vitals_labs vl ON g.cohort_stay_id = vl.cohort_stay_id AND g.window_idx = vl.window_idx
)
SELECT
    database_source,
    cohort_stay_id,
    window_idx,
    window_start_hr,
    window_end_hr,
    observed_window_hours,
    scr_mg_dl,
    scr_locf_mg_dl,
    scr_slope_12h,
    urine_output_ml,
    urine_rate_ml_kg_h,
    furosemide_eq_mg,
    CASE
        WHEN furosemide_eq_mg > 0.0 THEN ROUND(urine_output_ml / (furosemide_eq_mg / 40.0), 2)
        ELSE NULL
    END AS diuretic_efficiency_ml_per_40mg,
    map_mmhg,
    cvp_mmhg,
    vis_score,
    fluid_in_ml,
    fluid_out_ml,
    net_fluid_balance_ml,
    sofa_resp,
    sofa_coag,
    sofa_liver,
    sofa_cardio,
    sofa_cns,
    (sofa_resp + sofa_coag + sofa_liver + sofa_cardio + sofa_cns) AS non_renal_sofa,
    raw_pao2_present,
    raw_plt_present,
    raw_bili_present,
    raw_gcs_present
FROM base_panel
ORDER BY cohort_stay_id, window_idx;

-- 6. Baseline Covariate Lactate (`lactate_missing_flag`), Pre-Landmark Bicarbonate/pH, + Descriptive-Only Baseline BNP & CVP
CREATE OR REPLACE TABLE baseline_biomarkers AS
WITH lac_bnp AS (
    SELECT
        cohort_stay_id,
        ARG_MIN(valuenum, ABS(hr_from_icu)) FILTER (
            WHERE labname_clean = 'lactate' AND valuenum BETWEEN 0.1 AND 35.0 AND hr_from_icu BETWEEN -6.0 AND 24.0
        ) AS baseline_lactate_mmol_l,
        ARG_MIN(valuenum, ABS(hr_from_icu)) FILTER (
            WHERE labname_clean LIKE '%bnp%' AND valuenum > 0.0 AND hr_from_icu BETWEEN -24.0 AND 48.0
        ) AS baseline_bnp_pg_ml,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean IN ('bicarbonate', 'hco3', 'total co2') AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 24.0
        ) AS bicarb_pre24h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean IN ('bicarbonate', 'hco3', 'total co2') AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 48.0
        ) AS bicarb_pre48h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean IN ('bicarbonate', 'hco3', 'total co2') AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 72.0
        ) AS bicarb_pre72h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean = 'ph' AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 24.0
        ) AS ph_pre24h,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean = 'ph' AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 48.0
        ) AS ph_pre48h,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE labname_clean = 'ph' AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 72.0
        ) AS ph_pre72h
    FROM _eicu_labs_72h
    GROUP BY cohort_stay_id
),
cvp_desc AS (
    SELECT
        cohort_stay_id,
        ROUND(AVG(cvp_mmhg) FILTER (WHERE window_idx IN (0, 1)), 2) AS baseline_cvp_mmhg,
        CASE WHEN COUNT(cvp_mmhg) > 0 THEN 1 ELSE 0 END AS cvp_monitored_72h_flag
    FROM timeseries_72h
    GROUP BY cohort_stay_id
),
med_lac AS (
    SELECT COALESCE(QUANTILE_CONT(baseline_lactate_mmol_l, 0.50), 1.8) AS cohort_median_lactate
    FROM lac_bnp
    WHERE baseline_lactate_mmol_l IS NOT NULL
)
SELECT
    cb.cohort_stay_id,
    ROUND(lb.baseline_lactate_mmol_l, 2) AS baseline_lactate_mmol_l,
    CASE WHEN lb.baseline_lactate_mmol_l IS NULL THEN 1 ELSE 0 END AS lactate_missing_flag,
    ROUND(COALESCE(lb.baseline_lactate_mmol_l, ml.cohort_median_lactate), 2) AS baseline_lactate_imputed,
    ROUND(lb.baseline_bnp_pg_ml, 1) AS baseline_bnp_pg_ml,
    CASE WHEN lb.baseline_bnp_pg_ml IS NOT NULL THEN 1 ELSE 0 END AS bnp_present_flag,
    cd.baseline_cvp_mmhg,
    COALESCE(cd.cvp_monitored_72h_flag, 0) AS cvp_monitored_72h_flag,
    ROUND(lb.bicarb_pre24h_mmol_l, 2) AS bicarb_pre24h_mmol_l,
    ROUND(lb.bicarb_pre48h_mmol_l, 2) AS bicarb_pre48h_mmol_l,
    ROUND(lb.bicarb_pre72h_mmol_l, 2) AS bicarb_pre72h_mmol_l,
    ROUND(lb.ph_pre24h, 3) AS ph_pre24h,
    ROUND(lb.ph_pre48h, 3) AS ph_pre48h,
    ROUND(lb.ph_pre72h, 3) AS ph_pre72h
FROM cohort_base cb
CROSS JOIN med_lac ml
LEFT JOIN lac_bnp lb ON cb.cohort_stay_id = lb.cohort_stay_id
LEFT JOIN cvp_desc cd ON cb.cohort_stay_id = cd.cohort_stay_id;

-- 7. Invasive CVP Physiological Subcohort: Renal Perfusion Pressure (`RPP = MAP - CVP`)
CREATE OR REPLACE TABLE cvp_subcohort_72h AS
SELECT
    database_source,
    cohort_stay_id,
    window_idx,
    window_start_hr,
    window_end_hr,
    map_mmhg,
    cvp_mmhg,
    ROUND(map_mmhg - cvp_mmhg, 2) AS rpp_mmhg,
    CASE WHEN (map_mmhg - cvp_mmhg) < 60.0 THEN 1 ELSE 0 END AS rpp_lt_60_flag,
    CASE WHEN cvp_mmhg > 12.0 THEN 1 ELSE 0 END AS cvp_gt_12_flag,
    urine_rate_ml_kg_h,
    net_fluid_balance_ml,
    scr_slope_12h
FROM timeseries_72h
WHERE map_mmhg IS NOT NULL AND cvp_mmhg IS NOT NULL
ORDER BY cohort_stay_id, window_idx;

-- 8. Window Infusion Carrier Audit (Quantifies continuous IV carrier mL/12h in `eicu.infusionDrug` omitted from `intakeOutput`)
CREATE OR REPLACE TABLE window_infusion_carrier_audit AS
WITH inf_rates AS (
    SELECT
        g.cohort_stay_id,
        g.window_idx,
        g.observed_window_hours,
        LOWER(TRIM(COALESCE(id.drugname, 'iv_drip'))) AS drug_key,
        AVG(TRY_CAST(id.infusionrate AS DOUBLE)) AS mean_ml_hr
    FROM _eicu_win_grid g
    JOIN eicu.infusionDrug id
      ON id.patientunitstayid = g.cohort_stay_id
    WHERE TRY_CAST(id.infusionoffset AS DOUBLE) >= g.window_start_hr * 60.0
      AND TRY_CAST(id.infusionoffset AS DOUBLE) < g.window_end_hr * 60.0
      AND TRY_CAST(id.infusionrate AS DOUBLE) BETWEEN 0.1 AND 1000.0
    GROUP BY g.cohort_stay_id, g.window_idx, g.observed_window_hours, 4
),
win_sum AS (
    SELECT
        cohort_stay_id,
        window_idx,
        ROUND(SUM(mean_ml_hr * observed_window_hours), 2) AS uncaptured_infusion_carrier_ml
    FROM inf_rates
    GROUP BY cohort_stay_id, window_idx
)
SELECT
    t.cohort_stay_id,
    t.window_idx,
    ws.uncaptured_infusion_carrier_ml
FROM timeseries_72h t
LEFT JOIN win_sum ws
  ON t.cohort_stay_id = ws.cohort_stay_id AND t.window_idx = ws.window_idx;

-- 9. Carbonic Anhydrase Inhibitor (Acetazolamide / Diamox) + Loop Diuretic Translational Exposure Table
CREATE OR REPLACE TABLE acetazolamide_exposures AS
WITH acet_events AS (
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, ROUND(TRY_CAST(m.drugstartoffset AS DOUBLE) / 60.0, 3)) AS ev_hr,
        CASE WHEN UPPER(COALESCE(m.routeadmin, '')) LIKE '%IV%' OR LOWER(COALESCE(m.drugname, '')) LIKE '%ij%' OR LOWER(COALESCE(m.drugname, '')) LIKE '%iv%' THEN 1 ELSE 0 END AS is_iv,
        COALESCE(TRY_CAST(regexp_extract(COALESCE(m.dosage, ''), '([0-9]+\\.?[0-9]*)', 1) AS DOUBLE), 250.0) AS dose_mg
    FROM eicu.medication m
    JOIN cohort_base cb
      ON m.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(m.drugname, '')) LIKE '%acetazolamide%'
        OR LOWER(COALESCE(m.drugname, '')) LIKE '%diamox%'
    )
      AND COALESCE(LOWER(m.drugordercancelled), 'no') NOT IN ('yes', 'true', '1')
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(m.drugstartoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 10080.0)
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, ROUND(TRY_CAST(id.infusionoffset AS DOUBLE) / 60.0, 3)) AS ev_hr,
        1 AS is_iv,
        COALESCE(TRY_CAST(id.drugamount AS DOUBLE), 250.0) AS dose_mg
    FROM eicu.infusionDrug id
    JOIN cohort_base cb
      ON id.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(id.drugname, '')) LIKE '%acetazolamide%'
        OR LOWER(COALESCE(id.drugname, '')) LIKE '%diamox%'
    )
      AND TRY_CAST(id.infusionoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(id.infusionoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 10080.0)
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, ROUND(TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0, 3)) AS ev_hr,
        1 AS is_iv,
        250.0 AS dose_mg
    FROM eicu.treatment tx
    JOIN cohort_base cb
      ON tx.patientunitstayid = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%acetazolamide%'
        OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%diamox%'
    )
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) >= 0.0
      AND TRY_CAST(tx.treatmentoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 10080.0)
),
acet_agg AS (
    SELECT
        cohort_stay_id,
        MIN(ev_hr) AS first_acetazolamide_hr,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 24.0) > 0 THEN 1 ELSE 0 END AS acet_pre24h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 24.0) = 0 AND COUNT(*) FILTER (WHERE ev_hr > 24.0 AND ev_hr <= 48.0) > 0 THEN 1 ELSE 0 END AS acet_new_24_48h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 24.0) = 0 AND COUNT(*) FILTER (WHERE ev_hr > 24.0 AND ev_hr <= 72.0) > 0 THEN 1 ELSE 0 END AS acet_new_24_72h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 48.0) > 0 THEN 1 ELSE 0 END AS acet_pre48h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 48.0) = 0 AND COUNT(*) FILTER (WHERE ev_hr > 48.0 AND ev_hr <= 72.0) > 0 THEN 1 ELSE 0 END AS acet_new_48_72h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 48.0) = 0 AND COUNT(*) FILTER (WHERE ev_hr > 48.0 AND ev_hr <= 96.0) > 0 THEN 1 ELSE 0 END AS acet_new_48_96h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 72.0) > 0 THEN 1 ELSE 0 END AS acetazolamide_72h_flag,
        CASE WHEN COUNT(*) FILTER (WHERE ev_hr <= 72.0) = 0 AND COUNT(*) FILTER (WHERE ev_hr > 72.0 AND ev_hr <= 120.0) > 0 THEN 1 ELSE 0 END AS acet_new_72_120h_flag,
        1 AS acetazolamide_icu_flag,
        MAX(is_iv) AS acetazolamide_iv_flag,
        ROUND(SUM(dose_mg) FILTER (WHERE ev_hr <= 72.0), 1) AS acetazolamide_72h_mg
    FROM acet_events
    GROUP BY cohort_stay_id
),
loop_72h AS (
    SELECT
        cohort_stay_id,
        CASE WHEN COALESCE(SUM(furosemide_eq_mg), 0.0) > 0.0 THEN 1 ELSE 0 END AS any_loop_72h_flag,
        CASE WHEN COALESCE(SUM(furosemide_eq_mg) FILTER (WHERE window_idx IN (2, 3)), 0.0) > 0.0 THEN 1 ELSE 0 END AS loop_24_48h_flag,
        CASE WHEN COALESCE(SUM(furosemide_eq_mg) FILTER (WHERE window_idx IN (2, 3, 4, 5)), 0.0) > 0.0 THEN 1 ELSE 0 END AS loop_24_72h_flag,
        CASE WHEN COALESCE(SUM(furosemide_eq_mg) FILTER (WHERE window_idx IN (4, 5)), 0.0) > 0.0 THEN 1 ELSE 0 END AS loop_48_72h_flag
    FROM timeseries_72h
    GROUP BY cohort_stay_id
),
loop_post72h AS (
    SELECT DISTINCT cohort_stay_id, 1 AS loop_72_120h_flag
    FROM (
        SELECT cb.cohort_stay_id
        FROM eicu.medication m
        JOIN cohort_base cb ON m.patientunitstayid = cb.cohort_stay_id
        WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
          AND TRY_CAST(m.drugstartoffset AS DOUBLE) >= 4320.0
          AND TRY_CAST(m.drugstartoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 7200.0)
          AND (
              LOWER(COALESCE(m.drugname, '')) LIKE '%furosemide%'
              OR LOWER(COALESCE(m.drugname, '')) LIKE '%lasix%'
              OR LOWER(COALESCE(m.drugname, '')) LIKE '%torsemide%'
              OR LOWER(COALESCE(m.drugname, '')) LIKE '%bumetanide%'
          )
        UNION ALL
        SELECT cb.cohort_stay_id
        FROM eicu.infusionDrug inf
        JOIN cohort_base cb ON inf.patientunitstayid = cb.cohort_stay_id
        WHERE TRY_CAST(inf.infusionoffset AS DOUBLE) >= 4320.0
          AND TRY_CAST(inf.infusionoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 7200.0)
          AND (
              LOWER(COALESCE(inf.drugname, '')) LIKE '%furosemide%'
              OR LOWER(COALESCE(inf.drugname, '')) LIKE '%lasix%'
              OR LOWER(COALESCE(inf.drugname, '')) LIKE '%torsemide%'
              OR LOWER(COALESCE(inf.drugname, '')) LIKE '%bumetanide%'
          )
    ) sub_lp
),
uo_post48_120 AS (
    SELECT
        cb.cohort_stay_id,
        SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) FILTER (
            WHERE TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 2880.0
              AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= 5760.0
        ) AS uo_48_96h_raw_ml,
        SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) FILTER (
            WHERE TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 4320.0
              AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= 7200.0
        ) AS uo_72_120h_raw_ml,
        GREATEST(12.0, LEAST(48.0, LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) - 48.0)) AS obs_hr_48_96,
        GREATEST(12.0, LEAST(48.0, LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) - 72.0)) AS obs_hr_72_120
    FROM cohort_base cb
    JOIN kdigo_outcomes ko ON cb.cohort_stay_id = ko.cohort_stay_id
    LEFT JOIN eicu.intakeOutput io
      ON io.patientunitstayid = cb.cohort_stay_id
     AND (
         LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
         OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
         OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%'
     )
     AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) BETWEEN 0.0 AND 10000.0
     AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 2880.0
     AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= LEAST(CAST(cb.unitdischargeoffset AS DOUBLE), 7200.0)
    GROUP BY cb.cohort_stay_id, cb.icu_los_hours, ko.death_hr_from_icu
)
SELECT
    cb.cohort_stay_id,
    COALESCE(aa.acetazolamide_72h_flag, 0) AS acetazolamide_72h_flag,
    COALESCE(aa.acetazolamide_icu_flag, 0) AS acetazolamide_icu_flag,
    aa.first_acetazolamide_hr,
    COALESCE(aa.acetazolamide_iv_flag, 0) AS acetazolamide_iv_flag,
    aa.acetazolamide_72h_mg,
    COALESCE(aa.acet_pre24h_flag, 0) AS acet_pre24h_flag,
    COALESCE(aa.acet_new_24_48h_flag, 0) AS acet_new_24_48h_flag,
    COALESCE(aa.acet_new_24_72h_flag, 0) AS acet_new_24_72h_flag,
    COALESCE(aa.acet_pre48h_flag, 0) AS acet_pre48h_flag,
    COALESCE(aa.acet_new_48_72h_flag, 0) AS acet_new_48_72h_flag,
    COALESCE(aa.acet_new_48_96h_flag, 0) AS acet_new_48_96h_flag,
    COALESCE(aa.acet_new_72_120h_flag, 0) AS acet_new_72_120h_flag,
    COALESCE(lp.loop_24_48h_flag, 0) AS loop_24_48h_flag,
    COALESCE(lp.loop_24_72h_flag, 0) AS loop_24_72h_flag,
    COALESCE(lp.loop_48_72h_flag, 0) AS loop_48_72h_flag,
    COALESCE(lp72.loop_72_120h_flag, 0) AS loop_72_120h_flag,
    CASE WHEN uo.uo_48_96h_raw_ml IS NOT NULL THEN ROUND(uo.uo_48_96h_raw_ml * (24.0 / uo.obs_hr_48_96), 2) ELSE NULL END AS uo_48_96h_per24h_ml,
    CASE WHEN uo.uo_72_120h_raw_ml IS NOT NULL THEN ROUND(uo.uo_72_120h_raw_ml * (24.0 / uo.obs_hr_72_120), 2) ELSE NULL END AS uo_72_120h_per24h_ml,
    CASE
        WHEN COALESCE(aa.acetazolamide_72h_flag, 0) = 1
         AND (cb.iv_loop_diuretic_72h_flag = 1 OR COALESCE(lp.any_loop_72h_flag, 0) = 1)
        THEN 1 ELSE 0
    END AS acetazolamide_plus_loop_72h_flag,
    CASE
        WHEN COALESCE(aa.acetazolamide_icu_flag, 0) = 1
         AND (cb.iv_loop_diuretic_72h_flag = 1 OR COALESCE(lp.any_loop_72h_flag, 0) = 1)
        THEN 1 ELSE 0
    END AS acetazolamide_plus_loop_icu_flag
FROM cohort_base cb
LEFT JOIN acet_agg aa ON cb.cohort_stay_id = aa.cohort_stay_id
LEFT JOIN loop_72h lp ON cb.cohort_stay_id = lp.cohort_stay_id
LEFT JOIN loop_post72h lp72 ON cb.cohort_stay_id = lp72.cohort_stay_id
LEFT JOIN uo_post48_120 uo ON cb.cohort_stay_id = uo.cohort_stay_id;
