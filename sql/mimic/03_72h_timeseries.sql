-- ============================================================================
-- MIMIC-IV v3.1 72-Hour Longitudinal Feature Engineering (6 x 12h Windows)
-- Module: sql/mimic/03_72h_timeseries.sql
--
-- Features extracted per `(cohort_stay_id, window_idx)` for `window_idx` in 0..5:
--   - `scr_mg_dl` & `scr_slope_12h` (mg/dL per 12h)
--   - `furosemide_eq_mg` (40mg IV furosemide equivalence: IV furosemide 1x,
--      PO furosemide 0.5x, IV/PO torsemide 2x, IV/PO bumetanide 40x, ethacrynic 0.8x)
--   - `diuretic_efficiency_ml_per_40mg` = Urine_Output_mL / (Furosemide_Eq_mg / 40.0)
--   - `map_mmhg`, `cvp_mmhg`, `vis_score`
--   - `fluid_in_ml`, `fluid_out_ml`, `net_fluid_balance_ml`
--   - `non_renal_sofa` (0..20 across Resp, Coag, Liver, Cardio, CNS; excludes Renal)
-- ============================================================================

-- Active 12h windows while patient is alive & in ICU during [0, 72h)
CREATE OR REPLACE TEMP TABLE _mimic_win_grid AS
SELECT
    cb.cohort_stay_id,
    cb.subject_id,
    cb.hosp_stay_id,
    cb.weight_kg,
    cb.icu_intime,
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

-- Single-pass filtered scan of `labevents` in [-24h, +72h) for SCr, Bilirubin, Platelets, PaO2, Lactate, BNP/NT-proBNP
CREATE OR REPLACE TEMP TABLE _mimic_bnp_lac_ids AS
SELECT DISTINCT
    itemid,
    CASE
        WHEN itemid = 50813 OR LOWER(TRIM(COALESCE(label, ''))) = 'lactate' THEN 'lactate'
        WHEN itemid = 50963 OR LOWER(COALESCE(label, '')) LIKE '%bnp%' OR LOWER(COALESCE(label, '')) LIKE '%natriuretic%' THEN 'bnp'
        ELSE 'other'
    END AS marker_role
FROM mimic_hosp.d_labitems
WHERE itemid IN (50813, 50963)
   OR LOWER(TRIM(COALESCE(label, ''))) = 'lactate'
   OR LOWER(COALESCE(label, '')) LIKE '%bnp%'
   OR LOWER(COALESCE(label, '')) LIKE '%natriuretic%';

CREATE OR REPLACE TEMP TABLE _mimic_labs_72h AS
SELECT
    cb.cohort_stay_id,
    date_diff('minute', cb.icu_intime, CAST(le.charttime AS TIMESTAMP)) / 60.0 AS hr_from_icu,
    le.itemid,
    bl.marker_role,
    TRY_CAST(le.valuenum AS DOUBLE) AS valuenum
FROM mimic_hosp.labevents le
JOIN cohort_base cb
  ON le.subject_id = cb.subject_id
LEFT JOIN _mimic_bnp_lac_ids bl
  ON le.itemid = bl.itemid
WHERE (le.itemid IN (50912, 50885, 51265, 50821, 50882, 50803, 50820) OR bl.marker_role IN ('lactate', 'bnp'))
  AND TRY_CAST(le.valuenum AS DOUBLE) IS NOT NULL
  AND CAST(le.charttime AS TIMESTAMP) >= (cb.icu_intime - INTERVAL 24 HOUR)
  AND CAST(le.charttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 72 HOUR);

-- Single-pass filtered scan of `chartevents` in [0h, +72h) for MAP, CVP, FiO2, SpO2, GCS
CREATE OR REPLACE TEMP TABLE _mimic_ce_72h AS
SELECT
    cb.cohort_stay_id,
    CAST(FLOOR(date_diff('minute', cb.icu_intime, CAST(ce.charttime AS TIMESTAMP)) / 720.0) AS INTEGER) AS window_idx,
    date_diff('minute', cb.icu_intime, CAST(ce.charttime AS TIMESTAMP)) / 60.0 AS hr_from_icu,
    ce.itemid,
    TRY_CAST(ce.valuenum AS DOUBLE) AS valuenum
FROM mimic_icu.chartevents ce
JOIN cohort_base cb
  ON ce.stay_id = cb.cohort_stay_id
WHERE ce.itemid IN (220052, 220181, 220074, 223835, 220277, 220739, 223900, 223901)
  AND TRY_CAST(ce.valuenum AS DOUBLE) IS NOT NULL
  AND CAST(ce.charttime AS TIMESTAMP) >= cb.icu_intime
  AND CAST(ce.charttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 72 HOUR);

-- 1. SCr & 12h Slope
CREATE OR REPLACE TEMP TABLE _mimic_win_scr AS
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
    FROM _mimic_labs_72h
    WHERE itemid = 50912
      AND valuenum BETWEEN 0.1 AND 25.0
      AND hr_from_icu >= 0.0 AND hr_from_icu < 72.0
    GROUP BY cohort_stay_id, CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER)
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
                PARTITION BY g.cohort_stay_id
                ORDER BY g.window_idx ASC
                ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW
            ),
            g.baseline_scr_mg_dl
        ) AS scr_locf_mg_dl
    FROM _mimic_win_grid g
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

-- 2. Urine Output & Total Fluid Output per 12h Window (NULL preserved if unrecorded)
CREATE OR REPLACE TEMP TABLE _mimic_win_out AS
SELECT
    cb.cohort_stay_id,
    CAST(FLOOR(date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 720.0) AS INTEGER) AS window_idx,
    SUM(
        CASE
            WHEN oe.itemid = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
            ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
        END
    ) FILTER (
        WHERE oe.itemid IN (
            226559, 226560, 226561, 226584, 226563, 226564,
            226565, 226567, 226557, 226558, 227488, 227489
        )
    ) AS urine_output_ml,
    SUM(
        CASE
            WHEN oe.itemid = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
            ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
        END
    ) AS fluid_out_ml
FROM mimic_icu.outputevents oe
JOIN cohort_base cb
  ON oe.stay_id = cb.cohort_stay_id
WHERE TRY_CAST(oe.value AS DOUBLE) BETWEEN 0.0 AND 10000.0
  AND CAST(oe.charttime AS TIMESTAMP) >= cb.icu_intime
  AND CAST(oe.charttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 72 HOUR)
GROUP BY cb.cohort_stay_id, 2;

-- 3. IV Fluid Intake, IV Loop Diuretics, & Vasopressors (`inputevents` pro-rated by window overlap)
CREATE OR REPLACE TEMP TABLE _mimic_ie_72h AS
SELECT
    cb.cohort_stay_id,
    cb.weight_kg,
    GREATEST(0.0, date_diff('minute', cb.icu_intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0) AS st_hr,
    LEAST(
        72.0,
        GREATEST(
            date_diff('minute', cb.icu_intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0 + (1.0 / 60.0),
            date_diff('minute', cb.icu_intime, COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP))) / 60.0
        )
    ) AS et_hr,
    GREATEST(
        1.0 / 60.0,
        date_diff(
            'minute',
            CAST(ie.starttime AS TIMESTAMP),
            COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP))
        ) / 60.0
    ) AS total_dur_hr,
    ie.itemid,
    TRY_CAST(ie.amount AS DOUBLE) AS amount,
    LOWER(TRIM(COALESCE(ie.amountuom, ''))) AS amountuom,
    TRY_CAST(ie.totalamount AS DOUBLE) AS totalamount,
    LOWER(TRIM(COALESCE(ie.totalamountuom, ''))) AS totalamountuom,
    TRY_CAST(ie.rate AS DOUBLE) AS rate,
    LOWER(TRIM(COALESCE(ie.rateuom, ''))) AS rateuom
FROM mimic_icu.inputevents ie
JOIN cohort_base cb
  ON ie.stay_id = cb.cohort_stay_id
WHERE CAST(ie.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 72 HOUR)
  AND COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP)) > cb.icu_intime;

CREATE OR REPLACE TEMP TABLE _mimic_win_in AS
WITH overlapped AS (
    SELECT
        g.cohort_stay_id,
        g.window_idx,
        ie.itemid,
        ie.weight_kg,
        ie.amount,
        ie.amountuom,
        ie.totalamount,
        ie.totalamountuom,
        ie.rate,
        ie.rateuom,
        GREATEST(0.0, LEAST(g.window_end_hr, ie.et_hr) - GREATEST(g.window_start_hr, ie.st_hr)) AS overlap_hr,
        GREATEST(0.0, LEAST(g.window_end_hr, ie.et_hr) - GREATEST(g.window_start_hr, ie.st_hr)) / ie.total_dur_hr AS overlap_frac
    FROM _mimic_win_grid g
    JOIN _mimic_ie_72h ie
      ON g.cohort_stay_id = ie.cohort_stay_id
     AND ie.et_hr > g.window_start_hr
     AND ie.st_hr < g.window_end_hr
),
vaso_rates AS (
    SELECT
        cohort_stay_id,
        window_idx,
        overlap_frac,
        amount,
        amountuom,
        totalamount,
        totalamountuom,
        itemid,
        -- Standardize catecholamines/phenylephrine to mcg/kg/min and vasopressin to units/kg/min
        CASE
            WHEN rate IS NULL OR rate < 0.0 THEN NULL
            WHEN itemid IN (221906, 221289, 221662, 221653, 221986, 221749, 229630, 229632) THEN
                CASE
                    WHEN rateuom LIKE '%mcg/kg/min%' OR rateuom LIKE '%ug/kg/min%' THEN rate
                    WHEN rateuom LIKE '%mcg/min%' OR rateuom LIKE '%ug/min%' THEN rate / weight_kg
                    WHEN rateuom LIKE '%mcg/kg/hr%' OR rateuom LIKE '%ug/kg/hr%' THEN rate / 60.0
                    WHEN rateuom LIKE '%mcg/hr%' OR rateuom LIKE '%ug/hr%' THEN rate / (60.0 * weight_kg)
                    WHEN rateuom LIKE '%mg/hr%' THEN (rate * 1000.0) / (60.0 * weight_kg)
                    WHEN rateuom LIKE '%mg/min%' THEN (rate * 1000.0) / weight_kg
                    ELSE NULL
                END
            WHEN itemid = 222315 THEN
                CASE
                    WHEN rateuom LIKE '%units/kg/min%' OR rateuom LIKE '%u/kg/min%' THEN rate
                    WHEN rateuom LIKE '%units/min%' OR rateuom LIKE '%u/min%' THEN rate / weight_kg
                    WHEN rateuom LIKE '%milliunits/min%' THEN (rate / 1000.0) / weight_kg
                    WHEN rateuom LIKE '%units/hr%' OR rateuom LIKE '%u/hr%' THEN rate / (60.0 * weight_kg)
                    ELSE NULL
                END
            ELSE NULL
        END AS std_rate
    FROM overlapped
)
SELECT
    cohort_stay_id,
    window_idx,
    SUM(
        CASE
            WHEN amountuom = 'ml' AND amount IS NOT NULL THEN amount * overlap_frac
            WHEN totalamountuom = 'ml' AND totalamount IS NOT NULL THEN totalamount * overlap_frac
            ELSE NULL
        END
    ) AS fluid_in_ml,
    SUM(
        CASE
            WHEN itemid IN (221794, 228340) AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * overlap_frac * 1.0
            WHEN itemid = 229639 AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * overlap_frac * 2.0
            WHEN itemid = 221342 AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * overlap_frac * 40.0
            ELSE 0.0
        END
    ) AS iv_furosemide_eq_mg,
    COALESCE(MAX(CASE WHEN itemid = 221906 AND std_rate <= 5.0 THEN LEAST(std_rate, 3.0) END), 0.0) AS norepi_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid = 221289 AND std_rate <= 5.0 THEN LEAST(std_rate, 3.0) END), 0.0) AS epi_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid = 221662 AND std_rate <= 60.0 THEN LEAST(std_rate, 50.0) END), 0.0) AS dopa_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid = 221653 AND std_rate <= 50.0 THEN LEAST(std_rate, 40.0) END), 0.0) AS dobut_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid = 221986 AND std_rate <= 2.5 THEN LEAST(std_rate, 1.5) END), 0.0) AS milrinone_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid IN (221749, 229630, 229632) AND std_rate <= 15.0 THEN LEAST(std_rate, 10.0) END), 0.0) AS phenylephrine_mcg_kg_min,
    COALESCE(MAX(CASE WHEN itemid = 222315 AND std_rate <= 0.005 THEN LEAST(std_rate, 0.002) END), 0.0) AS vasopressin_u_kg_min
FROM vaso_rates
GROUP BY cohort_stay_id, window_idx;

-- Oral Loop Diuretics in `prescriptions` (PO Furosemide 0.5x, Torsemide 2x, Bumetanide 40x, Ethacrynic 0.8x)
CREATE OR REPLACE TEMP TABLE _mimic_win_po_diur AS
WITH rx_clean AS (
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, date_diff('minute', cb.icu_intime, CAST(rx.starttime AS TIMESTAMP)) / 60.0) AS st_hr,
        LEAST(
            72.0,
            date_diff(
                'minute',
                cb.icu_intime,
                COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 12 HOUR)
            ) / 60.0
        ) AS et_hr,
        TRY_CAST(REGEXP_EXTRACT(CAST(rx.dose_val_rx AS VARCHAR), '([0-9]+(\.[0-9]+)?)', 1) AS DOUBLE) AS dose_mg,
        COALESCE(NULLIF(TRY_CAST(rx.doses_per_24_hrs AS DOUBLE), 0.0), 1.0) AS doses_24h,
        CASE
            WHEN LOWER(rx.drug) LIKE '%torsemide%' THEN 2.0
            WHEN LOWER(rx.drug) LIKE '%bumetanide%' THEN 40.0
            WHEN LOWER(rx.drug) LIKE '%ethacrynic%' THEN 0.8
            WHEN LOWER(rx.drug) LIKE '%furosemide%' OR LOWER(rx.drug) LIKE '%lasix%' THEN 0.5
            ELSE 0.0
        END AS eq_factor
    FROM mimic_hosp.prescriptions rx
    JOIN cohort_base cb
      ON rx.subject_id = cb.subject_id AND rx.hadm_id = cb.hosp_stay_id
    WHERE (
        LOWER(COALESCE(rx.route, '')) LIKE '%po%'
        OR LOWER(COALESCE(rx.route, '')) LIKE '%oral%'
        OR LOWER(COALESCE(rx.route, '')) LIKE '%ng%'
    )
      AND LOWER(COALESCE(rx.dose_unit_rx, 'mg')) = 'mg'
      AND (
        LOWER(rx.drug) LIKE '%furosemide%'
        OR LOWER(rx.drug) LIKE '%lasix%'
        OR LOWER(rx.drug) LIKE '%torsemide%'
        OR LOWER(rx.drug) LIKE '%bumetanide%'
        OR LOWER(rx.drug) LIKE '%ethacrynic%'
      )
      AND CAST(rx.starttime AS TIMESTAMP) < (cb.icu_intime + INTERVAL 72 HOUR)
      AND COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 12 HOUR) > cb.icu_intime
)
SELECT
    g.cohort_stay_id,
    g.window_idx,
    SUM(
        COALESCE(rx.dose_mg, 0.0)
        * rx.eq_factor
        * (rx.doses_24h / 24.0)
        * GREATEST(0.0, LEAST(g.window_end_hr, rx.et_hr) - GREATEST(g.window_start_hr, rx.st_hr))
    ) AS po_furosemide_eq_mg
FROM _mimic_win_grid g
JOIN rx_clean rx
  ON g.cohort_stay_id = rx.cohort_stay_id
 AND rx.et_hr > g.window_start_hr
 AND rx.st_hr < g.window_end_hr
WHERE rx.eq_factor > 0.0 AND rx.dose_mg IS NOT NULL
GROUP BY g.cohort_stay_id, g.window_idx;

-- 4. Vitals & Non-Renal SOFA Components per 12h Window
CREATE OR REPLACE TEMP TABLE _mimic_win_vitals_labs AS
WITH ce_agg AS (
    SELECT
        cohort_stay_id,
        window_idx,
        AVG(valuenum) FILTER (WHERE itemid = 220052 AND valuenum BETWEEN 25.0 AND 180.0) AS art_map_mean,
        AVG(valuenum) FILTER (WHERE itemid = 220181 AND valuenum BETWEEN 25.0 AND 180.0) AS nibp_map_mean,
        MIN(valuenum) FILTER (WHERE itemid IN (220052, 220181) AND valuenum BETWEEN 25.0 AND 180.0) AS map_min,
        AVG(valuenum) FILTER (WHERE itemid = 220074 AND valuenum BETWEEN -5.0 AND 40.0) AS cvp_mmhg,
        MAX(
            CASE
                WHEN itemid = 223835 AND valuenum > 1.0 AND valuenum <= 100.0 THEN valuenum
                WHEN itemid = 223835 AND valuenum > 0.20 AND valuenum <= 1.0 THEN valuenum * 100.0
                ELSE NULL
            END
        ) AS fio2_pct,
        MIN(valuenum) FILTER (WHERE itemid = 220277 AND valuenum BETWEEN 40.0 AND 100.0) AS spo2_min
    FROM _mimic_ce_72h
    WHERE window_idx BETWEEN 0 AND 5
    GROUP BY cohort_stay_id, window_idx
),
gcs_per_time AS (
    SELECT
        cohort_stay_id,
        window_idx,
        ROUND(hr_from_icu, 1) AS hr_bin,
        MAX(valuenum) FILTER (WHERE itemid = 220739) AS gcs_eye,
        MAX(valuenum) FILTER (WHERE itemid = 223900) AS gcs_verbal,
        MAX(valuenum) FILTER (WHERE itemid = 223901) AS gcs_motor
    FROM _mimic_ce_72h
    WHERE itemid IN (220739, 223900, 223901) AND window_idx BETWEEN 0 AND 5
    GROUP BY cohort_stay_id, window_idx, ROUND(hr_from_icu, 1)
),
gcs_agg AS (
    SELECT
        cohort_stay_id,
        window_idx,
        MIN(COALESCE(gcs_eye, 4.0) + COALESCE(gcs_verbal, 5.0) + COALESCE(gcs_motor, 6.0)) AS gcs_min
    FROM gcs_per_time
    GROUP BY cohort_stay_id, window_idx
),
lab_agg AS (
    SELECT
        cohort_stay_id,
        CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER) AS window_idx,
        MAX(valuenum) FILTER (WHERE itemid = 50885 AND valuenum BETWEEN 0.05 AND 60.0) AS bili_max,
        MIN(valuenum) FILTER (WHERE itemid = 51265 AND valuenum BETWEEN 1.0 AND 1500.0) AS plt_min,
        MIN(valuenum) FILTER (WHERE itemid = 50821 AND valuenum BETWEEN 20.0 AND 600.0) AS pao2_min
    FROM _mimic_labs_72h
    WHERE hr_from_icu >= 0.0 AND hr_from_icu < 72.0
    GROUP BY cohort_stay_id, 2
),
pre_labs AS (
    SELECT
        cohort_stay_id,
        MAX(valuenum) FILTER (WHERE itemid = 50885 AND valuenum BETWEEN 0.05 AND 60.0) AS pre_bili,
        MIN(valuenum) FILTER (WHERE itemid = 51265 AND valuenum BETWEEN 1.0 AND 1500.0) AS pre_plt,
        MIN(valuenum) FILTER (WHERE itemid = 50821 AND valuenum BETWEEN 20.0 AND 600.0) AS pre_pao2
    FROM _mimic_labs_72h
    WHERE hr_from_icu < 0.0
    GROUP BY cohort_stay_id
)
SELECT
    g.cohort_stay_id,
    g.window_idx,
    ROUND(COALESCE(ce.art_map_mean, ce.nibp_map_mean), 2) AS map_mmhg,
    ce.map_min,
    ROUND(ce.cvp_mmhg, 2) AS cvp_mmhg,
    CASE WHEN la.pao2_min IS NOT NULL THEN 1 ELSE 0 END AS raw_pao2_present,
    CASE WHEN la.plt_min IS NOT NULL THEN 1 ELSE 0 END AS raw_plt_present,
    CASE WHEN la.bili_max IS NOT NULL THEN 1 ELSE 0 END AS raw_bili_present,
    CASE WHEN gc.gcs_min IS NOT NULL THEN 1 ELSE 0 END AS raw_gcs_present,
    -- 24h LOCF (up to 2 preceding 12h windows + pre-ICU baseline) for SOFA organ subscores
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
        LAST_VALUE(ce.fio2_pct IGNORE NULLS) OVER (
            PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
        ),
        21.0
    ) AS fio2_locf,
    ce.spo2_min,
    LAST_VALUE(gc.gcs_min IGNORE NULLS) OVER (
        PARTITION BY g.cohort_stay_id ORDER BY g.window_idx ASC ROWS BETWEEN 2 PRECEDING AND CURRENT ROW
    ) AS gcs_locf
FROM _mimic_win_grid g
LEFT JOIN ce_agg ce ON g.cohort_stay_id = ce.cohort_stay_id AND g.window_idx = ce.window_idx
LEFT JOIN gcs_agg gc ON g.cohort_stay_id = gc.cohort_stay_id AND g.window_idx = gc.window_idx
LEFT JOIN lab_agg la ON g.cohort_stay_id = la.cohort_stay_id AND g.window_idx = la.window_idx
LEFT JOIN pre_labs pl ON g.cohort_stay_id = pl.cohort_stay_id;

-- 5. Final Harmonized 72h Longitudinal Table (`timeseries_72h`)
CREATE OR REPLACE TABLE timeseries_72h AS
WITH base_panel AS (
    SELECT
        'mimic_iv' AS database_source,
        g.cohort_stay_id,
        g.window_idx,
        g.window_start_hr,
        g.window_end_hr,
        g.observed_window_hours,
        sc.scr_mg_dl,
        sc.scr_locf_mg_dl,
        sc.scr_slope_12h,
        ROUND(ou.urine_output_ml, 2) AS urine_output_ml,
        CASE
            WHEN ou.urine_output_ml IS NOT NULL
            THEN ROUND(ou.urine_output_ml / (g.observed_window_hours * g.weight_kg), 4)
            ELSE NULL
        END AS urine_rate_ml_kg_h,
        ROUND(COALESCE(ie.iv_furosemide_eq_mg, 0.0) + COALESCE(po.po_furosemide_eq_mg, 0.0), 2) AS furosemide_eq_mg,
        vl.map_mmhg,
        vl.cvp_mmhg,
        ROUND(
            COALESCE(ie.dopa_mcg_kg_min, 0.0)
            + COALESCE(ie.dobut_mcg_kg_min, 0.0)
            + 100.0 * COALESCE(ie.epi_mcg_kg_min, 0.0)
            + 10.0 * COALESCE(ie.milrinone_mcg_kg_min, 0.0)
            + 10000.0 * COALESCE(ie.vasopressin_u_kg_min, 0.0)
            + 100.0 * COALESCE(ie.norepi_mcg_kg_min, 0.0)
            + 10.0 * COALESCE(ie.phenylephrine_mcg_kg_min, 0.0),
            2
        ) AS vis_score,
        ROUND(ie.fluid_in_ml, 2) AS fluid_in_ml,
        ROUND(ou.fluid_out_ml, 2) AS fluid_out_ml,
        CASE
            WHEN ie.fluid_in_ml IS NULL AND ou.fluid_out_ml IS NULL THEN NULL
            ELSE ROUND(COALESCE(ie.fluid_in_ml, 0.0) - COALESCE(ou.fluid_out_ml, 0.0), 2)
        END AS net_fluid_balance_ml,
        -- Non-renal SOFA organ subscores (0..4 each)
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
            WHEN COALESCE(ie.dopa_mcg_kg_min, 0.0) > 15.0
              OR COALESCE(ie.epi_mcg_kg_min, 0.0) > 0.1
              OR COALESCE(ie.norepi_mcg_kg_min, 0.0) > 0.1 THEN 4
            WHEN COALESCE(ie.dopa_mcg_kg_min, 0.0) > 5.0
              OR (COALESCE(ie.epi_mcg_kg_min, 0.0) > 0.0 AND COALESCE(ie.epi_mcg_kg_min, 0.0) <= 0.1)
              OR (COALESCE(ie.norepi_mcg_kg_min, 0.0) > 0.0 AND COALESCE(ie.norepi_mcg_kg_min, 0.0) <= 0.1) THEN 3
            WHEN (COALESCE(ie.dopa_mcg_kg_min, 0.0) > 0.0 AND COALESCE(ie.dopa_mcg_kg_min, 0.0) <= 5.0)
              OR COALESCE(ie.dobut_mcg_kg_min, 0.0) > 0.0 THEN 2
            WHEN vl.map_min IS NOT NULL AND vl.map_min < 70.0 THEN 1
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
    FROM _mimic_win_grid g
    LEFT JOIN _mimic_win_scr sc ON g.cohort_stay_id = sc.cohort_stay_id AND g.window_idx = sc.window_idx
    LEFT JOIN _mimic_win_out ou ON g.cohort_stay_id = ou.cohort_stay_id AND g.window_idx = ou.window_idx
    LEFT JOIN _mimic_win_in ie ON g.cohort_stay_id = ie.cohort_stay_id AND g.window_idx = ie.window_idx
    LEFT JOIN _mimic_win_po_diur po ON g.cohort_stay_id = po.cohort_stay_id AND g.window_idx = po.window_idx
    LEFT JOIN _mimic_win_vitals_labs vl ON g.cohort_stay_id = vl.cohort_stay_id AND g.window_idx = vl.window_idx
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
            WHERE marker_role = 'lactate' AND valuenum BETWEEN 0.1 AND 35.0 AND hr_from_icu BETWEEN -6.0 AND 24.0
        ) AS baseline_lactate_mmol_l,
        ARG_MIN(valuenum, ABS(hr_from_icu)) FILTER (
            WHERE marker_role = 'bnp' AND valuenum > 0.0 AND hr_from_icu BETWEEN -24.0 AND 48.0
        ) AS baseline_bnp_pg_ml,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid IN (50882, 50803) AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 24.0
        ) AS bicarb_pre24h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid IN (50882, 50803) AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 48.0
        ) AS bicarb_pre48h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid IN (50882, 50803) AND valuenum BETWEEN 5.0 AND 60.0 AND hr_from_icu <= 72.0
        ) AS bicarb_pre72h_mmol_l,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid = 50820 AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 24.0
        ) AS ph_pre24h,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid = 50820 AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 48.0
        ) AS ph_pre48h,
        ARG_MAX(valuenum, hr_from_icu) FILTER (
            WHERE itemid = 50820 AND valuenum BETWEEN 6.70 AND 7.80 AND hr_from_icu <= 72.0
        ) AS ph_pre72h
    FROM _mimic_labs_72h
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

-- 8. Window Infusion Carrier Audit (MIMIC `inputevents` natively captures IV infusion carrier volumes in `fluid_in_ml`)
CREATE OR REPLACE TABLE window_infusion_carrier_audit AS
SELECT
    cohort_stay_id,
    window_idx,
    0.0 AS uncaptured_infusion_carrier_ml
FROM timeseries_72h;

-- 9. Carbonic Anhydrase Inhibitor (Acetazolamide / Diamox) + Loop Diuretic Translational Exposure Table
CREATE OR REPLACE TABLE acetazolamide_exposures AS
WITH acet_events AS (
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, ROUND(date_diff('minute', cb.icu_intime, CAST(rx.starttime AS TIMESTAMP)) / 60.0, 3)) AS ev_hr,
        CASE WHEN UPPER(COALESCE(rx.route, '')) LIKE '%IV%' THEN 1 ELSE 0 END AS is_iv,
        COALESCE(TRY_CAST(regexp_extract(CAST(rx.dose_val_rx AS VARCHAR), '([0-9]+\\.?[0-9]*)', 1) AS DOUBLE), 250.0) AS dose_mg
    FROM mimic_hosp.prescriptions rx
    JOIN cohort_base cb
      ON rx.hadm_id = cb.hosp_stay_id
    WHERE (
        LOWER(COALESCE(rx.drug, '')) LIKE '%acetazolamide%'
        OR LOWER(COALESCE(rx.drug, '')) LIKE '%diamox%'
    )
      AND rx.starttime IS NOT NULL
      AND CAST(rx.starttime AS TIMESTAMP) >= cb.icu_intime
      AND CAST(rx.starttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 7 DAY)
    UNION ALL
    SELECT
        cb.cohort_stay_id,
        GREATEST(0.0, ROUND(date_diff('minute', cb.icu_intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0, 3)) AS ev_hr,
        1 AS is_iv,
        COALESCE(TRY_CAST(ie.amount AS DOUBLE), 250.0) AS dose_mg
    FROM mimic_icu.inputevents ie
    JOIN mimic_icu.d_items di
      ON ie.itemid = di.itemid
    JOIN cohort_base cb
      ON ie.stay_id = cb.cohort_stay_id
    WHERE (
        LOWER(COALESCE(di.label, '')) LIKE '%acetazolamide%'
        OR LOWER(COALESCE(di.label, '')) LIKE '%diamox%'
    )
      AND CAST(ie.starttime AS TIMESTAMP) >= cb.icu_intime
      AND CAST(ie.starttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 7 DAY)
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
        FROM mimic_icu.inputevents ie
        JOIN cohort_base cb ON ie.stay_id = cb.cohort_stay_id
        WHERE ie.itemid IN (221794, 228340, 229639, 221342)
          AND TRY_CAST(ie.amount AS DOUBLE) > 0.0
          AND CAST(ie.starttime AS TIMESTAMP) >= (cb.icu_intime + INTERVAL 72 HOUR)
          AND CAST(ie.starttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 120 HOUR)
        UNION ALL
        SELECT cb.cohort_stay_id
        FROM mimic_hosp.prescriptions rx
        JOIN cohort_base cb ON rx.hadm_id = cb.hosp_stay_id
        WHERE (
            LOWER(COALESCE(rx.drug, '')) LIKE '%furosemide%'
            OR LOWER(COALESCE(rx.drug, '')) LIKE '%lasix%'
            OR LOWER(COALESCE(rx.drug, '')) LIKE '%torsemide%'
            OR LOWER(COALESCE(rx.drug, '')) LIKE '%bumetanide%'
        )
          AND CAST(rx.starttime AS TIMESTAMP) >= (cb.icu_intime + INTERVAL 72 HOUR)
          AND CAST(rx.starttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 120 HOUR)
    ) sub_lp
),
uo_post48_120 AS (
    SELECT
        cb.cohort_stay_id,
        SUM(
            CASE
                WHEN oe.itemid = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
                ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
            END
        ) FILTER (
            WHERE date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0 > 48.0
              AND date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0 <= 96.0
        ) AS uo_48_96h_raw_ml,
        SUM(
            CASE
                WHEN oe.itemid = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
                ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
            END
        ) FILTER (
            WHERE date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0 > 72.0
              AND date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0 <= 120.0
        ) AS uo_72_120h_raw_ml,
        GREATEST(12.0, LEAST(48.0, LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) - 48.0)) AS obs_hr_48_96,
        GREATEST(12.0, LEAST(48.0, LEAST(cb.icu_los_hours, COALESCE(ko.death_hr_from_icu, 999999.0)) - 72.0)) AS obs_hr_72_120
    FROM cohort_base cb
    JOIN kdigo_outcomes ko ON cb.cohort_stay_id = ko.cohort_stay_id
    LEFT JOIN mimic_icu.outputevents oe
      ON oe.stay_id = cb.cohort_stay_id
     AND oe.itemid IN (226559, 226560, 226561, 226584, 226563, 226564, 226565, 226567, 226557, 226558, 227488, 227489)
     AND TRY_CAST(oe.value AS DOUBLE) BETWEEN 0.0 AND 10000.0
     AND CAST(oe.charttime AS TIMESTAMP) > (cb.icu_intime + INTERVAL 48 HOUR)
     AND CAST(oe.charttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 120 HOUR)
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
