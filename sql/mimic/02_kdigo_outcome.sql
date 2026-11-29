-- ============================================================================
-- MIMIC-IV v3.1 KDIGO AKI (1-3) + Pure-SCr AKI + MAKE28 + Competing Risks
-- Module: sql/mimic/02_kdigo_outcome.sql
--
-- Harmonized Definitions (Zero False-Zero Imputation):
--   1. Baseline SCr: lowest SCr in [-168h, 0h] pre-ICU; fallback (0h, +6h]; fallback (0h, +168h].
--   2. KDIGO SCr staging over (0h, 168h] + Pure-SCr endpoint `aki_stage23_scr_only_7d`.
--   3. KDIGO 6h/12h/24h rolling urine output (mL/kg/h):
--      - STRICTLY NO `COALESCE(..., 0)` on unmonitored hours; rolling rates are evaluated
--        ONLY when 100% of hours in the 6h/12h/24h window are covered by documented UO spans.
--   4. `make28_in_hosp` (28-day In-Hospital Major Adverse Kidney Events):
--      - 28d in-hospital death (`<= 672h`), OR new-onset hospital CRRT, OR last in-hospital
--        serum creatinine (up to discharge / Day 28) >= 2.0x baseline SCr.
-- ============================================================================

-- 1. Extract Serum Creatinine (`itemid = 50912`) within [-7d, min(dischtime, +28d)]
CREATE OR REPLACE TEMP TABLE _mimic_scr_28d AS
SELECT
    cb.cohort_stay_id,
    ROUND(date_diff('minute', cb.icu_intime, CAST(le.charttime AS TIMESTAMP)) / 60.0, 4) AS hr_from_icu,
    CAST(le.charttime AS TIMESTAMP) AS chart_ts,
    TRY_CAST(le.valuenum AS DOUBLE) AS scr_mg_dl
FROM mimic_hosp.labevents le
JOIN cohort_base cb
  ON le.subject_id = cb.subject_id
WHERE le.itemid = 50912
  AND TRY_CAST(le.valuenum AS DOUBLE) BETWEEN 0.1 AND 25.0
  AND CAST(le.charttime AS TIMESTAMP) >= (cb.icu_intime - INTERVAL 7 DAY)
  AND CAST(le.charttime AS TIMESTAMP) <= LEAST(cb.hosp_dischtime, cb.icu_intime + INTERVAL 28 DAY);

CREATE OR REPLACE TEMP TABLE _mimic_baseline_scr AS
SELECT
    cb.cohort_stay_id,
    COALESCE(
        MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu <= 0.0),
        MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 6.0),
        ARG_MIN(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 24.0)
    ) AS baseline_scr_mg_dl,
    CASE
        WHEN MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu <= 0.0) IS NOT NULL THEN 'pre_icu_7d'
        WHEN MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 6.0) IS NOT NULL THEN 'early_icu_6h'
        WHEN ARG_MIN(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 24.0) IS NOT NULL THEN 'first_icu_24h'
        ELSE 'missing_first_24h'
    END AS baseline_scr_source,
    ARG_MAX(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 24.0) AS scr_24h_last_mg_dl,
    ARG_MAX(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 48.0) AS scr_48h_last_mg_dl,
    ARG_MAX(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 72.0) AS scr_72h_last_mg_dl,
    MAX(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 24.0 AND s.hr_from_icu <= 96.0) AS peak_scr_24_96h_mg_dl,
    MAX(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 48.0 AND s.hr_from_icu <= 120.0) AS peak_scr_48_120h_mg_dl,
    MAX(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 72.0 AND s.hr_from_icu <= 144.0) AS peak_scr_72_144h_mg_dl,
    MAX(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 168.0) AS peak_scr_7d_mg_dl,
    ARG_MAX(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 672.0) AS last_hosp_scr_28d_mg_dl,
    MAX(s.hr_from_icu) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 672.0) AS last_hosp_scr_28d_hr
FROM cohort_base cb
LEFT JOIN _mimic_scr_28d s
  ON cb.cohort_stay_id = s.cohort_stay_id
GROUP BY cb.cohort_stay_id;

CREATE OR REPLACE TEMP TABLE _mimic_scr_kdigo_events AS
WITH scr_win AS (
    SELECT
        s.cohort_stay_id,
        s.hr_from_icu,
        s.scr_mg_dl,
        b.baseline_scr_mg_dl,
        MIN(s.scr_mg_dl) OVER (
            PARTITION BY s.cohort_stay_id
            ORDER BY s.hr_from_icu ASC
            RANGE BETWEEN 48.0 PRECEDING AND CURRENT ROW
        ) AS min_scr_prev_48h
    FROM _mimic_scr_28d s
    JOIN _mimic_baseline_scr b
      ON s.cohort_stay_id = b.cohort_stay_id
    WHERE s.hr_from_icu <= 168.0
)
SELECT
    cohort_stay_id,
    hr_from_icu,
    CASE
        WHEN baseline_scr_mg_dl IS NULL THEN 0
        WHEN (scr_mg_dl / baseline_scr_mg_dl) >= 3.0
          OR (
              scr_mg_dl >= 4.0
              AND ((scr_mg_dl - min_scr_prev_48h) >= 0.3 OR (scr_mg_dl / baseline_scr_mg_dl) >= 1.5)
          ) THEN 3
        WHEN (scr_mg_dl / baseline_scr_mg_dl) >= 2.0 THEN 2
        WHEN (scr_mg_dl / baseline_scr_mg_dl) >= 1.5
          OR (scr_mg_dl - min_scr_prev_48h) >= 0.3 THEN 1
        ELSE 0
    END AS scr_stage
FROM scr_win
WHERE hr_from_icu > 0.0 AND hr_from_icu <= 168.0;

-- 2. Rolling 6h / 12h / 24h Smoothed Urine Output Staging (NO zero-filling on unrecorded gaps)
CREATE OR REPLACE TEMP TABLE _mimic_uo_intervals AS
WITH uo_raw AS (
    SELECT
        cb.cohort_stay_id,
        cb.weight_kg,
        cb.icu_los_hours,
        GREATEST(
            0.01,
            ROUND(date_diff('minute', cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0, 3)
        ) AS chart_hr,
        SUM(
            CASE
                WHEN oe.itemid = 227488 THEN -1.0 * TRY_CAST(oe.value AS DOUBLE)
                ELSE TRY_CAST(oe.value AS DOUBLE)
            END
        ) AS uo_ml
    FROM mimic_icu.outputevents oe
    JOIN cohort_base cb
      ON oe.stay_id = cb.cohort_stay_id
    WHERE oe.itemid IN (
        226559, 226560, 226561, 226584, 226563, 226564,
        226565, 226567, 226557, 226558, 227488, 227489
    )
      AND TRY_CAST(oe.value AS DOUBLE) BETWEEN 0.0 AND 5000.0
      AND CAST(oe.charttime AS TIMESTAMP) > cb.icu_intime
      AND CAST(oe.charttime AS TIMESTAMP) <= LEAST(cb.icu_outtime, cb.icu_intime + INTERVAL 7 DAY)
    GROUP BY cb.cohort_stay_id, cb.weight_kg, cb.icu_los_hours, cb.icu_intime, CAST(oe.charttime AS TIMESTAMP)
),
uo_spans AS (
    SELECT
        cohort_stay_id,
        weight_kg,
        icu_los_hours,
        CAST(
            FLOOR(
                COALESCE(
                    LAG(chart_hr) OVER (PARTITION BY cohort_stay_id ORDER BY chart_hr ASC),
                    GREATEST(0.0, chart_hr - 6.0)
                )
            ) AS INTEGER
        ) AS start_hr_int,
        CAST(GREATEST(1, CEIL(chart_hr)) AS INTEGER) AS end_hr_int,
        GREATEST(0.0, uo_ml) AS uo_ml
    FROM uo_raw
)
SELECT
    cohort_stay_id,
    weight_kg,
    icu_los_hours,
    GREATEST(start_hr_int, end_hr_int - 12) AS start_hr_int,
    LEAST(168, end_hr_int) AS end_hr_int,
    uo_ml / GREATEST(1.0, CAST(LEAST(168, end_hr_int) - GREATEST(start_hr_int, end_hr_int - 12) AS DOUBLE)) AS hourly_uo_ml
FROM uo_spans
WHERE LEAST(168, end_hr_int) > GREATEST(start_hr_int, end_hr_int - 12);

CREATE OR REPLACE TEMP TABLE _mimic_uo_kdigo_events AS
WITH stay_uo_bounds AS (
    SELECT
        cohort_stay_id,
        MAX(weight_kg) AS weight_kg,
        MAX(end_hr_int) AS max_monitored_hr
    FROM _mimic_uo_intervals
    GROUP BY cohort_stay_id
),
hourly_grid AS (
    SELECT
        b.cohort_stay_id,
        b.weight_kg,
        gs.hr_int
    FROM stay_uo_bounds b
    CROSS JOIN generate_series(1, 168) AS gs(hr_int)
    WHERE gs.hr_int <= b.max_monitored_hr
),
hourly_uo AS (
    SELECT
        g.cohort_stay_id,
        g.weight_kg,
        g.hr_int,
        -- Uncovered hours remain strictly NULL (never imputed to 0 mL!)
        SUM(iv.hourly_uo_ml) AS uo_ml_hr
    FROM hourly_grid g
    LEFT JOIN _mimic_uo_intervals iv
      ON g.cohort_stay_id = iv.cohort_stay_id
     AND g.hr_int > iv.start_hr_int
     AND g.hr_int <= iv.end_hr_int
    GROUP BY g.cohort_stay_id, g.weight_kg, g.hr_int
),
rolling_uo AS (
    SELECT
        cohort_stay_id,
        hr_int,
        CASE
            WHEN hr_int >= 6
             AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) = 6
            THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) / weight_kg
            ELSE NULL
        END AS uo_rate_6h,
        CASE
            WHEN hr_int >= 12
             AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) = 12
            THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) / weight_kg
            ELSE NULL
        END AS uo_rate_12h,
        CASE
            WHEN hr_int >= 24
             AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) = 24
            THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ASC ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) / weight_kg
            ELSE NULL
        END AS uo_rate_24h
    FROM hourly_uo
)
SELECT
    cohort_stay_id,
    CAST(hr_int AS DOUBLE) AS hr_from_icu,
    uo_rate_6h,
    CASE
        WHEN uo_rate_6h IS NULL AND uo_rate_12h IS NULL AND uo_rate_24h IS NULL THEN NULL
        WHEN (uo_rate_24h IS NOT NULL AND uo_rate_24h < 0.3)
          OR (uo_rate_12h IS NOT NULL AND uo_rate_12h < 0.05) THEN 3
        WHEN uo_rate_12h IS NOT NULL AND uo_rate_12h < 0.5 THEN 2
        WHEN uo_rate_6h IS NOT NULL AND uo_rate_6h < 0.5 THEN 1
        ELSE 0
    END AS uo_stage
FROM rolling_uo
WHERE uo_rate_6h IS NOT NULL OR uo_rate_12h IS NOT NULL OR uo_rate_24h IS NOT NULL;

-- 3. Post-admission CRRT / RRT Initiation
CREATE OR REPLACE TEMP TABLE _mimic_crrt_events AS
SELECT
    cb.cohort_stay_id,
    MIN(
        ROUND(date_diff('minute', cb.icu_intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0, 3)
    ) AS crrt_onset_hr
FROM cohort_base cb
JOIN mimic_icu.procedureevents pe
  ON cb.cohort_stay_id = pe.stay_id
WHERE pe.itemid IN (225802, 225803, 225805, 225809, 225441, 225436)
  AND CAST(pe.starttime AS TIMESTAMP) > cb.icu_intime
GROUP BY cb.cohort_stay_id;

-- 4. Combine KDIGO AKI stages, Pure-SCr AKI, MAKE28, Mortality, and Competing Risks
CREATE OR REPLACE TABLE kdigo_outcomes AS
WITH scr_agg AS (
    SELECT
        cohort_stay_id,
        MAX(scr_stage) AS kdigo_scr_stage,
        MAX(scr_stage) FILTER (WHERE hr_from_icu <= 24.0) AS kdigo_scr_stage_24h,
        MAX(scr_stage) FILTER (WHERE hr_from_icu <= 48.0) AS kdigo_scr_stage_48h,
        MAX(scr_stage) FILTER (WHERE hr_from_icu <= 72.0) AS kdigo_scr_stage_72h,
        MIN(hr_from_icu) FILTER (WHERE scr_stage >= 1) AS scr_aki1_hr,
        MIN(hr_from_icu) FILTER (WHERE scr_stage >= 2) AS scr_aki23_hr
    FROM _mimic_scr_kdigo_events
    GROUP BY cohort_stay_id
),
uo_agg AS (
    SELECT
        cohort_stay_id,
        MIN(uo_rate_6h) AS min_uo_6h_ml_kg_h,
        MAX(uo_stage) AS kdigo_uo_stage,
        MAX(uo_stage) FILTER (WHERE hr_from_icu <= 24.0) AS kdigo_uo_stage_24h,
        MAX(uo_stage) FILTER (WHERE hr_from_icu <= 48.0) AS kdigo_uo_stage_48h,
        MAX(uo_stage) FILTER (WHERE hr_from_icu <= 72.0) AS kdigo_uo_stage_72h,
        MIN(hr_from_icu) FILTER (WHERE uo_stage >= 1) AS uo_aki1_hr,
        MIN(hr_from_icu) FILTER (WHERE uo_stage >= 2) AS uo_aki23_hr
    FROM _mimic_uo_kdigo_events
    GROUP BY cohort_stay_id
),
merged AS (
    SELECT
        cb.cohort_stay_id,
        b.baseline_scr_mg_dl,
        b.baseline_scr_source,
        ROUND(b.scr_24h_last_mg_dl, 3) AS scr_24h_last_mg_dl,
        ROUND(b.scr_48h_last_mg_dl, 3) AS scr_48h_last_mg_dl,
        ROUND(b.scr_72h_last_mg_dl, 3) AS scr_72h_last_mg_dl,
        b.peak_scr_24_96h_mg_dl,
        b.peak_scr_48_120h_mg_dl,
        b.peak_scr_72_144h_mg_dl,
        b.peak_scr_7d_mg_dl,
        ROUND(b.last_hosp_scr_28d_mg_dl, 3) AS last_hosp_scr_28d_mg_dl,
        ROUND(b.last_hosp_scr_28d_hr, 3) AS last_hosp_scr_28d_hr,
        ROUND(u.min_uo_6h_ml_kg_h, 3) AS min_uo_6h_ml_kg_h,
        s.kdigo_scr_stage AS raw_kdigo_scr_stage,
        u.kdigo_uo_stage AS kdigo_uo_stage,
        COALESCE(s.kdigo_scr_stage, 0) AS kdigo_scr_stage,
        CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 168.0 THEN 1 ELSE 0 END AS crrt_7d_flag,
        CASE WHEN c.crrt_onset_hr IS NOT NULL THEN 1 ELSE 0 END AS crrt_hosp_flag,
        c.crrt_onset_hr,
        s.scr_aki23_hr,
        GREATEST(
            COALESCE(s.kdigo_scr_stage_24h, 0),
            COALESCE(u.kdigo_uo_stage_24h, 0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 24.0 THEN 3 ELSE 0 END
        ) AS kdigo_stage_24h,
        GREATEST(
            COALESCE(s.kdigo_scr_stage_48h, 0),
            COALESCE(u.kdigo_uo_stage_48h, 0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 48.0 THEN 3 ELSE 0 END
        ) AS kdigo_stage_48h,
        GREATEST(
            COALESCE(s.kdigo_scr_stage_72h, 0),
            COALESCE(u.kdigo_uo_stage_72h, 0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 72.0 THEN 3 ELSE 0 END
        ) AS kdigo_stage_72h,
        GREATEST(
            COALESCE(s.kdigo_scr_stage, 0),
            COALESCE(u.kdigo_uo_stage, 0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 168.0 THEN 3 ELSE 0 END
        ) AS kdigo_aki_stage,
        LEAST(
            COALESCE(s.scr_aki1_hr, 999999.0),
            COALESCE(u.uo_aki1_hr, 999999.0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 168.0 THEN c.crrt_onset_hr ELSE 999999.0 END
        ) AS raw_aki1_hr,
        LEAST(
            COALESCE(s.scr_aki23_hr, 999999.0),
            COALESCE(u.uo_aki23_hr, 999999.0),
            CASE WHEN c.crrt_onset_hr IS NOT NULL AND c.crrt_onset_hr <= 168.0 THEN c.crrt_onset_hr ELSE 999999.0 END
        ) AS raw_aki23_hr,
        CASE
            WHEN cb.hospital_expire_flag = 1 OR cb.hosp_deathtime IS NOT NULL THEN 1
            ELSE 0
        END AS death_in_hosp,
        CASE
            WHEN cb.hosp_deathtime IS NOT NULL THEN
                GREATEST(0.1, ROUND(date_diff('minute', cb.icu_intime, cb.hosp_deathtime) / 60.0, 3))
            WHEN cb.hospital_expire_flag = 1 THEN
                GREATEST(0.1, ROUND(date_diff('minute', cb.icu_intime, cb.hosp_dischtime) / 60.0, 3))
            ELSE NULL
        END AS in_hosp_death_hr_from_icu,
        CASE
            WHEN cb.hosp_deathtime IS NOT NULL THEN
                GREATEST(0.1, ROUND(date_diff('minute', cb.icu_intime, cb.hosp_deathtime) / 60.0, 3))
            WHEN cb.hospital_expire_flag = 1 THEN
                GREATEST(0.1, ROUND(date_diff('minute', cb.icu_intime, cb.hosp_dischtime) / 60.0, 3))
            WHEN cb.pat_dod IS NOT NULL THEN
                GREATEST(
                    0.1,
                    ROUND(
                        date_diff('minute', cb.icu_intime, CAST(cb.pat_dod AS TIMESTAMP) + INTERVAL 23 HOUR + INTERVAL 59 MINUTE) / 60.0,
                        3
                    )
                )
            ELSE NULL
        END AS death_hr_from_icu,
        GREATEST(0.1, ROUND(date_diff('minute', cb.icu_intime, cb.hosp_dischtime) / 60.0, 3)) AS hosp_disch_hr_from_icu
    FROM cohort_base cb
    LEFT JOIN _mimic_baseline_scr b ON cb.cohort_stay_id = b.cohort_stay_id
    LEFT JOIN scr_agg s ON cb.cohort_stay_id = s.cohort_stay_id
    LEFT JOIN uo_agg u ON cb.cohort_stay_id = u.cohort_stay_id
    LEFT JOIN _mimic_crrt_events c ON cb.cohort_stay_id = c.cohort_stay_id
)
SELECT
    cohort_stay_id,
    baseline_scr_mg_dl,
    baseline_scr_source,
    scr_24h_last_mg_dl,
    scr_48h_last_mg_dl,
    scr_72h_last_mg_dl,
    peak_scr_7d_mg_dl,
    last_hosp_scr_28d_mg_dl,
    min_uo_6h_ml_kg_h,
    kdigo_scr_stage,
    kdigo_uo_stage,
    kdigo_stage_24h,
    kdigo_stage_48h,
    kdigo_stage_72h,
    kdigo_aki_stage,
    CASE
        WHEN peak_scr_24_96h_mg_dl IS NOT NULL
         AND COALESCE(scr_24h_last_mg_dl, baseline_scr_mg_dl) IS NOT NULL
         AND (peak_scr_24_96h_mg_dl - COALESCE(scr_24h_last_mg_dl, baseline_scr_mg_dl)) >= 0.3
        THEN 1 ELSE 0
    END AS scr_rise_03_post24h,
    CASE
        WHEN peak_scr_48_120h_mg_dl IS NOT NULL
         AND COALESCE(scr_48h_last_mg_dl, scr_24h_last_mg_dl, baseline_scr_mg_dl) IS NOT NULL
         AND (peak_scr_48_120h_mg_dl - COALESCE(scr_48h_last_mg_dl, scr_24h_last_mg_dl, baseline_scr_mg_dl)) >= 0.3
        THEN 1 ELSE 0
    END AS scr_rise_03_post48h,
    CASE
        WHEN peak_scr_72_144h_mg_dl IS NOT NULL
         AND COALESCE(scr_72h_last_mg_dl, scr_48h_last_mg_dl, scr_24h_last_mg_dl, baseline_scr_mg_dl) IS NOT NULL
         AND (peak_scr_72_144h_mg_dl - COALESCE(scr_72h_last_mg_dl, scr_48h_last_mg_dl, scr_24h_last_mg_dl, baseline_scr_mg_dl)) >= 0.3
        THEN 1 ELSE 0
    END AS scr_rise_03_post72h,
    CASE WHEN kdigo_aki_stage >= 1 THEN 1 ELSE 0 END AS aki_any_flag,
    CASE WHEN raw_aki1_hr <= 24.0 THEN 1 ELSE 0 END AS aki_24h_established_flag,
    CASE WHEN kdigo_aki_stage >= 2 THEN 1 ELSE 0 END AS aki_stage23_flag,
    CASE WHEN kdigo_scr_stage >= 2 THEN 1 ELSE 0 END AS aki_stage23_scr_only_7d,
    CASE WHEN raw_aki1_hr < 999999.0 THEN ROUND(raw_aki1_hr, 3) ELSE NULL END AS aki_onset_hr,
    CASE WHEN raw_aki23_hr < 999999.0 THEN ROUND(raw_aki23_hr, 3) ELSE NULL END AS aki_stage23_onset_hr,
    ROUND(scr_aki23_hr, 3) AS scr_aki23_onset_hr,
    crrt_7d_flag,
    crrt_hosp_flag,
    crrt_onset_hr,
    death_in_hosp,
    CASE WHEN death_in_hosp = 1 AND in_hosp_death_hr_from_icu <= 672.0 THEN 1 ELSE 0 END AS death_in_hosp_28d,
    CASE WHEN death_hr_from_icu IS NOT NULL AND death_hr_from_icu <= 672.0 THEN 1 ELSE 0 END AS death_28d,
    CASE WHEN death_hr_from_icu IS NOT NULL AND death_hr_from_icu <= 2160.0 THEN 1 ELSE 0 END AS death_90d,
    CASE
        WHEN baseline_scr_mg_dl IS NOT NULL AND baseline_scr_mg_dl > 0.0
         AND last_hosp_scr_28d_mg_dl IS NOT NULL
         AND last_hosp_scr_28d_mg_dl >= 2.0 * baseline_scr_mg_dl
        THEN 1 ELSE 0
    END AS last_scr_ge_2x_baseline_flag,
    CASE
        WHEN (death_in_hosp = 1 AND in_hosp_death_hr_from_icu <= 672.0)
          OR crrt_hosp_flag = 1
          OR (
              baseline_scr_mg_dl IS NOT NULL AND baseline_scr_mg_dl > 0.0
              AND last_hosp_scr_28d_mg_dl IS NOT NULL
              AND last_hosp_scr_28d_mg_dl >= 2.0 * baseline_scr_mg_dl
          )
        THEN 1 ELSE 0
    END AS make28_in_hosp,
    -- Time-to-MAKE-28 (Phase 8): earliest of 28d in-hospital death, hospital CRRT onset,
    -- or timestamp of the last in-hospital SCr (<=28d) that is >= 2x baseline; non-events
    -- are censored at min(hospital discharge, 672h). Event times capped at 672h.
    last_hosp_scr_28d_hr,
    CASE
        WHEN (death_in_hosp = 1 AND in_hosp_death_hr_from_icu <= 672.0) OR crrt_hosp_flag = 1 OR (baseline_scr_mg_dl IS NOT NULL AND baseline_scr_mg_dl > 0.0 AND last_hosp_scr_28d_mg_dl IS NOT NULL AND last_hosp_scr_28d_mg_dl >= 2.0 * baseline_scr_mg_dl) THEN 1 ELSE 0
    END AS make28_event_flag,
    ROUND(
        CASE
            WHEN (death_in_hosp = 1 AND in_hosp_death_hr_from_icu <= 672.0) OR crrt_hosp_flag = 1 OR (baseline_scr_mg_dl IS NOT NULL AND baseline_scr_mg_dl > 0.0 AND last_hosp_scr_28d_mg_dl IS NOT NULL AND last_hosp_scr_28d_mg_dl >= 2.0 * baseline_scr_mg_dl) THEN
                GREATEST(0.1, LEAST(
                    672.0,
                    CASE WHEN death_in_hosp = 1 AND in_hosp_death_hr_from_icu <= 672.0 THEN in_hosp_death_hr_from_icu ELSE 999999.0 END,
                    CASE WHEN crrt_hosp_flag = 1 AND crrt_onset_hr IS NOT NULL THEN crrt_onset_hr ELSE 999999.0 END,
                    CASE WHEN baseline_scr_mg_dl IS NOT NULL AND baseline_scr_mg_dl > 0.0 AND last_hosp_scr_28d_mg_dl IS NOT NULL AND last_hosp_scr_28d_mg_dl >= 2.0 * baseline_scr_mg_dl THEN COALESCE(last_hosp_scr_28d_hr, 672.0) ELSE 999999.0 END
                ))
            ELSE GREATEST(0.1, LEAST(672.0, hosp_disch_hr_from_icu))
        END,
        3
    ) AS time_to_make28_hr,
    in_hosp_death_hr_from_icu,
    hosp_disch_hr_from_icu,
    death_hr_from_icu,
    ROUND(
        CASE
            WHEN death_hr_from_icu IS NOT NULL THEN LEAST(90.0, death_hr_from_icu / 24.0)
            ELSE 90.0
        END,
        3
    ) AS followup_days,
    -- Fine-Gray competing risk for hospital CRRT
    CASE
        WHEN crrt_hosp_flag = 1 THEN 1
        WHEN death_in_hosp = 1 THEN 2
        ELSE 0
    END AS fg_crrt_status,
    ROUND(
        CASE
            WHEN crrt_hosp_flag = 1 THEN crrt_onset_hr
            WHEN death_in_hosp = 1 THEN COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu)
            ELSE hosp_disch_hr_from_icu
        END,
        3
    ) AS fg_crrt_time_hr,
    -- Fine-Gray competing risk for combined 7d KDIGO Stage 2-3
    CASE
        WHEN kdigo_aki_stage >= 2 THEN 1
        WHEN death_in_hosp = 1 AND COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu) <= 168.0 THEN 2
        ELSE 0
    END AS fg_aki23_status,
    ROUND(
        CASE
            WHEN kdigo_aki_stage >= 2 THEN raw_aki23_hr
            WHEN death_in_hosp = 1 AND COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu) <= 168.0
                THEN COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu)
            ELSE LEAST(168.0, hosp_disch_hr_from_icu)
        END,
        3
    ) AS fg_aki23_time_hr,
    -- Fine-Gray competing risk for pure-SCr 7d KDIGO Stage 2-3 (`aki_stage23_scr_only_7d`)
    CASE
        WHEN kdigo_scr_stage >= 2 THEN 1
        WHEN death_in_hosp = 1 AND COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu) <= 168.0 THEN 2
        ELSE 0
    END AS fg_aki23_scr_status,
    ROUND(
        CASE
            WHEN kdigo_scr_stage >= 2 THEN scr_aki23_hr
            WHEN death_in_hosp = 1 AND COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu) <= 168.0
                THEN COALESCE(in_hosp_death_hr_from_icu, hosp_disch_hr_from_icu)
            ELSE LEAST(168.0, hosp_disch_hr_from_icu)
        END,
        3
    ) AS fg_aki23_scr_time_hr
FROM merged;
