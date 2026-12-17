#!/usr/bin/env python3
"""v3_03_strict48_prep.py

Physical t <= 48.0 h zero-leakage feature extractor & perturbation invariance verifier
for Script 3 (`v3_03_strict48_unified_eval.R`).

Key zero-leakage guarantees:
  1. Physically truncates ALL raw clinical inputs at t <= 48.0 h (labs, urine output,
     intake/output, vitals, weight, vasoactives, loop diuretics, SOFA inputs) using
     the EXACT itemids, text filters, unit conversions, and clinical bounds of the
     main SQL pipeline.
  2. Rebuilds weight strictly from <= 48 h available sources ONLY:
     - MIMIC-IV: chartevents (226512, 224639) <= 48h -> inputevents.patientweight <= 48h -> gender default
     - eICU-CRD: admissionweight -> infusionDrug.patientweight (offset <= 2880 min) -> gender default
       (NEVER uses dischargeweight or post-48h infusion weights!)
  3. Rebuilds strict <= 48 h KDIGO independently from <= 48 h SCr, <= 48 h UO (with strict-48h
     weight and zero cross-48h back-allocation), and <= 48 h definite acute KRT, allowing
     bidirectional reclassification vs original kdigo_stage_48h.
  4. Operates on ALL clinically eligible `cohort_wide` stays (does NOT condition 48h
     eligibility on having a 72h trajectory assignment!).
  5. Extracts strictly pre-admission / <= 48 h diagnosis comparators in eICU (apacheadmissiondx,
     admissionDx, pastHistory <= 48h, diagnosis <= 48h) alongside ICD-free primary features.
  6. Runs an automated perturbation invariance unit test: mutates ALL t > 48 h records,
     dischargeweight, and crossing-48h infusion endtimes/amounts, rebuilds all 48h features,
     and asserts max(abs(diff)) == 0.0 across every feature!

Writes only to a caller-supplied 0700 temp directory destroyed on exit.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pandas as pd
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

SMALL_CELL = 10


def log(msg: str) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] [v3_03-Prep] {msg}", flush=True)


def mask_n(n: int) -> int | str:
    n_i = int(n)
    return f"<{SMALL_CELL}" if 0 < n_i < SMALL_CELL else n_i


def resolve_dirs(mode: str, env_file: Path | None) -> tuple[Path, Path]:
    ef = env_file or (REPO_ROOT / (".env.mock" if mode == "mock" else ".env"))
    vals = dotenv_values(ef)
    m_raw, e_raw = vals.get("MIMIC_DIR"), vals.get("EICU_DIR")
    if not m_raw or not e_raw:
        raise ValueError(f"MIMIC_DIR / EICU_DIR missing in {ef}")
    m_dir = Path(m_raw) if Path(m_raw).is_absolute() else (REPO_ROOT / m_raw)
    e_dir = Path(e_raw) if Path(e_raw).is_absolute() else (REPO_ROOT / e_raw)
    if mode == "mock" and ("mimic-iv-3.1" in str(m_dir) or "eicu数据库" in str(e_dir)):
        raise RuntimeError("PRIVACY GUARD: mock mode refused real database directory.")
    return m_dir, e_dir


def _build_mimic_strict48_df(
    con: duckdb.DuckDBPyConnection,
    perturb_post48: bool = False,
) -> pd.DataFrame:
    """Rebuild ALL 0-48h features in MIMIC-IV from raw views strictly truncating at t <= 48.0h."""
    # Source view names: either raw `mimic_*` or perturbed `pm_*` where all t > 48h records are mutated
    if perturb_post48:
        con.execute("""
            CREATE OR REPLACE TEMP VIEW src_m_le AS
            SELECT
                le.subject_id, le.itemid, le.charttime,
                CASE WHEN date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(le.charttime AS TIMESTAMP)) / 60.0 > 48.0
                     THEN TRY_CAST(le.valuenum AS DOUBLE) + 9999.0
                     ELSE TRY_CAST(le.valuenum AS DOUBLE) END AS valuenum
            FROM mimic_hosp.labevents le
            JOIN m_base icu ON le.subject_id = icu.subject_id;

            CREATE OR REPLACE TEMP VIEW src_m_oe AS
            SELECT
                oe.stay_id, oe.itemid, oe.charttime,
                CASE WHEN date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(oe.charttime AS TIMESTAMP)) / 60.0 > 48.0
                     THEN TRY_CAST(oe.value AS DOUBLE) + 9999.0
                     ELSE TRY_CAST(oe.value AS DOUBLE) END AS value
            FROM mimic_icu.outputevents oe
            JOIN m_base icu ON oe.stay_id = icu.cohort_stay_id;

            CREATE OR REPLACE TEMP VIEW src_m_ce AS
            SELECT
                ce.stay_id, ce.itemid, ce.charttime,
                CASE WHEN date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(ce.charttime AS TIMESTAMP)) / 60.0 > 48.0
                     THEN TRY_CAST(ce.valuenum AS DOUBLE) + 9999.0
                     ELSE TRY_CAST(ce.valuenum AS DOUBLE) END AS valuenum
            FROM mimic_icu.chartevents ce
            JOIN m_base icu ON ce.stay_id = icu.cohort_stay_id;

            CREATE OR REPLACE TEMP VIEW src_m_ie AS
            SELECT
                ie.stay_id, ie.itemid, ie.starttime,
                CASE WHEN CAST(ie.endtime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN CAST(ie.endtime AS TIMESTAMP) + INTERVAL 200 HOUR
                     ELSE CAST(ie.endtime AS TIMESTAMP) END AS endtime,
                CASE WHEN CAST(ie.starttime AS TIMESTAMP) >= (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                       OR CAST(ie.endtime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN TRY_CAST(ie.amount AS DOUBLE) * 50.0 + 7777.0
                     ELSE TRY_CAST(ie.amount AS DOUBLE) END AS amount,
                ie.amountuom,
                CASE WHEN CAST(ie.starttime AS TIMESTAMP) >= (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                       OR CAST(ie.endtime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN TRY_CAST(ie.totalamount AS DOUBLE) * 50.0 + 7777.0
                     ELSE TRY_CAST(ie.totalamount AS DOUBLE) END AS totalamount,
                ie.totalamountuom,
                CASE WHEN CAST(ie.starttime AS TIMESTAMP) >= (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN TRY_CAST(ie.rate AS DOUBLE) + 9999.0
                     ELSE TRY_CAST(ie.rate AS DOUBLE) END AS rate,
                ie.rateuom,
                CASE WHEN CAST(ie.starttime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN 299.0
                     ELSE TRY_CAST(ie.patientweight AS DOUBLE) END AS patientweight
            FROM mimic_icu.inputevents ie
            JOIN m_base icu ON ie.stay_id = icu.cohort_stay_id;

            CREATE OR REPLACE TEMP VIEW src_m_rx AS
            SELECT
                rx.subject_id, rx.hadm_id, rx.starttime,
                CASE WHEN CAST(rx.stoptime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                     THEN CAST(rx.stoptime AS TIMESTAMP) + INTERVAL 200 HOUR
                     ELSE CAST(rx.stoptime AS TIMESTAMP) END AS stoptime,
                rx.drug, rx.route, rx.dose_val_rx, rx.dose_unit_rx, rx.doses_per_24_hrs
            FROM mimic_hosp.prescriptions rx
            JOIN m_base icu ON rx.subject_id = icu.subject_id AND rx.hadm_id = icu.hadm_id;

            CREATE OR REPLACE TEMP VIEW src_m_pe AS
            SELECT
                pe.stay_id, pe.itemid, pe.starttime
            FROM mimic_icu.procedureevents pe
            JOIN m_base icu ON pe.stay_id = icu.cohort_stay_id
            WHERE CAST(pe.starttime AS TIMESTAMP) <= (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
               OR (CAST(pe.starttime AS TIMESTAMP) > (CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR) AND 1=0);
        """)
    else:
        con.execute("""
            CREATE OR REPLACE TEMP VIEW src_m_le AS
            SELECT subject_id, itemid, charttime, TRY_CAST(valuenum AS DOUBLE) AS valuenum FROM mimic_hosp.labevents;
            CREATE OR REPLACE TEMP VIEW src_m_oe AS
            SELECT stay_id, itemid, charttime, TRY_CAST(value AS DOUBLE) AS value FROM mimic_icu.outputevents;
            CREATE OR REPLACE TEMP VIEW src_m_ce AS
            SELECT stay_id, itemid, charttime, TRY_CAST(valuenum AS DOUBLE) AS valuenum FROM mimic_icu.chartevents;
            CREATE OR REPLACE TEMP VIEW src_m_ie AS
            SELECT stay_id, itemid, starttime, CAST(endtime AS TIMESTAMP) AS endtime,
                   TRY_CAST(amount AS DOUBLE) AS amount, amountuom,
                   TRY_CAST(totalamount AS DOUBLE) AS totalamount, totalamountuom,
                   TRY_CAST(rate AS DOUBLE) AS rate, rateuom,
                   TRY_CAST(patientweight AS DOUBLE) AS patientweight
            FROM mimic_icu.inputevents;
            CREATE OR REPLACE TEMP VIEW src_m_rx AS
            SELECT subject_id, hadm_id, starttime, CAST(stoptime AS TIMESTAMP) AS stoptime,
                   drug, route, dose_val_rx, dose_unit_rx, doses_per_24_hrs
            FROM mimic_hosp.prescriptions;
            CREATE OR REPLACE TEMP VIEW src_m_pe AS
            SELECT stay_id, itemid, starttime FROM mimic_icu.procedureevents;
        """)

    return con.execute(
        """
        WITH wt_cands AS (
            SELECT
                b.cohort_stay_id,
                ce.valuenum AS wt_kg,
                1 AS prio,
                CAST(ce.charttime AS TIMESTAMP) AS obs_ts
            FROM src_m_ce ce
            JOIN m_base b ON ce.stay_id = b.cohort_stay_id
            WHERE CAST(ce.itemid AS INTEGER) IN (226512, 224639)
              AND ce.valuenum BETWEEN 25.0 AND 300.0
              AND CAST(ce.charttime AS TIMESTAMP) <= (b.intime + INTERVAL 48 HOUR)
            UNION ALL
            SELECT
                b.cohort_stay_id,
                ie.patientweight AS wt_kg,
                2 AS prio,
                CAST(ie.starttime AS TIMESTAMP) AS obs_ts
            FROM src_m_ie ie
            JOIN m_base b ON ie.stay_id = b.cohort_stay_id
            WHERE ie.patientweight BETWEEN 25.0 AND 300.0
              AND CAST(ie.starttime AS TIMESTAMP) <= (b.intime + INTERVAL 48 HOUR)
        ),
        wt_pick AS (
            SELECT cohort_stay_id, ROUND(wt_kg, 2) AS wt_obs
            FROM (
                SELECT cohort_stay_id, wt_kg,
                       ROW_NUMBER() OVER (PARTITION BY cohort_stay_id ORDER BY prio ASC, obs_ts ASC) AS rn
                FROM wt_cands
            ) WHERE rn = 1
        ),
        b_wt AS (
            SELECT
                b.*,
                COALESCE(w.wt_obs, CASE WHEN UPPER(b.gender) = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg_s48
            FROM m_base b
            LEFT JOIN wt_pick w ON b.cohort_stay_id = w.cohort_stay_id
        ),
        -- 1. Strict <= 48h SCr ([-7d, +48h]) -> baseline_scr, scr_first/last, sub-win & 4-win slopes, strict SCr KDIGO
        scr_48 AS (
            SELECT
                b.cohort_stay_id,
                ROUND(date_diff('minute', b.intime, CAST(le.charttime AS TIMESTAMP)) / 60.0, 4) AS hr_from_icu,
                CAST(le.charttime AS TIMESTAMP) AS chart_ts,
                le.valuenum AS scr_mg_dl
            FROM src_m_le le
            JOIN b_wt b ON le.subject_id = b.subject_id
            WHERE CAST(le.itemid AS INTEGER) = 50912
              AND le.valuenum BETWEEN 0.1 AND 25.0
              AND CAST(le.charttime AS TIMESTAMP) >= (b.intime - INTERVAL 7 DAY)
              AND CAST(le.charttime AS TIMESTAMP) <= (b.intime + INTERVAL 48 HOUR)
        ),
        base_scr AS (
            SELECT
                b.cohort_stay_id,
                COALESCE(
                    MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu <= 0.0),
                    MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 6.0),
                    ARG_MIN(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 24.0)
                ) AS baseline_scr_s48,
                ARG_MIN(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu >= 0.0 AND s.hr_from_icu <= 48.0) AS scr_first_s48,
                ARG_MAX(s.scr_mg_dl, s.chart_ts) FILTER (WHERE s.hr_from_icu >= 0.0 AND s.hr_from_icu <= 48.0) AS scr_last_s48
            FROM b_wt b
            LEFT JOIN scr_48 s ON b.cohort_stay_id = s.cohort_stay_id
            GROUP BY b.cohort_stay_id
        ),
        scr_kdigo_48 AS (
            WITH sw AS (
                SELECT
                    s.cohort_stay_id, s.hr_from_icu, s.scr_mg_dl, bs.baseline_scr_s48,
                    MIN(s.scr_mg_dl) OVER (
                        PARTITION BY s.cohort_stay_id ORDER BY s.hr_from_icu ASC
                        RANGE BETWEEN 48.0 PRECEDING AND CURRENT ROW
                    ) AS min_prev_48h
                FROM scr_48 s
                JOIN base_scr bs ON s.cohort_stay_id = bs.cohort_stay_id
            )
            SELECT
                cohort_stay_id,
                MAX(CASE
                    WHEN baseline_scr_s48 IS NULL THEN 0
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 3.0
                      OR (scr_mg_dl >= 4.0 AND ((scr_mg_dl - min_prev_48h) >= 0.3 OR (scr_mg_dl / baseline_scr_s48) >= 1.5)) THEN 3
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 2.0 THEN 2
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 1.5 OR (scr_mg_dl - min_prev_48h) >= 0.3 THEN 1
                    ELSE 0
                END) AS scr_stage_s48
            FROM sw
            WHERE hr_from_icu > 0.0 AND hr_from_icu <= 48.0
            GROUP BY cohort_stay_id
        ),
        -- 4-window SCr slope (strictly [0, 48h), 0..3) — both sub-window formula and 3-cohort harmonized 4-window formula
        scr_win4 AS (
            WITH sw AS (
                SELECT
                    cohort_stay_id,
                    LEAST(3, CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER)) AS w,
                    COUNT(*) AS n_scr,
                    AVG(scr_mg_dl) AS scr_mean,
                    ARG_MIN(scr_mg_dl, hr_from_icu) AS scr_f,
                    ARG_MAX(scr_mg_dl, hr_from_icu) AS scr_l,
                    MIN(hr_from_icu) AS tf,
                    MAX(hr_from_icu) AS tl
                FROM scr_48
                WHERE hr_from_icu >= 0.0 AND hr_from_icu < 48.0
                GROUP BY cohort_stay_id, LEAST(3, CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER))
            ),
            g AS (
                SELECT b.cohort_stay_id, bs.baseline_scr_s48, gs.w
                FROM b_wt b
                JOIN base_scr bs ON b.cohort_stay_id = bs.cohort_stay_id
                CROSS JOIN generate_series(0, 3) AS gs(w)
            ),
            j AS (
                SELECT
                    g.cohort_stay_id, g.w, g.baseline_scr_s48, s.n_scr, s.scr_mean, s.scr_f, s.scr_l, s.tf, s.tl,
                    COALESCE(LAST_VALUE(s.scr_l IGNORE NULLS) OVER (PARTITION BY g.cohort_stay_id ORDER BY g.w ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW), g.baseline_scr_s48) AS locf_l,
                    COALESCE(LAST_VALUE(s.scr_mean IGNORE NULLS) OVER (PARTITION BY g.cohort_stay_id ORDER BY g.w ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW), g.baseline_scr_s48) AS locf_m
                FROM g LEFT JOIN sw s ON g.cohort_stay_id = s.cohort_stay_id AND g.w = s.w
            ),
            lg AS (
                SELECT *,
                    COALESCE(LAG(locf_l) OVER (PARTITION BY cohort_stay_id ORDER BY w), baseline_scr_s48) AS prev_l,
                    COALESCE(LAG(locf_m) OVER (PARTITION BY cohort_stay_id ORDER BY w), baseline_scr_s48) AS prev_m
                FROM j
            )
            SELECT
                cohort_stay_id,
                AVG(CASE
                    WHEN n_scr >= 2 AND (tl - tf) >= 1.0 THEN (scr_l - scr_f) * 12.0 / (tl - tf)
                    WHEN n_scr >= 1 AND prev_l IS NOT NULL THEN scr_l - prev_l
                    ELSE NULL
                END) AS scr_slope_subwin_s48,
                AVG(CASE
                    WHEN n_scr >= 1 AND prev_m IS NOT NULL THEN scr_mean - prev_m
                    ELSE NULL
                END) AS scr_slope_win4_s48
            FROM lg
            GROUP BY cohort_stay_id
        ),
        -- 2. Strict <= 48h Urine Output & Rolling KDIGO (EXACT main SQL itemids & bounds 0..5000, strict <= 48h!)
        uo_strict AS (
            WITH uo_raw AS (
                SELECT
                    b.cohort_stay_id, b.weight_kg_s48,
                    GREATEST(0.01, ROUND(date_diff('minute', b.intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0, 3)) AS chart_hr,
                    SUM(CASE WHEN CAST(oe.itemid AS INTEGER) = 227488 THEN -1.0 * GREATEST(0.0, oe.value)
                             ELSE GREATEST(0.0, oe.value) END) AS uo_ml
                FROM src_m_oe oe
                JOIN b_wt b ON oe.stay_id = b.cohort_stay_id
                WHERE CAST(oe.itemid AS INTEGER) IN (
                    226559, 226560, 226561, 226584, 226563, 226564,
                    226565, 226567, 226557, 226558, 227488, 227489
                )
                  AND oe.value BETWEEN 0.0 AND 5000.0
                  AND CAST(oe.charttime AS TIMESTAMP) > b.intime
                  AND CAST(oe.charttime AS TIMESTAMP) <= (b.intime + INTERVAL 48 HOUR)
                GROUP BY b.cohort_stay_id, b.weight_kg_s48, b.intime, CAST(oe.charttime AS TIMESTAMP)
            ),
            sp AS (
                SELECT
                    cohort_stay_id, weight_kg_s48,
                    CAST(FLOOR(COALESCE(LAG(chart_hr) OVER (PARTITION BY cohort_stay_id ORDER BY chart_hr ASC),
                                        GREATEST(0.0, chart_hr - 6.0))) AS INTEGER) AS sh,
                    CAST(GREATEST(1, CEIL(chart_hr)) AS INTEGER) AS eh,
                    GREATEST(0.0, uo_ml) AS uo_ml
                FROM uo_raw
            ),
            iv AS (
                SELECT
                    cohort_stay_id, weight_kg_s48,
                    GREATEST(sh, eh - 12) AS sh, LEAST(48, eh) AS eh,
                    uo_ml / GREATEST(1.0, CAST(LEAST(48, eh) - GREATEST(sh, eh - 12) AS DOUBLE)) AS h_uo
                FROM sp WHERE LEAST(48, eh) > GREATEST(sh, eh - 12)
            ),
            bd AS (SELECT cohort_stay_id, MAX(weight_kg_s48) AS wt, MAX(eh) AS mh FROM iv GROUP BY cohort_stay_id),
            gr AS (SELECT bd.cohort_stay_id, bd.wt, gs.h FROM bd CROSS JOIN generate_series(1, 48) AS gs(h) WHERE gs.h <= bd.mh),
            hu AS (
                SELECT g.cohort_stay_id, g.wt, g.h, SUM(iv.h_uo) AS uo_h
                FROM gr g LEFT JOIN iv ON g.cohort_stay_id = iv.cohort_stay_id AND g.h > iv.sh AND g.h <= iv.eh
                GROUP BY g.cohort_stay_id, g.wt, g.h
            ),
            rl AS (
                SELECT cohort_stay_id, h, uo_h, wt,
                    CASE WHEN h >= 6 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) = 6
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) / wt END AS r6,
                    CASE WHEN h >= 12 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) = 12
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) / wt END AS r12,
                    CASE WHEN h >= 24 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) = 24
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) / wt END AS r24
                FROM hu
            )
            SELECT
                cohort_stay_id,
                SUM(uo_h) AS uo_48h_s48_ml,
                AVG(uo_h / wt) AS uo_rate_48h_s48,
                MAX(CASE
                    WHEN r6 IS NULL AND r12 IS NULL AND r24 IS NULL THEN NULL
                    WHEN (r24 IS NOT NULL AND r24 < 0.3) OR (r12 IS NOT NULL AND r12 < 0.05) THEN 3
                    WHEN r12 IS NOT NULL AND r12 < 0.5 THEN 2
                    WHEN r6 IS NOT NULL AND r6 < 0.5 THEN 1
                    ELSE 0
                END) AS uo_stage_s48
            FROM rl
            GROUP BY cohort_stay_id
        ),
        -- 3. Strict <= 48h Fluid Out, Fluid In, VIS, Furosemide (zero reliance on endtime > 48h!)
        fout_48 AS (
            SELECT
                b.cohort_stay_id,
                SUM(CASE WHEN CAST(oe.itemid AS INTEGER) = 227488 THEN -1.0 * GREATEST(0.0, oe.value)
                         ELSE GREATEST(0.0, oe.value) END) AS fluid_out_48h_ml
            FROM src_m_oe oe
            JOIN b_wt b ON oe.stay_id = b.cohort_stay_id
            WHERE oe.value BETWEEN 0.0 AND 10000.0
              AND CAST(oe.charttime AS TIMESTAMP) >= b.intime
              AND CAST(oe.charttime AS TIMESTAMP) < (b.intime + INTERVAL 48 HOUR)
            GROUP BY b.cohort_stay_id
        ),
        ie_48 AS (
            WITH raw_ie AS (
                SELECT
                    b.cohort_stay_id, b.weight_kg_s48, CAST(ie.itemid AS INTEGER) AS itemid,
                    GREATEST(0.0, date_diff('minute', b.intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0) AS st_hr,
                    -- Zero-leakage: only inspect endtime if endtime <= 48h!
                    CASE WHEN ie.endtime IS NOT NULL AND ie.endtime <= (b.intime + INTERVAL 48 HOUR) THEN 1 ELSE 0 END AS ended_by_48,
                    CASE WHEN ie.endtime IS NOT NULL AND ie.endtime <= (b.intime + INTERVAL 48 HOUR)
                         THEN GREATEST(date_diff('minute', b.intime, CAST(ie.starttime AS TIMESTAMP)) / 60.0 + (1.0/60.0),
                                       date_diff('minute', b.intime, ie.endtime) / 60.0)
                         ELSE 48.0 END AS et_hr_48,
                    CASE WHEN ie.endtime IS NOT NULL AND ie.endtime <= (b.intime + INTERVAL 48 HOUR)
                         THEN GREATEST(1.0/60.0, date_diff('minute', CAST(ie.starttime AS TIMESTAMP), ie.endtime) / 60.0)
                         ELSE NULL END AS dur_closed,
                    ie.amount, LOWER(TRIM(COALESCE(ie.amountuom, ''))) AS amountuom,
                    ie.totalamount, LOWER(TRIM(COALESCE(ie.totalamountuom, ''))) AS totalamountuom,
                    ie.rate, LOWER(TRIM(COALESCE(ie.rateuom, ''))) AS rateuom
                FROM src_m_ie ie
                JOIN b_wt b ON ie.stay_id = b.cohort_stay_id
                WHERE CAST(ie.starttime AS TIMESTAMP) < (b.intime + INTERVAL 48 HOUR)
                  AND (ie.endtime IS NULL OR ie.endtime > b.intime)
            ),
            calc_ie AS (
                SELECT *,
                    GREATEST(0.0, et_hr_48 - st_hr) AS ov_hr,
                    CASE
                        WHEN ended_by_48 = 1 AND amountuom = 'ml' AND amount IS NOT NULL THEN amount * (GREATEST(0.0, et_hr_48 - st_hr) / dur_closed)
                        WHEN ended_by_48 = 1 AND totalamountuom = 'ml' AND totalamount IS NOT NULL THEN totalamount * (GREATEST(0.0, et_hr_48 - st_hr) / dur_closed)
                        WHEN ended_by_48 = 0 AND rate IS NOT NULL AND rate >= 0.0 AND rateuom LIKE '%ml/hr%' THEN rate * GREATEST(0.0, 48.0 - st_hr)
                        ELSE NULL
                    END AS fl_in_part,
                    CASE
                        WHEN ended_by_48 = 1 AND itemid IN (221794, 228340) AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * (GREATEST(0.0, et_hr_48 - st_hr) / dur_closed) * 1.0
                        WHEN ended_by_48 = 1 AND itemid = 229639 AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * (GREATEST(0.0, et_hr_48 - st_hr) / dur_closed) * 2.0
                        WHEN ended_by_48 = 1 AND itemid = 221342 AND amountuom = 'mg' THEN COALESCE(amount, 0.0) * (GREATEST(0.0, et_hr_48 - st_hr) / dur_closed) * 40.0
                        WHEN ended_by_48 = 0 AND itemid IN (221794, 228340) AND rateuom LIKE '%mg/hr%' AND rate IS NOT NULL THEN GREATEST(0.0, rate) * GREATEST(0.0, 48.0 - st_hr)
                        ELSE 0.0
                    END AS iv_furo_part,
                    CASE
                        WHEN rate IS NULL OR rate < 0.0 THEN NULL
                        WHEN itemid IN (221906, 221289, 221662, 221653, 221986, 221749, 229630, 229632) THEN
                            CASE
                                WHEN rateuom LIKE '%mcg/kg/min%' OR rateuom LIKE '%ug/kg/min%' THEN rate
                                WHEN rateuom LIKE '%mcg/min%' OR rateuom LIKE '%ug/min%' THEN rate / weight_kg_s48
                                WHEN rateuom LIKE '%mcg/kg/hr%' OR rateuom LIKE '%ug/kg/hr%' THEN rate / 60.0
                                WHEN rateuom LIKE '%mcg/hr%' OR rateuom LIKE '%ug/hr%' THEN rate / (60.0 * weight_kg_s48)
                                WHEN rateuom LIKE '%mg/hr%' THEN (rate * 1000.0) / (60.0 * weight_kg_s48)
                                WHEN rateuom LIKE '%mg/min%' THEN (rate * 1000.0) / weight_kg_s48
                                ELSE NULL
                            END
                        WHEN itemid = 222315 THEN
                            CASE
                                WHEN rateuom LIKE '%units/kg/min%' OR rateuom LIKE '%u/kg/min%' THEN rate
                                WHEN rateuom LIKE '%units/min%' OR rateuom LIKE '%u/min%' THEN rate / weight_kg_s48
                                WHEN rateuom LIKE '%milliunits/min%' THEN (rate / 1000.0) / weight_kg_s48
                                WHEN rateuom LIKE '%units/hr%' OR rateuom LIKE '%u/hr%' THEN rate / (60.0 * weight_kg_s48)
                                ELSE NULL
                            END
                        ELSE NULL
                    END AS std_rate
                FROM raw_ie
            )
            SELECT
                cohort_stay_id,
                SUM(fl_in_part) AS fluid_in_48h_ml,
                SUM(iv_furo_part) AS iv_furo_48h_mg,
                (100.0 * COALESCE(MAX(CASE WHEN itemid = 221906 AND std_rate <= 5.0 THEN LEAST(std_rate, 3.0) END), 0.0)
               + 100.0 * COALESCE(MAX(CASE WHEN itemid = 221289 AND std_rate <= 5.0 THEN LEAST(std_rate, 3.0) END), 0.0)
               +   1.0 * COALESCE(MAX(CASE WHEN itemid = 221662 AND std_rate <= 60.0 THEN LEAST(std_rate, 50.0) END), 0.0)
               +   1.0 * COALESCE(MAX(CASE WHEN itemid = 221653 AND std_rate <= 50.0 THEN LEAST(std_rate, 40.0) END), 0.0)
               +  10.0 * COALESCE(MAX(CASE WHEN itemid = 221986 AND std_rate <= 2.5 THEN LEAST(std_rate, 1.5) END), 0.0)
               +  10.0 * COALESCE(MAX(CASE WHEN itemid IN (221749, 229630, 229632) AND std_rate <= 15.0 THEN LEAST(std_rate, 10.0) END), 0.0)
               + 10000.0 * COALESCE(MAX(CASE WHEN itemid = 222315 AND std_rate <= 0.005 THEN LEAST(std_rate, 0.002) END), 0.0)) AS vis_max_s48
            FROM calc_ie
            GROUP BY cohort_stay_id
        ),
        po_furo_48 AS (
            SELECT
                b.cohort_stay_id,
                SUM(
                    COALESCE(TRY_CAST(REGEXP_EXTRACT(CAST(rx.dose_val_rx AS VARCHAR), '([0-9]+(\\.[0-9]+)?)', 1) AS DOUBLE), 0.0)
                    * CASE
                        WHEN LOWER(rx.drug) LIKE '%torsemide%' THEN 2.0
                        WHEN LOWER(rx.drug) LIKE '%bumetanide%' THEN 40.0
                        WHEN LOWER(rx.drug) LIKE '%ethacrynic%' THEN 0.8
                        WHEN LOWER(rx.drug) LIKE '%furosemide%' OR LOWER(rx.drug) LIKE '%lasix%' THEN 0.5
                        ELSE 0.0
                      END
                    * (COALESCE(NULLIF(TRY_CAST(rx.doses_per_24_hrs AS DOUBLE), 0.0), 1.0) / 24.0)
                    * GREATEST(0.0,
                        LEAST(48.0, date_diff('minute', b.intime, COALESCE(rx.stoptime, CAST(rx.starttime AS TIMESTAMP) + INTERVAL 12 HOUR)) / 60.0)
                        - GREATEST(0.0, date_diff('minute', b.intime, CAST(rx.starttime AS TIMESTAMP)) / 60.0)
                      )
                ) AS po_furo_48h_mg
            FROM src_m_rx rx
            JOIN b_wt b ON rx.subject_id = b.subject_id AND rx.hadm_id = b.hadm_id
            WHERE (LOWER(COALESCE(rx.route, '')) LIKE '%po%' OR LOWER(COALESCE(rx.route, '')) LIKE '%oral%' OR LOWER(COALESCE(rx.route, '')) LIKE '%ng%')
              AND LOWER(COALESCE(rx.dose_unit_rx, 'mg')) = 'mg'
              AND (LOWER(rx.drug) LIKE '%furosemide%' OR LOWER(rx.drug) LIKE '%lasix%' OR LOWER(rx.drug) LIKE '%torsemide%' OR LOWER(rx.drug) LIKE '%bumetanide%' OR LOWER(rx.drug) LIKE '%ethacrynic%')
              AND CAST(rx.starttime AS TIMESTAMP) < (b.intime + INTERVAL 48 HOUR)
              AND COALESCE(rx.stoptime, CAST(rx.starttime AS TIMESTAMP) + INTERVAL 12 HOUR) > b.intime
            GROUP BY b.cohort_stay_id
        ),
        -- 4. Strict <= 48h MAP & Lactate & Non-renal SOFA proxy
        map_48 AS (
            SELECT
                b.cohort_stay_id,
                COALESCE(
                    AVG(ce.valuenum) FILTER (WHERE CAST(ce.itemid AS INTEGER) = 220052 AND ce.valuenum BETWEEN 25.0 AND 180.0),
                    AVG(ce.valuenum) FILTER (WHERE CAST(ce.itemid AS INTEGER) = 220181 AND ce.valuenum BETWEEN 25.0 AND 180.0)
                ) AS map_mean_s48
            FROM src_m_ce ce
            JOIN b_wt b ON ce.stay_id = b.cohort_stay_id
            WHERE CAST(ce.itemid AS INTEGER) IN (220052, 220181)
              AND CAST(ce.charttime AS TIMESTAMP) >= b.intime
              AND CAST(ce.charttime AS TIMESTAMP) < (b.intime + INTERVAL 48 HOUR)
            GROUP BY b.cohort_stay_id
        ),
        lac_48 AS (
            SELECT
                b.cohort_stay_id,
                ARG_MIN(le.valuenum, CAST(le.charttime AS TIMESTAMP)) AS lac_s48
            FROM src_m_le le
            JOIN b_wt b ON le.subject_id = b.subject_id
            WHERE CAST(le.itemid AS INTEGER) = 50813
              AND le.valuenum BETWEEN 0.1 AND 30.0
              AND CAST(le.charttime AS TIMESTAMP) >= (b.intime - INTERVAL 24 HOUR)
              AND CAST(le.charttime AS TIMESTAMP) <= (b.intime + INTERVAL 24 HOUR)
            GROUP BY b.cohort_stay_id
        ),
        krt_le48 AS (
            SELECT
                b.cohort_stay_id,
                1 AS has_krt_le48
            FROM src_m_pe pe
            JOIN b_wt b ON pe.stay_id = b.cohort_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN (225802, 225803, 225809, 225441, 225805)
              AND CAST(pe.starttime AS TIMESTAMP) > b.intime
              AND CAST(pe.starttime AS TIMESTAMP) <= (b.intime + INTERVAL 48 HOUR)
            GROUP BY b.cohort_stay_id
        )
        SELECT
            b.cohort_stay_id,
            ROUND(b.weight_kg_s48, 6) AS weight_kg_s48,
            ROUND(bs.baseline_scr_s48, 6) AS baseline_scr_s48,
            ROUND(bs.scr_first_s48, 6) AS scr_first_s48,
            ROUND(bs.scr_last_s48, 6) AS scr_last_s48,
            ROUND(sw.scr_slope_subwin_s48, 6) AS scr_slope_subwin_s48,
            ROUND(sw.scr_slope_win4_s48, 6) AS scr_slope_win4_s48,
            ROUND(uo.uo_48h_s48_ml, 6) AS uo_48h_s48_ml,
            ROUND(uo.uo_rate_48h_s48, 6) AS uo_rate_48h_s48,
            ROUND(CASE WHEN ie.fluid_in_48h_ml IS NOT NULL AND fo.fluid_out_48h_ml IS NOT NULL
                 THEN ie.fluid_in_48h_ml - fo.fluid_out_48h_ml ELSE NULL END, 6) AS net_fb_48h_s48_ml,
            ROUND(mp.map_mean_s48, 6) AS map_mean_s48,
            ROUND(COALESCE(ie.vis_max_s48, 0.0), 6) AS vis_max_s48,
            ROUND(COALESCE(ie.iv_furo_48h_mg, 0.0) + COALESCE(pf.po_furo_48h_mg, 0.0), 6) AS furo_sum_s48,
            ROUND(lc.lac_s48, 6) AS lac_s48,
            COALESCE(sk.scr_stage_s48, 0) AS scr_stage_s48,
            uo.uo_stage_s48,
            GREATEST(
                COALESCE(sk.scr_stage_s48, 0),
                COALESCE(uo.uo_stage_s48, 0),
                CASE WHEN COALESCE(k48.has_krt_le48, 0) = 1 THEN 3 ELSE 0 END
            ) AS kdigo_stage_48h_strict
        FROM b_wt b
        LEFT JOIN base_scr bs ON b.cohort_stay_id = bs.cohort_stay_id
        LEFT JOIN scr_kdigo_48 sk ON b.cohort_stay_id = sk.cohort_stay_id
        LEFT JOIN scr_win4 sw ON b.cohort_stay_id = sw.cohort_stay_id
        LEFT JOIN uo_strict uo ON b.cohort_stay_id = uo.cohort_stay_id
        LEFT JOIN fout_48 fo ON b.cohort_stay_id = fo.cohort_stay_id
        LEFT JOIN ie_48 ie ON b.cohort_stay_id = ie.cohort_stay_id
        LEFT JOIN po_furo_48 pf ON b.cohort_stay_id = pf.cohort_stay_id
        LEFT JOIN map_48 mp ON b.cohort_stay_id = mp.cohort_stay_id
        LEFT JOIN lac_48 lc ON b.cohort_stay_id = lc.cohort_stay_id
        LEFT JOIN krt_le48 k48 ON b.cohort_stay_id = k48.cohort_stay_id
        ORDER BY b.cohort_stay_id
        """
    ).df()


def _build_eicu_strict48_df(
    con: duckdb.DuckDBPyConnection,
    perturb_post48: bool = False,
) -> pd.DataFrame:
    """Rebuild ALL 0-48h features in eICU-CRD strictly truncating at offset <= 2880 min (48.0h),
    strictly banning dischargeweight and post-48h infusion weights."""
    if perturb_post48:
        con.execute("""
            CREATE OR REPLACE TEMP VIEW src_e_pat AS
            SELECT
                patientunitstayid, gender, hospitalid, apacheadmissiondx,
                TRY_CAST(admissionweight AS DOUBLE) AS admissionweight,
                999.0 AS dischargeweight
            FROM eicu.patient;

            CREATE OR REPLACE TEMP VIEW src_e_lab AS
            SELECT
                patientunitstayid, labname, TRY_CAST(labresultoffset AS DOUBLE) AS labresultoffset,
                CASE WHEN TRY_CAST(labresultoffset AS DOUBLE) > 2880.0
                     THEN TRY_CAST(labresult AS DOUBLE) + 9999.0
                     ELSE TRY_CAST(labresult AS DOUBLE) END AS labresult
            FROM eicu.lab;

            CREATE OR REPLACE TEMP VIEW src_e_io AS
            SELECT
                patientunitstayid, TRY_CAST(intakeoutputoffset AS DOUBLE) AS intakeoutputoffset,
                cellpath, celllabel,
                CASE WHEN TRY_CAST(intakeoutputoffset AS DOUBLE) > 2880.0
                     THEN TRY_CAST(intaketotal AS DOUBLE) + 9999.0 ELSE TRY_CAST(intaketotal AS DOUBLE) END AS intaketotal,
                CASE WHEN TRY_CAST(intakeoutputoffset AS DOUBLE) > 2880.0
                     THEN TRY_CAST(outputtotal AS DOUBLE) + 9999.0 ELSE TRY_CAST(outputtotal AS DOUBLE) END AS outputtotal,
                CASE WHEN TRY_CAST(intakeoutputoffset AS DOUBLE) > 2880.0
                     THEN TRY_CAST(cellvaluenumeric AS DOUBLE) + 9999.0 ELSE TRY_CAST(cellvaluenumeric AS DOUBLE) END AS cellvaluenumeric
            FROM eicu.intakeOutput;

            CREATE OR REPLACE TEMP VIEW src_e_inf AS
            SELECT
                patientunitstayid, TRY_CAST(infusionoffset AS DOUBLE) AS infusionoffset, drugname,
                CASE WHEN TRY_CAST(infusionoffset AS DOUBLE) > 2880.0 THEN '9999' ELSE CAST(drugrate AS VARCHAR) END AS drugrate,
                CASE WHEN TRY_CAST(infusionoffset AS DOUBLE) > 2880.0 THEN 9999.0 ELSE TRY_CAST(drugamount AS DOUBLE) END AS drugamount,
                CASE WHEN TRY_CAST(infusionoffset AS DOUBLE) > 2880.0 THEN 9999.0 ELSE TRY_CAST(volumeoffluid AS DOUBLE) END AS volumeoffluid,
                CASE WHEN TRY_CAST(infusionoffset AS DOUBLE) > 2880.0 THEN 299.0 ELSE TRY_CAST(patientweight AS DOUBLE) END AS patientweight
            FROM eicu.infusionDrug;

            CREATE OR REPLACE TEMP VIEW src_e_med AS
            SELECT
                patientunitstayid, TRY_CAST(drugstartoffset AS DOUBLE) AS drugstartoffset,
                drugname, routeadmin, drugordercancelled,
                CASE WHEN TRY_CAST(drugstartoffset AS DOUBLE) >= 2880.0 THEN '9999 mg' ELSE CAST(dosage AS VARCHAR) END AS dosage
            FROM eicu.medication;

            CREATE OR REPLACE TEMP VIEW src_e_vp AS
            SELECT
                patientunitstayid, TRY_CAST(observationoffset AS DOUBLE) AS observationoffset,
                CASE WHEN TRY_CAST(observationoffset AS DOUBLE) >= 2880.0 THEN 999.0 ELSE TRY_CAST(systemicmean AS DOUBLE) END AS systemicmean
            FROM eicu.vitalPeriodic;

            CREATE OR REPLACE TEMP VIEW src_e_vap AS
            SELECT
                patientunitstayid, TRY_CAST(observationoffset AS DOUBLE) AS observationoffset,
                CASE WHEN TRY_CAST(observationoffset AS DOUBLE) >= 2880.0 THEN 999.0 ELSE TRY_CAST(noninvasivemean AS DOUBLE) END AS noninvasivemean
            FROM eicu.vitalAperiodic;

            CREATE OR REPLACE TEMP VIEW src_e_tx AS
            SELECT patientunitstayid, TRY_CAST(treatmentoffset AS DOUBLE) AS treatmentoffset, treatmentstring
            FROM eicu.treatment
            WHERE TRY_CAST(treatmentoffset AS DOUBLE) <= 2880.0;

            CREATE OR REPLACE TEMP VIEW src_e_dx AS
            SELECT patientunitstayid, TRY_CAST(diagnosisoffset AS DOUBLE) AS diagnosisoffset,
                   CASE WHEN TRY_CAST(diagnosisoffset AS DOUBLE) > 2880.0 THEN 'CORRUPTED_POST48' ELSE diagnosisstring END AS diagnosisstring
            FROM eicu.diagnosis;

            CREATE OR REPLACE TEMP VIEW src_e_phx AS
            SELECT patientunitstayid, TRY_CAST(pasthistoryoffset AS DOUBLE) AS pasthistoryoffset,
                   CASE WHEN TRY_CAST(pasthistoryoffset AS DOUBLE) > 2880.0 THEN 'CORRUPTED_POST48' ELSE pasthistorypath END AS pasthistorypath
            FROM eicu.pastHistory;
        """)
    else:
        con.execute("""
            CREATE OR REPLACE TEMP VIEW src_e_pat AS
            SELECT patientunitstayid, gender, hospitalid, apacheadmissiondx,
                   TRY_CAST(admissionweight AS DOUBLE) AS admissionweight,
                   TRY_CAST(dischargeweight AS DOUBLE) AS dischargeweight
            FROM eicu.patient;
            CREATE OR REPLACE TEMP VIEW src_e_lab AS
            SELECT patientunitstayid, labname, TRY_CAST(labresultoffset AS DOUBLE) AS labresultoffset,
                   TRY_CAST(labresult AS DOUBLE) AS labresult FROM eicu.lab;
            CREATE OR REPLACE TEMP VIEW src_e_io AS
            SELECT patientunitstayid, TRY_CAST(intakeoutputoffset AS DOUBLE) AS intakeoutputoffset,
                   cellpath, celllabel,
                   TRY_CAST(intaketotal AS DOUBLE) AS intaketotal,
                   TRY_CAST(outputtotal AS DOUBLE) AS outputtotal,
                   TRY_CAST(cellvaluenumeric AS DOUBLE) AS cellvaluenumeric FROM eicu.intakeOutput;
            CREATE OR REPLACE TEMP VIEW src_e_inf AS
            SELECT patientunitstayid, TRY_CAST(infusionoffset AS DOUBLE) AS infusionoffset, drugname,
                   CAST(drugrate AS VARCHAR) AS drugrate,
                   TRY_CAST(drugamount AS DOUBLE) AS drugamount,
                   TRY_CAST(volumeoffluid AS DOUBLE) AS volumeoffluid,
                   TRY_CAST(patientweight AS DOUBLE) AS patientweight FROM eicu.infusionDrug;
            CREATE OR REPLACE TEMP VIEW src_e_med AS
            SELECT patientunitstayid, TRY_CAST(drugstartoffset AS DOUBLE) AS drugstartoffset,
                   drugname, routeadmin, drugordercancelled, CAST(dosage AS VARCHAR) AS dosage FROM eicu.medication;
            CREATE OR REPLACE TEMP VIEW src_e_vp AS
            SELECT patientunitstayid, TRY_CAST(observationoffset AS DOUBLE) AS observationoffset,
                   TRY_CAST(systemicmean AS DOUBLE) AS systemicmean FROM eicu.vitalPeriodic;
            CREATE OR REPLACE TEMP VIEW src_e_vap AS
            SELECT patientunitstayid, TRY_CAST(observationoffset AS DOUBLE) AS observationoffset,
                   TRY_CAST(noninvasivemean AS DOUBLE) AS noninvasivemean FROM eicu.vitalAperiodic;
            CREATE OR REPLACE TEMP VIEW src_e_tx AS
            SELECT patientunitstayid, TRY_CAST(treatmentoffset AS DOUBLE) AS treatmentoffset, treatmentstring FROM eicu.treatment;
            CREATE OR REPLACE TEMP VIEW src_e_dx AS
            SELECT patientunitstayid, TRY_CAST(diagnosisoffset AS DOUBLE) AS diagnosisoffset, diagnosisstring FROM eicu.diagnosis;
            CREATE OR REPLACE TEMP VIEW src_e_phx AS
            SELECT patientunitstayid, TRY_CAST(pasthistoryoffset AS DOUBLE) AS pasthistoryoffset, pasthistorypath FROM eicu.pastHistory;
        """)

    return con.execute(
        """
        WITH inf_wt48 AS (
            SELECT
                inf.patientunitstayid AS cohort_stay_id,
                ROUND(AVG(inf.patientweight), 2) AS inf_wt_le48
            FROM src_e_inf inf
            JOIN e_base b ON inf.patientunitstayid = b.cohort_stay_id
            WHERE inf.patientweight BETWEEN 25.0 AND 300.0
              AND inf.infusionoffset <= 2880.0
            GROUP BY inf.patientunitstayid
        ),
        b_wt AS (
            SELECT
                b.*,
                p.apacheadmissiondx,
                -- STRICT <= 48h weight ONLY: admissionweight -> infusionDrug <=48h -> gender median (NO dischargeweight!)
                COALESCE(
                    CASE WHEN p.admissionweight BETWEEN 25.0 AND 300.0 THEN ROUND(p.admissionweight, 2) END,
                    iw.inf_wt_le48,
                    CASE WHEN UPPER(b.gender) = 'M' THEN 78.0 ELSE 66.0 END
                ) AS weight_kg_s48,
                CASE WHEN p.admissionweight BETWEEN 25.0 AND 300.0 THEN 'admissionweight'
                     WHEN iw.inf_wt_le48 IS NOT NULL THEN 'infusion_le48h'
                     ELSE 'gender_default' END AS weight_source_s48
            FROM e_base b
            LEFT JOIN src_e_pat p ON b.cohort_stay_id = p.patientunitstayid
            LEFT JOIN inf_wt48 iw ON b.cohort_stay_id = iw.cohort_stay_id
        ),
        -- Strictly pre-admission / <=48h shock & CKD comparator (zero post-48h diagnosis leakage)
        admdx_48 AS (
            SELECT patientunitstayid AS cohort_stay_id,
                   MAX(CASE WHEN LOWER(COALESCE(admitdxpath, '') || ' ' || COALESCE(admitdxname, '')) LIKE '%cardiogenic shock%' THEN 1 ELSE 0 END) AS adm_shock
            FROM eicu.admissionDx GROUP BY patientunitstayid
        ),
        dx_le48 AS (
            SELECT dx.patientunitstayid AS cohort_stay_id,
                   MAX(CASE WHEN LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%cardiogenic shock%' THEN 1 ELSE 0 END) AS dx_shock48,
                   MAX(CASE WHEN LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%chronic kidney%' OR LOWER(COALESCE(dx.diagnosisstring, '')) LIKE '%chronic renal%' THEN 1 ELSE 0 END) AS dx_ckd48
            FROM src_e_dx dx
            JOIN e_base b ON dx.patientunitstayid = b.cohort_stay_id
            WHERE dx.diagnosisoffset <= 2880.0
            GROUP BY dx.patientunitstayid
        ),
        phx_le48 AS (
            SELECT ph.patientunitstayid AS cohort_stay_id,
                   MAX(CASE WHEN LOWER(COALESCE(ph.pasthistorypath, '')) LIKE '%renal insufficiency%' OR LOWER(COALESCE(ph.pasthistorypath, '')) LIKE '%chronic kidney%' THEN 1 ELSE 0 END) AS phx_ckd48
            FROM src_e_phx ph
            JOIN e_base b ON ph.patientunitstayid = b.cohort_stay_id
            WHERE ph.pasthistoryoffset <= 2880.0
            GROUP BY ph.patientunitstayid
        ),
        -- 1. Strict <= 48h SCr
        scr_48 AS (
            SELECT
                b.cohort_stay_id,
                ROUND(l.labresultoffset / 60.0, 4) AS hr_from_icu,
                l.labresultoffset AS off_min,
                l.labresult AS scr_mg_dl
            FROM src_e_lab l
            JOIN b_wt b ON l.patientunitstayid = b.cohort_stay_id
            WHERE LOWER(TRIM(COALESCE(l.labname, ''))) = 'creatinine'
              AND l.labresult BETWEEN 0.1 AND 25.0
              AND l.labresultoffset >= -10080.0
              AND l.labresultoffset <= 2880.0
        ),
        base_scr AS (
            SELECT
                b.cohort_stay_id,
                COALESCE(
                    MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu <= 0.0),
                    MIN(s.scr_mg_dl) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 6.0),
                    ARG_MIN(s.scr_mg_dl, s.off_min) FILTER (WHERE s.hr_from_icu > 0.0 AND s.hr_from_icu <= 24.0)
                ) AS baseline_scr_s48,
                ARG_MIN(s.scr_mg_dl, s.off_min) FILTER (WHERE s.hr_from_icu >= 0.0 AND s.hr_from_icu <= 48.0) AS scr_first_s48,
                ARG_MAX(s.scr_mg_dl, s.off_min) FILTER (WHERE s.hr_from_icu >= 0.0 AND s.hr_from_icu <= 48.0) AS scr_last_s48
            FROM b_wt b
            LEFT JOIN scr_48 s ON b.cohort_stay_id = s.cohort_stay_id
            GROUP BY b.cohort_stay_id
        ),
        scr_kdigo_48 AS (
            WITH sw AS (
                SELECT s.cohort_stay_id, s.hr_from_icu, s.scr_mg_dl, bs.baseline_scr_s48,
                       MIN(s.scr_mg_dl) OVER (PARTITION BY s.cohort_stay_id ORDER BY s.hr_from_icu ASC RANGE BETWEEN 48.0 PRECEDING AND CURRENT ROW) AS min_prev_48h
                FROM scr_48 s JOIN base_scr bs ON s.cohort_stay_id = bs.cohort_stay_id
            )
            SELECT
                cohort_stay_id,
                MAX(CASE
                    WHEN baseline_scr_s48 IS NULL THEN 0
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 3.0
                      OR (scr_mg_dl >= 4.0 AND ((scr_mg_dl - min_prev_48h) >= 0.3 OR (scr_mg_dl / baseline_scr_s48) >= 1.5)) THEN 3
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 2.0 THEN 2
                    WHEN (scr_mg_dl / baseline_scr_s48) >= 1.5 OR (scr_mg_dl - min_prev_48h) >= 0.3 THEN 1
                    ELSE 0
                END) AS scr_stage_s48
            FROM sw WHERE hr_from_icu > 0.0 AND hr_from_icu <= 48.0
            GROUP BY cohort_stay_id
        ),
        scr_win4 AS (
            WITH sw AS (
                SELECT cohort_stay_id, LEAST(3, CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER)) AS w,
                       COUNT(*) AS n_scr, AVG(scr_mg_dl) AS scr_mean,
                       ARG_MIN(scr_mg_dl, hr_from_icu) AS scr_f, ARG_MAX(scr_mg_dl, hr_from_icu) AS scr_l,
                       MIN(hr_from_icu) AS tf, MAX(hr_from_icu) AS tl
                FROM scr_48 WHERE hr_from_icu >= 0.0 AND hr_from_icu < 48.0
                GROUP BY cohort_stay_id, LEAST(3, CAST(FLOOR(hr_from_icu / 12.0) AS INTEGER))
            ),
            g AS (SELECT b.cohort_stay_id, bs.baseline_scr_s48, gs.w FROM b_wt b JOIN base_scr bs ON b.cohort_stay_id = bs.cohort_stay_id CROSS JOIN generate_series(0, 3) AS gs(w)),
            j AS (
                SELECT g.cohort_stay_id, g.w, g.baseline_scr_s48, s.n_scr, s.scr_mean, s.scr_f, s.scr_l, s.tf, s.tl,
                       COALESCE(LAST_VALUE(s.scr_l IGNORE NULLS) OVER (PARTITION BY g.cohort_stay_id ORDER BY g.w ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW), g.baseline_scr_s48) AS locf_l,
                       COALESCE(LAST_VALUE(s.scr_mean IGNORE NULLS) OVER (PARTITION BY g.cohort_stay_id ORDER BY g.w ROWS BETWEEN UNBOUNDED PRECEDING AND CURRENT ROW), g.baseline_scr_s48) AS locf_m
                FROM g LEFT JOIN sw s ON g.cohort_stay_id = s.cohort_stay_id AND g.w = s.w
            ),
            lg AS (
                SELECT *,
                       COALESCE(LAG(locf_l) OVER (PARTITION BY cohort_stay_id ORDER BY w), baseline_scr_s48) AS prev_l,
                       COALESCE(LAG(locf_m) OVER (PARTITION BY cohort_stay_id ORDER BY w), baseline_scr_s48) AS prev_m
                FROM j
            )
            SELECT cohort_stay_id,
                   AVG(CASE WHEN n_scr >= 2 AND (tl - tf) >= 1.0 THEN (scr_l - scr_f) * 12.0 / (tl - tf)
                            WHEN n_scr >= 1 AND prev_l IS NOT NULL THEN scr_l - prev_l ELSE NULL END) AS scr_slope_subwin_s48,
                   AVG(CASE WHEN n_scr >= 1 AND prev_m IS NOT NULL THEN scr_mean - prev_m ELSE NULL END) AS scr_slope_win4_s48
            FROM lg GROUP BY cohort_stay_id
        ),
        -- 2. Strict <= 48h UO & Rolling KDIGO (using weight_kg_s48, exact main SQL bounds 0..5000 & urine/foley match)
        uo_strict AS (
            WITH uo_raw AS (
                SELECT
                    b.cohort_stay_id, b.weight_kg_s48,
                    GREATEST(0.01, ROUND(io.intakeoutputoffset / 60.0, 3)) AS chart_hr,
                    SUM(GREATEST(0.0, io.cellvaluenumeric)) AS uo_ml
                FROM src_e_io io
                JOIN b_wt b ON io.patientunitstayid = b.cohort_stay_id
                WHERE (LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
                       OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
                       OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%')
                  AND io.cellvaluenumeric BETWEEN 0.0 AND 5000.0
                  AND io.intakeoutputoffset > 0.0 AND io.intakeoutputoffset <= 2880.0
                GROUP BY b.cohort_stay_id, b.weight_kg_s48, io.intakeoutputoffset
            ),
            sp AS (
                SELECT cohort_stay_id, weight_kg_s48,
                       CAST(FLOOR(COALESCE(LAG(chart_hr) OVER (PARTITION BY cohort_stay_id ORDER BY chart_hr ASC), GREATEST(0.0, chart_hr - 6.0))) AS INTEGER) AS sh,
                       CAST(GREATEST(1, CEIL(chart_hr)) AS INTEGER) AS eh, GREATEST(0.0, uo_ml) AS uo_ml
                FROM uo_raw
            ),
            iv AS (
                SELECT cohort_stay_id, weight_kg_s48, GREATEST(sh, eh - 12) AS sh, LEAST(48, eh) AS eh,
                       uo_ml / GREATEST(1.0, CAST(LEAST(48, eh) - GREATEST(sh, eh - 12) AS DOUBLE)) AS h_uo
                FROM sp WHERE LEAST(48, eh) > GREATEST(sh, eh - 12)
            ),
            bd AS (SELECT cohort_stay_id, MAX(weight_kg_s48) AS wt, MAX(eh) AS mh FROM iv GROUP BY cohort_stay_id),
            gr AS (SELECT bd.cohort_stay_id, bd.wt, gs.h FROM bd CROSS JOIN generate_series(1, 48) AS gs(h) WHERE gs.h <= bd.mh),
            hu AS (
                SELECT g.cohort_stay_id, g.wt, g.h, SUM(iv.h_uo) AS uo_h
                FROM gr g LEFT JOIN iv ON g.cohort_stay_id = iv.cohort_stay_id AND g.h > iv.sh AND g.h <= iv.eh
                GROUP BY g.cohort_stay_id, g.wt, g.h
            ),
            rl AS (
                SELECT cohort_stay_id, h, uo_h, wt,
                    CASE WHEN h >= 6 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) = 6
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) / wt END AS r6,
                    CASE WHEN h >= 12 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) = 12
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) / wt END AS r12,
                    CASE WHEN h >= 24 AND COUNT(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) = 24
                         THEN AVG(uo_h) OVER (PARTITION BY cohort_stay_id ORDER BY h ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) / wt END AS r24
                FROM hu
            )
            SELECT
                cohort_stay_id,
                SUM(uo_h) AS uo_48h_s48_ml,
                AVG(uo_h / wt) AS uo_rate_48h_s48,
                MAX(CASE
                    WHEN r6 IS NULL AND r12 IS NULL AND r24 IS NULL THEN NULL
                    WHEN (r24 IS NOT NULL AND r24 < 0.3) OR (r12 IS NOT NULL AND r12 < 0.05) THEN 3
                    WHEN r12 IS NOT NULL AND r12 < 0.5 THEN 2
                    WHEN r6 IS NOT NULL AND r6 < 0.5 THEN 1
                    ELSE 0
                END) AS uo_stage_s48
            FROM rl GROUP BY cohort_stay_id
        ),
        -- 3. Strict <= 48h Net Fluid Balance
        io_48 AS (
            WITH per_off AS (
                SELECT
                    b.cohort_stay_id, io.intakeoutputoffset,
                    MAX(GREATEST(0.0, io.intaketotal)) AS oi,
                    MAX(GREATEST(0.0, io.outputtotal)) AS oo,
                    SUM(GREATEST(0.0, io.cellvaluenumeric)) FILTER (WHERE LOWER(COALESCE(io.cellpath, '')) LIKE '%intake (ml)%' AND io.cellvaluenumeric IS NOT NULL) AS ci,
                    SUM(GREATEST(0.0, io.cellvaluenumeric)) FILTER (WHERE LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%' AND io.cellvaluenumeric IS NOT NULL) AS co
                FROM src_e_io io JOIN b_wt b ON io.patientunitstayid = b.cohort_stay_id
                WHERE io.intakeoutputoffset >= 0.0 AND io.intakeoutputoffset < 2880.0
                GROUP BY b.cohort_stay_id, io.intakeoutputoffset
            )
            SELECT cohort_stay_id,
                   SUM(COALESCE(NULLIF(oi, 0.0), ci, oi)) - SUM(COALESCE(NULLIF(oo, 0.0), co, oo)) AS net_fb_48h_s48_ml
            FROM per_off GROUP BY cohort_stay_id
        ),
        -- 4. Strict <= 48h VIS & Infused Diuretics (exact unit rules from 03_72h_timeseries.sql)
        inf_48 AS (
            WITH ip AS (
                SELECT
                    b.cohort_stay_id, LOWER(TRIM(COALESCE(inf.drugname, ''))) AS dname,
                    TRY_CAST(TRIM(inf.drugrate) AS DOUBLE) AS raw_rate,
                    inf.drugamount AS drug_amt, inf.volumeoffluid AS fluid_vol_ml,
                    COALESCE(CASE WHEN inf.patientweight BETWEEN 25.0 AND 300.0 THEN inf.patientweight END, b.weight_kg_s48) AS wt_kg
                FROM src_e_inf inf JOIN b_wt b ON inf.patientunitstayid = b.cohort_stay_id
                WHERE inf.infusionoffset >= 0.0 AND inf.infusionoffset < 2880.0
            ),
            ist AS (
                SELECT cohort_stay_id, dname,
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
                            CASE WHEN (dname LIKE '%norepinephrine%' OR dname LIKE '%levophed%' OR dname LIKE '%epinephrine%' OR dname LIKE '%phenylephrine%' OR dname LIKE '%neosynephrine%' OR dname LIKE '%milrinone%')
                                  AND (drug_amt / fluid_vol_ml) >= 1.0
                                 THEN ((drug_amt / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg)
                                 ELSE ((drug_amt * 1000.0 / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg) END
                        ELSE NULL
                    END AS r_mkm,
                    CASE
                        WHEN raw_rate IS NULL OR raw_rate < 0.0 THEN NULL
                        WHEN raw_rate = 0.0 THEN 0.0
                        WHEN dname LIKE '%vasopressin%' OR dname LIKE '%pitressin%' THEN
                            CASE WHEN dname LIKE '%units/kg/min%' OR dname LIKE '%u/kg/min%' THEN raw_rate
                                 WHEN dname LIKE '%milliunits/kg/min%' OR dname LIKE '%mu/kg/min%' THEN raw_rate / 1000.0
                                 WHEN dname LIKE '%units/kg/hr%' OR dname LIKE '%u/kg/hr%' THEN raw_rate / 60.0
                                 WHEN dname LIKE '%milliunits/min%' OR dname LIKE '%mu/min%' THEN (raw_rate / 1000.0) / wt_kg
                                 WHEN dname LIKE '%units/min%' OR dname LIKE '%u/min%' THEN raw_rate / wt_kg
                                 WHEN dname LIKE '%units/hr%' OR dname LIKE '%u/hr%' THEN raw_rate / (60.0 * wt_kg)
                                 WHEN (dname LIKE '%ml/hr%' OR dname LIKE '%ml/h%') AND drug_amt > 0.0 AND fluid_vol_ml > 0.0 THEN ((drug_amt / fluid_vol_ml) * raw_rate) / (60.0 * wt_kg)
                                 ELSE NULL END
                        ELSE NULL
                    END AS v_ukm,
                    CASE WHEN raw_rate > 0.0 AND (dname LIKE '%furosemide%' OR dname LIKE '%lasix%' OR dname LIKE '%bumetanide%' OR dname LIKE '%torsemide%') THEN
                        CASE WHEN dname LIKE '%mg/hr%' OR dname LIKE '%mg/h%' THEN raw_rate
                             WHEN (dname LIKE '%ml/hr%' OR dname LIKE '%ml/h%') AND drug_amt > 0.0 AND fluid_vol_ml > 0.0 THEN (drug_amt / fluid_vol_ml) * raw_rate
                             ELSE 0.0 END
                    ELSE 0.0 END AS diur_mgh
                FROM ip
            )
            SELECT cohort_stay_id,
                (100.0 * COALESCE(MAX(CASE WHEN (dname LIKE '%norepinephrine%' OR dname LIKE '%levophed%') AND r_mkm <= 5.0 THEN LEAST(r_mkm, 3.0) END), 0.0)
               + 100.0 * COALESCE(MAX(CASE WHEN ((dname LIKE '%epinephrine%' AND dname NOT LIKE '%norepinephrine%') OR dname LIKE '%adrenalin%') AND r_mkm <= 5.0 THEN LEAST(r_mkm, 3.0) END), 0.0)
               +   1.0 * COALESCE(MAX(CASE WHEN dname LIKE '%dopamine%' AND r_mkm <= 60.0 THEN LEAST(r_mkm, 50.0) END), 0.0)
               +   1.0 * COALESCE(MAX(CASE WHEN dname LIKE '%dobutamine%' AND r_mkm <= 50.0 THEN LEAST(r_mkm, 40.0) END), 0.0)
               +  10.0 * COALESCE(MAX(CASE WHEN (dname LIKE '%milrinone%' OR dname LIKE '%primacor%') AND r_mkm <= 2.5 THEN LEAST(r_mkm, 1.5) END), 0.0)
               +  10.0 * COALESCE(MAX(CASE WHEN (dname LIKE '%phenylephrine%' OR dname LIKE '%neosynephrine%') AND r_mkm <= 15.0 THEN LEAST(r_mkm, 10.0) END), 0.0)
               + 10000.0 * COALESCE(MAX(CASE WHEN (dname LIKE '%vasopressin%' OR dname LIKE '%pitressin%') AND v_ukm <= 0.005 THEN LEAST(v_ukm, 0.002) END), 0.0)) AS vis_max_s48,
                SUM(CASE WHEN dname LIKE '%bumetanide%' THEN diur_mgh * 40.0 WHEN dname LIKE '%torsemide%' THEN diur_mgh * 2.0 ELSE diur_mgh END) AS inf_furo_s48
            FROM ist GROUP BY cohort_stay_id
        ),
        med_furo_48 AS (
            SELECT b.cohort_stay_id,
                   SUM(COALESCE(TRY_CAST(REGEXP_EXTRACT(m.dosage, '([0-9]+(\\.[0-9]+)?)', 1) AS DOUBLE), 0.0) *
                       CASE WHEN LOWER(m.drugname) LIKE '%bumetanide%' THEN 40.0
                            WHEN LOWER(m.drugname) LIKE '%torsemide%' THEN 2.0
                            WHEN LOWER(m.drugname) LIKE '%ethacrynic%' THEN 0.8
                            WHEN LOWER(COALESCE(m.routeadmin, '')) LIKE '%po%' OR LOWER(COALESCE(m.routeadmin, '')) LIKE '%oral%' OR LOWER(COALESCE(m.routeadmin, '')) LIKE '%ng%' THEN 0.5
                            ELSE 1.0 END) AS med_furo_s48
            FROM src_e_med m JOIN b_wt b ON m.patientunitstayid = b.cohort_stay_id
            WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
              AND m.drugstartoffset >= 0.0 AND m.drugstartoffset < 2880.0
              AND (LOWER(COALESCE(m.drugname, '')) LIKE '%furosemide%' OR LOWER(COALESCE(m.drugname, '')) LIKE '%lasix%'
                   OR LOWER(COALESCE(m.drugname, '')) LIKE '%torsemide%' OR LOWER(COALESCE(m.drugname, '')) LIKE '%bumetanide%'
                   OR LOWER(COALESCE(m.drugname, '')) LIKE '%ethacrynic%')
            GROUP BY b.cohort_stay_id
        ),
        map_48 AS (
            WITH vp AS (
                SELECT patientunitstayid AS cohort_stay_id, AVG(systemicmean) FILTER (WHERE systemicmean BETWEEN 25.0 AND 180.0) AS sm
                FROM src_e_vp WHERE observationoffset >= 0.0 AND observationoffset < 2880.0 GROUP BY patientunitstayid
            ),
            vap AS (
                SELECT patientunitstayid AS cohort_stay_id, AVG(noninvasivemean) FILTER (WHERE noninvasivemean BETWEEN 25.0 AND 180.0) AS nm
                FROM src_e_vap WHERE observationoffset >= 0.0 AND observationoffset < 2880.0 GROUP BY patientunitstayid
            )
            SELECT b.cohort_stay_id, COALESCE(vp.sm, vap.nm) AS map_mean_s48
            FROM b_wt b LEFT JOIN vp ON b.cohort_stay_id = vp.cohort_stay_id LEFT JOIN vap ON b.cohort_stay_id = vap.cohort_stay_id
        ),
        lac_48 AS (
            SELECT b.cohort_stay_id, ARG_MIN(l.labresult, l.labresultoffset) AS lac_s48
            FROM src_e_lab l JOIN b_wt b ON l.patientunitstayid = b.cohort_stay_id
            WHERE LOWER(TRIM(COALESCE(l.labname, ''))) = 'lactate'
              AND l.labresult BETWEEN 0.1 AND 30.0
              AND l.labresultoffset >= -1440.0 AND l.labresultoffset <= 1440.0
            GROUP BY b.cohort_stay_id
        ),
        krt_le48 AS (
            SELECT b.cohort_stay_id, 1 AS has_krt_le48
            FROM src_e_tx tx JOIN b_wt b ON tx.patientunitstayid = b.cohort_stay_id
            WHERE tx.treatmentoffset > 0.0 AND tx.treatmentoffset <= 2880.0
              AND (LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%crrt%' OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%cvvh%'
                   OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%c v v h%' OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous renal%'
                   OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous venovenous%' OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%sled%'
                   OR ((LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%dialysis%' OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%hemodialysis%'
                        OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%peritoneal dialysis%' OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%renal replacement%')
                       AND LOWER(COALESCE(tx.treatmentstring, '')) NOT LIKE '%ultrafiltration%'))
            GROUP BY b.cohort_stay_id
        )
        SELECT
            b.cohort_stay_id,
            ROUND(b.weight_kg_s48, 6) AS weight_kg_s48,
            b.weight_source_s48,
            CASE WHEN LOWER(COALESCE(b.apacheadmissiondx, '')) LIKE '%cardiogenic shock%'
                   OR COALESCE(ad.adm_shock, 0) = 1 OR COALESCE(d48.dx_shock48, 0) = 1 THEN 1 ELSE 0 END AS shock_le48_strict,
            CASE WHEN COALESCE(p48.phx_ckd48, 0) = 1 OR COALESCE(d48.dx_ckd48, 0) = 1 THEN 1 ELSE 0 END AS ckd_le48_strict,
            ROUND(bs.baseline_scr_s48, 6) AS baseline_scr_s48,
            ROUND(bs.scr_first_s48, 6) AS scr_first_s48,
            ROUND(bs.scr_last_s48, 6) AS scr_last_s48,
            ROUND(sw.scr_slope_subwin_s48, 6) AS scr_slope_subwin_s48,
            ROUND(sw.scr_slope_win4_s48, 6) AS scr_slope_win4_s48,
            ROUND(uo.uo_48h_s48_ml, 6) AS uo_48h_s48_ml,
            ROUND(uo.uo_rate_48h_s48, 6) AS uo_rate_48h_s48,
            ROUND(io48.net_fb_48h_s48_ml, 6) AS net_fb_48h_s48_ml,
            ROUND(mp.map_mean_s48, 6) AS map_mean_s48,
            ROUND(COALESCE(inf.vis_max_s48, 0.0), 6) AS vis_max_s48,
            ROUND(COALESCE(inf.inf_furo_s48, 0.0) + COALESCE(mf.med_furo_s48, 0.0), 6) AS furo_sum_s48,
            ROUND(lc.lac_s48, 6) AS lac_s48,
            COALESCE(sk.scr_stage_s48, 0) AS scr_stage_s48,
            uo.uo_stage_s48,
            GREATEST(
                COALESCE(sk.scr_stage_s48, 0),
                COALESCE(uo.uo_stage_s48, 0),
                CASE WHEN COALESCE(k48.has_krt_le48, 0) = 1 THEN 3 ELSE 0 END
            ) AS kdigo_stage_48h_strict
        FROM b_wt b
        LEFT JOIN admdx_48 ad ON b.cohort_stay_id = ad.cohort_stay_id
        LEFT JOIN dx_le48 d48 ON b.cohort_stay_id = d48.cohort_stay_id
        LEFT JOIN phx_le48 p48 ON b.cohort_stay_id = p48.cohort_stay_id
        LEFT JOIN base_scr bs ON b.cohort_stay_id = bs.cohort_stay_id
        LEFT JOIN scr_kdigo_48 sk ON b.cohort_stay_id = sk.cohort_stay_id
        LEFT JOIN scr_win4 sw ON b.cohort_stay_id = sw.cohort_stay_id
        LEFT JOIN uo_strict uo ON b.cohort_stay_id = uo.cohort_stay_id
        LEFT JOIN io_48 io48 ON b.cohort_stay_id = io48.cohort_stay_id
        LEFT JOIN inf_48 inf ON b.cohort_stay_id = inf.cohort_stay_id
        LEFT JOIN med_furo_48 mf ON b.cohort_stay_id = mf.cohort_stay_id
        LEFT JOIN map_48 mp ON b.cohort_stay_id = mp.cohort_stay_id
        LEFT JOIN lac_48 lc ON b.cohort_stay_id = lc.cohort_stay_id
        LEFT JOIN krt_le48 k48 ON b.cohort_stay_id = k48.cohort_stay_id
        ORDER BY b.cohort_stay_id
        """
    ).df()


def _max_abs_diff(df1: pd.DataFrame, df2: pd.DataFrame) -> tuple[float, dict[str, float]]:
    num_cols = [c for c in df1.columns if c != "cohort_stay_id" and pd.api.types.is_numeric_dtype(df1[c])]
    diffs: dict[str, float] = {}
    overall = 0.0
    for c in num_cols:
        a = df1[c].to_numpy(dtype=float)
        b = df2[c].to_numpy(dtype=float)
        na_mismatch = int(np.sum(np.isnan(a) != np.isnan(b)))
        both_fin = np.isfinite(a) & np.isfinite(b)
        d = float(np.max(np.abs(a[both_fin] - b[both_fin]))) if np.any(both_fin) else 0.0
        if na_mismatch > 0:
            d = max(d, float("inf"))
        diffs[c] = d
        overall = max(overall, d)
    return overall, diffs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--cores", type=int, default=4)
    args = ap.parse_args()

    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = REPO_ROOT / "data" / "processed" / args.mode

    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(args.cores, 8))};")

    # Register raw tables
    for sub, tbl in [
        ("icu", "icustays"), ("icu", "outputevents"), ("icu", "chartevents"),
        ("icu", "inputevents"), ("icu", "procedureevents"),
        ("hosp", "labevents"), ("hosp", "prescriptions"),
    ]:
        fpath, fmt = _resolve_table_file(m_dir / sub, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, f"mimic_{sub}", tbl, fpath, fmt)

    for tbl in ("patient", "lab", "intakeOutput", "infusionDrug", "medication",
                "vitalPeriodic", "vitalAperiodic", "treatment", "diagnosis", "pastHistory", "admissionDx"):
        fpath, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)

    # Load ALL clinically eligible `cohort_wide` stays (NEVER require traj_class for 48h scoring!)
    m_wide_esc = str(proc / "mimic" / "cohort_wide.parquet").replace("'", "''")
    e_wide_esc = str(proc / "eicu" / "cohort_wide.parquet").replace("'", "''")
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE m_base AS
        SELECT w.cohort_stay_id, icu.subject_id, icu.hadm_id, w.gender, CAST(icu.intime AS TIMESTAMP) AS intime
        FROM read_parquet('{m_wide_esc}') w
        JOIN mimic_icu.icustays icu ON w.cohort_stay_id = icu.stay_id;

        CREATE OR REPLACE TEMP TABLE e_base AS
        SELECT w.cohort_stay_id, w.gender
        FROM read_parquet('{e_wide_esc}') w;
    """)

    log("Extracting MIMIC-IV strict t <= 48h features (clean & post-48h perturbed)...")
    m_clean = _build_mimic_strict48_df(con, perturb_post48=False)
    m_pert  = _build_mimic_strict48_df(con, perturb_post48=True)
    m_max_diff, m_col_diffs = _max_abs_diff(m_clean, m_pert)

    log("Extracting eICU-CRD strict t <= 48h features (clean & post-48h perturbed)...")
    e_clean = _build_eicu_strict48_df(con, perturb_post48=False)
    e_pert  = _build_eicu_strict48_df(con, perturb_post48=True)
    e_max_diff, e_col_diffs = _max_abs_diff(e_clean, e_pert)

    con.close()

    m_clean.to_parquet(out_dir / "mimic_strict48_clean.parquet", index=False)
    m_pert.to_parquet(out_dir / "mimic_strict48_perturbed.parquet", index=False)
    e_clean.to_parquet(out_dir / "eicu_strict48_clean.parquet", index=False)
    e_pert.to_parquet(out_dir / "eicu_strict48_perturbed.parquet", index=False)

    # Audit feature-level invariance & weight/KDIGO reclassification vs original cohort_wide
    m_wide = pd.read_parquet(proc / "mimic" / "cohort_wide.parquet")
    e_wide = pd.read_parquet(proc / "eicu" / "cohort_wide.parquet")

    def _reclass_audit(wide_df: pd.DataFrame, s48_df: pd.DataFrame) -> dict[str, Any]:
        j = wide_df[["cohort_stay_id", "weight_kg", "kdigo_stage_48h"]].merge(s48_df, on="cohort_stay_id", how="inner")
        w_diff = (pd.to_numeric(j["weight_kg_s48"], errors="coerce") - pd.to_numeric(j["weight_kg"], errors="coerce")).abs()
        n_w_chg = int((w_diff > 0.05).sum())
        k_orig = pd.to_numeric(j["kdigo_stage_48h"], errors="coerce").fillna(0).astype(int)
        k_s48 = pd.to_numeric(j["kdigo_stage_48h_strict"], errors="coerce").fillna(0).astype(int)
        n_up = int((k_s48 > k_orig).sum())
        n_dn = int((k_s48 < k_orig).sum())
        n_eq = int((k_s48 == k_orig).sum())
        ct = pd.crosstab(k_orig, k_s48)
        ct_masked = {
            f"orig_{int(r)}": {f"strict_{int(c)}": mask_n(int(ct.loc[r, c])) for c in ct.columns}
            for r in ct.index
        }
        return {
            "n_cohort_wide_masked": mask_n(len(j)),
            "weight_changed_gt_0_05kg_n_masked": mask_n(n_w_chg),
            "weight_changed_pct": round(100.0 * n_w_chg / max(1, len(j)), 2),
            "kdigo48_unchanged_n_masked": mask_n(n_eq),
            "kdigo48_reclassified_upward_n_masked": mask_n(n_up),
            "kdigo48_reclassified_downward_n_masked": mask_n(n_dn),
            "kdigo48_reclassification_crosstab_masked": ct_masked,
        }

    audit = {
        "feature_invariance_test": {
            "mimic_max_abs_feature_diff": m_max_diff if np.isfinite(m_max_diff) else "INF",
            "eicu_max_abs_feature_diff": e_max_diff if np.isfinite(e_max_diff) else "INF",
            "feature_invariance_pass": bool(m_max_diff == 0.0 and e_max_diff == 0.0),
            "mimic_nonzero_diff_cols": {k: v for k, v in m_col_diffs.items() if v != 0.0},
            "eicu_nonzero_diff_cols": {k: v for k, v in e_col_diffs.items() if v != 0.0},
        },
        "mimic_reclassification_vs_orig": _reclass_audit(m_wide, m_clean),
        "eicu_reclassification_vs_orig": _reclass_audit(e_wide, e_clean),
    }
    (out_dir / "prep_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    log(f"Finished prep | feature_invariance_pass={audit['feature_invariance_test']['feature_invariance_pass']} (MIMIC diff={m_max_diff}, eICU diff={e_max_diff})")
    if not audit["feature_invariance_test"]["feature_invariance_pass"]:
        raise RuntimeError(f"LEAKAGE DETECTED in strict48 prep! {audit['feature_invariance_test']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
