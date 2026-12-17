#!/usr/bin/env python3
"""v5_01 — Final pre-submission precision audits (MIMIC-IV + eICU-CRD, read-only).

Never modifies v4_final or earlier scripts. Re-reads locked v3 parquets + raw tables via DuckDB views
(paths strictly from `.env` / `.env.mock`; never touches `/Users/z/Desktop/private_hospital_data/`).

Delivers 5 core revision blocks -> results/v5_final/v5_01_core_revisions.json:
  1. Exact Risk Set A / B set-intersection reconciliation (A ∩ B, A \\ B, B \\ A and exact reasons),
     MIMIC 228 vs 231 KRT reconciliation, MIMIC procedures_icd chartdate boundary sensitivity
     (00:00 vs 12:00 vs 23:59), calendar year & ICU unit-type composition + dedicated cardiac ICU subset.
  2. Directional split of `other_channel_not_assessable` (`scr_stage3_uo_not_assessable` vs
     `uo_stage3_scr_not_assessable`), formal pathway-standardised ARD (1,000-rep bootstrap CIs,
     both draw-reweighted and fixed-target-weight) + crude ARD on identical dual-assessable Stage 3 +
     pathway × trajectory interaction + head-to-head simple rule (`SCr reached Stage 3` vs `Class 3`)
     and equal-review-budget comparison against frozen `m_raw_all`.
  3. Rebuilt 72-h current AKI status in explicit recent windows (SCr in [48, 72] h; complete 6h/12h/24h
     UO ending in [60, 72] h): `still_stage3_at_72h`, `downgraded_to_stage1_2_at_72h`,
     `no_measurable_aki_at_72h`, `insufficient_recent_data_at_72h`; sampling gaps, legacy->new matrix,
     and 3-class CIF/ARD inside each status.
  4. Locked full-risk-set MIMIC 72-h benchmark models applied directly to eICU Stage 3 (Risk Set A & B,
     never refitted on Stage 3), `raw_missing` variable-level audit & ablation (`m_raw_no_missflag`),
     and explicit `traj1` common-scorable hospital count + reference `m_raw_all_common` metrics.
  5. Re-estimated eICU positive-intake 3-stratum sHRs on locked Risk Sets A & B with 1,000-rep
     hospital-cluster CIs, intake × trajectory interaction test, 0%-intake vs 0%-treatment overlap,
     plus 1,000-rep hospital-cluster CIs for ALL key eICU sensitivity regressions.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from src.eclinmed.v4_final.v4_common import (  # noqa: E402
    EICU_DEFINITE_KRT_SQL,
    EICU_STRICT_CRRT_SQL,
    HORIZON_HR,
    MIMIC_DEFINITE_KRT_ITEMIDS,
    MIMIC_DIALYSIS_ICD,
    MIMIC_STRICT_CRRT_ITEMIDS,
    MIMIC_UO_ITEMIDS,
    REPO_ROOT,
    SMALL_CELL,
    _scr_stage_point,
    assert_no_forbidden_keys,
    baseline_scr,
    crosstab_masked,
    find_rscript,
    make_logger,
    mask_n,
    med_iqr,
    pct_safe,
    resolve_dirs,
    scr_channel,
)
from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

log = make_logger("v5_01")
R_HELPER = Path(__file__).resolve().parent / "v5_01_stats.R"
KD_LEVELS = ["0", "1", "2", "3", "not_assessable"]
CLS_LEVELS = ["1", "2", "3"]
STATUS72_LEVELS = [
    "still_stage3_at_72h",
    "downgraded_to_stage1_2_at_72h",
    "no_measurable_aki_at_72h",
    "insufficient_recent_data_at_72h",
]


def _ints(seq: tuple[int, ...]) -> str:
    return ",".join(str(int(x)) for x in seq)


def _strs(seq: tuple[str, ...]) -> str:
    return ",".join("'" + s + "'" for s in seq)


# ----------------------------------------------------------------------------------------------
# Strict t <= 72 h UO + recent [48,72]h SCr & [60,72]h UO status72 derivation (in-memory only)
# ----------------------------------------------------------------------------------------------
def scr_channel_v5(t: np.ndarray, v: np.ndarray, base: float, horizon: float = 72.0) -> dict[str, Any]:
    base_out = scr_channel(t, v, base, horizon)
    # Recent [48, 72] h SCr status
    rec_mask = (t >= 48.0) & (t <= horizon)
    rec_stage = np.nan
    rec_t = np.nan
    if rec_mask.any() and np.isfinite(base) and base > 0:
        ridx = int(np.where(rec_mask)[0][-1])
        rec_t = float(t[ridx])
        lo = rec_t - 48.0
        m48 = float(np.min(v[(t >= lo) & (t <= rec_t)]))
        rec_stage = float(_scr_stage_point(float(v[ridx]), base, float(v[ridx]) - m48))
    elif rec_mask.any():
        ridx = int(np.where(rec_mask)[0][-1])
        rec_t = float(t[ridx])
    base_out["recent_scr_eval"] = int(np.isfinite(rec_stage))
    base_out["recent_scr_stage"] = rec_stage
    base_out["recent_scr_t"] = rec_t
    return base_out


def uo_channel_v5(t: np.ndarray, ml: np.ndarray, wt: float, horizon: int = 72) -> dict[str, Any]:
    out: dict[str, Any] = {
        "uo_eval": 0, "uo_stage": np.nan, "uo_stage_strict_anuria": np.nan,
        "uo_anuria_proxy_lt005": 0, "uo_anuria_exact_zero_12h": 0,
        "uo_last6_rate": np.nan, "uo_last6_end_hr": np.nan,
        "uo_total_ml": np.nan, "uo_rate_mean": np.nan, "uo_hours_covered": 0,
        "recent_uo_eval_60_72": 0, "recent_uo_12h_eval_60_72": 0,
        "recent_uo_stage": np.nan, "recent_uo_stage_strict_anuria": np.nan,
        "recent_uo_end_hr": np.nan,
    }
    if len(t) == 0 or not np.isfinite(wt) or wt <= 0:
        return out
    hourly = np.full(horizon, np.nan)
    prev = None
    for ti, mi in zip(t, ml):
        sh = int(math.floor(prev if prev is not None else max(0.0, ti - 6.0)))
        eh = int(max(1, math.ceil(ti)))
        sh2 = max(sh, eh - 12)
        eh2 = min(horizon, eh)
        if eh2 > sh2:
            rate = max(0.0, float(mi)) / float(max(1, eh2 - sh2))
            seg = slice(sh2, eh2)
            cur = hourly[seg]
            hourly[seg] = np.where(np.isfinite(cur), cur + rate, rate)
        prev = ti
    cov = np.isfinite(hourly)
    out["uo_hours_covered"] = int(cov.sum())
    if cov.any():
        out["uo_total_ml"] = float(np.nansum(hourly))
        out["uo_rate_mean"] = float(np.nanmean(hourly) / wt)

    stg, stg_strict = [], []
    anuria_proxy = anuria_zero = False
    last6_rate, last6_end = np.nan, np.nan
    rec_h_last = np.nan
    rec_stg_at_last = np.nan
    rec_stg_strict_at_last = np.nan
    rec_12h_ok = 0

    for h in range(6, horizon + 1):
        w6 = hourly[h - 6:h]
        r6 = float(w6.mean() / wt) if np.isfinite(w6).all() else np.nan
        r12 = r24 = s12 = np.nan
        if h >= 12:
            w12 = hourly[h - 12:h]
            if np.isfinite(w12).all():
                r12 = float(w12.mean() / wt)
                s12 = float(w12.sum())
        if h >= 24:
            w24 = hourly[h - 24:h]
            if np.isfinite(w24).all():
                r24 = float(w24.mean() / wt)
        if not (np.isfinite(r6) or np.isfinite(r12) or np.isfinite(r24)):
            continue
        if np.isfinite(r6):
            last6_rate, last6_end = r6, float(h)
        a_proxy = np.isfinite(r12) and r12 < 0.05
        a_zero = np.isfinite(s12) and s12 == 0.0
        anuria_proxy |= a_proxy
        anuria_zero |= a_zero
        oligo24 = np.isfinite(r24) and r24 < 0.3
        lvl2 = np.isfinite(r12) and r12 < 0.5
        lvl1 = np.isfinite(r6) and r6 < 0.5
        base_lvl = 2 if lvl2 else (1 if lvl1 else 0)
        cur_s = 3 if (oligo24 or a_proxy) else base_lvl
        cur_s_strict = 3 if (oligo24 or a_zero) else base_lvl
        stg.append(cur_s)
        stg_strict.append(cur_s_strict)
        # Recent complete 6h/12h window ending in [60, 72] h -> keep latest complete hour h
        if 60 <= h <= horizon and (np.isfinite(r6) or np.isfinite(r12)):
            rec_h_last = float(h)
            rec_stg_at_last = float(cur_s)
            rec_stg_strict_at_last = float(cur_s_strict)
            rec_12h_ok = int(np.isfinite(r12))

    if stg:
        out["uo_eval"] = 1
        out["uo_stage"] = int(max(stg))
        out["uo_stage_strict_anuria"] = int(max(stg_strict))
        out["uo_anuria_proxy_lt005"] = int(anuria_proxy)
        out["uo_anuria_exact_zero_12h"] = int(anuria_zero)
        out["uo_last6_rate"] = last6_rate
        out["uo_last6_end_hr"] = last6_end
    if np.isfinite(rec_stg_at_last):
        out["recent_uo_eval_60_72"] = 1
        out["recent_uo_12h_eval_60_72"] = rec_12h_ok
        out["recent_uo_stage"] = rec_stg_at_last
        out["recent_uo_stage_strict_anuria"] = rec_stg_strict_at_last
        out["recent_uo_end_hr"] = rec_h_last
    return out


def combine_kdigo_v5(scr: dict[str, Any], uo: dict[str, Any]) -> dict[str, Any]:
    se, ue = int(scr["scr_eval"]), int(uo["uo_eval"])
    ss = scr["scr_stage"] if se else np.nan
    us = uo["uo_stage"] if ue else np.nan
    us_strict = uo["uo_stage_strict_anuria"] if ue else np.nan
    vals = [x for x in (ss, us) if np.isfinite(x)]
    kd = float(max(vals)) if vals else np.nan
    vals_s = [x for x in (ss, us_strict) if np.isfinite(x)]
    kd_strict_anuria = float(max(vals_s)) if vals_s else np.nan

    # Legacy pathway + NEW directional split of other_channel_not_assessable
    pathway_legacy = "not_applicable"
    pathway_dir = "not_applicable"
    persist_legacy = np.nan
    if np.isfinite(kd) and kd >= 1:
        s_hit = se and ss >= kd
        u_hit = ue and us >= kd
        if s_hit and u_hit:
            pathway_legacy = "both"
            pathway_dir = "both"
        elif s_hit and ue:
            pathway_legacy = "scr_only"
            pathway_dir = "scr_only"
        elif u_hit and se:
            pathway_legacy = "uo_only"
            pathway_dir = "uo_only"
        elif s_hit and not ue:
            pathway_legacy = "other_channel_not_assessable"
            pathway_dir = "scr_stage_uo_not_assessable"
        else:
            pathway_legacy = "other_channel_not_assessable"
            pathway_dir = "uo_stage_scr_not_assessable"
        p_scr = s_hit and np.isfinite(scr["scr_last_stage"]) and scr["scr_last_stage"] >= 1
        p_uo = (u_hit and np.isfinite(uo["uo_last6_rate"]) and uo["uo_last6_rate"] < 0.5
                and np.isfinite(uo["uo_last6_end_hr"]) and uo["uo_last6_end_hr"] >= 60.0)
        persist_legacy = float(bool(p_scr or p_uo))

    # Rebuilt 72-h current AKI status in explicit recent windows:
    #   SCr: last measurement in [48, 72] h; UO: latest complete 6h/12h/24h window ending in [60, 72] h
    r_se = int(scr["recent_scr_eval"])
    r_ue = int(uo["recent_uo_eval_60_72"])
    r_ss = scr["recent_scr_stage"] if r_se else np.nan
    r_us = uo["recent_uo_stage"] if r_ue else np.nan
    r_vals = [x for x in (r_ss, r_us) if np.isfinite(x)]
    cur_stg72 = float(max(r_vals)) if r_vals else np.nan

    if not np.isfinite(cur_stg72):
        status_at_72h = "insufficient_recent_data_at_72h"
        no_aki_detail = "not_applicable"
    elif cur_stg72 >= 3:
        status_at_72h = "still_stage3_at_72h"
        no_aki_detail = "not_applicable"
    elif cur_stg72 >= 1:
        status_at_72h = "downgraded_to_stage1_2_at_72h"
        no_aki_detail = "not_applicable"
    else:
        status_at_72h = "no_measurable_aki_at_72h"
        no_aki_detail = "both_channels_stage0" if (r_se == 1 and r_ue == 1) else "single_assessable_channel_stage0"

    return {
        "kd72s": kd,
        "kd72s_strict_anuria": kd_strict_anuria,
        "kd72s_scr_only": ss,
        "kd72s_uo_only": us,
        "kd72s_pathway_legacy": pathway_legacy,
        "kd72s_pathway_dir": pathway_dir,
        "kd72s_persistent_legacy": persist_legacy,
        "recent_scr_eval_48_72": r_se,
        "recent_uo_eval_60_72": r_ue,
        "recent_uo_12h_eval_60_72": int(uo["recent_uo_12h_eval_60_72"]),
        "recent_scr_stage": r_ss,
        "recent_uo_stage": r_us,
        "recent_uo_end_hr": uo["recent_uo_end_hr"],
        "current_aki_stage_72h": cur_stg72,
        "status_at_72h": status_at_72h,
        "status_at_72h_no_aki_detail": no_aki_detail,
    }


# ----------------------------------------------------------------------------------------------
# Raw extraction (DuckDB SQL only)
# ----------------------------------------------------------------------------------------------
def extract_mimic_raw_v5(con: duckdb.DuckDBPyConnection, m_dir: Path, locked: pd.DataFrame) -> dict[str, pd.DataFrame]:
    log("MIMIC-IV: registering raw views (+ hosp.patients for anchor_year_group & icustays.first_careunit)")
    for sub, tbl in [("icu", "icustays"), ("icu", "procedureevents"), ("icu", "outputevents"), ("icu", "chartevents"),
                     ("icu", "inputevents"), ("hosp", "labevents"), ("hosp", "admissions"), ("hosp", "procedures_icd"),
                     ("hosp", "patients")]:
        fpath, fmt = _resolve_table_file(m_dir / sub, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, f"mimic_{sub}", tbl, fpath, fmt)
    pat_cols = {r[0].lower(): r[0] for r in con.execute("DESCRIBE SELECT * FROM mimic_hosp.patients").fetchall()}
    ayg_expr = f"CAST(pt.{pat_cols['anchor_year_group']} AS VARCHAR)" if "anchor_year_group" in pat_cols else "CAST(NULL AS VARCHAR)"

    con.register("m_lock_df", locked[["cohort_stay_id", "gender"]])
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE m_base AS
        SELECT l.cohort_stay_id, icu.subject_id, icu.hadm_id, UPPER(CAST(l.gender AS VARCHAR)) AS gender,
               CAST(icu.intime AS TIMESTAMP) AS intime, CAST(icu.outtime AS TIMESTAMP) AS outtime,
               CAST(icu.first_careunit AS VARCHAR) AS unit_type_raw,
               {ayg_expr} AS calendar_year_group,
               CAST(adm.dischtime AS TIMESTAMP) AS raw_dischtime,
               CAST(adm.deathtime AS TIMESTAMP) AS raw_deathtime
        FROM m_lock_df l
        JOIN mimic_icu.icustays icu ON l.cohort_stay_id = icu.stay_id
        LEFT JOIN mimic_hosp.admissions adm ON icu.hadm_id = adm.hadm_id
        LEFT JOIN mimic_hosp.patients pt ON icu.subject_id = pt.subject_id;
    """)
    defi, strict = _ints(MIMIC_DEFINITE_KRT_ITEMIDS), _ints(MIMIC_STRICT_CRRT_ITEMIDS)

    krt = con.execute(f"""
        WITH later AS (
            SELECT b.cohort_stay_id, o.stay_id AS later_stay_id
            FROM m_base b JOIN mimic_icu.icustays o
              ON o.hadm_id = b.hadm_id AND o.stay_id <> b.cohort_stay_id AND CAST(o.intime AS TIMESTAMP) > b.intime
        ),
        pe_later AS (
            SELECT l.cohort_stay_id, CAST(pe.itemid AS INTEGER) AS itemid,
                   date_diff('minute', b.intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0 AS onset_hr
            FROM later l JOIN m_base b ON l.cohort_stay_id = b.cohort_stay_id
            JOIN mimic_icu.procedureevents pe ON pe.stay_id = l.later_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN ({defi})
        ),
        pe_idx AS (
            SELECT b.cohort_stay_id, CAST(pe.itemid AS INTEGER) AS itemid,
                   date_diff('minute', b.intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0 AS onset_hr,
                   CASE WHEN CAST(pe.starttime AS TIMESTAMP) <= b.outtime THEN 1 ELSE 0 END AS in_icu
            FROM m_base b JOIN mimic_icu.procedureevents pe ON pe.stay_id = b.cohort_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN ({defi}) AND CAST(pe.starttime AS TIMESTAMP) > b.intime
        ),
        icd AS (
            SELECT b.cohort_stay_id,
                   date_diff('minute', b.intime, CAST(pi.chartdate AS TIMESTAMP)) / 60.0 AS icd_00_hr,
                   date_diff('minute', b.intime, CAST(pi.chartdate AS TIMESTAMP)) / 60.0 + 12.0 AS icd_12_hr,
                   date_diff('minute', b.intime, CAST(pi.chartdate AS TIMESTAMP)) / 60.0 + (23.0 + 59.0 / 60.0) AS icd_2359_hr,
                   CASE WHEN CAST(pi.chartdate AS DATE) > CAST(b.outtime AS DATE) THEN 1 ELSE 0 END AS after_index_icu_date,
                   CASE WHEN CAST(pi.chartdate AS DATE) = CAST(b.outtime AS DATE) THEN 1 ELSE 0 END AS same_day_as_icu_out
            FROM m_base b JOIN mimic_hosp.procedures_icd pi ON pi.hadm_id = b.hadm_id
            WHERE REPLACE(CAST(pi.icd_code AS VARCHAR), '.', '') IN ({_strs(MIMIC_DIALYSIS_ICD)})
        ),
        n_later AS (SELECT cohort_stay_id, COUNT(*) AS n_later_icu FROM later GROUP BY cohort_stay_id)
        SELECT b.cohort_stay_id, b.unit_type_raw, b.calendar_year_group,
               CASE WHEN LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%coronary%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%ccu%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%cardiac%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%cvicu%' THEN 1 ELSE 0 END AS is_cardiac_icu,
               date_diff('minute', b.intime, b.raw_dischtime) / 60.0 AS raw_disch_hr,
               COALESCE(nl.n_later_icu, 0) AS n_later_icu,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id) AS krt_idx_hr,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.in_icu = 1) AS krt_icu_hr,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.itemid IN ({strict})) AS crrt_idx_hr,
               (SELECT MIN(onset_hr) FROM pe_later p WHERE p.cohort_stay_id = b.cohort_stay_id) AS krt_later_hr,
               (SELECT MIN(onset_hr) FROM pe_later p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.itemid IN ({strict})) AS crrt_later_hr,
               (SELECT MIN(icd_00_hr) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id AND i.after_index_icu_date = 1) AS icd_after_icu_00_hr,
               (SELECT MIN(icd_12_hr) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id AND i.after_index_icu_date = 1) AS icd_after_icu_12_hr,
               (SELECT MIN(icd_2359_hr) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id AND i.after_index_icu_date = 1) AS icd_after_icu_2359_hr,
               (SELECT COUNT(*) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id AND i.same_day_as_icu_out = 1) AS n_icd_same_day_icu_out,
               (SELECT COUNT(*) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id) AS n_icd_dialysis_codes
        FROM m_base b LEFT JOIN n_later nl ON b.cohort_stay_id = nl.cohort_stay_id
    """).df()

    scr = con.execute("""
        SELECT b.cohort_stay_id,
               date_diff('minute', b.intime, CAST(le.charttime AS TIMESTAMP)) / 60.0 AS t,
               TRY_CAST(le.valuenum AS DOUBLE) AS v
        FROM m_base b JOIN mimic_hosp.labevents le ON le.subject_id = b.subject_id
        WHERE CAST(le.itemid AS INTEGER) = 50912
          AND TRY_CAST(le.valuenum AS DOUBLE) BETWEEN 0.1 AND 25.0
          AND CAST(le.charttime AS TIMESTAMP) >= b.intime - INTERVAL 7 DAY
          AND CAST(le.charttime AS TIMESTAMP) <= b.intime + INTERVAL 672 HOUR
          AND (CAST(le.charttime AS TIMESTAMP) <= b.intime OR le.hadm_id IS NULL OR le.hadm_id = b.hadm_id)
    """).df()

    uo = con.execute(f"""
        SELECT b.cohort_stay_id,
               GREATEST(0.01, date_diff('minute', b.intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0) AS t,
               SUM(CASE WHEN CAST(oe.itemid AS INTEGER) = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
                        ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE)) END) AS ml
        FROM m_base b JOIN mimic_icu.outputevents oe ON oe.stay_id = b.cohort_stay_id
        WHERE CAST(oe.itemid AS INTEGER) IN ({_ints(MIMIC_UO_ITEMIDS)})
          AND TRY_CAST(oe.value AS DOUBLE) BETWEEN 0.0 AND 5000.0
          AND CAST(oe.charttime AS TIMESTAMP) > b.intime
          AND CAST(oe.charttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
        GROUP BY b.cohort_stay_id, CAST(oe.charttime AS TIMESTAMP), b.intime
    """).df()

    wt = con.execute("""
        WITH c AS (
            SELECT b.cohort_stay_id, TRY_CAST(ce.valuenum AS DOUBLE) AS w, 1 AS prio, CAST(ce.charttime AS TIMESTAMP) AS ts
            FROM m_base b JOIN mimic_icu.chartevents ce ON ce.stay_id = b.cohort_stay_id
            WHERE CAST(ce.itemid AS INTEGER) IN (226512, 224639)
              AND TRY_CAST(ce.valuenum AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND CAST(ce.charttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
            UNION ALL
            SELECT b.cohort_stay_id, TRY_CAST(ie.patientweight AS DOUBLE) AS w, 2 AS prio, CAST(ie.starttime AS TIMESTAMP) AS ts
            FROM m_base b JOIN mimic_icu.inputevents ie ON ie.stay_id = b.cohort_stay_id
            WHERE TRY_CAST(ie.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND CAST(ie.starttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
        ),
        pick AS (
            SELECT cohort_stay_id, w, prio, ROW_NUMBER() OVER (PARTITION BY cohort_stay_id ORDER BY prio ASC, ts ASC) AS rn FROM c
        )
        SELECT b.cohort_stay_id,
               COALESCE(p.w, CASE WHEN b.gender = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg
        FROM m_base b LEFT JOIN (SELECT * FROM pick WHERE rn = 1) p ON b.cohort_stay_id = p.cohort_stay_id
    """).df()
    return {"krt": krt, "scr": scr, "uo": uo, "wt": wt}


def extract_eicu_raw_v5(con: duckdb.DuckDBPyConnection, e_dir: Path, locked: pd.DataFrame) -> dict[str, pd.DataFrame]:
    log("eICU-CRD: registering raw views (+ unittype & hospitaldischargeyear)")
    for tbl in ("patient", "treatment", "lab", "intakeOutput", "infusionDrug"):
        fpath, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)
    con.register("e_lock_df", locked[["cohort_stay_id", "gender"]])
    con.execute("""
        CREATE OR REPLACE TEMP TABLE e_base AS
        SELECT l.cohort_stay_id, UPPER(CAST(l.gender AS VARCHAR)) AS gender,
               p.patienthealthsystemstayid AS phss,
               TRY_CAST(p.hospitaladmitoffset AS DOUBLE) AS hadm_off,
               TRY_CAST(p.unitdischargeoffset AS DOUBLE) AS unit_disch_off,
               TRY_CAST(p.hospitaldischargeoffset AS DOUBLE) / 60.0 AS raw_disch_hr,
               CAST(p.hospitalid AS INTEGER) AS raw_hospital,
               CAST(p.unittype AS VARCHAR) AS unit_type_raw,
               CAST(p.hospitaldischargeyear AS VARCHAR) AS calendar_year_group,
               TRY_CAST(p.admissionweight AS DOUBLE) AS adm_wt
        FROM e_lock_df l JOIN eicu.patient p ON l.cohort_stay_id = p.patientunitstayid;
    """)
    krt = con.execute(f"""
        WITH later AS (
            SELECT b.cohort_stay_id, o.patientunitstayid AS later_id,
                   b.hadm_off - TRY_CAST(o.hospitaladmitoffset AS DOUBLE) AS rel_admit_min
            FROM e_base b JOIN eicu.patient o
              ON o.patienthealthsystemstayid = b.phss AND o.patientunitstayid <> b.cohort_stay_id
            WHERE b.hadm_off - TRY_CAST(o.hospitaladmitoffset AS DOUBLE) > 0
        ),
        tx_later AS (
            SELECT l.cohort_stay_id,
                   (TRY_CAST(t.treatmentoffset AS DOUBLE) + l.rel_admit_min) / 60.0 AS onset_hr,
                   LOWER(COALESCE(t.treatmentstring, '')) AS tstr
            FROM later l JOIN eicu.treatment t ON t.patientunitstayid = l.later_id
            WHERE TRY_CAST(t.treatmentoffset AS DOUBLE) IS NOT NULL
        ),
        tx_idx AS (
            SELECT b.cohort_stay_id, TRY_CAST(t.treatmentoffset AS DOUBLE) / 60.0 AS onset_hr,
                   CASE WHEN b.unit_disch_off IS NULL OR TRY_CAST(t.treatmentoffset AS DOUBLE) <= b.unit_disch_off THEN 1 ELSE 0 END AS in_icu,
                   LOWER(COALESCE(t.treatmentstring, '')) AS tstr
            FROM e_base b JOIN eicu.treatment t ON t.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(t.treatmentoffset AS DOUBLE) > 0.0
        ),
        agg_idx AS (
            SELECT cohort_stay_id,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL}) AS krt_idx_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL} AND in_icu = 1) AS krt_icu_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_STRICT_CRRT_SQL}) AS crrt_idx_hr
            FROM tx_idx GROUP BY cohort_stay_id
        ),
        agg_later AS (
            SELECT cohort_stay_id,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL} AND onset_hr > 0) AS krt_later_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_STRICT_CRRT_SQL} AND onset_hr > 0) AS crrt_later_hr
            FROM tx_later GROUP BY cohort_stay_id
        ),
        n_later AS (SELECT cohort_stay_id, COUNT(*) AS n_later_icu FROM later GROUP BY cohort_stay_id)
        SELECT b.cohort_stay_id, b.raw_hospital, b.unit_type_raw, b.calendar_year_group, b.raw_disch_hr,
               CASE WHEN LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%ccu%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%cardiac%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%cticu%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%csicu%'
                      OR LOWER(COALESCE(b.unit_type_raw, '')) LIKE '%cardio%' THEN 1 ELSE 0 END AS is_cardiac_icu,
               COALESCE(nl.n_later_icu, 0) AS n_later_icu,
               ai.krt_idx_hr, ai.krt_icu_hr, ai.crrt_idx_hr, al.krt_later_hr, al.crrt_later_hr,
               CAST(NULL AS DOUBLE) AS icd_after_icu_00_hr,
               CAST(NULL AS DOUBLE) AS icd_after_icu_12_hr,
               CAST(NULL AS DOUBLE) AS icd_after_icu_2359_hr,
               0 AS n_icd_same_day_icu_out, 0 AS n_icd_dialysis_codes
        FROM e_base b
        LEFT JOIN agg_idx ai ON b.cohort_stay_id = ai.cohort_stay_id
        LEFT JOIN agg_later al ON b.cohort_stay_id = al.cohort_stay_id
        LEFT JOIN n_later nl ON b.cohort_stay_id = nl.cohort_stay_id
    """).df()

    scr = con.execute("""
        SELECT b.cohort_stay_id, TRY_CAST(l.labresultoffset AS DOUBLE) / 60.0 AS t, TRY_CAST(l.labresult AS DOUBLE) AS v
        FROM e_base b JOIN eicu.lab l ON l.patientunitstayid = b.cohort_stay_id
        WHERE LOWER(TRIM(COALESCE(l.labname, ''))) = 'creatinine'
          AND TRY_CAST(l.labresult AS DOUBLE) BETWEEN 0.1 AND 25.0
          AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -10080.0 AND 40320.0
    """).df()

    uo = con.execute("""
        SELECT b.cohort_stay_id, GREATEST(0.01, TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0) AS t,
               SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) AS ml
        FROM e_base b JOIN eicu.intakeOutput io ON io.patientunitstayid = b.cohort_stay_id
        WHERE (LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
               OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
               OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%')
          AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) BETWEEN 0.0 AND 5000.0
          AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
          AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= 4320.0
        GROUP BY b.cohort_stay_id, TRY_CAST(io.intakeoutputoffset AS DOUBLE)
    """).df()

    wt = con.execute("""
        WITH inf AS (
            SELECT b.cohort_stay_id, AVG(TRY_CAST(i.patientweight AS DOUBLE)) AS w
            FROM e_base b JOIN eicu.infusionDrug i ON i.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(i.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND TRY_CAST(i.infusionoffset AS DOUBLE) <= 4320.0
            GROUP BY b.cohort_stay_id
        )
        SELECT b.cohort_stay_id,
               COALESCE(CASE WHEN b.adm_wt BETWEEN 25.0 AND 300.0 THEN b.adm_wt END, inf.w,
                        CASE WHEN b.gender = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg
        FROM e_base b LEFT JOIN inf ON b.cohort_stay_id = inf.cohort_stay_id
    """).df()
    return {"krt": krt, "scr": scr, "uo": uo, "wt": wt}


def _group_arrays(df: pd.DataFrame, cols: tuple[str, str]) -> dict[Any, tuple[np.ndarray, np.ndarray]]:
    if df.empty:
        return {}
    d = df.dropna(subset=list(cols)).sort_values(["cohort_stay_id", cols[0]], kind="mergesort")
    return {sid: (g[cols[0]].to_numpy(dtype=float), g[cols[1]].to_numpy(dtype=float)) for sid, g in d.groupby("cohort_stay_id", sort=False)}


def derive_strict_kdigo_v5(lock: pd.DataFrame, raw: dict[str, pd.DataFrame], hosp_end: pd.Series, tag: str) -> pd.DataFrame:
    scr_g = _group_arrays(raw["scr"], ("t", "v"))
    uo_g = _group_arrays(raw["uo"], ("t", "ml"))
    wt = raw["wt"].set_index("cohort_stay_id")
    rows = []
    empty = (np.array([], dtype=float), np.array([], dtype=float))
    ids = lock["cohort_stay_id"].to_numpy()
    he = hosp_end.to_numpy(dtype=float)
    for i, sid in enumerate(ids):
        if i and i % 2000 == 0:
            log(f"{tag}: strict KDIGO + 72h status progress {i}/{len(ids)}")
        st, sv = scr_g.get(sid, empty)
        bound = min(HORIZON_HR, he[i]) if np.isfinite(he[i]) else HORIZON_HR
        keep = (st <= 0.0) | (st <= bound)
        st, sv = st[keep], sv[keep]
        base, src = baseline_scr(st, sv)
        sc = scr_channel_v5(st, sv, base, 72.0)
        ut, um = uo_g.get(sid, empty)
        k72 = ut <= 72.0
        w = float(wt.loc[sid, "weight_kg"]) if sid in wt.index else float("nan")
        uc = uo_channel_v5(ut[k72], um[k72], w, 72)
        kd = combine_kdigo_v5(sc, uc)
        rows.append({
            "cohort_stay_id": sid, "base_scr_strict": base, "baseline_src_strict": src,
            "scr72_last": sc["scr_last_val"], "scr72_t_last": sc["scr_t_last"], "scr_eval": sc["scr_eval"],
            "uo_eval": uc["uo_eval"], "uo72_rate_mean": uc["uo_rate_mean"], "uo72_total_ml": uc["uo_total_ml"],
            "uo_hours_covered": uc["uo_hours_covered"], **kd,
        })
    return pd.DataFrame(rows)


def _cr(lm: float, ev: pd.Series, comps: list[pd.Series], at_risk: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    t1 = ev.where(ev.notna() & (ev > lm) & (ev <= HORIZON_HR), np.inf).to_numpy(dtype=float)
    tc = np.full(len(ev), np.inf)
    for c in comps:
        cc = c.where(c.notna() & (c > lm) & (c <= HORIZON_HR), np.inf).to_numpy(dtype=float)
        tc = np.minimum(tc, cc)
    tend = np.minimum(np.minimum(t1, tc), HORIZON_HR)
    stt = np.where((t1 <= tc) & np.isfinite(t1), 1, np.where(np.isfinite(tc), 2, 0))
    tm = np.maximum(0.05, tend - lm)
    ar = at_risk.to_numpy(dtype=bool)
    return np.where(ar, tm, np.nan), np.where(ar, stt, -1)


def build_risk_sets_v5(d: pd.DataFrame) -> pd.DataFrame:
    out = d.copy()
    icu_los = pd.to_numeric(out["icu_los_hours"], errors="coerce")
    dflag = pd.to_numeric(out["death_in_hosp"], errors="coerce").fillna(0).astype(int)
    t_death = pd.to_numeric(out["in_hosp_death_hr_from_icu"], errors="coerce").where(dflag == 1)
    eff_disch = pd.to_numeric(out["v3_eff_disch_hr"], errors="coerce")
    alive_disch = eff_disch.where(dflag == 0)
    icu_death = t_death.where(t_death.notna() & (t_death <= icu_los + 1.0))
    icu_alive_exit = icu_los.where(icu_death.isna())
    krt_idx = pd.to_numeric(out["krt_idx_hr"], errors="coerce")
    krt_icu = pd.to_numeric(out["krt_icu_hr"], errors="coerce")
    krt_later = pd.to_numeric(out["krt_later_hr"], errors="coerce")
    icd_00 = pd.to_numeric(out["icd_after_icu_00_hr"], errors="coerce")
    icd_12 = pd.to_numeric(out["icd_after_icu_12_hr"], errors="coerce")
    icd_2359 = pd.to_numeric(out["icd_after_icu_2359_hr"], errors="coerce")
    crrt_ext = pd.concat([pd.to_numeric(out["crrt_idx_hr"], errors="coerce"),
                          pd.to_numeric(out["crrt_later_hr"], errors="coerce")], axis=1).min(axis=1)
    krt_pre = pd.concat([krt_idx, krt_later], axis=1).min(axis=1)
    out["hosp_end_hr"] = t_death.where(t_death.notna(), eff_disch)

    lm = 72.0
    alive = t_death.isna() | (t_death > lm)
    no_krt = krt_pre.isna() | (krt_pre > lm)
    a = (icu_los > lm) & alive & no_krt
    b = (eff_disch > lm) & alive & no_krt
    out["rsA72"] = a.astype(int)
    out["rsB72"] = b.astype(int)

    out["A72_tm"], out["A72_st"] = _cr(lm, krt_icu.where(krt_icu <= icu_los + 1e-6), [icu_death, icu_alive_exit], a)
    out["B72_tm_idx"], out["B72_st_idx"] = _cr(lm, krt_idx, [t_death, alive_disch], b)
    out["B72_tm_crrt"], out["B72_st_crrt"] = _cr(lm, crrt_ext, [t_death, alive_disch], b)

    # Extended capture under all 3 ICD chartdate clock imputations (00:00, 12:00 [primary], 23:59)
    for lbl, icd_col in (("icd00", icd_00), ("ext", icd_12), ("icd2359", icd_2359)):
        icd_use = icd_col.where(icd_col > lm)
        krt_ext = pd.concat([krt_idx, krt_later, icd_use], axis=1).min(axis=1)
        out[f"B72_tm_{lbl}"], out[f"B72_st_{lbl}"] = _cr(lm, krt_ext, [t_death, alive_disch], b)

    # Exact 228 vs 231 diagnostic columns (reproducing v4_01 krt28_ext = min(idx, later, icd_12) <= 672)
    krt_any_v4 = pd.concat([krt_idx, krt_later, icd_12], axis=1).min(axis=1)
    out["v4_krt28_ext"] = (krt_any_v4.notna() & (krt_any_v4 <= HORIZON_HR)).astype(int)
    out["krt_any_v4_hr"] = krt_any_v4
    out["t_death_hr"] = t_death
    out["alive_disch_hr"] = alive_disch
    out["hrs_since_last_scr_at72"] = 72.0 - pd.to_numeric(out["scr72_t_last"], errors="coerce")
    out["hrs_since_last_uo_end_at72"] = 72.0 - pd.to_numeric(out["recent_uo_end_hr"], errors="coerce")
    return out


# ----------------------------------------------------------------------------------------------
# Python-side Part 1 & Part 3 descriptive summaries (strictly masked!)
# ----------------------------------------------------------------------------------------------
def summarise_set_reconciliation(d: pd.DataFrame, is_eicu: bool) -> dict[str, Any]:
    a = d["rsA72"] == 1
    b = d["rsB72"] == 1
    ab = a & b
    a_only = a & ~b
    b_only = b & ~a
    assert int(a.sum()) == int(ab.sum() + a_only.sum())
    assert int(b.sum()) == int(ab.sum() + b_only.sum())

    eff_dis = pd.to_numeric(d["v3_eff_disch_hr"], errors="coerce")
    icu_los = pd.to_numeric(d["icu_los_hours"], errors="coerce")
    raw_dis = pd.to_numeric(d["raw_disch_hr"], errors="coerce")

    a_only_disch_le72 = a_only & eff_dis.notna() & (eff_dis <= 72.0)
    a_only_disch_lt_icu = a_only_disch_le72 & (eff_dis < icu_los)
    a_only_disch_na = a_only & eff_dis.isna()
    b_only_icu_le72 = b_only & icu_los.notna() & (icu_los <= 72.0)
    b_only_icu_na = b_only & icu_los.isna()

    out: dict[str, Any] = {
        "n_A_masked": mask_n(int(a.sum())),
        "n_B_masked": mask_n(int(b.sum())),
        "n_A_intersect_B_still_in_index_icu_masked": mask_n(int(ab.sum())),
        "n_A_minus_B_masked": mask_n(int(a_only.sum())),
        "n_B_minus_A_transferred_before_72h_masked": mask_n(int(b_only.sum())),
        "identity_check_A_eq_inter_plus_AminusB": bool(int(a.sum()) == int(ab.sum() + a_only.sum())),
        "identity_check_B_eq_inter_plus_BminusA": bool(int(b.sum()) == int(ab.sum() + b_only.sum())),
        "A_minus_B_reasons_masked": {
            "eff_disch_le_72h_while_icu_los_gt_72h": mask_n(int(a_only_disch_le72.sum())),
            "of_which_raw_hosp_dischtime_preceded_icu_outtime": mask_n(int(a_only_disch_lt_icu.sum())),
            "eff_disch_missing": mask_n(int(a_only_disch_na.sum())),
            "eff_disch_minus_icu_los_hr_med_iqr": med_iqr(eff_dis[a_only] - icu_los[a_only], 2),
            "raw_disch_hr_med_iqr": med_iqr(raw_dis[a_only], 2),
        },
        "B_minus_A_reasons_masked": {
            "icu_los_le_72h_genuine_early_transfer": mask_n(int(b_only_icu_le72.sum())),
            "icu_los_missing": mask_n(int(b_only_icu_na.sum())),
        },
    }

    # Exact 228 vs 231 reconciliation inside Risk Set B (primarily for MIMIC, also reported for eICU)
    db = d[b].copy()
    st_ext = db["B72_st_ext"] == 1
    k28 = db["v4_krt28_ext"] == 1
    diff_k28_only = k28 & ~st_ext
    diff_st_only = st_ext & ~k28

    icd12 = pd.to_numeric(db["icd_after_icu_12_hr"], errors="coerce")
    krt_idx = pd.to_numeric(db["krt_idx_hr"], errors="coerce")
    krt_lat = pd.to_numeric(db["krt_later_hr"], errors="coerce")
    td = pd.to_numeric(db["t_death_hr"], errors="coerce")
    ad = pd.to_numeric(db["alive_disch_hr"], errors="coerce")
    tc = pd.concat([td.where(td > 72.0), ad.where(ad > 72.0)], axis=1).min(axis=1)
    k_hr = pd.to_numeric(db["krt_any_v4_hr"], errors="coerce")

    r_pre72_icd = diff_k28_only & icd12.notna() & (icd12 <= 72.0) & (krt_idx.isna() | (krt_idx > 672.0)) & (krt_lat.isna() | (krt_lat > 672.0))
    r_after_comp = diff_k28_only & ~r_pre72_icd & k_hr.notna() & tc.notna() & (k_hr > tc)
    r_after_death = r_after_comp & td.notna() & (k_hr > td)
    r_after_disch = r_after_comp & ~r_after_death & ad.notna() & (k_hr > ad)
    r_other = diff_k28_only & ~r_pre72_icd & ~r_after_comp

    out["riskset_B_krt_228_vs_231_reconciliation"] = {
        "n_B72_st_ext_events_masked": mask_n(int(st_ext.sum())),
        "n_v4_krt28_ext_in_B72_masked": mask_n(int(k28.sum())),
        "n_in_both_masked": mask_n(int((st_ext & k28).sum())),
        "n_in_krt28_ext_only_not_B72_st_ext_masked": mask_n(int(diff_k28_only.sum())),
        "n_in_B72_st_ext_only_not_krt28_ext_masked": mask_n(int(diff_st_only.sum())),
        "diff_cause_breakdown_masked": {
            "pre_72h_post_icu_icd_dialysis_code_le_72h": mask_n(int(r_pre72_icd.sum())),
            "icd_or_krt_timestamp_after_competing_event_total": mask_n(int(r_after_comp.sum())),
            "of_which_after_in_hosp_death": mask_n(int(r_after_death.sum())),
            "of_which_after_alive_hosp_discharge": mask_n(int(r_after_disch.sum())),
            "other_timing_reason": mask_n(int(r_other.sum())),
        },
        "note": "Explains exact discrepancy between competing-risk post-72h KRT (st_ext==1, requiring t_krt > 72 and t_krt <= competing death/discharge) and 28-day renal-composite indicator (krt28_ext, min(idx, later, icd_12) <= 672 without >72h or <=competing filter).",
    }

    if not is_eicu:
        out["mimic_icd_chartdate_boundary_counts"] = {
            "stays_in_B72_with_icd_same_date_as_icu_out_masked": mask_n(int((db["n_icd_same_day_icu_out"] > 0).sum())),
            "B72_events_icd_00_00_masked": mask_n(int((db["B72_st_icd00"] == 1).sum())),
            "B72_events_icd_12_00_primary_masked": mask_n(int((db["B72_st_ext"] == 1).sum())),
            "B72_events_icd_23_59_masked": mask_n(int((db["B72_st_icd2359"] == 1).sum())),
        }

    # Unit type & calendar year distribution
    def _dist(series: pd.Series) -> dict[str, dict[str, Any]]:
        vc = series.fillna("Unknown").astype(str).value_counts()
        return {str(k): {"n_masked": mask_n(int(v)), "pct": pct_safe(int(v), len(series))} for k, v in vc.items()}

    out["calendar_year_and_unit_composition"] = {
        "n_trajectory_cohort_masked": mask_n(len(d)),
        "calendar_year_or_group_distribution": _dist(d["calendar_year_group"]),
        "icu_unit_type_distribution": _dist(d["unit_type_raw"]),
        "dedicated_cardiac_or_csicu_overall_n_masked": mask_n(int((d["is_cardiac_icu"] == 1).sum())),
        "dedicated_cardiac_or_csicu_overall_pct": pct_safe(int((d["is_cardiac_icu"] == 1).sum()), len(d)),
        "dedicated_cardiac_or_csicu_in_A72_n_masked": mask_n(int((a & (d["is_cardiac_icu"] == 1)).sum())),
        "dedicated_cardiac_or_csicu_in_A72_pct": pct_safe(int((a & (d["is_cardiac_icu"] == 1)).sum()), int(a.sum())),
    }
    return out


def summarise_status72_and_pathways(d: pd.DataFrame) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for rs_lbl, rs_col in (("riskset_A", "rsA72"), ("riskset_B", "rsB72")):
        s3 = d[(d[rs_col] == 1) & (d["kd72s"] == 3.0)].copy()
        s2 = d[(d[rs_col] == 1) & (d["kd72s"] == 2.0)].copy()
        pw_dirs = ["uo_only", "scr_only", "both", "scr_stage_uo_not_assessable", "uo_stage_scr_not_assessable"]
        pw_tab = {}
        for stg_lbl, sub in (("stage_2", s2), ("stage_3", s3)):
            pw_tab[stg_lbl] = {
                p: {
                    "n_masked": mask_n(int((sub["kd72s_pathway_dir"] == p).sum())),
                    "pct_of_stage": pct_safe(int((sub["kd72s_pathway_dir"] == p).sum()), len(sub)),
                } for p in pw_dirs
            }
        # 4-category status_at_72h diagnostics in Stage 3
        st_diag = {}
        for lv in STATUS72_LEVELS:
            sub = s3[s3["status_at_72h"] == lv]
            st_diag[lv] = {
                "n_masked": mask_n(len(sub)),
                "pct_of_stage3": pct_safe(len(sub), len(s3)),
                "hrs_since_last_scr_at72_med_iqr": med_iqr(sub["hrs_since_last_scr_at72"], 1),
                "recent_scr_48_72_coverage_pct": pct_safe(int((sub["recent_scr_eval_48_72"] == 1).sum()), len(sub)),
                "recent_uo_60_72_coverage_pct": pct_safe(int((sub["recent_uo_eval_60_72"] == 1).sum()), len(sub)),
                "recent_uo_12h_60_72_coverage_pct": pct_safe(int((sub["recent_uo_12h_eval_60_72"] == 1).sum()), len(sub)),
            }
            if lv == "no_measurable_aki_at_72h":
                st_diag[lv]["both_channels_stage0_n_masked"] = mask_n(int((sub["status_at_72h_no_aki_detail"] == "both_channels_stage0").sum()))
                st_diag[lv]["single_channel_stage0_n_masked"] = mask_n(int((sub["status_at_72h_no_aki_detail"] == "single_assessable_channel_stage0").sum()))
        leg_lbl = np.where(s3["kd72s_persistent_legacy"] == 1.0, "legacy_persistent_at_72h",
                  np.where(s3["kd72s_persistent_legacy"] == 0.0, "legacy_recovered_by_72h", "legacy_na"))
        trans = crosstab_masked(leg_lbl, s3["status_at_72h"], ["legacy_persistent_at_72h", "legacy_recovered_by_72h"], STATUS72_LEVELS)
        out[rs_lbl] = {
            "directional_pathway_counts_masked": pw_tab,
            "stage3_status_at_72h_diagnostics": st_diag,
            "legacy_persist_to_new_4status_transition_stage3_masked": trans,
        }
    return out


def summarise_eicu_hospital_overlap(d: pd.DataFrame) -> dict[str, Any]:
    h = d.groupby("hospitalid", as_index=False).agg(
        pos_intake_cov=("pos_intake_cov", "first"),
        tx_cov=("tx_cov", "first"),
        n_total=("cohort_stay_id", "count"),
        n_A72=("rsA72", "sum"),
        n_B72=("rsB72", "sum"),
    )
    pi0 = h["pos_intake_cov"].fillna(0.0) <= 0.0
    tx0 = h["tx_cov"].fillna(0.0) <= 0.0
    tx_lt80 = h["tx_cov"].fillna(0.0) < 0.80
    return {
        "n_total_hospitals": int(len(h)),
        "n_hospitals_pos_intake_0pct_masked": mask_n(int(pi0.sum())),
        "n_hospitals_tx_cov_0pct_masked": mask_n(int(tx0.sum())),
        "n_hospitals_tx_cov_lt80pct_masked": mask_n(int(tx_lt80.sum())),
        "overlap_pos_intake_0pct_and_tx_cov_0pct_hospitals_masked": mask_n(int((pi0 & tx0).sum())),
        "overlap_pos_intake_0pct_and_tx_cov_0pct_patients_A72_masked": mask_n(int(h.loc[pi0 & tx0, "n_A72"].sum())),
        "overlap_pos_intake_0pct_and_tx_cov_0pct_patients_B72_masked": mask_n(int(h.loc[pi0 & tx0, "n_B72"].sum())),
        "overlap_pos_intake_0pct_and_tx_cov_lt80pct_hospitals_masked": mask_n(int((pi0 & tx_lt80).sum())),
        "pos_intake_0pct_but_tx_cov_ge80pct_hospitals_masked": mask_n(int((pi0 & ~tx_lt80).sum())),
    }


def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v5_final"))
    ap.add_argument("--n-boot", type=int, default=None)
    ap.add_argument("--cores", type=int, default=None)
    args = ap.parse_args(argv)
    n_boot = args.n_boot if args.n_boot is not None else (40 if args.mode == "mock" else 1000)
    cores = args.cores if args.cores is not None else (2 if args.mode == "mock" else 8)
    log(f"Starting v5_01 (mode={args.mode}, n_boot={n_boot}, cores={cores})")

    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    lock_dir = proc / "v3_unified"
    m_lock = pd.read_parquet(lock_dir / "mimic_v3_locked.parquet")
    e_lock = pd.read_parquet(lock_dir / "eicu_v3_locked.parquet")
    e_hattrs = pd.read_parquet(lock_dir / "eicu_hospital_attrs.parquet")
    ab_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v3_ablation_models.rds"
    if not ab_rds.is_file():
        raise FileNotFoundError(f"Required frozen 1-marker bundle missing: {ab_rds}")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(cores, 8))};")
    m_raw = extract_mimic_raw_v5(con, m_dir, m_lock)
    e_raw = extract_eicu_raw_v5(con, e_dir, e_lock)
    con.close()
    log(f"Raw extraction done: MIMIC SCr={len(m_raw['scr'])}, UO={len(m_raw['uo'])}; eICU SCr={len(e_raw['scr'])}, UO={len(e_raw['uo'])}")

    analysis = {}
    py_summaries: dict[str, Any] = {}
    eicu_hosp_overlap: dict[str, Any] = {}
    for tag, lock, raw, is_e in (("mimic", m_lock, m_raw, False), ("eicu", e_lock, e_raw, True)):
        d = lock.merge(raw["krt"], on="cohort_stay_id", how="left")
        if is_e:
            raw_h = pd.to_numeric(d["raw_hospital"], errors="coerce")
            lock_h = pd.to_numeric(d["hospitalid"], errors="coerce")
            d["hospitalid"] = raw_h.where(raw_h.notna(), lock_h)
            # Ensure pos_intake_cov and tx_cov come cleanly from eicu_hospital_attrs by hospitalid
            ha = e_hattrs[["hospitalid", "tx_cov", "pos_intake_cov"]].drop_duplicates("hospitalid").copy()
            ha["hospitalid"] = pd.to_numeric(ha["hospitalid"], errors="coerce")
            d = d.drop(columns=[c for c in ("tx_cov", "pos_intake_cov") if c in d.columns]).merge(ha, on="hospitalid", how="left")
            d["pos_intake_cov"] = pd.to_numeric(d["pos_intake_cov"], errors="coerce").fillna(0.0)
            d["tx_cov"] = pd.to_numeric(d["tx_cov"], errors="coerce").fillna(0.0)
        dflag = pd.to_numeric(d["death_in_hosp"], errors="coerce").fillna(0).astype(int)
        t_death = pd.to_numeric(d["in_hosp_death_hr_from_icu"], errors="coerce").where(dflag == 1)
        hosp_end = t_death.where(t_death.notna(), pd.to_numeric(d["v3_eff_disch_hr"], errors="coerce"))
        kd = derive_strict_kdigo_v5(d, raw, hosp_end, tag)
        d = d.merge(kd, on="cohort_stay_id", how="left")
        d = build_risk_sets_v5(d)
        d["cohort"] = tag
        py_summaries[tag] = {
            "set_reconciliation_and_composition": summarise_set_reconciliation(d, is_e),
            "status72_and_directional_pathways": summarise_status72_and_pathways(d),
        }
        if is_e:
            eicu_hosp_overlap = summarise_eicu_hospital_overlap(d)
        analysis[tag] = d
        log(f"{tag}: A72={int(d['rsA72'].sum())}, B72={int(d['rsB72'].sum())}, A∩B={int(((d['rsA72']==1)&(d['rsB72']==1)).sum())}, A\\B={int(((d['rsA72']==1)&(d['rsB72']==0)).sum())}")

    keep_cols = [
        "cohort", "cohort_stay_id", "traj_class", "age_years", "gender", "baseline_ckd_flag", "has_cardiogenic_shock",
        "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0", "icu_los_hours", "is_cardiac_icu",
        "kd72s", "kd72s_strict_anuria", "kd72s_scr_only", "kd72s_uo_only", "kd72s_pathway_legacy", "kd72s_pathway_dir",
        "kd72s_persistent_legacy", "status_at_72h", "current_aki_stage_72h", "recent_scr_eval_48_72", "recent_uo_eval_60_72",
        "baseline_src_strict", "base_scr_strict", "scr72_last", "uo72_rate_mean", "scr_eval", "uo_eval",
        "rsA72", "A72_tm", "A72_st", "rsB72", "B72_tm_idx", "B72_st_idx", "B72_tm_ext", "B72_st_ext",
        "B72_tm_icd00", "B72_st_icd00", "B72_tm_icd2359", "B72_st_icd2359", "B72_tm_crrt", "B72_st_crrt",
    ]
    tmp = Path(tempfile.mkdtemp(prefix="v5_01_"))
    os.chmod(tmp, stat.S_IRWXU)
    try:
        frames = []
        for tag, d in analysis.items():
            dd = d.copy()
            for opt in ("hospitalid", "tx_cov", "pos_intake_cov"):
                if opt not in dd.columns:
                    dd[opt] = np.nan
            frames.append(dd[keep_cols + ["hospitalid", "tx_cov", "pos_intake_cov"]])
        ana = pd.concat(frames, ignore_index=True)
        str_cols = {"cohort", "gender", "kd72s_pathway_legacy", "kd72s_pathway_dir", "status_at_72h", "baseline_src_strict"}
        for c in ana.columns:
            if c in str_cols:
                ana[c] = ana[c].astype(str)
            else:
                ana[c] = pd.to_numeric(ana[c], errors="coerce").astype(float)
        ana_pq = tmp / "v5_01_analysis.parquet"
        ana.to_parquet(ana_pq, index=False)
        reg_json = tmp / "v5_01_reg.json"
        cmd = [
            find_rscript(), str(R_HELPER),
            "--mode", args.mode,
            "--analysis-pq", str(ana_pq),
            "--ts-mimic", str(proc / "mimic" / "timeseries_72h_long.parquet"),
            "--ts-eicu", str(proc / "eicu" / "timeseries_72h_long.parquet"),
            "--ablation-rds", str(ab_rds),
            "--out-json", str(reg_json),
            "--n-boot", str(n_boot),
            "--cores", str(cores),
        ]
        log("Launching v5_01_stats.R ...")
        rc = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False).returncode
        if rc != 0:
            raise RuntimeError(f"v5_01_stats.R failed with exit code {rc}")
        r_res = json.loads(reg_json.read_text(encoding="utf-8"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    payload = {
        "audit_id": "v5_01_core_revisions",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "n_boot": n_boot,
        "elapsed_sec": round(time.time() - t0, 1),
        "privacy_guard": {
            "individual_rows_exported": False,
            "small_cell_threshold": SMALL_CELL,
            "extrema_excluded": True,
            "temp_dir_destroyed": not tmp.exists(),
        },
        "part1_boundary_reconciliation_and_composition": {
            "mimic_iv": py_summaries["mimic"]["set_reconciliation_and_composition"],
            "eicu_crd": py_summaries["eicu"]["set_reconciliation_and_composition"],
            "mimic_icd_chartdate_sensitivity_regression_and_ard": r_res["mimic_icd_chartdate_sensitivity"],
            "dedicated_cardiac_icu_subset_analysis": r_res["dedicated_cardiac_icu_subsets"],
        },
        "part2_pathway_standardised_ard_and_simple_rule": {
            "directional_pathway_counts": {
                "mimic_iv": py_summaries["mimic"]["status72_and_directional_pathways"],
                "eicu_crd": py_summaries["eicu"]["status72_and_directional_pathways"],
            },
            "directional_pathway_cif_ard": r_res["directional_pathway_cif_ard"],
            "stage3_pathway_standardised_ard_and_interaction": r_res["stage3_pathway_standardised_ard"],
            "stage3_simple_rule_vs_class3_and_m_raw_all": r_res["stage3_simple_rule_comparison"],
        },
        "part3_rebuilt_status_at_72h_stage3": r_res["status_at_72h_cif_ard"],
        "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation": r_res["benchmark_72h_v5"],
        "part5_eicu_pos_intake_locked_and_cluster_cis": {
            "eicu_hospital_overlap_pos_intake_vs_tx_cov": eicu_hosp_overlap,
            "eicu_positive_intake_3strata_locked_AB": r_res["eicu_positive_intake_locked_AB"],
            "eicu_sensitivity_cluster_cis": r_res["eicu_sensitivity_cluster_cis"],
        },
        "method_notes": r_res["method_notes"],
    }
    assert_no_forbidden_keys(payload)
    out_file = outdir / "v5_01_core_revisions.json"
    out_file.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    log(f"Completed v5_01 in {payload['elapsed_sec']} s -> {out_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
