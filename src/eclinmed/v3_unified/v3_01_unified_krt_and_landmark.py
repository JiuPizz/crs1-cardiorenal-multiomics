#!/usr/bin/env python3
"""v3_01_unified_krt_and_landmark.py

Single Source of Truth (Script 1 of 4) for final peer-review re-computation:
  1. Reconciles the eICU 7,616/109 vs 7,604/110 discrepancy across the 2x2 grid of
     KRT dictionaries (audit_01 vs audit_round2_prep + unified v3 dictionary) x
     discharge-time rules (strict non-missing hosp_disch_hr vs fallback to icu_los_hours),
     outputting anonymized migration matrices and exact missing raw timestamp fields.
  2. Locks ONE authoritative primary KRT endpoint (first definite acute KRT <= 672 h)
     and ONE locked 48h & 72h at-risk table saved to
     `data/processed/<mode>/v3_unified/{mimic,eicu}_v3_locked.parquet` (gitignored)
     for verbatim reuse by Scripts 2 and 3.
  3. Recomputes unified MAKE-28 (incidence, 3 components, pure-renal composite, adjusted RR,
     last-SCr evaluability & missingness breakdown) on the exact locked 72h at-risk set.
  4. Audits ICU-stay vs hospital-stay observation boundaries (in-ICU vs ward at 48h/72h,
     multi-ICU-stay hospitalization rate, eICU hospital funnel & treatment-table coverage,
     index-ICU-only KRT, still-in-ICU subset, strict CRRT, high-treatment-coverage centers).
  5. Audits CKD stage 3-4 vs unspecified CKD and locks ONE 7-covariate US primary adjustment
     matrix (age/10yr, male, CKD, shock, imputed lactate, lactate missing indicator,
     baseline non-renal SOFA) used identically for Fine-Gray point estimates AND eICU
     1,000-replicate hospital-cluster bootstrap CIs (with 6-cov no-shock sensitivity).

Strict privacy:
  - Read-only on raw databases; never modifies existing scripts or touches
    `/Users/z/Desktop/private_hospital_data/`.
  - All counts 1-9 masked as "<10" in JSON output; zero patient IDs, timestamps, or extrema.
"""

from __future__ import annotations

import argparse
import json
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
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

SMALL_CELL = 10
R_HELPER = Path(__file__).resolve().parent / "v3_01_landmark_reg.R"
HORIZON_HR = 672.0


def log(msg: str) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] [v3_01] {msg}", flush=True)


def mask_n(n: int) -> int | str:
    n_i = int(n)
    return f"<{SMALL_CELL}" if 0 < n_i < SMALL_CELL else n_i


def pct_safe(num: int, den: int, digits: int = 2) -> float | None:
    if den <= 0:
        return None
    if 0 < num < SMALL_CELL:
        return None
    return round(100.0 * num / den, digits)


def med_iqr(arr: np.ndarray, digits: int = 2) -> dict[str, Any]:
    v = arr[np.isfinite(arr)]
    n = int(len(v))
    if n < SMALL_CELL:
        return {"n_masked": mask_n(n), "median": None, "q25": None, "q75": None, "note": "suppressed (<10)"}
    q25, q50, q75 = np.quantile(v, [0.25, 0.50, 0.75])
    return {
        "n_masked": mask_n(n),
        "median": round(float(q50), digits),
        "q25": round(float(q25), digits),
        "q75": round(float(q75), digits),
    }


def resolve_dirs(mode: str, env_file: Path | None) -> tuple[Path, Path]:
    ef = env_file or (REPO_ROOT / (".env.mock" if mode == "mock" else ".env"))
    if not ef.is_file():
        raise FileNotFoundError(f"Env file not found: {ef}")
    vals = dotenv_values(ef)
    m_raw, e_raw = vals.get("MIMIC_DIR"), vals.get("EICU_DIR")
    if not m_raw or not e_raw:
        raise ValueError(f"MIMIC_DIR / EICU_DIR missing in {ef}")
    m_dir = Path(m_raw) if Path(m_raw).is_absolute() else (REPO_ROOT / m_raw)
    e_dir = Path(e_raw) if Path(e_raw).is_absolute() else (REPO_ROOT / e_raw)
    if mode == "mock" and ("mimic-iv-3.1" in str(m_dir) or "eicu数据库" in str(e_dir)):
        raise RuntimeError("PRIVACY GUARD: mock mode refused real database directory.")
    return m_dir, e_dir


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def assert_no_forbidden_keys(obj: Any) -> None:
    forbidden = {
        "min", "max", "minimum", "maximum",
        "subject_id", "hadm_id", "stay_id", "cohort_stay_id",
        "patientunitstayid", "uniquepid", "hospitalid", "patient_id",
    }

    def _walk(node: Any) -> None:
        if isinstance(node, dict):
            bad = forbidden.intersection(node.keys())
            if bad:
                raise RuntimeError(f"PRIVACY GUARD blocked forbidden keys: {sorted(bad)}")
            for v in node.values():
                _walk(v)
        elif isinstance(node, list):
            for el in node:
                _walk(el)

    _walk(obj)


def _evaluate_landmark_cell(
    df: pd.DataFrame,
    krt_col: str,
    disch_rule: str,
    landmark_hr: float = 72.0,
) -> tuple[dict[str, Any], pd.Series]:
    """Evaluate 72h landmark disposition for a (KRT dictionary, discharge rule) pair.

    Returns (anonymized summary dict, categorical state series per row for migration matrix).
    """
    n_tot = len(df)
    krt = pd.to_numeric(df[krt_col], errors="coerce")
    dth_flag = pd.to_numeric(df["death_in_hosp"], errors="coerce").fillna(0).astype(int)
    dth_hr = pd.to_numeric(df["in_hosp_death_hr_from_icu"], errors="coerce")
    raw_disch = pd.to_numeric(df["hosp_disch_hr_from_icu"], errors="coerce")
    icu_los = pd.to_numeric(df["icu_los_hours"], errors="coerce")

    if disch_rule == "strict_non_missing":
        eff_disch = raw_disch
        has_disch = raw_disch.notna()
    elif disch_rule == "fallback_icu_los":
        eff_disch = raw_disch.where(raw_disch.notna() & (raw_disch > 0.0), icu_los)
        eff_disch = eff_disch.fillna(HORIZON_HR)
        has_disch = pd.Series(True, index=df.index)
    else:
        raise ValueError(f"Unknown disch_rule: {disch_rule}")

    t_death = dth_hr.where(dth_flag == 1, np.nan)
    t_exit = np.minimum(t_death.fillna(np.inf), eff_disch.fillna(np.inf))

    early_krt = krt.notna() & (krt <= landmark_hr)
    missing_disch = ~has_disch
    early_death = (~missing_disch) & t_death.notna() & (t_death <= landmark_hr)
    early_disch = (~missing_disch) & (~early_death) & (eff_disch <= landmark_hr)

    # Hierarchical exclusion label for migration clarity
    state = pd.Series("at_risk_72h", index=df.index, dtype="object")
    state = state.where(~early_disch, "excl_disch_le72h")
    state = state.where(~early_death, "excl_death_le72h")
    state = state.where(~missing_disch, "excl_missing_disch")
    state = state.where(~early_krt, "excl_early_krt_le72h")

    at_risk = (state == "at_risk_72h")
    # Verify exact equivalence with landmark inclusion criteria
    at_risk_check = (
        has_disch
        & (eff_disch > landmark_hr)
        & (t_death.isna() | (t_death > landmark_hr))
        & (krt.isna() | (krt > landmark_hr))
    )
    assert bool((at_risk == at_risk_check).all()), "Landmark state logic mismatch"

    sub = df[at_risk]
    s_krt = krt[at_risk]
    s_dth = t_death[at_risk]
    s_dis = eff_disch[at_risk]
    s_dflag = dth_flag[at_risk]

    krt_28 = s_krt.notna() & (s_krt > landmark_hr) & (s_krt <= HORIZON_HR)
    krt_gt28 = s_krt.notna() & (s_krt > HORIZON_HR)
    dth_28 = s_dth.notna() & (s_dth > landmark_hr) & (s_dth <= HORIZON_HR)
    dis_28 = (s_dflag == 0) & s_dis.notna() & (s_dis > landmark_hr) & (s_dis <= HORIZON_HR)

    t1 = s_krt.where(krt_28, np.inf)
    t2 = s_dth.where(dth_28, np.inf)
    t3 = s_dis.where(dis_28, np.inf)

    ev_krt = (t1 <= t2) & (t1 <= t3) & (t1 <= HORIZON_HR)
    ev_death = (~ev_krt) & (t2 <= t3) & (t2 <= HORIZON_HR)
    ev_disch = (~ev_krt) & (~ev_death) & (t3 <= HORIZON_HR)
    ev_cens = (~ev_krt) & (~ev_death) & (~ev_disch)

    # Refined state including post-72h outcomes for migration matrix
    full_state = state.copy()
    full_state.loc[sub.index[ev_krt]] = "lm72_post72_krt_28d"
    full_state.loc[sub.index[ev_death]] = "lm72_comp_death_28d"
    full_state.loc[sub.index[ev_disch]] = "lm72_comp_alive_disch_28d"
    full_state.loc[sub.index[ev_cens]] = "lm72_admin_censored_28d"

    summary = {
        "n_total_masked": mask_n(n_tot),
        "n_excl_early_krt_le72h_masked": mask_n(int((state == "excl_early_krt_le72h").sum())),
        "n_excl_missing_disch_masked": mask_n(int((state == "excl_missing_disch").sum())),
        "n_excl_death_le72h_masked": mask_n(int((state == "excl_death_le72h").sum())),
        "n_excl_alive_disch_le72h_masked": mask_n(int((state == "excl_disch_le72h").sum())),
        "n_at_risk_72h_masked": mask_n(int(at_risk.sum())),
        "n_post72_krt_le672h_masked": mask_n(int(ev_krt.sum())),
        "n_post72_krt_gt672h_masked": mask_n(int(krt_gt28.sum())),
        "n_comp_death_28d_masked": mask_n(int(ev_death.sum())),
        "n_comp_alive_disch_28d_masked": mask_n(int(ev_disch.sum())),
        "n_admin_censored_28d_masked": mask_n(int(ev_cens.sum())),
    }
    return summary, full_state


def _migration_matrix(s_from: pd.Series, s_to: pd.Series) -> dict[str, Any]:
    ct = pd.crosstab(s_from, s_to)
    rows: list[dict[str, Any]] = []
    n_changed = int((s_from != s_to).sum())
    for r_lbl in ct.index:
        for c_lbl in ct.columns:
            cnt = int(ct.loc[r_lbl, c_lbl])
            if cnt > 0 and r_lbl != c_lbl:
                rows.append({"from_state": str(r_lbl), "to_state": str(c_lbl), "n_masked": mask_n(cnt)})
    full_tbl: dict[str, dict[str, int | str]] = {}
    for r_lbl in ct.index:
        full_tbl[str(r_lbl)] = {str(c_lbl): mask_n(int(ct.loc[r_lbl, c_lbl])) for c_lbl in ct.columns}
    return {
        "n_total_migrated_masked": mask_n(n_changed),
        "non_diagonal_transitions": rows,
        "full_crosstab_masked": full_tbl,
    }


def _build_locked_columns(df: pd.DataFrame, krt_col: str, strict_crrt_col: str, icu_krt_col: str) -> pd.DataFrame:
    """Attach authoritative locked 48h & 72h at-risk flags, competing-risk times/statuses,
    and unified 28d MAKE-28 columns."""
    out = df.copy()
    krt = pd.to_numeric(out[krt_col], errors="coerce")
    scrrt = pd.to_numeric(out[strict_crrt_col], errors="coerce")
    ikrt = pd.to_numeric(out[icu_krt_col], errors="coerce")
    dth_flag = pd.to_numeric(out["death_in_hosp"], errors="coerce").fillna(0).astype(int)
    dth_hr = pd.to_numeric(out["in_hosp_death_hr_from_icu"], errors="coerce")
    raw_disch = pd.to_numeric(out["hosp_disch_hr_from_icu"], errors="coerce")
    icu_los = pd.to_numeric(out["icu_los_hours"], errors="coerce")

    # Authoritative locked observation end hour: prefer valid hosp_disch_hr_from_icu;
    # fall back to icu_los_hours if missing/non-positive (never drops alive stays).
    eff_disch = raw_disch.where(raw_disch.notna() & (raw_disch > 0.0), icu_los)
    eff_disch = eff_disch.fillna(HORIZON_HR)
    t_death = dth_hr.where(dth_flag == 1, np.nan)
    hosp_end = t_death.where(t_death.notna(), eff_disch)

    out["v3_eff_disch_hr"] = eff_disch
    out["v3_hosp_end_hr"] = hosp_end
    out["v3_acute_krt_onset_hr"] = krt
    out["v3_strict_crrt_onset_hr"] = scrrt
    out["v3_icu_only_krt_onset_hr"] = ikrt

    for lm_hr, tag in [(48.0, "48"), (72.0, "72")]:
        at_risk = (
            (eff_disch > lm_hr)
            & (t_death.isna() | (t_death > lm_hr))
            & (krt.isna() | (krt > lm_hr))
        )
        out[f"v3_lm{tag}_at_risk"] = at_risk.astype(int)

        # Primary 28d definite acute KRT (<= 672h), dual competing (death + alive discharge)
        k1 = krt.notna() & (krt > lm_hr) & (krt <= HORIZON_HR)
        k2 = t_death.notna() & (t_death > lm_hr) & (t_death <= HORIZON_HR)
        k3 = (dth_flag == 0) & eff_disch.notna() & (eff_disch > lm_hr) & (eff_disch <= HORIZON_HR)
        t1 = krt.where(k1, np.inf)
        t2 = t_death.where(k2, np.inf)
        t3 = eff_disch.where(k3, np.inf)

        t_ev_dual = np.minimum(np.minimum(t1, t2), np.minimum(t3, HORIZON_HR))
        st_dual = np.where((t1 <= t2) & (t1 <= t3) & (t1 <= HORIZON_HR), 1,
                  np.where((t2 <= t3) & (t2 <= HORIZON_HR), 2,
                  np.where(t3 <= HORIZON_HR, 2, 0)))
        # Death-only competing (alive discharge censored at discharge time)
        t_ev_dth = np.minimum(np.minimum(t1, t2), np.minimum(eff_disch, HORIZON_HR))
        st_dth = np.where((t1 <= t2) & (t1 <= HORIZON_HR), 1,
                 np.where(t2 <= HORIZON_HR, 2, 0))

        out[f"v3_lm{tag}_krt28_ev"] = (st_dual == 1).astype(int)
        out[f"v3_lm{tag}_tm_dual"] = np.maximum(0.05, t_ev_dual - lm_hr)
        out[f"v3_lm{tag}_st_dual"] = st_dual.astype(int)
        out[f"v3_lm{tag}_tm_death_comp"] = np.maximum(0.05, t_ev_dth - lm_hr)
        out[f"v3_lm{tag}_st_death_comp"] = st_dth.astype(int)

        # Strict CRRT sensitivity on its own matched at-risk set
        at_risk_sc = (
            (eff_disch > lm_hr)
            & (t_death.isna() | (t_death > lm_hr))
            & (scrrt.isna() | (scrrt > lm_hr))
        )
        out[f"v3_lm{tag}_strict_crrt_at_risk"] = at_risk_sc.astype(int)
        ks1 = scrrt.notna() & (scrrt > lm_hr) & (scrrt <= HORIZON_HR)
        ts1 = scrrt.where(ks1, np.inf)
        t_ev_sc = np.minimum(np.minimum(ts1, t2), np.minimum(t3, HORIZON_HR))
        st_sc = np.where((ts1 <= t2) & (ts1 <= t3) & (ts1 <= HORIZON_HR), 1,
                np.where((t2 <= t3) & (t2 <= HORIZON_HR), 2,
                np.where(t3 <= HORIZON_HR, 2, 0)))
        out[f"v3_lm{tag}_strict_crrt_tm_dual"] = np.maximum(0.05, t_ev_sc - lm_hr)
        out[f"v3_lm{tag}_strict_crrt_st_dual"] = st_sc.astype(int)

        # Index-ICU-only first KRT sensitivity (alive ICU discharge also competing!)
        at_risk_icu = (
            (icu_los > lm_hr)
            & (t_death.isna() | (t_death > lm_hr))
            & (ikrt.isna() | (ikrt > lm_hr))
        )
        out[f"v3_lm{tag}_icu_only_at_risk"] = at_risk_icu.astype(int)
        icu_cap = np.minimum(icu_los, HORIZON_HR)
        ki1 = ikrt.notna() & (ikrt > lm_hr) & (ikrt <= icu_cap)
        ki2 = t_death.notna() & (t_death > lm_hr) & (t_death <= icu_cap)
        ki3 = (icu_los > lm_hr) & (icu_los <= HORIZON_HR) & (~ki2)
        ti1 = ikrt.where(ki1, np.inf)
        ti2 = t_death.where(ki2, np.inf)
        ti3 = icu_los.where(ki3, np.inf)
        t_ev_icu = np.minimum(np.minimum(ti1, ti2), np.minimum(ti3, HORIZON_HR))
        st_icu = np.where((ti1 <= ti2) & (ti1 <= ti3) & (ti1 <= HORIZON_HR), 1,
                 np.where((ti2 <= ti3) & (ti2 <= HORIZON_HR), 2,
                 np.where(ti3 <= HORIZON_HR, 2, 0)))
        out[f"v3_lm{tag}_icu_only_tm_dual"] = np.maximum(0.05, t_ev_icu - lm_hr)
        out[f"v3_lm{tag}_icu_only_st_dual"] = st_icu.astype(int)

    # Unified 28d MAKE-28 (strictly <= 672h for all 3 components)
    d28 = ((dth_flag == 1) & t_death.notna() & (t_death <= HORIZON_HR)).astype(int)
    krt28 = (krt.notna() & (krt <= HORIZON_HR)).astype(int)
    b_scr = pd.to_numeric(out["baseline_scr_mg_dl"], errors="coerce")
    l_scr = pd.to_numeric(out["last_hosp_scr_28d_mg_dl"], errors="coerce")
    scr_eval = (b_scr.notna() & (b_scr > 0.0) & l_scr.notna()).astype(int)
    scr2x = ((scr_eval == 1) & (l_scr >= 2.0 * b_scr)).astype(int)

    out["v3_death_in_hosp_28d"] = d28
    out["v3_krt_28d"] = krt28
    out["v3_last_scr_evaluable"] = scr_eval
    out["v3_persistent_scr_2x_28d"] = scr2x
    out["v3_make28_28d"] = ((d28 == 1) | (krt28 == 1) | (scr2x == 1)).astype(int)
    out["v3_pure_renal_28d"] = ((krt28 == 1) | (scr2x == 1)).astype(int)

    # Observation boundary indicators
    out["v3_in_index_icu_at_48h"] = ((icu_los > 48.0) & (out["v3_lm48_at_risk"] == 1)).astype(int)
    out["v3_in_ward_at_48h"] = ((icu_los <= 48.0) & (out["v3_lm48_at_risk"] == 1)).astype(int)
    out["v3_in_index_icu_at_72h"] = ((icu_los > 72.0) & (out["v3_lm72_at_risk"] == 1)).astype(int)
    out["v3_in_ward_at_72h"] = ((icu_los <= 72.0) & (out["v3_lm72_at_risk"] == 1)).astype(int)

    return out


def _make28_and_ckd_audit(df: pd.DataFrame) -> dict[str, Any]:
    """Unified MAKE-28 breakdown (overall & locked 72h landmark) + CKD definition audit."""
    def _mk_block(sub: pd.DataFrame) -> dict[str, Any]:
        n = len(sub)
        mk = (sub["v3_make28_28d"] == 1)
        d28 = (sub["v3_death_in_hosp_28d"] == 1)
        k28 = (sub["v3_krt_28d"] == 1)
        s2x = (sub["v3_persistent_scr_2x_28d"] == 1)
        pr = (sub["v3_pure_renal_28d"] == 1)
        ev_scr = (sub["v3_last_scr_evaluable"] == 1)
        n_mk = int(mk.sum())
        n_miss_scr = int((~ev_scr).sum())
        n_miss_base = int(pd.to_numeric(sub["baseline_scr_mg_dl"], errors="coerce").isna().sum())
        n_miss_last = int(pd.to_numeric(sub["last_hosp_scr_28d_mg_dl"], errors="coerce").isna().sum())
        n_miss_died = int((~ev_scr & d28).sum())
        n_miss_alive = int((~ev_scr & ~d28).sum())
        by_cls = {}
        for k in (1, 2, 3):
            dk = sub[sub["traj_class"] == k]
            nk = len(dk)
            mk_k = int((dk["v3_make28_28d"] == 1).sum())
            pr_k = int((dk["v3_pure_renal_28d"] == 1).sum())
            krt_k = int((dk["v3_krt_28d"] == 1).sum())
            d_k = int((dk["v3_death_in_hosp_28d"] == 1).sum())
            by_cls[f"Class_{k}"] = {
                "n_masked": mask_n(nk),
                "make28_n_masked": mask_n(mk_k),
                "make28_pct": pct_safe(mk_k, nk),
                "pure_renal_n_masked": mask_n(pr_k),
                "pure_renal_pct": pct_safe(pr_k, nk),
                "krt_28d_n_masked": mask_n(krt_k),
                "krt_28d_pct": pct_safe(krt_k, nk),
                "death_28d_n_masked": mask_n(d_k),
                "death_28d_pct": pct_safe(d_k, nk),
            }
        return {
            "n_masked": mask_n(n),
            "make28_n_masked": mask_n(n_mk),
            "make28_pct": pct_safe(n_mk, n),
            "component_death_28d_n_masked": mask_n(int(d28.sum())),
            "component_death_28d_share_of_make28_pct": pct_safe(int((mk & d28).sum()), n_mk),
            "component_krt_28d_n_masked": mask_n(int(k28.sum())),
            "component_krt_28d_share_of_make28_pct": pct_safe(int((mk & k28).sum()), n_mk),
            "component_persistent_scr_2x_n_masked": mask_n(int(s2x.sum())),
            "component_persistent_scr_2x_share_of_make28_pct": pct_safe(int((mk & s2x).sum()), n_mk),
            "pure_renal_composite_excl_death_n_masked": mask_n(int(pr.sum())),
            "pure_renal_composite_excl_death_pct": pct_safe(int(pr.sum()), n),
            "non_death_only_make28_n_masked": mask_n(int((mk & ~d28).sum())),
            "last_scr_evaluability": {
                "evaluable_n_masked": mask_n(int(ev_scr.sum())),
                "evaluable_pct": pct_safe(int(ev_scr.sum()), n),
                "unassessable_total_n_masked": mask_n(n_miss_scr),
                "missing_baseline_scr_n_masked": mask_n(n_miss_base),
                "missing_last_scr_28d_n_masked": mask_n(n_miss_last),
                "unassessable_among_died_28d_n_masked": mask_n(n_miss_died),
                "unassessable_among_alive_disch_n_masked": mask_n(n_miss_alive),
                "note": "Unassessable last SCr (>=2x) coded as 0 in MAKE-28; patients who died within 28d are already captured by the death_28d component.",
            },
            "by_class": by_cls,
        }

    # CKD stage audit
    ckd_col = df["baseline_ckd_stage"].fillna("No_CKD").astype(str)
    n_all = len(df)
    n_ckd_all = int((pd.to_numeric(df["baseline_ckd_flag"], errors="coerce") == 1).sum())
    n_s3 = int((ckd_col == "CKD_Stage_3").sum())
    n_s4 = int((ckd_col == "CKD_Stage_4").sum())
    n_unspec = int((ckd_col == "CKD_Unspecified").sum())
    n_s34 = n_s3 + n_s4

    ckd_audit = {
        "n_cohort_masked": mask_n(n_all),
        "includes_unspecified_ckd_in_flag": bool(n_unspec > 0),
        "all_ckd_flag_n_masked": mask_n(n_ckd_all),
        "all_ckd_flag_pct": pct_safe(n_ckd_all, n_all),
        "staged_ckd_3_4_n_masked": mask_n(n_s34),
        "staged_ckd_3_4_pct_of_cohort": pct_safe(n_s34, n_all),
        "staged_ckd_3_4_share_of_all_ckd_pct": pct_safe(n_s34, n_ckd_all),
        "ckd_stage_3_n_masked": mask_n(n_s3),
        "ckd_stage_4_n_masked": mask_n(n_s4),
        "ckd_unspecified_n_masked": mask_n(n_unspec),
        "ckd_unspecified_pct_of_cohort": pct_safe(n_unspec, n_all),
        "ckd_unspecified_share_of_all_ckd_pct": pct_safe(n_unspec, n_ckd_all),
    }

    return {
        "overall_cohort": _mk_block(df),
        "locked_72h_landmark": _mk_block(df[df["v3_lm72_at_risk"] == 1]),
        "ckd_definition_audit": ckd_audit,
    }


def extract_mimic(con: duckdb.DuckDBPyConnection, mimic_dir: Path, traj_pq: Path) -> tuple[dict[str, Any], pd.DataFrame]:
    log("Scanning MIMIC-IV raw procedureevents / icustays / admissions...")
    for sub, tbl in [("icu", "icustays"), ("icu", "procedureevents"), ("hosp", "admissions")]:
        fpath, fmt = _resolve_table_file(mimic_dir / sub, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, f"mimic_{sub}", tbl, fpath, fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE m_traj AS SELECT * FROM read_parquet('{pq_esc}') WHERE traj_class IS NOT NULL;")

    df = con.execute(
        """
        WITH multi_icu AS (
            SELECT hadm_id, COUNT(*) AS n_icu_stays_in_hosp
            FROM mimic_icu.icustays
            GROUP BY hadm_id
        ),
        pe_post AS (
            SELECT
                t.cohort_stay_id,
                CAST(pe.itemid AS INTEGER) AS itemid,
                ROUND(date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(pe.starttime AS TIMESTAMP)) / 60.0, 3) AS onset_hr,
                CASE WHEN CAST(pe.starttime AS TIMESTAMP) <= CAST(icu.outtime AS TIMESTAMP) THEN 1 ELSE 0 END AS in_index_icu
            FROM m_traj t
            JOIN mimic_icu.icustays icu ON t.cohort_stay_id = icu.stay_id
            JOIN mimic_icu.procedureevents pe ON t.cohort_stay_id = pe.stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN (225802, 225803, 225805, 225809, 225441, 225436)
              AND CAST(pe.starttime AS TIMESTAMP) > CAST(icu.intime AS TIMESTAMP)
        ),
        agg AS (
            SELECT
                cohort_stay_id,
                MIN(onset_hr) FILTER (WHERE itemid IN (225802, 225803, 225809)) AS strict_crrt_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid IN (225802, 225803, 225809, 225441, 225805)) AS acute_krt_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid IN (225802, 225803, 225809, 225441, 225805) AND in_index_icu = 1) AS icu_only_krt_onset_hr,
                MAX(CASE WHEN itemid = 225436 THEN 1 ELSE 0 END) AS has_filter_change
            FROM pe_post
            GROUP BY cohort_stay_id
        )
        SELECT
            t.*,
            a.strict_crrt_onset_hr,
            a.acute_krt_onset_hr,
            a.icu_only_krt_onset_hr,
            COALESCE(a.has_filter_change, 0) AS has_filter_change,
            CASE WHEN COALESCE(mi.n_icu_stays_in_hosp, 1) > 1 THEN 1 ELSE 0 END AS multi_icu_same_hosp_flag,
            CASE WHEN adm.dischtime IS NULL THEN 1 ELSE 0 END AS raw_dischtime_null,
            CASE WHEN icu.outtime IS NULL THEN 1 ELSE 0 END AS raw_icu_outtime_null,
            CASE WHEN adm.deathtime IS NULL AND adm.hospital_expire_flag = 1 THEN 1 ELSE 0 END AS raw_dead_no_deathtime
        FROM m_traj t
        LEFT JOIN mimic_icu.icustays icu ON t.cohort_stay_id = icu.stay_id
        LEFT JOIN mimic_hosp.admissions adm ON icu.hadm_id = adm.hadm_id
        LEFT JOIN multi_icu mi ON icu.hadm_id = mi.hadm_id
        LEFT JOIN agg a ON t.cohort_stay_id = a.cohort_stay_id
        """
    ).df()

    # For MIMIC, both KRT dictionaries are identical (exact procedureevents IDs), test strict vs fallback disch
    s_strict, st_strict = _evaluate_landmark_cell(df, "acute_krt_onset_hr", "strict_non_missing", 72.0)
    s_fb, st_fb = _evaluate_landmark_cell(df, "acute_krt_onset_hr", "fallback_icu_los", 72.0)

    locked = _build_locked_columns(df, "acute_krt_onset_hr", "strict_crrt_onset_hr", "icu_only_krt_onset_hr")
    mk_ckd = _make28_and_ckd_audit(locked)

    n_tot = len(locked)
    n_lm48 = int((locked["v3_lm48_at_risk"] == 1).sum())
    n_lm72 = int((locked["v3_lm72_at_risk"] == 1).sum())
    n_in48 = int((locked["v3_in_index_icu_at_48h"] == 1).sum())
    n_wd48 = int((locked["v3_in_ward_at_48h"] == 1).sum())
    n_in72 = int((locked["v3_in_index_icu_at_72h"] == 1).sum())
    n_wd72 = int((locked["v3_in_ward_at_72h"] == 1).sum())
    n_multi = int((locked["multi_icu_same_hosp_flag"] == 1).sum())

    krt_hr = pd.to_numeric(locked["v3_acute_krt_onset_hr"], errors="coerce")
    icu_los = pd.to_numeric(locked["icu_los_hours"], errors="coerce")
    krt_post72_28d = (locked["v3_lm72_at_risk"] == 1) & (locked["v3_lm72_krt28_ev"] == 1)
    krt_after_icu = krt_post72_28d & (krt_hr > icu_los)

    summary = {
        "n_cohort_with_traj_masked": mask_n(n_tot),
        "raw_timestamp_missingness": {
            "raw_dischtime_null_n_masked": mask_n(int(df["raw_dischtime_null"].sum())),
            "raw_icu_outtime_null_n_masked": mask_n(int(df["raw_icu_outtime_null"].sum())),
            "raw_dead_without_deathtime_n_masked": mask_n(int(df["raw_dead_no_deathtime"].sum())),
            "hosp_disch_hr_from_icu_null_n_masked": mask_n(int(df["hosp_disch_hr_from_icu"].isna().sum())),
        },
        "reconciliation_discharge_rules": {
            "strict_non_missing": s_strict,
            "fallback_icu_los_v3_locked": s_fb,
            "migration_strict_to_locked": _migration_matrix(st_strict, st_fb),
        },
        "observation_boundary_icu_vs_hospital": {
            "n_lm48_at_risk_masked": mask_n(n_lm48),
            "at_48h_still_in_index_icu_n_masked": mask_n(n_in48),
            "at_48h_still_in_index_icu_pct": pct_safe(n_in48, n_lm48),
            "at_48h_transferred_to_ward_n_masked": mask_n(n_wd48),
            "at_48h_transferred_to_ward_pct": pct_safe(n_wd48, n_lm48),
            "n_lm72_at_risk_masked": mask_n(n_lm72),
            "at_72h_still_in_index_icu_n_masked": mask_n(n_in72),
            "at_72h_still_in_index_icu_pct": pct_safe(n_in72, n_lm72),
            "at_72h_transferred_to_ward_n_masked": mask_n(n_wd72),
            "at_72h_transferred_to_ward_pct": pct_safe(n_wd72, n_lm72),
            "multi_icu_stays_same_hosp_n_masked": mask_n(n_multi),
            "multi_icu_stays_same_hosp_pct": pct_safe(n_multi, n_tot),
            "post72h_krt28_recorded_after_index_icu_outtime_n_masked": mask_n(int(krt_after_icu.sum())),
            "capture_scope_note": "MIMIC-IV procedureevents are keyed to index ICU stay_id; KRT occurring after transfer to general ward or a subsequent ICU stay is not captured by index stay_id.",
        },
        "make28_and_ckd": mk_ckd,
    }
    return summary, locked


def extract_eicu(
    con: duckdb.DuckDBPyConnection, eicu_dir: Path, traj_pq: Path, long_pq: Path
) -> tuple[dict[str, Any], pd.DataFrame, pd.DataFrame]:
    log("Scanning eICU-CRD raw patient / treatment / intakeOutput (+ optional hospital table)...")
    for tbl in ("patient", "treatment", "intakeOutput"):
        fpath, fmt = _resolve_table_file(eicu_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)

    hosp_path, hosp_fmt = _resolve_table_file(eicu_dir, "hospital", required=False)
    has_hosp_tbl = hosp_path is not None and hosp_fmt is not None
    if has_hosp_tbl:
        assert hosp_path is not None and hosp_fmt is not None
        _create_source_view(con, "eicu", "hospital", hosp_path, hosp_fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    lng_esc = str(long_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE e_traj AS SELECT * FROM read_parquet('{pq_esc}') WHERE traj_class IS NOT NULL;")
    con.execute(f"CREATE OR REPLACE TEMP TABLE e_lng AS SELECT cohort_stay_id, fluid_in_ml FROM read_parquet('{lng_esc}');")

    # Hospital funnel (208 raw -> traj-assigned 191 -> treatment coverage)
    funnel = con.execute(
        """
        WITH raw_h AS (SELECT COUNT(DISTINCT hospitalid) AS n_raw_hosp FROM eicu.patient WHERE hospitalid IS NOT NULL),
        traj_h AS (
            SELECT COUNT(DISTINCT p.hospitalid) AS n_traj_hosp
            FROM e_traj t JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
            WHERE p.hospitalid IS NOT NULL
        ),
        tx_any AS (
            SELECT DISTINCT patientunitstayid AS cohort_stay_id, 1 AS has_any_tx
            FROM eicu.treatment
            WHERE TRY_CAST(treatmentoffset AS DOUBLE) >= 0.0
        ),
        pos_in AS (
            SELECT cohort_stay_id, MAX(CASE WHEN fluid_in_ml IS NOT NULL AND fluid_in_ml > 0.0 THEN 1 ELSE 0 END) AS has_pos_in
            FROM e_lng GROUP BY cohort_stay_id
        ),
        per_h AS (
            SELECT
                CAST(p.hospitalid AS INTEGER) AS hospitalid,
                COUNT(*) AS cohort_n,
                AVG(CAST(COALESCE(tx.has_any_tx, 0) AS DOUBLE)) AS tx_cov,
                AVG(CAST(COALESCE(pi.has_pos_in, 0) AS DOUBLE)) AS pos_intake_cov
            FROM e_traj t
            JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
            LEFT JOIN tx_any tx ON t.cohort_stay_id = tx.cohort_stay_id
            LEFT JOIN pos_in pi ON t.cohort_stay_id = pi.cohort_stay_id
            WHERE p.hospitalid IS NOT NULL
            GROUP BY CAST(p.hospitalid AS INTEGER)
        )
        SELECT r.n_raw_hosp, tr.n_traj_hosp, COUNT(*) AS n_per_h
        FROM raw_h r, traj_h tr, per_h
        GROUP BY r.n_raw_hosp, tr.n_traj_hosp
        """
    ).fetchone()

    hosp_attrs_sql = """
        WITH tx_any AS (
            SELECT DISTINCT patientunitstayid AS cohort_stay_id, 1 AS has_any_tx
            FROM eicu.treatment
            WHERE TRY_CAST(treatmentoffset AS DOUBLE) >= 0.0
        ),
        pos_in AS (
            SELECT cohort_stay_id, MAX(CASE WHEN fluid_in_ml IS NOT NULL AND fluid_in_ml > 0.0 THEN 1 ELSE 0 END) AS has_pos_in
            FROM e_lng GROUP BY cohort_stay_id
        ),
        per_h AS (
            SELECT
                CAST(p.hospitalid AS INTEGER) AS hospitalid,
                COUNT(*) AS cohort_n,
                AVG(CAST(COALESCE(tx.has_any_tx, 0) AS DOUBLE)) AS tx_cov,
                AVG(CAST(COALESCE(pi.has_pos_in, 0) AS DOUBLE)) AS pos_intake_cov
            FROM e_traj t
            JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
            LEFT JOIN tx_any tx ON t.cohort_stay_id = tx.cohort_stay_id
            LEFT JOIN pos_in pi ON t.cohort_stay_id = pi.cohort_stay_id
            WHERE p.hospitalid IS NOT NULL
            GROUP BY CAST(p.hospitalid AS INTEGER)
        )
    """
    if has_hosp_tbl:
        # Inspect hospital table columns defensively
        hcols = {r[0].lower(): r[0] for r in con.execute("DESCRIBE SELECT * FROM eicu.hospital").fetchall()}
        bed_expr = f"CAST(h.{hcols['numbedscategory']} AS VARCHAR)" if "numbedscategory" in hcols else "CAST(NULL AS VARCHAR)"
        tch_expr = f"CAST(h.{hcols['teachingstatus']} AS VARCHAR)" if "teachingstatus" in hcols else "CAST(NULL AS VARCHAR)"
        reg_expr = f"CAST(h.{hcols['region']} AS VARCHAR)" if "region" in hcols else "CAST(NULL AS VARCHAR)"
        hosp_attrs_df = con.execute(
            hosp_attrs_sql
            + f"""
            SELECT ph.*, {bed_expr} AS numbedscategory, {tch_expr} AS teachingstatus, {reg_expr} AS region
            FROM per_h ph
            LEFT JOIN eicu.hospital h ON ph.hospitalid = CAST(h.hospitalid AS INTEGER)
            """
        ).df()
    else:
        hosp_attrs_df = con.execute(
            hosp_attrs_sql
            + """
            SELECT ph.*, CAST(NULL AS VARCHAR) AS numbedscategory, CAST(NULL AS VARCHAR) AS teachingstatus, CAST(NULL AS VARCHAR) AS region
            FROM per_h ph
            """
        ).df()

    # Main per-stay extraction across BOTH KRT dictionaries + unified v3 dictionary + raw timestamp flags
    df = con.execute(
        """
        WITH multi_icu AS (
            SELECT patienthealthsystemstayid, COUNT(*) AS n_icu_stays_in_hosp
            FROM eicu.patient
            GROUP BY patienthealthsystemstayid
        ),
        tx_all AS (
            SELECT
                t.cohort_stay_id,
                ROUND(TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0, 3) AS onset_hr,
                LOWER(COALESCE(tx.treatmentstring, '')) AS tstr,
                TRY_CAST(p.unitdischargeoffset AS DOUBLE) / 60.0 AS unit_disch_hr
            FROM e_traj t
            JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
            JOIN eicu.treatment tx ON t.cohort_stay_id = tx.patientunitstayid
            WHERE TRY_CAST(tx.treatmentoffset AS DOUBLE) > 0.0
              AND (
                  LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%dialysis%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%c v v h%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%cvvh%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%crrt%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous renal%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous venovenous%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%scuf%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%sled%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%renal replacement%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%ultrafiltration%'
              )
        ),
        tx_agg AS (
            SELECT
                cohort_stay_id,
                -- Dict 1: exact audit_01_krt_and_horizon.py
                MIN(onset_hr) FILTER (
                    WHERE (tstr LIKE '%dialysis%' OR tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%' OR tstr LIKE '%ultrafiltration%')
                      AND (tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%' OR tstr LIKE '%continuous%' OR tstr LIKE '%dialysis%')
                ) AS krt_dict_audit01_hr,
                -- Dict 2: exact audit_round2_prep.py
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
                       OR tstr LIKE '%scuf%' OR tstr LIKE '%sled%'
                       OR ((tstr LIKE '%dialysis%' OR tstr LIKE '%hemodialysis%' OR tstr LIKE '%peritoneal dialysis%' OR tstr LIKE '%renal replacement%')
                           AND tstr NOT LIKE '%ultrafiltration%')
                ) AS krt_dict_round2_hr,
                -- Dict V3 Unified (Single Source of Truth): explicit CRRT (incl. spaced 'c v v h'), SLED, or explicit dialysis/RRT (excl. isolated UF/SCUF-only)
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%c v v h%'
                       OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
                       OR tstr LIKE '%sled%'
                       OR ((tstr LIKE '%dialysis%' OR tstr LIKE '%hemodialysis%' OR tstr LIKE '%peritoneal dialysis%' OR tstr LIKE '%renal replacement%')
                           AND tstr NOT LIKE '%ultrafiltration%')
                ) AS krt_v3_unified_hr,
                -- Index-ICU-only V3 Unified (onset_hr <= unit_disch_hr)
                MIN(onset_hr) FILTER (
                    WHERE (tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%c v v h%'
                           OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
                           OR tstr LIKE '%sled%'
                           OR ((tstr LIKE '%dialysis%' OR tstr LIKE '%hemodialysis%' OR tstr LIKE '%peritoneal dialysis%' OR tstr LIKE '%renal replacement%')
                               AND tstr NOT LIKE '%ultrafiltration%'))
                      AND (unit_disch_hr IS NULL OR onset_hr <= unit_disch_hr)
                ) AS krt_v3_icu_only_hr,
                -- Strict CRRT (explicit continuous therapies only)
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%c v v h%'
                       OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
                ) AS strict_crrt_onset_hr,
                -- Diagnostic sub-flags to explain dictionary deltas
                MAX(CASE WHEN tstr LIKE '%c v v h%' THEN 1 ELSE 0 END) AS has_spaced_cvvh,
                MAX(CASE WHEN tstr LIKE '%scuf%' THEN 1 ELSE 0 END) AS has_scuf,
                MAX(CASE WHEN tstr LIKE '%sled%' THEN 1 ELSE 0 END) AS has_sled,
                MAX(CASE WHEN tstr LIKE '%renal replacement%' THEN 1 ELSE 0 END) AS has_rrt_phrase,
                MAX(CASE WHEN tstr LIKE '%ultrafiltration%' AND tstr LIKE '%dialysis%' THEN 1 ELSE 0 END) AS has_dialysis_and_uf_str,
                MAX(CASE WHEN tstr LIKE '%ultrafiltration%' AND tstr NOT LIKE '%dialysis%' AND tstr NOT LIKE '%crrt%' AND tstr NOT LIKE '%cvvh%' AND tstr NOT LIKE '%c v v h%' THEN 1 ELSE 0 END) AS has_uf_only_str
            FROM tx_all
            GROUP BY cohort_stay_id
        ),
        io_agg AS (
            SELECT
                t.cohort_stay_id,
                MIN(ROUND(TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0, 3)) AS io_dialysis_onset_hr
            FROM e_traj t
            JOIN eicu.intakeOutput io ON t.cohort_stay_id = io.patientunitstayid
            WHERE ABS(COALESCE(TRY_CAST(io.dialysistotal AS DOUBLE), 0.0)) > 0.0
              AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
            GROUP BY t.cohort_stay_id
        )
        SELECT
            t.*,
            CAST(p.hospitalid AS INTEGER) AS hospitalid,
            a.krt_dict_audit01_hr,
            a.krt_dict_round2_hr,
            a.krt_v3_unified_hr,
            a.krt_v3_icu_only_hr,
            a.strict_crrt_onset_hr,
            io.io_dialysis_onset_hr,
            COALESCE(a.has_spaced_cvvh, 0) AS has_spaced_cvvh,
            COALESCE(a.has_scuf, 0) AS has_scuf,
            COALESCE(a.has_sled, 0) AS has_sled,
            COALESCE(a.has_rrt_phrase, 0) AS has_rrt_phrase,
            COALESCE(a.has_dialysis_and_uf_str, 0) AS has_dialysis_and_uf_str,
            COALESCE(a.has_uf_only_str, 0) AS has_uf_only_str,
            CASE WHEN COALESCE(mi.n_icu_stays_in_hosp, 1) > 1 THEN 1 ELSE 0 END AS multi_icu_same_hosp_flag,
            -- Exact raw timestamp diagnostics
            CASE WHEN p.hospitaldischargeoffset IS NULL OR TRIM(CAST(p.hospitaldischargeoffset AS VARCHAR)) = '' THEN 1 ELSE 0 END AS raw_hosp_disch_off_null,
            CASE WHEN TRY_CAST(p.hospitaldischargeoffset AS DOUBLE) <= 0.0 THEN 1 ELSE 0 END AS raw_hosp_disch_off_le0,
            CASE WHEN TRY_CAST(p.hospitaldischargeoffset AS DOUBLE) < TRY_CAST(p.unitdischargeoffset AS DOUBLE) THEN 1 ELSE 0 END AS raw_hosp_lt_unit_off,
            CASE WHEN p.unitdischargeoffset IS NULL OR TRIM(CAST(p.unitdischargeoffset AS VARCHAR)) = '' THEN 1 ELSE 0 END AS raw_unit_disch_off_null,
            CASE WHEN p.hospitaldischargestatus IS NULL OR TRIM(CAST(p.hospitaldischargestatus AS VARCHAR)) = '' THEN 1 ELSE 0 END AS raw_hosp_status_blank
        FROM e_traj t
        LEFT JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
        LEFT JOIN multi_icu mi ON p.patienthealthsystemstayid = mi.patienthealthsystemstayid
        LEFT JOIN tx_agg a ON t.cohort_stay_id = a.cohort_stay_id
        LEFT JOIN io_agg io ON t.cohort_stay_id = io.cohort_stay_id
        """
    ).df()

    # Merge hospital attributes onto stay-level table
    df = df.merge(hosp_attrs_df, on="hospitalid", how="left")

    # Cross-tabulate 2x2 reconciliation grid + locked V3 unified cell
    grid_cells: dict[str, Any] = {}
    grid_states: dict[str, pd.Series] = {}
    for d_lbl, k_col in [
        ("dict_audit01", "krt_dict_audit01_hr"),
        ("dict_round2", "krt_dict_round2_hr"),
        ("dict_v3_unified", "krt_v3_unified_hr"),
    ]:
        for r_lbl in ("strict_non_missing", "fallback_icu_los"):
            key = f"{d_lbl}__{r_lbl}"
            sm, st = _evaluate_landmark_cell(df, k_col, r_lbl, 72.0)
            grid_cells[key] = sm
            grid_states[key] = st

    # Build locked unified columns using dict_v3_unified + fallback_icu_los (exact Single Source of Truth)
    locked = _build_locked_columns(df, "krt_v3_unified_hr", "strict_crrt_onset_hr", "krt_v3_icu_only_hr")
    mk_ckd = _make28_and_ckd_audit(locked)

    n_tot = len(locked)
    n_lm48 = int((locked["v3_lm48_at_risk"] == 1).sum())
    n_lm72 = int((locked["v3_lm72_at_risk"] == 1).sum())
    n_in48 = int((locked["v3_in_index_icu_at_48h"] == 1).sum())
    n_wd48 = int((locked["v3_in_ward_at_48h"] == 1).sum())
    n_in72 = int((locked["v3_in_index_icu_at_72h"] == 1).sum())
    n_wd72 = int((locked["v3_in_ward_at_72h"] == 1).sum())
    n_multi = int((locked["multi_icu_same_hosp_flag"] == 1).sum())

    krt_hr = pd.to_numeric(locked["v3_acute_krt_onset_hr"], errors="coerce")
    icu_los = pd.to_numeric(locked["icu_los_hours"], errors="coerce")
    krt_post72_28d = (locked["v3_lm72_at_risk"] == 1) & (locked["v3_lm72_krt28_ev"] == 1)
    krt_after_icu = krt_post72_28d & (krt_hr > icu_los)

    # Hospital treatment-table coverage summary
    tx_cov_arr = hosp_attrs_df["tx_cov"].to_numpy(dtype=float)
    pos_in_arr = hosp_attrs_df["pos_intake_cov"].to_numpy(dtype=float)

    summary = {
        "n_cohort_with_traj_masked": mask_n(n_tot),
        "dictionary_token_diagnostics": {
            "dict_audit01_any_n_masked": mask_n(int(df["krt_dict_audit01_hr"].notna().sum())),
            "dict_round2_any_n_masked": mask_n(int(df["krt_dict_round2_hr"].notna().sum())),
            "dict_v3_unified_any_n_masked": mask_n(int(df["krt_v3_unified_hr"].notna().sum())),
            "strict_crrt_any_n_masked": mask_n(int(df["strict_crrt_onset_hr"].notna().sum())),
            "has_spaced_c_v_v_h_n_masked": mask_n(int(df["has_spaced_cvvh"].sum())),
            "has_scuf_n_masked": mask_n(int(df["has_scuf"].sum())),
            "has_sled_n_masked": mask_n(int(df["has_sled"].sum())),
            "has_renal_replacement_phrase_n_masked": mask_n(int(df["has_rrt_phrase"].sum())),
            "has_dialysis_and_uf_same_str_n_masked": mask_n(int(df["has_dialysis_and_uf_str"].sum())),
            "has_isolated_uf_only_str_n_masked": mask_n(int(df["has_uf_only_str"].sum())),
            "io_dialysistotal_only_without_v3_tx_n_masked": mask_n(int((df["io_dialysis_onset_hr"].notna() & df["krt_v3_unified_hr"].isna()).sum())),
        },
        "raw_timestamp_missingness": {
            "raw_hospitaldischargeoffset_null_n_masked": mask_n(int(df["raw_hosp_disch_off_null"].sum())),
            "raw_hospitaldischargeoffset_le0_n_masked": mask_n(int(df["raw_hosp_disch_off_le0"].sum())),
            "raw_hospitaldischargeoffset_lt_unitdischargeoffset_n_masked": mask_n(int(df["raw_hosp_lt_unit_off"].sum())),
            "raw_unitdischargeoffset_null_n_masked": mask_n(int(df["raw_unit_disch_off_null"].sum())),
            "raw_hospitaldischargestatus_blank_n_masked": mask_n(int(df["raw_hosp_status_blank"].sum())),
            "hosp_disch_hr_from_icu_null_n_masked": mask_n(int(df["hosp_disch_hr_from_icu"].isna().sum())),
            "hosp_disch_hr_from_icu_le0_n_masked": mask_n(int((pd.to_numeric(df["hosp_disch_hr_from_icu"], errors="coerce") <= 0.0).sum())),
        },
        "reconciliation_2x2_grid_and_v3_locked": {
            "cells": grid_cells,
            "migration_audit01_strict_vs_round2_fallback": _migration_matrix(
                grid_states["dict_audit01__strict_non_missing"],
                grid_states["dict_round2__fallback_icu_los"],
            ),
            "migration_audit01_strict_vs_v3_locked": _migration_matrix(
                grid_states["dict_audit01__strict_non_missing"],
                grid_states["dict_v3_unified__fallback_icu_los"],
            ),
            "migration_round2_fallback_vs_v3_locked": _migration_matrix(
                grid_states["dict_round2__fallback_icu_los"],
                grid_states["dict_v3_unified__fallback_icu_los"],
            ),
        },
        "eicu_hospital_funnel_and_treatment_coverage": {
            "raw_hospitals_in_eicu_patient": int(funnel[0]) if funnel else None,
            "trajectory_assigned_hospitals": int(funnel[1]) if funnel else None,
            "hospital_table_available": has_hosp_tbl,
            "hospital_treatment_coverage_pct_med_iqr": med_iqr(tx_cov_arr * 100.0, 1),
            "hospitals_tx_cov_eq_0pct": mask_n(int((tx_cov_arr == 0.0).sum())),
            "hospitals_tx_cov_gt0_lt50pct": mask_n(int(((tx_cov_arr > 0.0) & (tx_cov_arr < 0.5)).sum())),
            "hospitals_tx_cov_ge_50pct": mask_n(int((tx_cov_arr >= 0.5).sum())),
            "hospitals_tx_cov_ge_80pct": mask_n(int((tx_cov_arr >= 0.8).sum())),
            "hospital_pos_intake_coverage_pct_med_iqr": med_iqr(pos_in_arr * 100.0, 1),
            "treatment_offset_scope_note": "eICU treatment.treatmentOffset is in minutes from index ICU admission (unitadmittime); records are charted primarily during the index ICU stay, though some interfaces log offsets slightly beyond unitdischargeoffset.",
        },
        "observation_boundary_icu_vs_hospital": {
            "n_lm48_at_risk_masked": mask_n(n_lm48),
            "at_48h_still_in_index_icu_n_masked": mask_n(n_in48),
            "at_48h_still_in_index_icu_pct": pct_safe(n_in48, n_lm48),
            "at_48h_transferred_to_ward_n_masked": mask_n(n_wd48),
            "at_48h_transferred_to_ward_pct": pct_safe(n_wd48, n_lm48),
            "n_lm72_at_risk_masked": mask_n(n_lm72),
            "at_72h_still_in_index_icu_n_masked": mask_n(n_in72),
            "at_72h_still_in_index_icu_pct": pct_safe(n_in72, n_lm72),
            "at_72h_transferred_to_ward_n_masked": mask_n(n_wd72),
            "at_72h_transferred_to_ward_pct": pct_safe(n_wd72, n_lm72),
            "multi_icu_stays_same_hosp_n_masked": mask_n(n_multi),
            "multi_icu_stays_same_hosp_pct": pct_safe(n_multi, n_tot),
            "post72h_krt28_recorded_after_index_icu_outtime_n_masked": mask_n(int(krt_after_icu.sum())),
        },
        "make28_and_ckd": mk_ckd,
    }
    return summary, locked, hosp_attrs_df


def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v3_unified"))
    ap.add_argument("--n-boot", type=int, default=None, help="Bootstrap replicates (default: 40 mock, 1000 real)")
    ap.add_argument("--cores", type=int, default=None, help="Parallel cores for R bootstrap (default: 2 mock, 8 real)")
    args = ap.parse_args(argv)

    n_boot = args.n_boot if args.n_boot is not None else (40 if args.mode == "mock" else 1000)
    cores = args.cores if args.cores is not None else (2 if args.mode == "mock" else 8)
    log(f"Starting Script 1 (mode={args.mode}, n_boot={n_boot}, cores={cores})")

    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    cache_dir = proc / "v3_unified"
    cache_dir.mkdir(parents=True, exist_ok=True)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(cores, 8))};")
    m_sum, m_locked = extract_mimic(con, m_dir, proc / "mimic" / "cohort_with_traj.parquet")
    e_sum, e_locked, e_hosp_attrs = extract_eicu(
        con,
        e_dir,
        proc / "eicu" / "cohort_with_traj.parquet",
        proc / "eicu" / "timeseries_72h_long.parquet",
    )
    con.close()

    # Save locked single-source-of-truth intermediate parquets (gitignored under data/processed/<mode>/v3_unified/)
    m_cache_pq = cache_dir / "mimic_v3_locked.parquet"
    e_cache_pq = cache_dir / "eicu_v3_locked.parquet"
    h_cache_pq = cache_dir / "eicu_hospital_attrs.parquet"
    m_locked.to_parquet(m_cache_pq, index=False)
    e_locked.to_parquet(e_cache_pq, index=False)
    e_hosp_attrs.to_parquet(h_cache_pq, index=False)
    log(f"Saved locked SSoT parquets to {cache_dir} (MIMIC N={len(m_locked)}, eICU N={len(e_locked)})")

    # Run R regression helper on locked tables
    tmp = Path(tempfile.mkdtemp(prefix="v3_01_reg_"))
    os.chmod(tmp, stat.S_IRWXU)
    reg_res: dict[str, Any] = {}
    try:
        reg_json = tmp / "v3_01_reg.json"
        cmd = [
            find_rscript(),
            str(R_HELPER),
            "--mimic-pq", str(m_cache_pq),
            "--eicu-pq", str(e_cache_pq),
            "--out-json", str(reg_json),
            "--n-boot", str(n_boot),
            "--cores", str(cores),
        ]
        log(f"Launching R regression helper (n_boot={n_boot}, cores={cores})...")
        proc_r = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False)
        if proc_r.returncode != 0:
            raise RuntimeError(f"v3_01_landmark_reg.R failed with exit code {proc_r.returncode}")
        reg_res = json.loads(reg_json.read_text(encoding="utf-8"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    payload = {
        "audit_id": "v3_01_unified_krt_and_landmark",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "elapsed_sec": round(time.time() - t0, 1),
        "single_source_of_truth_definitions": {
            "primary_krt_endpoint": "First recorded definite acute KRT (MIMIC procedureevents 225802/225803/225809/225441/225805; eICU treatment explicit CRRT/CVVH/'c v v h'/SLED/dialysis/RRT excluding isolated ultrafiltration/SCUF-only & IO-only) occurring <= 672 h from ICU admission.",
            "primary_competing_risk_spec": "Dual competing risks: in-hospital death <= 672 h OR alive hospital discharge <= 672 h prior to KRT coded as competing event (status=2L); administrative censoring at Day 28 (672 h).",
            "primary_landmark_discharge_rule": "hosp_disch_hr_from_icu with fallback to icu_los_hours if missing/non-positive (guarantees zero arbitrary loss of alive patients).",
            "primary_us_covariate_matrix_7var": [
                "age_per_10yr", "gender_male", "baseline_ckd_flag",
                "has_cardiogenic_shock", "baseline_lactate_imputed",
                "lactate_missing_flag", "non_renal_sofa_w0",
            ],
            "locked_cache_dir_relative": str(cache_dir.relative_to(REPO_ROOT)),
        },
        "privacy_guard": {
            "individual_rows_exported": False,
            "extrema_excluded": True,
            "small_cell_threshold": SMALL_CELL,
        },
        "mimic_iv": m_sum,
        "eicu_crd": e_sum,
        "landmark_72h_unified_regressions": reg_res,
    }
    assert_no_forbidden_keys(payload)

    out_path = outdir / "v3_01_unified_krt_landmark.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    log(f"Completed v3_01 in {payload['elapsed_sec']}s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
