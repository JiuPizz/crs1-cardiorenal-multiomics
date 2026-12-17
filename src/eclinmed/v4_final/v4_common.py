"""Shared helpers for the v4_final precision re-computation pipeline.

Pure aggregate-safe utilities: masking, quantile summaries, env resolution, privacy key guard,
and per-stay strict t <= 72 h KDIGO channel derivation (serum creatinine + urine output) that
operates ONLY on in-memory arrays (never printed, never exported at row level).
"""

from __future__ import annotations

import math
import shutil
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[3]
SMALL_CELL = 10
HORIZON_HR = 672.0

FORBIDDEN_KEYS = {
    "min", "max", "minimum", "maximum",
    "subject_id", "hadm_id", "stay_id", "cohort_stay_id",
    "patientunitstayid", "patienthealthsystemstayid", "uniquepid", "hospitalid", "patient_id",
}

# ---- Locked KRT dictionaries (identical to v3 Single Source of Truth) -------------------------
MIMIC_DEFINITE_KRT_ITEMIDS = (225802, 225803, 225809, 225441, 225805)
MIMIC_STRICT_CRRT_ITEMIDS = (225802, 225803, 225809)
MIMIC_DIALYSIS_ICD = ("3995", "5498", "5A1D70Z", "5A1D80Z", "5A1D90Z", "5A1D00Z", "5A1D60Z")

EICU_DEFINITE_KRT_SQL = """(
    tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%c v v h%'
    OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
    OR tstr LIKE '%sled%'
    OR ((tstr LIKE '%dialysis%' OR tstr LIKE '%hemodialysis%' OR tstr LIKE '%peritoneal dialysis%'
         OR tstr LIKE '%renal replacement%') AND tstr NOT LIKE '%ultrafiltration%')
)"""
EICU_STRICT_CRRT_SQL = """(
    tstr LIKE '%crrt%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%c v v h%'
    OR tstr LIKE '%continuous renal%' OR tstr LIKE '%continuous venovenous%'
)"""

MIMIC_UO_ITEMIDS = (226559, 226560, 226561, 226584, 226563, 226564, 226565, 226567, 226557, 226558, 227488, 227489)


def make_logger(tag: str):
    def _log(msg: str) -> None:
        ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        print(f"[{ts}] [{tag}] {msg}", flush=True)
    return _log


def mask_n(n: Any) -> int | str:
    n_i = int(n)
    return f"<{SMALL_CELL}" if 0 < n_i < SMALL_CELL else n_i


def pct_safe(num: int, den: int, digits: int = 2) -> float | None:
    if den <= 0 or (0 < num < SMALL_CELL):
        return None
    return round(100.0 * num / den, digits)


def med_iqr(arr: Any, digits: int = 1) -> dict[str, Any]:
    v = np.asarray(arr, dtype=float)
    v = v[np.isfinite(v)]
    n = int(len(v))
    if n < SMALL_CELL:
        return {"n_masked": mask_n(n), "median": None, "q25": None, "q75": None, "note": "suppressed (<10)"}
    q25, q50, q75 = np.quantile(v, [0.25, 0.50, 0.75])
    return {"n_masked": mask_n(n), "median": round(float(q50), digits), "q25": round(float(q25), digits), "q75": round(float(q75), digits)}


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
    if "private_hospital_data" in str(m_dir) or "private_hospital_data" in str(e_dir):
        raise RuntimeError("PRIVACY GUARD: protected hospital directory is never readable by v4 US scripts.")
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
    def _walk(node: Any) -> None:
        if isinstance(node, dict):
            bad = FORBIDDEN_KEYS.intersection(node.keys())
            if bad:
                raise RuntimeError(f"PRIVACY GUARD blocked forbidden keys: {sorted(bad)}")
            for v in node.values():
                _walk(v)
        elif isinstance(node, list):
            for el in node:
                _walk(el)
    _walk(obj)


def crosstab_masked(a: Any, b: Any, a_lbls: list[str], b_lbls: list[str]) -> dict[str, dict[str, Any]]:
    a = np.asarray(a, dtype=object)
    b = np.asarray(b, dtype=object)
    return {
        str(ra): {str(cb): mask_n(int(np.sum((a == ra) & (b == cb)))) for cb in b_lbls}
        for ra in a_lbls
    }


# ---- Strict t <= 72 h KDIGO channel derivation -------------------------------------------------
def baseline_scr(t: np.ndarray, v: np.ndarray) -> tuple[float, str]:
    """Zero-look-ahead hierarchy: min[-7d,0h] -> min(0,6h] -> first (6,24h]."""
    if len(t) == 0:
        return float("nan"), "missing"
    pre = (t >= -168.0) & (t <= 0.0)
    if pre.any():
        return float(np.min(v[pre])), "pre_icu_7d"
    e6 = (t > 0.0) & (t <= 6.0)
    if e6.any():
        return float(np.min(v[e6])), "icu_0_6h"
    e24 = (t > 6.0) & (t <= 24.0)
    if e24.any():
        return float(v[np.where(e24)[0][0]]), "icu_6_24h"
    return float("nan"), "missing"


def _scr_stage_point(val: float, base: float, rise48: float) -> int:
    r = val / base
    if r >= 3.0 or (val >= 4.0 and (rise48 >= 0.3 or r >= 1.5)):
        return 3
    if r >= 2.0:
        return 2
    if r >= 1.5 or rise48 >= 0.3:
        return 1
    return 0


def scr_channel(t: np.ndarray, v: np.ndarray, base: float, horizon: float = 72.0) -> dict[str, Any]:
    out = {"scr_eval": 0, "scr_stage": np.nan, "scr_last_stage": np.nan, "scr_t_last": np.nan,
           "scr_last_val": np.nan, "scr_n_in_window": 0}
    in_win = (t > 0.0) & (t <= horizon)
    out["scr_n_in_window"] = int(in_win.sum())
    if not in_win.any():
        return out
    idx = np.where(in_win)[0]
    out["scr_t_last"] = float(t[idx[-1]])
    out["scr_last_val"] = float(v[idx[-1]])
    if not np.isfinite(base) or base <= 0:
        return out
    stages = []
    for i in idx:
        lo = t[i] - 48.0
        m48 = float(np.min(v[(t >= lo) & (t <= t[i])]))
        stages.append(_scr_stage_point(float(v[i]), base, float(v[i]) - m48))
    out["scr_eval"] = 1
    out["scr_stage"] = int(max(stages))
    out["scr_last_stage"] = int(stages[-1])
    return out


def uo_channel(t: np.ndarray, ml: np.ndarray, wt: float, horizon: int = 72) -> dict[str, Any]:
    """Hourly allocation identical in spirit to the v3 strict SQL (interval since previous chart,
    first record back-filled up to 6 h, capped at 12 h, never crossing `horizon`)."""
    out = {"uo_eval": 0, "uo_stage": np.nan, "uo_stage_strict_anuria": np.nan,
           "uo_anuria_proxy_lt005": 0, "uo_anuria_exact_zero_12h": 0,
           "uo_last6_rate": np.nan, "uo_last6_end_hr": np.nan,
           "uo_total_ml": np.nan, "uo_rate_mean": np.nan, "uo_hours_covered": 0}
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
            seg = slice(sh2, eh2)  # hours sh2+1..eh2 -> zero-based indices sh2..eh2-1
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
    for h in range(6, horizon + 1):
        w6 = hourly[h - 6:h]
        r6 = float(w6.mean() / wt) if np.isfinite(w6).all() else np.nan
        r12 = r24 = np.nan
        s12 = np.nan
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
        stg.append(3 if (oligo24 or a_proxy) else base_lvl)
        stg_strict.append(3 if (oligo24 or a_zero) else base_lvl)
    if stg:
        out["uo_eval"] = 1
        out["uo_stage"] = int(max(stg))
        out["uo_stage_strict_anuria"] = int(max(stg_strict))
        out["uo_anuria_proxy_lt005"] = int(anuria_proxy)
        out["uo_anuria_exact_zero_12h"] = int(anuria_zero)
        out["uo_last6_rate"] = last6_rate
        out["uo_last6_end_hr"] = last6_end
    return out


def combine_kdigo(scr: dict[str, Any], uo: dict[str, Any]) -> dict[str, Any]:
    se, ue = int(scr["scr_eval"]), int(uo["uo_eval"])
    ss = scr["scr_stage"] if se else np.nan
    us = uo["uo_stage"] if ue else np.nan
    us_strict = uo["uo_stage_strict_anuria"] if ue else np.nan
    if se and ue:
        status = "both_channels_assessable"
    elif se:
        status = "scr_channel_only"
    elif ue:
        status = "uo_channel_only"
    else:
        status = "not_assessable"
    vals = [x for x in (ss, us) if np.isfinite(x)]
    kd = float(max(vals)) if vals else np.nan
    vals_s = [x for x in (ss, us_strict) if np.isfinite(x)]
    kd_strict_anuria = float(max(vals_s)) if vals_s else np.nan

    if not np.isfinite(kd):
        evidence = "not_assessable"
    elif kd == 0 and se and ue:
        evidence = "stage0_both_channels"
    elif kd == 0:
        evidence = "stage0_single_channel_only"
    else:
        evidence = f"stage{int(kd)}"

    pathway = "not_applicable"
    persist = np.nan
    if np.isfinite(kd) and kd >= 1:
        s_hit = se and ss >= kd
        u_hit = ue and us >= kd
        if s_hit and u_hit:
            pathway = "both"
        elif s_hit and ue:
            pathway = "scr_only"
        elif u_hit and se:
            pathway = "uo_only"
        else:
            pathway = "other_channel_not_assessable"
        p_scr = s_hit and np.isfinite(scr["scr_last_stage"]) and scr["scr_last_stage"] >= 1
        p_uo = u_hit and np.isfinite(uo["uo_last6_rate"]) and uo["uo_last6_rate"] < 0.5 and \
            np.isfinite(uo["uo_last6_end_hr"]) and uo["uo_last6_end_hr"] >= 60.0
        persist = float(bool(p_scr or p_uo))
    return {
        "kd72s": kd,
        "kd72s_strict_anuria": kd_strict_anuria,
        "kd72s_scr_only": ss,
        "kd72s_assess_status": status,
        "kd72s_evidence": evidence,
        "kd72s_pathway": pathway,
        "kd72s_persistent_at_72h": persist,
    }
