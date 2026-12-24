"""Frozen, reviewed V4–V6 definitions. No historical module initialization or entry points."""
from __future__ import annotations
import math
import numpy as np
import pandas as pd

def log(*args):
    pass

from typing import Any

HORIZON_HR = 672.0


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
def _group_arrays(df: pd.DataFrame, cols: tuple[str, str]) -> dict[Any, tuple[np.ndarray, np.ndarray]]:
    if df.empty:
        return {}
    d = df.dropna(subset=list(cols)).sort_values(["cohort_stay_id", cols[0]], kind="mergesort")
    return {sid: (g[cols[0]].to_numpy(dtype=float), g[cols[1]].to_numpy(dtype=float)) for sid, g in d.groupby("cohort_stay_id", sort=False)}
def derive_v6_per_stay_kdigo_and_post72_scr(
    lock: pd.DataFrame,
    raw: dict[str, pd.DataFrame],
    hosp_end: pd.Series,
    tag: str,
) -> pd.DataFrame:
    scr_g = _group_arrays(raw["scr"], ("t", "v"))
    uo_g = _group_arrays(raw["uo"], ("t", "ml"))
    wt = raw["wt"].set_index("cohort_stay_id")
    rows = []
    empty = (np.array([], dtype=float), np.array([], dtype=float))
    ids = lock["cohort_stay_id"].to_numpy()
    he = hosp_end.to_numpy(dtype=float)

    for i, sid in enumerate(ids):
        if i and i % 2500 == 0:
            log(f"{tag}: strict KDIGO + strict-anuria pathway + post-72h in-hosp SCr progress {i}/{len(ids)}")
        st, sv = scr_g.get(sid, empty)
        bound = min(HORIZON_HR, he[i]) if np.isfinite(he[i]) else HORIZON_HR
        keep = (st <= 0.0) | (st <= bound)
        st, sv = st[keep], sv[keep]
        base, src = baseline_scr(st, sv)
        sc = scr_channel_v5(st, sv, base, 72.0)

        # Strictly post-72h AND strictly <= min(672, death/discharge) in-hospital SCr
        p72_mask = (st > 72.0) & (st <= bound)
        has_p72 = int(p72_mask.any())
        last_p72_scr = float(sv[p72_mask][-1]) if has_p72 else np.nan
        scr2x_p72 = np.nan
        if has_p72 and np.isfinite(base) and base > 0.0:
            scr2x_p72 = float(last_p72_scr >= 2.0 * base)

        # 48-h SCr channel check (strictly (0, 48] h)
        has_scr_gt0_le48 = int(((st > 0.0) & (st <= 48.0)).any())

        ut, um = uo_g.get(sid, empty)
        k72 = ut <= 72.0
        w = float(wt.loc[sid, "weight_kg"]) if sid in wt.index else float("nan")
        uc = uo_channel_v5(ut[k72], um[k72], w, 72)
        kd = combine_kdigo_v5(sc, uc)

        # Exact 12-h zero-mL anuria directional pathway (Module 2)
        se, ue = int(sc["scr_eval"]), int(uc["uo_eval"])
        ss = sc["scr_stage"] if se else np.nan
        us_a = uc["uo_stage_strict_anuria"] if ue else np.nan
        kd_a = kd["kd72s_strict_anuria"]
        pw_anuria = "not_applicable"
        if np.isfinite(kd_a) and kd_a >= 1:
            s_hit = se and ss >= kd_a
            u_hit = ue and us_a >= kd_a
            if s_hit and u_hit:
                pw_anuria = "both"
            elif s_hit and ue:
                pw_anuria = "scr_only"
            elif u_hit and se:
                pw_anuria = "uo_only"
            elif s_hit and not ue:
                pw_anuria = "scr_stage_uo_not_assessable"
            else:
                pw_anuria = "uo_stage_scr_not_assessable"

        rows.append({
            "cohort_stay_id": sid,
            "base_scr_strict": base,
            "baseline_src_strict": src,
            "scr72_last": sc["scr_last_val"],
            "scr72_t_last": sc["scr_t_last"],
            "scr_eval": se,
            "uo_eval": ue,
            "uo72_rate_mean": uc["uo_rate_mean"],
            "uo72_total_ml": uc["uo_total_ml"],
            "uo_hours_covered": uc["uo_hours_covered"],
            "kd72s_strict_anuria_pathway_dir": pw_anuria,
            "has_scr_post72_in_hosp": has_p72,
            "last_scr_post72_in_hosp": last_p72_scr,
            "scr2x_post72_in_hosp": scr2x_p72,
            "has_scr_gt0_le48": has_scr_gt0_le48,
            **kd,
        })
    return pd.DataFrame(rows)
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
