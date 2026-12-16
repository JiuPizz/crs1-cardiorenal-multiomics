"""Load the CSICU double-header workbook and defensively recompute every formula column.

Excel/WPS formula caches are frequently stale or empty (``NaN`` when read with pandas), so all
derived variables are rebuilt from raw inputs. Cached values are only used as a fallback when
the raw inputs are missing; every fallback / discrepancy is counted (never itemised) for QC.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from .schema import (
    CMH2O_PER_MMHG, DEMO_INTIMES, HEADER_ROW_INDEX, HORIZON_28D_HR, LANDMARK_48H, LANDMARK_72H,
    LONG_REQUIRED, LONG_TEMPLATE_N_COLS, MAIN_COLUMN_ALIASES, MAIN_DATETIME_COLS, MAIN_OPTIONAL,
    MAIN_REQUIRED, MAIN_TEMPLATE_N_COLS, SCR_UMOL_PER_MGDL, SHEET_LONG, SHEET_MAIN,
    STATUS_EXCLUDED, STATUS_PENDING, STATUS_VERIFIED, WINDOW_HOUR_MID, WINDOW_LABELS,
)


@dataclass
class PreparedData:
    cohort: pd.DataFrame          # analysis cohort, surrogate integer IDs only, no timestamps
    long: pd.DataFrame            # 6 rows per analysed patient, surrogate IDs only
    qc: dict = field(default_factory=dict)
    patient_ids: list[str] = field(default_factory=list)          # for the privacy audit only
    sensitive_timestamps: list[str] = field(default_factory=list)  # for the privacy audit only


# ---------------------------------------------------------------------------
# Robust value parsers
# ---------------------------------------------------------------------------
_TRUE = {"1", "1.0", "是", "有", "y", "yes", "true", "t", "阳性", "+"}
_FALSE = {"0", "0.0", "否", "无", "n", "no", "false", "f", "阴性", "-"}


def to_binary(s: pd.Series) -> pd.Series:
    def conv(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return np.nan
        t = str(v).strip().lower()
        if t in _TRUE or re.match(r"^1\s*[-－—_：:]", t):
            return 1.0
        if t in _FALSE or re.match(r"^0\s*[-－—_：:]", t):
            return 0.0
        try:
            return 1.0 if float(t) > 0 else 0.0
        except ValueError:
            return np.nan

    return s.map(conv).astype(float)


def to_excl_esrd(s: pd.Series) -> pd.Series:
    def conv(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return np.nan
        t = str(v).strip().lower()
        if re.match(r"^1\s*[-－—_：:]", t) or "必须排除" in t or t in _TRUE:
            return 1.0
        if re.match(r"^0\s*[-－—_：:]", t) or "符合纳入" in t or t in _FALSE:
            return 0.0
        try:
            return 1.0 if float(t) > 0 else 0.0
        except ValueError:
            return np.nan

    return s.map(conv).astype(float)


def to_num(s: pd.Series) -> pd.Series:
    if s.dtype == object:
        s = s.astype(str).str.replace(",", "", regex=False).str.strip().replace({"": np.nan, "nan": np.nan, "None": np.nan})
    return pd.to_numeric(s, errors="coerce").astype(float)


def to_datetime(s: pd.Series) -> pd.Series:
    out = pd.Series(pd.NaT, index=s.index, dtype="datetime64[ns]")
    num = pd.to_numeric(s, errors="coerce")
    is_serial = num.notna() & (num > 20000) & (num < 80000)  # Excel serial day numbers
    if is_serial.any():
        out.loc[is_serial] = pd.to_datetime("1899-12-30") + pd.to_timedelta(num[is_serial], unit="D")
    rest = ~is_serial & s.notna()
    if rest.any():
        txt = s[rest].astype(str).str.strip().str.replace("/", "-", regex=False)
        out.loc[rest] = pd.to_datetime(txt, errors="coerce", format="mixed")
    return out.dt.floor("min")


def to_sex_male(s: pd.Series) -> pd.Series:
    def conv(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return np.nan
        t = str(v).strip().lower()
        if t in {"m", "male", "男", "1", "1.0"}:
            return 1.0
        if t in {"f", "female", "女", "0", "0.0", "2", "2.0"}:
            return 0.0
        return np.nan

    return s.map(conv).astype(float)


def parse_vital_status(s: pd.Series) -> tuple[pd.Series, pd.Series]:
    """Parse 28d vital status dropdown:
    0 / '0-存活出院/28d在院存活' -> alive (0), ama=0
    1 / '1-28天内院内死亡' -> death (1), ama=0
    2 / '2-危重自动出院(敏感性分析项)' -> censored alive (0) in primary analysis, ama=1
    """
    def conv(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return (np.nan, 0.0)
        t = str(v).strip().lower()
        if not t or t in {"nan", "none"}:
            return (np.nan, 0.0)
        if t in {"2", "2.0"} or re.match(r"^2\s*[-－—_：:]", t) or "自动出院" in t or "危重自动" in t or "ama" in t:
            return (0.0, 1.0)
        if t in {"1", "1.0"} or re.match(r"^1\s*[-－—_：:]", t) or any(k in t for k in ("死亡", "dead", "death", "died", "deceased")):
            return (1.0, 0.0)
        if t in {"0", "0.0"} or re.match(r"^0\s*[-－—_：:]", t) or any(k in t for k in ("存活", "生存", "alive", "survived")):
            return (0.0, 0.0)
        return (np.nan, 0.0)

    res = s.map(conv)
    death = pd.Series([r[0] for r in res], index=s.index, dtype=float)
    ama = pd.Series([r[1] for r in res], index=s.index, dtype=float)
    return death, ama


def to_death(s: pd.Series) -> pd.Series:
    return parse_vital_status(s)[0]


def parse_mcs(s: pd.Series) -> pd.DataFrame:
    txt = s.fillna("").astype(str).str.upper().str.replace(" ", "", regex=False)
    code = pd.to_numeric(s, errors="coerce")
    iabp = txt.str.contains("IABP|主动脉内球囊", regex=True) | code.isin([1, 3])
    ecmo = txt.str.contains("ECMO|ECLS|体外膜", regex=True) | code.isin([2, 3])
    other = txt.str.contains("临时心室辅助|心室辅助|IMPELLA|VAD|LVAD", regex=True) | code.isin([4])
    none = txt.isin(["", "0", "0.0", "无", "NONE", "NO", "否", "N"]) | txt.str.match(r"^0[-－—_：:]") | (code == 0)
    known = iabp | ecmo | other | none
    return pd.DataFrame({
        "mcs_iabp": np.where(known, iabp.astype(float), np.nan),
        "mcs_ecmo": np.where(known, ecmo.astype(float), np.nan),
        "mcs_any": np.where(known, (iabp | ecmo | other).astype(float), np.nan),
    }, index=s.index)


def normalise_category(s: pd.Series, default: str = "Not recorded") -> pd.Series:
    t = s.fillna("").astype(str).str.strip()
    t = t.str.replace(r"\s+", " ", regex=True).str.slice(0, 40)
    return t.where(t != "", default)


SURGERY_MAP = [
    (r"移植|transplant", "Heart transplantation"),
    (r"VAD|心室辅助", "VAD implantation"),
    (r"(CABG|搭桥).*(瓣|valve|AVR|MVR)|(瓣|valve|AVR|MVR).*(CABG|搭桥)", "CABG + valve"),
    (r"主动脉|aort|bentall|夹层|dissection", "Aortic surgery"),
    (r"CABG|搭桥|冠脉旁路", "Isolated CABG"),
    (r"瓣|valve|AVR|MVR|TVR|TAVR|TAVI", "Valve surgery"),
    (r"先心|congenital|ASD|VSD", "Congenital"),
    (r"非手术|未手术|内科|none|no surgery|non-surg", "Non-surgical"),
]


def harmonise_surgery(s: pd.Series) -> pd.Series:
    raw = s.fillna("").astype(str).str.strip()

    def conv(v: str) -> str:
        if not v:
            return "Not recorded"
        for pat, lab in SURGERY_MAP:
            if re.search(pat, v, flags=re.IGNORECASE):
                return lab
        return "Other cardiac surgery"

    return raw.map(conv)


def _hours(a: pd.Series, b: pd.Series) -> pd.Series:
    return (a - b).dt.total_seconds() / 3600.0


# ---------------------------------------------------------------------------
# Workbook loading
# ---------------------------------------------------------------------------
def _detect_header_row(path, sheet: str, max_scan_rows: int = 10) -> int:
    """Scan the first ``max_scan_rows`` rows of ``sheet`` and return the 0-based row index
    containing the English header ``'patient_id'`` (compatible with both row 5 / header=4
    and streamlined row 3 / header=2 templates)."""
    preview = pd.read_excel(
        path, sheet_name=sheet, header=None, nrows=max_scan_rows, dtype=object, engine="openpyxl"
    )
    for idx in range(len(preview)):
        cells = {
            str(v).strip()
            for v in preview.iloc[idx].tolist()
            if v is not None and not (isinstance(v, float) and np.isnan(v))
        }
        if "patient_id" in cells:
            return idx
    raise ValueError(
        f"sheet '{sheet}' does not contain a 'patient_id' header row within the first {max_scan_rows} rows"
    )


def _read_sheet(
    path,
    sheet: str,
    required: list[str],
    aliases: dict[str, str] | None = None,
    optional: set[str] | None = None,
) -> tuple[pd.DataFrame, dict]:
    hdr_idx = _detect_header_row(path, sheet)
    df = pd.read_excel(path, sheet_name=sheet, header=hdr_idx, dtype=object, engine="openpyxl")
    df.columns = [str(c).strip() for c in df.columns]
    n_raw_cols = int(df.shape[1])

    renamed_applied: list[str] = []
    if aliases:
        rename_map = {}
        existing = set(df.columns)
        for old_name, new_name in aliases.items():
            if old_name in existing and new_name not in existing:
                rename_map[old_name] = new_name
                renamed_applied.append(f"{old_name} -> {new_name}")
        if rename_map:
            df = df.rename(columns=rename_map)

    opt = optional or set()
    missing_opt = [c for c in required if c in opt and c not in df.columns]
    for c in missing_opt:
        df[c] = ""
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"sheet '{sheet}' lacks required English header columns (row {hdr_idx + 1}): {missing}"
        )
    n_present_required = len(required) - len(missing_opt)
    meta = {
        "header_row_1based": int(hdr_idx + 1),
        "n_template_columns_detected": n_raw_cols,
        "n_extra_columns_dropped": int(max(0, n_raw_cols - n_present_required)),
        "renamed_columns_applied": renamed_applied,
        "optional_columns_absent": missing_opt,
    }
    # Drop every non-required column immediately (free text, data-entry metadata...).
    return df[required].copy(), meta


def load_workbook(path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    main, meta_m = _read_sheet(
        path, SHEET_MAIN, MAIN_REQUIRED, aliases=MAIN_COLUMN_ALIASES, optional=MAIN_OPTIONAL
    )
    long, meta_l = _read_sheet(path, SHEET_LONG, LONG_REQUIRED)
    meta = {
        "main_sheet": {**meta_m, "expected_template_columns": MAIN_TEMPLATE_N_COLS},
        "long_sheet": {**meta_l, "expected_template_columns": LONG_TEMPLATE_N_COLS},
    }
    return main, long, meta


# ---------------------------------------------------------------------------
# Main-table recomputation
# ---------------------------------------------------------------------------
class _Counter(dict):
    def add(self, key: str, n) -> None:
        self[key] = int(self.get(key, 0)) + int(n)


def _derive(new: pd.Series, cached: pd.Series, name: str, ctr: _Counter, tol: float = 0.05) -> pd.Series:
    cached_num = to_num(cached)
    ctr.add(f"{name}__cache_empty", int(cached_num.isna().sum()))
    both = new.notna() & cached_num.notna()
    disc = both & ((new - cached_num).abs() > tol * np.maximum(1.0, cached_num.abs()))
    ctr.add(f"{name}__cache_discrepant_overridden", int(disc.sum()))
    fallback = new.isna() & cached_num.notna()
    ctr.add(f"{name}__raw_missing_cache_fallback", int(fallback.sum()))
    return new.where(new.notna(), cached_num)


def recompute_main(main: pd.DataFrame, ctr: _Counter) -> pd.DataFrame:
    d = pd.DataFrame(index=main.index)
    d["patient_id"] = main["patient_id"].astype(str).str.strip()
    d["record_status"] = main["record_status"].fillna("").astype(str).str.strip()
    d["eligibility_status"] = main["eligibility_status"].fillna("").astype(str).str.strip()
    for c in MAIN_DATETIME_COLS:
        d[c] = to_datetime(main[c])

    d["age_yr"] = to_num(main["age_yr"])
    d["male"] = to_sex_male(main["sex"])
    d["weight_kg"] = to_num(main["weight_kg"])
    d.loc[(d["weight_kg"] < 25) | (d["weight_kg"] > 250), "weight_kg"] = np.nan
    d["primary_dx"] = normalise_category(main["primary_crs_risk_dx"])
    cs_col_bin = to_binary(main["cardiogenic_shock"])
    cs_col_txt = main["cardiogenic_shock"].fillna("").astype(str)
    dx = main["primary_crs_risk_dx"].fillna("").astype(str)
    shock_pat = r"休克|LCOS|\bCS\b|低心排|cardiogenic\s*shock"
    cs_is_1 = (cs_col_bin == 1.0) | dx.str.contains(shock_pat, case=False, regex=True) | cs_col_txt.str.contains(shock_pat, case=False, regex=True)
    cs_known = cs_is_1 | (cs_col_bin == 0.0) | (dx.str.strip() != "")
    d["cardiogenic_shock"] = np.where(cs_known, cs_is_1.astype(float), np.nan)
    d["lcos_flag"] = dx.str.contains("LCOS|低心排|低心输出|low cardiac output", case=False, regex=True).astype(float)
    d["shock_or_lcos"] = ((d["cardiogenic_shock"] == 1) | (d["lcos_flag"] == 1)).astype(float)
    d["surgery_group"] = harmonise_surgery(main["surgery_type"])
    d["cpb_minutes"] = to_num(main["cpb_time_min"])
    d["excl_esrd_transplant"] = to_excl_esrd(main["excl_esrd_transplant"]).fillna(0.0)
    d["baseline_ckd"] = to_binary(main["baseline_ckd"]).fillna(0.0)

    # --- ICU LOS from exact timestamps -------------------------------------------------------
    d["icu_los_hr"] = _derive(_hours(d["icu_outtime"], d["icu_intime"]), main["icu_los_hr"], "icu_los_hr", ctr)
    d.loc[d["icu_los_hr"] < 0, "icu_los_hr"] = np.nan

    # --- Zero-look-ahead baseline SCr: [-7d,0h] -> [0,6h] -> (6,24h] ---------------------------
    pre7 = to_num(main["pre_icu_7d_min_scr_umol"])
    s06 = to_num(main["icu_0_6h_min_scr_umol"])
    s624 = to_num(main["icu_6_24h_first_scr_umol"])
    for s in (pre7, s06, s624):
        s.loc[(s <= 0) | (s > 3000)] = np.nan
    base = pre7.copy()
    src = pd.Series(np.where(pre7.notna(), "pre_icu_7d_lowest", None), index=main.index, dtype=object)
    m = base.isna() & s06.notna()
    base[m] = s06[m]
    src[m] = "icu_0_6h_lowest"
    m = base.isna() & s624.notna()
    base[m] = s624[m]
    src[m] = "icu_6_24h_first"
    d["baseline_scr_umol"] = _derive(base, main["baseline_scr_umol"], "baseline_scr_umol", ctr)
    src[src.isna() & d["baseline_scr_umol"].notna()] = "cached_value_fallback"
    d["baseline_scr_source"] = src.fillna("missing")
    d["baseline_scr_mgdl"] = d["baseline_scr_umol"] / SCR_UMOL_PER_MGDL
    ctr.add("baseline_scr_mgdl__cache_discrepant_overridden", int(
        (to_num(main["baseline_scr_mgdl"]).notna() & d["baseline_scr_mgdl"].notna()
         & ((to_num(main["baseline_scr_mgdl"]) - d["baseline_scr_mgdl"]).abs() > 0.05)).sum()))

    d["non_renal_sofa"] = to_num(main["non_renal_sofa"])
    d["baseline_lactate"] = to_num(main["baseline_lactate"])
    d.loc[(d["baseline_lactate"] < 0) | (d["baseline_lactate"] > 40), "baseline_lactate"] = np.nan
    d["lactate_missing"] = d["baseline_lactate"].isna().astype(float)
    d["baseline_np_pgml"] = to_num(main["baseline_np_pgml"])
    d["baseline_lvef_pct"] = to_num(main["baseline_lvef_pct"])
    d.loc[(d["baseline_lvef_pct"] < 3) | (d["baseline_lvef_pct"] > 90), "baseline_lvef_pct"] = np.nan
    d = d.join(parse_mcs(main["mcs_support"]))

    # --- Outcomes ----------------------------------------------------------------------------
    d["established_aki_0_24h"] = to_binary(main["established_aki_0_24h"])
    for c in ("kdigo_stage_48h", "kdigo_stage_7d"):
        v = to_num(main[c])
        d[c] = v.where(v.isin([0, 1, 2, 3]))
    d["pure_scr_aki_stage23"] = to_binary(main["pure_scr_aki_stage23"])

    crrt_flag = to_binary(main["crrt_any"])
    onset = _hours(d["crrt_start_time"], d["icu_intime"])
    ctr.add("crrt_time_present_but_flag_not_1_set_to_1", int((onset.notna() & (crrt_flag != 1)).sum()))
    crrt_flag = crrt_flag.where(~onset.notna(), 1.0).fillna(0.0)
    ctr.add("crrt_onset_before_icu_admission_clamped_to_0h", int((onset < 0).sum()))
    onset = onset.clip(lower=0.0)
    onset = _derive(onset.where(crrt_flag == 1), main["crrt_onset_hr"].where(crrt_flag == 1), "crrt_onset_hr", ctr)
    ctr.add("crrt_flag_1_but_onset_unknown", int(((crrt_flag == 1) & onset.isna()).sum()))
    d["crrt_any"] = crrt_flag
    d["crrt_onset_hr"] = onset

    death_raw, ama_flag = parse_vital_status(main["vital_status_28d"])
    d["vital_status_ama_critical"] = ama_flag
    t_out = _derive(_hours(d["outcome_datetime"], d["icu_intime"]), main["outcome_time_hr"], "outcome_time_hr", ctr)
    t_out = t_out.where(t_out >= 0)
    # Fallback for surviving patients (non-death) with missing outcome_datetime:
    # use icu_los_hr (if valid > 0) else 672.0h (28d) so survivors are never dropped.
    alive_missing_tout = (death_raw == 0.0) & t_out.isna()
    icu_valid = d["icu_los_hr"].notna() & (d["icu_los_hr"] > 0.0)
    fb_icu = alive_missing_tout & icu_valid
    fb_672 = alive_missing_tout & ~icu_valid
    ctr.add("outcome_time_hr__alive_fallback_to_icu_los_hr", int(fb_icu.sum()))
    ctr.add("outcome_time_hr__alive_fallback_to_672h", int(fb_672.sum()))
    t_out = t_out.where(~fb_icu, d["icu_los_hr"])
    t_out = t_out.where(~fb_672, HORIZON_28D_HR)
    # Surviving patients cannot be discharged from hospital before ICU discharge.
    alive_below_icu = (death_raw == 0.0) & icu_valid & t_out.notna() & (t_out < d["icu_los_hr"])
    ctr.add("outcome_time_hr__alive_raised_to_icu_los_hr", int(alive_below_icu.sum()))
    t_out = t_out.where(~alive_below_icu, d["icu_los_hr"])

    late_death = (death_raw == 1) & (t_out > HORIZON_28D_HR)
    ctr.add("death_recorded_after_672h_recoded_alive_at_28d", int(late_death.sum()))
    death28 = death_raw.where(~late_death, 0.0)
    d["death_28d"] = death28
    d["outcome_time_hr"] = t_out.clip(upper=HORIZON_28D_HR)

    crrt28 = (d["crrt_any"] == 1) & d["crrt_onset_hr"].notna() & (d["crrt_onset_hr"] <= HORIZON_28D_HR)
    d["post_48h_new_crrt"] = (crrt28 & (d["crrt_onset_hr"] > LANDMARK_48H)).astype(float)
    d["post_72h_new_crrt"] = (crrt28 & (d["crrt_onset_hr"] > LANDMARK_72H)).astype(float)

    def landmark_flag(t0: float) -> pd.Series:
        known_onset = ~((d["crrt_any"] == 1) & d["crrt_onset_hr"].isna())
        crrt_free = ~((d["crrt_any"] == 1) & (d["crrt_onset_hr"] <= t0))
        under_obs = (d["outcome_time_hr"] > t0) | (
            (d["death_28d"] == 0.0) & ((d["outcome_time_hr"] >= t0) | (d["icu_los_hr"].notna() & (d["icu_los_hr"] >= t0)))
        )
        valid = d["outcome_time_hr"].notna() & known_onset
        return pd.Series(np.where(valid, (under_obs & crrt_free).astype(float), np.nan), index=d.index)

    for t0, col in ((LANDMARK_48H, "landmark_48h_alive_crrt_free"), (LANDMARK_72H, "landmark_72h_alive_crrt_free")):
        new = landmark_flag(t0)
        cached = to_binary(main[col])
        ctr.add(f"{col}__cache_discrepant_overridden", int((new.notna() & cached.notna() & (new != cached)).sum()))
        d[col] = new

    final_scr = to_num(main["final_scr_28d_umol"])
    final_scr.loc[(final_scr <= 0) | (final_scr > 3000)] = np.nan
    d["final_scr_28d_umol"] = final_scr
    ps2 = pd.Series(np.where(final_scr.notna() & d["baseline_scr_umol"].notna(),
                             (final_scr >= 2.0 * d["baseline_scr_umol"]).astype(float), np.nan), index=d.index)
    ctr.add("persistent_scr_2x_unassessable_set_0", int(ps2.isna().sum()))
    d["persistent_scr_2x"] = ps2.fillna(0.0)
    d["make28_composite"] = (((d["death_28d"] == 1) | crrt28 | (d["persistent_scr_2x"] == 1))).astype(float)
    d.loc[d["death_28d"].isna() & ~crrt28 & (d["persistent_scr_2x"] != 1), "make28_composite"] = np.nan
    for col in ("persistent_scr_2x", "make28_composite", "post_48h_new_crrt", "post_72h_new_crrt"):
        cached = to_binary(main[col])
        ctr.add(f"{col}__cache_discrepant_overridden", int((d[col].notna() & cached.notna() & (d[col] != cached)).sum()))
    return d


# ---------------------------------------------------------------------------
# Long-table recomputation
# ---------------------------------------------------------------------------
def recompute_long(long: pd.DataFrame, weight_by_pid: pd.Series, ctr: _Counter) -> pd.DataFrame:
    g = pd.DataFrame(index=long.index)
    g["patient_id"] = long["patient_id"].astype(str).str.strip()
    g["window_idx"] = to_num(long["window_idx"])
    lab = long["window_label"].fillna("").astype(str).str.replace(" ", "", regex=False)
    lab_idx = lab.map({w: i for i, w in enumerate(WINDOW_LABELS)})
    hm_idx = to_num(long["hour_mid"]).map({h: i for i, h in enumerate(WINDOW_HOUR_MID)})
    fill = g["window_idx"].isna()
    ctr.add("window_idx_missing_inferred_from_label_or_hour_mid", int(fill.sum()))
    g.loc[fill, "window_idx"] = lab_idx[fill].fillna(hm_idx[fill])
    g = g[g["window_idx"].isin(range(6))].copy()
    g["window_idx"] = g["window_idx"].astype(int)

    src = long.loc[g.index]
    num = {c: to_num(src[c]) for c in (
        "scr_umol", "urine_ml_12h", "fluid_in_ml_12h", "other_out_ml_12h", "net_fb_direct_ml",
        "map_direct_mmhg", "sbp_opt_mmhg", "dbp_opt_mmhg", "cvp_raw", "iv_furosemide_eq_mg",
        "vis_score", "art_ph", "bicarb_mmol")}
    for c, (lo, hi) in {"scr_umol": (5, 3000), "urine_ml_12h": (0, 15000), "fluid_in_ml_12h": (0, 30000),
                        "other_out_ml_12h": (0, 30000), "map_direct_mmhg": (15, 200), "sbp_opt_mmhg": (30, 300),
                        "dbp_opt_mmhg": (10, 200), "cvp_raw": (-10, 60), "art_ph": (6.5, 8.0),
                        "bicarb_mmol": (2, 60), "vis_score": (0, 1000), "iv_furosemide_eq_mg": (0, 5000)}.items():
        bad = num[c].notna() & ((num[c] < lo) | (num[c] > hi))
        ctr.add(f"implausible_set_missing__{c}", int(bad.sum()))
        num[c] = num[c].where(~bad)

    g["scr_umol"] = num["scr_umol"]
    g["scr_mgdl"] = _derive(g["scr_umol"] / SCR_UMOL_PER_MGDL, src["scr_mgdl"], "scr_mgdl", ctr, tol=0.02)
    g["log_scr"] = np.log(g["scr_mgdl"].where(g["scr_mgdl"] > 0))
    g["urine_ml_12h"] = num["urine_ml_12h"]
    w = g["patient_id"].map(weight_by_pid)
    g["uo_ml_kg_h"] = g["urine_ml_12h"] / (w * 12.0)
    g["log1p_uo"] = np.log1p(g["urine_ml_12h"])

    comp_ok = num["fluid_in_ml_12h"].notna() & g["urine_ml_12h"].notna()
    ctr.add("net_fb_other_out_missing_treated_as_0", int((comp_ok & num["other_out_ml_12h"].isna() & num["net_fb_direct_ml"].isna()).sum()))
    fb_comp = (num["fluid_in_ml_12h"] - g["urine_ml_12h"] - num["other_out_ml_12h"].fillna(0.0)).where(comp_ok)
    fb = num["net_fb_direct_ml"].where(num["net_fb_direct_ml"].notna(), fb_comp)
    ctr.add("net_fb_from_components", int((num["net_fb_direct_ml"].isna() & fb_comp.notna()).sum()))
    g["net_fb_ml_12h"] = _derive(fb, src["net_fb_ml_12h"], "net_fb_ml_12h", ctr)
    g["asinh_fb"] = np.arcsinh(g["net_fb_ml_12h"] / 500.0)

    map_calc = (num["sbp_opt_mmhg"] + 2.0 * num["dbp_opt_mmhg"]) / 3.0
    mp = num["map_direct_mmhg"].where(num["map_direct_mmhg"].notna(), map_calc)
    ctr.add("map_from_sbp_dbp", int((num["map_direct_mmhg"].isna() & map_calc.notna()).sum()))
    g["map_mmhg"] = _derive(mp, src["map_mmhg"], "map_mmhg", ctr)

    unit = src["cvp_unit"].fillna("").astype(str).str.lower().str.replace(" ", "", regex=False).str.replace("₂", "2")
    is_cmh2o = unit.str.contains("cmh2o|cmh20|厘米水柱|cm水柱", regex=True)
    ctr.add("cvp_converted_from_cmH2O", int((is_cmh2o & num["cvp_raw"].notna()).sum()))
    ctr.add("cvp_unit_blank_assumed_mmHg", int(((unit == "") & num["cvp_raw"].notna()).sum()))
    cvp = num["cvp_raw"].where(~is_cmh2o, num["cvp_raw"] / CMH2O_PER_MMHG)
    g["cvp_mmhg"] = _derive(cvp, src["cvp_mmhg"], "cvp_mmhg", ctr)
    g["rpp_mmhg"] = g["map_mmhg"] - g["cvp_mmhg"]

    g["iv_furosemide_eq_mg"] = num["iv_furosemide_eq_mg"]
    g["acetazolamide_01"] = to_binary(src["acetazolamide_01"])
    g["vis_score"] = num["vis_score"]
    g["mech_vent_01"] = to_binary(src["mech_vent_01"])
    g["art_ph"] = num["art_ph"]
    g["bicarb_mmol"] = num["bicarb_mmol"]
    return g


# ---------------------------------------------------------------------------
# Orchestration: demo-row removal, status handling, eligibility, surrogate IDs
# ---------------------------------------------------------------------------
def _scr_slope_per_window(sub: pd.DataFrame, base_mgdl: float) -> list[float]:
    """Replicates sql/mimic/03_72h_timeseries.sql: single value per window -> scr - previous LOCF anchor."""
    out, anchor = [], (base_mgdl if np.isfinite(base_mgdl) else np.nan)
    for v in sub["scr_mgdl"].tolist():
        if np.isfinite(v) and np.isfinite(anchor):
            out.append(round(float(v - anchor), 4))
        else:
            out.append(np.nan)
        if np.isfinite(v):
            anchor = v
    return out


def _backfill_kdigo_from_long(main: pd.DataFrame, long: pd.DataFrame, ctr: _Counter) -> None:
    """Backfill missing KDIGO / AKI columns on ``main`` from 0-72h longitudinal SCr, urine output,
    and CRRT onset timestamps."""
    need_cols = ("established_aki_0_24h", "kdigo_stage_48h", "kdigo_stage_7d", "pure_scr_aki_stage23")
    if not any(main[c].isna().any() for c in need_cols):
        return
    by_pid = {pid: grp for pid, grp in long.groupby("patient_id", sort=False)}
    filled = {c: 0 for c in need_cols}

    def scr_stage(sub: pd.DataFrame, base: float) -> float:
        vals = sub["scr_mgdl"].dropna()
        if vals.empty or not np.isfinite(base) or base <= 0:
            return np.nan
        peak = float(vals.max())
        ratio = peak / base
        rise = peak - base
        if ratio >= 3.0 or peak >= 4.0:
            return 3.0
        if ratio >= 2.0:
            return 2.0
        if ratio >= 1.5 or rise >= 0.3:
            return 1.0
        return 0.0

    def uo_stage(sub: pd.DataFrame) -> float:
        vals = sub["uo_ml_kg_h"].dropna()
        if vals.empty:
            return np.nan
        if (vals == 0.0).any() or int((vals < 0.3).sum()) >= 2:
            return 3.0
        if (vals < 0.5).any():
            return 2.0
        return 0.0

    for idx, row in main.iterrows():
        if not any(pd.isna(row[c]) for c in need_cols):
            continue
        pid = row["patient_id"]
        sub = by_pid.get(pid)
        base = float(row["baseline_scr_mgdl"]) if pd.notna(row["baseline_scr_mgdl"]) else np.nan
        crrt_any = row["crrt_any"] == 1.0
        crrt_hr = float(row["crrt_onset_hr"]) if pd.notna(row["crrt_onset_hr"]) else np.nan

        def stage_up_to(max_w: int, hr_cap: float) -> tuple[float, float]:
            s_scr = scr_stage(sub[sub["window_idx"] <= max_w], base) if sub is not None else np.nan
            s_uo = uo_stage(sub[sub["window_idx"] <= max_w]) if sub is not None else np.nan
            cands = [v for v in (s_scr, s_uo) if np.isfinite(v)]
            if crrt_any and np.isfinite(crrt_hr) and crrt_hr <= hr_cap:
                cands.append(3.0)
            comb = max(cands) if cands else np.nan
            return comb, s_scr

        s24, _ = stage_up_to(1, 24.0)
        s48, _ = stage_up_to(3, 48.0)
        s72, scr72 = stage_up_to(5, 168.0)

        if pd.isna(row["established_aki_0_24h"]) and np.isfinite(s24):
            main.at[idx, "established_aki_0_24h"] = 1.0 if s24 >= 1.0 else 0.0
            filled["established_aki_0_24h"] += 1
        if pd.isna(row["kdigo_stage_48h"]) and np.isfinite(s48):
            main.at[idx, "kdigo_stage_48h"] = s48
            filled["kdigo_stage_48h"] += 1
        if pd.isna(row["kdigo_stage_7d"]):
            k48_now = main.at[idx, "kdigo_stage_48h"]
            cands7 = [v for v in (k48_now, s72) if pd.notna(v) and np.isfinite(v)]
            if cands7:
                main.at[idx, "kdigo_stage_7d"] = float(max(cands7))
                filled["kdigo_stage_7d"] += 1
        if pd.isna(row["pure_scr_aki_stage23"]) and np.isfinite(scr72):
            main.at[idx, "pure_scr_aki_stage23"] = 1.0 if scr72 >= 2.0 else 0.0
            filled["pure_scr_aki_stage23"] += 1

    for c, n in filled.items():
        ctr.add(f"{c}__backfilled_from_long", n)


def prepare(path, seed: int = 20261211) -> PreparedData:
    raw_main, raw_long, meta = load_workbook(path)
    ctr = _Counter()
    qc: dict = {
        "workbook_structure": meta,
        "renamed_columns_applied": list(meta["main_sheet"].get("renamed_columns_applied", [])),
        "record_status_column_present": "record_status" not in meta["main_sheet"].get("optional_columns_absent", []),
    }

    raw_main = raw_main[~raw_main["patient_id"].isna() | raw_main.notna().sum(axis=1).gt(2)].reset_index(drop=True)
    qc["n_rows_main_sheet_nonblank"] = int(len(raw_main))
    qc["n_rows_long_sheet"] = int(len(raw_long))

    # --- 1. Template demo rows (first 3 data rows with built-in demo timestamps) ---------------
    demo_ts = set(pd.to_datetime(DEMO_INTIMES))
    head3 = to_datetime(raw_main["icu_intime"].iloc[:3])
    demo_mask = pd.Series(False, index=raw_main.index)
    demo_mask.iloc[: len(head3)] = head3.isin(demo_ts).to_numpy()
    demo_ids = set(raw_main.loc[demo_mask, "patient_id"].astype(str).str.strip())
    qc["template_demo_rows_detected_and_removed"] = int(demo_mask.sum())
    raw_main = raw_main.loc[~demo_mask].reset_index(drop=True)
    raw_long = raw_long.loc[~raw_long["patient_id"].astype(str).str.strip().isin(demo_ids)].reset_index(drop=True)

    main = recompute_main(raw_main, ctr)
    dup = main["patient_id"].duplicated(keep="first")
    qc["duplicate_patient_rows_removed"] = int(dup.sum())
    main = main.loc[~dup].reset_index(drop=True)

    long = recompute_long(raw_long, main.set_index("patient_id")["weight_kg"], ctr)
    dup_w = long.duplicated(["patient_id", "window_idx"], keep="first")
    qc["duplicate_patient_window_rows_removed"] = int(dup_w.sum())
    long = long.loc[~dup_w]
    _backfill_kdigo_from_long(main, long, ctr)

    # --- 2. Record status (raw counts for QC, never IDs) --------------------------------------
    status_counts = main["record_status"].replace("", "(blank)").value_counts().to_dict()
    qc["record_status_counts_raw"] = {str(k): int(v) for k, v in status_counts.items()}

    phys_cols = ["scr_umol", "urine_ml_12h", "net_fb_ml_12h", "map_mmhg"]
    has_phys = long.groupby("patient_id")[phys_cols].apply(lambda x: bool(x.notna().any().any()))
    main["has_physiology"] = main["patient_id"].map(has_phys).fillna(False).astype(bool)
    main["has_intime"] = main["icu_intime"].notna()

    flow = []
    n0 = len(main)
    flow.append({"step": "Non-demo, non-duplicate workbook rows", "n": n0})
    excl_status = main["record_status"] == STATUS_EXCLUDED
    flow.append({"step": f"Excluded: record_status == '{STATUS_EXCLUDED}'", "n": int(excl_status.sum())})
    empty = ~excl_status & ~(main["has_intime"] & main["has_physiology"])
    flow.append({"step": "Excluded: empty template row (no valid ICU admission time or 0-72h physiology)", "n": int(empty.sum())})
    keep = ~excl_status & ~empty
    pending_kept = keep & (main["record_status"] != STATUS_VERIFIED)
    qc["records_included_despite_status_not_verified"] = {
        "status_pending_or_blank_with_valid_data": int((pending_kept & main["record_status"].isin([STATUS_PENDING, ""])).sum()),
        "status_other_text_with_valid_data": int((pending_kept & ~main["record_status"].isin([STATUS_PENDING, ""])).sum()),
    }
    elig_text_excl = main["eligibility_status"].str.contains("排除|不符合|exclude|ineligible", case=False, regex=True)
    crit = {
        "Excluded: age < 18 years": main["age_yr"].isna() | (main["age_yr"] < 18),
        "Excluded: ICU stay < 24 h (recomputed from timestamps)": main["icu_los_hr"].isna() | (main["icu_los_hr"] < 24),
        "Excluded: ESRD / pre-ICU maintenance dialysis / kidney transplant": main["excl_esrd_transplant"] == 1,
        "Excluded: eligibility_status marked as excluded by investigator": elig_text_excl,
        "Excluded: missing 28-day vital status or outcome time": main["death_28d"].isna() | main["outcome_time_hr"].isna(),
    }
    for label, m in crit.items():
        n_ex = int((keep & m).sum())
        flow.append({"step": label, "n": n_ex})
        keep = keep & ~m
    flow.append({"step": "Final CSICU analysis cohort", "n": int(keep.sum())})
    qc["cohort_flow"] = flow
    qc["vital_status_28d_ama_critical_discharge_counts"] = {
        "non_demo_rows_n": int((main["vital_status_ama_critical"] == 1).sum()),
        "analysis_cohort_n": int((main.loc[keep, "vital_status_ama_critical"] == 1).sum()),
    }
    qc["eligibility_status_text_counts"] = {str(k): int(v) for k, v in main["eligibility_status"].replace("", "(blank)").value_counts().to_dict().items()}

    audit_ids = sorted(set(main["patient_id"]) | demo_ids)
    audit_ts = []
    for c in MAIN_DATETIME_COLS:
        audit_ts += [t.strftime("%Y-%m-%d %H:%M") for t in main[c].dropna()]

    cohort = main.loc[keep].copy()
    # --- 3. Surrogate IDs (random permutation; original IDs never leave Python) ---------------
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(cohort)) + 1
    id_map = dict(zip(cohort["patient_id"], perm))
    cohort["cohort_stay_id"] = cohort["patient_id"].map(id_map).astype(int)

    long = long[long["patient_id"].isin(id_map)].copy()
    grid = pd.MultiIndex.from_product([list(id_map), range(6)], names=["patient_id", "window_idx"]).to_frame(index=False)
    n_obs_windows = int(len(long))
    n_complete = int((long.groupby("patient_id")["window_idx"].nunique() == 6).sum())
    long = grid.merge(long, on=["patient_id", "window_idx"], how="left")
    qc["long_table"] = {
        "expected_windows": int(len(grid)),
        "observed_windows": n_obs_windows,
        "patients_with_complete_6_windows": n_complete,
        "windows_added_as_missing": int(len(grid) - n_obs_windows),
    }
    long["cohort_stay_id"] = long["patient_id"].map(id_map).astype(int)
    long["window_label"] = long["window_idx"].map(dict(enumerate(WINDOW_LABELS)))
    long["hour_mid"] = long["window_idx"].map(dict(enumerate(WINDOW_HOUR_MID)))
    base_map = cohort.set_index("patient_id")["baseline_scr_mgdl"]
    long = long.sort_values(["cohort_stay_id", "window_idx"])
    long["scr_slope_12h"] = np.concatenate([
        _scr_slope_per_window(sub, float(base_map.get(pid, np.nan)))
        for pid, sub in long.groupby("patient_id", sort=False)
    ]) if len(long) else []

    # --- 4. Missingness (aggregate %) ---------------------------------------------------------
    miss_main = ["age_yr", "male", "weight_kg", "baseline_scr_umol", "non_renal_sofa", "baseline_lactate",
                 "baseline_np_pgml", "baseline_lvef_pct", "cpb_minutes", "kdigo_stage_48h", "final_scr_28d_umol"]
    qc["missingness_pct_analysis_cohort"] = {c: round(100.0 * float(cohort[c].isna().mean()), 2) if len(cohort) else None for c in miss_main}
    miss_long = ["scr_umol", "urine_ml_12h", "net_fb_ml_12h", "map_mmhg", "cvp_mmhg", "rpp_mmhg", "vis_score"]
    qc["missingness_pct_windows"] = {c: round(100.0 * float(long[c].isna().mean()), 2) if len(long) else None for c in miss_long}
    qc["baseline_scr_source_counts"] = {str(k): int(v) for k, v in cohort["baseline_scr_source"].value_counts().to_dict().items()}
    med_scr = float(np.nanmedian(long["scr_umol"])) if long["scr_umol"].notna().any() else np.nan
    qc["unit_sanity"] = {
        "median_window_scr_umol": round(med_scr, 1) if np.isfinite(med_scr) else None,
        "possible_mgdl_entered_in_umol_column": bool(np.isfinite(med_scr) and med_scr < 20.0),
    }
    qc["recomputation_counters"] = dict(sorted(ctr.items()))

    keep_cohort_cols = [
        "cohort_stay_id", "age_yr", "male", "weight_kg", "primary_dx", "cardiogenic_shock", "lcos_flag",
        "shock_or_lcos", "surgery_group", "cpb_minutes", "baseline_ckd", "icu_los_hr", "baseline_scr_umol",
        "baseline_scr_mgdl", "baseline_scr_source", "non_renal_sofa", "baseline_lactate", "lactate_missing",
        "baseline_np_pgml", "baseline_lvef_pct", "mcs_iabp", "mcs_ecmo", "mcs_any", "established_aki_0_24h",
        "kdigo_stage_48h", "kdigo_stage_7d", "pure_scr_aki_stage23", "crrt_any", "crrt_onset_hr",
        "post_48h_new_crrt", "post_72h_new_crrt", "death_28d", "outcome_time_hr", "landmark_48h_alive_crrt_free",
        "landmark_72h_alive_crrt_free", "final_scr_28d_umol", "persistent_scr_2x", "make28_composite",
    ]
    keep_long_cols = [
        "cohort_stay_id", "window_idx", "hour_mid", "scr_umol", "scr_mgdl", "log_scr", "scr_slope_12h",
        "urine_ml_12h", "uo_ml_kg_h", "log1p_uo", "net_fb_ml_12h", "asinh_fb", "map_mmhg", "cvp_mmhg",
        "rpp_mmhg", "iv_furosemide_eq_mg", "acetazolamide_01", "vis_score", "mech_vent_01", "art_ph", "bicarb_mmol",
    ]
    cohort_out = cohort[keep_cohort_cols].sort_values("cohort_stay_id").reset_index(drop=True)
    long_out = long[keep_long_cols].reset_index(drop=True)
    assert "patient_id" not in cohort_out.columns and "patient_id" not in long_out.columns
    assert not any(str(t).startswith("datetime") for t in cohort_out.dtypes.astype(str)), "timestamps must not leave Python"
    return PreparedData(cohort=cohort_out, long=long_out, qc=qc, patient_ids=audit_ids, sensitive_timestamps=audit_ts)
