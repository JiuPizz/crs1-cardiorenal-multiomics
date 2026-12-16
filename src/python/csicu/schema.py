"""Workbook schema & constants for the CSICU CRS-1 external validation template.

Both sheets use a double-header layout: rows 1-4 are Chinese titles / labels / units /
instructions; row 5 (pandas ``header=4`` / R ``skip=4``) carries the English variable names.
Only the columns enumerated here are ever retained after loading; all other template columns
(free-text remarks, data-entry metadata, etc.) are dropped immediately at read time.
"""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]

SHEET_MAIN = "01_患者基线与结局主表"
SHEET_LONG = "02_0至72h六窗口动态纵表"
HEADER_ROW_INDEX = 4  # Python header=4  <->  R skip=4

# Absolute red line: the agent/development workflow must never touch this directory.
PROTECTED_PRIVATE_DIR = Path("/Users/z/Desktop/private_hospital_data")
MOCK_DIR = REPO_ROOT / "data" / "mock"
MOCK_XLSX = MOCK_DIR / "mock_CSICU_Dataset.xlsx"

# ---------------------------------------------------------------------------
# Sheet 01: patient-level baseline & outcome master table
# ---------------------------------------------------------------------------
MAIN_ID_ELIG = [
    "patient_id", "record_status", "icu_intime", "icu_outtime", "icu_los_hr", "age_yr", "sex",
    "weight_kg", "primary_crs_risk_dx", "cardiogenic_shock", "surgery_type", "cpb_time_min",
    "excl_esrd_transplant", "baseline_ckd", "eligibility_status",
]
MAIN_BASELINE = [
    "pre_icu_7d_min_scr_umol", "icu_0_6h_min_scr_umol", "icu_6_24h_first_scr_umol",
    "baseline_scr_umol", "baseline_scr_mgdl", "baseline_scr_source", "non_renal_sofa",
    "baseline_lactate", "lactate_missing", "baseline_np_pgml", "baseline_lvef_pct", "mcs_support",
]
MAIN_OUTCOME = [
    "established_aki_0_24h", "kdigo_stage_48h", "kdigo_stage_7d", "pure_scr_aki_stage23",
    "crrt_any", "crrt_start_time", "crrt_onset_hr", "post_48h_new_crrt", "post_72h_new_crrt",
    "vital_status_28d", "outcome_datetime", "outcome_time_hr", "landmark_48h_alive_crrt_free",
    "landmark_72h_alive_crrt_free", "final_scr_28d_umol", "persistent_scr_2x", "make28_composite",
]
MAIN_REQUIRED = MAIN_ID_ELIG + MAIN_BASELINE + MAIN_OUTCOME
MAIN_OPTIONAL = {"record_status"}
MAIN_TEMPLATE_N_COLS = 56
MAIN_COLUMN_ALIASES: dict[str, str] = {
    "baseline_ntprobnp_pgml": "baseline_np_pgml",
    "n_scr_windows_72h": "n_valid_windows_72h",
    "scr_w4_mean_mgdl": "scr_48h_last_mgdl",
    "scr_w6_mean_mgdl": "scr_72h_last_mgdl",
    "aki_adjudicated_24h": "established_aki_0_24h",
    "kdigo_adjudicated_48h": "kdigo_stage_48h",
    "kdigo_adjudicated_7d": "kdigo_stage_7d",
    "scr_2x_proxy_72h": "pure_scr_aki_stage23",
    # Backward compatibility with earlier draft column names
    "sim_aki_adjudicated_24h": "established_aki_0_24h",
    "sim_kdigo_adjudicated_48h": "kdigo_stage_48h",
    "sim_kdigo_adjudicated_7d": "kdigo_stage_7d",
}

MAIN_DATETIME_COLS = ["icu_intime", "icu_outtime", "crrt_start_time", "outcome_datetime"]
# Derived (formula) columns that are always recomputed from raw inputs in Python.
MAIN_DERIVED = [
    "icu_los_hr", "baseline_scr_umol", "baseline_scr_mgdl", "baseline_scr_source", "lactate_missing",
    "crrt_onset_hr", "post_48h_new_crrt", "post_72h_new_crrt", "outcome_time_hr",
    "landmark_48h_alive_crrt_free", "landmark_72h_alive_crrt_free", "persistent_scr_2x",
    "make28_composite",
]

# ---------------------------------------------------------------------------
# Sheet 02: 0-72h six-window (12h) longitudinal table, exactly 6 rows per patient
# ---------------------------------------------------------------------------
LONG_REQUIRED = [
    "patient_id", "window_idx", "window_label", "hour_mid", "scr_umol", "scr_mgdl", "log_scr",
    "urine_ml_12h", "uo_ml_kg_h", "log1p_uo", "fluid_in_ml_12h", "other_out_ml_12h",
    "net_fb_direct_ml", "net_fb_ml_12h", "asinh_fb", "map_direct_mmhg", "sbp_opt_mmhg",
    "dbp_opt_mmhg", "map_mmhg", "cvp_raw", "cvp_unit", "cvp_mmhg", "rpp_mmhg",
    "iv_furosemide_eq_mg", "acetazolamide_01", "vis_score", "mech_vent_01", "art_ph", "bicarb_mmol",
]
LONG_TEMPLATE_N_COLS = 31
LONG_DERIVED = [
    "scr_mgdl", "log_scr", "uo_ml_kg_h", "log1p_uo", "net_fb_ml_12h", "asinh_fb", "map_mmhg",
    "cvp_mmhg", "rpp_mmhg",
]
WINDOW_LABELS = ["0-12h", "12-24h", "24-36h", "36-48h", "48-60h", "60-72h"]
WINDOW_HOUR_MID = [6, 18, 30, 42, 54, 66]

# ---------------------------------------------------------------------------
# Template demo rows & record status vocabulary
# ---------------------------------------------------------------------------
DEMO_INTIMES = ["2026-05-10 14:00", "2026-05-12 16:30", "2026-05-15 18:00"]
STATUS_VERIFIED = "真实病例-核验通过"
STATUS_EXCLUDED = "真实病例-排除"
STATUS_PENDING = "待录入"

SCR_UMOL_PER_MGDL = 88.4
CMH2O_PER_MMHG = 1.36
LANDMARK_48H = 48.0
LANDMARK_72H = 72.0
HORIZON_28D_HR = 672.0
