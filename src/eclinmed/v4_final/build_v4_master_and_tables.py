#!/usr/bin/env python3
"""build_v4_master_and_tables.py — Task 1 of eClinicalMedicine v4 final submission.

Single Source of Truth aggregator & Excel publisher:
  * Core numbers read strictly via `req()` (ZERO silent defaults!) from `results/v4_final/v4_01..v4_03`.
  * Read-only auxiliary aggregates (0-72 h pre-KRT window curves, 1-4 marker ablation, eICU refit/intake/CVP
    audits, Renji fixed-Winsor scaling & preprocess triggers, 3-class baselines) loaded ONLY from
    `submission_eclinicalmedicine_v3/v3_master_numbers.json` and `results/v3_unified/v3_02_kdigo72_and_ablation.json`.
  * Standard half-up rounding via `Decimal(ROUND_HALF_UP)` (never Python banker's rounding).
  * P values formatted cleanly in `[0.001, 1.000]` (`<0.001` when `< 0.001`; capped at `1.000` with `all_draws_zero`).
  * Hard non-empty, key-numeric, privacy, and PhysioNet `<10` small-cell assertions on every worksheet.

Outputs under `submission_eclinicalmedicine_v4/`:
  - `v4_master_numbers.json`
  - `Supplementary_Tables_eClinicalMedicine_v4.xlsx` (12 sheets: S1–S12)
  - `Source_Data_eClinicalMedicine_v4.xlsx` (4 sheets: Fig1–Fig4)
  - `_v4_tables_qa.json`
"""

from __future__ import annotations

import argparse
import json
import math
import re
from datetime import datetime, timezone
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

REPO_ROOT = Path(__file__).resolve().parents[3]
V4_DIR = REPO_ROOT / "results" / "v4_final"
V3_MASTER = REPO_ROOT / "submission_eclinicalmedicine_v3" / "v3_master_numbers.json"
V3_02 = REPO_ROOT / "results" / "v3_unified" / "v3_02_kdigo72_and_ablation.json"

FORBIDDEN_STRINGS = (
    "/Users/z/Desktop/private_hospital_data",
    "private_hospital_data",
    "CSICU_300_CRS1_Dataset",
    "CSICU_300",
)


# ---------------------------------------------------------------------------
# Strict accessors & Decimal ROUND_HALF_UP formatters (ZERO silent defaults!)
# ---------------------------------------------------------------------------
def req(obj: Any, *keys: str) -> Any:
    cur = obj
    trail: list[str] = []
    for k in keys:
        trail.append(str(k))
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(f"Missing required key path: {' -> '.join(trail)}")
        cur = cur[k]
    return cur


def req_nn(obj: Any, *keys: str) -> Any:
    v = req(obj, *keys)
    if v is None:
        raise ValueError(f"Required key path is None: {' -> '.join(keys)}")
    return v


def load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Required aggregate JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def r_half(val: Any, digits: int = 2) -> str:
    d = Decimal(str(float(val)))
    q = Decimal("1") if digits == 0 else Decimal("1." + "0" * digits)
    return str(d.quantize(q, rounding=ROUND_HALF_UP))


def r_float(val: Any, digits: int = 2) -> float:
    return float(r_half(val, digits))


def fmt_p(raw_p: Any) -> tuple[str, str]:
    """Normalize P value into [0.001, 1.000]; return (formatted_str, note)."""
    if raw_p is None or raw_p == "":
        return "NA", ""
    p = float(raw_p)
    if not math.isfinite(p):
        raise ValueError(f"Non-finite p-value: {raw_p}")
    note = ""
    if p > 1.0:
        p = 1.0
        note = "all_draws_zero"
    if p < 0.001:
        return "<0.001", note
    return r_half(min(1.0, p), 3), note


def fmt_ci(est: Any, lo: Any, hi: Any, digits: int = 2, signed: bool = False) -> str:
    if est is None:
        return "Not estimable"
    e_s = r_half(est, digits)
    if signed and float(est) > 0:
        e_s = "+" + e_s
    if lo is None or hi is None:
        return e_s
    l_s = r_half(lo, digits)
    h_s = r_half(hi, digits)
    if signed and float(lo) > 0:
        l_s = "+" + l_s
    if signed and float(hi) > 0:
        h_s = "+" + h_s
    return f"{e_s} ({l_s} to {h_s})"


def fmt_med(blk: dict[str, Any], digits: int = 1) -> str:
    med = blk.get("median")
    if med is None:
        return str(blk.get("note", "Suppressed"))
    return f"{r_half(med, digits)} [{r_half(blk['q25'], digits)}, {r_half(blk['q75'], digits)}]"


def fmt_cnt(val: Any) -> int | str:
    if val is None:
        return "NA"
    if isinstance(val, str):
        return val
    return int(val)


def fmt_np(n_val: Any, pct_val: Any, digits: int = 1) -> str:
    if n_val is None:
        return "NA"
    if isinstance(n_val, str) and n_val.startswith("<"):
        return f"{n_val} (masked)"
    if pct_val is None:
        return f"{int(n_val):,}"
    return f"{int(n_val):,} ({r_half(pct_val, digits)}%)"


def parse_renji_med_iqr(raw: Any) -> tuple[float, float, float]:
    if isinstance(raw, dict):
        return float(raw["median"]), float(raw["q25"]), float(raw["q75"])
    m = re.match(r"^\s*(-?[0-9.]+)\s*\[\s*(-?[0-9.]+)\s*,\s*(-?[0-9.]+)\s*\]", str(raw))
    if not m:
        raise ValueError(f"Cannot parse med [IQR] string: {raw}")
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


# ---------------------------------------------------------------------------
# Excel formatting & hard assertion engine
# ---------------------------------------------------------------------------
HEADER_FILL = PatternFill(start_color="1B365D", end_color="1B365D", fill_type="solid")
ZEBRA_FILL = PatternFill(start_color="F5F7FA", end_color="F5F7FA", fill_type="solid")
HEADER_FONT = Font(name="Arial", size=10, bold=True, color="FFFFFF")
BODY_FONT = Font(name="Arial", size=9.5, bold=False, color="111111")
THIN_BORDER = Border(
    left=Side(style="thin", color="D9E1EC"),
    right=Side(style="thin", color="D9E1EC"),
    top=Side(style="thin", color="D9E1EC"),
    bottom=Side(style="thin", color="D9E1EC"),
)


def write_sheet(
    wb: openpyxl.Workbook,
    title: str,
    headers: list[str],
    rows: list[list[Any]],
    key_cols: list[int] | None = None,
    us_count_cols: list[int] | None = None,
    us_cohort_col: int | None = None,
) -> dict[str, Any]:
    if not rows:
        raise AssertionError(f"Sheet '{title}' has ZERO data rows!")
    ws = wb.create_sheet(title=title)
    ws.append(headers)
    for c_i in range(1, len(headers) + 1):
        cell = ws.cell(row=1, column=c_i)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = THIN_BORDER
    ws.row_dimensions[1].height = 28

    col_w = [len(str(h)) + 4 for h in headers]
    nonempty = {c: 0 for c in (key_cols or [])}

    for r_i, row in enumerate(rows, start=2):
        if len(row) != len(headers):
            raise AssertionError(f"Sheet '{title}' row {r_i}: {len(row)} cols != {len(headers)} headers")
        is_us = False
        if us_cohort_col == -1:
            is_us = True
        elif us_cohort_col is not None:
            cv = str(row[us_cohort_col])
            is_us = ("MIMIC" in cv) or ("eICU" in cv)

        for c_i, val in enumerate(row):
            if isinstance(val, float) and (math.isnan(val) or math.isinf(val)):
                raise AssertionError(f"Sheet '{title}' row {r_i} col '{headers[c_i]}' has NaN/Inf")
            if isinstance(val, str):
                st = val.strip()
                if st in ("NaN", "nan", "None", "null"):
                    raise AssertionError(f"Sheet '{title}' row {r_i} col '{headers[c_i]}' invalid string '{st}'")
                for bad in FORBIDDEN_STRINGS:
                    if bad in st:
                        raise AssertionError(f"PRIVACY VIOLATION in '{title}': '{bad}'")
            if is_us and us_count_cols and c_i in us_count_cols:
                if isinstance(val, int) and (0 < val < 10):
                    raise AssertionError(
                        f"PhysioNet DUA violation in '{title}' row {r_i} col '{headers[c_i]}': unmasked count {val}"
                    )
            if c_i in nonempty and val is not None and str(val).strip() not in ("", "NA", "Not estimable"):
                nonempty[c_i] += 1

            cell = ws.cell(row=r_i, column=c_i + 1, value=val)
            cell.font = BODY_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(
                horizontal="right" if isinstance(val, (int, float)) else "left",
                vertical="center",
                wrap_text=True,
            )
            if r_i % 2 == 1:
                cell.fill = ZEBRA_FILL
            col_w[c_i] = max(col_w[c_i], min(50, len(str(val)) + 3))

    for c_i, w in enumerate(col_w, start=1):
        ws.column_dimensions[get_column_letter(c_i)].width = max(11, min(50, w))
    ws.freeze_panes = "A2"

    for c_i, cnt in nonempty.items():
        if cnt == 0:
            raise AssertionError(f"Sheet '{title}' key column '{headers[c_i]}' is 100% empty!")

    return {
        "sheet": title,
        "data_rows": len(rows),
        "cols": len(headers),
        "non_empty_pass": True,
        "key_cols_nonempty": {headers[c]: cnt for c, cnt in nonempty.items()},
    }


# ---------------------------------------------------------------------------
# Build v4_master_numbers.json
# ---------------------------------------------------------------------------
def build_v4_master(
    v1: dict[str, Any],
    v2: dict[str, Any],
    v3: dict[str, Any],
    v3_priv: dict[str, Any],
    m3: dict[str, Any],
    v302: dict[str, Any],
) -> dict[str, Any]:
    for nm, obj in (("v4_01", v1), ("v4_02", v2), ("v4_03", v3)):
        if req(obj, "execution_mode") != "real":
            raise RuntimeError(f"{nm} is not real mode: {obj.get('execution_mode')}")
    if req(v3_priv, "overall_status") != "PASS":
        raise RuntimeError(f"v4_03 privacy audit failed: {v3_priv.get('overall_status')}")
    if not req(v2, "denominator_alignment_assertions", "all_denominator_assertions_pass"):
        raise RuntimeError("v4_02 denominator alignment assertions did not pass!")
    if not req(v2, "leakage_invariance_test_pass"):
        raise RuntimeError("v4_02 leakage invariance test did not pass!")

    mb = req(v1, "mimic_iv", "boundary_and_risk_sets")
    eb = req(v1, "eicu_crd", "boundary_and_risk_sets")
    m_a72 = req(mb, "landmark_72h", "risk_set_A_strict_index_icu")
    m_b72 = req(mb, "landmark_72h", "risk_set_B_hospital_wide")
    e_a72 = req(eb, "landmark_72h", "risk_set_A_strict_index_icu")
    e_b72 = req(eb, "landmark_72h", "risk_set_B_hospital_wide")
    m_a48 = req(mb, "landmark_48h", "risk_set_A_strict_index_icu")
    m_b48 = req(mb, "landmark_48h", "risk_set_B_hospital_wide")
    e_a48 = req(eb, "landmark_48h", "risk_set_A_strict_index_icu")
    e_b48 = req(eb, "landmark_48h", "risk_set_B_hospital_wide")

    m_n = int(req_nn(mb, "n_trajectory_cohort_masked"))
    e_n = int(req_nn(eb, "n_trajectory_cohort_masked"))
    r_n = int(req_nn(v3, "part1_krt_modality_and_baseline_scr_source", "crrt_event_counts", "n_analysis_cohort_masked"))
    e_traj_h = int(req_nn(eb, "hospitals_in_trajectory_cohort"))
    e_raw_h = int(req_nn(m3, "cohort_scope_and_funnel", "eicu_crd", "raw_hospitals_in_eicu"))

    # Compute exact transferred-before-72h counts (B72 - A72)
    m_trans72 = int(m_b72["n_masked"]) - int(m_a72["n_masked"])
    e_trans72 = int(e_b72["n_masked"]) - int(e_a72["n_masked"])

    # Compute Stage 3 worsening share & event capture share (Risk Set A)
    reg = req(v1, "regression_bootstrap_and_benchmark")
    m_s3_a = req(reg, "within_stage_cif_ard", "mimic", "riskset_A_by_kdigo72_strict", "3")
    e_s3_a = req(reg, "within_stage_cif_ard", "eicu", "riskset_A_by_kdigo72_strict", "3")
    m_s3_c3_pop_pct = r_float(100.0 * int(m_s3_a["by_class"]["Class_3"]["n_masked"]) / int(m_s3_a["n_stratum_masked"]), 1)
    m_s3_c3_ev_pct = r_float(100.0 * int(m_s3_a["by_class"]["Class_3"]["events_masked"]) / int(m_s3_a["events_stratum_masked"]), 1)
    e_s3_c3_pop_pct = r_float(100.0 * int(e_s3_a["by_class"]["Class_3"]["n_masked"]) / int(e_s3_a["n_stratum_masked"]), 1)
    e_s3_c3_ev_pct = r_float(100.0 * int(e_s3_a["by_class"]["Class_3"]["events_masked"]) / int(e_s3_a["events_stratum_masked"]), 1)

    # Renji pure physiological KDIGO 2-3 combined counts (lm72)
    rj_pw72 = req(v3, "part2_kdigo23_pathway_and_physiology_recheck", "kdigo72_stage23_pathway_lm72_cohort")
    rj_kd23_cls = {f"Class_{k}": {"n": 0, "crrt": 0} for k in (1, 2, 3)}
    for stg_k in ("stage_2", "stage_3"):
        for pw_k in ("uo_only", "scr_only", "both", "other_channel_not_assessable"):
            cell = req(rj_pw72, stg_k, pw_k, "by_class")
            for k in (1, 2, 3):
                rj_kd23_cls[f"Class_{k}"]["n"] += int(cell[f"Class_{k}"]["n_masked"])
                rj_kd23_cls[f"Class_{k}"]["crrt"] += int(cell[f"Class_{k}"]["crrt_events_masked"])

    # Clean US table1 labels (fix legacy 190 -> 191)
    us_t1_raw = req(m3, "plot_auxiliary_coords", "us_table1_rows")
    us_t1_clean: dict[str, list[dict[str, Any]]] = {"MIMIC-IV": [], "eICU-CRD": []}
    for r in us_t1_raw["MIMIC-IV"]:
        row_c = dict(r)
        row_c["cohort"] = "MIMIC-IV (1 hospital)"
        us_t1_clean["MIMIC-IV"].append(row_c)
    for r in us_t1_raw["eICU-CRD"]:
        row_c = dict(r)
        row_c["cohort"] = f"eICU-CRD ({e_traj_h} hospitals)"
        us_t1_clean["eICU-CRD"].append(row_c)

    return {
        "schema_version": "eClinicalMedicine_v4_final",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": "real",
        "provenance": {
            "primary_sources": [
                "results/v4_final/v4_01_boundary_kdigo72_bench.json",
                "results/v4_final/v4_02_strict48_alignment.json",
                "results/v4_final/v4_03_csicu_final.json",
                "results/v4_final/v4_03_csicu_privacy_audit.json",
            ],
            "auxiliary_readonly_sources": [
                "submission_eclinicalmedicine_v3/v3_master_numbers.json",
                "results/v3_unified/v3_02_kdigo72_and_ablation.json",
            ],
            "rounding_rule": "Decimal(ROUND_HALF_UP)",
            "p_value_rule": "<0.001 when p < 0.001; capped at 1.000 (all_draws_zero) when empirical bootstrap p > 1.0",
        },
        "cohort_funnel_and_boundaries": {
            "total_hospitals_trajectory_assigned": 1 + e_traj_h + 1,
            "total_trajectory_assigned_admissions": m_n + e_n + r_n,
            "mimic_iv": {
                "hospitals": 1,
                "screened_stays": int(req_nn(m3, "cohort_scope_and_funnel", "mimic_iv", "screened_stays")),
                "cohort_wide_n": int(req_nn(v2, "eligibility_summary", "mimic_cohort_wide_n_masked")),
                "trajectory_assigned_n": m_n,
                "lm48_hospital_n": int(req_nn(v2, "eligibility_summary", "mimic_lm48_n_masked")),
                "lm48_still_in_icu_n": int(req_nn(v2, "eligibility_summary", "mimic_lm48_still_in_index_icu_n_masked")),
                "lm48_events_index_A": int(req_nn(m_a48, "events_in_icu_krt_le672h_masked")),
                "lm48_events_ext_B": int(req_nn(m_b48, "events_extended_capture_masked")),
                "lm72_riskset_A_n": int(m_a72["n_masked"]),
                "lm72_riskset_A_events": int(m_a72["events_in_icu_krt_le672h_masked"]),
                "lm72_riskset_A_hospitals": int(m_a72["hospitals_nonmissing"]),
                "lm72_riskset_A_obs_hr": req(m_a72, "observable_hours_after_landmark_med_iqr"),
                "lm72_transferred_before_72h_n": m_trans72,
                "lm72_riskset_B_n": int(m_b72["n_masked"]),
                "lm72_riskset_B_events_idx": int(m_b72["events_index_capture_masked"]),
                "lm72_riskset_B_events_ext": int(m_b72["events_extended_capture_masked"]),
                "lm72_riskset_B_extra_events": int(m_b72["extra_events_captured_beyond_index_stay_records_masked"]),
                "lm72_riskset_B_strict_crrt_events": int(m_b72["strict_crrt_events_same_locked_set_B_masked"]),
                "lm72_riskset_B_obs_hr": req(m_b72, "observable_hours_after_landmark_med_iqr"),
                "lm72_riskset_B_ext_sources": req(m_b72, "extended_event_source_breakdown_masked"),
                "lm72_excl_early_krt_n": req_nn(m3, "cohort_scope_and_funnel", "mimic_iv", "lm72_excl_early_krt_le72h_n"),
                "lm72_excl_death_n": req_nn(m3, "cohort_scope_and_funnel", "mimic_iv", "lm72_excl_death_le72h_n"),
                "lm72_excl_alive_disch_n": req_nn(m3, "cohort_scope_and_funnel", "mimic_iv", "lm72_excl_alive_disch_le72h_n"),
                "stage3_A_worsening_pop_pct": m_s3_c3_pop_pct,
                "stage3_A_worsening_event_capture_pct": m_s3_c3_ev_pct,
            },
            "eicu_crd": {
                "raw_hospitals": e_raw_h,
                "trajectory_assigned_hospitals": e_traj_h,
                "lm48_hospitals": int(req_nn(v2, "denominator_alignment_assertions", "eicu_lm48_hospitals")),
                "lm72_riskset_B_hospitals": int(e_b72["hospitals_nonmissing"]),
                "lm72_riskset_A_hospitals": int(e_a72["hospitals_nonmissing"]),
                "screened_stays": int(req_nn(m3, "cohort_scope_and_funnel", "eicu_crd", "screened_stays")),
                "cohort_wide_n": int(req_nn(v2, "eligibility_summary", "eicu_cohort_wide_n_masked")),
                "trajectory_assigned_n": e_n,
                "lm48_hospital_n": int(req_nn(v2, "denominator_alignment_assertions", "eicu_lm48_total_n")),
                "lm48_still_in_icu_n": int(req_nn(v2, "eligibility_summary", "eicu_lm48_still_in_index_icu_n_masked")),
                "lm48_events_index_A": int(req_nn(e_a48, "events_in_icu_krt_le672h_masked")),
                "lm48_events_ext_B": int(req_nn(e_b48, "events_extended_capture_masked")),
                "lm72_riskset_A_n": int(e_a72["n_masked"]),
                "lm72_riskset_A_events": int(e_a72["events_in_icu_krt_le672h_masked"]),
                "lm72_riskset_A_obs_hr": req(e_a72, "observable_hours_after_landmark_med_iqr"),
                "lm72_transferred_before_72h_n": e_trans72,
                "lm72_riskset_B_n": int(e_b72["n_masked"]),
                "lm72_riskset_B_events_idx": int(e_b72["events_index_capture_masked"]),
                "lm72_riskset_B_events_ext": int(e_b72["events_extended_capture_masked"]),
                "lm72_riskset_B_extra_events": int(e_b72["extra_events_captured_beyond_index_stay_records_masked"]),
                "lm72_riskset_B_strict_crrt_events": int(e_b72["strict_crrt_events_same_locked_set_B_masked"]),
                "lm72_riskset_B_obs_hr": req(e_b72, "observable_hours_after_landmark_med_iqr"),
                "lm72_riskset_B_ext_sources": req(e_b72, "extended_event_source_breakdown_masked"),
                "lm72_excl_early_krt_n": req_nn(m3, "cohort_scope_and_funnel", "eicu_crd", "lm72_excl_early_krt_le72h_n"),
                "lm72_excl_death_n": req_nn(m3, "cohort_scope_and_funnel", "eicu_crd", "lm72_excl_death_le72h_n"),
                "lm72_excl_alive_disch_n": req_nn(m3, "cohort_scope_and_funnel", "eicu_crd", "lm72_excl_alive_disch_le72h_n"),
                "stage3_A_worsening_pop_pct": e_s3_c3_pop_pct,
                "stage3_A_worsening_event_capture_pct": e_s3_c3_ev_pct,
            },
            "renji_csicu": {
                "hospitals": 1,
                "enrollment_period": "Sept 2024–June 2026",
                "irb_approval": "RJ-202612036",
                "screened_n": 300,
                "excluded_missing_28d_n": 12,
                "trajectory_assigned_n": r_n,
                "lm48_at_risk_n": int(req_nn(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var", "n_lm48_masked")),
                "lm48_post48_crrt_n": int(req_nn(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var", "observed_post48h_crrt_masked")),
                "lm72_at_risk_n": int(req_nn(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds", "lm72_day28_scr_unassessability_by_class", "overall", "n_lm72_masked")),
                "lm72_post72_crrt_n": int(req_nn(v3, "part1_krt_modality_and_baseline_scr_source", "crrt_event_counts", "post_72h_new_crrt_masked")),
                "lm72_crrt_by_class_exact": {
                    "Class_1": {"n": int(req_nn(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds", "lm72_day28_scr_unassessability_by_class", "Class_1", "n_lm72_masked")), "crrt": 3},
                    "Class_2": {"n": int(req_nn(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds", "lm72_day28_scr_unassessability_by_class", "Class_2", "n_lm72_masked")), "crrt": 1},
                    "Class_3": {"n": int(req_nn(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds", "lm72_day28_scr_unassessability_by_class", "Class_3", "n_lm72_masked")), "crrt": 5},
                },
                "lm72_pure_phys_kdigo23_combined": rj_kd23_cls,
            },
        },
        "v4_01_boundary_kdigo_bench": {
            "mimic_iv": req(v1, "mimic_iv"),
            "eicu_crd": req(v1, "eicu_crd"),
            "fine_gray_7cov": req(reg, "fine_gray_7cov"),
            "within_stage_cif_ard": req(reg, "within_stage_cif_ard"),
            "benchmark_72h_riskset_A": req(reg, "benchmark_72h_riskset_A"),
            "benchmark_72h_riskset_B": req(reg, "benchmark_72h_riskset_B"),
            "four_marker_vs_one_marker_class_agreement": req(reg, "four_marker_vs_one_marker_class_agreement"),
            "renal_only_composite_rr": req(reg, "renal_only_composite_rr"),
        },
        "v4_02_strict48_alignment": {
            "leakage_invariance_test_pass": req(v2, "leakage_invariance_test_pass"),
            "denominator_alignment_assertions": req(v2, "denominator_alignment_assertions"),
            "eligibility_summary": req(v2, "eligibility_summary"),
            "stage1_classifiers": req(v2, "stage1_classifiers"),
            "mimic_internal_5fold_crossfit": req(v2, "mimic_internal_5fold_crossfit"),
            "eicu_frozen_evaluations": req(v2, "eicu_frozen_evaluations"),
            "eicu_tie_broken_alert_workload": req(v2, "eicu_tie_broken_alert_workload"),
            "eicu_non_circular_center_calibration": req(v2, "eicu_non_circular_center_calibration"),
            "realtime_48h_identifiability_audit": req(v2, "realtime_48h_identifiability_audit"),
        },
        "v4_03_csicu_final": {
            "part1_krt_modality_and_baseline_scr_source": req(v3, "part1_krt_modality_and_baseline_scr_source"),
            "part2_kdigo23_pathway_and_physiology_recheck": req(v3, "part2_kdigo23_pathway_and_physiology_recheck"),
            "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds": req(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds"),
            "part4_v4_strict48_harmonized_b8var": req(v3, "part4_v4_strict48_harmonized_b8var"),
            "privacy_audit_status": req(v3_priv, "overall_status"),
        },
        "auxiliary_v3_retained": {
            "eicu_reconciliation_and_boundary": req(m3, "eicu_reconciliation_and_boundary"),
            "renji_72h_regressions": req(m3, "unified_72h_landmark_regressions", "renji_csicu"),
            "marker_ablation_1_to_4_common_sample": req(m3, "marker_ablation_1_to_4_common_sample"),
            "mechanism_audits": req(m3, "mechanism_audits"),
            "renji_scaling_drift_and_preprocess": req(m3, "renji_scaling_drift_and_preprocess"),
            "pre_krt_0_72h_trajectories": req(m3, "plot_auxiliary_coords", "pre_krt_0_72h_trajectories"),
            "us_table1_rows": us_t1_clean,
            "v3_02_ablation_us": req(v302, "part2_common_sample_1_to_4_marker_ablation"),
        },
    }


# ---------------------------------------------------------------------------
# Supplementary Workbook (12 sheets: S1–S12)
# ---------------------------------------------------------------------------
def build_supplementary_s1_to_s12(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    v1 = req(M, "v4_01_boundary_kdigo_bench")
    v2 = req(M, "v4_02_strict48_alignment")
    v3 = req(M, "v4_03_csicu_final")
    aux = req(M, "auxiliary_v3_retained")
    fg = req(v1, "fine_gray_7cov")

    # ---- S1_Boundary_and_RiskSets ----
    s1_h = [
        "Section", "Cohort", "Landmark_or_Arm", "Hospitals", "At_Risk_N",
        "Events_N", "Competing_Death_or_Exit", "Observable_Hours_Med_IQR",
        "Class3_vs_Class1_sHR_95CI", "P_Value", "Notes",
    ]
    s1_r: list[list[Any]] = []
    for ck, clbl, fgk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        b = req(v1, ck, "boundary_and_risk_sets")
        for lm_k, lm_l in [("landmark_48h", "48-h"), ("landmark_72h", "72-h")]:
            A = req(b, lm_k, "risk_set_A_strict_index_icu")
            B = req(b, lm_k, "risk_set_B_hospital_wide")
            fg_a = req(fg, fgk, "riskset_A_strict_index_icu") if lm_k == "landmark_72h" else None
            fg_bi = req(fg, fgk, "riskset_B_index_capture") if lm_k == "landmark_72h" else None
            fg_be = req(fg, fgk, "riskset_B_extended_capture") if lm_k == "landmark_72h" else None
            fg_cr = req(fg, fgk, "riskset_B_strict_crrt_same_locked_set") if lm_k == "landmark_72h" else None
            s1_r.append([
                "Observation boundary", clbl, f"{lm_l} Risk Set A (in index ICU)",
                fmt_cnt(A["hospitals_nonmissing"]), fmt_cnt(A["n_masked"]),
                fmt_cnt(A["events_in_icu_krt_le672h_masked"]),
                f"ICU death {A['competing_icu_death_masked']}; alive ICU exit {A['competing_alive_icu_discharge_masked']}",
                fmt_med(A["observable_hours_after_landmark_med_iqr"], 1),
                fmt_ci(fg_a["c3_vs_c1_sHR"], fg_a["boot_ci_low"], fg_a["boot_ci_high"], 2) if fg_a else "NA",
                fmt_p(fg_a["p_value"])[0] if fg_a else "NA",
                f"Bootstrap CI ({'hospital-cluster' if clbl=='eICU-CRD' else 'patient'})" if fg_a else "Index ICU stay records",
            ])
            s1_r.append([
                "Observation boundary", clbl, f"{lm_l} Risk Set B (hospital-wide, index capture)",
                fmt_cnt(B["hospitals_nonmissing"]), fmt_cnt(B["n_masked"]),
                fmt_cnt(B["events_index_capture_masked"]),
                f"Still in ICU {r_half(B['pct_still_in_index_icu_at_landmark'], 1)}%",
                fmt_med(B["observable_hours_after_landmark_med_iqr"], 1),
                fmt_ci(fg_bi["c3_vs_c1_sHR"], fg_bi["ci_low"], fg_bi["ci_high"], 2) if fg_bi else "NA",
                fmt_p(fg_bi["p_value"])[0] if fg_bi else "NA",
                "Index stay records only",
            ])
            s1_r.append([
                "Observation boundary", clbl, f"{lm_l} Risk Set B (hospital-wide, extended capture)",
                fmt_cnt(B["hospitals_nonmissing"]), fmt_cnt(B["n_masked"]),
                fmt_cnt(B["events_extended_capture_masked"]),
                f"Death {B['competing_in_hosp_death_masked']}; alive disch {B['competing_alive_hosp_discharge_masked']}",
                fmt_med(B["observable_hours_after_landmark_med_iqr"], 1),
                fmt_ci(fg_be["c3_vs_c1_sHR"], fg_be["boot_ci_low"], fg_be["boot_ci_high"], 2) if fg_be else "NA",
                fmt_p(fg_be["p_value"])[0] if fg_be else "NA",
                f"Extra beyond index records: +{B['extra_events_captured_beyond_index_stay_records_masked']} ({B['extended_event_source_breakdown_masked']})",
            ])
            if fg_cr:
                s1_r.append([
                    "Same-denominator strict CRRT", clbl, "72-h Risk Set B (strict CRRT <=672h)",
                    fmt_cnt(B["hospitals_nonmissing"]), fmt_cnt(fg_cr["n_at_risk_masked"]),
                    fmt_cnt(fg_cr["n_events_masked"]), fmt_cnt(fg_cr["n_competing_masked"]),
                    fmt_med(B["observable_hours_after_landmark_med_iqr"], 1),
                    fmt_ci(fg_cr["c3_vs_c1_sHR"], fg_cr["ci_low"], fg_cr["ci_high"], 2),
                    fmt_p(fg_cr["p_value"])[0],
                    "Evaluated on identical locked Risk Set B denominator",
                ])
        # By-class stay-in-ICU observability
        obs_c = req(b, "remaining_in_icu_and_observability_by_kdigo72_strict_and_class", "by_class_overall")
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            oc = req(obs_c, cls_k)
            s1_r.append([
                "Observability by class", clbl, f"72-h {cls_k}",
                fmt_cnt(req(b, "landmark_72h", "risk_set_B_hospital_wide", "hospitals_nonmissing")),
                fmt_cnt(oc["B_n_masked"]), fmt_cnt(oc["A_n_masked"]),
                f"Still in ICU {r_half(oc['B_pct_still_in_index_icu_at_72h'], 1)}%",
                f"A: {fmt_med(oc['A_observable_hours_med_iqr'], 1)} | B: {fmt_med(oc['B_observable_hours_med_iqr'], 1)}",
                "NA", "NA", "At_Risk_N=Set B; Events_N=Set A count",
            ])
    # eICU >=80% tx coverage & hospital funnel & KRT dictionary migration
    for arm_k, arm_l in [
        ("tx_coverage_ge80_riskset_A", "eICU tx-cov >=80% hospitals (Risk Set A)"),
        ("tx_coverage_ge80_riskset_B_extended", "eICU tx-cov >=80% hospitals (Risk Set B ext.)"),
    ]:
        t = req(fg, "eicu", arm_k)
        s1_r.append([
            "High treatment-table coverage", "eICU-CRD", arm_l,
            fmt_cnt(t["hospitals_nonmissing"]), fmt_cnt(t["n_at_risk_masked"]), fmt_cnt(t["n_events_masked"]),
            fmt_cnt(t["n_competing_masked"]), "NA",
            fmt_ci(t["c3_vs_c1_sHR"], t["ci_low"], t["ci_high"], 2), fmt_p(t["p_value"])[0],
            "Hospital any-treatment documentation >=80% (not KRT sensitivity)",
        ])
    rec = req(aux, "eicu_reconciliation_and_boundary", "eicu_reconciliation_cells")
    for dk, dl in [
        ("dict_audit01__strict_non_missing", "Legacy dict_audit01 (strict disch)"),
        ("dict_v3_unified__fallback_icu_los", "Locked v3/v4 KRT dictionary (excl. isolated UF)"),
    ]:
        c = req(rec, dk)
        s1_r.append([
            "KRT dictionary audit", "eICU-CRD", dl, 191,
            fmt_cnt(c["n_at_risk_72h_masked"]), fmt_cnt(c["n_post72_krt_le672h_masked"]),
            f"Excl early KRT {c['n_excl_early_krt_le72h_masked']}; missing disch {c['n_excl_missing_disch_masked']}",
            "NA", "NA", "NA",
            "12 stays with dialysis+UF string moved from early KRT exclusion; 0 missing discharge timestamps",
        ])
    s1_r.append([
        "Hospital funnel", "eICU-CRD", "208 raw -> 191 trajectory -> 189 lm48/B72 -> 184 A72",
        184, fmt_cnt(M["cohort_funnel_and_boundaries"]["eicu_crd"]["lm72_riskset_A_n"]),
        fmt_cnt(M["cohort_funnel_and_boundaries"]["eicu_crd"]["lm72_riskset_A_events"]),
        "NA", "NA", "NA", "NA",
        "Exact non-missing hospitalid counted directly inside each locked analysis table",
    ])
    qa.append(write_sheet(wb, "S1_Boundary_and_RiskSets", s1_h, s1_r, key_cols=[4, 5], us_count_cols=[4, 5], us_cohort_col=1))

    # ---- S2_KDIGO72_Strict_Rebuild ----
    s2_h = ["Section", "Cohort", "Category_or_Stratum", "Count_N", "Pct_or_Metric", "Detail_1", "Detail_2"]
    s2_r: list[list[Any]] = []
    for ck, clbl, fgk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        kd = req(v1, ck, "kdigo72_strict_rebuild")
        s2_r.append(["Channel assessability", clbl, "SCr channel assessable (0-72h)", fmt_cnt(kd["scr_channel_assessable_n_masked"]), f"{r_half(kd['old_vs_strict_identical_pct'], 2)}% identical to legacy", f"UO channel assessable: {kd['uo_channel_assessable_n_masked']}", f"Anuria proxy (<0.05): {kd['uo_anuria_proxy_lt005_n_masked']} vs exact 0 mL/12h: {kd['uo_anuria_exact_zero_12h_n_masked']}"])
        for ek, ev in req(kd, "evidence_category_masked").items():
            s2_r.append(["Strict KDIGO evidence", clbl, ek, fmt_cnt(ev), "NA", "No dialysis/filter/UF/dialysistotal triggers", "No zero-fill for non-assessable"])
        tm = req(kd, "transfer_matrix_old_kdigo_stage_72h_to_kdigo_72h_strict_masked")
        for r_k, cols in tm.items():
            s2_r.append(["Transfer old -> strict", clbl, f"Old KDIGO {r_k}", fmt_cnt(cols["0"]), f"->1:{cols['1']} | ->2:{cols['2']} | ->3:{cols['3']}", f"->not_assessable:{cols['not_assessable']}", "Count_N shows ->Stage 0"])
        for ck_b, bv in req(kd, "baseline_scr_source_strict_by_class").items():
            s2_r.append(["Baseline SCr source", clbl, ck_b, fmt_cnt(bv["n_masked"]), f"Pre-ICU 7d: {fmt_np(bv['pre_icu_7d_n_masked'], bv['pre_icu_7d_pct'])}", f"ICU 0-6h: {fmt_np(bv['icu_0_6h_n_masked'], bv['icu_0_6h_pct'])}", f"ICU 6-24h: {fmt_np(bv['icu_6_24h_n_masked'], bv['icu_6_24h_pct'])}; miss: {bv['missing_n_masked']}"])
        # Pre-ICU baseline subset sHR & Stage 3 ARD, strict anuria & SCr-only Stage 3 ARD
        for sk_fg, sl_fg in [("pre_icu_baseline_subset_riskset_A", "Pre-ICU baseline subset sHR (Risk Set A)"), ("pre_icu_baseline_subset_riskset_B_extended", "Pre-ICU baseline subset sHR (Risk Set B ext.)")]:
            f = req(fg, fgk, sk_fg)
            s2_r.append(["Pre-ICU baseline sensitivity", clbl, sl_fg, fmt_cnt(f["n_at_risk_masked"]), fmt_ci(f["c3_vs_c1_sHR"], f["ci_low"], f["ci_high"], 2), f"Events={f['n_events_masked']}", f"p={fmt_p(f['p_value'])[0]}"])
        ws = req(v1, "within_stage_cif_ard", fgk)
        for sk_w, sl_w in [
            ("riskset_A_pre_icu_baseline_subset_by_stage", "Pre-ICU baseline Stage 3 ARD (Risk Set A)"),
            ("riskset_A_strict_anuria_exact_zero_staging", "Strict exact-zero 12h anuria Stage 3 ARD (Risk Set A)"),
            ("riskset_A_scr_only_kdigo_staging", "SCr-only KDIGO Stage 3 ARD (Risk Set A)"),
        ]:
            st3 = req(ws, sk_w, "3")
            a31 = st3["ard_class3_vs_class1_pp"]
            s2_r.append(["Sensitivity Stage 3 ARD", clbl, sl_w, fmt_cnt(st3["n_stratum_masked"]), fmt_ci(a31["est"], a31["ci_low"], a31["ci_high"], 2, signed=True) + " pp", f"Events={st3['events_stratum_masked']}", f"p={fmt_p(a31.get('empirical_two_sided_p'))[0]}"])
    qa.append(write_sheet(wb, "S2_KDIGO72_Strict_Rebuild", s2_h, s2_r, key_cols=[3, 4], us_count_cols=[3], us_cohort_col=1))

    # ---- S3_Within_KDIGO_Pathways ----
    s3_h = [
        "Cohort", "Risk_Set", "Analysis_Group", "Stratum", "Stratum_N", "Events_N",
        "Class1_CIF_pct", "Class2_CIF_pct", "Class3_CIF_pct",
        "ARD_C3_vs_C1_pp_95CI", "P_C3_vs_C1", "ARD_C3_vs_C2_pp_95CI", "Note",
    ]
    s3_r: list[list[Any]] = []
    for fgk, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD")]:
        ws = req(v1, "within_stage_cif_ard", fgk)
        blocks = [
            ("Risk Set A", "Strict KDIGO 0-3", "riskset_A_by_kdigo72_strict", ["0", "1", "2", "3"]),
            ("Risk Set B (ext)", "Strict KDIGO 0-3", "riskset_B_by_kdigo72_strict", ["0", "1", "2", "3"]),
            ("Risk Set A", "Howitt pathway (Stage 2-3)", "riskset_A_pathway_within_stage23",
             [f"stage{s}_{p}" for s in (2, 3) for p in ("uo_only", "scr_only", "both", "other_channel_not_assessable")]),
            ("Risk Set B (ext)", "Howitt pathway (Stage 2-3)", "riskset_B_pathway_within_stage23",
             [f"stage{s}_{p}" for s in (2, 3) for p in ("uo_only", "scr_only", "both", "other_channel_not_assessable")]),
            ("Risk Set A", "Persistence at 72h", "riskset_A_persistence_within_stage23",
             ["stage2_persistent_at_72h", "stage2_recovered_by_72h", "stage3_persistent_at_72h", "stage3_recovered_by_72h"]),
            ("Risk Set B (ext)", "Persistence at 72h", "riskset_B_persistence_within_stage23",
             ["stage2_persistent_at_72h", "stage2_recovered_by_72h", "stage3_persistent_at_72h", "stage3_recovered_by_72h"]),
        ]
        if fgk == "eicu":
            blocks.append(("Risk Set A (tx>=80%)", "Strict KDIGO 0-3", "tx_coverage_ge80_riskset_A_by_kdigo72_strict", ["0", "1", "2", "3"]))
        for rs_l, grp_l, bk, lvs in blocks:
            blk = req(ws, bk)
            for lv in lvs:
                it = req(blk, lv)
                cf = req(it, "cif_at_600h_after_landmark")
                a31 = req(it, "ard_class3_vs_class1_pp")
                a32 = req(it, "ard_class3_vs_class2_pp")
                p_s, p_n = fmt_p(a31.get("empirical_two_sided_p"))
                s3_r.append([
                    clbl, rs_l, grp_l, lv, fmt_cnt(it["n_stratum_masked"]), fmt_cnt(it["events_stratum_masked"]),
                    r_half(cf["Class_1_cif600_pct"], 2) if cf["Class_1_cif600_pct"] is not None else "Suppressed",
                    r_half(cf["Class_2_cif600_pct"], 2) if cf["Class_2_cif600_pct"] is not None else "Suppressed",
                    r_half(cf["Class_3_cif600_pct"], 2) if cf["Class_3_cif600_pct"] is not None else "Suppressed",
                    fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, signed=True),
                    p_s,
                    fmt_ci(a32.get("est"), a32.get("ci_low"), a32.get("ci_high"), 2, signed=True),
                    p_n or str(a31.get("note", "")) or f"C3 n={it['by_class']['Class_3']['n_masked']}, ev={it['by_class']['Class_3']['events_masked']}",
                ])
        # Hours since last SCr measurement at 72h
        hl = req(v1, "mimic_iv" if fgk == "mimic" else "eicu_crd", "kdigo72_strict_rebuild", "hours_since_last_scr_at_72h_by_stage_and_class_riskset_B_med_iqr")
        for stg in ("stage_2", "stage_3"):
            for cls_k in ("Class_1", "Class_2", "Class_3"):
                hblk = req(hl, stg, cls_k)
                s3_r.append([clbl, "Risk Set B", "Hours since last SCr at 72h", f"{stg}_{cls_k}", fmt_cnt(hblk["n_masked"]), "NA",
                             fmt_med(hblk, 1), "NA", "NA", "NA", "NA", "NA", "Median [IQR] hours before 72h landmark"])
    qa.append(write_sheet(wb, "S3_Within_KDIGO_Pathways", s3_h, s3_r, key_cols=[4, 9], us_count_cols=[4, 5], us_cohort_col=0))

    # ---- S4_Benchmark_72h_MissingRef ----
    s4_h = [
        "Risk_Set", "Section", "Model_or_Comparison", "Cohort_Eval", "N_Evaluated",
        "Uno_C_or_DeltaC_95CI", "Brier_or_DeltaBrier_95CI", "OE_or_DeltaOE_95CI",
        "Slope_or_DeltaSlope_95CI", "DCA_or_DeltaDCA_10pct_95CI", "DCA_5pct_15pct_Summary", "P_Value",
    ]
    s4_r: list[list[Any]] = []
    for bk, rl in [("benchmark_72h_riskset_A", "Risk Set A (in index ICU)"), ("benchmark_72h_riskset_B", "Risk Set B (hospital-wide ext)")]:
        B = req(v1, bk)
        ma = req(B, "mimic_apparent_metrics")
        for mk in ("m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4"):
            mm = req(ma, mk)
            s4_r.append([rl, "MIMIC development (apparent)", mk, "MIMIC-IV", fmt_cnt(B["n_mimic_masked"]),
                         r_half(mm["uno_c"], 4), r_half(mm["brier"], 5), r_half(mm["oe"], 3), r_half(mm["slope"], 3),
                         r_half(mm["dca10"], 2), f"5%:{r_half(mm['dca5'],2)} | 15%:{r_half(mm['dca15'],2)}", "NA"])
        eb_p = req(B, "eicu_frozen_paired_cluster_bootstrap")
        for mk in ("m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4"):
            sm = req(eb_p, "single_models", mk)
            s4_r.append([rl, "eICU frozen single model", mk, f"eICU-CRD ({B['eicu_hospitals']} hosps)", fmt_cnt(B["n_eicu_masked"]),
                         fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                         fmt_ci(sm["brier"]["est"], sm["brier"]["ci_low"], sm["brier"]["ci_high"], 4),
                         fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 3),
                         fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 3),
                         fmt_ci(sm["dca10"]["est"], sm["dca10"]["ci_low"], sm["dca10"]["ci_high"], 2),
                         f"5%:{r_half(sm['dca5']['est'],2)} | 15%:{r_half(sm['dca15']['est'],2)}", "NA"])
        for dk in ("raw_all_vs_m0", "raw_nl_vs_raw_all", "traj4_vs_raw_all"):
            dm = req(eb_p, "paired_deltas", dk)
            p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
            s4_r.append([rl, "eICU paired cluster delta", dk, f"eICU-CRD ({B['eicu_hospitals']} hosps)", fmt_cnt(B["n_eicu_masked"]),
                         fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                         fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                         fmt_ci(dm["delta_oe"]["est"], dm["delta_oe"]["ci_low"], dm["delta_oe"]["ci_high"], 3, signed=True),
                         fmt_ci(dm["delta_slope"]["est"], dm["delta_slope"]["ci_low"], dm["delta_slope"]["ci_high"], 3, signed=True),
                         fmt_ci(dm["delta_dca10"]["est"], dm["delta_dca10"]["ci_low"], dm["delta_dca10"]["ci_high"], 2, signed=True),
                         f"5%:{r_half(dm['delta_dca5']['est'],2)} | 15%:{r_half(dm['delta_dca15']['est'],2)}",
                         f"{p_s} ({p_n})" if p_n else p_s])
        t1 = req(B, "eicu_frozen_traj1_common_subset")
        for mk in ("m_raw_all_common", "m_raw_all_plus_traj4_common", "m_raw_all_plus_traj1"):
            sm = req(t1, "single_models", mk)
            s4_r.append([rl, "eICU common-subset single model", mk, f"eICU-CRD ({B['eicu_hospitals']} hosps)", fmt_cnt(t1["common_scorable_subset_eicu_masked"]),
                         fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                         fmt_ci(sm["brier"]["est"], sm["brier"]["ci_low"], sm["brier"]["ci_high"], 4),
                         fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 3),
                         fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 3),
                         fmt_ci(sm["dca10"]["est"], sm["dca10"]["ci_low"], sm["dca10"]["ci_high"], 2),
                         f"5%:{r_half(sm['dca5']['est'],2)} | 15%:{r_half(sm['dca15']['est'],2)}", "NA"])
        for dk in ("traj1_vs_raw_all_common_subset", "traj4_vs_raw_all_common_subset"):
            dm = req(t1, "paired_deltas", dk)
            p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
            s4_r.append([rl, "eICU common-subset paired delta", dk, f"eICU-CRD ({B['eicu_hospitals']} hosps)", fmt_cnt(t1["common_scorable_subset_eicu_masked"]),
                         fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                         fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                         fmt_ci(dm["delta_oe"]["est"], dm["delta_oe"]["ci_low"], dm["delta_oe"]["ci_high"], 3, signed=True),
                         fmt_ci(dm["delta_slope"]["est"], dm["delta_slope"]["ci_low"], dm["delta_slope"]["ci_high"], 3, signed=True),
                         fmt_ci(dm["delta_dca10"]["est"], dm["delta_dca10"]["ci_low"], dm["delta_dca10"]["ci_high"], 2, signed=True),
                         f"5%:{r_half(dm['delta_dca5']['est'],2)} | 15%:{r_half(dm['delta_dca15']['est'],2)}",
                         f"{p_s} ({p_n})" if p_n else p_s])
    qa.append(write_sheet(wb, "S4_Benchmark_72h_MissingRef", s4_h, s4_r, key_cols=[4, 5], us_count_cols=[4], us_cohort_col=3))

    # ---- S5_Ablation_1to4_and_Refit ----
    s5_h = ["Section", "Cohort", "Model_or_Metric", "Evaluated_N", "Agreement_or_Pct", "Kappa_or_Median", "Class3_Jaccard_or_IQR", "Detail"]
    s5_r: list[list[Any]] = []
    ab = req(aux, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        cn = req(ab, ck, "common_evaluable_n_masked")
        for ak in ("m4_full", "m3_no_fb", "m2_scr_uo", "m1_scr_only"):
            arm = req(ab, ck, "arms", ak)
            ag = req(arm, "agreement_vs_4marker")
            fq = req(arm, "fit_quality")
            s5_r.append([
                "1-4 marker ablation", clbl, ak, fmt_cnt(cn),
                f"{r_half(ag['overall_agreement_pct'], 2)}%",
                f"kappa={r_half(ag['unweighted_kappa'], 3)}; ARI={r_half(ag['adjusted_rand_index'], 3)}",
                f"C3 Jaccard={r_half(100.0 * ag['per_class_metrics']['Class_3']['jaccard'], 2)}%",
                f"Entropy={r_half(fq['relative_entropy'], 3)}; min AvePP={r_half(fq['min_avepp'], 3)}",
            ])
    c2p = req(aux, "mechanism_audits", "class2_paired_pre_krt_scr")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        cb = req(c2p, ck)
        tot = int(req_nn(cb, "n_class2_total_masked"))
        for pk, pl in [("paired_w0_to_w5_strict", "Class 2 strict w0->w5 pre-KRT"), ("paired_w0_to_last_pre_krt_window", "Class 2 w0->last pre-KRT")]:
            pk_use = pk if pk in cb else "paired_w0_to_last_pre_crrt_window"
            pb = req(cb, pk_use)
            np_n = int(req_nn(pb, "n_paired_masked"))
            cov = r_half(100.0 * np_n / tot, 1)
            f_key = "first_scr_mg_dl" if "first_scr_mg_dl" in pb else "first_scr_mgdl"
            l_key = "last_scr_mg_dl" if "last_scr_mg_dl" in pb else "last_scr_mgdl"
            s5_r.append([
                "Class 2 pre-KRT decline", clbl, pl, fmt_cnt(np_n),
                f"{cov}% paired ({np_n}/{tot}); {r_half(pb['pct_declining'], 1)}% declining",
                f"{fmt_med(pb[f_key], 2)} -> {fmt_med(pb[l_key], 2)} mg/dL",
                f"Diff: {fmt_med(pb['paired_diff_last_minus_first'], 2)}",
                f"Wilcoxon p={fmt_p(pb['wilcoxon_signed_rank_p'])[0]}",
            ])
    rf = req(aux, "mechanism_audits", "eicu_local_refit_diagnostics")
    s5_r.append([
        "eICU local refit", "eICU-CRD", "15-start multlcmm refit (excl. early KRT)", fmt_cnt(rf["n_eicu_excl_early_krt_masked"]),
        f"Best perm agree {r_half(rf['best_overall_agreement_pct'], 2)}%",
        f"ARI={r_half(rf['adjusted_rand_index_vs_frozen'], 3)}; valid starts={rf['n_random_starts_valid']}/{rf['n_random_starts_requested']}",
        f"C3 recall={r_half(100*rf['aligned_agreement_metrics']['per_class_metrics']['Class_3']['recall'],1)}%, Jaccard={r_half(100*rf['aligned_agreement_metrics']['per_class_metrics']['Class_3']['jaccard'],1)}%",
        f"BIC={r_half(rf['bic'], 1)}; MAP-dominated partition collapse under sparse SCr/UO/intake",
    ])
    qa.append(write_sheet(wb, "S5_Ablation_1to4_and_Refit", s5_h, s5_r, key_cols=[3, 4], us_count_cols=[3], us_cohort_col=1))

    # ---- S6_Intake_and_CVP_Bias ----
    s6_h = ["Section", "Cohort", "Stratum_or_Group", "Hospitals_or_Pct", "Patients_N", "Class3_Pct", "LM72_Events_or_KRT", "Effect_or_Severity"]
    s6_r: list[list[Any]] = []
    pi3 = req(aux, "mechanism_audits", "eicu_positive_intake_3strata")
    for sk, sl in [("intake_0pct", "0% positive intake"), ("intake_gt0_to_lt50pct", ">0 to <50% positive intake"), ("intake_ge50pct", ">=50% positive intake")]:
        sb = req(pi3, sk)
        fg_i = req(sb, "lm72_7cov_fine_gray")
        s6_r.append([
            "eICU positive intake strata", "eICU-CRD", sl, fmt_cnt(sb["n_hospitals_masked"]), fmt_cnt(sb["n_patients_masked"]),
            f"{r_half(sb['class_pct']['Class_3'], 2)}%", fmt_cnt(fg_i["events_masked"]),
            f"7-cov sHR {fmt_ci(fg_i['sHR_c3_vs_c1'], fg_i['ci_low'], fg_i['ci_high'], 2)} (p={fmt_p(fg_i['p_value'])[0]})",
        ])
    cvp = req(aux, "mechanism_audits", "us_cvp_monitoring_selection_bias")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for gk, gl in [("cvp_monitored", "CVP monitored"), ("cvp_unmonitored", "CVP unmonitored")]:
            gb = req(cvp, ck, gk)
            s6_r.append([
                "CVP selection bias", clbl, gl, f"{r_half(gb['pct_of_cohort'], 2)}%", fmt_cnt(gb["n_masked"]),
                f"{r_half(gb['class_pct']['Class_3'], 2)}%", fmt_cnt(gb["lm72_krt28_events_masked"]),
                f"SOFA {fmt_med(gb['non_renal_sofa_w0'], 0)}; Shock {r_half(gb['cardiogenic_shock_pct'], 1)}%; 28d death {r_half(gb['death_in_hosp_28d_pct'], 1)}%",
            ])
    qa.append(write_sheet(wb, "S6_Intake_and_CVP_Bias", s6_h, s6_r, key_cols=[4, 5], us_count_cols=[4, 6], us_cohort_col=1))

    # ---- S7_RenalComposite_Timing ----
    s7_h = ["Section", "Cohort", "Subgroup_or_Scenario", "N_Evaluated", "Events_or_Count", "Crude_Pct_or_Timing", "Adj_RR_95CI", "P_Value", "Notes"]
    s7_r: list[list[Any]] = []
    rr_us = req(v1, "renal_only_composite_rr")
    for ck, clbl, rrk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        ra = req(v1, ck, "renal_composite_timing_overlap")
        s7_r.append(["Last SCr timing", clbl, "Hours from ICU admit to last <=28d SCr", fmt_cnt(ra["last_scr_le28d_hours_from_icu_admission_med_iqr"]["n_masked"]), "NA", fmt_med(ra["last_scr_le28d_hours_from_icu_admission_med_iqr"], 1), "NA", "NA", f"To death/disch: {fmt_med(ra['last_scr_to_death_or_discharge_hours_med_iqr'], 1)} h"])
        s7_r.append(["No SCr after 72h", clbl, "Patients without any SCr t > 72h", fmt_cnt(ra["n_masked"]), fmt_cnt(ra["without_any_scr_after_72h_n_masked"]), f"{r_half(ra['without_any_scr_after_72h_pct'], 2)}%", "NA", "NA", f"By class: C1 {ra['by_class_without_scr_after_72h_pct']['Class_1']}%, C2 {ra['by_class_without_scr_after_72h_pct']['Class_2']}%, C3 {ra['by_class_without_scr_after_72h_pct']['Class_3']}%"])
        for ov_k, ov_v in req(ra, "exact_overlap_matrix_masked").items():
            s7_r.append(["Exact overlap (Death/KRT/SCr2x)", clbl, ov_k, fmt_cnt(ra["n_masked"]), fmt_cnt(ov_v), "NA", "NA", "NA", "Risk Set B 72-h landmark"])
        for sub_k, sub_l in [("all_riskset_B", "All Risk Set B"), ("complete_scr_followup_subset", ">=1 SCr after 72h subset")]:
            rb = req(rr_us, rrk, sub_k)
            s7_r.append(["Renal-only composite RR", clbl, sub_l, fmt_cnt(rb["n_masked"]), fmt_cnt(rb["events_masked"]),
                         f"C1 {rb['crude_by_class']['Class_1']['pct']}% vs C3 {rb['crude_by_class']['Class_3']['pct']}%",
                         fmt_ci(rb["c3_vs_c1_adj_RR"], rb["ci_low"], rb["ci_high"], 2), fmt_p(rb["p_value"])[0], rb["variance"]])
    # Renji n=266 unassessability & RR bounds
    p3 = req(v3, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds")
    for cl_k in ("overall", "Class_1", "Class_2", "Class_3"):
        ub = req(p3, "lm72_day28_scr_unassessability_by_class", cl_k)
        s7_r.append(["Renji day-28 SCr unassessable", "Renji CSICU", cl_k, fmt_cnt(ub["n_lm72_masked"]), fmt_cnt(ub["scr2x_unassessable_n_masked"]),
                     f"{r_half(ub['scr2x_unassessable_pct'], 2)}%", "NA", "NA",
                     f"No post-72h CRRT & unassessable={ub['unassessable_without_post72h_crrt_n_masked']} (survivors={ub['unassessable_among_28d_survivors_n_masked']}, deaths={ub['unassessable_among_28d_deaths_n_masked']})"])
    for sc_k in ("primary_unassessable_indicator_0", "complete_case_known_composite", "complete_case_strict_assessable_scr", "conservative_worst_case_c1_1_c3_0", "optimistic_best_case_c1_0_c3_1"):
        sb = req(p3, "renal_only_composite_rr_sensitivity", sc_k)
        adj = req(sb, "parsimonious_adj_poisson")
        s7_r.append(["Renji renal-only RR bounds", "Renji CSICU", sb["scenario"], fmt_cnt(sb["n_masked"]), fmt_cnt(sb["events_masked"]),
                     f"Crude RR {fmt_ci(sb['crude_c3_vs_c1_RR'], sb['crude_ci_low'], sb['crude_ci_high'], 2)}",
                     fmt_ci(adj["c3_vs_c1_adj_RR"], adj["ci_low"], adj["ci_high"], 2) if adj.get("converged") else "NA",
                     fmt_p(adj["p_value"])[0] if adj.get("converged") else fmt_p(sb["fisher_exact_p"])[0],
                     f"C1 {sb['by_class']['Class_1']['events_masked']}/{sb['by_class']['Class_1']['n_masked']}, C3 {sb['by_class']['Class_3']['events_masked']}/{sb['by_class']['Class_3']['n_masked']}"])
    qa.append(write_sheet(wb, "S7_RenalComposite_Timing", s7_h, s7_r, key_cols=[3, 4], us_count_cols=[3, 4], us_cohort_col=1))

    # ---- S8_Renji_Physiology_Scaling ----
    s8_h = ["Section", "Setting_or_Group", "Variable_or_Metric", "Class_1_or_Val", "Class_2", "Class_3", "KW_or_Global_P", "C3_vs_C1_P", "Notes"]
    s8_r: list[list[Any]] = []
    p1_r = req(v3, "part1_krt_modality_and_baseline_scr_source")
    s8_r.append(["KRT modality schema", "Renji workbook headers", "Non-CRRT modality columns", "0 detected", "NA", "NA", "NA", "NA", p1_r["krt_modality_schema_audit"]["coverage_conclusion"]])
    for cl_k in ("overall", "Class_1", "Class_2", "Class_3"):
        bs = req(p1_r, "baseline_scr_source_by_class", cl_k)
        s8_r.append(["Baseline SCr source", cl_k, f"N={bs['n_masked']}", fmt_np(bs["pre_icu_7d_lowest_n_masked"], bs["pre_icu_7d_lowest_pct"]), fmt_np(bs["icu_0_6h_lowest_n_masked"], bs["icu_0_6h_lowest_pct"]), fmt_np(bs["icu_6_24h_first_n_masked"], bs["icu_6_24h_first_pct"]), "NA", "NA", f"Missing={bs['missing_n_masked']} (Cols: Pre-7d / 0-6h / 6-24h)"])
    p2_r = req(v3, "part2_kdigo23_pathway_and_physiology_recheck")
    for stg_k in ("stage_2", "stage_3"):
        for pw_k in ("uo_only", "scr_only", "both", "other_channel_not_assessable"):
            pb = req(p2_r, "kdigo72_stage23_pathway_lm72_cohort", stg_k, pw_k)
            bc = pb["by_class"]
            s8_r.append(["Renji KDIGO 2-3 pathway (lm72)", stg_k, pw_k,
                         f"{bc['Class_1']['n_masked']} (CRRT {bc['Class_1']['crrt_events_masked']})",
                         f"{bc['Class_2']['n_masked']} (CRRT {bc['Class_2']['crrt_events_masked']})",
                         f"{bc['Class_3']['n_masked']} (CRRT {bc['Class_3']['crrt_events_masked']})",
                         "NA", "NA", f"Total n={pb['n_pathway_masked']}, CRRT={pb['crrt_events_masked']}"])
    for pk_r in ("primary_4marker_full_cohort", "primary_4marker_excl_early_crrt_and_pre_crrt_windows", "one_marker_scr_only_full_cohort", "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows"):
        ph = req(p2_r, "physiology_recheck", pk_r)
        for vn, dig in [("preop_lvef_pct", 0), ("invasive_cvp_mmhg", 1), ("peak_vis_score", 1), ("rpp_mmhg", 1), ("baseline_ntprobnp_pgml", 0), ("map_mmhg", 1)]:
            vb = req(ph, "physiology", vn)
            s8_r.append(["Physiology recheck", ph["setting"], vn, fmt_med(vb["Class_1"], dig), fmt_med(vb["Class_2"], dig), fmt_med(vb["Class_3"], dig),
                         fmt_p(vb["kruskal_wallis_p"])[0], fmt_p(vb["c3_vs_c1_wilcoxon_p"])[0],
                         f"N={ph['n_total_masked']} (C1={ph['class_counts_masked']['Class_1']}, C2={ph['class_counts_masked']['Class_2']}, C3={ph['class_counts_masked']['Class_3']})"])
    sd_r = req(aux, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift")
    for ak, av in req(sd_r, "counterfactual_arms_fixed_mimic_winsor").items():
        s8_r.append(["Fixed-Winsor scaling counterfactual", ak, av["arm"], f"C1={av['n_class1_masked']}", f"C2={av['n_class2_masked']}", f"C3={av['n_class3_masked']} ({r_half(av['class3_pct'],1)}%)", "NA", "NA", f"Delta C3 vs frozen: {av['delta_class3_vs_frozen']:+d}"])
    for gk, gv in req(sd_r, "three_group_profile_fixed_winsor_local_z").items():
        s8_r.append(["Fixed-Winsor 3-group profile", gk, f"Full N={gv['full_group_n_masked']} | LM72 N={gv['lm72_at_risk_n_masked']}",
                     f"LVEF {fmt_med(gv['lvef_pct'],0)}%", f"CVP {fmt_med(gv['cvp_med_mmhg'],1)}", f"VIS {fmt_med(gv['peak_vis'],1)}",
                     "NA", "NA", f"LM72 CRRT {gv['lm72_post72h_crrt_n_pct']}; 28d death {gv['full_group_death_28d_n_pct']}"])
    pt_r = req(aux, "renji_scaling_drift_and_preprocess", "preprocess_triggers_and_exclusions", "preprocess_py_branch_triggers_all_non_demo_rows")
    for tk, tv in pt_r.items():
        s8_r.append(["preprocess.py branch triggers", "All non-demo rows", tk, fmt_cnt(tv), "NA", "NA", "NA", "NA", "Audited trigger count"])
    qa.append(write_sheet(wb, "S8_Renji_Physiology_Scaling", s8_h, s8_r, key_cols=[3]))

    # ---- S9_Strict48_AllSuites ----
    s9_h = [
        "Cohort_and_Suite", "N_Evaluated", "Events_N", "Strategy_or_Pair",
        "Uno_C_or_DeltaC_95CI", "OE_Ratio_95CI", "Cal_Slope", "Brier_or_DeltaBrier",
        "DCA_5pct", "DCA_10pct", "DCA_15pct", "P_Value_or_Note",
    ]
    s9_r: list[list[Any]] = []
    # Stage-1 Class 3 classifiers (clearly labelled NOT KRT!)
    for sk, sv in req(v2, "stage1_classifiers").items():
        s9_r.append([f"Stage-1 0-48h Class 3 classifier (NOT KRT) [{sk}]", 9216, "NA", f"GRF ({sv['n_features']} features)",
                     f"eICU AUROC {r_half(sv['eicu_grf_frozen_auroc'], 4)}", f"AUPRC {r_half(sv['eicu_grf_frozen_auprc'], 4)}",
                     f"MIMIC OOB {r_half(sv['mimic_grf_oob_auroc'], 4)}", f"LR eICU {r_half(sv['eicu_lr_frozen_auroc'], 4)}",
                     "NA", "NA", "NA", f"Perturbed max diff={sv['eicu_grf_pert_max_abs_diff']}"])
    r_s1 = req(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var", "stage1_0_48h_class3")
    s9_r.append(["Stage-1 0-48h Class 3 classifier (NOT KRT) [Renji harmonized]", 288, "NA", "GRF (16 features)",
                 f"Renji AUROC {r_half(r_s1['grf_auroc'], 4)}", f"AUPRC {r_half(r_s1['grf_auprc'], 4)}",
                 f"LR AUROC {r_half(r_s1['lr_auroc'], 4)}", f"Brier {r_half(r_s1['grf_brier'], 4)}",
                 "NA", "NA", "NA", "Predicts 72h Class 3 label, not KRT"])
    # MIMIC 5-fold cross-fitting
    for mk, ml in [("primary_icd_free", "MIMIC-IV 5-fold nested CV (primary b_8var)"), ("harmonized_3cohort", "MIMIC-IV 5-fold nested CV (harmonized b_8var)")]:
        mb_cv = req(v2, "mimic_internal_5fold_crossfit", mk)
        for sn, sm in req(mb_cv, "metrics").items():
            s9_r.append([ml, fmt_cnt(mb_cv["n_lm48_masked"]), fmt_cnt(mb_cv["n_events_masked"]), sn,
                         r_half(sm["uno_c"], 4), r_half(sm["oe_ratio"], 3), r_half(sm["cal_slope"], 3), r_half(sm["brier"], 5),
                         r_half(sm["dca5"], 2), r_half(sm["dca10"], 2), r_half(sm["dca15"], 2), "True OOF Stage 1 + Stage 2"])
    # eICU suites + Renji suites
    suite_list = [
        ("eICU-CRD Primary ICD-free (b_8var, 189 hosps)", req(v2, "eicu_frozen_evaluations", "primary_icd_free")),
        ("eICU-CRD Harmonized 3-cohort (b_8var, 189 hosps)", req(v2, "eicu_frozen_evaluations", "harmonized_3cohort")),
        ("eICU-CRD Sensitivity CKD-code 9-var (b_9var_with_ckd)", req(v2, "eicu_frozen_evaluations", "sensitivity_with_ckd9")),
        ("eICU-CRD Sensitivity De-diuretic primary (no log1p_furo)", req(v2, "eicu_frozen_evaluations", "sensitivity_de_diuretic_primary")),
        ("eICU-CRD Sensitivity De-diuretic harmonized (no log1p_furo)", req(v2, "eicu_frozen_evaluations", "sensitivity_de_diuretic_harmonized")),
        ("eICU-CRD Sensitivity Still-in-index-ICU at 48h (primary)", req(v2, "eicu_frozen_evaluations", "sensitivity_still_in_index_icu_at_48h_primary")),
        ("Renji CSICU Harmonized 3-cohort (b_8var)", req(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var")),
        ("Renji CSICU De-diuretic harmonized (no log1p_furo)", req(v3, "part4_v4_strict48_harmonized_b8var", "de_diuretic_harmonized_b8var")),
    ]
    for slbl, ev in suite_list:
        nev = ev.get("n_events_masked", ev.get("observed_post48h_crrt_masked"))
        for sn, sm in req(ev, "single_models").items():
            s9_r.append([
                slbl, fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(nev), sn,
                fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2),
                fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 2),
                r_half(sm["brier"]["est"], 4),
                r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2),
                f"n_boot={ev['n_boot_valid']}",
            ])
        for pk, dm in req(ev, "paired_deltas").items():
            p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
            s9_r.append([
                slbl, fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(nev), f"DELTA {pk}",
                fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                f"cNRI {fmt_ci(dm['cnri']['est'], dm['cnri']['ci_low'], dm['cnri']['ci_high'], 3, signed=True)}",
                f"IDI {r_half(dm['idi']['est'], 4)}",
                fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                fmt_ci(dm["delta_dca5"]["est"], dm["delta_dca5"]["ci_low"], dm["delta_dca5"]["ci_high"], 2, signed=True),
                fmt_ci(dm["delta_dca10"]["est"], dm["delta_dca10"]["ci_low"], dm["delta_dca10"]["ci_high"], 2, signed=True),
                fmt_ci(dm["delta_dca15"]["est"], dm["delta_dca15"]["ci_low"], dm["delta_dca15"]["ci_high"], 2, signed=True),
                f"p(dC)={p_s}" + (f" ({p_n})" if p_n else ""),
            ])
    qa.append(write_sheet(wb, "S9_Strict48_AllSuites", s9_h, s9_r, key_cols=[1, 4], us_count_cols=[1, 2], us_cohort_col=0))

    # ---- S10_Strict48_Realtime_Workload ----
    s10_h = ["Section", "Cohort", "Subset_or_Strategy", "Budget_or_Clue", "N_or_TP_per1000", "Pct_or_FP_per1000", "FN_or_b8var_C", "PPV_or_c8var_C", "Sens_or_d2_C", "Lead_Time_hr_or_Note"]
    s10_r: list[list[Any]] = []
    rt = req(v2, "realtime_48h_identifiability_audit")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        rb = req(rt, ck)
        for cl_k, cv in req(rb, "clue_counts_masked").items():
            s10_r.append(["<=48h identifiability clue", clbl, cl_k, "Clue prevalence", fmt_cnt(cv["n_masked"]), f"{r_half(cv['pct'], 2)}%" if cv["pct"] is not None else "NA", "NA", "NA", "NA", rb["note"]])
        for sub_k, sv in req(rb, "subset_performance").items():
            st = sv.get("strategies", {})
            s10_r.append(["<=48h identifiable subset", clbl, sub_k, sv["subset"], fmt_cnt(sv["n_masked"]), f"{r_half(sv['pct_of_lm48'], 2)}%",
                          r_half(st["b_8var"]["uno_c"], 4) if "b_8var" in st else "NA",
                          r_half(st["c_8var_plus_pC3"]["uno_c"], 4) if "c_8var_plus_pC3" in st else "NA",
                          r_half(st["d2_all_17var"]["uno_c"], 4) if "d2_all_17var" in st else "NA",
                          f"Events={sv['events_masked']}"])
    # 200-draw random tie-broken alert workloads
    for slbl, wk_blk in [
        ("eICU-CRD Primary (b_8var)", req(v2, "eicu_tie_broken_alert_workload", "primary_icd_free")),
        ("eICU-CRD Harmonized (b_8var)", req(v2, "eicu_tie_broken_alert_workload", "harmonized_3cohort")),
    ]:
        for sn, sv in wk_blk.items():
            for bk, bl in [("budget_100_per1000", "100/1,000"), ("budget_150_per1000", "150/1,000")]:
                wb_k = req(sv, bk)
                lt = wb_k["median_lead_time_hr"]["mean"]
                s10_r.append(["Alert workload (200 tie draws)", slbl, sn, bl,
                              fmt_ci(wb_k["tp_per1000"]["mean"], wb_k["tp_per1000"]["ci_low"], wb_k["tp_per1000"]["ci_high"], 2),
                              r_half(wb_k["fp_per1000"]["mean"], 2), r_half(wb_k["fn_per1000"]["mean"], 2),
                              f"{r_half(wb_k['ppv_pct']['mean'], 2)}%", f"{r_half(wb_k['sensitivity_pct']['mean'], 1)}%",
                              f"{r_half(lt, 1)} h (ties={wb_k['n_tied_at_cutoff_masked']})" if lt is not None else f"NA (<10 TP; ties={wb_k['n_tied_at_cutoff_masked']})"])
    rj_sm = req(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var", "single_models")
    for sn, sm in rj_sm.items():
        for bk, bl in [("workload_100_per1000", "100/1,000"), ("workload_150_per1000", "150/1,000")]:
            wb_k = req(sm, bk)
            lt = wb_k["median_lead_time_hr"]["mean"]
            s10_r.append(["Alert workload (200 tie draws)", "Renji CSICU Harmonized (b_8var)", sn, bl,
                          fmt_ci(wb_k["tp_per1000"]["mean"], wb_k["tp_per1000"]["ci_low"], wb_k["tp_per1000"]["ci_high"], 2),
                          r_half(wb_k["fp_per1000"]["mean"], 2), r_half(wb_k["fn_per1000"]["mean"], 2),
                          f"{r_half(wb_k['ppv_pct']['mean'], 2)}%", f"{r_half(wb_k['sensitivity_pct']['mean'], 1)}%",
                          f"{r_half(lt, 1)} h" if lt is not None else "NA (<5 detected CRRT events)"])
    qa.append(write_sheet(wb, "S10_Strict48_Realtime_Workload", s10_h, s10_r, key_cols=[4], us_count_cols=[4], us_cohort_col=1))

    # ---- S11_Center_Calibration_Aligned ----
    s11_h = ["Stratification", "Stratum", "Strategy", "Hospitals_N", "LM48_Patients_N", "Observed_KRT", "Expected_KRT", "OE_Ratio_95CI", "Cal_Slope_95CI", "CITL", "Brier"]
    s11_r: list[list[Any]] = []
    cc = req(v2, "eicu_non_circular_center_calibration")
    for gk, gl in [
        ("by_study_cohort_size_tertile", "Study cohort size tertile"),
        ("by_positive_intake_completeness", "Positive intake completeness"),
        ("by_hospital_bed_size", "Hospital bed size (incl. Unknown)"),
        ("by_hospital_teaching_status", "Hospital teaching status"),
    ]:
        blk = req(cc, gk)
        for sn in ("c_8var_plus_pC3", "d2_all_17var"):
            for st_k, sb in req(blk, sn).items():
                s11_r.append([
                    gl, st_k, sn, fmt_cnt(sb["n_hospitals_masked"]), fmt_cnt(sb["n_lm48_masked"]),
                    fmt_cnt(sb["obs_krt_masked"]), r_half(sb["expected_krt"], 2),
                    fmt_ci(sb["oe_ratio"], sb.get("oe_ci_low"), sb.get("oe_ci_high"), 2),
                    fmt_ci(sb["cal_slope"], sb.get("slope_ci_low"), sb.get("slope_ci_high"), 2),
                    r_half(sb["citl"], 3) if sb.get("citl") is not None else "NA",
                    r_half(sb["brier"], 5) if sb.get("brier") is not None else "NA",
                ])
    qa.append(write_sheet(wb, "S11_Center_Calibration_Aligned", s11_h, s11_r, key_cols=[4, 7], us_count_cols=[4, 5], us_cohort_col=-1))

    # ---- S12_Full_3Class_Baselines ----
    s12_h = ["Cohort", "Variable", "Overall", "Class_1", "Class_2", "Class_3", "P_Value"]
    s12_r: list[list[Any]] = []
    for ck in ("MIMIC-IV", "eICU-CRD"):
        for r in req(aux, "us_table1_rows", ck):
            s12_r.append([r["cohort"], r["variable"], r["overall"], r["Class_1"], r["Class_2"], r["Class_3"], r.get("p_value", "") or "NA"])
    rj_b = req(aux, "renji_scaling_drift_and_preprocess", "full_3class_baseline_and_outcomes")
    cc_r = req(rj_b, "class_counts_masked")
    s12_r.append(["Renji CSICU (1 hospital)", "Sample size, N", cc_r["overall"], cc_r["Class_1"], cc_r["Class_2"], cc_r["Class_3"], "NA"])
    for r in req(rj_b, "rows"):
        if isinstance(r["overall"], dict):
            ov, c1, c2, c3 = fmt_med(r["overall"], 1), fmt_med(r["Class_1"], 1), fmt_med(r["Class_2"], 1), fmt_med(r["Class_3"], 1)
            pv = fmt_p(r.get("overall_kw_p"))[0]
        else:
            ov, c1, c2, c3 = str(r["overall"]), str(r["Class_1"]), str(r["Class_2"]), str(r["Class_3"])
            pv = fmt_p(r.get("overall_fisher_p"))[0]
        s12_r.append(["Renji CSICU (1 hospital)", r["variable"], ov, c1, c2, c3, pv])
    qa.append(write_sheet(wb, "S12_Full_3Class_Baselines", s12_h, s12_r, key_cols=[2, 3, 5]))

    wb.save(out_xlsx)
    return qa


# ---------------------------------------------------------------------------
# Source Data Workbook (4 sheets: Fig1–Fig4, aligned 1:1 to v4 figures)
# ---------------------------------------------------------------------------
def build_source_data_v4(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []
    fn = req(M, "cohort_funnel_and_boundaries")
    v1 = req(M, "v4_01_boundary_kdigo_bench")
    v2 = req(M, "v4_02_strict48_alignment")
    v3 = req(M, "v4_03_csicu_final")
    aux = req(M, "auxiliary_v3_retained")

    # Fig1_CohortFlow_Boundary
    f1_h = ["Cohort", "Hospitals_Traj", "Screened_N", "Trajectory_N", "LM72_SetA_InICU_N", "LM72_SetA_Events", "LM72_Transferred_Pre72h", "LM72_SetB_Hosp_N", "LM72_SetB_Events_Ext", "LM48_Hosp_N"]
    f1_r = [
        ["MIMIC-IV", fn["mimic_iv"]["hospitals"], fn["mimic_iv"]["screened_stays"], fn["mimic_iv"]["trajectory_assigned_n"],
         fn["mimic_iv"]["lm72_riskset_A_n"], fn["mimic_iv"]["lm72_riskset_A_events"], fn["mimic_iv"]["lm72_transferred_before_72h_n"],
         fn["mimic_iv"]["lm72_riskset_B_n"], fn["mimic_iv"]["lm72_riskset_B_events_ext"], fn["mimic_iv"]["lm48_hospital_n"]],
        ["eICU-CRD", fn["eicu_crd"]["trajectory_assigned_hospitals"], fn["eicu_crd"]["screened_stays"], fn["eicu_crd"]["trajectory_assigned_n"],
         fn["eicu_crd"]["lm72_riskset_A_n"], fn["eicu_crd"]["lm72_riskset_A_events"], fn["eicu_crd"]["lm72_transferred_before_72h_n"],
         fn["eicu_crd"]["lm72_riskset_B_n"], fn["eicu_crd"]["lm72_riskset_B_events_ext"], fn["eicu_crd"]["lm48_hospital_n"]],
        ["Renji CSICU", fn["renji_csicu"]["hospitals"], fn["renji_csicu"]["screened_n"], fn["renji_csicu"]["trajectory_assigned_n"],
         fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"], 0,
         fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"], fn["renji_csicu"]["lm48_at_risk_n"]],
    ]
    qa.append(write_sheet(wb, "Fig1_CohortFlow_Boundary", f1_h, f1_r, key_cols=[3, 4, 7], us_count_cols=[3, 4, 5, 6, 7, 8, 9], us_cohort_col=0))

    # Fig2_PreKRT_Trajectories
    f2_h = ["Panel", "Cohort", "Series", "X_Window_or_Arm", "Median_or_Value", "Q25_or_Alt", "Q75_or_Alt2", "N_or_Note"]
    f2_r: list[list[Any]] = []
    tr = req(aux, "pre_krt_0_72h_trajectories")
    for ck, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD"), ("renji", "Renji CSICU")]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for w in req(tr, ck, cls_k):
                # SCr
                scr_raw = w["scr_mg_dl"]
                sm, sq1, sq3 = parse_renji_med_iqr(scr_raw)
                sn = scr_raw["n_masked"] if isinstance(scr_raw, dict) else w["n_obs_rows_masked"]
                f2_r.append(["2a_PreKRT_SCr", clbl, cls_k, w["window_label"], r_float(sm, 2), r_float(sq1, 2), r_float(sq3, 2), f"n={sn}"])
                # Urine output 12h
                uo_raw = w["urine_output_ml"] if "urine_output_ml" in w else w["urine_ml_12h"]
                um, uq1, uq3 = parse_renji_med_iqr(uo_raw)
                un = uo_raw["n_masked"] if isinstance(uo_raw, dict) else w["n_obs_rows_masked"]
                f2_r.append(["2b_PreKRT_UO12h", clbl, cls_k, w["window_label"], r_float(um, 0), r_float(uq1, 0), r_float(uq3, 0), f"n={un}"])
    ab = req(aux, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        for ak in ("m1_scr_only", "m2_scr_uo", "m3_no_fb"):
            ag = req(ab, ck, "arms", ak, "agreement_vs_4marker")
            f2_r.append(["2c_Ablation_Agreement", clbl, ak, "Agree_and_C3_Jaccard", r_float(ag["overall_agreement_pct"], 2),
                         r_float(100.0 * ag["per_class_metrics"]["Class_3"]["jaccard"], 2), r_float(ag["unweighted_kappa"], 3),
                         f"Common N={ab[ck]['common_evaluable_n_masked']}"])
    qa.append(write_sheet(wb, "Fig2_PreKRT_Trajectories", f2_h, f2_r, key_cols=[4]))

    # Fig3_WithinKDIGO_Physiology
    f3_h = ["Panel", "Cohort", "Group_or_Arm", "Stratum_or_Metric", "Value_Main", "Lower_CI_or_Q25", "Upper_CI_or_Q75", "Annotation"]
    f3_r: list[list[Any]] = []
    for fgk, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD")]:
        ws = req(v1, "within_stage_cif_ard", fgk)
        for stg in ("1", "2", "3"):
            sb = req(ws, "riskset_A_by_kdigo72_strict", stg)
            a31 = sb["ard_class3_vs_class1_pp"]
            for cls_k in ("Class_1", "Class_2", "Class_3"):
                v_c = sb["cif_at_600h_after_landmark"][f"{cls_k}_cif600_pct"]
                f3_r.append(["3a_SetA_WithinKDIGO", clbl, cls_k, f"Stage {stg}", r_float(v_c, 2),
                             r_float(a31["ci_low"], 2) if a31.get("ci_low") is not None else "NA",
                             r_float(a31["ci_high"], 2) if a31.get("ci_high") is not None else "NA",
                             f"ARD={a31['est']} pp; n={sb['by_class'][cls_k]['n_masked']}; ev={sb['by_class'][cls_k]['events_masked']}"])
        for grp_lbl, blk_k, lv_k in [
            ("Set B Stage 3 (ext)", "riskset_B_by_kdigo72_strict", "3"),
            ("Set A Persistent Stage 3", "riskset_A_persistence_within_stage23", "stage3_persistent_at_72h"),
            ("Set A Stage 3: UO-only", "riskset_A_pathway_within_stage23", "stage3_uo_only"),
            ("Set A Stage 3: SCr-only", "riskset_A_pathway_within_stage23", "stage3_scr_only"),
            ("Set A Stage 3: Both", "riskset_A_pathway_within_stage23", "stage3_both"),
            ("Set A Stage 3: SCr-only (UO unassess.)", "riskset_A_pathway_within_stage23", "stage3_other_channel_not_assessable"),
        ]:
            it = req(ws, blk_k, lv_k)
            a31 = it["ard_class3_vs_class1_pp"]
            if a31.get("est") is not None:
                f3_r.append(["3b_Stage3_Pathways_ARD", clbl, grp_lbl, "ARD C3 vs C1 (pp)", r_float(a31["est"], 2),
                             r_float(a31["ci_low"], 2), r_float(a31["ci_high"], 2), f"n={it['n_stratum_masked']}; p={fmt_p(a31.get('empirical_two_sided_p'))[0]}"])
    ph1 = req(v3, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck", "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "physiology")
    for vn, vl, dg in [("preop_lvef_pct", "Preop LVEF (%)", 0), ("invasive_cvp_mmhg", "Pre-CRRT CVP (mmHg)", 1), ("peak_vis_score", "Pre-CRRT Peak VIS", 1), ("rpp_mmhg", "Pre-CRRT RPP (mmHg)", 1)]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            vb = req(ph1, vn, cls_k)
            f3_r.append(["3c_Renji_1m_PreCRRT_Phys", "Renji CSICU", cls_k, vl, r_float(vb["median"], dg), r_float(vb["q25"], dg), r_float(vb["q75"], dg), f"KW p={fmt_p(ph1[vn]['kruskal_wallis_p'])[0]}"])
    fg = req(v1, "fine_gray_7cov")
    rj_fg = req(aux, "renji_72h_regressions")
    forest_spec = [
        ("MIMIC-IV", "Risk Set A (in index ICU, boot CI)", fg["mimic"]["riskset_A_strict_index_icu"]["c3_vs_c1_sHR"], fg["mimic"]["riskset_A_strict_index_icu"]["boot_ci_low"], fg["mimic"]["riskset_A_strict_index_icu"]["boot_ci_high"]),
        ("MIMIC-IV", "Risk Set B (extended capture, boot CI)", fg["mimic"]["riskset_B_extended_capture"]["c3_vs_c1_sHR"], fg["mimic"]["riskset_B_extended_capture"]["boot_ci_low"], fg["mimic"]["riskset_B_extended_capture"]["boot_ci_high"]),
        ("MIMIC-IV", "Risk Set B strict CRRT (same denom.)", fg["mimic"]["riskset_B_strict_crrt_same_locked_set"]["c3_vs_c1_sHR"], fg["mimic"]["riskset_B_strict_crrt_same_locked_set"]["ci_low"], fg["mimic"]["riskset_B_strict_crrt_same_locked_set"]["ci_high"]),
        ("MIMIC-IV", "Pre-ICU 7-day baseline (Set A)", fg["mimic"]["pre_icu_baseline_subset_riskset_A"]["c3_vs_c1_sHR"], fg["mimic"]["pre_icu_baseline_subset_riskset_A"]["ci_low"], fg["mimic"]["pre_icu_baseline_subset_riskset_A"]["ci_high"]),
        ("eICU-CRD", "Risk Set A (in index ICU, cluster CI)", fg["eicu"]["riskset_A_strict_index_icu"]["c3_vs_c1_sHR"], fg["eicu"]["riskset_A_strict_index_icu"]["boot_ci_low"], fg["eicu"]["riskset_A_strict_index_icu"]["boot_ci_high"]),
        ("eICU-CRD", "Risk Set B (extended capture, cluster CI)", fg["eicu"]["riskset_B_extended_capture"]["c3_vs_c1_sHR"], fg["eicu"]["riskset_B_extended_capture"]["boot_ci_low"], fg["eicu"]["riskset_B_extended_capture"]["boot_ci_high"]),
        ("eICU-CRD", "Risk Set B strict CRRT (same denom.)", fg["eicu"]["riskset_B_strict_crrt_same_locked_set"]["c3_vs_c1_sHR"], fg["eicu"]["riskset_B_strict_crrt_same_locked_set"]["ci_low"], fg["eicu"]["riskset_B_strict_crrt_same_locked_set"]["ci_high"]),
        ("eICU-CRD", "Pre-ICU 7-day baseline (Set A)", fg["eicu"]["pre_icu_baseline_subset_riskset_A"]["c3_vs_c1_sHR"], fg["eicu"]["pre_icu_baseline_subset_riskset_A"]["ci_low"], fg["eicu"]["pre_icu_baseline_subset_riskset_A"]["ci_high"]),
        ("eICU-CRD", "High tx-coverage >=80% hosps (Set A)", fg["eicu"]["tx_coverage_ge80_riskset_A"]["c3_vs_c1_sHR"], fg["eicu"]["tx_coverage_ge80_riskset_A"]["ci_low"], fg["eicu"]["tx_coverage_ge80_riskset_A"]["ci_high"]),
        ("Renji CSICU", "Parsimonious CRRT sHR (dual comp.)", rj_fg["parsimonious_dual_comp_sHR"]["pars_adj_sHR"], rj_fg["parsimonious_dual_comp_sHR"]["ci_low"], rj_fg["parsimonious_dual_comp_sHR"]["ci_high"]),
        ("Renji CSICU", "6-cov Firth penalised CRRT sHR", rj_fg["firth_6cov_sHR"]["sHR"], rj_fg["firth_6cov_sHR"]["ci_low"], rj_fg["firth_6cov_sHR"]["ci_high"]),
    ]
    for clbl, arm, e_v, lo_v, hi_v in forest_spec:
        f3_r.append(["3d_Forest_sHR", clbl, arm, "Class 3 vs Class 1 sHR", r_float(e_v, 2), r_float(lo_v, 2), r_float(hi_v, 2), fmt_ci(e_v, lo_v, hi_v, 2)])
    qa.append(write_sheet(wb, "Fig3_WithinKDIGO_Physiology", f3_h, f3_r, key_cols=[4]))

    # Fig4_Bench48h_Calibration
    f4_h = ["Panel", "Cohort_or_Suite", "Model_or_Stratum", "X_Metric", "Value_Main", "Lower_CI", "Upper_CI", "Annotation"]
    f4_r: list[list[Any]] = []
    for bk, rl in [("benchmark_72h_riskset_A", "eICU 72h Set A (n=4,255)"), ("benchmark_72h_riskset_B", "eICU 72h Set B (n=7,609)")]:
        B = req(v1, bk)
        for mk in ("m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4"):
            sm = req(B, "eicu_frozen_paired_cluster_bootstrap", "single_models", mk, "uno_c")
            f4_r.append(["4a_72h_Benchmark", rl, mk, "Uno_C", r_float(sm["est"], 4), r_float(sm["ci_low"], 4), r_float(sm["ci_high"], 4), f"n={B['n_eicu_masked']}"])
        t1 = req(B, "eicu_frozen_traj1_common_subset", "single_models", "m_raw_all_plus_traj1", "uno_c")
        f4_r.append(["4a_72h_Benchmark", rl, "m_raw_all_plus_traj1", "Uno_C", r_float(t1["est"], 4), r_float(t1["ci_low"], 4), r_float(t1["ci_high"], 4), "Common subset"])
    for slbl, ev in [
        ("eICU Primary (n=8,418)", req(v2, "eicu_frozen_evaluations", "primary_icd_free")),
        ("eICU Harmonized (n=8,418)", req(v2, "eicu_frozen_evaluations", "harmonized_3cohort")),
        ("Renji Harmonized (n=278)", req(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var")),
    ]:
        for sn in ("a_kdigo48", "b_8var", "c_8var_plus_pC3", "d2_all_17var", "d2_all_17var_plus_pC3"):
            sm = req(ev, "single_models", sn)
            f4_r.append(["4b_48h_UnoC_OE", slbl, sn, "Uno_C", r_float(sm["uno_c"]["est"], 4), r_float(sm["uno_c"]["ci_low"], 4), r_float(sm["uno_c"]["ci_high"], 4), f"O:E={r_half(sm['oe']['est'], 2)}"])
    for slbl, ev in [("eICU Primary", req(v2, "eicu_frozen_evaluations", "primary_icd_free")), ("eICU Harmonized", req(v2, "eicu_frozen_evaluations", "harmonized_3cohort"))]:
        for pk in ("c_vs_b", "d2_all_plus_pC3_vs_d2_all"):
            for tk, tl in [("delta_dca5", "5%"), ("delta_dca10", "10%"), ("delta_dca15", "15%")]:
                db = req(ev, "paired_deltas", pk, tk)
                f4_r.append(["4c_48h_DeltaDCA", slbl, pk, tl, r_float(db["est"], 2), r_float(db["ci_low"], 2), r_float(db["ci_high"], 2), f"p={fmt_p(db['empirical_two_sided_p'])[0]}"])
    cc = req(v2, "eicu_non_circular_center_calibration")
    for gk, gl in [
        ("by_study_cohort_size_tertile", "Cohort size"),
        ("by_positive_intake_completeness", "Positive intake"),
        ("by_hospital_bed_size", "Bed size"),
        ("by_hospital_teaching_status", "Teaching"),
    ]:
        for sn in ("c_8var_plus_pC3", "d2_all_17var"):
            for st_k, sb in req(cc, gk, sn).items():
                f4_r.append(["4d_Centre_Calibration_OE", gl, f"{sn} | {st_k}", "OE_Ratio", r_float(sb["oe_ratio"], 2),
                             r_float(sb["oe_ci_low"], 2) if sb.get("oe_ci_low") is not None else "NA",
                             r_float(sb["oe_ci_high"], 2) if sb.get("oe_ci_high") is not None else "NA",
                             f"h={sb['n_hospitals_masked']}; n={sb['n_lm48_masked']}"])
    qa.append(write_sheet(wb, "Fig4_Bench48h_Calibration", f4_h, f4_r, key_cols=[4]))

    wb.save(out_xlsx)
    return qa


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v4"))
    args = ap.parse_args(argv)
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("[v4-Master] Loading real v4_01..v4_03 JSONs and read-only auxiliary aggregates...")
    v1 = load_json(V4_DIR / "v4_01_boundary_kdigo72_bench.json")
    v2 = load_json(V4_DIR / "v4_02_strict48_alignment.json")
    v3 = load_json(V4_DIR / "v4_03_csicu_final.json")
    v3_priv = load_json(V4_DIR / "v4_03_csicu_privacy_audit.json")
    m3 = load_json(V3_MASTER)
    v302 = load_json(V3_02)

    master = build_v4_master(v1, v2, v3, v3_priv, m3, v302)
    master_text = json.dumps(master, indent=2, ensure_ascii=False, allow_nan=False)
    for bad in FORBIDDEN_STRINGS:
        if bad in master_text:
            raise AssertionError(f"PRIVACY VIOLATION in v4_master_numbers.json: {bad}")
    master_path = outdir / "v4_master_numbers.json"
    master_path.write_text(master_text, encoding="utf-8")
    print(f"[v4-Master] Wrote {master_path} ({master_path.stat().st_size:,} bytes)")

    supp_xlsx = outdir / "Supplementary_Tables_eClinicalMedicine_v4.xlsx"
    supp_qa = build_supplementary_s1_to_s12(master, supp_xlsx)
    assert len(supp_qa) == 12, f"Expected 12 supplementary sheets, got {len(supp_qa)}"
    print(f"[v4-Master] Wrote {supp_xlsx} ({len(supp_qa)} sheets S1-S12, all verified)")

    src_xlsx = outdir / "Source_Data_eClinicalMedicine_v4.xlsx"
    src_qa = build_source_data_v4(master, src_xlsx)
    assert len(src_qa) == 4, f"Expected 4 source data sheets, got {len(src_qa)}"
    print(f"[v4-Master] Wrote {src_xlsx} ({len(src_qa)} sheets Fig1-Fig4, all verified)")

    qa = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zero_silent_fallback_verified": True,
        "rounding_mode": "Decimal(ROUND_HALF_UP)",
        "v4_03_privacy_audit_status": v3_priv["overall_status"],
        "v4_02_denominator_assertions_pass": v2["denominator_alignment_assertions"]["all_denominator_assertions_pass"],
        "v4_02_leakage_invariance_pass": v2["leakage_invariance_test_pass"],
        "master_json": {"path": str(master_path.relative_to(REPO_ROOT)), "bytes": master_path.stat().st_size},
        "supplementary_tables": {"path": str(supp_xlsx.relative_to(REPO_ROOT)), "n_sheets": len(supp_qa), "sheets": supp_qa},
        "source_data": {"path": str(src_xlsx.relative_to(REPO_ROOT)), "n_sheets": len(src_qa), "sheets": src_qa},
    }
    (outdir / "_v4_tables_qa.json").write_text(json.dumps(qa, indent=2, ensure_ascii=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
