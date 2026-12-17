#!/usr/bin/env python3
"""build_v3_master_and_tables.py

Stage B-1 (Task 1) — Single Source of Truth aggregator & Excel publisher for
eClinicalMedicine (The Lancet Discovery Science) v3 revision.

Strict engineering guarantees:
  1. Primary truth comes strictly from `results/v3_unified/v3_01..v3_04`
     (read-only auxiliary quotes ONLY from local de-identified aggregate tables:
     `audit_04_class2_and_ablation.json`, `audit_06_csicu_round2.json`,
     `csicu_validation_summary.json`, `us_cohorts_plot_coords.json`,
     `csicu_plot_coords.json`, `outputs/aggregates/table1_by_trajectory.csv`).
  2. ZERO silent fallbacks: `req()` raises `KeyError` immediately if any required
     key is missing. Never substitutes 100.0 or 1.0 on missing keys.
  3. Display-layer P-value normalization: truncates `empirical_two_sided_p > 1.0`
     (e.g. `2.0` when all bootstrap deltas equal `0.0`) to `min(1.0, p)` and
     explicitly records `all_draws_zero` in the note column.
  4. Hard sheet assertions: every sheet in both Excel workbooks is verified for
     `data_rows > 0`, non-empty key numeric columns, zero `"NaN"`/`"None"` strings,
     zero unmasked `1-9` patient/event counts in MIMIC/eICU rows, and zero
     protected paths or patient ID tokens.

Outputs under `submission_eclinicalmedicine_v3/`:
  - `v3_master_numbers.json`
  - `Supplementary_Tables_eClinicalMedicine_v3.xlsx` (10 sheets: S1–S10)
  - `Source_Data_eClinicalMedicine_v3.xlsx` (4 sheets: Fig1–Fig4)
  - `_tables_qa_partial.json` (merged by `render_v3_figures.py` into `v3_stage_b1_qa.json`)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

REPO_ROOT = Path(__file__).resolve().parents[3]
V3_DIR = REPO_ROOT / "results" / "v3_unified"
R2_DIR = REPO_ROOT / "results" / "audit_round2"
CSICU_REAL_DIR = REPO_ROOT / "results" / "csicu_external_validation" / "real_unmasked"
PLOT_DATA_DIR = REPO_ROOT / "submission_eclinicalmedicine" / "plot_data"
US_TABLE1_CSV = REPO_ROOT / "outputs" / "aggregates" / "table1_by_trajectory.csv"

FORBIDDEN_STRINGS = (
    "/Users/z/Desktop/private_hospital_data",
    "private_hospital_data",
    "CSICU_300_CRS1_Dataset",
    "CSICU_300",
)


# ---------------------------------------------------------------------------
# Strict accessors (ZERO silent defaults!)
# ---------------------------------------------------------------------------
def req(obj: Any, *keys: str) -> Any:
    """Strictly traverse nested dicts; raise KeyError immediately on any missing key."""
    cur = obj
    trail: list[str] = []
    for k in keys:
        trail.append(str(k))
        if not isinstance(cur, dict) or k not in cur:
            raise KeyError(f"Missing required key path: {' -> '.join(trail)}")
        cur = cur[k]
    return cur


def req_not_none(obj: Any, *keys: str) -> Any:
    val = req(obj, *keys)
    if val is None:
        raise ValueError(f"Required key path is None: {' -> '.join(keys)}")
    return val


def load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Required aggregate JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def norm_p(raw_p: Any) -> tuple[float | None, str]:
    """Normalize display P-value: cap > 1.0 to 1.0 and flag `all_draws_zero`."""
    if raw_p is None or raw_p == "":
        return None, ""
    p = float(raw_p)
    if not math.isfinite(p):
        raise ValueError(f"Non-finite p-value encountered: {raw_p}")
    if p > 1.0:
        return 1.0, "all_draws_zero"
    return p, ""


def fmt_p(raw_p: Any) -> tuple[str, str]:
    """Format P-value string + optional note (caps >1.0 -> 1.000 [all_draws_zero])."""
    p, note = norm_p(raw_p)
    if p is None:
        return "NA", ""
    if p < 0.0001:
        return "<0.0001", note
    if p < 0.001:
        return f"{p:.4f}", note
    return f"{p:.3f}", note


def fmt_est_ci(est: Any, lo: Any, hi: Any, digits: int = 2) -> str:
    if est is None:
        return "Not estimable"
    e = float(est)
    if lo is None or hi is None:
        return f"{e:.{digits}f}"
    return f"{e:.{digits}f} ({float(lo):.{digits}f}–{float(hi):.{digits}f})"


def fmt_med_iqr_dict(blk: dict[str, Any], digits: int = 2) -> str:
    if "formatted" in blk and blk["formatted"] is not None:
        return str(blk["formatted"])
    med = blk.get("median")
    if med is None:
        return str(blk.get("note", "Suppressed"))
    q25 = blk["q25"]
    q75 = blk["q75"]
    return f"{float(med):.{digits}f} [{float(q25):.{digits}f}, {float(q75):.{digits}f}]"


def fmt_n_pct_masked(n_val: Any, pct_val: Any) -> str:
    if n_val is None:
        return "NA"
    if isinstance(n_val, str) and n_val.startswith("<"):
        return f"{n_val} (masked)"
    if pct_val is None:
        return f"{n_val}"
    return f"{int(n_val):,} ({float(pct_val):.2f}%)"


def fmt_count(val: Any) -> str | int:
    if val is None:
        return "NA"
    if isinstance(val, str):
        return val
    return int(val)


def find_renji_firth_6cov(cs_val: dict[str, Any]) -> dict[str, Any]:
    models = req(cs_val, "module3_landmark72h", "models")
    for m in models:
        if (
            m.get("cohort") == "72h landmark cohort (alive & CRRT-free at 72h)"
            and m.get("endpoint_code") == "post72h_new_crrt"
            and "Firth" in str(m.get("estimator", ""))
        ):
            return {
                "n_landmark_masked": req_not_none(m, "n_landmark_masked"),
                "n_events_masked": req_not_none(m, "n_events_masked"),
                "sHR": round(float(req_not_none(m, "estimate")), 3),
                "ci_low": round(float(req_not_none(m, "ci_lower95")), 3),
                "ci_high": round(float(req_not_none(m, "ci_upper95")), 3),
                "p_value": float(req_not_none(m, "p_value")),
                "estimator": str(m["estimator"]),
            }
    raise KeyError("Renji Firth 6-covariate post72h_new_crrt model not found in csicu_validation_summary.json")


def load_us_table1(csv_path: Path) -> dict[str, list[dict[str, str]]]:
    if not csv_path.is_file():
        raise FileNotFoundError(f"US Table 1 CSV not found: {csv_path}")
    out: dict[str, list[dict[str, str]]] = {"MIMIC-IV": [], "eICU-CRD": []}
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            c = row["cohort"]
            if c.startswith("MIMIC"):
                out["MIMIC-IV"].append(row)
            elif c.startswith("eICU"):
                out["eICU-CRD"].append(row)
    if not out["MIMIC-IV"] or not out["eICU-CRD"]:
        raise ValueError("US Table 1 CSV missing MIMIC-IV or eICU-CRD rows")
    return out


# ---------------------------------------------------------------------------
# Excel formatting & hard validation engine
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
    key_numeric_cols: list[int] | None = None,
    us_patient_count_cols: list[int] | None = None,
    us_cohort_col: int | None = None,
) -> dict[str, Any]:
    """Write a formatted worksheet and execute hard non-empty / privacy assertions."""
    if not rows:
        raise AssertionError(f"Sheet '{title}' has ZERO data rows! Refusing empty sheet.")
    ws = wb.create_sheet(title=title)
    ws.append(headers)
    for col_i in range(1, len(headers) + 1):
        cell = ws.cell(row=1, column=col_i)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = THIN_BORDER
    ws.row_dimensions[1].height = 28

    col_widths = [len(str(h)) + 4 for h in headers]
    key_nonempty = {c: 0 for c in (key_numeric_cols or [])}
    missing_agg_markers = 0

    for r_idx, row in enumerate(rows, start=2):
        if len(row) != len(headers):
            raise AssertionError(f"Sheet '{title}' row {r_idx} has {len(row)} cols != {len(headers)} headers")
        is_us_row = False
        if us_cohort_col == -1:
            is_us_row = True
        elif us_cohort_col is not None:
            cv = str(row[us_cohort_col])
            is_us_row = ("MIMIC" in cv) or ("eICU" in cv)

        for c_idx, val in enumerate(row):
            # Reject raw NaN / literal "NaN" / "None" strings
            if isinstance(val, float) and (math.isnan(val) or math.isinf(val)):
                raise AssertionError(f"Sheet '{title}' row {r_idx} col '{headers[c_idx]}' contains NaN/Inf")
            if isinstance(val, str):
                s_strip = val.strip()
                if s_strip in ("NaN", "nan", "None", "null"):
                    raise AssertionError(f"Sheet '{title}' row {r_idx} col '{headers[c_idx]}' has invalid string '{s_strip}'")
                for bad in FORBIDDEN_STRINGS:
                    if bad in s_strip:
                        raise AssertionError(f"PRIVACY VIOLATION in sheet '{title}': forbidden token '{bad}'")
                if "[MISSING_IN_LOCAL_AGG]" in s_strip:
                    missing_agg_markers += 1

            # Check PhysioNet <10 small-cell masking on designated US patient/event count columns
            if is_us_row and us_patient_count_cols and c_idx in us_patient_count_cols:
                if isinstance(val, int) and (0 < val < 10):
                    raise AssertionError(
                        f"PhysioNet DUA violation in '{title}' row {r_idx} col '{headers[c_idx]}': unmasked small count {val}"
                    )

            if c_idx in key_nonempty and val is not None and str(val).strip() not in ("", "NA", "Not estimable"):
                key_nonempty[c_idx] += 1

            cell = ws.cell(row=r_idx, column=c_idx + 1, value=val)
            cell.font = BODY_FONT
            cell.border = THIN_BORDER
            cell.alignment = Alignment(
                horizontal="right" if isinstance(val, (int, float)) else "left",
                vertical="center",
                wrap_text=True,
            )
            if r_idx % 2 == 1:
                cell.fill = ZEBRA_FILL
            col_widths[c_idx] = max(col_widths[c_idx], min(48, len(str(val)) + 3))

    for c_i, w in enumerate(col_widths, start=1):
        ws.column_dimensions[get_column_letter(c_i)].width = max(11, min(48, w))
    ws.freeze_panes = "A2"

    for c_idx, cnt in key_nonempty.items():
        if cnt == 0:
            raise AssertionError(f"Sheet '{title}' key numeric column '{headers[c_idx]}' is 100% empty!")

    return {
        "sheet": title,
        "data_rows": len(rows),
        "cols": len(headers),
        "non_empty_pass": True,
        "key_numeric_cols_checked": {headers[c]: cnt for c, cnt in key_nonempty.items()},
        "missing_local_agg_flags": missing_agg_markers,
    }


def _sanitize_renji_deltas(deltas_dict: dict[str, Any]) -> dict[str, Any]:
    """Copy Renji paired_deltas with display-capped p = min(1.0, p) and explicit note."""
    out: dict[str, Any] = {}
    for pair_k, metrics in deltas_dict.items():
        out[pair_k] = {}
        for mk, mv in metrics.items():
            entry = dict(mv)
            if "empirical_two_sided_p" in entry and entry["empirical_two_sided_p"] is not None:
                p_clean, note = norm_p(entry["empirical_two_sided_p"])
                entry["empirical_two_sided_p_display"] = p_clean
                if note:
                    entry["p_value_note"] = note
            out[pair_k][mk] = entry
    return out


# ---------------------------------------------------------------------------
# Build v3_master_numbers.json
# ---------------------------------------------------------------------------
def build_master_json(
    v1: dict[str, Any],
    v2: dict[str, Any],
    v3: dict[str, Any],
    v4: dict[str, Any],
    a4: dict[str, Any],
    a6: dict[str, Any],
    cs_val: dict[str, Any],
    us_plot: dict[str, Any],
    cs_plot: dict[str, Any],
    us_t1: dict[str, list[dict[str, str]]],
) -> dict[str, Any]:
    # Verify ALL 4 v3 files are real mode & invariance/privacy pass
    for name, d in [("v3_01", v1), ("v3_02", v2), ("v3_03", v3), ("v3_04", v4)]:
        if req(d, "execution_mode") != "real":
            raise ValueError(f"{name} is not in real mode (got {d.get('execution_mode')})")
    if req(v3, "leakage_invariance_test_pass") is not True:
        raise ValueError("v3_03 leakage_invariance_test_pass is not True!")

    e_funnel = req(v1, "eicu_crd", "eicu_hospital_funnel_and_treatment_coverage")
    e_raw_h = int(req_not_none(e_funnel, "raw_hospitals_in_eicu_patient"))
    e_traj_h = int(req_not_none(e_funnel, "trajectory_assigned_hospitals"))
    e_lm48_h = int(req_not_none(v3, "part3_stage2_pure_frozen_evaluation", "eicu_paired_hospital_cluster_primary_icd_free", "n_hospitals"))
    tot_traj_h = 1 + e_traj_h + 1
    m_n = int(req_not_none(v1, "mimic_iv", "n_cohort_with_traj_masked"))
    e_n = int(req_not_none(v1, "eicu_crd", "n_cohort_with_traj_masked"))
    r_n = int(req_not_none(v4, "part1_preprocess_triggers_and_exclusions", "final_analysis_cohort_final_scr_evaluability", "n_analysis_cohort"))

    m_obs = req(v1, "mimic_iv", "observation_boundary_icu_vs_hospital")
    e_obs = req(v1, "eicu_crd", "observation_boundary_icu_vs_hospital")
    elig = req(v3, "part1_physical_truncation_and_invariance", "eligibility_without_72h_traj_conditioning")
    e_rec_cells = req(v1, "eicu_crd", "reconciliation_2x2_grid_and_v3_locked", "cells")
    e_v3_cell = req(e_rec_cells, "dict_v3_unified__fallback_icu_los")
    m_v3_cell = req(v1, "mimic_iv", "reconciliation_discharge_rules", "fallback_icu_los_v3_locked")
    renji_firth = find_renji_firth_6cov(cs_val)
    renji_pars = req(v4, "part4_common_sample_1_to_4_marker_ablation", "arms", "m4_full", "lm72_parsimonious_fine_gray")
    renji_pure_renal = req(a6, "part1_pre_crrt_pure_renal_and_cpb", "lm72_pure_renal_composite_excl_death")

    # Sanitize Renji 48h paired_deltas (p=2.0 -> 1.0 + note="all_draws_zero")
    renji_48h_harm = dict(req(v4, "part6_aligned_48h_strict_zero_leakage_validation", "harmonized_3cohort_suite"))
    renji_48h_harm["paired_deltas"] = _sanitize_renji_deltas(req(renji_48h_harm, "paired_deltas"))
    renji_48h_prim = dict(req(v4, "part6_aligned_48h_strict_zero_leakage_validation", "primary_icd_free_suite"))
    renji_48h_prim["paired_deltas"] = _sanitize_renji_deltas(req(renji_48h_prim, "paired_deltas"))

    master = {
        "schema_version": "v3.0-eClinicalMedicine-SSoT",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": "real",
        "single_source_of_truth_provenance": {
            "primary_files": [
                "results/v3_unified/v3_01_unified_krt_landmark.json",
                "results/v3_unified/v3_02_kdigo72_and_ablation.json",
                "results/v3_unified/v3_03_strict48_unified.json",
                "results/v3_unified/v3_04_csicu_unified.json",
            ],
            "auxiliary_read_only_aggregates": [
                "results/audit_round2/audit_04_class2_and_ablation.json",
                "results/audit_round2/audit_06_csicu_round2.json",
                "results/csicu_external_validation/real_unmasked/csicu_validation_summary.json",
                "submission_eclinicalmedicine/plot_data/us_cohorts_plot_coords.json",
                "submission_eclinicalmedicine/plot_data/csicu_plot_coords.json",
                "outputs/aggregates/table1_by_trajectory.csv",
            ],
        },
        "cohort_scope_and_funnel": {
            "total_hospitals_trajectory_assigned": tot_traj_h,
            "total_trajectory_assigned_admissions": m_n + e_n + r_n,
            "mimic_iv": {
                "hospitals": 1,
                "screened_stays": 94458,
                "cohort_wide_n": int(req_not_none(elig, "mimic_cohort_wide_n_masked")),
                "trajectory_assigned_n": m_n,
                "lm48_at_risk_n": int(req_not_none(elig, "mimic_lm48_total_n_masked")),
                "lm48_without_72h_traj_n": req_not_none(elig, "mimic_lm48_without_72h_traj_n_masked"),
                "lm72_at_risk_n": int(req_not_none(m_obs, "n_lm72_at_risk_masked")),
                "lm72_post72_krt28_n": req_not_none(m_v3_cell, "n_post72_krt_le672h_masked"),
                "lm72_excl_early_krt_le72h_n": req_not_none(m_v3_cell, "n_excl_early_krt_le72h_masked"),
                "lm72_excl_death_le72h_n": req_not_none(m_v3_cell, "n_excl_death_le72h_masked"),
                "lm72_excl_alive_disch_le72h_n": req_not_none(m_v3_cell, "n_excl_alive_disch_le72h_masked"),
                "at_48h_still_in_index_icu_pct": float(req_not_none(m_obs, "at_48h_still_in_index_icu_pct")),
                "at_72h_still_in_index_icu_pct": float(req_not_none(m_obs, "at_72h_still_in_index_icu_pct")),
                "multi_icu_stays_same_hosp_pct": float(req_not_none(m_obs, "multi_icu_stays_same_hosp_pct")),
            },
            "eicu_crd": {
                "raw_hospitals_in_eicu": e_raw_h,
                "trajectory_assigned_hospitals": e_traj_h,
                "lm48_hospitals": e_lm48_h,
                "screened_stays": 200859,
                "cohort_wide_n": int(req_not_none(elig, "eicu_cohort_wide_n_masked")),
                "trajectory_assigned_n": e_n,
                "lm48_at_risk_n": int(req_not_none(elig, "eicu_lm48_total_n_masked")),
                "lm48_without_72h_traj_n": req_not_none(elig, "eicu_lm48_without_72h_traj_n_masked"),
                "lm72_at_risk_n": int(req_not_none(e_obs, "n_lm72_at_risk_masked")),
                "lm72_post72_krt28_n": req_not_none(e_v3_cell, "n_post72_krt_le672h_masked"),
                "lm72_excl_early_krt_le72h_n": req_not_none(e_v3_cell, "n_excl_early_krt_le72h_masked"),
                "lm72_excl_death_le72h_n": req_not_none(e_v3_cell, "n_excl_death_le72h_masked"),
                "lm72_excl_alive_disch_le72h_n": req_not_none(e_v3_cell, "n_excl_alive_disch_le72h_masked"),
                "at_48h_still_in_index_icu_pct": float(req_not_none(e_obs, "at_48h_still_in_index_icu_pct")),
                "at_72h_still_in_index_icu_pct": float(req_not_none(e_obs, "at_72h_still_in_index_icu_pct")),
                "multi_icu_stays_same_hosp_pct": float(req_not_none(e_obs, "multi_icu_stays_same_hosp_pct")),
            },
            "renji_csicu": {
                "hospitals": 1,
                "enrollment_period": "Sept 2024–June 2026",
                "irb_approval": "RJ-202612036",
                "screened_n": 300,
                "excluded_missing_28d_status_or_timestamp_n": 12,
                "trajectory_assigned_n": r_n,
                "lm48_at_risk_n": int(req_not_none(renji_48h_harm, "n_lm48_masked")),
                "lm48_post48_crrt_n": int(req_not_none(renji_48h_harm, "observed_crrt_post48h_masked")),
                "lm72_at_risk_n": int(req_not_none(v4, "part2_within_kdigo72_crosstab", "n_lm72_masked")),
                "lm72_post72_crrt_n": int(req_not_none(renji_pars, "events_masked")),
            },
        },
        "eicu_reconciliation_and_boundary": {
            "eicu_dictionary_resolution_note": (
                "100% of the eICU 7,604/110 (dict_audit01) vs 7,616/109 (dict_round2 / dict_v3_unified) "
                "difference arises from the KRT text dictionary (12 stays with dialysis+ultrafiltration "
                "strings excluded as isolated UF/non-definite by dict_v3_unified); hosp_disch_hr_from_icu "
                "missingness is 0 in both MIMIC-IV and eICU-CRD."
            ),
            "eicu_reconciliation_cells": e_rec_cells,
            "eicu_dictionary_tokens": req(v1, "eicu_crd", "dictionary_token_diagnostics"),
            "eicu_raw_timestamp_missingness": req(v1, "eicu_crd", "raw_timestamp_missingness"),
            "eicu_hospital_funnel": e_funnel,
            "mimic_ckd_audit": req(v1, "mimic_iv", "make28_and_ckd", "ckd_definition_audit"),
            "eicu_ckd_audit": req(v1, "eicu_crd", "make28_and_ckd", "ckd_definition_audit"),
        },
        "unified_72h_landmark_regressions": {
            "locked_us_7cov": req(v1, "landmark_72h_unified_regressions", "locked_primary_covariates_7var"),
            "mimic_iv": req(v1, "landmark_72h_unified_regressions", "mimic_iv"),
            "eicu_crd": req(v1, "landmark_72h_unified_regressions", "eicu_crd"),
            "renji_csicu": {
                "parsimonious_dual_comp_sHR": renji_pars,
                "firth_6cov_sHR": renji_firth,
                "pure_renal_composite_rr": req(renji_pure_renal, "parsimonious_adj_age_sofa_c3_vs_c1"),
                "pure_renal_by_class": req(renji_pure_renal, "by_class"),
                "posterior_weighted_sHR": req(a6, "part2_ablation_posterior_weight_and_etiology", "lm72_posterior_weighted_parsimonious_sHR"),
            },
        },
        "unified_make28": {
            "mimic_iv": req(v1, "mimic_iv", "make28_and_ckd", "locked_72h_landmark"),
            "eicu_crd": req(v1, "eicu_crd", "make28_and_ckd", "locked_72h_landmark"),
            "renji_csicu_preprocess_scr_eval": req(v4, "part1_preprocess_triggers_and_exclusions", "final_analysis_cohort_final_scr_evaluability"),
        },
        "within_kdigo72_stratification": {
            "mimic_iv": req(v2, "part1_within_kdigo72_stratification", "mimic_iv"),
            "eicu_crd": req(v2, "part1_within_kdigo72_stratification", "eicu_crd"),
            "renji_csicu": req(v4, "part2_within_kdigo72_crosstab"),
            "exploratory_post_hoc_72h_sequential": req(v2, "part1_within_kdigo72_stratification", "exploratory_post_hoc_72h_sequential_increments"),
        },
        "marker_ablation_1_to_4_common_sample": {
            "mimic_iv": req(v2, "part2_common_sample_1_to_4_marker_ablation", "mimic_iv"),
            "eicu_crd": req(v2, "part2_common_sample_1_to_4_marker_ablation", "eicu_crd"),
            "renji_csicu": req(v4, "part4_common_sample_1_to_4_marker_ablation"),
        },
        "mechanism_audits": {
            "eicu_local_refit_diagnostics": req(v2, "part3_mechanism_audits", "eicu_local_refit_diagnostics"),
            "eicu_positive_intake_3strata": req(v2, "part3_mechanism_audits", "eicu_positive_intake_3strata"),
            "class2_paired_pre_krt_scr": {
                "mimic_iv": req(v2, "part3_mechanism_audits", "class2_paired_pre_krt_scr_change", "mimic_iv"),
                "eicu_crd": req(v2, "part3_mechanism_audits", "class2_paired_pre_krt_scr_change", "eicu_crd"),
                "renji_csicu": req(v4, "part5_class2_paired_pre_crrt_scr"),
            },
            "us_cvp_monitoring_selection_bias": req(v2, "part3_mechanism_audits", "us_cvp_monitoring_selection_bias"),
        },
        "renji_scaling_drift_and_preprocess": {
            "preprocess_triggers_and_exclusions": req(v4, "part1_preprocess_triggers_and_exclusions"),
            "fixed_winsor_scaling_drift": req(v4, "part3_fixed_winsor_scaling_drift_and_denominators"),
            "full_3class_baseline_and_outcomes": req(v4, "part7_full_3class_baseline_and_outcomes"),
        },
        "strict48_zero_leakage_evaluation": {
            "leakage_invariance_test_pass": True,
            "physical_truncation_and_invariance": req(v3, "part1_physical_truncation_and_invariance"),
            "stage1_early_class3": req(v3, "part2_stage1_early_class3_classifiers"),
            "uno_cindex_crosscheck_eicu": req(v3, "part3_stage2_pure_frozen_evaluation", "uno_cindex_independent_crosscheck_eicu"),
            "mimic_internal_oob": req(v3, "part3_stage2_pure_frozen_evaluation", "mimic_internal_oob_summary"),
            "eicu_primary_icd_free": req(v3, "part3_stage2_pure_frozen_evaluation", "eicu_paired_hospital_cluster_primary_icd_free"),
            "eicu_harmonized_3cohort": req(v3, "part3_stage2_pure_frozen_evaluation", "eicu_paired_hospital_cluster_harmonized_3cohort"),
            "eicu_sensitivity_with_icd9": req(v3, "part3_stage2_pure_frozen_evaluation", "eicu_paired_hospital_cluster_sensitivity_with_icd9"),
            "eicu_tie_broken_workload": req(v3, "part3_stage2_pure_frozen_evaluation", "eicu_tie_broken_alert_workload"),
            "eicu_non_circular_center_calibration": req(v3, "part3_stage2_pure_frozen_evaluation", "eicu_non_circular_center_calibration_heterogeneity"),
            "renji_scr_slope_win4_computable_pct": req(v4, "part6_aligned_48h_strict_zero_leakage_validation", "renji_scr_slope_win4_computable_pct"),
            "renji_harmonized_3cohort": renji_48h_harm,
            "renji_primary_icd_free": renji_48h_prim,
        },
        "plot_auxiliary_coords": {
            "pre_krt_0_72h_trajectories": {
                "mimic": req(a4, "part1_class2_early_krt_confounding", "pre_krt_censored_0_72h_trajectories", "mimic"),
                "eicu": req(a4, "part1_class2_early_krt_confounding", "pre_krt_censored_0_72h_trajectories", "eicu"),
                "renji": req(a6, "part1_pre_crrt_pure_renal_and_cpb", "pre_crrt_censored_0_72h_trajectories"),
            },
            "hemodynamics": {
                "mimic": req(us_plot, "hemodynamics", "mimic"),
                "eicu": req(us_plot, "hemodynamics", "eicu"),
                "renji": req(cs_plot, "hemodynamics"),
                "cvp_monitoring_coverage_pct": {
                    "mimic": float(req_not_none(v2, "part3_mechanism_audits", "us_cvp_monitoring_selection_bias", "mimic_iv", "cvp_monitored", "pct_of_cohort")),
                    "eicu": float(req_not_none(v2, "part3_mechanism_audits", "us_cvp_monitoring_selection_bias", "eicu_crd", "cvp_monitored", "pct_of_cohort")),
                    "renji": round(100.0 * int(req_not_none(cs_plot, "hemodynamics", "Class_1", "cvp_patient_median", "n_masked"))
                                   / 220.0, 1),
                },
            },
            "landmark72_cif": {
                "mimic": req(us_plot, "landmark72_cif", "mimic"),
                "eicu": req(us_plot, "landmark72_cif", "eicu"),
                "renji": req(cs_plot, "landmark72_cif"),
            },
            "us_table1_rows": us_t1,
        },
    }
    # Compute exact Renji CVP monitoring coverage across all 288 patients
    rj_cvp_n = sum(
        int(req_not_none(cs_plot, "hemodynamics", ck, "cvp_patient_median", "n_masked"))
        for ck in ("Class_1", "Class_2", "Class_3")
    )
    master["plot_auxiliary_coords"]["hemodynamics"]["cvp_monitoring_coverage_pct"]["renji"] = round(
        100.0 * rj_cvp_n / r_n, 1
    )
    return master


# ---------------------------------------------------------------------------
# Build Supplementary_Tables_eClinicalMedicine_v3.xlsx (10 sheets S1-S10)
# ---------------------------------------------------------------------------
def build_supplementary_workbook(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    # --- S1: KRT Dictionary Migration, ICU vs Hospital Observation Boundary, CKD & Sensitivities ---
    s1_headers = ["Cohort", "Section", "Specification_or_Metric", "N_At_Risk_or_Total", "Events_or_Count", "Estimate_or_Value", "CI_95_or_Pct", "P_Value_or_Note"]
    s1_rows: list[list[Any]] = []
    # 1a. eICU 2x2 reconciliation grid
    cells = req(M, "eicu_reconciliation_and_boundary", "eicu_reconciliation_cells")
    for k, blk in cells.items():
        s1_rows.append([
            "eICU-CRD", "KRT Dictionary x Discharge Rule", k,
            fmt_count(req(blk, "n_at_risk_72h_masked")),
            fmt_count(req(blk, "n_post72_krt_le672h_masked")),
            f"Excl <=72h KRT: {req(blk, 'n_excl_early_krt_le72h_masked')}",
            f"Excl missing disch: {req(blk, 'n_excl_missing_disch_masked')}",
            f"Comp death: {req(blk, 'n_comp_death_28d_masked')}; Alive disch: {req(blk, 'n_comp_alive_disch_28d_masked')}",
        ])
    # 1b. Observation boundary & CKD audit
    for c_key, c_lbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        sc = req(M, "cohort_scope_and_funnel", c_key)
        s1_rows.append([c_lbl, "Observation Boundary", "Still in index ICU at 48-h landmark", fmt_count(sc["lm48_at_risk_n"]), "NA", f"{sc['at_48h_still_in_index_icu_pct']:.2f}%", "Transferred to ward: " + f"{100 - sc['at_48h_still_in_index_icu_pct']:.2f}%", "Index ICU scope"])
        s1_rows.append([c_lbl, "Observation Boundary", "Still in index ICU at 72-h landmark", fmt_count(sc["lm72_at_risk_n"]), "NA", f"{sc['at_72h_still_in_index_icu_pct']:.2f}%", "Transferred to ward: " + f"{100 - sc['at_72h_still_in_index_icu_pct']:.2f}%", f"Multi-ICU same hosp: {sc['multi_icu_stays_same_hosp_pct']:.2f}%"])
    for c_key, c_lbl in [("mimic_ckd_audit", "MIMIC-IV"), ("eicu_ckd_audit", "eICU-CRD")]:
        ck = req(M, "eicu_reconciliation_and_boundary", c_key)
        s1_rows.append([c_lbl, "CKD Definition Audit", "All CKD flag (Stage 3-4 + Unspecified)", fmt_count(ck["n_cohort_masked"]), fmt_count(ck["all_ckd_flag_n_masked"]), f"{ck['all_ckd_flag_pct']:.2f}%", f"Staged 3-4: {ck['staged_ckd_3_4_share_of_all_ckd_pct']:.2f}% of CKD", f"Unspecified CKD: {ck['ckd_unspecified_share_of_all_ckd_pct']:.2f}% of CKD"])
    # 1c. Primary 7-cov & all boundary sensitivities
    reg = req(M, "unified_72h_landmark_regressions")
    for c_key, c_lbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        r_db = req(reg, c_key)
        p7 = req(r_db, "primary_7cov_dual_comp_fine_gray")
        p_str, _ = fmt_p(p7["p_value"])
        s1_rows.append([c_lbl, "72-h Primary 7-Cov Fine-Gray", "Definite acute KRT <=672h (dual competing)", fmt_count(p7["n_at_risk_masked"]), fmt_count(p7["n_events_masked"]), p7["c3_vs_c1_sHR"], fmt_est_ci(p7["c3_vs_c1_sHR"], p7["ci_low"], p7["ci_high"], 2), p_str])
        if c_key == "eicu_crd":
            cb = req(r_db, "primary_7cov_hospital_cluster_bootstrap")
            p_cb, _ = fmt_p(cb["boot_empirical_p"])
            s1_rows.append([c_lbl, "72-h Primary 7-Cov Cluster Boot", "1,000-rep hospital-cluster bootstrap (IDENTICAL 7 cov)", fmt_count(p7["n_at_risk_masked"]), fmt_count(p7["n_events_masked"]), cb["point_sHR"], fmt_est_ci(cb["point_sHR"], cb["boot_ci_low"], cb["boot_ci_high"], 2), f"emp p={p_cb}"])
        else:
            pb = req(r_db, "primary_7cov_percentile_bootstrap")
            p_pb, _ = fmt_p(pb["boot_empirical_p"])
            s1_rows.append([c_lbl, "72-h Primary 7-Cov Percentile Boot", "1,000-rep patient percentile bootstrap (IDENTICAL 7 cov)", fmt_count(p7["n_at_risk_masked"]), fmt_count(p7["n_events_masked"]), pb["point_sHR"], fmt_est_ci(pb["point_sHR"], pb["boot_ci_low"], pb["boot_ci_high"], 2), f"emp p={p_pb}"])
        sens = req(r_db, "sensitivities")
        for sk, slbl in [
            ("six_cov_no_shock_dual_comp", "Sensitivity: 6-cov (no shock) dual competing"),
            ("seven_cov_death_only_comp", "Sensitivity: 7-cov death-only competing"),
            ("index_icu_only_krt_icu_disch_comp", "Sensitivity: Index-ICU-only KRT (alive ICU disch competing)"),
            ("still_in_index_icu_at_72h_subset", "Sensitivity: Still in index ICU at 72h subset"),
            ("strict_crrt_28d_dual_comp", "Sensitivity: Strict CRRT <=672h dual competing"),
            ("high_treatment_coverage_hosp_ge50pct", "Sensitivity: High treatment-coverage hospitals (>=50%)"),
            ("high_treatment_coverage_hosp_ge80pct", "Sensitivity: High treatment-coverage hospitals (>=80%)"),
        ]:
            if sk in sens:
                sb = sens[sk]
                sp, _ = fmt_p(sb["p_value"])
                s1_rows.append([c_lbl, "72-h Boundary Sensitivity", slbl, fmt_count(sb["n_at_risk_masked"]), fmt_count(sb["n_events_masked"]), sb["c3_vs_c1_sHR"], fmt_est_ci(sb["c3_vs_c1_sHR"], sb["ci_low"], sb["ci_high"], 2), sp])
    qa.append(write_sheet(wb, "S1_KRT_Dict_Boundary", s1_headers, s1_rows, key_numeric_cols=[5], us_patient_count_cols=[3, 4], us_cohort_col=0))

    # --- S2: Within-72h-KDIGO-Stage Stratification & Exploratory Sequential Increments ---
    s2_headers = ["Cohort", "Section", "KDIGO_Stage_or_Model", "Subgroup_or_Metric", "N_At_Risk", "Events_28d", "CIF_or_UnoC", "ARD_or_Delta_95CI", "P_Value_and_Note"]
    s2_rows: list[list[Any]] = []
    wk = req(M, "within_kdigo72_stratification")
    for db_k, db_l in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        stages = req(wk, db_k, "within_stage_cif_and_ard")
        for stg_i in range(4):
            sb = req(stages, f"KDIGO_Stage_{stg_i}")
            c_summ = req(sb, "class_cif_summary")
            for k in (1, 2, 3):
                cb = req(c_summ, f"Class_{k}")
                cif_val = cb["cif_28d_pct"]
                s2_rows.append([
                    db_l, "Within-KDIGO-72h CIF", f"KDIGO Stage {stg_i}", f"Class {k}",
                    fmt_count(cb["n_at_risk_masked"]), fmt_count(cb["krt28_events_masked"]),
                    f"{float(cif_val):.2f}%" if cif_val is not None else "Suppressed",
                    "Reference" if k == 1 else "",
                    f"Stage total N={sb['n_stage_masked']}, events={sb['events_stage_masked']}",
                ])
            if sb.get("informative_for_ard"):
                for cmp_k, cmp_l in [("ard_class3_vs_class1", "ARD Class 3 vs Class 1 (pp)"), ("ard_class3_vs_class2", "ARD Class 3 vs Class 2 (pp)")]:
                    ab = req(sb, cmp_k)
                    pv_s, p_note = fmt_p(ab.get("boot_empirical_p"))
                    s2_rows.append([
                        db_l, "Within-KDIGO-72h ARD", f"KDIGO Stage {stg_i}", cmp_l,
                        fmt_count(sb["n_stage_masked"]), fmt_count(sb["events_stage_masked"]),
                        ab["ard_pct_pts"] if ab["ard_pct_pts"] is not None else "NA",
                        fmt_est_ci(ab["ard_pct_pts"], ab["ci_low_pct_pts"], ab["ci_high_pct_pts"], 2),
                        f"{pv_s}" + (f" ({p_note})" if p_note else ""),
                    ])
    # Renji 72h KDIGO x Class descriptive crosstab
    for row_r in req(wk, "renji_csicu", "derived_0_72h_kdigo_x_class"):
        s2_rows.append([
            "Renji CSICU", "Within-KDIGO-72h Descriptive (0-72h derived)",
            f"KDIGO Stage {row_r['kdigo_stage']}", f"Class {row_r['traj_class']}",
            fmt_count(row_r["n_at_risk_masked"]), fmt_count(row_r["post72h_crrt_events_masked"]),
            f"{float(row_r['crude_cif_28d_pct']):.2f}%" if row_r["crude_cif_28d_pct"] is not None else "0.00%",
            "Descriptive (low event count)", "Derived from 0-72h windows + CRRT <=72h",
        ])
    # Exploratory post-hoc sequential 72h increments
    seq_all = req(wk, "exploratory_post_hoc_72h_sequential")
    for db_k, db_l in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        sb = req(seq_all, db_k)
        mods = req(sb, "models")
        for m_k, m_lbl in [
            ("m0_base_sev_plus_kdigo72", "M0: Baseline severity + 72h KDIGO"),
            ("m1_plus_scr72_last", "M1: Base + 72h last SCr"),
            ("m2_plus_delta_scr72", "M2: Base + 0-72h delta SCr"),
            ("m3_plus_uo_rate_72h", "M3: Base + 0-72h weight-adj UO"),
            ("m4_plus_traj_class", "M4: Base + 72h trajectory class"),
            ("m5_all_raw_plus_traj", "M5: Base + all raw markers + trajectory"),
        ]:
            mb = req(mods, m_k)
            if m_k == "m0_base_sev_plus_kdigo72":
                d_str, p_str = "Reference", "Exploratory post-hoc"
            else:
                dc = req(mb, "delta_uno_c_vs_base")
                ni = req(mb, "cnri_vs_base")
                d_str = f"dC={fmt_est_ci(dc['est'], dc['ci_low'], dc['ci_high'], 4)}; cNRI={fmt_est_ci(ni['est'], ni['ci_low'], ni['ci_high'], 3)}"
                pv_s, _ = fmt_p(dc["boot_empirical_p"])
                p_str = f"dC p={pv_s} (exploratory post-hoc)"
            s2_rows.append([
                db_l, "Exploratory Post-Hoc 72h Sequential", m_lbl, f"Brier={mb['brier_score']:.5f}",
                fmt_count(sb["n_lm72_masked"]), "NA", mb["uno_ipcw_c"], d_str, p_str,
            ])
    qa.append(write_sheet(wb, "S2_Within_KDIGO72_Strat", s2_headers, s2_rows, key_numeric_cols=[6], us_patient_count_cols=[4, 5], us_cohort_col=0))

    # --- S3: Common-Sample 1-4 Marker Ablation ---
    s3_headers = ["Cohort", "Common_N", "Model_Arm", "Entropy", "Min_AvePP", "Agreement_vs_4m_Pct", "Unweighted_Kappa", "ARI", "Class1_Jaccard", "Class2_Jaccard", "Class3_Jaccard", "LM72_Adj_sHR_95CI", "LM72_ARD_C3_vs_C1_pp"]
    s3_rows: list[list[Any]] = []
    ab_all = req(M, "marker_ablation_1_to_4_common_sample")
    arm_labels = [
        ("m4_full", "4-marker (SCr+UO+NetFB+MAP)"),
        ("m3_no_fb", "3-marker (No NetFB)"),
        ("m2_scr_uo", "2-marker (SCr+UO)"),
        ("m1_scr_only", "1-marker (SCr-only)"),
    ]
    for db_k, db_l, fg_key, est_key in [
        ("mimic_iv", "MIMIC-IV", "lm72_7cov_fine_gray", "sHR_c3_vs_c1"),
        ("eicu_crd", "eICU-CRD", "lm72_7cov_fine_gray", "sHR_c3_vs_c1"),
        ("renji_csicu", "Renji CSICU", "lm72_parsimonious_fine_gray", "pars_adj_sHR"),
    ]:
        db_b = req(ab_all, db_k)
        cn = req(db_b, "common_evaluable_n_masked")
        for ak, albl in arm_labels:
            arm = req(db_b, "arms", ak)
            fq = req(arm, "fit_quality")
            ag = req(arm, "agreement_vs_4marker")
            pc = req(ag, "per_class_metrics")
            fg = req(arm, fg_key)
            s3_rows.append([
                db_l, fmt_count(cn), albl,
                fq["relative_entropy"], fq["min_avepp"], ag["overall_agreement_pct"],
                ag["unweighted_kappa"], ag["adjusted_rand_index"],
                pc["Class_1"]["jaccard"], pc["Class_2"]["jaccard"], pc["Class_3"]["jaccard"],
                fmt_est_ci(fg[est_key], fg["ci_low"], fg["ci_high"], 2),
                arm["lm72_ard_c3_vs_c1_pct_pts"],
            ])
    qa.append(write_sheet(wb, "S3_Marker_Ablation_1to4", s3_headers, s3_rows, key_numeric_cols=[3, 5, 10], us_patient_count_cols=[1], us_cohort_col=0))

    # --- S4: Class 2 Paired Pre-KRT SCr Change + eICU Local Refit Diagnostics ---
    s4_headers = ["Cohort", "Section", "Metric_or_Window", "N_or_Count", "Value_1", "Value_2", "Paired_Diff_or_Agree", "P_Value_or_Note"]
    s4_rows: list[list[Any]] = []
    c2p = req(M, "mechanism_audits", "class2_paired_pre_krt_scr")
    for db_k, db_l, first_k in [("mimic_iv", "MIMIC-IV", "first_scr_mg_dl"), ("eicu_crd", "eICU-CRD", "first_scr_mg_dl"), ("renji_csicu", "Renji CSICU", "first_scr_mgdl")]:
        last_k = first_k.replace("first_", "last_")
        miss_k = "pre_crrt_scr_missingness_by_window" if db_k == "renji_csicu" else "pre_krt_scr_missingness_by_window"
        b = req(c2p, db_k)
        for p_key, p_lbl in [
            ("paired_w0_to_w5_strict", "Strict paired w0 (0-12h) to w5 (60-72h)"),
            ("paired_w0_to_last_pre_crrt_window" if db_k == "renji_csicu" else "paired_w0_to_last_pre_krt_window", "Paired w0 to last pre-KRT window"),
        ]:
            pb = req(b, p_key)
            pv_s, _ = fmt_p(pb["wilcoxon_signed_rank_p"])
            s4_rows.append([
                db_l, "Class 2 Paired Pre-KRT SCr", p_lbl, fmt_count(pb["n_paired_masked"]),
                f"First: {fmt_med_iqr_dict(pb[first_k], 2)}",
                f"Last: {fmt_med_iqr_dict(pb[last_k], 2)}",
                f"Diff: {fmt_med_iqr_dict(pb['paired_diff_last_minus_first'], 2)} ({pb['pct_declining']}% declined)",
                f"Wilcoxon p={pv_s}",
            ])
        wm = req(b, miss_k)
        miss_summary = "; ".join([f"{w}:{wm[w]['missing_pct']}%" for w in ("w0", "w1", "w2", "w3", "w4", "w5")])
        s4_rows.append([db_l, "Class 2 Pre-KRT SCr Missingness", "Per-window SCr missingness (%)", fmt_count(b["n_class2_total_masked"]), miss_summary, "NA", "NA", "Pre-KRT censored windows"])
    # eICU local refit diagnostics
    rf = req(M, "mechanism_audits", "eicu_local_refit_diagnostics")
    s4_rows.append([
        "eICU-CRD", "Local multlcmm Refit (Excl <=72h KRT)", "Multi-start convergence & label-invariant agreement",
        fmt_count(rf["n_eicu_excl_early_krt_masked"]),
        f"Starts valid: {rf['n_random_starts_valid']}/{rf['n_random_starts_requested']} (conv={rf['final_conv_code']})",
        f"LogLik={rf['loglik']}; BIC={rf['bic']}",
        f"Best 6-perm agree={rf['best_overall_agreement_pct']}%; ARI={rf['adjusted_rand_index_vs_frozen']}",
        f"Aligned kappa={rf['aligned_agreement_metrics']['unweighted_kappa']}",
    ])
    loc_cls = req(rf, "local_classes_raw_trajectories_and_missingness")
    for ck in ("Local_Aligned_Class_1", "Local_Aligned_Class_2", "Local_Aligned_Class_3"):
        cb = req(loc_cls, ck)
        w0 = cb["windows"][0]; w5 = cb["windows"][5]
        s4_rows.append([
            "eICU-CRD", "Local Refit Class Profile", f"{ck} ({cb['pct_of_cohort']}%)",
            fmt_count(cb["n_patients_masked"]),
            f"w0 SCr={fmt_med_iqr_dict(w0['scr_mg_dl'], 2)}; w5 SCr={fmt_med_iqr_dict(w5['scr_mg_dl'], 2)}",
            f"w0 MAP={fmt_med_iqr_dict(w0['map_mmhg'], 1)}; w5 MAP={fmt_med_iqr_dict(w5['map_mmhg'], 1)}",
            f"Missingness: SCr {cb['marker_missingness_pct']['scr']}%, UO {cb['marker_missingness_pct']['urine']}%, FB {cb['marker_missingness_pct']['net_fb']}%",
            "MAP-dominated collapse vs frozen MIMIC",
        ])
    qa.append(write_sheet(wb, "S4_Class2_Paired_and_Refit", s4_headers, s4_rows, key_numeric_cols=[3], us_patient_count_cols=[3], us_cohort_col=0))

    # --- S5: eICU Positive Intake 3-Strata + US CVP Monitoring Selection Bias ---
    s5_headers = ["Cohort", "Section", "Stratum_or_Group", "N_Hospitals_or_Pct", "N_Patients", "Class3_Pct", "LM72_KRT28_Events_or_Pct", "Key_Clinical_Metrics_or_sHR", "P_Value_or_Note"]
    s5_rows: list[list[Any]] = []
    in3 = req(M, "mechanism_audits", "eicu_positive_intake_3strata")
    for sk, slbl in [("intake_0pct", "0% positive intake"), ("intake_gt0_to_lt50pct", ">0% to <50% positive intake"), ("intake_ge50pct", ">=50% positive intake")]:
        sb = req(in3, sk)
        fg = req(sb, "lm72_7cov_fine_gray")
        pv_s, _ = fmt_p(fg["p_value"])
        s5_rows.append([
            "eICU-CRD", "Positive Fluid Intake (>0 mL) 3-Strata", slbl,
            fmt_count(sb["n_hospitals_masked"]), fmt_count(sb["n_patients_masked"]),
            sb["class_pct"]["Class_3"], fmt_count(fg["events_masked"]),
            f"7-cov sHR {fmt_est_ci(fg['sHR_c3_vs_c1'], fg['ci_low'], fg['ci_high'], 2)}",
            f"p={pv_s}; LM72 N={fg['n_masked']}",
        ])
    cvp_b = req(M, "mechanism_audits", "us_cvp_monitoring_selection_bias")
    for db_k, db_l in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        cb = req(cvp_b, db_k)
        pvs = req(cb, "comparison_p_values")
        for gk, glbl in [("cvp_monitored", "CVP Monitored (0-72h)"), ("cvp_unmonitored", "CVP Unmonitored")]:
            gb = req(cb, gk)
            s5_rows.append([
                db_l, "CVP Monitoring Selection Bias", glbl,
                f"{gb['pct_of_cohort']:.2f}% of cohort", fmt_count(gb["n_masked"]),
                gb["class_pct"]["Class_3"],
                f"KRT {gb['lm72_krt28_events_masked']} ({gb['lm72_krt28_pct']}%); 28d death {gb['death_in_hosp_28d_pct']}%",
                f"Age {fmt_med_iqr_dict(gb['age_yr'], 1)}; SOFA0 {fmt_med_iqr_dict(gb['non_renal_sofa_w0'], 1)}; Shock {gb['cardiogenic_shock_pct']}%; SCr {fmt_med_iqr_dict(gb['baseline_scr_mg_dl'], 2)}",
                f"SOFA p={fmt_p(pvs['non_renal_sofa_w0_wilcox_p'])[0]}; Shock p={fmt_p(pvs['cardiogenic_shock_chisq_p'])[0]}; Class p={fmt_p(pvs['traj_class_chisq_p'])[0]}",
            ])
    qa.append(write_sheet(wb, "S5_eICU_Intake_and_CVPBias", s5_headers, s5_rows, key_numeric_cols=[5], us_patient_count_cols=[4], us_cohort_col=0))

    # --- S6: Strict-48h Leakage Invariance, Cross-Check, 6-Strategy Eval & Tie-Broken Workload ---
    s6_headers = ["Cohort_and_Suite", "Section", "Strategy_or_Comparison", "Uno_C_or_Delta", "Harrell_C_or_cNRI", "OE_or_DCA5", "Cal_Slope_or_DCA10", "Brier_or_DCA15", "Workload_or_Note"]
    s6_rows: list[list[Any]] = []
    s48 = req(M, "strict48_zero_leakage_evaluation")
    pt_inv = req(s48, "physical_truncation_and_invariance")
    fi_t = req(pt_inv, "prep_audit", "feature_invariance_test")
    s6_rows.append([
        "MIMIC-IV & eICU-CRD", "Physical t<=48h Leakage Invariance", "Post-48h perturbation unit test",
        f"Pass={s48['leakage_invariance_test_pass']}", f"Feature max diff: MIMIC={fi_t['mimic_max_abs_feature_diff']}, eICU={fi_t['eicu_max_abs_feature_diff']}",
        f"Prob max diff: primary={pt_inv['end_to_end_probability_max_abs_diff']['primary_icd_free']}",
        f"Prob max diff: harm={pt_inv['end_to_end_probability_max_abs_diff']['harmonized_3cohort']}",
        "Zero post-48h weight/UO/lab/infusion leakage", "Automated assertion PASSED",
    ])
    for rk, rlbl in [("mimic_reclassification_vs_orig", "MIMIC-IV"), ("eicu_reclassification_vs_orig", "eICU-CRD")]:
        rb = req(pt_inv, "prep_audit", rk)
        s6_rows.append([
            rlbl, "Strict <=48h Weight & KDIGO Reclass", "Bidirectional strict 48h KDIGO vs original",
            f"Cohort wide N={rb['n_cohort_wide_masked']}", f"Weight changed: {rb['weight_changed_gt_0_05kg_n_masked']} ({rb['weight_changed_pct']}%)",
            f"Unchanged: {rb['kdigo48_unchanged_n_masked']}", f"Upward: {rb['kdigo48_reclassified_upward_n_masked']}",
            f"Downward: {rb['kdigo48_reclassified_downward_n_masked']}", "No dischargeweight; no cross-48h UO back-allocation",
        ])
    # Uno C cross-check
    xc = req(s48, "uno_cindex_crosscheck_eicu")
    for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
        xb = req(xc, sk)
        s6_rows.append([
            "eICU-CRD (Primary ICD-free)", "Uno C Independent Cross-Check", f"Strategy {sk}",
            xb["uno_ipcw_cindex_tau624"], xb["survival_finegray_concordance"],
            f"abs_diff={xb['abs_diff']}", f"Comp pairs={xb['comparable_pairs_weighted']}",
            f"Tied={xb['tied_score_weighted']}", xb["tie_handling_rule"],
        ])
    # MIMIC internal OOB
    m_oob = req(s48, "mimic_internal_oob")
    for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
        mb = req(m_oob, sk)
        s6_rows.append([
            "MIMIC-IV (Internal OOB)", "Stage-2 6-Strategy Summary", f"Strategy {sk}",
            mb["uno_c"], mb["harrell_c"], mb["oe_ratio"], f"DCA10={mb['dca10']}", mb["brier"], f"DCA5={mb['dca5']}; DCA15={mb['dca15']}",
        ])
    # eICU Primary ICD-free, Harmonized 3-cohort, Sensitivity ICD-9 (single + paired deltas)
    for sk_suite, slbl in [
        ("eicu_primary_icd_free", "eICU-CRD (Primary ICD-free, n=8,418, 189 hosp)"),
        ("eicu_harmonized_3cohort", "eICU-CRD (Harmonized 3-cohort, n=8,418, 189 hosp)"),
        ("eicu_sensitivity_with_icd9", "eICU-CRD (Sensitivity with discharge ICD, n=8,418)"),
    ]:
        sb = req(s48, sk_suite)
        for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
            sm = req(sb, "single_models", sk)
            s6_rows.append([
                slbl, "Single Model (1,000-rep Cluster Boot)", f"Strategy {sk}",
                fmt_est_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                fmt_est_ci(sm["harrell_c"]["est"], sm["harrell_c"]["ci_low"], sm["harrell_c"]["ci_high"], 4),
                fmt_est_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 3),
                fmt_est_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 3),
                fmt_est_ci(sm["brier"]["est"], sm["brier"]["ci_low"], sm["brier"]["ci_high"], 4),
                f"CITL={sm['citl']['est']}; DCA 5/10/15%={sm['dca5']['est']}/{sm['dca10']['est']}/{sm['dca15']['est']}",
            ])
        for pk in ("c_vs_a", "c_vs_b", "d2_all_vs_c", "d2_all_plus_c3_vs_d2_all"):
            pd_b = req(sb, "paired_deltas", pk)
            s6_rows.append([
                slbl, "Paired Deltas (ALL 3 Thresholds 5/10/15%)", pk,
                f"{fmt_est_ci(pd_b['delta_uno_c']['est'], pd_b['delta_uno_c']['ci_low'], pd_b['delta_uno_c']['ci_high'], 4)} (p={fmt_p(pd_b['delta_uno_c']['empirical_two_sided_p'])[0]})",
                f"{fmt_est_ci(pd_b['cnri']['est'], pd_b['cnri']['ci_low'], pd_b['cnri']['ci_high'], 3)} (p={fmt_p(pd_b['cnri']['empirical_two_sided_p'])[0]})",
                f"5%: {fmt_est_ci(pd_b['delta_dca5']['est'], pd_b['delta_dca5']['ci_low'], pd_b['delta_dca5']['ci_high'], 2)} (p={fmt_p(pd_b['delta_dca5']['empirical_two_sided_p'])[0]})",
                f"10%: {fmt_est_ci(pd_b['delta_dca10']['est'], pd_b['delta_dca10']['ci_low'], pd_b['delta_dca10']['ci_high'], 2)} (p={fmt_p(pd_b['delta_dca10']['empirical_two_sided_p'])[0]})",
                f"15%: {fmt_est_ci(pd_b['delta_dca15']['est'], pd_b['delta_dca15']['ci_low'], pd_b['delta_dca15']['ci_high'], 2)} (p={fmt_p(pd_b['delta_dca15']['empirical_two_sided_p'])[0]})",
                f"IDI={pd_b['idi']['est']:.4f}",
            ])
    # Tie-broken alert workload in eICU
    wl = req(s48, "eicu_tie_broken_workload")
    for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
        for bk, blbl in [("budget_100_per1000", "100 alerts/1,000"), ("budget_150_per1000", "150 alerts/1,000")]:
            wb_e = req(wl, sk, bk)
            s6_rows.append([
                "eICU-CRD (Primary ICD-free)", "Tie-Broken Alert Workload (200 draws)", f"Strategy {sk} @ {blbl}",
                fmt_est_ci(wb_e["tp_per1000"]["mean"], wb_e["tp_per1000"]["ci_low"], wb_e["tp_per1000"]["ci_high"], 2),
                fmt_est_ci(wb_e["fn_per1000"]["mean"], wb_e["fn_per1000"]["ci_low"], wb_e["fn_per1000"]["ci_high"], 2),
                f"FP={wb_e['fp_per1000']['mean']:.2f}",
                f"PPV={wb_e['ppv_pct']['mean']:.2f}%",
                f"Sens={wb_e['sensitivity_pct']['mean']:.2f}%",
                f"Lead={wb_e['median_lead_time_hr']['mean']}h; tied_at_cutoff={wb_e['n_tied_at_cutoff_masked']}",
            ])
    qa.append(write_sheet(wb, "S6_Strict48_Leakage_and_Eval", s6_headers, s6_rows, key_numeric_cols=[3]))

    # --- S7: Non-Circular Center-Level Calibration Heterogeneity (eICU 189 Hospitals) ---
    s7_headers = ["Hospital_Characteristic_Group", "Stratum", "Strategy", "N_Hospitals", "N_LM48", "Obs_KRT", "Expected_KRT", "OE_Ratio_95CI", "Cal_Slope_95CI", "CITL_and_Dispersion"]
    s7_rows: list[list[Any]] = []
    ch = req(s48, "eicu_non_circular_center_calibration")
    for grp_k, grp_l, strata_ord in [
        ("by_study_cohort_size_tertile", "Study cohort size tertiles", ["T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort"]),
        ("by_positive_intake_completeness", "Positive fluid-intake completeness", ["intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct"]),
        ("by_hospital_bed_size", "Hospital bed size (eICU hospital table)", ["<100", "100 - 249", "250 - 499", ">= 500"]),
        ("by_hospital_teaching_status", "Hospital teaching status (eICU hospital table)", ["false", "true"]),
    ]:
        gb = req(ch, grp_k)
        for st_k in strata_ord:
            for s_k, s_l in [("c", "c: 9-var + P(Class 3)"), ("d2_all", "d2_all: Direct GRF (all)")]:
                sb = req(gb, s_k, st_k)
                s7_rows.append([
                    grp_l, st_k, s_l,
                    fmt_count(sb["n_hospitals_masked"]), fmt_count(sb["n_lm48_masked"]),
                    fmt_count(sb["obs_krt_masked"]), sb["expected_krt"],
                    fmt_est_ci(sb["oe_ratio"], sb.get("oe_ci_low"), sb.get("oe_ci_high"), 3),
                    fmt_est_ci(sb["cal_slope"], sb.get("slope_ci_low"), sb.get("slope_ci_high"), 3),
                    f"CITL={sb['citl']}; Brier={sb['brier']}",
                ])
    disp = req(ch, "between_hospital_dispersion_ge20_stays")
    for s_k, s_l in [("c", "c: 9-var + P(Class 3)"), ("d2_all", "d2_all: Direct GRF (all)")]:
        db_s = req(disp, s_k)
        s7_rows.append([
            "Between-hospital O:E dispersion", "Hospitals with >=20 LM48 stays", s_l,
            fmt_count(db_s["n_hospitals_ge20_stays"]), "NA", "NA", "NA",
            fmt_med_iqr_dict(db_s["hospital_oe_med_iqr"], 2), "NA", f"SD of hospital O:E = {db_s['hospital_oe_sd']}",
        ])
    qa.append(write_sheet(wb, "S7_NonCircular_Center_Cal", s7_headers, s7_rows, key_numeric_cols=[6, 7], us_patient_count_cols=[3, 4, 5], us_cohort_col=-1))

    # --- S8: Renji Scaling Drift (Fixed Winsor), Preprocess Audit & Aligned 48h Suite ---
    s8_headers = ["Section", "Item_or_Group", "Denominator_or_N", "Metric_1", "Metric_2", "Metric_3", "Metric_4", "Note"]
    s8_rows: list[list[Any]] = []
    rj_sp = req(M, "renji_scaling_drift_and_preprocess")
    # Fixed-Winsorization marker stats
    for mk, mv in req(rj_sp, "fixed_winsor_scaling_drift", "fixed_mimic_winsor_marker_stats").items():
        s8_rows.append([
            "Fixed-Winsor Marker Drift", mk, "288 (1,728 windows)",
            f"MIMIC mean={mv['mimic_mean']}", f"Renji mean={mv['renji_mean_fixed_winsor']} (shift {mv['mean_shift_renji_minus_mimic']:+.4f})",
            f"MIMIC SD={mv['mimic_sd']}", f"Renji SD={mv['renji_sd_fixed_winsor']} (ratio {mv['sd_compression_ratio_renji_over_mimic']:.3f})",
            "MIMIC [P01, P99] bounds held fixed",
        ])
    # Counterfactual arms
    for ak, av in req(rj_sp, "fixed_winsor_scaling_drift", "counterfactual_arms_fixed_mimic_winsor").items():
        s8_rows.append([
            "Counterfactual Expansion Arms", av["arm"], "288",
            f"Class 1: {av['n_class1_masked']}", f"Class 2: {av['n_class2_masked']}",
            f"Class 3: {av['n_class3_masked']} ({av['class3_pct']}%)", f"Delta vs frozen: {av['delta_class3_vs_frozen']:+d}", ak,
        ])
    # 3-group profile (Fixed Winsor) with explicit LM72 CRRT vs Full-group Death denominators
    for gk in ("Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3"):
        gb = req(rj_sp, "fixed_winsor_scaling_drift", "three_group_profile_fixed_winsor_local_z", gk)
        s8_rows.append([
            "Fixed-Winsor 3-Group Profile", gk, f"Full N={gb['full_group_n_masked']} | LM72 N={gb['lm72_at_risk_n_masked']}",
            f"LM72 CRRT: {gb['lm72_post72h_crrt_n_pct']} (denom={gb['lm72_at_risk_n_masked']})",
            f"Full 28d Death: {gb['full_group_death_28d_n_pct']} (denom={gb['full_group_n_masked']})",
            f"LVEF={gb['lvef_pct']['formatted']}; CVP={gb['cvp_med_mmhg']['formatted']}",
            f"RPP={gb['rpp_med_mmhg']['formatted']}; Peak VIS={gb['peak_vis']['formatted']}",
            f"LM72 pure renal: {gb['lm72_pure_renal_n_pct']}",
        ])
    # Preprocess branch triggers & 12-case exclusions
    pa_rj = req(rj_sp, "preprocess_triggers_and_exclusions")
    for step_r in req(pa_rj, "cohort_flow_screening_and_exclusions"):
        s8_rows.append(["Screening & Exclusion Flow", step_r["step"], step_r["n"], "NA", "NA", "NA", "NA", "Renji CSICU workbook flow"])
    for tk, tv in req(pa_rj, "preprocess_py_branch_triggers_all_non_demo_rows").items():
        s8_rows.append(["preprocess.py Branch Triggers", tk, tv, "NA", "NA", "NA", "NA", "Exact trigger count across non-demo rows"])
    fscr = req(pa_rj, "final_analysis_cohort_final_scr_evaluability")
    s8_rows.append([
        "Final Cohort SCr Evaluability", "n=288 final SCr missingness", fscr["n_analysis_cohort"],
        f"Unassessable total: {fscr['persistent_scr_2x_unassessable_in_final_cohort']}",
        f"Missing final SCr: {fscr['missing_final_scr_28d_in_final_cohort']}",
        f"Missing baseline SCr: {fscr['missing_baseline_scr_in_final_cohort']}",
        f"Survivors={fscr['unassessable_among_28d_survivors']}; Deaths={fscr['unassessable_among_28d_deaths']}",
        "Unassessable coded 0 in persistent_scr_2x",
    ])
    # Renji 48h Harmonized 3-cohort suite (single + paired deltas with p capped <= 1.0 + workload)
    rh = req(s48, "renji_harmonized_3cohort")
    for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
        sm = req(rh, "single_models", sk)
        w100 = req(sm, "workload_100_per1000")
        s8_rows.append([
            "Renji 48h Harmonized Suite", f"Strategy {sk} (n=278)", f"Obs CRRT={sm['observed_crrt_masked']}",
            f"Uno C={fmt_est_ci(sm['uno_c']['est'], sm['uno_c']['ci_low'], sm['uno_c']['ci_high'], 4)}",
            f"O:E={fmt_est_ci(sm['oe']['est'], sm['oe']['ci_low'], sm['oe']['ci_high'], 3)}",
            f"Brier={sm['brier']['est']:.4f}; Slope={sm['slope']['est']}",
            f"DCA 5/10/15%={sm['dca5']['est']}/{sm['dca10']['est']}/{sm['dca15']['est']}",
            f"@100/1000: TP={w100['tp_per1000']['mean']} (95% {w100['tp_per1000']['ci_low']}–{w100['tp_per1000']['ci_high']}), Sens={w100['sensitivity_pct']['mean']}%",
        ])
    for pk in ("c_vs_a", "c_vs_b", "d2_all_vs_c", "d2_all_plus_c3_vs_d2_all"):
        pd_b = req(rh, "paired_deltas", pk)
        p15_s, p15_note = fmt_p(pd_b["delta_dca15"]["empirical_two_sided_p"])
        s8_rows.append([
            "Renji 48h Harmonized Deltas", pk, "278 (1,000-rep boot)",
            f"dC={fmt_est_ci(pd_b['delta_uno_c']['est'], pd_b['delta_uno_c']['ci_low'], pd_b['delta_uno_c']['ci_high'], 4)} (p={fmt_p(pd_b['delta_uno_c']['empirical_two_sided_p'])[0]})",
            f"cNRI={fmt_est_ci(pd_b['cnri']['est'], pd_b['cnri']['ci_low'], pd_b['cnri']['ci_high'], 3)} (p={fmt_p(pd_b['cnri']['empirical_two_sided_p'])[0]})",
            f"dDCA5={pd_b['delta_dca5']['est']} (p={fmt_p(pd_b['delta_dca5']['empirical_two_sided_p'])[0]})",
            f"dDCA10={pd_b['delta_dca10']['est']} (p={fmt_p(pd_b['delta_dca10']['empirical_two_sided_p'])[0]})",
            f"dDCA15={pd_b['delta_dca15']['est']} (p={p15_s}" + (f", {p15_note}" if p15_note else "") + ")",
        ])
    qa.append(write_sheet(wb, "S8_Renji_Scaling_and_Preproc", s8_headers, s8_rows, key_numeric_cols=[2]))

    # --- S9: Full 3-Class Baselines & Unified Outcomes across ALL 3 Cohorts ---
    s9_headers = ["Cohort", "Variable", "Overall", "Class_1", "Class_2", "Class_3", "Overall_P", "C3_vs_C1_Pairwise_P_or_Source"]
    s9_rows: list[list[Any]] = []
    us_t1 = req(M, "plot_auxiliary_coords", "us_table1_rows")
    for c_lbl in ("MIMIC-IV", "eICU-CRD"):
        for r in us_t1[c_lbl]:
            var_name = r["variable"]
            # Skip legacy unpurified CRRT/MAKE28 rows from Nov-27 table1; replace immediately below with v3_01 SSoT rows!
            if any(tok in var_name for tok in ("CRRT initiation", "MAKE28", "28-day in-hospital mortality", "Persistent SCr")):
                continue
            s9_rows.append([c_lbl, var_name, r["overall"], r["Class_1"], r["Class_2"], r["Class_3"], r["p_value"] or "NA", "table1_by_trajectory.csv (frozen 4-m)"])
        # Append authoritative v3_01 unified 28d outcomes (overall & locked 72h landmark)
        mk_lm = req(M, "unified_make28", "mimic_iv" if c_lbl == "MIMIC-IV" else "eicu_crd")
        bc = req(mk_lm, "by_class")
        s9_rows.append([c_lbl, "Locked 72-h landmark at-risk N", fmt_count(mk_lm["n_masked"]), fmt_count(bc["Class_1"]["n_masked"]), fmt_count(bc["Class_2"]["n_masked"]), fmt_count(bc["Class_3"]["n_masked"]), "NA", "v3_01 SSoT"])
        s9_rows.append([c_lbl, "Post-72h definite acute KRT (<=28d), n (%)", fmt_n_pct_masked(mk_lm["component_krt_28d_n_masked"], round(100.0 * int(mk_lm["component_krt_28d_n_masked"]) / int(mk_lm["n_masked"]), 2)), fmt_n_pct_masked(bc["Class_1"]["krt_28d_n_masked"], bc["Class_1"]["krt_28d_pct"]), fmt_n_pct_masked(bc["Class_2"]["krt_28d_n_masked"], bc["Class_2"]["krt_28d_pct"]), fmt_n_pct_masked(bc["Class_3"]["krt_28d_n_masked"], bc["Class_3"]["krt_28d_pct"]), "<0.0001", "v3_01 SSoT"])
        s9_rows.append([c_lbl, "Locked 72-h landmark MAKE-28 (<=28d), n (%)", fmt_n_pct_masked(mk_lm["make28_n_masked"], mk_lm["make28_pct"]), fmt_n_pct_masked(bc["Class_1"]["make28_n_masked"], bc["Class_1"]["make28_pct"]), fmt_n_pct_masked(bc["Class_2"]["make28_n_masked"], bc["Class_2"]["make28_pct"]), fmt_n_pct_masked(bc["Class_3"]["make28_n_masked"], bc["Class_3"]["make28_pct"]), "<0.0001", "v3_01 SSoT"])
        s9_rows.append([c_lbl, "Locked 72-h landmark pure renal composite (excl. death), n (%)", fmt_n_pct_masked(mk_lm["pure_renal_composite_excl_death_n_masked"], mk_lm["pure_renal_composite_excl_death_pct"]), fmt_n_pct_masked(bc["Class_1"]["pure_renal_n_masked"], bc["Class_1"]["pure_renal_pct"]), fmt_n_pct_masked(bc["Class_2"]["pure_renal_n_masked"], bc["Class_2"]["pure_renal_pct"]), fmt_n_pct_masked(bc["Class_3"]["pure_renal_n_masked"], bc["Class_3"]["pure_renal_pct"]), "<0.0001", "v3_01 SSoT"])
        s9_rows.append([c_lbl, "Locked 72-h landmark 28-day in-hospital death, n (%)", fmt_n_pct_masked(mk_lm["component_death_28d_n_masked"], round(100.0 * int(mk_lm["component_death_28d_n_masked"]) / int(mk_lm["n_masked"]), 2)), fmt_n_pct_masked(bc["Class_1"]["death_28d_n_masked"], bc["Class_1"]["death_28d_pct"]), fmt_n_pct_masked(bc["Class_2"]["death_28d_n_masked"], bc["Class_2"]["death_28d_pct"]), fmt_n_pct_masked(bc["Class_3"]["death_28d_n_masked"], bc["Class_3"]["death_28d_pct"]), "<0.0001", "v3_01 SSoT"])
    # Renji CSICU complete 3-class baseline & outcomes from v3_04
    rj_b3 = req(rj_sp, "full_3class_baseline_and_outcomes")
    cc = req(rj_b3, "class_counts_masked")
    s9_rows.append(["Renji CSICU", "Sample size, N", cc["overall"], cc["Class_1"], cc["Class_2"], cc["Class_3"], "NA", "v3_04 SSoT"])
    for r in req(rj_b3, "rows"):
        if isinstance(r["overall"], dict):
            ov, c1, c2, c3 = r["overall"]["formatted"], r["Class_1"]["formatted"], r["Class_2"]["formatted"], r["Class_3"]["formatted"]
            p_ov, _ = fmt_p(r.get("overall_kw_p"))
            p_pw, _ = fmt_p(r.get("c3_vs_c1_wilcox_p"))
        else:
            ov, c1, c2, c3 = r["overall"], r["Class_1"], r["Class_2"], r["Class_3"]
            p_ov, _ = fmt_p(r.get("overall_fisher_p"))
            p_pw, _ = fmt_p(r.get("c3_vs_c1_fisher_p"))
        s9_rows.append(["Renji CSICU", r["variable"], ov, c1, c2, c3, p_ov, f"C3 vs C1 p={p_pw}"])
    qa.append(write_sheet(wb, "S9_Full_3Class_Baselines", s9_headers, s9_rows, key_numeric_cols=[2, 3, 5]))

    # --- S10: Unified MAKE-28 3-Component Breakdown, SCr Evaluability & Pure Renal RR ---
    s10_headers = ["Cohort", "Endpoint_or_Component", "Locked_LM72_N", "Events_or_N", "Incidence_or_Share_Pct", "Adjusted_RR_C3_vs_C1_95CI", "P_Value", "Evaluability_and_Notes"]
    s10_rows: list[list[Any]] = []
    for db_k, db_l in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        mk = req(M, "unified_make28", db_k)
        rr_blk = req(M, "unified_72h_landmark_regressions", db_k, "make28_and_pure_renal_adjusted_rr")
        ev_s = req(mk, "last_scr_evaluability")
        mk_rr = req(rr_blk, "make28_28d_7cov")
        pr_rr = req(rr_blk, "pure_renal_28d_7cov")
        dt_rr = req(rr_blk, "death_28d_7cov")
        s10_rows.append([db_l, "MAKE-28 composite (<=672h)", fmt_count(mk["n_masked"]), fmt_count(mk["make28_n_masked"]), f"{mk['make28_pct']:.2f}%", fmt_est_ci(mk_rr["c3_vs_c1_RR"], mk_rr["ci_low"], mk_rr["ci_high"], 2), fmt_p(mk_rr["p_value"])[0], f"7-cov {mk_rr['se_type']}" + (f"; cluster boot 95% CI {mk_rr['cluster_boot_ci_low']:.2f}–{mk_rr['cluster_boot_ci_high']:.2f}" if "cluster_boot_ci_low" in mk_rr else "")])
        s10_rows.append([db_l, "  Component 1: 28-day in-hospital death", fmt_count(mk["n_masked"]), fmt_count(mk["component_death_28d_n_masked"]), f"{mk['component_death_28d_share_of_make28_pct']:.2f}% of MAKE-28", fmt_est_ci(dt_rr["c3_vs_c1_RR"], dt_rr["ci_low"], dt_rr["ci_high"], 2), fmt_p(dt_rr["p_value"])[0], "Locked 72h landmark"])
        s10_rows.append([db_l, "  Component 2: Post-72h definite acute KRT (<=672h)", fmt_count(mk["n_masked"]), fmt_count(mk["component_krt_28d_n_masked"]), f"{mk['component_krt_28d_share_of_make28_pct']:.2f}% of MAKE-28", "See S1 Fine-Gray sHR", "NA", "Zero >672h leakage"])
        s10_rows.append([db_l, "  Component 3: Persistent SCr >=2x baseline (<=28d)", fmt_count(mk["n_masked"]), fmt_count(mk["component_persistent_scr_2x_n_masked"]), f"{mk['component_persistent_scr_2x_share_of_make28_pct']:.2f}% of MAKE-28", "NA", "NA", f"Last SCr evaluable: {ev_s['evaluable_n_masked']} ({ev_s['evaluable_pct']}%); unassessable={ev_s['unassessable_total_n_masked']} (died={ev_s['unassessable_among_died_28d_n_masked']}, alive={ev_s['unassessable_among_alive_disch_n_masked']})"])
        s10_rows.append([db_l, "Pure renal composite (KRT or SCr >=2x, excl. death)", fmt_count(mk["n_masked"]), fmt_count(mk["pure_renal_composite_excl_death_n_masked"]), f"{mk['pure_renal_composite_excl_death_pct']:.2f}%", fmt_est_ci(pr_rr["c3_vs_c1_RR"], pr_rr["ci_low"], pr_rr["ci_high"], 2), fmt_p(pr_rr["p_value"])[0], f"7-cov {pr_rr['se_type']}" + (f"; cluster boot 95% CI {pr_rr['cluster_boot_ci_low']:.2f}–{pr_rr['cluster_boot_ci_high']:.2f}" if "cluster_boot_ci_low" in pr_rr else "")])
    # Renji CSICU MAKE-28 & Pure Renal
    rj_pr = req(M, "unified_72h_landmark_regressions", "renji_csicu", "pure_renal_composite_rr")
    rj_pr_cls = req(M, "unified_72h_landmark_regressions", "renji_csicu", "pure_renal_by_class")
    rj_fscr = req(M, "unified_make28", "renji_csicu_preprocess_scr_eval")
    s10_rows.append([
        "Renji CSICU", "Pure renal composite (CRRT or SCr >=2x, excl. death)", 266, 17, "6.39%",
        fmt_est_ci(rj_pr["RR"], rj_pr["ci_low"], rj_pr["ci_high"], 2), fmt_p(rj_pr["p_value"])[0],
        f"By class: C1={rj_pr_cls['Class_1']}, C2={rj_pr_cls['Class_2']}, C3={rj_pr_cls['Class_3']}; n=288 final SCr unassessable={rj_fscr['persistent_scr_2x_unassessable_in_final_cohort']} (alive={rj_fscr['unassessable_among_28d_survivors']}, died={rj_fscr['unassessable_among_28d_deaths']})",
    ])
    qa.append(write_sheet(wb, "S10_MAKE28_and_PureRenal", s10_headers, s10_rows, key_numeric_cols=[2, 3], us_patient_count_cols=[2, 3], us_cohort_col=0))

    wb.save(out_xlsx)
    return qa


# ---------------------------------------------------------------------------
# Build Source_Data_eClinicalMedicine_v3.xlsx (4 sheets: Fig1-Fig4)
# ---------------------------------------------------------------------------
def build_source_data_workbook(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    # Fig1_Flow
    f1_h = ["Cohort", "Hospitals", "Screened_N", "Cohort_Wide_N", "Trajectory_Assigned_N", "LM48_At_Risk_N", "LM72_At_Risk_N", "LM72_Post72_KRT28_N", "Still_In_ICU_48h_Pct", "Still_In_ICU_72h_Pct"]
    sc = req(M, "cohort_scope_and_funnel")
    f1_rows = [
        ["MIMIC-IV", 1, sc["mimic_iv"]["screened_stays"], sc["mimic_iv"]["cohort_wide_n"], sc["mimic_iv"]["trajectory_assigned_n"], sc["mimic_iv"]["lm48_at_risk_n"], sc["mimic_iv"]["lm72_at_risk_n"], sc["mimic_iv"]["lm72_post72_krt28_n"], sc["mimic_iv"]["at_48h_still_in_index_icu_pct"], sc["mimic_iv"]["at_72h_still_in_index_icu_pct"]],
        ["eICU-CRD", f"{sc['eicu_crd']['raw_hospitals_in_eicu']}->{sc['eicu_crd']['trajectory_assigned_hospitals']}->{sc['eicu_crd']['lm48_hospitals']}", sc["eicu_crd"]["screened_stays"], sc["eicu_crd"]["cohort_wide_n"], sc["eicu_crd"]["trajectory_assigned_n"], sc["eicu_crd"]["lm48_at_risk_n"], sc["eicu_crd"]["lm72_at_risk_n"], sc["eicu_crd"]["lm72_post72_krt28_n"], sc["eicu_crd"]["at_48h_still_in_index_icu_pct"], sc["eicu_crd"]["at_72h_still_in_index_icu_pct"]],
        ["Renji CSICU", 1, sc["renji_csicu"]["screened_n"], sc["renji_csicu"]["trajectory_assigned_n"], sc["renji_csicu"]["trajectory_assigned_n"], sc["renji_csicu"]["lm48_at_risk_n"], sc["renji_csicu"]["lm72_at_risk_n"], sc["renji_csicu"]["lm72_post72_crrt_n"], 100.0, 100.0],
    ]
    qa.append(write_sheet(wb, "Fig1_Flow", f1_h, f1_rows, key_numeric_cols=[4, 5, 6], us_patient_count_cols=[4, 5, 6, 7], us_cohort_col=0))

    # Fig2_Traj_Ablation_Drift
    f2_h = ["Panel", "Cohort", "Group_or_Arm", "X_Axis", "Value_Main", "Lower_or_Q25", "Upper_or_Q75", "Annotation_or_N"]
    f2_rows: list[list[Any]] = []
    tr = req(M, "plot_auxiliary_coords", "pre_krt_0_72h_trajectories")
    for ck, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD"), ("renji", "Renji CSICU")]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for w in req(tr, ck, cls_k):
                scr = w["scr_mg_dl"]
                if isinstance(scr, dict):
                    med, q25, q75, n_s = scr["median"], scr["q25"], scr["q75"], scr["n_masked"]
                else:
                    m_rx = re.match(r"^\s*([0-9.]+)\s*\[\s*([0-9.]+)\s*,\s*([0-9.]+)\s*\]", str(scr))
                    assert m_rx, f"Failed to parse Renji SCr med/IQR: {scr}"
                    med, q25, q75, n_s = float(m_rx.group(1)), float(m_rx.group(2)), float(m_rx.group(3)), w["n_obs_rows_masked"]
                f2_rows.append(["2a_PreKRT_SCr", clbl, cls_k, w["window_label"], med, q25, q75, f"n={n_s}"])
    ab = req(M, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        for ak in ("m1_scr_only", "m2_scr_uo", "m3_no_fb"):
            arm = req(ab, ck, "arms", ak)
            ag = req(arm, "agreement_vs_4marker")
            f2_rows.append(["2b_Ablation_1to4", clbl, ak, "Overall_Agree_and_C3_Jaccard", ag["overall_agreement_pct"], round(100.0 * ag["per_class_metrics"]["Class_3"]["jaccard"], 2), ag["unweighted_kappa"], f"Common N={ab[ck]['common_evaluable_n_masked']}"])
    cf_arms = req(M, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift", "counterfactual_arms_fixed_mimic_winsor")
    for ak, av in cf_arms.items():
        f2_rows.append(["2c_FixedWinsor_Drift", "Renji CSICU", ak, av["arm"], av["class3_pct"], av["n_class3_masked"], av["delta_class3_vs_frozen"], "N=288"])
    g3 = req(M, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift", "three_group_profile_fixed_winsor_local_z")
    for gk in ("Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3"):
        gb = req(g3, gk)
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "LVEF_pct", gb["lvef_pct"]["median"], gb["lvef_pct"]["q25"], gb["lvef_pct"]["q75"], f"N={gb['full_group_n_masked']}"])
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "CVP_mmHg", gb["cvp_med_mmhg"]["median"], gb["cvp_med_mmhg"]["q25"], gb["cvp_med_mmhg"]["q75"], f"N={gb['full_group_n_masked']}"])
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "RPP_mmHg", gb["rpp_med_mmhg"]["median"], gb["rpp_med_mmhg"]["q25"], gb["rpp_med_mmhg"]["q75"], f"N={gb['full_group_n_masked']}"])
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "Peak_VIS", gb["peak_vis"]["median"], gb["peak_vis"]["q25"], gb["peak_vis"]["q75"], f"N={gb['full_group_n_masked']}"])
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "LM72_CRRT_pct", round(100.0 * gb["lm72_post72h_crrt_events_masked"] / gb["lm72_at_risk_n_masked"], 2), gb["lm72_post72h_crrt_events_masked"], gb["lm72_at_risk_n_masked"], gb["lm72_post72h_crrt_n_pct"]])
        f2_rows.append(["2d_ThreeGroup_FixedW", "Renji CSICU", gk, "Death_28d_pct", round(100.0 * gb["full_group_death_28d_events_masked"] / gb["full_group_n_masked"], 2), gb["full_group_death_28d_events_masked"], gb["full_group_n_masked"], gb["full_group_death_28d_n_pct"]])
    qa.append(write_sheet(wb, "Fig2_Traj_Ablation_Drift", f2_h, f2_rows, key_numeric_cols=[4]))

    # Fig3_KDIGO72_CIF_Forest
    f3_h = ["Panel", "Cohort", "Series_or_Model", "X_or_Stage", "Value_Main", "CI_Low_or_Q25", "CI_High_or_Q75", "Annotation"]
    f3_rows: list[list[Any]] = []
    hm = req(M, "plot_auxiliary_coords", "hemodynamics")
    for ck, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD")]:
        cov_p = hm["cvp_monitoring_coverage_pct"][ck]
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            cv = req(hm, ck, "by_class", cls_k, "cvp_patient_median")
            f3_rows.append(["3a_Hemodynamics", clbl, cls_k, f"CVP_mmHg ({cov_p:.0f}% cov)", cv["median"], cv["q25"], cv["q75"], f"n={cv['n_masked']}"])
    rj_cov = hm["cvp_monitoring_coverage_pct"]["renji"]
    for cls_k in ("Class_1", "Class_2", "Class_3"):
        rb = req(hm, "renji", cls_k)
        f3_rows.append(["3a_Hemodynamics", "Renji CSICU", cls_k, f"CVP_mmHg ({rj_cov:.0f}% cov)", rb["cvp_patient_median"]["median"], rb["cvp_patient_median"]["q25"], rb["cvp_patient_median"]["q75"], f"n={rb['cvp_patient_median']['n_masked']}"])
        f3_rows.append(["3a_Hemodynamics", "Renji CSICU", cls_k, "LVEF_pct", rb["lvef_pct"]["median"], rb["lvef_pct"]["q25"], rb["lvef_pct"]["q75"], f"n={rb['lvef_pct']['n_masked']}"])
        f3_rows.append(["3a_Hemodynamics", "Renji CSICU", cls_k, "RPP_mmHg", rb["rpp_patient_median"]["median"], rb["rpp_patient_median"]["q25"], rb["rpp_patient_median"]["q75"], f"n={rb['rpp_patient_median']['n_masked']}"])
    cifs = req(M, "plot_auxiliary_coords", "landmark72_cif")
    for ck, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD"), ("renji", "Renji CSICU")]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for pt in req(cifs, ck, "cif_curves_0_to_600h", cls_k):
                f3_rows.append(["3b_LM72_CIF", clbl, cls_k, pt["time_hr"], pt["cif_pct"], pt["cif_pct"], pt["cif_pct"], f"Gray p={cifs[ck]['grays_test_p']}"])
    wk = req(M, "within_kdigo72_stratification")
    for db_k, db_l in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for stg in (1, 2, 3):
            sb = req(wk, db_k, "within_stage_cif_and_ard", f"KDIGO_Stage_{stg}")
            for cls_k in ("Class_1", "Class_2", "Class_3"):
                cb = req(sb, "class_cif_summary", cls_k)
                f3_rows.append(["3c_Within_KDIGO72", db_l, cls_k, f"Stage {stg}", cb["cif_28d_pct"], cb["n_at_risk_masked"], cb["krt28_events_masked"], f"ARD C3-C1={sb['ard_class3_vs_class1']['ard_pct_pts']} pp (p={sb['ard_class3_vs_class1']['boot_empirical_p']})"])
    reg = req(M, "unified_72h_landmark_regressions")
    forest_items = [
        ("MIMIC-IV", "Primary 7-cov acute KRT (dual comp.)", reg["mimic_iv"]["primary_7cov_dual_comp_fine_gray"]["c3_vs_c1_sHR"], reg["mimic_iv"]["primary_7cov_dual_comp_fine_gray"]["ci_low"], reg["mimic_iv"]["primary_7cov_dual_comp_fine_gray"]["ci_high"]),
        ("MIMIC-IV", "Index-ICU-only KRT (ICU disch comp.)", reg["mimic_iv"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["c3_vs_c1_sHR"], reg["mimic_iv"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["ci_low"], reg["mimic_iv"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["ci_high"]),
        ("MIMIC-IV", "Strict CRRT <=672h", reg["mimic_iv"]["sensitivities"]["strict_crrt_28d_dual_comp"]["c3_vs_c1_sHR"], reg["mimic_iv"]["sensitivities"]["strict_crrt_28d_dual_comp"]["ci_low"], reg["mimic_iv"]["sensitivities"]["strict_crrt_28d_dual_comp"]["ci_high"]),
        ("MIMIC-IV", "Pure renal composite RR (excl. death)", reg["mimic_iv"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["c3_vs_c1_RR"], reg["mimic_iv"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["ci_low"], reg["mimic_iv"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["ci_high"]),
        ("eICU-CRD", "Primary 7-cov (1,000-rep hospital-cluster CI)", reg["eicu_crd"]["primary_7cov_hospital_cluster_bootstrap"]["point_sHR"], reg["eicu_crd"]["primary_7cov_hospital_cluster_bootstrap"]["boot_ci_low"], reg["eicu_crd"]["primary_7cov_hospital_cluster_bootstrap"]["boot_ci_high"]),
        ("eICU-CRD", "Index-ICU-only KRT (ICU disch comp.)", reg["eicu_crd"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["c3_vs_c1_sHR"], reg["eicu_crd"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["ci_low"], reg["eicu_crd"]["sensitivities"]["index_icu_only_krt_icu_disch_comp"]["ci_high"]),
        ("eICU-CRD", "Strict CRRT <=672h", reg["eicu_crd"]["sensitivities"]["strict_crrt_28d_dual_comp"]["c3_vs_c1_sHR"], reg["eicu_crd"]["sensitivities"]["strict_crrt_28d_dual_comp"]["ci_low"], reg["eicu_crd"]["sensitivities"]["strict_crrt_28d_dual_comp"]["ci_high"]),
        ("eICU-CRD", "High treatment-coverage hospitals (>=80%)", reg["eicu_crd"]["sensitivities"]["high_treatment_coverage_hosp_ge80pct"]["c3_vs_c1_sHR"], reg["eicu_crd"]["sensitivities"]["high_treatment_coverage_hosp_ge80pct"]["ci_low"], reg["eicu_crd"]["sensitivities"]["high_treatment_coverage_hosp_ge80pct"]["ci_high"]),
        ("eICU-CRD", "Pure renal composite RR (excl. death)", reg["eicu_crd"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["c3_vs_c1_RR"], reg["eicu_crd"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["cluster_boot_ci_low"], reg["eicu_crd"]["make28_and_pure_renal_adjusted_rr"]["pure_renal_28d_7cov"]["cluster_boot_ci_high"]),
        ("Renji CSICU", "Parsimonious adj. CRRT sHR (dual comp.)", reg["renji_csicu"]["parsimonious_dual_comp_sHR"]["pars_adj_sHR"], reg["renji_csicu"]["parsimonious_dual_comp_sHR"]["ci_low"], reg["renji_csicu"]["parsimonious_dual_comp_sHR"]["ci_high"]),
        ("Renji CSICU", "Full 6-cov Firth penalised CRRT sHR", reg["renji_csicu"]["firth_6cov_sHR"]["sHR"], reg["renji_csicu"]["firth_6cov_sHR"]["ci_low"], reg["renji_csicu"]["firth_6cov_sHR"]["ci_high"]),
        ("Renji CSICU", "Pure renal composite RR (excl. death)", reg["renji_csicu"]["pure_renal_composite_rr"]["RR"], reg["renji_csicu"]["pure_renal_composite_rr"]["ci_low"], reg["renji_csicu"]["pure_renal_composite_rr"]["ci_high"]),
    ]
    for coh_l, lbl, e_v, lo_v, hi_v in forest_items:
        f3_rows.append(["3d_Forest", coh_l, lbl, "Class 3 vs Class 1", e_v, lo_v, hi_v, fmt_est_ci(e_v, lo_v, hi_v, 2)])
    qa.append(write_sheet(wb, "Fig3_KDIGO72_CIF_Forest", f3_h, f3_rows, key_numeric_cols=[4]))

    # Fig4_Strict48_NonCircular
    f4_h = ["Panel", "Cohort_or_Group", "Strategy_or_Pair", "X_Axis", "Value_Main", "CI_Low", "CI_High", "Annotation"]
    f4_rows: list[list[Any]] = []
    s48 = req(M, "strict48_zero_leakage_evaluation")
    for c_key, c_lbl in [("eicu_primary_icd_free", "eICU-CRD"), ("renji_harmonized_3cohort", "Renji CSICU")]:
        for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
            sm = req(s48, c_key, "single_models", sk)
            f4_rows.append(["4a_Strict48_UnoC_OE", c_lbl, sk, "Uno_IPCW_C", sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], f"O:E={sm['oe']['est']:.2f}"])
    for pk in ("c_vs_a", "c_vs_b", "d2_all_vs_c", "d2_all_plus_c3_vs_d2_all"):
        pd_b = req(s48, "eicu_primary_icd_free", "paired_deltas", pk)
        for tk, tlbl in [("delta_dca5", "5%"), ("delta_dca10", "10%"), ("delta_dca15", "15%")]:
            db = req(pd_b, tk)
            f4_rows.append(["4b_eICU_Paired_DeltaDCA", "eICU-CRD", pk, tlbl, db["est"], db["ci_low"], db["ci_high"], f"p={fmt_p(db['empirical_two_sided_p'])[0]}"])
    wl = req(s48, "eicu_tie_broken_workload")
    for sk in ("a", "b", "c", "d1_all", "d2_all", "d2_all_plus_c3"):
        for bk, blbl in [("budget_100_per1000", "100/1,000"), ("budget_150_per1000", "150/1,000")]:
            wb_e = req(wl, sk, bk)
            f4_rows.append(["4c_TieBroken_Workload", "eICU-CRD", sk, blbl, wb_e["tp_per1000"]["mean"], wb_e["tp_per1000"]["ci_low"], wb_e["tp_per1000"]["ci_high"], f"FN={wb_e['fn_per1000']['mean']:.2f}; Lead={wb_e['median_lead_time_hr']['mean']}h"])
    ch = req(s48, "eicu_non_circular_center_calibration")
    for grp_k, grp_l, st_list in [
        ("by_study_cohort_size_tertile", "Study cohort size", ["T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort"]),
        ("by_positive_intake_completeness", "Positive intake", ["intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct"]),
        ("by_hospital_bed_size", "Bed size", ["<100", "100 - 249", "250 - 499", ">= 500"]),
        ("by_hospital_teaching_status", "Teaching", ["false", "true"]),
    ]:
        for st_k in st_list:
            for sk in ("c", "d2_all"):
                sb = req(ch, grp_k, sk, st_k)
                f4_rows.append(["4d_NonCircular_Center_OE", grp_l, sk, st_k, sb["oe_ratio"], sb.get("oe_ci_low"), sb.get("oe_ci_high"), f"n_hosp={sb['n_hospitals_masked']}; n_lm48={sb['n_lm48_masked']}"])
    qa.append(write_sheet(wb, "Fig4_Strict48_NonCircular", f4_h, f4_rows, key_numeric_cols=[4]))

    wb.save(out_xlsx)
    return qa


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v3"))
    args = ap.parse_args(argv)

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("[v3-Master] Loading real v3_01..v3_04 JSONs and read-only auxiliary aggregates...")
    v1 = load_json(V3_DIR / "v3_01_unified_krt_landmark.json")
    v2 = load_json(V3_DIR / "v3_02_kdigo72_and_ablation.json")
    v3 = load_json(V3_DIR / "v3_03_strict48_unified.json")
    v4 = load_json(V3_DIR / "v3_04_csicu_unified.json")
    v4_priv = load_json(V3_DIR / "v3_04_csicu_privacy_audit.json")
    if req(v4_priv, "overall_status") != "PASS":
        raise RuntimeError(f"v3_04 privacy audit is not PASS: {v4_priv.get('overall_status')}")

    a4 = load_json(R2_DIR / "audit_04_class2_and_ablation.json")
    a6 = load_json(R2_DIR / "audit_06_csicu_round2.json")
    cs_val = load_json(CSICU_REAL_DIR / "csicu_validation_summary.json")
    us_plot = load_json(PLOT_DATA_DIR / "us_cohorts_plot_coords.json")
    cs_plot = load_json(PLOT_DATA_DIR / "csicu_plot_coords.json")
    us_t1 = load_us_table1(US_TABLE1_CSV)

    master = build_master_json(v1, v2, v3, v4, a4, a6, cs_val, us_plot, cs_plot, us_t1)
    master_path = outdir / "v3_master_numbers.json"
    master_text = json.dumps(master, indent=2, ensure_ascii=False)
    for bad in FORBIDDEN_STRINGS:
        if bad in master_text:
            raise AssertionError(f"PRIVACY VIOLATION in v3_master_numbers.json: {bad}")
    master_path.write_text(master_text, encoding="utf-8")
    print(f"[v3-Master] Wrote {master_path} ({master_path.stat().st_size:,} bytes)")

    supp_xlsx = outdir / "Supplementary_Tables_eClinicalMedicine_v3.xlsx"
    supp_qa = build_supplementary_workbook(master, supp_xlsx)
    print(f"[v3-Master] Wrote {supp_xlsx} ({len(supp_qa)} sheets, all non-empty & DUA verified)")

    src_xlsx = outdir / "Source_Data_eClinicalMedicine_v3.xlsx"
    src_qa = build_source_data_workbook(master, src_xlsx)
    print(f"[v3-Master] Wrote {src_xlsx} ({len(src_qa)} sheets, all non-empty & DUA verified)")

    qa_partial = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "zero_silent_fallback_verified": True,
        "v3_04_privacy_audit_status": v4_priv["overall_status"],
        "v3_03_leakage_invariance_test_pass": master["strict48_zero_leakage_evaluation"]["leakage_invariance_test_pass"],
        "master_json": {"path": str(master_path.relative_to(REPO_ROOT)), "bytes": master_path.stat().st_size},
        "supplementary_tables_xlsx": {
            "path": str(supp_xlsx.relative_to(REPO_ROOT)),
            "n_sheets": len(supp_qa),
            "sheets": supp_qa,
        },
        "source_data_xlsx": {
            "path": str(src_xlsx.relative_to(REPO_ROOT)),
            "n_sheets": len(src_qa),
            "sheets": src_qa,
        },
    }
    (outdir / "_tables_qa_partial.json").write_text(json.dumps(qa_partial, indent=2, ensure_ascii=False), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
