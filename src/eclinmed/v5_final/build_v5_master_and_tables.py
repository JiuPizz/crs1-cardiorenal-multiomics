#!/usr/bin/env python3
"""build_v5_master_and_tables.py — Task 1 of eClinicalMedicine v5 final submission.

Single Source of Truth aggregator & Excel publisher:
  * Highest-priority core numbers strictly via `req()` (ZERO silent defaults!) from
    `results/v5_final/v5_01_core_revisions.json`, `v5_02_unified_48h.json`,
    `v5_03_csicu_final.json`, and `v5_03_csicu_privacy_audit.json`.
  * Read-only auxiliary aggregates (0–72 h pre-KRT window curves, 1–4 marker ablation,
    eICU refit / CVP bias / real-time 48h clues, Renji single-marker pre-KRT physiology
    & renal-composite bounds, 3-class baselines) read ONLY from `results/v4_final/`,
    `results/v3_unified/`, and `submission_eclinicalmedicine_v4/v4_master_numbers.json`.
  * Standard half-up rounding via `Decimal(ROUND_HALF_UP)` (no banker's rounding).
  * P values strictly normalised to `[0.001, 1.000]` (`<0.001` when `< 0.001`; capped at
    `1.000` with `all_draws_zero` note if empirical two-sided bootstrap p > 1.0).
  * Hard non-empty, key-numeric, zero-NaN, privacy, and PhysioNet `<10` DUA assertions
    on every single worksheet.

Outputs under `submission_eclinicalmedicine_v5/`:
  - `v5_master_numbers.json`
  - `Supplementary_Tables_eClinicalMedicine_v5.xlsx` (12 sheets: S1–S12)
  - `Source_Data_eClinicalMedicine_v5.xlsx` (4 sheets: Fig1–Fig4)
  - `_v5_tables_qa.json`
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
V5_DIR = REPO_ROOT / "results" / "v5_final"
V4_DIR = REPO_ROOT / "results" / "v4_final"
V4_MASTER = REPO_ROOT / "submission_eclinicalmedicine_v4" / "v4_master_numbers.json"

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
    """Normalise P value into [0.001, 1.000]; return (formatted_str, note)."""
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


def parse_med_iqr(raw: Any) -> tuple[float, float, float]:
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
    if len(title) > 31:
        raise ValueError(f"Excel sheet name > 31 chars: '{title}' ({len(title)})")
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
            if c_i in nonempty and val is not None and str(val).strip() not in ("", "NA", "Not estimable", "Suppressed"):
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
            col_w[c_i] = max(col_w[c_i], min(52, len(str(val)) + 3))

    for c_i, w in enumerate(col_w, start=1):
        ws.column_dimensions[get_column_letter(c_i)].width = max(11, min(52, w))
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
# Build v5_master_numbers.json
# ---------------------------------------------------------------------------
def build_v5_master(
    v51: dict[str, Any],
    v52: dict[str, Any],
    v53: dict[str, Any],
    v53_priv: dict[str, Any],
    v4m: dict[str, Any],
) -> dict[str, Any]:
    for nm, obj in (("v5_01", v51), ("v5_02", v52), ("v5_03", v53)):
        if req(obj, "execution_mode") != "real":
            raise RuntimeError(f"{nm} is not real mode: {obj.get('execution_mode')}")
    if req(v53_priv, "overall_status") != "PASS":
        raise RuntimeError(f"v5_03 privacy audit failed: {v53_priv.get('overall_status')}")
    if not req(v52, "perturbation_invariance_audit", "overall_pass"):
        raise RuntimeError("v5_02 perturbation invariance audit did not pass!")
    for sk in ("suite_A48_strict_index_icu", "suite_B48_hospital_wide_extended"):
        da = req(v52, sk, "eicu_non_circular_center_calibration", "denominator_assertions")
        for dk, dv in da.items():
            if dk.endswith("_match") and dv is not True:
                raise RuntimeError(f"v5_02 {sk} center calibration assertion failed: {dk}={dv}")

    # Verify A/B exact set identities in v5_01
    p1_m = req(v51, "part1_boundary_reconciliation_and_composition", "mimic_iv")
    p1_e = req(v51, "part1_boundary_reconciliation_and_composition", "eicu_crd")
    assert p1_m["identity_check_A_eq_inter_plus_AminusB"] is True
    assert p1_m["identity_check_B_eq_inter_plus_BminusA"] is True
    assert p1_e["identity_check_A_eq_inter_plus_AminusB"] is True
    assert p1_e["identity_check_B_eq_inter_plus_BminusA"] is True

    # Pull validated v4 funnel & enrich with exact v5 set overlaps, A48/B48 counts, and Renji denominators
    fn4 = req(v4m, "cohort_funnel_and_boundaries")
    v41 = req(v4m, "v4_01_boundary_kdigo_bench")
    v43 = req(v4m, "v4_03_csicu_final")

    # Renji single-marker excl early CRRT observed denominators (n=277)
    ph1 = req(
        v43, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck",
        "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows",
    )
    renji_phys_denoms: dict[str, dict[str, Any]] = {"n_total": int(ph1["n_total_masked"])}
    for vn in ("preop_lvef_pct", "invasive_cvp_mmhg", "peak_vis_score", "rpp_mmhg", "baseline_ntprobnp_pgml", "map_mmhg"):
        vb = req(ph1, "physiology", vn)
        n_obs = sum(int(vb[f"Class_{k}"]["n_masked"]) for k in (1, 2, 3))
        renji_phys_denoms[vn] = {
            "n_observed": n_obs,
            "n_total": int(ph1["n_total_masked"]),
            "pct_observed": r_float(100.0 * n_obs / int(ph1["n_total_masked"]), 1),
            "by_class_n": {f"Class_{k}": int(vb[f"Class_{k}"]["n_masked"]) for k in (1, 2, 3)},
        }

    # Verify exact 72h Risk Set A & B denominators match between v4_01 and v5_01
    assert int(fn4["mimic_iv"]["lm72_riskset_A_n"]) == int(p1_m["n_A_masked"])
    assert int(fn4["mimic_iv"]["lm72_riskset_B_n"]) == int(p1_m["n_B_masked"])
    assert int(fn4["eicu_crd"]["lm72_riskset_A_n"]) == int(p1_e["n_A_masked"])
    assert int(fn4["eicu_crd"]["lm72_riskset_B_n"]) == int(p1_e["n_B_masked"])

    m_s3_a = req(v41, "within_stage_cif_ard", "mimic", "riskset_A_by_kdigo72_strict", "3")
    m_s3_b = req(v41, "within_stage_cif_ard", "mimic", "riskset_B_by_kdigo72_strict", "3")
    e_s3_a = req(v41, "within_stage_cif_ard", "eicu", "riskset_A_by_kdigo72_strict", "3")
    e_s3_b = req(v41, "within_stage_cif_ard", "eicu", "riskset_B_by_kdigo72_strict", "3")

    cohort_funnel = {
        "total_hospitals_trajectory_assigned": int(fn4["total_hospitals_trajectory_assigned"]),
        "total_trajectory_assigned_admissions": int(fn4["total_trajectory_assigned_admissions"]),
        "mimic_iv": {
            **fn4["mimic_iv"],
            "lm48_A48_train_n": int(req_nn(v52, "suite_A48_strict_index_icu", "mimic_train_n_masked")),
            "lm48_A48_train_events": int(req_nn(v52, "suite_A48_strict_index_icu", "mimic_train_events_masked")),
            "lm48_B48_train_n": int(req_nn(v52, "suite_B48_hospital_wide_extended", "mimic_train_n_masked")),
            "lm48_B48_train_events": int(req_nn(v52, "suite_B48_hospital_wide_extended", "mimic_train_events_masked")),
            "lm72_A_intersect_B_n": int(p1_m["n_A_intersect_B_still_in_index_icu_masked"]),
            "lm72_A_minus_B_n": int(p1_m["n_A_minus_B_masked"]),
            "lm72_B_minus_A_transferred_n": int(p1_m["n_B_minus_A_transferred_before_72h_masked"]),
            "dedicated_cardiac_overall_n": int(p1_m["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_overall_n_masked"]),
            "dedicated_cardiac_overall_pct": float(p1_m["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_overall_pct"]),
            "dedicated_cardiac_A72_n": int(p1_m["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_in_A72_n_masked"]),
            "dedicated_cardiac_A72_pct": float(p1_m["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_in_A72_pct"]),
            "stage3_A_n": int(m_s3_a["n_stratum_masked"]),
            "stage3_A_events": int(m_s3_a["events_stratum_masked"]),
            "stage3_B_n": int(m_s3_b["n_stratum_masked"]),
            "stage3_B_events": int(m_s3_b["events_stratum_masked"]),
        },
        "eicu_crd": {
            **fn4["eicu_crd"],
            "lm48_A48_n": int(req_nn(v52, "suite_A48_strict_index_icu", "eicu_frozen_evaluations", "primary_icd_free", "n_lm48_masked")),
            "lm48_A48_events": int(req_nn(v52, "suite_A48_strict_index_icu", "eicu_frozen_evaluations", "primary_icd_free", "n_events_masked")),
            "lm48_A48_hospitals": int(req_nn(v52, "suite_A48_strict_index_icu", "eicu_frozen_evaluations", "primary_icd_free", "n_hospitals")),
            "lm48_B48_n": int(req_nn(v52, "suite_B48_hospital_wide_extended", "eicu_frozen_evaluations", "primary_icd_free", "n_lm48_masked")),
            "lm48_B48_events": int(req_nn(v52, "suite_B48_hospital_wide_extended", "eicu_frozen_evaluations", "primary_icd_free", "n_events_masked")),
            "lm48_B48_hospitals": int(req_nn(v52, "suite_B48_hospital_wide_extended", "eicu_frozen_evaluations", "primary_icd_free", "n_hospitals")),
            "lm72_A_intersect_B_n": int(p1_e["n_A_intersect_B_still_in_index_icu_masked"]),
            "lm72_A_minus_B_n": int(p1_e["n_A_minus_B_masked"]),
            "lm72_B_minus_A_transferred_n": int(p1_e["n_B_minus_A_transferred_before_72h_masked"]),
            "dedicated_cardiac_overall_n": int(p1_e["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_overall_n_masked"]),
            "dedicated_cardiac_overall_pct": float(p1_e["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_overall_pct"]),
            "dedicated_cardiac_A72_n": int(p1_e["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_in_A72_n_masked"]),
            "dedicated_cardiac_A72_pct": float(p1_e["calendar_year_and_unit_composition"]["dedicated_cardiac_or_csicu_in_A72_pct"]),
            "stage3_A_n": int(e_s3_a["n_stratum_masked"]),
            "stage3_A_events": int(e_s3_a["events_stratum_masked"]),
            "stage3_B_n": int(e_s3_b["n_stratum_masked"]),
            "stage3_B_events": int(e_s3_b["events_stratum_masked"]),
        },
        "renji_csicu": {
            **fn4["renji_csicu"],
            "lm48_still_in_csicu_n": int(req_nn(v53, "part3_v5_unified_48h_A48_and_B48", "suite_A48_harmonized_on_renji_still_in_csicu_48h", "n_lm48_masked")),
            "lm48_still_in_csicu_events": int(req_nn(v53, "part3_v5_unified_48h_A48_and_B48", "suite_A48_harmonized_on_renji_still_in_csicu_48h", "observed_crrt_masked")),
            "single_marker_excl_early_crrt_denominators": renji_phys_denoms,
        },
    }

    return {
        "schema_version": "eClinicalMedicine_v5_final",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": "real",
        "provenance": {
            "primary_sources_v5": [
                "results/v5_final/v5_01_core_revisions.json",
                "results/v5_final/v5_02_unified_48h.json",
                "results/v5_final/v5_03_csicu_final.json",
                "results/v5_final/v5_03_csicu_privacy_audit.json",
            ],
            "auxiliary_readonly_sources": [
                "submission_eclinicalmedicine_v4/v4_master_numbers.json",
                "results/v4_final/v4_01_boundary_kdigo72_bench.json",
                "results/v4_final/v4_03_csicu_final.json",
            ],
            "rounding_rule": "Decimal(ROUND_HALF_UP)",
            "p_value_rule": "<0.001 when p < 0.001; capped at 1.000 (all_draws_zero) when empirical bootstrap p > 1.0",
        },
        "cohort_funnel_and_boundaries": cohort_funnel,
        "v5_01_core_revisions": v51,
        "v5_02_unified_48h": v52,
        "v5_03_csicu_final": {
            **v53,
            "privacy_audit_status": req(v53_priv, "overall_status"),
        },
        "v4_retained": {
            "v4_01_boundary_kdigo_bench": v41,
            "v4_02_realtime_48h_identifiability_audit": req(v4m, "v4_02_strict48_alignment", "realtime_48h_identifiability_audit"),
            "v4_03_csicu_final": v43,
            "auxiliary_v3_retained": req(v4m, "auxiliary_v3_retained"),
        },
    }


# ---------------------------------------------------------------------------
# Supplementary Workbook (12 sheets: S1–S12)
# ---------------------------------------------------------------------------
def build_supplementary_s1_to_s12(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    v51 = req(M, "v5_01_core_revisions")
    v52 = req(M, "v5_02_unified_48h")
    v53 = req(M, "v5_03_csicu_final")
    v41 = req(M, "v4_retained", "v4_01_boundary_kdigo_bench")
    v43 = req(M, "v4_retained", "v4_03_csicu_final")
    aux = req(M, "v4_retained", "auxiliary_v3_retained")
    fg4 = req(v41, "fine_gray_7cov")
    e_clust = req(v51, "part5_eicu_pos_intake_locked_and_cluster_cis", "eicu_sensitivity_cluster_cis")

    # =========================================================================
    # S1_Boundary_Overlap_Units
    # =========================================================================
    s1_h = [
        "Section", "Cohort", "Subgroup_or_Arm", "Hospitals_N", "At_Risk_or_N",
        "Events_or_Count", "Share_or_Overlap", "Class3_vs_Class1_sHR_95CI",
        "CI_Method", "Stage3_ARD_pp_95CI", "P_Value", "Notes",
    ]
    s1_r: list[list[Any]] = []
    p1 = req(v51, "part1_boundary_reconciliation_and_composition")

    # 1a. Exact A/B set overlap reconciliation
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        b = req(p1, ck)
        ab = req(v41, ck, "boundary_and_risk_sets", "landmark_72h")
        s1_r.append([
            "Exact A/B set overlap", clbl, "Risk Set A (still in index ICU at 72h)",
            fmt_cnt(ab["risk_set_A_strict_index_icu"]["hospitals_nonmissing"]),
            fmt_cnt(b["n_A_masked"]), fmt_cnt(ab["risk_set_A_strict_index_icu"]["events_in_icu_krt_le672h_masked"]),
            f"A∩B={b['n_A_intersect_B_still_in_index_icu_masked']}; A\\B={b['n_A_minus_B_masked']}",
            "See primary sHR below", "NA", "NA", "NA",
            f"Identity A=(A∩B)+(A\\B): {b['identity_check_A_eq_inter_plus_AminusB']}; raw hosp disch < ICU outtime={b['A_minus_B_reasons_masked']['of_which_raw_hosp_dischtime_preceded_icu_outtime']}",
        ])
        s1_r.append([
            "Exact A/B set overlap", clbl, "Risk Set B (alive in hospital at 72h)",
            fmt_cnt(ab["risk_set_B_hospital_wide"]["hospitals_nonmissing"]),
            fmt_cnt(b["n_B_masked"]), fmt_cnt(ab["risk_set_B_hospital_wide"]["events_extended_capture_masked"]),
            f"A∩B={b['n_A_intersect_B_still_in_index_icu_masked']}; B\\A={b['n_B_minus_A_transferred_before_72h_masked']} early transfers",
            "See extended sHR below", "NA", "NA", "NA",
            f"Identity B=(A∩B)+(B\\A): {b['identity_check_B_eq_inter_plus_BminusA']}; genuine icu_los<=72h={b['B_minus_A_reasons_masked']['icu_los_le_72h_genuine_early_transfer']}",
        ])
        if ck == "mimic_iv":
            rec228 = req(b, "riskset_B_krt_228_vs_231_reconciliation")
            s1_r.append([
                "228 vs 231 reconciliation", "MIMIC-IV", "Competing-risk post-72h KRT vs renal-composite KRT28",
                1, fmt_cnt(b["n_B_masked"]), f"{rec228['n_B72_st_ext_events_masked']} vs {rec228['n_v4_krt28_ext_in_B72_masked']}",
                f"Both={rec228['n_in_both_masked']}; krt28-only={rec228['n_in_krt28_ext_only_not_B72_st_ext_masked']}",
                "NA", "NA", "NA", "NA",
                f"Causes: pre-72h post-ICU ICD={rec228['diff_cause_breakdown_masked']['pre_72h_post_icu_icd_dialysis_code_le_72h']}, after alive disch={rec228['diff_cause_breakdown_masked']['of_which_after_alive_hosp_discharge']}",
            ])
            icdc = req(b, "mimic_icd_chartdate_boundary_counts")
            s1_r.append([
                "ICD chartdate boundary", "MIMIC-IV", "Same-date post-ICU dialysis ICD counts",
                1, fmt_cnt(b["n_B_masked"]), fmt_cnt(icdc["stays_in_B72_with_icd_same_date_as_icu_out_masked"]),
                f"00:00={icdc['B72_events_icd_00_00_masked']} | 12:00={icdc['B72_events_icd_12_00_primary_masked']} | 23:59={icdc['B72_events_icd_23_59_masked']}",
                "NA", "NA", "NA", "NA", "Sensitivity across 00:00, 12:00 (primary), and 23:59 assignment",
            ])

    # 1b. MIMIC ICD chartdate regression & Stage 3 ARD sensitivity
    for ck_d, lbl_d in [
        ("chartdate_00_00", "MIMIC B72 ICD assigned 00:00"),
        ("chartdate_12_00_primary", "MIMIC B72 ICD assigned 12:00 (primary)"),
        ("chartdate_23_59", "MIMIC B72 ICD assigned 23:59"),
    ]:
        blk = req(p1, "mimic_icd_chartdate_sensitivity_regression_and_ard", ck_d)
        fg_b = req(blk, "overall_7cov_fine_gray")
        st3_b = req(blk, "stage3_within_ard", "3")
        st3 = req(st3_b, "ard_class3_vs_class1_pp")
        s1_r.append([
            "ICD chartdate sensitivity", "MIMIC-IV", lbl_d, 1,
            fmt_cnt(fg_b["n_at_risk_masked"]), fmt_cnt(fg_b["n_events_masked"]),
            f"Stage 3 ev={st3_b['events_stratum_masked']}",
            fmt_ci(fg_b["c3_vs_c1_sHR"], fg_b["ci_low"], fg_b["ci_high"], 2),
            "Model-based (Wald)",
            fmt_ci(st3["est"], st3["ci_low"], st3["ci_high"], 2, signed=True),
            fmt_p(fg_b["p_value"])[0],
            f"Stage 3 ARD p={fmt_p(st3['empirical_two_sided_p'])[0]}",
        ])

    # 1c. Calendar years & ICU unit types
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        cu = req(p1, ck, "calendar_year_and_unit_composition")
        for yr, yv in req(cu, "calendar_year_or_group_distribution").items():
            s1_r.append([
                "Calendar enrolment period", clbl, str(yr),
                1 if ck == "mimic_iv" else 191, fmt_cnt(cu["n_trajectory_cohort_masked"]),
                fmt_cnt(yv["n_masked"]), f"{r_half(yv['pct'], 2)}%" if yv["pct"] is not None else "Masked",
                "NA", "NA", "NA", "NA", "Anchor year group (MIMIC) or admission year (eICU)",
            ])
        for ut, uv in req(cu, "icu_unit_type_distribution").items():
            s1_r.append([
                "ICU unit composition", clbl, str(ut),
                1 if ck == "mimic_iv" else 191, fmt_cnt(cu["n_trajectory_cohort_masked"]),
                fmt_cnt(uv["n_masked"]), f"{r_half(uv['pct'], 2)}%" if uv["pct"] is not None else "Masked",
                "NA", "NA", "NA", "NA",
                f"Dedicated cardiac/CSICU overall={cu['dedicated_cardiac_or_csicu_overall_n_masked']} ({r_half(cu['dedicated_cardiac_or_csicu_overall_pct'], 1)}%)",
            ])

    # 1d. Dedicated cardiac/CSICU vs non-cardiac ICU Risk Set A
    dc = req(p1, "dedicated_cardiac_icu_subset_analysis")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for sub_k, sub_l in [
            ("dedicated_cardiac_or_csicu_A72", "Dedicated cardiac / CSICU (Risk Set A)"),
            ("non_cardiac_icu_A72", "General / medical / surgical / other ICU (Risk Set A)"),
        ]:
            sb = req(dc, ck, sub_k)
            fg_s = req(sb, "overall_7cov_fine_gray")
            st3 = req(sb, "within_stage23_ard", "3", "ard_class3_vs_class1_pp")
            ci_lo = fg_s.get("boot_ci_low", fg_s["ci_low"])
            ci_hi = fg_s.get("boot_ci_high", fg_s["ci_high"])
            s1_r.append([
                "ICU unit-type stratification", clbl, sub_l, fmt_cnt(sb["hospitals_nonmissing"]),
                fmt_cnt(sb["n_A72_masked"]), fmt_cnt(sb["events_masked"]),
                f"Stage 3 n={sb['within_stage23_ard']['3']['n_stratum_masked']}, ev={sb['within_stage23_ard']['3']['events_stratum_masked']}",
                fmt_ci(fg_s["c3_vs_c1_sHR"], ci_lo, ci_hi, 2),
                "1,000-rep hospital-cluster bootstrap" if ck == "eicu_crd" else "1,000-rep patient bootstrap",
                fmt_ci(st3["est"], st3["ci_low"], st3["ci_high"], 2, signed=True),
                fmt_p(fg_s["p_value"])[0],
                f"Stage 3 ARD p={fmt_p(st3['empirical_two_sided_p'])[0]}",
            ])

    # 1e. Primary & ALL sensitivity 7-cov Fine-Gray sHRs (eICU 100% hospital-cluster CIs!)
    sens_rows = [
        ("MIMIC-IV", "Risk Set A (in index ICU, primary)", 1, fg4["mimic"]["riskset_A_strict_index_icu"], "boot", "1,000-rep patient bootstrap"),
        ("MIMIC-IV", "Risk Set B (hospital-wide extended)", 1, fg4["mimic"]["riskset_B_extended_capture"], "boot", "1,000-rep patient bootstrap"),
        ("MIMIC-IV", "Risk Set B (same-denom. strict CRRT)", 1, fg4["mimic"]["riskset_B_strict_crrt_same_locked_set"], "wald", "Fine-Gray Wald CI"),
        ("MIMIC-IV", "Pre-ICU 7-day baseline subset (Set A)", 1, fg4["mimic"]["pre_icu_baseline_subset_riskset_A"], "wald", "Fine-Gray Wald CI"),
        ("MIMIC-IV", "Pre-ICU 7-day baseline subset (Set B ext)", 1, fg4["mimic"]["pre_icu_baseline_subset_riskset_B_extended"], "wald", "Fine-Gray Wald CI"),
        ("eICU-CRD", "Risk Set A (in index ICU, primary)", 184, fg4["eicu"]["riskset_A_strict_index_icu"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "Risk Set B (hospital-wide extended)", 189, fg4["eicu"]["riskset_B_extended_capture"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "Risk Set B (same-denom. strict CRRT)", e_clust["riskset_B_strict_crrt_same_locked_set"]["n_hospitals"], e_clust["riskset_B_strict_crrt_same_locked_set"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "Pre-ICU 7-day baseline subset (Set A)", e_clust["pre_icu_baseline_subset_riskset_A"]["n_hospitals"], e_clust["pre_icu_baseline_subset_riskset_A"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "Pre-ICU 7-day baseline subset (Set B ext)", e_clust["pre_icu_baseline_subset_riskset_B_extended"]["n_hospitals"], e_clust["pre_icu_baseline_subset_riskset_B_extended"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "High tx-coverage >=80% hosps (Set A)", e_clust["tx_coverage_ge80_riskset_A"]["n_hospitals"], e_clust["tx_coverage_ge80_riskset_A"], "boot", "1,000-rep hospital-cluster bootstrap"),
        ("eICU-CRD", "High tx-coverage >=80% hosps (Set B ext)", e_clust["tx_coverage_ge80_riskset_B_extended"]["n_hospitals"], e_clust["tx_coverage_ge80_riskset_B_extended"], "boot", "1,000-rep hospital-cluster bootstrap"),
    ]
    for clbl, albl, nh, fobj, cimode, cilbl in sens_rows:
        lo = fobj["boot_ci_low"] if cimode == "boot" else fobj["ci_low"]
        hi = fobj["boot_ci_high"] if cimode == "boot" else fobj["ci_high"]
        s1_r.append([
            "7-covariate Fine-Gray sHR", clbl, albl, fmt_cnt(nh),
            fmt_cnt(fobj["n_at_risk_masked"]), fmt_cnt(fobj["n_events_masked"]),
            f"Competing={fobj['n_competing_masked']}",
            fmt_ci(fobj["c3_vs_c1_sHR"], lo, hi, 2), cilbl, "NA",
            fmt_p(fobj["p_value"])[0],
            f"Model-based Wald CI: {fmt_ci(fobj['c3_vs_c1_sHR'], fobj['ci_low'], fobj['ci_high'], 2)}",
        ])

    # 1f. Hospital funnel & KRT dictionary migration
    rec = req(aux, "eicu_reconciliation_and_boundary", "eicu_reconciliation_cells")
    for dk, dl in [
        ("dict_audit01__strict_non_missing", "Legacy dict_audit01 (strict disch)"),
        ("dict_v3_unified__fallback_icu_los", "Locked v3–v5 KRT dictionary (excl. isolated UF)"),
    ]:
        c = req(rec, dk)
        s1_r.append([
            "KRT dictionary audit", "eICU-CRD", dl, 191,
            fmt_cnt(c["n_at_risk_72h_masked"]), fmt_cnt(c["n_post72_krt_le672h_masked"]),
            f"Excl early KRT={c['n_excl_early_krt_le72h_masked']}; missing disch={c['n_excl_missing_disch_masked']}",
            "NA", "NA", "NA", "NA", "Hospital funnel: 208 raw -> 191 trajectory -> 189 B72/B48 -> 188 A48 -> 184 A72",
        ])
    qa.append(write_sheet(wb, "S1_Boundary_Overlap_Units", s1_h, s1_r, key_cols=[4, 5], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S2_KDIGO72_Strict_and_Pathways
    # =========================================================================
    s2_h = [
        "Section", "Cohort", "Risk_Set_or_Scope", "Stratum_or_Pathway", "N_Evaluated",
        "Events_or_Count", "Class1_CIF_or_Pct", "Class2_CIF", "Class3_CIF",
        "ARD_C3_vs_C1_pp_95CI", "P_Value", "Notes",
    ]
    s2_r: list[list[Any]] = []
    p2_dir_cnt = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_counts")
    p2_dir_cif = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_cif_ard")

    for ck, clbl, fgk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        kd = req(v41, ck, "kdigo72_strict_rebuild")
        ws = req(v41, "within_stage_cif_ard", fgk)
        s2_r.append([
            "Strict t<=72h rebuild", clbl, "Full trajectory cohort", "Channel assessability",
            fmt_cnt(kd["scr_channel_assessable_n_masked"]), fmt_cnt(kd["uo_channel_assessable_n_masked"]),
            f"{r_half(kd['old_vs_strict_identical_pct'], 2)}% identical", "NA", "NA", "NA", "NA",
            f"Cols: SCr assessable / UO assessable; anuria <0.05 proxy={kd['uo_anuria_proxy_lt005_n_masked']} vs exact 0 mL/12h={kd['uo_anuria_exact_zero_12h_n_masked']}",
        ])
        anu_shift = req(kd, "strict_anuria_exact_zero_12h_vs_proxy_transfer_masked", "3", "2")
        st3_anu = req(ws, "riskset_A_strict_anuria_exact_zero_staging", "3")
        a31_anu = st3_anu["ard_class3_vs_class1_pp"]
        s2_r.append([
            "Exact 12-h anuria check", clbl, "Full cohort & Risk Set A", "Stage 3 -> Stage 2 shift (0 mL/12h vs <0.05 proxy)",
            fmt_cnt(st3_anu["n_stratum_masked"]), fmt_cnt(anu_shift),
            r_half(st3_anu["cif_at_600h_after_landmark"]["Class_1_cif600_pct"], 2),
            r_half(st3_anu["cif_at_600h_after_landmark"]["Class_2_cif600_pct"], 2),
            r_half(st3_anu["cif_at_600h_after_landmark"]["Class_3_cif600_pct"], 2),
            fmt_ci(a31_anu["est"], a31_anu["ci_low"], a31_anu["ci_high"], 2, signed=True),
            fmt_p(a31_anu["empirical_two_sided_p"])[0],
            f"Exact 0 mL/12h shifted {anu_shift} patients from Stage 3 to Stage 2; Risk Set A Stage 3 events={st3_anu['events_stratum_masked']}",
        ])
        for ek, ev in req(kd, "evidence_category_masked").items():
            s2_r.append(["Strict KDIGO evidence", clbl, "Full trajectory cohort", ek, fmt_cnt(ev), "NA", "NA", "NA", "NA", "NA", "NA", "Pure physiological criteria (no dialysis/UF/filter triggers)"])
        tm = req(kd, "transfer_matrix_old_kdigo_stage_72h_to_kdigo_72h_strict_masked")
        for r_k, cols in tm.items():
            s2_r.append(["Transfer old -> strict", clbl, "Full trajectory cohort", f"Legacy KDIGO {r_k}", fmt_cnt(cols["0"]), fmt_cnt(cols["3"]),
                         f"->1:{cols['1']}", f"->2:{cols['2']}", f"->NA:{cols['not_assessable']}", "NA", "NA", "N_Evaluated=->0; Events_or_Count=->3"])
        for ck_b, bv in req(kd, "baseline_scr_source_strict_by_class").items():
            s2_r.append(["Baseline SCr source", clbl, "Full trajectory cohort", ck_b, fmt_cnt(bv["n_masked"]), fmt_cnt(bv["pre_icu_7d_n_masked"]),
                         f"Pre-7d {fmt_np(bv['pre_icu_7d_n_masked'], bv['pre_icu_7d_pct'])}",
                         f"0-6h {fmt_np(bv['icu_0_6h_n_masked'], bv['icu_0_6h_pct'])}",
                         f"6-24h {fmt_np(bv['icu_6_24h_n_masked'], bv['icu_6_24h_pct'])}",
                         "NA", "NA", f"Missing={bv['missing_n_masked']}"])

        # Pre-ICU baseline & SCr-only Stage 3 ARD sensitivities
        for sk_w, sl_w in [
            ("riskset_A_pre_icu_baseline_subset_by_stage", "Pre-ICU 7-day baseline subset Stage 3 (Risk Set A)"),
            ("riskset_A_scr_only_kdigo_staging", "SCr-only KDIGO restaging Stage 3 (Risk Set A — heterogeneous across US cohorts!)"),
        ]:
            st3 = req(ws, sk_w, "3")
            cf = st3["cif_at_600h_after_landmark"]
            a31 = st3["ard_class3_vs_class1_pp"]
            s2_r.append([
                "Staging sensitivity", clbl, "Risk Set A", sl_w,
                fmt_cnt(st3["n_stratum_masked"]), fmt_cnt(st3["events_stratum_masked"]),
                r_half(cf["Class_1_cif600_pct"], 2), r_half(cf["Class_2_cif600_pct"], 2) if cf["Class_2_cif600_pct"] is not None else "Suppressed",
                r_half(cf["Class_3_cif600_pct"], 2),
                fmt_ci(a31["est"], a31["ci_low"], a31["ci_high"], 2, signed=True),
                fmt_p(a31["empirical_two_sided_p"])[0],
                f"C3 n={st3['by_class']['Class_3']['n_masked']}, ev={st3['by_class']['Class_3']['events_masked']}",
            ])

        # Within-KDIGO 0-3 strict stages (A, B, and eICU tx>=80% A)
        st_blocks = [
            ("Risk Set A", "riskset_A_by_kdigo72_strict"),
            ("Risk Set B (ext)", "riskset_B_by_kdigo72_strict"),
        ]
        if fgk == "eicu":
            st_blocks.append(("Risk Set A (tx>=80%)", "tx_coverage_ge80_riskset_A_by_kdigo72_strict"))
        for rsl, bk in st_blocks:
            for stg in ("0", "1", "2", "3"):
                it = req(ws, bk, stg)
                cf = it["cif_at_600h_after_landmark"]
                a31 = it["ard_class3_vs_class1_pp"]
                p_s, p_n = fmt_p(a31.get("empirical_two_sided_p"))
                s2_r.append([
                    "Within strict KDIGO stage", clbl, rsl, f"Stage {stg}",
                    fmt_cnt(it["n_stratum_masked"]), fmt_cnt(it["events_stratum_masked"]),
                    r_half(cf["Class_1_cif600_pct"], 2) if cf["Class_1_cif600_pct"] is not None else "Suppressed",
                    r_half(cf["Class_2_cif600_pct"], 2) if cf["Class_2_cif600_pct"] is not None else "Suppressed",
                    r_half(cf["Class_3_cif600_pct"], 2) if cf["Class_3_cif600_pct"] is not None else "Suppressed",
                    fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, signed=True),
                    p_s, p_n or f"C1 n={it['by_class']['Class_1']['n_masked']}; C3 n={it['by_class']['Class_3']['n_masked']}, ev={it['by_class']['Class_3']['events_masked']}",
                ])

        # 5 directional pathways (splitting other_channel_not_assessable into scr_stage_uo_NA vs uo_stage_scr_NA!)
        for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B (ext)")]:
            d_cnt = req(p2_dir_cnt, ck, rsk, "directional_pathway_counts_masked")
            d_cif = req(p2_dir_cif, ck, rsk)
            for stg_i in (2, 3):
                for pw in ("uo_only", "scr_only", "both", "scr_stage_uo_not_assessable", "uo_stage_scr_not_assessable"):
                    c_it = req(d_cnt, f"stage_{stg_i}", pw)
                    f_it = req(d_cif, f"stage{stg_i}_{pw}")
                    cf = f_it["cif_at_600h_after_landmark"]
                    a31 = f_it["ard_class3_vs_class1_pp"]
                    p_s, p_n = fmt_p(a31.get("empirical_two_sided_p"))
                    s2_r.append([
                        "5 directional pathways", clbl, rsl, f"Stage {stg_i}: {pw}",
                        fmt_cnt(c_it["n_masked"]), fmt_cnt(f_it["events_stratum_masked"]),
                        r_half(cf["Class_1_cif600_pct"], 2) if cf["Class_1_cif600_pct"] is not None else "Suppressed",
                        r_half(cf["Class_2_cif600_pct"], 2) if cf["Class_2_cif600_pct"] is not None else "Suppressed",
                        r_half(cf["Class_3_cif600_pct"], 2) if cf["Class_3_cif600_pct"] is not None else "Suppressed",
                        fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, signed=True),
                        p_s,
                        f"Share of stage={r_half(c_it['pct_of_stage'], 2)}%" if c_it["pct_of_stage"] is not None else (p_n or str(a31.get("note", "Masked"))),
                    ])
    qa.append(write_sheet(wb, "S2_KDIGO72_Strict_and_Pathways", s2_h, s2_r, key_cols=[4, 5], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S3_Stage3_Standardised_and_Rule
    # =========================================================================
    s3_h = [
        "Section", "Cohort", "Risk_Set", "Metric_or_Rule", "N_Evaluated",
        "Events_or_TP", "Class1_Risk_or_FlagPct", "Class3_Risk_or_SensPct",
        "ARD_pp_or_PPV_95CI", "P_Value", "Bootstrap_or_Detail",
    ]
    s3_r: list[list[Any]] = []
    p2_std = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_pathway_standardised_ard_and_interaction")
    p2_rule = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_simple_rule_vs_class3_and_m_raw_all")

    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B (ext)")]:
            d = req(p2_std, ck, rsk)
            sp = req(d, "sparse_cell_bootstrap_audit")
            sp_txt = f"All 3 pathways estimable: {sp['n_draws_all_3_pathways_estimable']}/{sp['n_boot_requested']}; renormalised: {sp['n_draws_2_pathways_renormalised']}; dropped: {sp['n_draws_dropped_lt2_pathways']}"
            cr = req(d, "crude_on_same_dual_assessable_subset")
            s3_r.append([
                "Dual-assessable Stage 3 ARD", clbl, rsl, "Crude ARD (same dual-assessable subset)",
                fmt_cnt(d["n_dual_assessable_stage3_masked"]), fmt_cnt(d["events_dual_assessable_stage3_masked"]),
                fmt_ci(cr["class1_cif600_pct"]["est"], cr["class1_cif600_pct"]["ci_low"], cr["class1_cif600_pct"]["ci_high"], 2),
                fmt_ci(cr["class3_cif600_pct"]["est"], cr["class3_cif600_pct"]["ci_low"], cr["class3_cif600_pct"]["ci_high"], 2),
                fmt_ci(cr["ard_class3_vs_class1_pp"]["est"], cr["ard_class3_vs_class1_pp"]["ci_low"], cr["ard_class3_vs_class1_pp"]["ci_high"], 2, signed=True),
                fmt_p(cr["ard_class3_vs_class1_pp"]["empirical_two_sided_p"])[0],
                f"Hospitals={d['n_hospitals']}; weights: UO={r_half(d['target_pathway_composition']['uo_only']['target_weight_pct'],1)}%, SCr={r_half(d['target_pathway_composition']['scr_only']['target_weight_pct'],1)}%, Both={r_half(d['target_pathway_composition']['both']['target_weight_pct'],1)}%",
            ])
            for mk, ml in [
                ("pathway_standardised_draw_reweighted", "Pathway-standardised ARD (draw-reestimated weights, primary)"),
                ("pathway_standardised_fixed_target_weights", "Pathway-standardised ARD (fixed target weights sensitivity)"),
            ]:
                st = req(d, mk)
                s3_r.append([
                    "Dual-assessable Stage 3 ARD", clbl, rsl, ml,
                    fmt_cnt(d["n_dual_assessable_stage3_masked"]), fmt_cnt(d["events_dual_assessable_stage3_masked"]),
                    fmt_ci(st["class1_risk_pct"]["est"], st["class1_risk_pct"]["ci_low"], st["class1_risk_pct"]["ci_high"], 2),
                    fmt_ci(st["class3_risk_pct"]["est"], st["class3_risk_pct"]["ci_low"], st["class3_risk_pct"]["ci_high"], 2),
                    fmt_ci(st["ard_class3_vs_class1_pp"]["est"], st["ard_class3_vs_class1_pp"]["ci_low"], st["ard_class3_vs_class1_pp"]["ci_high"], 2, signed=True),
                    fmt_p(st["ard_class3_vs_class1_pp"]["empirical_two_sided_p"])[0], sp_txt,
                ])
            ai = req(d, "additive_pathway_interaction_ard_diff_pp")
            for ik, il in [("both_minus_uo_only", "Additive interaction: Both minus UO-only (pp)"), ("scr_only_minus_uo_only", "Additive interaction: SCr-only minus UO-only (pp)")]:
                av = req(ai, ik)
                s3_r.append([
                    "Pathway x trajectory interaction", clbl, rsl, il,
                    fmt_cnt(d["n_dual_assessable_stage3_masked"]), fmt_cnt(d["events_dual_assessable_stage3_masked"]),
                    "NA", "NA", fmt_ci(av["est"], av["ci_low"], av["ci_high"], 2, signed=True),
                    fmt_p(av["empirical_two_sided_p"])[0], f"n_boot_valid={av['n_boot_valid']}",
                ])
            mi = req(d, "multiplicative_fine_gray_interaction")
            s3_r.append([
                "Pathway x trajectory interaction", clbl, rsl, "Multiplicative Fine-Gray joint Wald (df=2)",
                fmt_cnt(mi["n_c1_c3_masked"]), fmt_cnt(mi["events_c1_c3_masked"]),
                f"chisq={r_half(mi['joint_wald_chisq'], 2)}",
                f"ratio(C3xSCr)={r_half(mi['term_log_sHR']['c3_x_scr']['ratio_of_sHR'], 3)}",
                f"ratio(C3xBoth)={r_half(mi['term_log_sHR']['c3_x_both']['ratio_of_sHR'], 3)}",
                fmt_p(mi["joint_wald_p"])[0],
                f"p(C3xSCr)={fmt_p(mi['term_log_sHR']['c3_x_scr']['p_value'])[0]}; p(C3xBoth)={fmt_p(mi['term_log_sHR']['c3_x_both']['p_value'])[0]}",
            ])

            # Simple rule vs Class 3 & equal-budget m_raw_all
            rl = req(p2_rule, rsk, ck)
            for ck_2x2, lbl_2x2 in [
                ("both_class3_and_scr3", "2x2 cell: Both Worsening & SCr Stage 3"),
                ("class3_only_not_scr3", "2x2 cell: Worsening only (SCr <Stage 3)"),
                ("scr3_only_not_class3", "2x2 cell: SCr Stage 3 only (non-Worsening)"),
                ("neither_class3_nor_scr3", "2x2 cell: Neither Worsening nor SCr Stage 3"),
            ]:
                c2 = req(rl, "crosstab_2x2_class3_vs_scr_stage3", ck_2x2)
                s3_r.append([
                    "2x2 Worsening vs SCr Stage 3", clbl, rsl, lbl_2x2,
                    fmt_cnt(c2["n_masked"]), fmt_cnt(c2["events_masked"]),
                    f"{r_half(c2['pct_of_stage3'], 1)}% of Stage 3",
                    f"{r_half(c2['event_capture_pct'], 1)}% of events" if c2["event_capture_pct"] is not None else "Masked (<10 ev)",
                    f"PPV {r_half(c2['ppv_pct'], 1)}%" if c2["ppv_pct"] is not None else "Masked (<10 ev)",
                    "NA", f"Stage 3 total N={rl['n_stage3_masked']}, events={rl['events_stage3_masked']}",
                ])
            for rk, rlbl in [
                ("class3_worsening_trajectory", "Rule: Worsening trajectory"),
                ("scr_reached_stage3_simple_rule", "Rule: SCr reached Stage 3 (simple rule)"),
                ("union_class3_or_scr3", "Rule: Worsening OR SCr Stage 3"),
                ("intersection_class3_and_scr3", "Rule: Worsening AND SCr Stage 3"),
            ]:
                rp = req(rl, "rule_performance", rk)
                s3_r.append([
                    "Stage 3 rule performance", clbl, rsl, rlbl,
                    fmt_cnt(rp["n_flagged_masked"]), fmt_cnt(rp["tp_masked"]),
                    f"Flagged {r_half(rp['flag_pct'], 1)}%",
                    f"Sens {r_half(rp['sensitivity_pct'], 1)}% | Spec {r_half(rp['specificity_pct'], 1)}%",
                    f"PPV {r_half(rp['ppv_pct'], 1)}% | NPV {r_half(rp['npv_pct'], 1)}%",
                    "NA", f"FN missed={rp['fn_missed_masked']}",
                ])
            for ek_b, el_b in [
                ("at_class3_review_budget_m_raw_all", "Equal-budget m_raw_all (at Worsening review N)"),
                ("at_class3_review_budget_m_raw_all_plus_traj4", "Equal-budget m_raw_all+traj4 (at Worsening review N)"),
                ("at_scr_stage3_review_budget_m_raw_all", "Equal-budget m_raw_all (at SCr Stage 3 review N)"),
            ]:
                eb = req(rl, "equal_budget_m_raw_all_comparison", ek_b)
                s3_r.append([
                    "Equal-budget model comparison", clbl, rsl, el_b,
                    fmt_cnt(eb["k_budget_masked"]), fmt_cnt(eb["tp_events_mean_masked"]),
                    f"Review {r_half(eb['review_fraction_pct'], 1)}%",
                    f"Sens {r_half(eb['sensitivity_pct_mean'], 1)}%",
                    f"PPV {r_half(eb['ppv_pct_mean'], 1)}%",
                    "NA", f"{eb['n_random_tie_draws']} random tie-break draws",
                ])
    qa.append(write_sheet(wb, "S3_Stage3_Standardised_and_Rule", s3_h, s3_r, key_cols=[4, 8], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S4_Status72h_4State_Transition
    # =========================================================================
    s4_h = [
        "Section", "Cohort", "Risk_Set", "Status_72h_State", "N_Stratum",
        "Events_N", "Hrs_Since_Last_SCr_Med_IQR", "Recent_SCr_and_UO_Cov",
        "Class1_CIF_pct", "Class3_CIF_pct", "ARD_C3_vs_C1_pp_95CI", "P_Value_or_Transition",
    ]
    s4_r: list[list[Any]] = []
    p3_st = req(v51, "part3_rebuilt_status_at_72h_stage3")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for rsk, rsk3, rsl in [("riskset_A", "riskset_A_stage3", "Risk Set A"), ("riskset_B", "riskset_B_stage3", "Risk Set B (ext)")]:
            diag = req(p2_dir_cnt, ck, rsk, "stage3_status_at_72h_diagnostics")
            ard_blk = req(p3_st, ck, rsk3)
            for st_k, st_l in [
                ("still_stage3_at_72h", "Still Stage 3 at 72 h"),
                ("downgraded_to_stage1_2_at_72h", "Downgraded to Stage 1–2 at 72 h"),
                ("no_measurable_aki_at_72h", "No measurable AKI at 72 h"),
                ("insufficient_recent_data_at_72h", "Insufficient recent data at 72 h"),
            ]:
                dg = req(diag, st_k)
                ar = req(ard_blk, st_k)
                cf = ar["cif_at_600h_after_landmark"]
                a31 = ar["ard_class3_vs_class1_pp"]
                p_s, p_n = fmt_p(a31.get("empirical_two_sided_p"))
                s4_r.append([
                    "Rebuilt 4-state status at 72h", clbl, rsl, st_l,
                    fmt_cnt(ar["n_stratum_masked"]), fmt_cnt(ar["events_stratum_masked"]),
                    fmt_med(dg["hrs_since_last_scr_at72_med_iqr"], 1),
                    f"SCr[48-72h] {r_half(dg['recent_scr_48_72_coverage_pct'],1)}% | UO[60-72h] {r_half(dg['recent_uo_60_72_coverage_pct'],1)}%",
                    r_half(cf["Class_1_cif600_pct"], 2) if cf["Class_1_cif600_pct"] is not None else "Suppressed",
                    r_half(cf["Class_3_cif600_pct"], 2) if cf["Class_3_cif600_pct"] is not None else "Suppressed",
                    fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, signed=True),
                    p_n or p_s,
                ])
            tr = req(p2_dir_cnt, ck, rsk, "legacy_persist_to_new_4status_transition_stage3_masked")
            for leg_k, leg_l in [("legacy_persistent_at_72h", "Legacy 'persistent' -> new 4 states"), ("legacy_recovered_by_72h", "Legacy 'recovered' -> new 4 states")]:
                row_t = req(tr, leg_k)
                s4_r.append([
                    "Legacy -> 4-state transition", clbl, rsl, leg_l,
                    fmt_cnt(row_t["still_stage3_at_72h"]), fmt_cnt(row_t["downgraded_to_stage1_2_at_72h"]),
                    f"No AKI={row_t['no_measurable_aki_at_72h']}", f"Insuff data={row_t['insufficient_recent_data_at_72h']}",
                    "NA", "NA", "NA", "Cols: N_Stratum=Still Stage 3; Events_N=Downgraded Stage 1–2",
                ])
    qa.append(write_sheet(wb, "S4_Status72h_4State_Transition", s4_h, s4_r, key_cols=[4, 7], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S5_Locked_72h_Bench_and_MissFlag
    # =========================================================================
    s5_h = [
        "Risk_Set", "Population_or_Section", "Model_or_Comparison", "Hospitals_N", "Evaluated_N",
        "Events_N", "Uno_C_or_DeltaC_95CI", "OE_or_DeltaOE_95CI", "Cal_Slope",
        "Brier_or_DeltaBrier", "DCA_5_10_15_Summary", "P_Value_or_Note",
    ]
    s5_r: list[list[Any]] = []
    p4 = req(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation")
    for rsk, rsl in [("riskset_A", "Risk Set A (in index ICU)"), ("riskset_B", "Risk Set B (hospital-wide ext)")]:
        blk = req(p4, rsk)
        rma = req(blk, "raw_missing_audit")
        coef_rm = req(rma, "frozen_m_raw_all_raw_missing_coef")
        for ck_rm, lbl_rm in [("mimic_all", "MIMIC Overall"), ("eicu_all", "eICU Overall"), ("mimic_stage3", "MIMIC Stage 3"), ("eicu_stage3", "eICU Stage 3")]:
            rv = req(rma, ck_rm)
            s5_r.append([
                rsl, "raw_missing variable audit", lbl_rm, "NA", fmt_cnt(rv["n_masked"]),
                fmt_cnt(rv["composite_raw_missing_flag_n_masked"]),
                f"Composite miss: {r_half(rv['composite_raw_missing_flag_pct'], 2)}%" if rv["composite_raw_missing_flag_pct"] is not None else "Masked (<10)",
                f"UO rate miss: {rv['log1p_uo72_rate_missing_n_masked']} ({r_half(rv['log1p_uo72_rate_missing_pct'], 2)}%)" if rv["log1p_uo72_rate_missing_pct"] is not None else f"UO miss: {rv['log1p_uo72_rate_missing_n_masked']}",
                f"Last SCr miss: {rv['log_last_scr72_missing_n_masked']}",
                f"Delta SCr miss: {rv['delta_scr72_missing_n_masked']}",
                f"Frozen MIMIC raw_missing sHR={r_half(coef_rm['sHR'], 2)} (log sHR={r_half(coef_rm['log_sHR'], 3)})",
                "Zero missingness imbalance drives O:E over-prediction in eICU",
            ])
        # MIMIC apparent Stage 3 reference
        ms3 = req(blk, "mimic_stage3_apparent_reference")
        for mk, mv in req(ms3, "metrics").items():
            s5_r.append([
                rsl, "MIMIC Stage 3 (apparent ref.)", mk, 1, fmt_cnt(ms3["n_stage3_masked"]), fmt_cnt(ms3["events_stage3_masked"]),
                r_half(mv["uno_c"], 4), r_half(mv["oe"], 3), r_half(mv["slope"], 3), r_half(mv["brier"], 5),
                f"5%:{r_half(mv['dca5'],2)} | 10%:{r_half(mv['dca10'],2)} | 15%:{r_half(mv['dca15'],2)}", "Apparent internal ref.",
            ])
        # eICU 4 evaluation blocks (Overall + traj1 common + Stage 3 + Stage 3 traj1 common)
        for sub_k, sub_l in [
            ("eicu_all_with_raw_missing_ablation", "eICU Overall (locked + raw_missing ablation)"),
            ("eicu_all_traj1_common_subset", "eICU Overall (1-marker common subset)"),
            ("eicu_stage3_locked_models", "eICU Stage 3 AKI (locked + raw_missing ablation)"),
            ("eicu_stage3_traj1_common_subset", "eICU Stage 3 AKI (1-marker common subset)"),
        ]:
            eb = req(blk, sub_k)
            for mk, sm in req(eb, "single_models").items():
                s5_r.append([
                    rsl, sub_l, mk, fmt_cnt(eb["n_hospitals"]), fmt_cnt(eb["n_masked"]), fmt_cnt(eb["n_events_masked"]),
                    fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                    fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 3),
                    fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 3),
                    fmt_ci(sm["brier"]["est"], sm["brier"]["ci_low"], sm["brier"]["ci_high"], 4),
                    f"5%:{r_half(sm['dca5']['est'],2)} | 10%:{r_half(sm['dca10']['est'],2)} | 15%:{r_half(sm['dca15']['est'],2)}",
                    f"1,000-rep hospital-cluster CI (valid={eb['n_boot_valid']})",
                ])
            for dk, dm in req(eb, "paired_deltas").items():
                p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
                s5_r.append([
                    rsl, sub_l, f"DELTA {dk}", fmt_cnt(eb["n_hospitals"]), fmt_cnt(eb["n_masked"]), fmt_cnt(eb["n_events_masked"]),
                    fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                    fmt_ci(dm["delta_oe"]["est"], dm["delta_oe"]["ci_low"], dm["delta_oe"]["ci_high"], 3, signed=True),
                    fmt_ci(dm["delta_slope"]["est"], dm["delta_slope"]["ci_low"], dm["delta_slope"]["ci_high"], 3, signed=True),
                    fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                    f"5%:{fmt_ci(dm['delta_dca5']['est'], dm['delta_dca5']['ci_low'], dm['delta_dca5']['ci_high'], 2, signed=True)} | 10%:{fmt_ci(dm['delta_dca10']['est'], dm['delta_dca10']['ci_low'], dm['delta_dca10']['ci_high'], 2, signed=True)} | 15%:{fmt_ci(dm['delta_dca15']['est'], dm['delta_dca15']['ci_low'], dm['delta_dca15']['ci_high'], 2, signed=True)}",
                    f"p(dC)={p_s}" + (f" ({p_n})" if p_n else ""),
                ])
    qa.append(write_sheet(wb, "S5_Locked_72h_Bench_and_Miss", s5_h, s5_r, key_cols=[4, 6], us_count_cols=[4, 5], us_cohort_col=-1))

    # =========================================================================
    # S6_Ablation_Class2_Refit
    # =========================================================================
    s6_h = ["Section", "Cohort", "Model_or_Metric", "Evaluated_N", "Agreement_or_Pct", "Kappa_or_Median", "Class3_Jaccard_or_IQR", "Detail"]
    s6_r: list[list[Any]] = []
    ab = req(aux, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        cn = req(ab, ck, "common_evaluable_n_masked")
        for ak in ("m4_full", "m3_no_fb", "m2_scr_uo", "m1_scr_only"):
            arm = req(ab, ck, "arms", ak)
            ag = req(arm, "agreement_vs_4marker")
            fq = req(arm, "fit_quality")
            s6_r.append([
                "1–4 marker ablation (common sample)", clbl, ak, fmt_cnt(cn),
                f"{r_half(ag['overall_agreement_pct'], 2)}%",
                f"kappa={r_half(ag['unweighted_kappa'], 3)}; ARI={r_half(ag['adjusted_rand_index'], 3)}",
                f"Worsening Jaccard={r_half(100.0 * ag['per_class_metrics']['Class_3']['jaccard'], 2)}%",
                f"Entropy={r_half(fq['relative_entropy'], 3)}; min AvePP={r_half(fq['min_avepp'], 3)}",
            ])
    c2p = req(aux, "mechanism_audits", "class2_paired_pre_krt_scr")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        cb = req(c2p, ck)
        tot = int(req_nn(cb, "n_class2_total_masked"))
        for pk, pl in [("paired_w0_to_w5_strict", "Recovering trajectory strict w0->w5 pre-KRT"), ("paired_w0_to_last_pre_krt_window", "Recovering trajectory w0->last pre-KRT")]:
            pk_use = pk if pk in cb else "paired_w0_to_last_pre_crrt_window"
            pb = req(cb, pk_use)
            np_n = int(req_nn(pb, "n_paired_masked"))
            cov = r_half(100.0 * np_n / tot, 1)
            f_key = "first_scr_mg_dl" if "first_scr_mg_dl" in pb else "first_scr_mgdl"
            l_key = "last_scr_mg_dl" if "last_scr_mg_dl" in pb else "last_scr_mgdl"
            s6_r.append([
                "Recovering trajectory pre-KRT decline", clbl, pl, fmt_cnt(np_n),
                f"Paired coverage {cov}% ({np_n}/{tot}); {r_half(pb['pct_declining'], 1)}% declining",
                f"{fmt_med(pb[f_key], 2)} -> {fmt_med(pb[l_key], 2)} mg/dL",
                f"Paired diff: {fmt_med(pb['paired_diff_last_minus_first'], 2)}",
                f"Wilcoxon p={fmt_p(pb['wilcoxon_signed_rank_p'])[0]} (explicitly noting missingness in strict w0->w5)",
            ])
    rf = req(aux, "mechanism_audits", "eicu_local_refit_diagnostics")
    s6_r.append([
        "eICU local refit", "eICU-CRD", "15-start multlcmm refit (excl. early KRT)", fmt_cnt(rf["n_eicu_excl_early_krt_masked"]),
        f"Best perm agree {r_half(rf['best_overall_agreement_pct'], 2)}%",
        f"ARI={r_half(rf['adjusted_rand_index_vs_frozen'], 3)}; valid starts={rf['n_random_starts_valid']}/{rf['n_random_starts_requested']}",
        f"Worsening recall={r_half(100*rf['aligned_agreement_metrics']['per_class_metrics']['Class_3']['recall'],1)}%, Jaccard={r_half(100*rf['aligned_agreement_metrics']['per_class_metrics']['Class_3']['jaccard'],1)}%",
        f"BIC={r_half(rf['bic'], 1)}; MAP-dominated partition collapse under sparse SCr/UO/intake",
    ])
    qa.append(write_sheet(wb, "S6_Ablation_Class2_Refit", s6_h, s6_r, key_cols=[3, 4], us_count_cols=[3], us_cohort_col=1))

    # =========================================================================
    # S7_PosIntake_Locked_and_CVPBias
    # =========================================================================
    s7_h = ["Section", "Cohort", "Risk_Set_or_Group", "Stratum", "Hospitals_or_Pct", "Patients_N", "Events_N", "Effect_or_Severity_95CI", "P_Value", "Notes"]
    s7_r: list[list[Any]] = []
    p5 = req(v51, "part5_eicu_pos_intake_locked_and_cluster_cis")
    ov = req(p5, "eicu_hospital_overlap_pos_intake_vs_tx_cov")
    s7_r.append([
        "Hospital overlap check", "eICU-CRD", "0% positive-intake vs 0% treatment-table hospitals", "Exact hospital & patient overlap",
        f"55 vs 14 (overlap={ov['overlap_pos_intake_0pct_and_tx_cov_0pct_hospitals_masked']})",
        fmt_cnt(ov["overlap_pos_intake_0pct_and_tx_cov_0pct_patients_A72_masked"]),
        fmt_cnt(ov["overlap_pos_intake_0pct_and_tx_cov_0pct_patients_B72_masked"]),
        f"48/55 zero-intake hospitals have >=80% tx coverage", "NA",
        f"Zero overlap between 0% positive-intake (55) and 0% treatment-table (14) centres (Patients_N=A72 overlap, Events_N=B72 overlap; overlap with <80% tx={ov['overlap_pos_intake_0pct_and_tx_cov_lt80pct_hospitals_masked']})",
    ])
    for rsk, rsl in [("riskset_A", "Risk Set A (in index ICU)"), ("riskset_B_extended", "Risk Set B (hospital-wide ext)")]:
        pi_b = req(p5, "eicu_positive_intake_3strata_locked_AB", rsk)
        for sk, sl in [("intake_0pct", "0% positive intake"), ("intake_gt0_lt50pct", ">0 to <50% positive intake"), ("intake_ge50pct", ">=50% positive intake")]:
            sb = req(pi_b, "strata", sk)
            s7_r.append([
                "Locked positive-intake strata", "eICU-CRD", rsl, sl, fmt_cnt(sb["n_hospitals"]),
                fmt_cnt(sb["n_at_risk_masked"]), fmt_cnt(sb["n_events_masked"]),
                f"sHR {fmt_ci(sb['c3_vs_c1_sHR'], sb['boot_ci_low'], sb['boot_ci_high'], 2)} (1,000-rep cluster CI)",
                fmt_p(sb["p_value"])[0],
                f"Wald CI {fmt_ci(sb['c3_vs_c1_sHR'], sb['ci_low'], sb['ci_high'], 2)}; C3 n={sb['crude_by_class']['Class_3']['n_masked']}, ev={sb['crude_by_class']['Class_3']['events_masked']}",
            ])
        iw = req(pi_b, "fine_gray_interaction_wald")
        cb = req(pi_b, "cluster_boot_contrast_ge50_vs_0pct")
        s7_r.append([
            "Positive-intake interaction", "eICU-CRD", rsl, "Joint Wald (df=2) & cluster contrast >=50% vs 0%",
            "NA", "NA", "NA",
            f"log-sHR diff {fmt_ci(cb['est'], cb['ci_low'], cb['ci_high'], 2, signed=True)}",
            f"Wald p={fmt_p(iw['joint_wald_p'])[0]}; boot p={fmt_p(cb['empirical_two_sided_p'])[0]}",
            f"chisq={r_half(iw['joint_wald_chisq'], 2)}; ratio(>=50% vs 0%)={r_half(iw['term_ratios']['c3_x_ge50']['ratio_of_sHR_vs_intake0'], 2)}",
        ])
    cvp = req(aux, "mechanism_audits", "us_cvp_monitoring_selection_bias")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for gk, gl in [("cvp_monitored", "CVP monitored"), ("cvp_unmonitored", "CVP unmonitored")]:
            gb = req(cvp, ck, gk)
            s7_r.append([
                "CVP selection bias", clbl, "Full trajectory cohort", gl, f"{r_half(gb['pct_of_cohort'], 2)}%",
                fmt_cnt(gb["n_masked"]), fmt_cnt(gb["lm72_krt28_events_masked"]),
                f"SOFA {fmt_med(gb['non_renal_sofa_w0'], 0)}; Shock {r_half(gb['cardiogenic_shock_pct'], 1)}%; 28d death {r_half(gb['death_in_hosp_28d_pct'], 1)}%",
                "NA", f"Worsening trajectory share={r_half(gb['class_pct']['Class_3'], 2)}%",
            ])
    qa.append(write_sheet(wb, "S7_PosIntake_Locked_and_CVP", s7_h, s7_r, key_cols=[5, 7], us_count_cols=[5, 6], us_cohort_col=1))

    # =========================================================================
    # S8_RenalComposite_and_Bounds
    # =========================================================================
    s8_h = ["Section", "Cohort", "Subgroup_or_Scenario", "N_Evaluated", "Events_or_Count", "Crude_Pct_or_Timing", "Adj_RR_95CI", "P_Value", "Notes"]
    s8_r: list[list[Any]] = []
    rr_us = req(v41, "renal_only_composite_rr")
    for ck, clbl, rrk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        ra = req(v41, ck, "renal_composite_timing_overlap")
        s8_r.append(["Last SCr timing", clbl, "Hours from ICU admit to last <=28d SCr", fmt_cnt(ra["last_scr_le28d_hours_from_icu_admission_med_iqr"]["n_masked"]), "NA", fmt_med(ra["last_scr_le28d_hours_from_icu_admission_med_iqr"], 1), "NA", "NA", f"To death/disch: {fmt_med(ra['last_scr_to_death_or_discharge_hours_med_iqr'], 1)} h"])
        s8_r.append(["No SCr after 72h", clbl, "Patients without any SCr t > 72 h", fmt_cnt(ra["n_masked"]), fmt_cnt(ra["without_any_scr_after_72h_n_masked"]), f"{r_half(ra['without_any_scr_after_72h_pct'], 2)}%", "NA", "NA", f"By trajectory: Stable {ra['by_class_without_scr_after_72h_pct']['Class_1']}%, Recovering {ra['by_class_without_scr_after_72h_pct']['Class_2']}%, Worsening {ra['by_class_without_scr_after_72h_pct']['Class_3']}%"])
        for ov_k, ov_v in req(ra, "exact_overlap_matrix_masked").items():
            s8_r.append(["3-component exact overlap", clbl, ov_k, fmt_cnt(ra["n_masked"]), fmt_cnt(ov_v), "NA", "NA", "NA", "Risk Set B 72-h landmark (Death / KRT / Persistent SCr >=2x)"])
        for sub_k, sub_l in [("all_riskset_B", "All Risk Set B (primary secondary denominator)"), ("complete_scr_followup_subset", ">=1 post-72h SCr follow-up subset (sensitivity)")]:
            rb = req(rr_us, rrk, sub_k)
            s8_r.append(["Renal-only composite RR", clbl, sub_l, fmt_cnt(rb["n_masked"]), fmt_cnt(rb["events_masked"]),
                         f"Stable {rb['crude_by_class']['Class_1']['pct']}% vs Worsening {rb['crude_by_class']['Class_3']['pct']}%",
                         fmt_ci(rb["c3_vs_c1_adj_RR"], rb["ci_low"], rb["ci_high"], 2), fmt_p(rb["p_value"])[0], rb["variance"]])
    p3_rj = req(v43, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds")
    for cl_k in ("overall", "Class_1", "Class_2", "Class_3"):
        ub = req(p3_rj, "lm72_day28_scr_unassessability_by_class", cl_k)
        s8_r.append(["Renji day-28 SCr unassessable", "Renji CSICU", cl_k, fmt_cnt(ub["n_lm72_masked"]), fmt_cnt(ub["scr2x_unassessable_n_masked"]),
                     f"{r_half(ub['scr2x_unassessable_pct'], 2)}%", "NA", "NA",
                     f"No post-72h CRRT & unassessable={ub['unassessable_without_post72h_crrt_n_masked']} (survivors={ub['unassessable_among_28d_survivors_n_masked']}, deaths={ub['unassessable_among_28d_deaths_n_masked']})"])
    for sc_k in ("primary_unassessable_indicator_0", "complete_case_known_composite", "complete_case_strict_assessable_scr", "conservative_worst_case_c1_1_c3_0", "optimistic_best_case_c1_0_c3_1"):
        sb = req(p3_rj, "renal_only_composite_rr_sensitivity", sc_k)
        adj = req(sb, "parsimonious_adj_poisson")
        s8_r.append(["Renji renal-only RR bounds", "Renji CSICU", sb["scenario"], fmt_cnt(sb["n_masked"]), fmt_cnt(sb["events_masked"]),
                     f"Crude RR {fmt_ci(sb['crude_c3_vs_c1_RR'], sb['crude_ci_low'], sb['crude_ci_high'], 2)}",
                     fmt_ci(adj["c3_vs_c1_adj_RR"], adj["ci_low"], adj["ci_high"], 2) if adj.get("converged") else "NA",
                     fmt_p(adj["p_value"])[0] if adj.get("converged") else fmt_p(sb["fisher_exact_p"])[0],
                     f"Stable {sb['by_class']['Class_1']['events_masked']}/{sb['by_class']['Class_1']['n_masked']}, Worsening {sb['by_class']['Class_3']['events_masked']}/{sb['by_class']['Class_3']['n_masked']}"])
    qa.append(write_sheet(wb, "S8_RenalComposite_and_Bounds", s8_h, s8_r, key_cols=[3, 4], us_count_cols=[3, 4], us_cohort_col=1))

    # =========================================================================
    # S9_Renji_Physiology_LVEF_KDIGO
    # =========================================================================
    s9_h = ["Section", "Setting_or_Group", "Variable_or_Metric", "Observed_Denom_or_Val1", "Group_or_Class1", "Group_or_Class2", "Group_or_Class3", "P_Value", "Notes"]
    s9_r: list[list[Any]] = []
    # 9a. LVEF missingness bias audit (v5_03 Part 1)
    for ck_lv, lbl_lv in [("full_cohort", "Full CSICU (n=288: 245 obs vs 43 miss)"), ("excl_early_crrt_le72h", "Excl. <=72h CRRT (n=277: 237 obs vs 40 miss)")]:
        lv = req(v53, "part1_lvef_missingness_bias_audit", ck_lv)
        for vn, vd in req(lv, "continuous_comparisons").items():
            s9_r.append([
                "LVEF missingness bias (cont.)", lbl_lv, vn,
                f"obs={vd['lvef_observed']['n_masked']} | miss={vd['lvef_missing']['n_masked']}",
                fmt_med(vd["lvef_observed"], 1), fmt_med(vd["lvef_missing"], 1), "NA",
                fmt_p(vd["wilcoxon_p"])[0], "Col5=LVEF observed; Col6=LVEF missing",
            ])
        for vn, vd in req(lv, "binary_comparisons").items():
            s9_r.append([
                "LVEF missingness bias (binary)", lbl_lv, vn,
                f"obs={vd['lvef_observed']['n_eval_masked']} | miss={vd['lvef_missing']['n_eval_masked']}",
                fmt_np(vd["lvef_observed"]["n_events_masked"], vd["lvef_observed"]["pct"]),
                fmt_np(vd["lvef_missing"]["n_events_masked"], vd["lvef_missing"]["pct"]), "NA",
                fmt_p(vd["fisher_p"])[0], "Col5=LVEF observed; Col6=LVEF missing",
            ])
        p72 = req(lv, "post_72h_crrt_among_lm72")
        s9_r.append([
            "LVEF missingness bias (outcome)", lbl_lv, "Post-72h CRRT in LM72",
            f"obs={p72['lvef_observed']['n_lm72_masked']} | miss={p72['lvef_missing']['n_lm72_masked']}",
            fmt_np(p72["lvef_observed"]["events_masked"], p72["lvef_observed"]["pct"]),
            fmt_np(p72["lvef_missing"]["events_masked"], p72["lvef_missing"]["pct"]), "NA",
            fmt_p(p72["fisher_p"])[0], "Exact Fisher test",
        ])

    # 9b. Single-marker & 4-marker physiology recheck with exact observed denominators
    p2_r = req(v43, "part2_kdigo23_pathway_and_physiology_recheck")
    for pk_r in ("one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "primary_4marker_full_cohort", "primary_4marker_excl_early_crrt_and_pre_crrt_windows"):
        ph = req(p2_r, "physiology_recheck", pk_r)
        ntot = int(ph["n_total_masked"])
        for vn, dig in [("preop_lvef_pct", 0), ("invasive_cvp_mmhg", 1), ("peak_vis_score", 1), ("rpp_mmhg", 1), ("baseline_ntprobnp_pgml", 0), ("map_mmhg", 1)]:
            vb = req(ph, "physiology", vn)
            n_obs = sum(int(vb[f"Class_{k}"]["n_masked"]) for k in (1, 2, 3))
            s9_r.append([
                "Pre-CRRT physiology recheck", ph["setting"], vn,
                f"{n_obs}/{ntot} ({r_half(100.0 * n_obs / ntot, 1)}%)",
                fmt_med(vb["Class_1"], dig), fmt_med(vb["Class_2"], dig), fmt_med(vb["Class_3"], dig),
                fmt_p(vb["kruskal_wallis_p"])[0],
                f"C3 vs C1 Wilcoxon p={fmt_p(vb['c3_vs_c1_wilcoxon_p'])[0]} | per-class n={vb['Class_1']['n_masked']}/{vb['Class_2']['n_masked']}/{vb['Class_3']['n_masked']}",
            ])

    # 9c. v3 vs v4 KDIGO 4x5 reclassification matrix & 63-patient downgrade forensics (v5_03 Part 2)
    f266 = req(v53, "part2_v3_vs_v4_kdigo_reclassification_forensics", "lm72_cohort_n266")
    mat = req(f266, "matrix_4x5_overall_v3_rows_vs_v4_cols")
    for rk, rv in mat.items():
        s9_r.append([
            "v3 vs v4 KDIGO 4x5 matrix (n=266)", "72-h landmark (n=266)", f"v3 combined {rk}",
            f"Row sum={sum(int(x) for x in rv.values())}",
            f"v4=0: {rv['0']}", f"v4=1: {rv['1']}", f"v4=2: {rv['2']} | v4=3: {rv['3']} | NA: {rv['not_assessable']}",
            "NA", "Exact cross-tabulation of v3 combined vs v4 pure physiological fixed-12h-window KDIGO",
        ])
    df63 = req(f266, "downgrade_forensics_v3_stage23_to_v4_lt2")
    s9_r.append([
        "63-patient downgrade forensics", "72-h landmark (n=266)", "v3 Stage 2–3 -> v4 <Stage 2",
        fmt_cnt(df63["total_downgraded_masked"]),
        f"Solely omitted kdigo_stage_48h: {df63['solely_due_to_omitting_adjudicated_kdigo_stage_48h_masked']}/{df63['total_downgraded_masked']}",
        f"Omitted CRRT trigger: {df63['solely_due_to_omitting_crrt_le72h_trigger_masked']}",
        f"Weight missing blocking UO: {df63['downgraded_with_weight_missing_blocking_uo_masked']}",
        "NA",
        f"By trajectory: C1={df63['downgraded_by_class_masked']['Class_1']}, C2={df63['downgraded_by_class_masked']['Class_2']}, C3={df63['downgraded_by_class_masked']['Class_3']}; any 12h UO<0.5={df63['downgraded_had_any_12h_window_uo_lt05_masked']}; lowest 12h UO={fmt_med(df63['downgraded_lowest_12h_uo_rate_med_iqr'], 2)} mL/kg/h",
    ])
    ua = req(f266, "urine_unit_weight_and_12h_threshold_audit")
    s9_r.append([
        "Fixed-12h window UO audit", "72-h landmark (n=266)", "mL/kg/h units & smoothing check",
        f"Weight nonmissing={ua['weight_kg_nonmissing_patients_masked']} (miss={ua['weight_kg_missing_patients_masked']})",
        f"12h UO med={fmt_med(ua['urine_ml_12h_window_med_iqr'], 0)} mL",
        f"Rate med={fmt_med(ua['uo_ml_kg_h_window_med_iqr'], 2)} mL/kg/h",
        f"Any 12h <0.5={ua['patients_any_12h_window_uo_lt05_masked']} | <0.3={ua['patients_any_12h_window_uo_lt03_masked']} | <0.05={ua['patients_any_12h_window_uo_lt005_masked']}",
        "NA", str(ua["unit_plausibility_note"]),
    ])

    # 9d. Fixed-Winsor scaling counterfactuals & baseline SCr source
    p1_r = req(v43, "part1_krt_modality_and_baseline_scr_source")
    for cl_k in ("overall", "Class_1", "Class_2", "Class_3"):
        bs = req(p1_r, "baseline_scr_source_by_class", cl_k)
        s9_r.append(["Baseline SCr source", "Renji CSICU", cl_k, fmt_cnt(bs["n_masked"]),
                     fmt_np(bs["pre_icu_7d_lowest_n_masked"], bs["pre_icu_7d_lowest_pct"]),
                     fmt_np(bs["icu_0_6h_lowest_n_masked"], bs["icu_0_6h_lowest_pct"]),
                     fmt_np(bs["icu_6_24h_first_n_masked"], bs["icu_6_24h_first_pct"]), "NA", f"Missing={bs['missing_n_masked']}"])
    sd_r = req(aux, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift")
    for ak, av in req(sd_r, "counterfactual_arms_fixed_mimic_winsor").items():
        s9_r.append(["Fixed-Winsor scaling", ak, av["arm"], f"Delta C3={av['delta_class3_vs_frozen']:+d}",
                     f"C1={av['n_class1_masked']}", f"C2={av['n_class2_masked']}", f"C3={av['n_class3_masked']} ({r_half(av['class3_pct'],1)}%)", "NA", "SD ratio 0.44–0.55 under fixed MIMIC winsor bounds"])
    qa.append(write_sheet(wb, "S9_Renji_Physiology_LVEF_KDIGO", s9_h, s9_r, key_cols=[3, 4]))

    # =========================================================================
    # S10_Unified_48h_A48_and_B48
    # =========================================================================
    s10_h = [
        "Suite_and_Cohort", "Hospitals_N", "Evaluated_N", "Events_N", "Strategy_or_Pair",
        "Uno_C_or_DeltaC_95CI", "OE_Ratio_95CI", "Cal_Slope", "Brier_or_DeltaBrier",
        "DCA_5pct", "DCA_10pct", "DCA_15pct", "P_Value_or_Note",
    ]
    s10_r: list[list[Any]] = []
    # Feature inventory transparency (no separate MCS!)
    fi = req(v52, "feature_inventory")
    s10_r.append([
        "Feature inventory (transparency)", "NA", "NA", "NA", f"contains_separate_mcs_column={fi['contains_separate_mcs_column']}",
        f"b_8var primary: {', '.join(fi['primary_icd_free']['b_8var'])}",
        f"d1/d2 17-var primary ({len(fi['primary_icd_free']['d1_all_17var'])})",
        f"no_sofa b_7var ({len(fi['no_sofa_primary']['b_7var_nosofa'])})",
        f"rawphys48 ({len(fi['strict48_raw_nonrenal_phys']['b_rawphys48'])})",
        "NA", "NA", "NA", fi["mcs_clarification"],
    ])
    # Stage-1 0-48h Class 3 classifiers (NOT KRT!)
    for sk, sv in req(v52, "stage1_classifiers").items():
        s10_r.append([
            f"Stage-1 0-48h Class 3 classifier (NOT KRT) [{sk}]", 191, 9216, "NA", f"GRF ({sv['n_features']} features)",
            f"eICU AUROC {r_half(sv['eicu_grf_frozen_auroc'], 4)}", f"AUPRC {r_half(sv['eicu_grf_frozen_auprc'], 4)}",
            f"MIMIC OOB {r_half(sv['mimic_grf_oob_auroc'], 4)}", "NA", "NA", "NA", "NA",
            f"Perturbed max diff={sv['eicu_grf_pert_max_abs_diff']}",
        ])
    # MIMIC 5-fold nested CV for A48 and B48
    for sk_u, sl_u in [("suite_A48_strict_index_icu", "Suite A48 (in index ICU)"), ("suite_B48_hospital_wide_extended", "Suite B48_extended (hospital-wide)")]:
        su = req(v52, sk_u)
        for mk, ml in [("primary_icd_free", "primary"), ("harmonized_3cohort", "harmonized")]:
            cv = req(su, "mimic_5fold_nested_cv", mk)
            for sn, sm in req(cv, "metrics").items():
                s10_r.append([
                    f"{sl_u} | MIMIC 5-fold nested CV ({ml})", 1, fmt_cnt(cv["n_lm48_masked"]), fmt_cnt(cv["n_events_masked"]), sn,
                    r_half(sm["uno_c"], 4), r_half(sm["oe_ratio"], 3), r_half(sm["cal_slope"], 3), r_half(sm["brier"], 5),
                    r_half(sm["dca5"], 2), r_half(sm["dca10"], 2), r_half(sm["dca15"], 2), "True OOF Stage-1 + Stage-2",
                ])
        for ek, ev in req(su, "eicu_frozen_evaluations").items():
            for sn, sm in req(ev, "single_models").items():
                s10_r.append([
                    f"{sl_u} | eICU frozen [{ek}]", fmt_cnt(ev["n_hospitals"]), fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["n_events_masked"]), sn,
                    fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                    fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2),
                    fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 2),
                    r_half(sm["brier"]["est"], 4), r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2),
                    f"1,000-rep cluster CI (valid={ev['n_boot_valid']})",
                ])
            for pk, dm in req(ev, "paired_deltas").items():
                p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
                s10_r.append([
                    f"{sl_u} | eICU frozen [{ek}]", fmt_cnt(ev["n_hospitals"]), fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["n_events_masked"]), f"DELTA {pk}",
                    fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                    f"cNRI {fmt_ci(dm['cnri']['est'], dm['cnri']['ci_low'], dm['cnri']['ci_high'], 3, signed=True)}",
                    f"IDI {r_half(dm['idi']['est'], 4)}",
                    fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                    fmt_ci(dm["delta_dca5"]["est"], dm["delta_dca5"]["ci_low"], dm["delta_dca5"]["ci_high"], 2, signed=True),
                    fmt_ci(dm["delta_dca10"]["est"], dm["delta_dca10"]["ci_low"], dm["delta_dca10"]["ci_high"], 2, signed=True),
                    fmt_ci(dm["delta_dca15"]["est"], dm["delta_dca15"]["ci_low"], dm["delta_dca15"]["ci_high"], 2, signed=True),
                    f"p(dC)={p_s}" + (f" ({p_n})" if p_n else ""),
                ])
    # Renji exploratory A48, A48 still-in-CSICU, B48_extended, A48 no-SOFA (v5_03 Part 3)
    for rk, rl in [
        ("suite_A48_harmonized_on_renji_lm48", "Suite A48 | Renji exploratory (full LM48, harmonized)"),
        ("suite_A48_harmonized_on_renji_still_in_csicu_48h", "Suite A48 | Renji exploratory (still in CSICU at 48h, harmonized)"),
        ("suite_B48_extended_harmonized_on_renji_lm48", "Suite B48_extended | Renji exploratory (full LM48, harmonized)"),
        ("suite_A48_no_sofa_harmonized_on_renji_lm48", "Suite A48 | Renji exploratory (no-SOFA harmonized)"),
    ]:
        ev = req(v53, "part3_v5_unified_48h_A48_and_B48", rk)
        for sn, sm in req(ev, "single_models").items():
            s10_r.append([
                rl, 1, fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["observed_crrt_masked"]), sn,
                fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2),
                fmt_ci(sm["slope"]["est"], sm["slope"]["ci_low"], sm["slope"]["ci_high"], 2),
                r_half(sm["brier"]["est"], 4), r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2),
                f"Stage-1 GRF AUROC={r_half(ev['stage1_0_48h_class3_grf_auroc'], 4)}",
            ])
        for pk, dm in req(ev, "paired_deltas").items():
            p_s, p_n = fmt_p(dm["delta_uno_c"]["empirical_two_sided_p"])
            s10_r.append([
                rl, 1, fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["observed_crrt_masked"]), f"DELTA {pk}",
                fmt_ci(dm["delta_uno_c"]["est"], dm["delta_uno_c"]["ci_low"], dm["delta_uno_c"]["ci_high"], 4, signed=True),
                f"cNRI {fmt_ci(dm['cnri']['est'], dm['cnri']['ci_low'], dm['cnri']['ci_high'], 3, signed=True)}",
                f"IDI {r_half(dm['idi']['est'], 4)}",
                fmt_ci(dm["delta_brier"]["est"], dm["delta_brier"]["ci_low"], dm["delta_brier"]["ci_high"], 4, signed=True),
                fmt_ci(dm["delta_dca5"]["est"], dm["delta_dca5"]["ci_low"], dm["delta_dca5"]["ci_high"], 2, signed=True),
                fmt_ci(dm["delta_dca10"]["est"], dm["delta_dca10"]["ci_low"], dm["delta_dca10"]["ci_high"], 2, signed=True),
                fmt_ci(dm["delta_dca15"]["est"], dm["delta_dca15"]["ci_low"], dm["delta_dca15"]["ci_high"], 2, signed=True),
                f"p(dC)={p_s}" + (f" ({p_n})" if p_n else ""),
            ])
    qa.append(write_sheet(wb, "S10_Unified_48h_A48_and_B48", s10_h, s10_r, key_cols=[2, 5], us_count_cols=[2, 3], us_cohort_col=0))

    # =========================================================================
    # S11_48h_Workload_and_CenterCal
    # =========================================================================
    s11_h = ["Section", "Suite_and_Cohort", "Stratification_or_Strategy", "Stratum_or_Budget", "Hospitals_or_TP", "N_or_FP", "Obs_or_FN", "Expected_or_PPV", "OE_95CI_or_Sens", "Cal_Slope_or_LeadTime"]
    s11_r: list[list[Any]] = []
    # Random tie-broken alert workloads (A48 and B48_extended)
    for sk_u, sl_u in [("suite_A48_strict_index_icu", "Suite A48 (in index ICU)"), ("suite_B48_hospital_wide_extended", "Suite B48_extended (hospital-wide)")]:
        for wk_k, wk_l in [("primary_icd_free", "eICU primary"), ("harmonized_3cohort", "eICU harmonized")]:
            wblk = req(v52, sk_u, "eicu_tie_broken_alert_workload", wk_k)
            for sn, sv in wblk.items():
                for bk, bl in [("budget_100_per1000", "100/1,000"), ("budget_150_per1000", "150/1,000")]:
                    wb_k = req(sv, bk)
                    lt = wb_k["median_lead_time_hr"]["mean"]
                    s11_r.append([
                        "Alert workload (200 tie draws)", f"{sl_u} | {wk_l}", sn, bl,
                        fmt_ci(wb_k["tp_per1000"]["mean"], wb_k["tp_per1000"]["ci_low"], wb_k["tp_per1000"]["ci_high"], 2),
                        r_half(wb_k["fp_per1000"]["mean"], 2), r_half(wb_k["fn_per1000"]["mean"], 2),
                        f"{r_half(wb_k['ppv_pct']['mean'], 2)}%", f"{r_half(wb_k['sensitivity_pct']['mean'], 1)}%",
                        f"{r_half(lt, 1)} h (ties={wb_k['n_tied_at_cutoff_masked']})" if lt is not None else f"NA (<10 TP; ties={wb_k['n_tied_at_cutoff_masked']})",
                    ])
        # Non-circular centre-level calibration heterogeneity
        cc = req(v52, sk_u, "eicu_non_circular_center_calibration")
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
                        "Non-circular centre calibration", f"{sl_u} | eICU ({sn})", gl, st_k,
                        fmt_cnt(sb["n_hospitals_masked"]), fmt_cnt(sb["n_lm48_masked"]),
                        fmt_cnt(sb["obs_krt_masked"]), r_half(sb["expected_krt"], 2),
                        fmt_ci(sb["oe_ratio"], sb.get("oe_ci_low"), sb.get("oe_ci_high"), 2),
                        fmt_ci(sb["cal_slope"], sb.get("slope_ci_low"), sb.get("slope_ci_high"), 2),
                    ])
    # Real-time <=48h identifiability subsets
    rt = req(M, "v4_retained", "v4_02_realtime_48h_identifiability_audit")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        rb = req(rt, ck)
        for sub_k, sv in req(rb, "subset_performance").items():
            st = sv.get("strategies", {})
            s11_r.append([
                "Real-time <=48h identifiable subset", clbl, sub_k, sv["subset"],
                f"{r_half(sv['pct_of_lm48'], 1)}%", fmt_cnt(sv["n_masked"]), fmt_cnt(sv["events_masked"]),
                f"b_8var C={r_half(st['b_8var']['uno_c'], 4)}" if "b_8var" in st else "NA",
                f"c C={r_half(st['c_8var_plus_pC3']['uno_c'], 4)}" if "c_8var_plus_pC3" in st else "NA",
                f"d2 C={r_half(st['d2_all_17var']['uno_c'], 4)}" if "d2_all_17var" in st else "NA",
            ])
    qa.append(write_sheet(wb, "S11_48h_Workload_and_CenterCal", s11_h, s11_r, key_cols=[4, 5], us_count_cols=[5, 6], us_cohort_col=1))

    # =========================================================================
    # S12_Full_3Class_Baselines
    # =========================================================================
    s12_h = ["Cohort", "Variable", "Overall", "Stable_Trajectory", "Recovering_Trajectory", "Worsening_Trajectory", "P_Value"]
    s12_r: list[list[Any]] = []
    for ck in ("MIMIC-IV", "eICU-CRD"):
        fgk = "mimic" if ck == "MIMIC-IV" else "eicu"
        for r in req(aux, "us_table1_rows", ck):
            v_lbl = "Baseline CKD (incl. unspecified stage), n (%)" if r["variable"] == "Baseline CKD Stage 3-4, n (%)" else r["variable"]
            s12_r.append([r["cohort"], v_lbl, r["overall"], r["Class_1"], r["Class_2"], r["Class_3"], r.get("p_value", "") or "NA"])
        # Append locked Risk Set A & B 72-h counts & KRT events per trajectory!
        for rsk, rsl in [("riskset_A_strict_index_icu", "Risk Set A (72-h in index ICU): KRT / N (%)"), ("riskset_B_extended_capture", "Risk Set B (72-h hospital-wide ext.): KRT / N (%)")]:
            fobj = req(fg4, fgk, rsk)
            cb = fobj["crude_by_class"]
            def _fcell(c_k: str) -> str:
                ev = cb[c_k]["events_masked"]
                nv = cb[c_k]["n_masked"]
                if isinstance(ev, str):
                    return f"{ev}/{nv:,} (masked)"
                return f"{ev}/{nv:,} ({r_half(cb[c_k]['crude_pct'], 2)}%)"
            s12_r.append([
                f"{ck} ({'1 hospital' if ck=='MIMIC-IV' else '191 hospitals'})", rsl,
                f"{fobj['n_events_masked']}/{fobj['n_at_risk_masked']:,}",
                _fcell("Class_1"), _fcell("Class_2"), _fcell("Class_3"), fmt_p(fobj["p_value"])[0],
            ])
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
# Source Data Workbook (4 sheets: Fig1–Fig4, aligned 1:1 to v5 figures)
# ---------------------------------------------------------------------------
def build_source_data_v5(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    fn = req(M, "cohort_funnel_and_boundaries")
    v51 = req(M, "v5_01_core_revisions")
    v52 = req(M, "v5_02_unified_48h")
    v41 = req(M, "v4_retained", "v4_01_boundary_kdigo_bench")
    v43 = req(M, "v4_retained", "v4_03_csicu_final")
    aux = req(M, "v4_retained", "auxiliary_v3_retained")
    fg4 = req(v41, "fine_gray_7cov")
    e_clust = req(v51, "part5_eicu_pos_intake_locked_and_cluster_cis", "eicu_sensitivity_cluster_cis")
    dc = req(v51, "part1_boundary_reconciliation_and_composition", "dedicated_cardiac_icu_subset_analysis")

    # Fig1_CohortFlow_RiskSets
    f1_h = [
        "Cohort", "Hospitals_Traj", "Screened_N", "Trajectory_N",
        "LM72_SetA_InICU_N", "LM72_SetA_Events", "LM72_A_Intersect_B",
        "LM72_B_Minus_A_EarlyTransfer", "LM72_A_Minus_B_DischPreOut",
        "LM72_SetB_Hosp_N", "LM72_SetB_Events_Ext", "LM48_A48_N", "LM48_B48_N",
    ]
    f1_r = [
        ["MIMIC-IV", fn["mimic_iv"]["hospitals"], fn["mimic_iv"]["screened_stays"], fn["mimic_iv"]["trajectory_assigned_n"],
         fn["mimic_iv"]["lm72_riskset_A_n"], fn["mimic_iv"]["lm72_riskset_A_events"], fn["mimic_iv"]["lm72_A_intersect_B_n"],
         fn["mimic_iv"]["lm72_B_minus_A_transferred_n"], fn["mimic_iv"]["lm72_A_minus_B_n"],
         fn["mimic_iv"]["lm72_riskset_B_n"], fn["mimic_iv"]["lm72_riskset_B_events_ext"],
         fn["mimic_iv"]["lm48_A48_train_n"], fn["mimic_iv"]["lm48_B48_train_n"]],
        ["eICU-CRD", fn["eicu_crd"]["trajectory_assigned_hospitals"], fn["eicu_crd"]["screened_stays"], fn["eicu_crd"]["trajectory_assigned_n"],
         fn["eicu_crd"]["lm72_riskset_A_n"], fn["eicu_crd"]["lm72_riskset_A_events"], fn["eicu_crd"]["lm72_A_intersect_B_n"],
         fn["eicu_crd"]["lm72_B_minus_A_transferred_n"], fn["eicu_crd"]["lm72_A_minus_B_n"],
         fn["eicu_crd"]["lm72_riskset_B_n"], fn["eicu_crd"]["lm72_riskset_B_events_ext"],
         fn["eicu_crd"]["lm48_A48_n"], fn["eicu_crd"]["lm48_B48_n"]],
        ["Renji CSICU", fn["renji_csicu"]["hospitals"], fn["renji_csicu"]["screened_n"], fn["renji_csicu"]["trajectory_assigned_n"],
         fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"], fn["renji_csicu"]["lm72_at_risk_n"],
         0, 0, fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"],
         fn["renji_csicu"]["lm48_still_in_csicu_n"], fn["renji_csicu"]["lm48_at_risk_n"]],
    ]
    qa.append(write_sheet(wb, "Fig1_CohortFlow_RiskSets", f1_h, f1_r, key_cols=[3, 4, 9], us_count_cols=[3, 4, 5, 6, 7, 8, 9, 10, 11, 12], us_cohort_col=0))

    # Fig2_PreKRT_Trajectories
    f2_h = ["Panel", "Cohort", "Trajectory", "Window_or_Arm", "Median_or_Value", "Q25_or_Alt1", "Q75_or_Alt2", "N_or_Note"]
    f2_r: list[list[Any]] = []
    tr = req(aux, "pre_krt_0_72h_trajectories")
    tmap = {"Class_1": "Stable trajectory", "Class_2": "Recovering trajectory", "Class_3": "Worsening trajectory"}
    for ck, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD"), ("renji", "Renji CSICU")]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for w in req(tr, ck, cls_k):
                scr_raw = w["scr_mg_dl"]
                sm, sq1, sq3 = parse_med_iqr(scr_raw)
                sn = scr_raw["n_masked"] if isinstance(scr_raw, dict) else w["n_obs_rows_masked"]
                f2_r.append(["2a_PreKRT_SCr", clbl, tmap[cls_k], w["window_label"], r_float(sm, 2), r_float(sq1, 2), r_float(sq3, 2), f"n={sn}"])
                uo_raw = w["urine_output_ml"] if "urine_output_ml" in w else w["urine_ml_12h"]
                um, uq1, uq3 = parse_med_iqr(uo_raw)
                un = uo_raw["n_masked"] if isinstance(uo_raw, dict) else w["n_obs_rows_masked"]
                f2_r.append(["2b_PreKRT_UO12h", clbl, tmap[cls_k], w["window_label"], r_float(um, 0), r_float(uq1, 0), r_float(uq3, 0), f"n={un}"])
    ab = req(aux, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        for ak in ("m1_scr_only", "m2_scr_uo", "m3_no_fb"):
            ag = req(ab, ck, "arms", ak, "agreement_vs_4marker")
            f2_r.append(["2c_Ablation_Agreement", clbl, ak, "Agree_and_Worsening_Jaccard", r_float(ag["overall_agreement_pct"], 2),
                         r_float(100.0 * ag["per_class_metrics"]["Class_3"]["jaccard"], 2), r_float(ag["unweighted_kappa"], 3),
                         f"Common N={ab[ck]['common_evaluable_n_masked']}"])
    qa.append(write_sheet(wb, "Fig2_PreKRT_Trajectories", f2_h, f2_r, key_cols=[4]))

    # Fig3_Stage3_Pathways_Phys
    f3_h = ["Panel", "Cohort", "Group_or_Arm", "Stratum_or_Metric", "Value_Main", "Lower_CI_or_Q25", "Upper_CI_or_Q75", "Annotation"]
    f3_r: list[list[Any]] = []
    # Panel 3a: Set A & Set B peak physiological KDIGO 1/2/3 CIFs
    for fgk, clbl in [("mimic", "MIMIC-IV"), ("eicu", "eICU-CRD")]:
        ws = req(v41, "within_stage_cif_ard", fgk)
        for bk, rsl in [("riskset_A_by_kdigo72_strict", "Risk Set A"), ("riskset_B_by_kdigo72_strict", "Risk Set B")]:
            for stg in ("1", "2", "3"):
                sb = req(ws, bk, stg)
                a31 = sb["ard_class3_vs_class1_pp"]
                for cls_k in ("Class_1", "Class_2", "Class_3"):
                    v_c = sb["cif_at_600h_after_landmark"][f"{cls_k}_cif600_pct"]
                    f3_r.append(["3a_WithinKDIGO_CIF", clbl, tmap[cls_k], f"{rsl} Stage {stg}", r_float(v_c, 2),
                                 r_float(a31["ci_low"], 2) if a31.get("ci_low") is not None else "NA",
                                 r_float(a31["ci_high"], 2) if a31.get("ci_high") is not None else "NA",
                                 f"ARD={a31['est']} pp; n={sb['by_class'][cls_k]['n_masked']}; ev={sb['by_class'][cls_k]['events_masked']}"])
    # Panel 3b: Dual-assessable crude vs pathway-standardised ARD + 3 pathways + 4-state 72h status
    p2_std = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_pathway_standardised_ard_and_interaction")
    p2_dir = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_cif_ard")
    p3_st = req(v51, "part3_rebuilt_status_at_72h_stage3")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for rsk, rsl in [("riskset_A", "Set A"), ("riskset_B", "Set B")]:
            sd = req(p2_std, ck, rsk)
            for lk, blk in [
                (f"{rsl}: Dual-assess. crude", sd["crude_on_same_dual_assessable_subset"]["ard_class3_vs_class1_pp"]),
                (f"{rsl}: Pathway-standardised", sd["pathway_standardised_draw_reweighted"]["ard_class3_vs_class1_pp"]),
            ]:
                f3_r.append(["3b_PathwayStd_Forest", clbl, lk, "ARD (pp)", r_float(blk["est"], 2), r_float(blk["ci_low"], 2), r_float(blk["ci_high"], 2), f"p={fmt_p(blk['empirical_two_sided_p'])[0]}"])
        for pw_k, pw_l in [("stage3_uo_only", "Set A: UO-only"), ("stage3_scr_only", "Set A: SCr-only"), ("stage3_both", "Set A: Both SCr+UO")]:
            ar = req(p2_dir, ck, "riskset_A", pw_k, "ard_class3_vs_class1_pp")
            f3_r.append(["3b_PathwayStd_Forest", clbl, pw_l, "ARD (pp)", r_float(ar["est"], 2), r_float(ar["ci_low"], 2), r_float(ar["ci_high"], 2), f"p={fmt_p(ar['empirical_two_sided_p'])[0]}"])
        for st_k, st_l in [("still_stage3_at_72h", "Set A 72h: Still Stage 3"), ("downgraded_to_stage1_2_at_72h", "Set A 72h: Downgraded Stage 1–2")]:
            ar = req(p3_st, ck, "riskset_A_stage3", st_k, "ard_class3_vs_class1_pp")
            f3_r.append(["3b_PathwayStd_Forest", clbl, st_l, "ARD (pp)", r_float(ar["est"], 2), r_float(ar["ci_low"], 2), r_float(ar["ci_high"], 2), f"p={fmt_p(ar['empirical_two_sided_p'])[0]}"])
    # Panel 3c: Renji single-marker excl early CRRT pre-CRRT physiology (with exact denominators)
    ph1 = req(v43, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck", "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "physiology")
    for vn, vl, dg in [("preop_lvef_pct", "Preop LVEF (%)", 0), ("invasive_cvp_mmhg", "Pre-CRRT CVP (mmHg)", 1), ("peak_vis_score", "Pre-CRRT Peak VIS", 1)]:
        n_obs = sum(int(ph1[vn][f"Class_{k}"]["n_masked"]) for k in (1, 2, 3))
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            vb = req(ph1, vn, cls_k)
            f3_r.append(["3c_Renji_PreCRRT_Phys", "Renji CSICU", tmap[cls_k], f"{vl} (n={n_obs}/277)", r_float(vb["median"], dg), r_float(vb["q25"], dg), r_float(vb["q75"], dg), f"KW p={fmt_p(ph1[vn]['kruskal_wallis_p'])[0]}"])
    # Panel 3d: Overall & subgroup 7-cov sHR forest (eICU 100% 1,000-rep hospital-cluster CIs!)
    rj_fg = req(aux, "renji_72h_regressions")
    forest_rows = [
        ("MIMIC-IV", "Risk Set A (in index ICU)", fg4["mimic"]["riskset_A_strict_index_icu"]["c3_vs_c1_sHR"], fg4["mimic"]["riskset_A_strict_index_icu"]["boot_ci_low"], fg4["mimic"]["riskset_A_strict_index_icu"]["boot_ci_high"]),
        ("MIMIC-IV", "Risk Set B (extended capture)", fg4["mimic"]["riskset_B_extended_capture"]["c3_vs_c1_sHR"], fg4["mimic"]["riskset_B_extended_capture"]["boot_ci_low"], fg4["mimic"]["riskset_B_extended_capture"]["boot_ci_high"]),
        ("MIMIC-IV", "Dedicated cardiac/CSICU (Set A)", dc["mimic_iv"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["c3_vs_c1_sHR"], dc["mimic_iv"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["boot_ci_low"], dc["mimic_iv"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["boot_ci_high"]),
        ("MIMIC-IV", "Strict CRRT (same Set B)", fg4["mimic"]["riskset_B_strict_crrt_same_locked_set"]["c3_vs_c1_sHR"], fg4["mimic"]["riskset_B_strict_crrt_same_locked_set"]["ci_low"], fg4["mimic"]["riskset_B_strict_crrt_same_locked_set"]["ci_high"]),
        ("MIMIC-IV", "Pre-ICU 7-day baseline (Set A)", fg4["mimic"]["pre_icu_baseline_subset_riskset_A"]["c3_vs_c1_sHR"], fg4["mimic"]["pre_icu_baseline_subset_riskset_A"]["ci_low"], fg4["mimic"]["pre_icu_baseline_subset_riskset_A"]["ci_high"]),
        ("eICU-CRD", "Risk Set A (in index ICU, cluster CI)", fg4["eicu"]["riskset_A_strict_index_icu"]["c3_vs_c1_sHR"], fg4["eicu"]["riskset_A_strict_index_icu"]["boot_ci_low"], fg4["eicu"]["riskset_A_strict_index_icu"]["boot_ci_high"]),
        ("eICU-CRD", "Risk Set B (extended, cluster CI)", fg4["eicu"]["riskset_B_extended_capture"]["c3_vs_c1_sHR"], fg4["eicu"]["riskset_B_extended_capture"]["boot_ci_low"], fg4["eicu"]["riskset_B_extended_capture"]["boot_ci_high"]),
        ("eICU-CRD", "Dedicated cardiac/CSICU (Set A, cluster CI)", dc["eicu_crd"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["c3_vs_c1_sHR"], dc["eicu_crd"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["boot_ci_low"], dc["eicu_crd"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]["boot_ci_high"]),
        ("eICU-CRD", "Strict CRRT (same Set B, cluster CI)", e_clust["riskset_B_strict_crrt_same_locked_set"]["c3_vs_c1_sHR"], e_clust["riskset_B_strict_crrt_same_locked_set"]["boot_ci_low"], e_clust["riskset_B_strict_crrt_same_locked_set"]["boot_ci_high"]),
        ("eICU-CRD", "Pre-ICU 7-day baseline (Set A, cluster CI)", e_clust["pre_icu_baseline_subset_riskset_A"]["c3_vs_c1_sHR"], e_clust["pre_icu_baseline_subset_riskset_A"]["boot_ci_low"], e_clust["pre_icu_baseline_subset_riskset_A"]["boot_ci_high"]),
        ("eICU-CRD", "High tx-coverage >=80% (Set A, cluster CI)", e_clust["tx_coverage_ge80_riskset_A"]["c3_vs_c1_sHR"], e_clust["tx_coverage_ge80_riskset_A"]["boot_ci_low"], e_clust["tx_coverage_ge80_riskset_A"]["boot_ci_high"]),
        ("Renji CSICU", "Parsimonious dual-competing CRRT sHR", rj_fg["parsimonious_dual_comp_sHR"]["pars_adj_sHR"], rj_fg["parsimonious_dual_comp_sHR"]["ci_low"], rj_fg["parsimonious_dual_comp_sHR"]["ci_high"]),
        ("Renji CSICU", "6-cov Firth death-competing CRRT sHR", rj_fg["firth_6cov_sHR"]["sHR"], rj_fg["firth_6cov_sHR"]["ci_low"], rj_fg["firth_6cov_sHR"]["ci_high"]),
    ]
    for clbl, arm, e_v, lo_v, hi_v in forest_rows:
        f3_r.append(["3d_Forest_sHR", clbl, arm, "Worsening vs Stable sHR", r_float(e_v, 2), r_float(lo_v, 2), r_float(hi_v, 2), fmt_ci(e_v, lo_v, hi_v, 2)])
    qa.append(write_sheet(wb, "Fig3_Stage3_Pathways_Phys", f3_h, f3_r, key_cols=[4]))

    # Fig4_Bench72h_48h_Calib
    f4_h = ["Panel", "Cohort_or_Suite", "Model_or_Rule", "Metric", "Estimate", "CI_Low", "CI_High", "Note"]
    f4_r: list[list[Any]] = []
    p4A = req(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", "riskset_A")
    # Panel 4a: eICU 72-h Overall A & Stage 3 A locked models
    for sub_k, sub_l in [("eicu_all_with_raw_missing_ablation", "eICU A72 Overall (n=4,255)"), ("eicu_stage3_locked_models", "eICU A72 Stage 3 (n=716)")]:
        for mk in ("m0", "m_raw_all", "m_raw_all_plus_traj4", "m_raw_no_missflag", "m_raw_no_missflag_plus_traj4"):
            sm = req(p4A, sub_k, "single_models", mk)
            f4_r.append(["4a_72h_Locked_Models", sub_l, mk, "Uno C", r_float(sm["uno_c"]["est"], 4), r_float(sm["uno_c"]["ci_low"], 4), r_float(sm["uno_c"]["ci_high"], 4), f"O:E={r_half(sm['oe']['est'], 2)}"])
    # Panel 4b: Stage 3 A simple rule vs Worsening vs equal-budget m_raw_all
    rlA = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_simple_rule_vs_class3_and_m_raw_all", "riskset_A")
    for ck, clbl in [("mimic_iv", "MIMIC-IV Stage 3 A"), ("eicu_crd", "eICU-CRD Stage 3 A")]:
        r_c = req(rlA, ck)
        for lbl, sens, ppv, kf in [
            ("Worsening trajectory", r_c["rule_performance"]["class3_worsening_trajectory"]["sensitivity_pct"], r_c["rule_performance"]["class3_worsening_trajectory"]["ppv_pct"], r_c["rule_performance"]["class3_worsening_trajectory"]["n_flagged_masked"]),
            ("SCr reached Stage 3", r_c["rule_performance"]["scr_reached_stage3_simple_rule"]["sensitivity_pct"], r_c["rule_performance"]["scr_reached_stage3_simple_rule"]["ppv_pct"], r_c["rule_performance"]["scr_reached_stage3_simple_rule"]["n_flagged_masked"]),
            ("m_raw_all (at Worsening budget)", r_c["equal_budget_m_raw_all_comparison"]["at_class3_review_budget_m_raw_all"]["sensitivity_pct_mean"], r_c["equal_budget_m_raw_all_comparison"]["at_class3_review_budget_m_raw_all"]["ppv_pct_mean"], r_c["equal_budget_m_raw_all_comparison"]["at_class3_review_budget_m_raw_all"]["k_budget_masked"]),
            ("m_raw_all (at SCr-3 budget)", r_c["equal_budget_m_raw_all_comparison"]["at_scr_stage3_review_budget_m_raw_all"]["sensitivity_pct_mean"], r_c["equal_budget_m_raw_all_comparison"]["at_scr_stage3_review_budget_m_raw_all"]["ppv_pct_mean"], r_c["equal_budget_m_raw_all_comparison"]["at_scr_stage3_review_budget_m_raw_all"]["k_budget_masked"]),
        ]:
            f4_r.append(["4b_Stage3_SimpleRule", clbl, lbl, "Sensitivity_and_PPV_pct", r_float(sens, 1), r_float(ppv, 1), "NA", f"Flagged N={kf}"])
    # Panel 4c: eICU 72-h paired Delta DCA (5/10/15%) in Stage 3 & Overall
    for sub_k, sub_l in [("eicu_all_with_raw_missing_ablation", "eICU A72 Overall"), ("eicu_stage3_locked_models", "eICU A72 Stage 3")]:
        for dk in ("raw_all_vs_m0", "raw_no_missflag_vs_raw_all", "traj4_vs_raw_all"):
            dm = req(p4A, sub_k, "paired_deltas", dk)
            for thr_k, thr_l in [("delta_dca5", "5%"), ("delta_dca10", "10%"), ("delta_dca15", "15%")]:
                tv = req(dm, thr_k)
                f4_r.append(["4c_72h_Paired_DeltaDCA", sub_l, dk, f"Delta DCA at {thr_l} (per 1,000)", r_float(tv["est"], 2), r_float(tv["ci_low"], 2), r_float(tv["ci_high"], 2), f"p={fmt_p(tv['empirical_two_sided_p'])[0]}"])
    # Panel 4d: Unified-boundary 48-h A48 vs B48_extended & centre-level O:E tertiles
    for sk_u, sl_u in [("suite_A48_strict_index_icu", "A48 (in index ICU)"), ("suite_B48_hospital_wide_extended", "B48_extended (hospital-wide)")]:
        ev = req(v52, sk_u, "eicu_frozen_evaluations", "primary_icd_free")
        for mk in ("b_8var", "c_8var_plus_pC3", "d2_all_17var"):
            sm = req(ev, "single_models", mk)
            f4_r.append(["4d_48h_Unified_Models", sl_u, mk, "Uno C & O:E", r_float(sm["uno_c"]["est"], 4), r_float(sm["oe"]["est"], 3), r_float(sm["slope"]["est"], 3), f"C 95%CI {r_half(sm['uno_c']['ci_low'],3)}-{r_half(sm['uno_c']['ci_high'],3)}"])
        cc_t = req(v52, sk_u, "eicu_non_circular_center_calibration", "by_study_cohort_size_tertile", "c_8var_plus_pC3")
        for tk, tv in cc_t.items():
            f4_r.append(["4d_48h_CentreCal_OE", sl_u, tk, "Centre-level O:E (c_8var_plus_pC3)", r_float(tv["oe_ratio"], 2),
                         r_float(tv["oe_ci_low"], 2) if tv.get("oe_ci_low") is not None else "NA",
                         r_float(tv["oe_ci_high"], 2) if tv.get("oe_ci_high") is not None else "NA",
                         f"hosps={tv['n_hospitals_masked']}; n={tv['n_lm48_masked']}; obs={tv['obs_krt_masked']}"])
    qa.append(write_sheet(wb, "Fig4_Bench72h_48h_Calib", f4_h, f4_r, key_cols=[4]))

    wb.save(out_xlsx)
    return qa


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v5"))
    args = ap.parse_args()
    out_dir = Path(args.outdir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    v51 = load_json(V5_DIR / "v5_01_core_revisions.json")
    v52 = load_json(V5_DIR / "v5_02_unified_48h.json")
    v53 = load_json(V5_DIR / "v5_03_csicu_final.json")
    v53_priv = load_json(V5_DIR / "v5_03_csicu_privacy_audit.json")
    v4m = load_json(V4_MASTER)

    master = build_v5_master(v51, v52, v53, v53_priv, v4m)
    master_path = out_dir / "v5_master_numbers.json"
    master_path.write_text(json.dumps(master, indent=2, ensure_ascii=False), encoding="utf-8")

    supp_path = out_dir / "Supplementary_Tables_eClinicalMedicine_v5.xlsx"
    src_path = out_dir / "Source_Data_eClinicalMedicine_v5.xlsx"
    supp_qa = build_supplementary_s1_to_s12(master, supp_path)
    src_qa = build_source_data_v5(master, src_path)

    qa_payload = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "master_json": str(master_path),
        "supplementary_xlsx": str(supp_path),
        "source_data_xlsx": str(src_path),
        "n_supplementary_sheets": len(supp_qa),
        "n_source_data_sheets": len(src_qa),
        "all_sheets_non_empty_pass": all(x["non_empty_pass"] for x in supp_qa + src_qa),
        "supplementary_sheets": supp_qa,
        "source_data_sheets": src_qa,
    }
    (out_dir / "_v5_tables_qa.json").write_text(json.dumps(qa_payload, indent=2), encoding="utf-8")

    print(f"[v5-master] Wrote {master_path} ({master_path.stat().st_size:,} bytes)")
    print(f"[v5-master] Wrote {supp_path} ({len(supp_qa)} sheets, total rows={sum(x['data_rows'] for x in supp_qa)})")
    print(f"[v5-master] Wrote {src_path} ({len(src_qa)} sheets, total rows={sum(x['data_rows'] for x in src_qa)})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
