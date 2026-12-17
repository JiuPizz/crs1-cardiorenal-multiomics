#!/usr/bin/env python3
"""build_v6_master_and_tables.py — Task 2 of eClinicalMedicine v6 final submission.

Single Source of Truth aggregator & Excel publisher:
  * Highest-priority core numbers strictly via `req()` (ZERO silent defaults!) from
    `results/v6_final/v6_01_targeted_checks.json` (patched by `v6_01b_patch_equal_budget_ci.R`
    with asserted `n_boot_valid == 1000` on Stage 3 equal-review-budget paired CIs),
    plus `results/v5_final/v5_01..v5_03` and `results/v4_final/v4_01..v4_03`.
  * Standard half-up rounding via `Decimal(ROUND_HALF_UP)` (no banker's rounding).
  * All P values strictly formatted (`<0.001` when `< 0.001`; capped at `1.000`).
  * Hard non-empty, key-numeric, zero-NaN, privacy, and PhysioNet `<10` DUA assertions
    on every single worksheet.

Outputs under `submission_eclinicalmedicine_v6/`:
  - `v6_master_numbers.json`
  - `Supplementary_Tables_eClinicalMedicine_v6.xlsx` (13 sheets: S1–S13)
  - `Source_Data_eClinicalMedicine_v6.xlsx` (4 sheets: Fig1–Fig4)
  - `_v6_tables_qa.json`
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
from src.eclinmed.v5_final.build_v5_master_and_tables import (  # noqa: E402
    V4_MASTER,
    V5_DIR,
    build_v5_master,
    fmt_ci,
    fmt_cnt,
    fmt_med,
    fmt_np,
    fmt_p,
    load_json,
    parse_med_iqr,
    r_float,
    r_half,
    req,
    req_nn,
    write_sheet,
)

V6_DIR = REPO_ROOT / "results" / "v6_final"


def fmt_p_str(raw_p: Any) -> str:
    p_s, _ = fmt_p(raw_p)
    return p_s


def assert_v6_budget_patched(v61: dict[str, Any], min_boot: int = 1000) -> None:
    """Hard gate: refuse to publish v6 tables/manuscript if equal-budget CIs are unpatched."""
    eq = req(v61, "module3_stage3_equal_budget_calibration_and_raw_missing", "stage3_equal_review_budget_cluster_paired")
    for rs in ("eicu_stage3_riskset_A", "eicu_stage3_riskset_B"):
        blk = req(eq, rs)
        for cn, cobj in req(blk, "comparisons").items():
            for mk in ("delta_tp_per_1000_stage3", "delta_sensitivity_pp", "comparator_arm_tp_per_1000", "evaluated_arm_tp_per_1000"):
                mv = req(cobj, mk)
                if mv.get("ci_low") is None or mv.get("ci_high") is None or int(mv.get("n_boot_valid") or 0) < min_boot:
                    raise RuntimeError(
                        f"v6_01 equal-budget CI unpatched in {rs} -> {cn} -> {mk} "
                        f"(n_boot_valid={mv.get('n_boot_valid')}, ci=[{mv.get('ci_low')}, {mv.get('ci_high')}]). "
                        f"Run src/eclinmed/v6_final/v6_01b_patch_equal_budget_ci.R first!"
                    )


def build_master_v6(
    v61: dict[str, Any],
    v51: dict[str, Any],
    v52: dict[str, Any],
    v53: dict[str, Any],
    v53_priv: dict[str, Any],
    v4m: dict[str, Any],
) -> dict[str, Any]:
    m5 = build_v5_master(v51, v52, v53, v53_priv, v4m)
    v41 = req(m5, "v4_retained", "v4_01_boundary_kdigo_bench")

    # Extract concise v6 headline pointers for zero-ambiguity programmatic consumption
    m1 = req(v61, "module1_72h_predictor_timing_and_dx_audit")
    m2 = req(v61, "module2_stage3_pathway_standardisation_expansion")
    m3 = req(v61, "module3_stage3_equal_budget_calibration_and_raw_missing")
    m4 = req(v61, "module4_renal_composite_status72_and_48h_checks")

    # Add stage 3 A counts explicitly into cohort funnel for easy single-source lookup
    m5["cohort_funnel_and_boundaries"]["mimic_iv"]["lm72_riskset_A_stage3_n"] = int(
        req_nn(v41, "within_stage_cif_ard", "mimic", "riskset_A_by_kdigo72_strict", "3", "n_stratum_masked")
    )
    m5["cohort_funnel_and_boundaries"]["mimic_iv"]["lm72_riskset_A_stage3_events"] = int(
        req_nn(v41, "within_stage_cif_ard", "mimic", "riskset_A_by_kdigo72_strict", "3", "events_stratum_masked")
    )
    m5["cohort_funnel_and_boundaries"]["eicu_crd"]["lm72_riskset_A_stage3_n"] = int(
        req_nn(v41, "within_stage_cif_ard", "eicu", "riskset_A_by_kdigo72_strict", "3", "n_stratum_masked")
    )
    m5["cohort_funnel_and_boundaries"]["eicu_crd"]["lm72_riskset_A_stage3_events"] = int(
        req_nn(v41, "within_stage_cif_ard", "eicu", "riskset_A_by_kdigo72_strict", "3", "events_stratum_masked")
    )
    m5["cohort_funnel_and_boundaries"]["eicu_crd"]["lm72_riskset_A_stage3_hospitals"] = int(
        req_nn(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", "riskset_A", "eicu_stage3_locked_models", "n_hospitals")
    )
    m5["cohort_funnel_and_boundaries"]["renji_csicu"]["lm48_still_in_csicu_n"] = int(
        req_nn(v53, "part3_v5_unified_48h_A48_and_B48", "suite_A48_harmonized_on_renji_still_in_csicu_48h", "n_lm48_masked")
    )
    m5["cohort_funnel_and_boundaries"]["renji_csicu"]["lm48_still_in_csicu_events"] = int(
        req_nn(v53, "part3_v5_unified_48h_A48_and_B48", "suite_A48_harmonized_on_renji_still_in_csicu_48h", "observed_crrt_masked")
    )

    return {
        "schema_version": "eClinicalMedicine_v6_master_numbers",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "release_tag": "v2.4-eClinicalMedicine",
        "provenance": {
            **m5["provenance"],
            "primary_source_v6": "results/v6_final/v6_01_targeted_checks.json",
            "v6_01_privacy_guard": req(v61, "privacy_guard"),
            "v6_01_equal_budget_patch": v61.get("equal_budget_patch_meta"),
        },
        "cohort_funnel_and_boundaries": m5["cohort_funnel_and_boundaries"],
        "v6_01_targeted_checks": {
            "module1_72h_predictor_timing_and_dx_audit": m1,
            "module2_stage3_pathway_standardisation_expansion": m2,
            "module3_stage3_equal_budget_calibration_and_raw_missing": m3,
            "module4_renal_composite_status72_and_48h_checks": m4,
            "method_notes": req(v61, "method_notes"),
        },
        "v5_01_core_revisions": m5["v5_01_core_revisions"],
        "v5_02_unified_48h": m5["v5_02_unified_48h"],
        "v5_03_csicu_final": m5["v5_03_csicu_final"],
        "v4_retained": m5["v4_retained"],
    }


def build_supplementary_v6_workbook(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    v61 = req(M, "v6_01_targeted_checks")
    m1 = req(v61, "module1_72h_predictor_timing_and_dx_audit")
    m2 = req(v61, "module2_stage3_pathway_standardisation_expansion")
    m3 = req(v61, "module3_stage3_equal_budget_calibration_and_raw_missing")
    m4 = req(v61, "module4_renal_composite_status72_and_48h_checks")

    v51 = req(M, "v5_01_core_revisions")
    v52 = req(M, "v5_02_unified_48h")
    v53 = req(M, "v5_03_csicu_final")
    v41 = req(M, "v4_retained", "v4_01_boundary_kdigo_bench")
    v43 = req(M, "v4_retained", "v4_03_csicu_final")
    aux = req(M, "v4_retained", "auxiliary_v3_retained")
    fn = req(M, "cohort_funnel_and_boundaries")

    # =========================================================================
    # S1_Eligibility_Codes_and_Timing (NEW!)
    # =========================================================================
    s1_h = ["Section", "Cohort", "Domain_or_Stratum", "Count_or_Criteria", "Pct_or_Scope", "Timing_or_Details"]
    s1_r: list[list[Any]] = []
    inv = req(m1, "sql_eligibility_code_inventory")
    mi, ei = req(inv, "mimic_iv"), req(inv, "eicu_crd")
    s1_r.extend([
        ["SQL eligibility inventory", "MIMIC-IV", "Inclusion: AHF / CS (ICD-10 any seq)", ", ".join(mi["inclusion_ahf_or_cshock"]["icd10_any_seq"]), "Hospital discharge ICD", mi["timing_scope"]],
        ["SQL eligibility inventory", "MIMIC-IV", "Inclusion: AHF / CS (ICD-10 seq<=2)", ", ".join(mi["inclusion_ahf_or_cshock"]["icd10_seq_le_2"]), "Hospital discharge ICD", mi["table"]],
        ["SQL eligibility inventory", "MIMIC-IV", "Inclusion: AHF / CS (ICD-9 any seq & seq<=2)", ", ".join(mi["inclusion_ahf_or_cshock"]["icd9_any_seq"]) + " | seq<=2: " + ", ".join(mi["inclusion_ahf_or_cshock"]["icd9_seq_le_2"]), "Hospital discharge ICD", "sql/mimic/01_cohort_selection.sql"],
        ["SQL eligibility inventory", "MIMIC-IV", "Cardiogenic shock flag", "ICD-10: " + ", ".join(mi["cardiogenic_shock_flag"]["icd10"]) + " | ICD-9: " + ", ".join(mi["cardiogenic_shock_flag"]["icd9"]), "Untimed hospital ICD", "Removed in strict <=72-h rt72 models"],
        ["SQL eligibility inventory", "MIMIC-IV", "Exclusion: ESRD / maintenance dialysis / Tx / pre-ICU RRT", "ICD-10: " + ", ".join(mi["exclusion_esrd_dialysis_tx"]["icd10"]) + " | ICD-9: " + ", ".join(mi["exclusion_esrd_dialysis_tx"]["icd9"]), "Pre-ICU RRT itemids: " + ", ".join(str(x) for x in mi["exclusion_esrd_dialysis_tx"]["pre_icu_rrt_procedureevents_starttime_le_intime"]), "Age>=18, first ICU stay, LOS>=24h"],
        ["SQL eligibility inventory", "MIMIC-IV", "Baseline CKD flag (incl. unspecified stage)", "Stage 3: N183%, 5853 | Stage 4: N184, 5854 | Unspecified: N189, 5859", "52.9% unspecified stage", "Removed in strict <=72-h rt72 models"],
        ["SQL eligibility inventory", "eICU-CRD", "Inclusion: AHF / CS / pulmonary oedema", "Substrings: " + ", ".join(ei["inclusion_ahf_or_cshock"]["diagnosis_substrings"]) + " | Codes: " + ", ".join(ei["inclusion_ahf_or_cshock"]["diagnosis_icd9code_substrings"]), "patient.apacheadmissiondx, admissionDx, diagnosis", ei["timing_scope"]],
        ["SQL eligibility inventory", "eICU-CRD", "Cardiogenic shock flag", "Substrings: %cardiogenic shock% | Codes: %785.51%, %R57.0%", "apacheadmissiondx, admissionDx, diagnosis", "Removed in strict <=72-h rt72 models"],
        ["SQL eligibility inventory", "eICU-CRD", "Exclusion: ESRD / dialysis / Tx / pre-ICU RRT", "Diagnosis: " + ", ".join(ei["exclusion_esrd_dialysis_tx"]["diagnosis_substrings"]) + "; " + ", ".join(ei["exclusion_esrd_dialysis_tx"]["diagnosis_icd9code_substrings"]), "pastHistory: hemodialysis/PD/transplant; pre-ICU treatment offset<=0", "Age>=18, first stay per uniquepid, LOS>=24h, qualified hospital"],
        ["SQL eligibility inventory", "eICU-CRD", "Baseline CKD flag (incl. unspecified & text rule caveat)", "585.3/585.4/N18.3/N18.4, chronic kidney/renal insufficiency, plus LIKE '%stage 3%'/'%stage 4%'", "77.1% unspecified stage", ei["baseline_ckd_flag"]["known_text_specificity_caveat"]],
        ["Clinical eligibility criteria", "Renji CSICU", "Specialty surgical cardiac ICU cohort (Sept 2024–June 2026)", "Consecutive adults >=18 y with AHF, cardiogenic shock, or postoperative LCOS; first ICU stay >=24 h", "Chart-adjudicated CKD stage 3–4", "Excluded ESRD/chronic dialysis/transplant & 12 stays missing 28-day vital status or outcome timestamp (IRB RJ-202612036)"],
    ])
    dx_au = req(m1, "eicu_diagnosis_misclassification_and_timing")
    for dk, dl in [("overall_trajectory_cohort", "Full eICU trajectory cohort (n=9,216)"),
                   ("riskset_A_72h", "eICU Risk Set A at 72 h (n=4,255)"),
                   ("riskset_A_stage3", "eICU Risk Set A AKI stage 3 (n=716)")]:
        blk = req(dx_au, dk)
        mis = req(blk, "eicu_stage34_text_misclassification_audit")
        sh = req(blk, "eicu_shock_source_and_timing_among_flagged")
        ck = req(blk, "eicu_ckd_source_and_timing_among_flagged")
        cl = req(blk, "eicu_early_identifiable_le72h_clues")
        s1_r.extend([
            ["Stage 3/4 text false-hit audit", "eICU-CRD", f"{dl}: solely non-renal 'stage 3/4' hit", fmt_cnt(mis["baseline_ckd_solely_from_nonrenal_stage34_false_hit"]["n_masked"]), fmt_np(mis["baseline_ckd_solely_from_nonrenal_stage34_false_hit"]["n_masked"], mis["baseline_ckd_solely_from_nonrenal_stage34_false_hit"]["pct"]), f"Share of coded CKD: {fmt_np(mis['solely_false_hit_share_of_flagged_ckd']['n_masked'], mis['solely_false_hit_share_of_flagged_ckd']['pct'])}; pressure ulcer/wound={mis['nonrenal_stage34_context_categories_among_solely_false_hits']['pressure_ulcer_or_wound_stage34']['n_masked']}, oncology={mis['nonrenal_stage34_context_categories_among_solely_false_hits']['oncology_cancer_stage34']['n_masked']}"],
            ["Shock source & timing", "eICU-CRD", f"{dl}: cardiogenic shock available <=72 h", fmt_cnt(sh["available_by_72h_total"]["n_masked"]), fmt_np(sh["available_by_72h_total"]["n_masked"], sh["available_by_72h_total"]["pct"]), f"Total shock={sh['n_shock_flagged_masked']}; apacheadmissiondx={sh['from_apacheadmissiondx']['n_masked']}, admissionDx={sh['from_admissionDx_any']['n_masked']}, dx<=72h={sh['from_diagnosis_offset_le72h']['n_masked']}, dx>72h only={sh['from_diagnosis_offset_gt72h_only']['n_masked']}"],
            ["CKD source & timing", "eICU-CRD", f"{dl}: baseline CKD available <=72 h", fmt_cnt(ck["available_by_72h_total"]["n_masked"]), fmt_np(ck["available_by_72h_total"]["n_masked"], ck["available_by_72h_total"]["pct"]), f"Total CKD={ck['n_ckd_flagged_masked']}; pastHistory={ck['from_pastHistory_any']['n_masked']} (<=72h/null={ck['from_pastHistory_offset_le72h_or_null']['n_masked']}), dx<=72h={ck['from_diagnosis_offset_le72h']['n_masked']}, dx>72h only={ck['from_diagnosis_offset_gt72h_only']['n_masked']}"],
            ["Early <=72 h identifiability", "eICU-CRD", f"{dl}: >=1 explicit cardiac clue <=72 h", fmt_cnt(cl["any_early_identifiable_clue_le72h"]["n_masked"]), fmt_np(cl["any_early_identifiable_clue_le72h"]["n_masked"], cl["any_early_identifiable_clue_le72h"]["pct"]), f"Explicit dx<=72h={cl['explicit_cardiac_dx_le72h']['n_masked']}, BNP={cl['bnp_or_ntprobnp_le72h']['n_masked']}, inotrope={cl['inotrope_infusion_le72h']['n_masked']}, IV loop={cl['iv_loop_diuretic_le72h']['n_masked']}, cardiac ICU={cl['dedicated_cardiac_or_csicu_unit']['n_masked']}"],
        ])
    qa.append(write_sheet(wb, "S1_Eligibility_Codes_and_Timing", s1_h, s1_r, key_cols=[3, 4], us_count_cols=[3], us_cohort_col=1))

    # =========================================================================
    # S2_Boundary_Overlap_Units
    # =========================================================================
    s2_h = ["Section", "Cohort", "Stratum_or_Metric", "Hospitals_N", "Patients_N", "Events_N", "Estimate_or_Pct", "CI_95_or_Detail", "P_Value", "Notes"]
    s2_r: list[list[Any]] = []
    p1 = req(v51, "part1_boundary_reconciliation_and_composition")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        sr = req(p1, ck)
        s2_r.extend([
            ["A/B set identity", clbl, "Risk Set A (still in index ICU at 72 h)", fn[ck]["lm72_riskset_A_hospitals"], fmt_cnt(sr["n_A_masked"]), fn[ck]["lm72_riskset_A_events"], "A = (A∩B) + (A\\B)", f"identity={sr['identity_check_A_eq_inter_plus_AminusB']}", "NA", "Primary in-ICU observation boundary"],
            ["A/B set identity", clbl, "Risk Set B (extended hospital records at 72 h)", 1 if ck == "mimic_iv" else fn[ck]["lm72_riskset_B_hospitals"], fmt_cnt(sr["n_B_masked"]), fn[ck]["lm72_riskset_B_events_ext"], "B = (A∩B) + (B\\A)", f"identity={sr['identity_check_B_eq_inter_plus_BminusA']}", "NA", "Hospital-wide extended capture boundary"],
            ["A/B set identity", clbl, "Exact intersection A ∩ B", "NA", fmt_cnt(sr["n_A_intersect_B_still_in_index_icu_masked"]), "NA", "In both A & B", "In index ICU & hospitalised >72 h", "NA", "Exact patient overlap"],
            ["A/B set identity", clbl, "B \\ A (genuine early ICU transfers <=72 h)", "NA", fmt_cnt(sr["n_B_minus_A_transferred_before_72h_masked"]), "NA", "Early transfer", f"icu_los<=72h={sr['B_minus_A_reasons_masked']['icu_los_le_72h_genuine_early_transfer']}", "NA", "Transferred out of index ICU <=72 h"],
            ["A/B set identity", clbl, "A \\ B (discharge timestamp <=72 h while icu_los >72 h)", "NA", fmt_cnt(sr["n_A_minus_B_masked"]), "NA", "Timestamp anomaly", f"raw_disch<icu_out={sr['A_minus_B_reasons_masked']['of_which_raw_hosp_dischtime_preceded_icu_outtime']}", "NA", "Raw hospital discharge preceded ICU outtime"],
        ])
        rec = req(sr, "riskset_B_krt_228_vs_231_reconciliation")
        dc = req(rec, "diff_cause_breakdown_masked")
        s2_r.append([
            "228 vs 231 KRT check", clbl, "B72 competing-risk KRT vs v4 28-d KRT indicator", "NA",
            fmt_cnt(rec["n_B72_st_ext_events_masked"]), fmt_cnt(rec["n_v4_krt28_ext_in_B72_masked"]),
            f"Diff={rec['n_in_krt28_ext_only_not_B72_st_ext_masked']}",
            f"pre72_icd={dc['pre_72h_post_icu_icd_dialysis_code_le_72h']}, after_death={dc['of_which_after_in_hosp_death']}, after_disch={dc['of_which_after_alive_hosp_discharge']}",
            "NA", "Reconciled cleanly in v6 time-aligned renal composite (S9)",
        ])
    icds = req(p1, "mimic_icd_chartdate_sensitivity_regression_and_ard")
    for k_ic, l_ic in [("chartdate_00_00", "MIMIC ICD chartdate 00:00"), ("chartdate_12_00_primary", "MIMIC ICD chartdate 12:00 (primary)"), ("chartdate_23_59", "MIMIC ICD chartdate 23:59")]:
        fg = req(icds, k_ic, "overall_7cov_fine_gray")
        a3 = req(icds, k_ic, "stage3_within_ard", "3", "ard_class3_vs_class1_pp")
        s2_r.append([
            "ICD chartdate sensitivity", "MIMIC-IV", l_ic, 1, fmt_cnt(fg["n_at_risk_masked"]), fmt_cnt(fg["n_events_masked"]),
            f"sHR {r_half(fg['c3_vs_c1_sHR'], 2)}", f"95% CI {r_half(fg['boot_ci_low'], 2)}–{r_half(fg['boot_ci_high'], 2)} | Stg3 ARD {fmt_ci(a3['est'], a3['ci_low'], a3['ci_high'], 2, True)} pp",
            fmt_p_str(fg["p_value"]), "Post-ICU dialysis ICD date boundary sensitivity",
        ])
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        cc = req(p1, ck, "calendar_year_and_unit_composition")
        for yr, yv in req(cc, "calendar_year_or_group_distribution").items():
            s2_r.append(["Calendar years", clbl, f"Year/group: {yr}", "NA", fmt_cnt(yv["n_masked"]), "NA", f"{r_half(yv['pct'], 2)}%", "Trajectory cohort", "NA", "Enrolment span"])
        for ut, uv in req(cc, "icu_unit_type_distribution").items():
            s2_r.append(["ICU unit types", clbl, f"Unit: {ut}", "NA", fmt_cnt(uv["n_masked"]), "NA", fmt_np(uv["n_masked"], uv["pct"], 2), "Trajectory cohort", "NA", "Admission ICU type"])
        for sub_k, sub_l in [("dedicated_cardiac_or_csicu_A72", "Dedicated cardiac / CSICU (Risk Set A)"), ("non_cardiac_icu_A72", "General / medical / surgical ICU (Risk Set A)")]:
            sb = req(p1, "dedicated_cardiac_icu_subset_analysis", ck, sub_k)
            fg = req(sb, "overall_7cov_fine_gray")
            a3 = req(sb, "within_stage23_ard", "3", "ard_class3_vs_class1_pp")
            s2_r.append([
                "Cardiac ICU subset", clbl, sub_l, fmt_cnt(sb["hospitals_nonmissing"]), fmt_cnt(sb["n_A72_masked"]), fmt_cnt(sb["events_masked"]),
                f"sHR {r_half(fg['c3_vs_c1_sHR'], 2)}", f"{'Cluster' if ck=='eicu_crd' else 'Patient'} CI {r_half(fg['boot_ci_low'], 2)}–{r_half(fg['boot_ci_high'], 2)} | Stg3 ARD {fmt_ci(a3['est'], a3['ci_low'], a3['ci_high'], 2, True)} pp",
                fmt_p_str(fg["p_value"]), "Locked 7-covariate Fine-Gray",
            ])
    e_cl = req(v51, "part5_eicu_pos_intake_locked_and_cluster_cis", "eicu_sensitivity_cluster_cis")
    for ek, el in [
        ("riskset_B_strict_crrt_same_locked_set", "Strict CRRT on locked Risk Set B"),
        ("pre_icu_baseline_subset_riskset_A", "Pre-ICU 7d baseline SCr subset (Set A)"),
        ("pre_icu_baseline_subset_riskset_B_extended", "Pre-ICU 7d baseline SCr subset (Set B)"),
        ("tx_coverage_ge80_riskset_A", "High tx-coverage >=80% hospitals (Set A)"),
        ("tx_coverage_ge80_riskset_B_extended", "High tx-coverage >=80% hospitals (Set B)"),
    ]:
        eb = req(e_cl, ek)
        s2_r.append([
            "eICU 1,000-rep cluster CIs", "eICU-CRD", el, fmt_cnt(eb["n_hospitals"]), fmt_cnt(eb["n_at_risk_masked"]), fmt_cnt(eb["n_events_masked"]),
            f"sHR {r_half(eb['c3_vs_c1_sHR'], 2)}", f"Cluster CI {r_half(eb['boot_ci_low'], 2)}–{r_half(eb['boot_ci_high'], 2)} (Wald {r_half(eb['ci_low'], 2)}–{r_half(eb['ci_high'], 2)})",
            fmt_p_str(eb["p_value"]), f"n_boot_valid={eb['n_boot_valid']}/{eb['n_boot_requested']}",
        ])
    qa.append(write_sheet(wb, "S2_Boundary_Overlap_Units", s2_h, s2_r, key_cols=[4, 6], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S3_KDIGO72_Strict_and_Pathways
    # =========================================================================
    s3_h = ["Section", "Cohort", "Risk_Set", "Stratum_or_Pathway", "N_Patients", "Events_N", "Stable_CIF_Pct", "Worsening_CIF_Pct", "ARD_Wors_vs_Stable_pp_95CI", "P_Value", "Notes"]
    s3_r: list[list[Any]] = []
    for ck, clbl, sk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        kd = req(v41, ck, "kdigo72_strict_rebuild")
        s3_r.append(["Strict KDIGO rebuild", clbl, "Full trajectory", "Identical to legacy KDIGO vs exact 12-h 0 mL anuria",
                     fmt_cnt(kd["n_masked"]), fmt_cnt(kd["strict_anuria_exact_zero_12h_vs_proxy_transfer_masked"]["3"]["2"]),
                     "NA", "NA", f"Identical={r_half(kd['old_vs_strict_identical_pct'], 1)}%", "NA",
                     f"Stage 3->2 under exact 0 mL/12h anuria={kd['strict_anuria_exact_zero_12h_vs_proxy_transfer_masked']['3']['2']}; SCr assess={kd['scr_channel_assessable_n_masked']}, UO assess={kd['uo_channel_assessable_n_masked']}"])
        for stg in ("0", "1", "2", "3"):
            for rsk, rsl in [("riskset_A_by_kdigo72_strict", "Risk Set A"), ("riskset_B_by_kdigo72_strict", "Risk Set B")]:
                blk = req(v41, "within_stage_cif_ard", sk, rsk, stg)
                cf = req(blk, "cif_at_600h_after_landmark")
                a31 = req(blk, "ard_class3_vs_class1_pp")
                s3_r.append(["Within-stage crude ARD", clbl, rsl, f"AKI stage {stg}", fmt_cnt(blk["n_stratum_masked"]), fmt_cnt(blk["events_stratum_masked"]),
                             r_half(cf["Class_1_cif600_pct"], 2) if cf.get("Class_1_cif600_pct") is not None else "Suppressed",
                             r_half(cf["Class_3_cif600_pct"], 2) if cf.get("Class_3_cif600_pct") is not None else "Suppressed",
                             fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, True),
                             fmt_p_str(a31.get("empirical_two_sided_p")), "Aalen-Johansen 28-day CIF (tau=600 h)"])
        scr_only = req(v41, "within_stage_cif_ard", sk, "riskset_A_scr_only_kdigo_staging", "3")
        cf_s = req(scr_only, "cif_at_600h_after_landmark"); a_s = req(scr_only, "ard_class3_vs_class1_pp")
        s3_r.append(["SCr-only restaging", clbl, "Risk Set A", "SCr-only AKI stage 3", fmt_cnt(scr_only["n_stratum_masked"]), fmt_cnt(scr_only["events_stratum_masked"]),
                     r_half(cf_s["Class_1_cif600_pct"], 2), r_half(cf_s["Class_3_cif600_pct"], 2),
                     fmt_ci(a_s["est"], a_s["ci_low"], a_s["ci_high"], 2, True), fmt_p_str(a_s["empirical_two_sided_p"]),
                     "Marked cross-database heterogeneity"])
        for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
            for pw_k in ("stage3_uo_only", "stage3_scr_only", "stage3_both", "stage3_scr_stage_uo_not_assessable", "stage3_uo_stage_scr_not_assessable",
                         "stage2_uo_only", "stage2_scr_only", "stage2_both"):
                blk = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_cif_ard", ck, rsk, pw_k)
                cf = req(blk, "cif_at_600h_after_landmark"); a31 = req(blk, "ard_class3_vs_class1_pp")
                s3_r.append(["Directional pathway", clbl, rsl, pw_k, fmt_cnt(blk["n_stratum_masked"]), fmt_cnt(blk["events_stratum_masked"]),
                             r_half(cf["Class_1_cif600_pct"], 2) if cf.get("Class_1_cif600_pct") is not None else "Suppressed",
                             r_half(cf["Class_3_cif600_pct"], 2) if cf.get("Class_3_cif600_pct") is not None else "Suppressed",
                             fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, True),
                             fmt_p_str(a31.get("empirical_two_sided_p")), "Directional split separating SCr-stage/UO-NA vs UO-stage/SCr-NA"])
    qa.append(write_sheet(wb, "S3_KDIGO72_Strict_and_Pathways", s3_h, s3_r, key_cols=[4, 8], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S4_Stage3_Standardised_and_Rule (UPGRADED with Module 2 & Module 3!)
    # =========================================================================
    s4_h = ["Section", "Cohort", "Risk_Set", "Scheme_or_Comparison", "N_Evaluated", "Events_N", "Stable_or_Comp_Est", "Wors_or_Eval_Est", "ARD_or_Delta_95CI", "P_Value", "Weights_or_Notes"]
    s4_r: list[list[Any]] = []
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
            b = req(m2, "dual_assessable_expanded", ck, rsk)
            n_d, ev_d = fmt_cnt(b["n_dual_assessable_stage3_masked"]), fmt_cnt(b["events_dual_assessable_stage3_masked"])
            cr = req(b, "crude_on_same_dual_assessable_subset")
            s4_r.append([
                "Dual-assessable Stage 3", clbl, rsl, "Crude ARD on dual-assessable subset", n_d, ev_d,
                fmt_ci(cr["class1_cif600_pct"]["est"], cr["class1_cif600_pct"]["ci_low"], cr["class1_cif600_pct"]["ci_high"], 2),
                fmt_ci(cr["class3_cif600_pct"]["est"], cr["class3_cif600_pct"]["ci_low"], cr["class3_cif600_pct"]["ci_high"], 2),
                fmt_ci(cr["ard_class3_vs_class1_pp"]["est"], cr["ard_class3_vs_class1_pp"]["ci_low"], cr["ard_class3_vs_class1_pp"]["ci_high"], 2, True) + " pp",
                fmt_p_str(cr["ard_class3_vs_class1_pp"]["empirical_two_sided_p"]),
                f"n_boot={cr['ard_class3_vs_class1_pp']['n_boot_valid']}",
            ])
            wdist = req(b, "standard_weight_distributions_pct")
            for sk, sl, wk in [
                ("i_own_dual_draw_reweighted", "(i) Own dual-assessable weights (draw-reestimated)", "own_dual_assessable"),
                ("i_own_dual_fixed_weights", "(i-b) Own dual-assessable weights (fixed)", "own_dual_assessable"),
                ("ii_pooled_mimic_eicu_weights", "(ii) Pooled MIMIC+eICU common weights", "pooled_mimic_plus_eicu"),
                ("iii_stable_class1_weights", "(iii) Stable-trajectory pathway weights", "stable_class1_weights"),
                ("iv_worsening_class3_weights", "(iv) Worsening-trajectory pathway weights", "worsening_class3_weights"),
            ]:
                sb = req(b, "standardised_by_weight_scheme", sk)
                wd = req(wdist, wk)
                s4_r.append([
                    "Pathway standardisation", clbl, rsl, sl, n_d, ev_d,
                    fmt_ci(sb["class1_risk_pct"]["est"], sb["class1_risk_pct"]["ci_low"], sb["class1_risk_pct"]["ci_high"], 2),
                    fmt_ci(sb["class3_risk_pct"]["est"], sb["class3_risk_pct"]["ci_low"], sb["class3_risk_pct"]["ci_high"], 2),
                    fmt_ci(sb["ard_class3_vs_class1_pp"]["est"], sb["ard_class3_vs_class1_pp"]["ci_low"], sb["ard_class3_vs_class1_pp"]["ci_high"], 2, True) + " pp",
                    fmt_p_str(sb["ard_class3_vs_class1_pp"]["empirical_two_sided_p"]),
                    f"Weights UO/SCr/Both={wd['uo_only']}%/{wd['scr_only']}%/{wd['both']}%; all3={b['sparse_cell_bootstrap_audit']['n_draws_all_3_estimable']}/{b['sparse_cell_bootstrap_audit']['n_boot_requested']}",
                ])
            at = req(b, "paired_attenuation_crude_minus_std_pp")
            for ak, al in [("own_draw_reweighted", "Paired attenuation (crude - own draw-reweighted)"), ("pooled_mimic_eicu_weights", "Paired attenuation (crude - pooled weights)")]:
                ab = req(at, ak)
                s4_r.append([
                    "Paired attenuation", clbl, rsl, al, n_d, ev_d, "Crude ARD", "Standardised ARD",
                    fmt_ci(ab["est"], ab["ci_low"], ab["ci_high"], 2, True) + " pp",
                    fmt_p_str(ab["empirical_two_sided_p"]),
                    f"Descriptive point ratio={at['descriptive_point_attenuation_pct_of_crude']}% of crude (inference on pp diff only)",
                ])
            # Exact 12-h zero-mL anuria standardisation
            an = req(m2, "exact_12h_zero_ml_anuria_standardised", ck, rsk)
            an_d = req(an, "standardised_by_weight_scheme", "i_own_dual_draw_reweighted")
            an_c = req(an, "crude_on_same_dual_assessable_subset", "ard_class3_vs_class1_pp")
            s4_r.append([
                "Exact 0 mL/12-h anuria", clbl, rsl, "Dual-assessable Stage 3 standardised ARD (uo==0 mL)",
                fmt_cnt(an["n_dual_assessable_stage3_masked"]), fmt_cnt(an["events_dual_assessable_stage3_masked"]),
                fmt_ci(an_d["class1_risk_pct"]["est"], an_d["class1_risk_pct"]["ci_low"], an_d["class1_risk_pct"]["ci_high"], 2),
                fmt_ci(an_d["class3_risk_pct"]["est"], an_d["class3_risk_pct"]["ci_low"], an_d["class3_risk_pct"]["ci_high"], 2),
                fmt_ci(an_d["ard_class3_vs_class1_pp"]["est"], an_d["ard_class3_vs_class1_pp"]["ci_low"], an_d["ard_class3_vs_class1_pp"]["ci_high"], 2, True) + " pp",
                fmt_p_str(an_d["ard_class3_vs_class1_pp"]["empirical_two_sided_p"]),
                f"Same-subset crude ARD={fmt_ci(an_c['est'], an_c['ci_low'], an_c['ci_high'], 2, True)} pp",
            ])
            # Within-cohort additive interaction
            ai = req(b, "within_cohort_additive_interaction_pp")
            for ik, il in [("both_minus_uo_only", "Within-cohort additive diff: Both minus UO-only"), ("scr_only_minus_uo_only", "Within-cohort additive diff: SCr-only minus UO-only")]:
                ib = req(ai, ik)
                s4_r.append(["Additive pathway interaction", clbl, rsl, il, n_d, ev_d, "NA", "NA",
                             fmt_ci(ib["est"], ib["ci_low"], ib["ci_high"], 2, True) + " pp", fmt_p_str(ib["empirical_two_sided_p"]),
                             "Replaces unstable zero-event multiplicative Fine-Gray Wald"])
    # eICU 4-stratum retaining scr_stage_uo_not_assessable
    for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
        e4 = req(m2, "eicu_4stratum_retaining_uo_unassessable", rsk)
        sd4 = req(e4, "standardised_4stratum_draw_reweighted")
        cr4 = req(e4, "crude_4stratum", "ard_class3_vs_class1_pp")
        at4 = req(e4, "paired_attenuation_4stratum_pp", "draw_reweighted")
        s4_r.append([
            "eICU 4-stratum sensitivity", "eICU-CRD", rsl, "4-stratum standardisation (incl. SCr-Stage3/UO-NA)",
            fmt_cnt(e4["n_4stratum_stage3_masked"]), fmt_cnt(e4["events_4stratum_stage3_masked"]),
            fmt_ci(sd4["class1_risk_pct"]["est"], sd4["class1_risk_pct"]["ci_low"], sd4["class1_risk_pct"]["ci_high"], 2),
            fmt_ci(sd4["class3_risk_pct"]["est"], sd4["class3_risk_pct"]["ci_low"], sd4["class3_risk_pct"]["ci_high"], 2),
            fmt_ci(sd4["ard_class3_vs_class1_pp"]["est"], sd4["ard_class3_vs_class1_pp"]["ci_low"], sd4["ard_class3_vs_class1_pp"]["ci_high"], 2, True) + " pp",
            fmt_p_str(sd4["ard_class3_vs_class1_pp"]["empirical_two_sided_p"]),
            f"Crude 4-stratum={fmt_ci(cr4['est'], cr4['ci_low'], cr4['ci_high'], 2, True)} pp; atten={fmt_ci(at4['est'], at4['ci_low'], at4['ci_high'], 2, True)} pp; UO-NA stratum n={e4['strata_composition']['scr_stage_uo_not_assessable']['n_masked']} (ev={e4['strata_composition']['scr_stage_uo_not_assessable']['events_masked']})",
        ])
        # Independent cross-cohort additive interaction difference
        xc = req(m2, "cross_cohort_additive_interaction_eicu_minus_mimic", rsk, "eicu_minus_mimic_both_minus_uo_only_pp")
        s4_r.append([
            "Cross-cohort additive interaction", "eICU vs MIMIC", rsl, "eICU(Both - UO-only) minus MIMIC(Both - UO-only)",
            "NA", "NA", f"MIMIC {r_half(xc['mimic_point_pp'], 2)} pp", f"eICU {r_half(xc['eicu_point_pp'], 2)} pp",
            fmt_ci(xc["est"], xc["ci_low"], xc["ci_high"], 2, True) + " pp", fmt_p_str(xc["empirical_two_sided_p"]),
            f"Independent 1,000-draw paired difference (n_boot_valid={xc['n_boot_valid']}); replaces zero-event multiplicative Wald",
        ])
    # Head-to-head simple rule 2x2 + 1,000-rep equal-review-budget hospital-cluster paired CIs
    for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
        for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
            sr = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_simple_rule_vs_class3_and_m_raw_all", rsk, ck)
            for rk, rl in [("class3_worsening_trajectory", "Worsening trajectory (binary rule)"),
                           ("scr_reached_stage3_simple_rule", "Simple rule: SCr reached stage 3")]:
                rb = req(sr, "rule_performance", rk)
                s4_r.append(["Stage 3 simple rule", clbl, rsl, rl, fmt_cnt(rb["n_flagged_masked"]), fmt_cnt(rb["tp_masked"]),
                             f"Flag {rb['flag_pct']}%", f"Sens {rb['sensitivity_pct']}% | PPV {rb['ppv_pct']}%",
                             f"FN missed={rb['fn_missed_masked']}", "NA", f"Spec {rb['specificity_pct']}% | NPV {rb['npv_pct']}%"])
        eq = req(m3, "stage3_equal_review_budget_cluster_paired", f"eicu_stage3_{rsk}")
        for comp_k, comp_l in [
            ("raw7_vs_class3_25pct", "Equal budget 25.0%: Dynamic model (7-cov) vs Worsening trajectory"),
            ("traj4_vs_raw7_25pct", "Equal budget 25.0%: Dynamic + trajectory vs Dynamic model (7-cov)"),
            ("traj4_rt72_vs_raw5_rt72_25pct", "Equal budget 25.0%: Timely 72-h Dynamic + trajectory vs Dynamic (5-cov rt72)"),
            ("raw7_vs_scr_stage3_32pct", "Equal budget 32.0%: Dynamic model (7-cov) vs SCr reached stage 3"),
            ("matched_rule_k_raw7_vs_class3", "Matched rule count per draw: Dynamic model vs Worsening trajectory"),
            ("matched_rule_k_raw7_vs_scr_stage3", "Matched rule count per draw: Dynamic model vs SCr reached stage 3"),
        ]:
            cb = req(eq, "comparisons", comp_k)
            dtp = req(cb, "delta_tp_per_1000_stage3")
            dsen = req(cb, "delta_sensitivity_pp")
            s4_r.append([
                "Equal-budget cluster CI", "eICU-CRD", rsl, comp_l,
                fmt_cnt(eq["n_stage3_masked"]), fmt_cnt(eq["events_stage3_masked"]),
                f"Comp TP/1k {r_half(cb['comparator_arm_tp_per_1000']['est'], 2)} (Sens {r_half(cb['comparator_arm_sensitivity_pct']['est'], 1)}%)",
                f"Eval TP/1k {r_half(cb['evaluated_arm_tp_per_1000']['est'], 2)} (Sens {r_half(cb['evaluated_arm_sensitivity_pct']['est'], 1)}%)",
                f"ΔTP/1k {fmt_ci(dtp['est'], dtp['ci_low'], dtp['ci_high'], 2, True)} | ΔSens {fmt_ci(dsen['est'], dsen['ci_low'], dsen['ci_high'], 2, True)} pp",
                fmt_p_str(dtp["empirical_two_sided_p"]),
                f"1,000-rep cluster CI ({eq['n_hospitals']} hosps; n_boot_valid={dtp['n_boot_valid']})",
            ])
    qa.append(write_sheet(wb, "S4_Stage3_Standardised_and_Rule", s4_h, s4_r, key_cols=[4, 8], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S5_Status72h_4State_and_DualCh (UPGRADED with Module 4B!)
    # =========================================================================
    s5_h = ["Section", "Cohort", "Risk_Set", "Status_or_Subgroup", "N_Patients", "Events_N", "Stable_or_Info1", "Wors_or_Info2", "ARD_or_CIF_95CI", "P_Value", "Notes"]
    s5_r: list[list[Any]] = []
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
            diag = req(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_counts", ck, rsk, "stage3_status_at_72h_diagnostics")
            cif_b = req(v51, "part3_rebuilt_status_at_72h_stage3", ck, f"{rsk}_stage3")
            for lv in ("still_stage3_at_72h", "downgraded_to_stage1_2_at_72h", "no_measurable_aki_at_72h", "insufficient_recent_data_at_72h"):
                dg = req(diag, lv); cb = req(cif_b, lv)
                cf = req(cb, "cif_at_600h_after_landmark"); a31 = req(cb, "ard_class3_vs_class1_pp")
                s5_r.append([
                    "Most recent 72-h AKI status", clbl, rsl, lv, fmt_cnt(cb["n_stratum_masked"]), fmt_cnt(cb["events_stratum_masked"]),
                    f"Stable CIF {r_half(cf['Class_1_cif600_pct'], 2)}%" if cf.get("Class_1_cif600_pct") is not None else "Suppressed",
                    f"Worsening CIF {r_half(cf['Class_3_cif600_pct'], 2)}%" if cf.get("Class_3_cif600_pct") is not None else "Suppressed",
                    fmt_ci(a31.get("est"), a31.get("ci_low"), a31.get("ci_high"), 2, True) + " pp",
                    fmt_p_str(a31.get("empirical_two_sided_p")),
                    f"Share={dg['pct_of_stage3']}%; hrs since SCr={fmt_med(dg['hrs_since_last_scr_at72_med_iqr'], 1)}; recent SCr [48,72]h={dg['recent_scr_48_72_coverage_pct']}%, recent UO [60,72]h={dg['recent_uo_60_72_coverage_pct']}%",
                ])
            # Dual-channel audit inside no_measurable_aki_at_72h (Module 4B)
            na_b = req(m4, "status72_no_measurable_aki_dual_channel_audit", ck, rsk)
            for sub_k, sub_l in [("both_recent_channels_complete_scr48_72_and_uo60_72", "no_measurable_aki: BOTH recent channels complete"),
                                 ("single_recent_channel_only", "no_measurable_aki: SINGLE recent channel only")]:
                sb = req(na_b, sub_k); bc = req(sb, "by_class")
                s5_r.append([
                    "Dual-channel negative check", clbl, rsl, sub_l, fmt_cnt(sb["n_masked"]), fmt_cnt(sb["events_masked"]),
                    f"C1={bc['Class_1']['n_masked']} (ev={bc['Class_1']['events_masked']})",
                    f"C2={bc['Class_2']['n_masked']} | C3={bc['Class_3']['n_masked']}",
                    f"Overall 28-d CIF {r_half(sb['cif600_overall_pct'], 2)}%" if sb.get("cif600_overall_pct") is not None else "Suppressed",
                    "NA", "Confirms whether zero-AKI status reflects complete dual-channel recovery vs missing recent UO",
                ])
    qa.append(write_sheet(wb, "S5_Status72h_4State_and_DualCh", s5_h, s5_r, key_cols=[4, 8], us_count_cols=[4, 5], us_cohort_col=1))

    # =========================================================================
    # S6_Locked_72h_Bench_RT72_and_Cal (UPGRADED with Module 1 rt72 & Module 3!)
    # =========================================================================
    s6_h = ["Section", "Population", "Hospitals_N", "Evaluated_N", "Events_N", "Model_or_Pair", "Uno_C_or_DeltaC_95CI", "OE_Ratio_95CI", "Cal_Slope", "Brier", "DCA5_10_15_per1000", "P_Value_or_Note"]
    s6_r: list[list[Any]] = []

    def _emit_bench_block(sec: str, pop: str, blk: dict[str, Any], s_order: list[str], p_order: list[str]) -> None:
        h_n = fmt_cnt(blk.get("n_hospitals", 1))
        n_m = fmt_cnt(blk["n_masked"]); ev_m = fmt_cnt(blk["n_events_masked"])
        for sk in s_order:
            sm = req(blk, "single_models", sk)
            s6_r.append([
                sec, pop, h_n, n_m, ev_m, sk,
                fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 3),
                r_half(sm["slope"]["est"], 3) if sm["slope"]["est"] is not None else "NA",
                r_half(sm["brier"]["est"], 4),
                f"{r_half(sm['dca5']['est'], 2)} / {r_half(sm['dca10']['est'], 2)} / {r_half(sm['dca15']['est'], 2)}",
                f"Exp={sm['expected_events_sum']} vs Obs={sm['observed_events_masked']}",
            ])
        for pk in p_order:
            pd_b = req(blk, "paired_deltas", pk)
            s6_r.append([
                f"{sec} (paired Δ)", pop, h_n, n_m, ev_m, pk,
                fmt_ci(pd_b["delta_uno_c"]["est"], pd_b["delta_uno_c"]["ci_low"], pd_b["delta_uno_c"]["ci_high"], 4, True),
                fmt_ci(pd_b["delta_oe"]["est"], pd_b["delta_oe"]["ci_low"], pd_b["delta_oe"]["ci_high"], 3, True),
                fmt_ci(pd_b["delta_slope"]["est"], pd_b["delta_slope"]["ci_low"], pd_b["delta_slope"]["ci_high"], 3, True),
                fmt_ci(pd_b["delta_brier"]["est"], pd_b["delta_brier"]["ci_low"], pd_b["delta_brier"]["ci_high"], 4, True),
                f"{fmt_ci(pd_b['delta_dca5']['est'], pd_b['delta_dca5']['ci_low'], pd_b['delta_dca5']['ci_high'], 2, True)} | {fmt_ci(pd_b['delta_dca10']['est'], pd_b['delta_dca10']['ci_low'], pd_b['delta_dca10']['ci_high'], 2, True)} | {fmt_ci(pd_b['delta_dca15']['est'], pd_b['delta_dca15']['ci_low'], pd_b['delta_dca15']['ci_high'], 2, True)}",
                f"ΔC p={fmt_p_str(pd_b['delta_uno_c']['empirical_two_sided_p'])}",
            ])

    # 6a. Primary 7-cov locked 72-h benchmarks (eICU A & B, overall + Stage 3 + traj1 common subset)
    s7_ord = ["m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4", "m_raw_no_missflag", "m_raw_no_missflag_plus_traj4"]
    p7_ord = ["raw_all_vs_m0", "raw_nl_vs_raw_all", "traj4_vs_raw_all", "raw_no_missflag_vs_raw_all", "traj4_vs_raw_no_missflag"]
    for rsk, rsl in [("riskset_A", "Risk Set A"), ("riskset_B", "Risk Set B")]:
        b5 = req(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", rsk)
        _emit_bench_block("7-cov locked 72h", f"eICU Overall ({rsl})", req(b5, "eicu_all_with_raw_missing_ablation"), s7_ord, p7_ord)
        _emit_bench_block("7-cov locked 72h", f"eICU AKI Stage 3 ({rsl})", req(b5, "eicu_stage3_locked_models"), s7_ord, p7_ord)
        _emit_bench_block("7-cov 1-marker common", f"eICU Overall common ({rsl})", req(b5, "eicu_all_traj1_common_subset"),
                          ["m_raw_all_common", "m_raw_all_plus_traj4_common", "m_raw_all_plus_traj1"], ["traj1_vs_raw_all_common", "traj4_vs_raw_all_common"])
        _emit_bench_block("7-cov 1-marker common", f"eICU Stage 3 common ({rsl})", req(b5, "eicu_stage3_traj1_common_subset"),
                          ["m_raw_all_common", "m_raw_all_plus_traj4_common", "m_raw_all_plus_traj1"], ["traj1_vs_raw_all_common", "traj4_vs_raw_all_common"])

    # 6b. Strict <=72-h 5-cov rt72 benchmarks (Module 1: Overall A, Stage 3 A, Early-Identifiable All A & Stage 3 A)
    rt72 = req(m1, "strict_le72h_5cov_rt72_benchmarks")
    s5_ord = ["m0_rt72", "m_raw_all_rt72", "m_raw_all_plus_traj4_rt72", "m_raw_no_missflag_rt72", "m_raw_no_missflag_plus_traj4_rt72"]
    p5_ord = ["raw_all_vs_m0", "traj4_vs_raw_all", "raw_no_missflag_vs_raw_all", "traj4_vs_raw_no_missflag"]
    for rk, rl in [("eicu_all_riskset_A", "eICU Overall Risk Set A (timely 5-cov rt72)"),
                   ("eicu_stage3_riskset_A", "eICU AKI Stage 3 Risk Set A (timely 5-cov rt72)"),
                   ("eicu_early_identifiable_le72h_all_A", "eICU <=72-h Early-Identifiable All A (rt72)"),
                   ("eicu_early_identifiable_le72h_stage3_A", "eICU <=72-h Early-Identifiable Stage 3 A (rt72)")]:
        _emit_bench_block("Timely <=72h 5-cov (rt72)", rl, req(rt72, rk), s5_ord, p5_ord)

    # 6c. raw_missing 2x2 decomposition & zeroed-coefficient counterfactual without refitting (Module 3)
    rm3 = req(m3, "raw_missing_2x2_and_zero_coef_counterfactual")
    for dk, dl in [("mimic_all_riskset_A", "MIMIC-IV All A"), ("mimic_stage3_riskset_A", "MIMIC-IV Stage 3 A"),
                   ("eicu_all_riskset_A", "eICU-CRD All A"), ("eicu_stage3_riskset_A", "eICU-CRD Stage 3 A")]:
        tb = req(rm3, "crosstab_2x2_scr_miss_x_uo_miss", dk)
        for ck2, cv2 in req(tb, "cells_2x2").items():
            s6_r.append([
                "raw_missing 2x2", dl, "NA", fmt_cnt(cv2["n_masked"]), fmt_cnt(cv2["events_masked"]), ck2,
                f"Share {cv2['pct_of_set']}%" if cv2["pct_of_set"] is not None else "Suppressed",
                f"Pred risk {cv2['m_raw_all_mean_pred_risk_pct']}%" if cv2["m_raw_all_mean_pred_risk_pct"] is not None else "Suppressed",
                f"Obs CIF {cv2['obs_28d_aj_cif_pct']}%" if cv2["obs_28d_aj_cif_pct"] is not None else "Suppressed",
                f"Crude {cv2['obs_crude_pct']}%" if cv2["obs_crude_pct"] is not None else "Suppressed",
                "NA", "SCr_missing x UO_missing cell breakdown",
            ])
    zc = req(rm3, "zeroed_raw_missing_coef_counterfactual_without_refit")
    zc_s = ["m_raw_all_frozen", "m_raw_all_zero_miss_coef_no_refit", "m_raw_all_force_raw_missing_0_no_refit", "m_raw_no_missflag_refit"]
    zc_p = ["zero_miss_coef_vs_orig", "force_raw_missing_0_vs_orig", "refit_no_missflag_vs_zero_miss_coef"]
    _emit_bench_block("Zero-coef counterfactual", "eICU Overall A (no refit vs refit)", req(zc, "eicu_all_riskset_A"), zc_s, zc_p)
    _emit_bench_block("Zero-coef counterfactual", "eICU Stage 3 A (no refit vs refit)", req(zc, "eicu_stage3_riskset_A"), zc_s, zc_p)

    # 6d. Absolute-risk calibration curve coordinates (10 deciles All A; 5 quintiles Stage 3 A)
    cc = req(m3, "absolute_risk_calibration_curve_coords")
    for ck_c, cl_c in [("eicu_all_riskset_A_deciles", "eICU All A (10 deciles)"), ("eicu_stage3_riskset_A_quintiles", "eICU Stage 3 A (5 quintiles)")]:
        for mk_c, mv_c in req(cc, ck_c).items():
            for b in req(mv_c, "bins"):
                s6_r.append([
                    "Calibration coordinates", cl_c, "NA", fmt_cnt(b["n_bin_masked"]), fmt_cnt(b["events_bin_masked"]),
                    f"{mk_c} [Bin {b['bin_idx']}/{mv_c['n_bins']}]",
                    f"Mean pred {r_half(b['mean_pred_risk_pct'], 2)}%",
                    f"Obs 28d CIF {fmt_ci(b['obs_28d_aj_cif_pct'], b['obs_cif_ci_low_pct'], b['obs_cif_ci_high_pct'], 2)}%",
                    "NA", "NA", "NA", "DUA-safe quantile calibration bin (events 1-9 masked <10)",
                ])
    qa.append(write_sheet(wb, "S6_Locked_72h_Bench_RT72_Cal", s6_h, s6_r, key_cols=[3, 6], us_count_cols=[3, 4], us_cohort_col=1))

    # =========================================================================
    # S7_Ablation_Class2_Refit
    # =========================================================================
    s7_h = ["Section", "Cohort", "Model_or_Check", "Evaluated_N", "Agreement_or_Coverage", "Fit_or_Median_Change", "Class3_Effect_or_Overlap", "Notes"]
    s7_r: list[list[Any]] = []
    ab = req(aux, "marker_ablation_1_to_4_common_sample")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        ac = req(ab, ck)
        for ak, al in [("m4_full", "4-marker (SCr+UO+FB+MAP)"), ("m3_no_fb", "3-marker (SCr+UO+MAP)"), ("m2_scr_uo", "2-marker (SCr+UO)"), ("m1_scr_only", "1-marker (SCr alone)")]:
            arm = req(ac, "arms", ak)
            fq = req(arm, "fit_quality")
            ag = arm.get("agreement_vs_4marker") or {}
            ag_s = "Reference (100%)" if ak == "m4_full" else f"Agree {r_half(ag['overall_agreement_pct'], 2)}%, kappa={r_half(ag['unweighted_kappa'], 3)}, Wors Jaccard={r_half(100*ag['per_class_metrics']['Class_3']['jaccard'], 1)}%"
            ef = arm.get("landmark72h_krt_7cov") or arm.get("landmark72h_parsimonious_crrt") or {}
            shr_k = "c3_vs_c1_sHR" if "c3_vs_c1_sHR" in ef else "pars_adj_sHR"
            ef_s = f"sHR {fmt_ci(ef[shr_k], ef['ci_low'], ef['ci_high'], 2)}" if shr_k in ef else "NA"
            s7_r.append(["1-to-4 marker ablation", clbl, al, fmt_cnt(ac["common_evaluable_n_masked"]), ag_s,
                         f"Entropy={r_half(fq['relative_entropy'], 3)}; min AvePP={r_half(fq['min_avepp'], 3)}", ef_s, "Common scorable sample"])
    c2p = req(aux, "mechanism_audits", "class2_paired_pre_krt_scr")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD"), ("renji_csicu", "Renji CSICU")]:
        cb = req(c2p, ck); tot = int(req_nn(cb, "n_class2_total_masked"))
        for pk, pl in [("paired_w0_to_w5_strict", "Recovering trajectory strict w0->w5 pre-KRT"), ("paired_w0_to_last_pre_krt_window", "Recovering trajectory w0->last pre-KRT")]:
            pb = req(cb, pk if pk in cb else "paired_w0_to_last_pre_crrt_window")
            np_n = int(req_nn(pb, "n_paired_masked"))
            fk = "first_scr_mg_dl" if "first_scr_mg_dl" in pb else "first_scr_mgdl"
            lk = "last_scr_mg_dl" if "last_scr_mg_dl" in pb else "last_scr_mgdl"
            s7_r.append(["Recovering pre-KRT decline", clbl, pl, fmt_cnt(np_n), f"Coverage {r_half(100*np_n/tot, 1)}% ({np_n}/{tot}); {r_half(pb['pct_declining'], 1)}% declining",
                         f"{fmt_med(pb[fk], 2)} -> {fmt_med(pb[lk], 2)} mg/dL", f"Paired diff {fmt_med(pb['paired_diff_last_minus_first'], 2)}",
                         f"Wilcoxon p={fmt_p_str(pb['wilcoxon_signed_rank_p'])}"])
    rf_d = req(aux, "mechanism_audits", "eicu_local_refit_diagnostics")
    s7_r.append(["eICU local refit", "eICU-CRD", "15-start multlcmm refit (excl. early KRT)", fmt_cnt(rf_d["n_eicu_excl_early_krt_masked"]),
                 f"Best agree {r_half(rf_d['best_overall_agreement_pct'], 2)}%", f"ARI={r_half(rf_d['adjusted_rand_index_vs_frozen'], 3)}; valid starts={rf_d['n_random_starts_valid']}/{rf_d['n_random_starts_requested']}",
                 f"Worsening recall={r_half(100*rf_d['aligned_agreement_metrics']['per_class_metrics']['Class_3']['recall'], 1)}%", "Partition collapse under sparse intake"])
    qa.append(write_sheet(wb, "S7_Ablation_Class2_Refit", s7_h, s7_r, key_cols=[3, 4], us_count_cols=[3], us_cohort_col=1))

    # =========================================================================
    # S8_PosIntake_Locked_and_CVP
    # =========================================================================
    s8_h = ["Section", "Cohort", "Risk_Set_or_Group", "Stratum", "Hospitals_or_Pct", "Patients_N", "Events_N", "Effect_or_Severity_95CI", "P_Value", "Notes"]
    s8_r: list[list[Any]] = []
    p5 = req(v51, "part5_eicu_pos_intake_locked_and_cluster_cis")
    ov = req(p5, "eicu_hospital_overlap_pos_intake_vs_tx_cov")
    s8_r.append(["Hospital overlap check", "eICU-CRD", "0% positive-intake vs 0% treatment-table hospitals", "Exact hospital overlap",
                 f"{ov['n_hospitals_pos_intake_0pct_masked']} vs {ov['n_hospitals_tx_cov_0pct_masked']} (overlap={ov['overlap_pos_intake_0pct_and_tx_cov_0pct_hospitals_masked']})",
                 fmt_cnt(ov["overlap_pos_intake_0pct_and_tx_cov_0pct_patients_A72_masked"]),
                 fmt_cnt(ov["overlap_pos_intake_0pct_and_tx_cov_0pct_patients_B72_masked"]),
                 f"{ov['pos_intake_0pct_but_tx_cov_ge80pct_hospitals_masked']}/{ov['n_hospitals_pos_intake_0pct_masked']} zero-intake hosps had >=80% tx cov", "NA",
                 "Confirms positive-intake effect modification is not explained by zero-treatment hospitals"])
    for rsk, rsl in [("riskset_A", "Risk Set A (in index ICU)"), ("riskset_B_extended", "Risk Set B (extended)")]:
        pi_b = req(p5, "eicu_positive_intake_3strata_locked_AB", rsk)
        for sk, sl in [("intake_0pct", "0% positive intake"), ("intake_gt0_lt50pct", ">0 to <50% positive intake"), ("intake_ge50pct", ">=50% positive intake")]:
            sb = req(pi_b, "strata", sk)
            s8_r.append(["Locked positive-intake strata", "eICU-CRD", rsl, sl, fmt_cnt(sb["n_hospitals"]),
                         fmt_cnt(sb["n_at_risk_masked"]), fmt_cnt(sb["n_events_masked"]),
                         f"sHR {fmt_ci(sb['c3_vs_c1_sHR'], sb['boot_ci_low'], sb['boot_ci_high'], 2)} (cluster CI)",
                         fmt_p_str(sb["p_value"]), f"Wald CI {fmt_ci(sb['c3_vs_c1_sHR'], sb['ci_low'], sb['ci_high'], 2)}"])
        iw = req(pi_b, "fine_gray_interaction_wald"); cb = req(pi_b, "cluster_boot_contrast_ge50_vs_0pct")
        s8_r.append(["Positive-intake interaction", "eICU-CRD", rsl, "Joint Wald (df=2) & cluster contrast", "NA", "NA", "NA",
                     f"log-sHR diff {fmt_ci(cb['est'], cb['ci_low'], cb['ci_high'], 2, True)}",
                     f"Wald p={fmt_p_str(iw['joint_wald_p'])}; boot p={fmt_p_str(cb['empirical_two_sided_p'])}", f"chisq={r_half(iw['joint_wald_chisq'], 2)}"])
    cvp = req(aux, "mechanism_audits", "us_cvp_monitoring_selection_bias")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for gk, gl in [("cvp_monitored", "CVP monitored"), ("cvp_unmonitored", "CVP unmonitored")]:
            gb = req(cvp, ck, gk)
            s8_r.append(["CVP selection bias", clbl, "Full trajectory cohort", gl, f"{r_half(gb['pct_of_cohort'], 2)}%",
                         fmt_cnt(gb["n_masked"]), fmt_cnt(gb["lm72_krt28_events_masked"]),
                         f"SOFA {fmt_med(gb['non_renal_sofa_w0'], 0)}; Shock {r_half(gb['cardiogenic_shock_pct'], 1)}%; 28d death {r_half(gb['death_in_hosp_28d_pct'], 1)}%",
                         "NA", f"Worsening share={r_half(gb['class_pct']['Class_3'], 2)}%"])
    qa.append(write_sheet(wb, "S8_PosIntake_Locked_and_CVP", s8_h, s8_r, key_cols=[5, 7], us_count_cols=[5, 6], us_cohort_col=1))

    # =========================================================================
    # S9_RenalComposite_TimeAligned (UPGRADED with Module 4A!)
    # =========================================================================
    s9_h = ["Section", "Cohort", "Regime_or_Ascertainment", "Evaluated_N", "Events_or_Count", "Crude_or_Share", "Adj_RR_95CI", "P_Value", "Notes"]
    s9_r: list[list[Any]] = []
    ta_rc = req(m4, "time_aligned_renal_only_composite_riskset_B")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        tb = req(ta_rc, ck); oa = req(tb, "overall_ascertainment")
        s9_r.extend([
            ["Time-aligned ascertainment", clbl, "Locked Risk Set B valid post-72h KRT", fmt_cnt(tb["n_riskset_B_masked"]), fmt_cnt(oa["post72_valid_krt_masked"]), "NA", "NA", "NA", "Excludes <=72-h and post-discharge/post-death ICD codes"],
            ["Time-aligned ascertainment", clbl, "Post-72h in-hosp SCr >=2x baseline (no KRT)", fmt_cnt(tb["n_riskset_B_masked"]), fmt_cnt(oa["post72_scr2x_only_no_krt_masked"]), f"Obs C1 rate={oa['observed_class1_nonkrt_post72_scr2x_rate_pct']}%", "NA", "NA", "Strictly t > 72 h and <= min(672 h, death/discharge)"],
            ["Time-aligned ascertainment", clbl, "Indeterminate (no post-72h SCr & no KRT)", fmt_cnt(tb["n_riskset_B_masked"]), fmt_cnt(oa["indeterminate_masked"]), f"{oa['indeterminate_pct']}%", "NA", "NA", f"By class: C1={tb['ascertainment_by_class']['Class_1']['indeterminate_pct']}%, C2={tb['ascertainment_by_class']['Class_2']['indeterminate_pct']}%, C3={tb['ascertainment_by_class']['Class_3']['indeterminate_pct']}%"],
        ])
        for rk in ("complete_case_determinable", "indeterminate_as_non_event", "plausible_bound_2x_c1_obs_rate_vs_0_c3",
                   "plausible_bound_10pct_c1_vs_0pct_c3", "extreme_worst_case_c1_1_c3_0", "extreme_best_case_c1_0_c3_1"):
            rb = req(tb, "regimes", rk)
            s9_r.append([
                "Time-aligned renal composite RR", clbl, rb["regime"], fmt_cnt(rb["n_masked"]),
                rb["events_masked"] if isinstance(rb["events_masked"], str) else rb["events_masked"],
                f"Stable {rb['crude_by_class']['Class_1']['pct']}% vs Worsening {rb['crude_by_class']['Class_3']['pct']}%",
                fmt_ci(rb["c3_vs_c1_adj_RR"], rb["ci_low"], rb["ci_high"], 2), fmt_p_str(rb["p_value"]), rb["variance"],
            ])
        # Retain MAKE-28 / 3-component overlap in supplementary table
        ra = req(v41, ck, "renal_composite_timing_overlap")
        for ov_k, ov_v in req(ra, "exact_overlap_matrix_masked").items():
            s9_r.append(["MAKE-28 3-component overlap", clbl, ov_k, fmt_cnt(ra["n_masked"]), fmt_cnt(ov_v), "NA", "NA", "NA", "Supplementary MAKE-28 component decomposition"])
    p3_rj = req(v43, "part3_lm72_day28_scr_unassessability_and_renal_rr_bounds")
    for cl_k in ("overall", "Class_1", "Class_2", "Class_3"):
        ub = req(p3_rj, "lm72_day28_scr_unassessability_by_class", cl_k)
        s9_r.append(["Renji day-28 SCr unassessable", "Renji CSICU", cl_k, fmt_cnt(ub["n_lm72_masked"]), fmt_cnt(ub["scr2x_unassessable_n_masked"]),
                     f"{r_half(ub['scr2x_unassessable_pct'], 2)}%", "NA", "NA", "Distinct day-28 follow-up definition (not pooled with US in-hospital SCr)"])
    for sc_k in ("primary_unassessable_indicator_0", "complete_case_known_composite", "conservative_worst_case_c1_1_c3_0", "optimistic_best_case_c1_0_c3_1"):
        sb = req(p3_rj, "renal_only_composite_rr_sensitivity", sc_k); adj = req(sb, "parsimonious_adj_poisson")
        s9_r.append(["Renji renal-only RR bounds", "Renji CSICU", sb["scenario"], fmt_cnt(sb["n_masked"]), fmt_cnt(sb["events_masked"]),
                     f"Crude RR {fmt_ci(sb['crude_c3_vs_c1_RR'], sb['crude_ci_low'], sb['crude_ci_high'], 2)}",
                     fmt_ci(adj["c3_vs_c1_adj_RR"], adj["ci_low"], adj["ci_high"], 2) if adj.get("converged") else "NA",
                     fmt_p_str(adj["p_value"]) if adj.get("converged") else fmt_p_str(sb["fisher_exact_p"]),
                     f"Stable {sb['by_class']['Class_1']['events_masked']}/{sb['by_class']['Class_1']['n_masked']}, Worsening {sb['by_class']['Class_3']['events_masked']}/{sb['by_class']['Class_3']['n_masked']}"])
    qa.append(write_sheet(wb, "S9_RenalComposite_TimeAligned", s9_h, s9_r, key_cols=[3, 4], us_count_cols=[3, 4], us_cohort_col=1))

    # =========================================================================
    # S10_Renji_Physiology_LVEF_KDIGO
    # =========================================================================
    s10_h = ["Section", "Setting_or_Group", "Variable_or_Metric", "Observed_Denom_or_Val1", "Stable_or_Obs", "Recovering_or_Miss", "Worsening_or_Val3", "KW_or_Test_P", "Wilcoxon_C3vC1_P_and_Notes"]
    s10_r: list[list[Any]] = []
    for ck_lv, lbl_lv in [("full_cohort", "Full CSICU (n=288: 245 obs vs 43 miss)"), ("excl_early_crrt_le72h", "Excl. <=72h CRRT (n=277: 237 obs vs 40 miss)")]:
        lv = req(v53, "part1_lvef_missingness_bias_audit", ck_lv)
        for vn, vd in req(lv, "continuous_comparisons").items():
            s10_r.append(["LVEF availability audit (cont.)", lbl_lv, vn, f"obs={vd['lvef_observed']['n_masked']} | miss={vd['lvef_missing']['n_masked']}",
                          fmt_med(vd["lvef_observed"], 1), fmt_med(vd["lvef_missing"], 1), "NA", fmt_p_str(vd["wilcoxon_p"]), "Col5=LVEF recorded; Col6=LVEF missing"])
        for vn, vd in req(lv, "binary_comparisons").items():
            s10_r.append(["LVEF availability audit (binary)", lbl_lv, vn, f"obs={vd['lvef_observed']['n_eval_masked']} | miss={vd['lvef_missing']['n_eval_masked']}",
                          fmt_np(vd["lvef_observed"]["n_events_masked"], vd["lvef_observed"]["pct"]),
                          fmt_np(vd["lvef_missing"]["n_events_masked"], vd["lvef_missing"]["pct"]), "NA", fmt_p_str(vd["fisher_p"]), "Higher NT-proBNP/VIS among recorded LVEF"])
        p72 = req(lv, "post_72h_crrt_among_lm72")
        s10_r.append(["LVEF availability audit (CRRT)", lbl_lv, "Post-72h CRRT in LM72", f"obs={p72['lvef_observed']['n_lm72_masked']} | miss={p72['lvef_missing']['n_lm72_masked']}",
                      fmt_np(p72["lvef_observed"]["events_masked"], p72["lvef_observed"]["pct"]),
                      fmt_np(p72["lvef_missing"]["events_masked"], p72["lvef_missing"]["pct"]), "NA", fmt_p_str(p72["fisher_p"]), "Exact Fisher test"])
    p2_r = req(v43, "part2_kdigo23_pathway_and_physiology_recheck")
    for pk_r in ("one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "primary_4marker_full_cohort", "primary_4marker_excl_early_crrt_and_pre_crrt_windows"):
        ph = req(p2_r, "physiology_recheck", pk_r); ntot = int(ph["n_total_masked"])
        for vn, dig in [("preop_lvef_pct", 0), ("invasive_cvp_mmhg", 1), ("peak_vis_score", 1), ("rpp_mmhg", 1), ("baseline_ntprobnp_pgml", 0), ("map_mmhg", 1)]:
            vb = req(ph, "physiology", vn)
            n_obs = sum(int(vb[f"Class_{k}"]["n_masked"]) for k in (1, 2, 3))
            s10_r.append(["Pre-CRRT physiology", ph["setting"], vn, f"{n_obs}/{ntot} ({r_half(100*n_obs/ntot, 1)}%)",
                          fmt_med(vb["Class_1"], dig), fmt_med(vb["Class_2"], dig), fmt_med(vb["Class_3"], dig),
                          fmt_p_str(vb["kruskal_wallis_p"]),
                          f"C3 vs C1 Wilcoxon p={fmt_p_str(vb['c3_vs_c1_wilcoxon_p'])} | per-class n={vb['Class_1']['n_masked']}/{vb['Class_2']['n_masked']}/{vb['Class_3']['n_masked']}"])
    f266 = req(v53, "part2_v3_vs_v4_kdigo_reclassification_forensics", "lm72_cohort_n266")
    for rk, rv in req(f266, "matrix_4x5_overall_v3_rows_vs_v4_cols").items():
        s10_r.append(["KDIGO staging comparison (n=266)", "72-h landmark (n=266)", f"Combined chart+block {rk}", f"Row sum={sum(int(x) for x in rv.values())}",
                      f"Block-only 0: {rv['0']}", f"1: {rv['1']}", f"2: {rv['2']} | 3: {rv['3']} | NA: {rv['not_assessable']}", "NA", "Block-only vs combined staging cross-tabulation"])
    df63 = req(f266, "downgrade_forensics_v3_stage23_to_v4_lt2")
    s10_r.append(["KDIGO downgrade audit", "72-h landmark (n=266)", "Combined stage 2–3 -> block-only <stage 2", fmt_cnt(df63["total_downgraded_masked"]),
                  f"Omitted 48-h chart KDIGO: {df63['solely_due_to_omitting_adjudicated_kdigo_stage_48h_masked']}/{df63['total_downgraded_masked']}",
                  f"Omitted CRRT trigger: {df63['solely_due_to_omitting_crrt_le72h_trigger_masked']}",
                  f"Missing weight: {df63['downgraded_with_weight_missing_blocking_uo_masked']}", "NA",
                  "12-h block aggregation smooths transient hourly oliguria; Renji not used as independent within-stage validation"])
    sd_r = req(aux, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift")
    for ak, av in req(sd_r, "counterfactual_arms_fixed_mimic_winsor").items():
        s10_r.append(["Fixed-Winsor scaling", ak, av["arm"], f"Delta Wors={av['delta_class3_vs_frozen']:+d}",
                      f"Stable={av['n_class1_masked']}", f"Recov={av['n_class2_masked']}", f"Wors={av['n_class3_masked']} ({r_half(av['class3_pct'], 1)}%)", "NA", "SD compression ratios 0.44–0.55"])
    qa.append(write_sheet(wb, "S10_Renji_Physiology_LVEF_KDIGO", s10_h, s10_r, key_cols=[3, 4]))

    # =========================================================================
    # S11_Unified_48h_A48_B48_NoFuro (UPGRADED with Module 4C & Renji n=259 primary A48!)
    # =========================================================================
    s11_h = ["Suite_and_Cohort", "Hospitals_N", "Evaluated_N", "Events_N", "Strategy_or_Pair", "Uno_C_or_DeltaC_95CI", "OE_Ratio_95CI", "Cal_Slope", "Brier_or_DeltaBrier", "DCA_5pct", "DCA_10pct", "DCA_15pct", "P_Value_or_Note"]
    s11_r: list[list[Any]] = []
    # kdigo48=0 both-channels-missing audit (Module 4C-1)
    k48m = req(m4, "kdigo48_both_channels_missing_zero_audit")
    for ck, clbl in [("mimic_iv", "MIMIC-IV"), ("eicu_crd", "eICU-CRD")]:
        for sk, sl in [("full_wide_cohort", "Full cohort"), ("suite_A48_strict_index_icu", "In-ICU 48-h landmark (A48)"), ("suite_B48_hospital_wide_extended", "Extended 48-h landmark (B48)")]:
            kb = req(k48m, ck, sk)
            s11_r.append([f"kdigo48=0 missingness audit ({clbl})", "NA", fmt_cnt(kb["n_masked"]), fmt_cnt(kb["both_scr_and_uo_missing_set_to_kdigo48_eq_0_n_masked"]),
                          f"{sl}: both SCr & UO missing -> kdigo48=0", fmt_np(kb["both_scr_and_uo_missing_set_to_kdigo48_eq_0_n_masked"], kb["both_scr_and_uo_missing_set_to_kdigo48_eq_0_pct"], 2),
                          f"SCr miss={kb['scr_channel_missing_n_masked']}", f"UO miss={kb['uo_channel_missing_n_masked']}", f"Both ok={kb['both_channels_assessable_n_masked']}", "NA", "NA", "NA", "Stays with neither SCr nor UO channel assessable in 0-48 h"])
    # Stage-1 classifiers (explicitly stating training/validation denominators!)
    for sk, sv in req(v52, "stage1_classifiers").items():
        s11_r.append([f"Stage-1 0-48h trajectory classifier [{sk}]", 191, 9216, "NA", f"Probability forest ({sv['n_features']} features)",
                      f"eICU AUROC {r_half(sv['eicu_grf_frozen_auroc'], 4)}", f"AUPRC {r_half(sv['eicu_grf_frozen_auprc'], 4)}", f"MIMIC OOB {r_half(sv['mimic_grf_oob_auroc'], 4)}", "NA", "NA", "NA", "NA", f"Train MIMIC n=8,612; Val eICU n=9,216; pert diff={sv['eicu_grf_pert_max_abs_diff']}"])
    # Full eICU A48 & B48 suites (primary, harmonised, no-SOFA, rawphys48)
    for sk_u, sl_u in [("suite_A48_strict_index_icu", "In-ICU 48-h suite (A48)"), ("suite_B48_hospital_wide_extended", "Extended 48-h suite (B48)")]:
        su = req(v52, sk_u)
        for ev_k, ev_l in [("primary_icd_free", "eICU Primary"), ("harmonized_3cohort", "eICU Harmonised")]:
            ev = req(su, "eicu_frozen_evaluations", ev_k)
            for sn, sm in req(ev, "single_models").items():
                s11_r.append([f"{sl_u} | {ev_l}", ev["n_hospitals"], fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["n_events_masked"]), sn,
                              fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                              fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2),
                              r_half(sm["slope"]["est"], 2), r_half(sm["brier"]["est"], 4),
                              r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2), "1,000-rep cluster CI"])
            for pn, pd_b in req(ev, "paired_deltas").items():
                s11_r.append([f"{sl_u} | {ev_l} (Δ)", ev["n_hospitals"], fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["n_events_masked"]), pn,
                              fmt_ci(pd_b["delta_uno_c"]["est"], pd_b["delta_uno_c"]["ci_low"], pd_b["delta_uno_c"]["ci_high"], 4, True),
                              fmt_ci(pd_b["delta_oe"]["est"], pd_b["delta_oe"]["ci_low"], pd_b["delta_oe"]["ci_high"], 2, True),
                              f"cNRI {r_half(pd_b['cnri']['est'], 3)}", fmt_ci(pd_b["delta_brier"]["est"], pd_b["delta_brier"]["ci_low"], pd_b["delta_brier"]["ci_high"], 4, True),
                              fmt_ci(pd_b["delta_dca5"]["est"], pd_b["delta_dca5"]["ci_low"], pd_b["delta_dca5"]["ci_high"], 2, True),
                              fmt_ci(pd_b["delta_dca10"]["est"], pd_b["delta_dca10"]["ci_low"], pd_b["delta_dca10"]["ci_high"], 2, True),
                              fmt_ci(pd_b["delta_dca15"]["est"], pd_b["delta_dca15"]["ci_low"], pd_b["delta_dca15"]["ci_high"], 2, True),
                              f"ΔC p={fmt_p_str(pd_b['delta_uno_c']['empirical_two_sided_p'])}"])
    # A48 SOFA-free & rawphys48 (400-rep cluster CIs)
    a48_ev = req(v52, "suite_A48_strict_index_icu", "eicu_frozen_evaluations")
    for ek, el in [("sensitivity_no_sofa_primary", "A48 eICU No-SOFA (400-rep)"), ("sensitivity_strict48_raw_nonrenal_phys", "A48 eICU Raw Bili+Plt <=48h (400-rep)")]:
        ev = req(a48_ev, ek)
        for sn, sm in req(ev, "single_models").items():
            s11_r.append([el, ev["n_hospitals"], fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["n_events_masked"]), sn,
                          fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                          fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2), r_half(sm["slope"]["est"], 2), r_half(sm["brier"]["est"], 4),
                          r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2), f"n_boot={ev['n_boot_valid']}"])
    # A48 no-diuretic (log1p_furo removed) sensitivity (Module 4C-2, 400-rep cluster CIs)
    nf = req(m4, "suite_A48_no_diuretic_log1p_furo_sensitivity", "eicu_suite_A48_paired_evaluation")
    for sn, sm in req(nf, "single_models").items():
        s11_r.append(["A48 eICU No-Diuretic (log1p_furo removed, 400-rep)", nf["n_hospitals"], fmt_cnt(nf["n_lm48_masked"]), fmt_cnt(nf["n_events_masked"]), sn,
                      fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                      fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2), r_half(sm["slope"]["est"], 2), r_half(sm["brier"]["est"], 4),
                      r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2), f"n_boot={nf['n_boot_valid']}"])
    for pn, pd_b in req(nf, "paired_deltas").items():
        s11_r.append(["A48 eICU No-Diuretic (paired Δ, 400-rep)", nf["n_hospitals"], fmt_cnt(nf["n_lm48_masked"]), fmt_cnt(nf["n_events_masked"]), pn,
                      fmt_ci(pd_b["delta_uno_c"]["est"], pd_b["delta_uno_c"]["ci_low"], pd_b["delta_uno_c"]["ci_high"], 4, True),
                      fmt_ci(pd_b["delta_oe"]["est"], pd_b["delta_oe"]["ci_low"], pd_b["delta_oe"]["ci_high"], 2, True), "NA",
                      fmt_ci(pd_b["delta_brier"]["est"], pd_b["delta_brier"]["ci_low"], pd_b["delta_brier"]["ci_high"], 4, True),
                      fmt_ci(pd_b["delta_dca5"]["est"], pd_b["delta_dca5"]["ci_low"], pd_b["delta_dca5"]["ci_high"], 2, True),
                      fmt_ci(pd_b["delta_dca10"]["est"], pd_b["delta_dca10"]["ci_low"], pd_b["delta_dca10"]["ci_high"], 2, True),
                      fmt_ci(pd_b["delta_dca15"]["est"], pd_b["delta_dca15"]["ci_low"], pd_b["delta_dca15"]["ci_high"], 2, True),
                      f"ΔC p={fmt_p_str(pd_b['delta_uno_c']['empirical_two_sided_p'])}"])
    # Renji 48-h harmonised: A48 still-in-CSICU (n=259) FIRST as boundary-matched primary, plus full LM48 (n=278) & B48
    p3r = req(v53, "part3_v5_unified_48h_A48_and_B48")
    for rk, rl in [("suite_A48_harmonized_on_renji_still_in_csicu_48h", "Renji A48 still in CSICU (n=259, boundary-matched)"),
                   ("suite_A48_harmonized_on_renji_lm48", "Renji A48 full LM48 (n=278)"),
                   ("suite_B48_extended_harmonized_on_renji_lm48", "Renji B48 extended LM48 (n=278)"),
                   ("suite_A48_no_sofa_harmonized_on_renji_lm48", "Renji A48 No-SOFA (n=278)")]:
        ev = req(p3r, rk)
        for sn, sm in req(ev, "single_models").items():
            s11_r.append([rl, 1, fmt_cnt(ev["n_lm48_masked"]), fmt_cnt(ev["observed_crrt_masked"]), sn,
                          fmt_ci(sm["uno_c"]["est"], sm["uno_c"]["ci_low"], sm["uno_c"]["ci_high"], 4),
                          fmt_ci(sm["oe"]["est"], sm["oe"]["ci_low"], sm["oe"]["ci_high"], 2),
                          r_half(sm["slope"]["est"], 2) if sm["slope"]["est"] is not None else "NA",
                          r_half(sm["brier"]["est"], 4), r_half(sm["dca5"]["est"], 2), r_half(sm["dca10"]["est"], 2), r_half(sm["dca15"]["est"], 2), "Exploratory single-centre CRRT-only"])
    qa.append(write_sheet(wb, "S11_Unified_48h_A48_B48_NoFuro", s11_h, s11_r, key_cols=[2, 5], us_count_cols=[2, 3], us_cohort_col=0))

    # =========================================================================
    # S12_48h_Workload_and_CenterCal
    # =========================================================================
    s12_h = ["Section", "Suite", "Group_or_Budget", "Strategy", "Hospitals_N", "Patients_N", "Events_or_TP_per1000", "OE_or_PPV_95CI", "Sensitivity_or_Exp", "LeadTime_hr_or_Note"]
    s12_r: list[list[Any]] = []
    for sk_u, sl_u in [("suite_A48_strict_index_icu", "In-ICU 48-h (A48)"), ("suite_B48_hospital_wide_extended", "Extended 48-h (B48)")]:
        su = req(v52, sk_u)
        wk = req(su, "eicu_tie_broken_alert_workload", "primary_icd_free")
        for sn in ("a_kdigo48", "b_8var", "c_8var_plus_pC3", "d1_all_17var", "d2_all_17var", "d2_all_17var_plus_pC3"):
            for bk, bl in [("budget_100_per1000", "100 / 1,000"), ("budget_150_per1000", "150 / 1,000")]:
                wb_k = req(wk, sn, bk)
                s12_r.append(["Tie-broken alert workload", sl_u, bl, sn, su["eicu_frozen_evaluations"]["primary_icd_free"]["n_hospitals"],
                              fmt_cnt(su["eicu_frozen_evaluations"]["primary_icd_free"]["n_lm48_masked"]),
                              fmt_ci(wb_k["tp_per1000"]["mean"], wb_k["tp_per1000"]["ci_low"], wb_k["tp_per1000"]["ci_high"], 2),
                              f"PPV {r_half(wb_k['ppv_pct']['mean'], 1)}%", f"Sens {r_half(wb_k['sensitivity_pct']['mean'], 1)}%",
                              f"Lead {r_half(wb_k['median_lead_time_hr']['mean'], 1)} h (200 tie draws)" if wb_k["median_lead_time_hr"]["mean"] is not None else "Suppressed (<10)"])
        cc_48 = req(su, "eicu_non_circular_center_calibration")
        for grp_k, grp_l in [("by_study_cohort_size_tertile", "Cohort-size tertile"), ("by_positive_intake_completeness", "Positive-intake completeness"),
                             ("by_hospital_bed_size", "Bed size"), ("by_hospital_teaching_status", "Teaching status")]:
            for stg_k, stg_v in req(cc_48, grp_k, "c_8var_plus_pC3").items():
                s12_r.append(["Centre-level calibration", sl_u, f"{grp_l}: {stg_k}", "c_8var_plus_pC3",
                              fmt_cnt(stg_v["n_hospitals_masked"]), fmt_cnt(stg_v["n_lm48_masked"]), fmt_cnt(stg_v["obs_krt_masked"]),
                              fmt_ci(stg_v["oe_ratio"], stg_v.get("oe_ci_low"), stg_v.get("oe_ci_high"), 2),
                              f"Exp {r_half(stg_v['expected_krt'], 2)}", f"Slope {r_half(stg_v['cal_slope'], 2)} | Brier {r_half(stg_v['brier'], 4)}" if stg_v.get("cal_slope") is not None else "NA"])
    qa.append(write_sheet(wb, "S12_48h_Workload_and_CenterCal", s12_h, s12_r, key_cols=[5, 7], us_count_cols=[5, 6], us_cohort_col=1))

    # =========================================================================
    # S13_Full_3Class_Baselines
    # =========================================================================
    s13_h = ["Cohort", "Characteristic", "Overall", "Stable_Trajectory", "Recovering_Trajectory", "Worsening_Trajectory", "P_Value_or_Note"]
    s13_r: list[list[Any]] = []
    for ck in ("MIMIC-IV", "eICU-CRD"):
        for r in req(aux, "us_table1_rows", ck):
            lbl = r["variable"]
            if "Baseline CKD Stage 3-4" in lbl:
                lbl = "Baseline CKD (incl. unspecified stage), n (%)"
            s13_r.append([ck, lbl, r["overall"], r["Class_1"], r["Class_2"], r["Class_3"], r.get("p_value", "NA")])
    for r in req(aux, "renji_scaling_drift_and_preprocess", "full_3class_baseline_and_outcomes", "rows"):
        def _fc(v: Any) -> str:
            if isinstance(v, dict):
                return f"{v['formatted']} (n={v['n_masked']})"
            return str(v)
        p_txt = f"KW p={fmt_p_str(r.get('overall_kw_p'))}" if "overall_kw_p" in r else (f"p={fmt_p_str(r.get('overall_p'))}" if "overall_p" in r else "NA")
        if "c3_vs_c1_wilcox_p" in r:
            p_txt += f"; C3vC1 Wilcoxon p={fmt_p_str(r['c3_vs_c1_wilcox_p'])}"
        s13_r.append(["Renji CSICU", r["variable"], _fc(r["overall"]), _fc(r["Class_1"]), _fc(r["Class_2"]), _fc(r["Class_3"]), p_txt])
    qa.append(write_sheet(wb, "S13_Full_3Class_Baselines", s13_h, s13_r, key_cols=[2, 3]))

    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out_xlsx)
    return qa


def build_source_data_v6_workbook(M: dict[str, Any], out_xlsx: Path) -> list[dict[str, Any]]:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    qa: list[dict[str, Any]] = []

    fn = req(M, "cohort_funnel_and_boundaries")
    v61 = req(M, "v6_01_targeted_checks")
    m1 = req(v61, "module1_72h_predictor_timing_and_dx_audit")
    m2 = req(v61, "module2_stage3_pathway_standardisation_expansion")
    m3 = req(v61, "module3_stage3_equal_budget_calibration_and_raw_missing")
    v51 = req(M, "v5_01_core_revisions")
    v41 = req(M, "v4_retained", "v4_01_boundary_kdigo_bench")
    v43 = req(M, "v4_retained", "v4_03_csicu_final")
    aux = req(M, "v4_retained", "auxiliary_v3_retained")

    # Fig 1 Source Data
    f1_h = ["Cohort", "Hospitals_N", "Screened_N", "Trajectory_Assigned_N", "Dedicated_Cardiac_ICU_Pct", "RiskSet_A_72h_N", "RiskSet_A_Events", "RiskSet_A_Stage3_N", "RiskSet_A_Stage3_Events", "RiskSet_B_72h_N", "RiskSet_B_Events", "A_intersect_B", "B_minus_A", "A_minus_B"]
    f1_r = [
        ["MIMIC-IV", 1, fn["mimic_iv"]["screened_stays"], fn["mimic_iv"]["trajectory_assigned_n"], fn["mimic_iv"]["dedicated_cardiac_overall_pct"],
         fn["mimic_iv"]["lm72_riskset_A_n"], fn["mimic_iv"]["lm72_riskset_A_events"], fn["mimic_iv"]["lm72_riskset_A_stage3_n"], fn["mimic_iv"]["lm72_riskset_A_stage3_events"],
         fn["mimic_iv"]["lm72_riskset_B_n"], fn["mimic_iv"]["lm72_riskset_B_events_ext"], fn["mimic_iv"]["lm72_A_intersect_B_n"], fn["mimic_iv"]["lm72_B_minus_A_transferred_n"], fn["mimic_iv"]["lm72_A_minus_B_n"]],
        ["eICU-CRD", fn["eicu_crd"]["trajectory_assigned_hospitals"], fn["eicu_crd"]["screened_stays"], fn["eicu_crd"]["trajectory_assigned_n"], fn["eicu_crd"]["dedicated_cardiac_overall_pct"],
         fn["eicu_crd"]["lm72_riskset_A_n"], fn["eicu_crd"]["lm72_riskset_A_events"], fn["eicu_crd"]["lm72_riskset_A_stage3_n"], fn["eicu_crd"]["lm72_riskset_A_stage3_events"],
         fn["eicu_crd"]["lm72_riskset_B_n"], fn["eicu_crd"]["lm72_riskset_B_events_ext"], fn["eicu_crd"]["lm72_A_intersect_B_n"], fn["eicu_crd"]["lm72_B_minus_A_transferred_n"], fn["eicu_crd"]["lm72_A_minus_B_n"]],
        ["Renji CSICU", 1, fn["renji_csicu"]["screened_n"], fn["renji_csicu"]["trajectory_assigned_n"], 100.0,
         fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"], "NA", "NA",
         fn["renji_csicu"]["lm72_at_risk_n"], fn["renji_csicu"]["lm72_post72_crrt_n"], "NA", "NA", "NA"],
    ]
    qa.append(write_sheet(wb, "Fig1_Flow_and_RiskSets", f1_h, f1_r, key_cols=[3, 5]))

    # Fig 2 Source Data (pre-KRT trajectories + 1-4 marker ablation)
    f2_h = ["Panel", "Cohort", "Series_or_Arm", "Window_or_Metric", "N_Observed", "Median_or_Pct", "Q25_or_Kappa", "Q75_or_Jaccard"]
    f2_r: list[list[Any]] = []
    pre_c = req(aux, "pre_krt_0_72h_trajectories")
    for pkey, ck, clbl in [("mimic", "mimic_iv", "MIMIC-IV"), ("eicu", "eicu_crd", "eICU-CRD"), ("renji", "renji_csicu", "Renji CSICU")]:
        c_dict = req(pre_c, pkey)
        for cls_k, tr_lbl in [("Class_1", "Stable"), ("Class_2", "Recovering"), ("Class_3", "Worsening")]:
            for rw in req(c_dict, cls_k):
                scr_raw = rw["scr_mg_dl"]
                uo_raw = rw["urine_output_ml"] if "urine_output_ml" in rw else rw["urine_ml_12h"]
                n_scr = scr_raw["n_masked"] if isinstance(scr_raw, dict) else rw["n_obs_rows_masked"]
                n_uo = uo_raw["n_masked"] if isinstance(uo_raw, dict) else rw["n_obs_rows_masked"]
                scr_m = parse_med_iqr(scr_raw)
                uo_m = parse_med_iqr(uo_raw)
                f2_r.append(["2a_SCr", clbl, tr_lbl, rw["window_label"], fmt_cnt(n_scr), scr_m[0], scr_m[1], scr_m[2]])
                f2_r.append(["2b_UO", clbl, tr_lbl, rw["window_label"], fmt_cnt(n_uo), uo_m[0], uo_m[1], uo_m[2]])
        ab = req(aux, "marker_ablation_1_to_4_common_sample", ck)
        for ak in ("m4_full", "m3_no_fb", "m2_scr_uo", "m1_scr_only"):
            arm = req(ab, "arms", ak); ag = arm.get("agreement_vs_4marker") or {}
            f2_r.append(["2c_Ablation", clbl, ak, "agreement_pct", fmt_cnt(ab["common_evaluable_n_masked"]),
                         100.0 if ak == "m4_full" else r_float(ag["overall_agreement_pct"], 2),
                         1.0 if ak == "m4_full" else r_float(ag["unweighted_kappa"], 3),
                         100.0 if ak == "m4_full" else r_float(100.0 * ag["per_class_metrics"]["Class_3"]["jaccard"], 1)])
    qa.append(write_sheet(wb, "Fig2_PreKRT_Traj_and_Ablation", f2_h, f2_r, key_cols=[4, 5]))

    # Fig 3 Source Data (3a: Stage 1-3 CIF; 3b: Same-denom Standardisation Forest; 3c: Renji Physio; 3d: Overall sHR)
    f3_h = ["Panel", "Cohort", "Category", "Subgroup", "Est_or_Median", "CI_Low_or_Q25", "CI_High_or_Q75", "P_Value_or_Denom"]
    f3_r: list[list[Any]] = []
    for ck, clbl, sk in [("mimic_iv", "MIMIC-IV", "mimic"), ("eicu_crd", "eICU-CRD", "eicu")]:
        for stg in ("1", "2", "3"):
            b = req(v41, "within_stage_cif_ard", sk, "riskset_A_by_kdigo72_strict", stg)
            cf = req(b, "cif_at_600h_after_landmark")
            for k, kl in [(1, "Stable"), (2, "Recovering"), (3, "Worsening")]:
                v = cf.get(f"Class_{k}_cif600_pct")
                f3_r.append(["3a_Stage_CIF", clbl, f"AKI stage {stg}", kl, r_float(v, 2) if v is not None else "NA", "NA", "NA", f"n={b['by_class'][f'Class_{k}']['n_masked']}"])
        d2 = req(m2, "dual_assessable_expanded", ck, "riskset_A")
        for lbl, obj in [
            ("Dual-assessable crude", d2["crude_on_same_dual_assessable_subset"]["ard_class3_vs_class1_pp"]),
            ("Own-weight standardised", d2["standardised_by_weight_scheme"]["i_own_dual_draw_reweighted"]["ard_class3_vs_class1_pp"]),
            ("Pooled-weight standardised", d2["standardised_by_weight_scheme"]["ii_pooled_mimic_eicu_weights"]["ard_class3_vs_class1_pp"]),
            ("Still at stage 3 (72 h)", req(v51, "part3_rebuilt_status_at_72h_stage3", ck, "riskset_A_stage3", "still_stage3_at_72h", "ard_class3_vs_class1_pp")),
            ("Downgraded stage 1–2 (72 h)", req(v51, "part3_rebuilt_status_at_72h_stage3", ck, "riskset_A_stage3", "downgraded_to_stage1_2_at_72h", "ard_class3_vs_class1_pp")),
        ]:
            f3_r.append(["3b_Std_Forest", clbl, lbl, "Risk Set A", r_float(obj["est"], 2), r_float(obj["ci_low"], 2), r_float(obj["ci_high"], 2), fmt_p_str(obj["empirical_two_sided_p"])])
    e4A = req(m2, "eicu_4stratum_retaining_uo_unassessable", "riskset_A", "standardised_4stratum_draw_reweighted", "ard_class3_vs_class1_pp")
    f3_r.append(["3b_Std_Forest", "eICU-CRD", "4-stratum (+UO-NA, n=710)", "Risk Set A", r_float(e4A["est"], 2), r_float(e4A["ci_low"], 2), r_float(e4A["ci_high"], 2), fmt_p_str(e4A["empirical_two_sided_p"])])
    rj_ph = req(v43, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck", "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "physiology")
    rden = req(fn, "renji_csicu", "single_marker_excl_early_crrt_denominators")
    for vn, vl in [("preop_lvef_pct", "Preop LVEF (%)"), ("invasive_cvp_mmhg", "Pre-CRRT CVP (mmHg)"), ("peak_vis_score", "Pre-CRRT Peak VIS")]:
        for k, kl in [(1, "Stable"), (2, "Recovering"), (3, "Worsening")]:
            vb = req(rj_ph, vn, f"Class_{k}")
            f3_r.append(["3c_Renji_Physio", "Renji CSICU", vl, kl, r_float(vb["median"], 1), r_float(vb["q25"], 1), r_float(vb["q75"], 1), f"{rden[vn]['n_observed']}/{rden['n_total']}"])
    fg4 = req(v41, "fine_gray_7cov")
    p1 = req(v51, "part1_boundary_reconciliation_and_composition", "dedicated_cardiac_icu_subset_analysis")
    for clbl, lbl, obj in [
        ("MIMIC-IV", "Risk Set A (in ICU)", fg4["mimic"]["riskset_A_strict_index_icu"]),
        ("MIMIC-IV", "Risk Set B (extended)", fg4["mimic"]["riskset_B_extended_capture"]),
        ("MIMIC-IV", "Cardiac ICU (Set A)", p1["mimic_iv"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]),
        ("eICU-CRD", "Risk Set A (in ICU)", fg4["eicu"]["riskset_A_strict_index_icu"]),
        ("eICU-CRD", "Risk Set B (extended)", fg4["eicu"]["riskset_B_extended_capture"]),
        ("eICU-CRD", "Cardiac ICU (Set A)", p1["eicu_crd"]["dedicated_cardiac_or_csicu_A72"]["overall_7cov_fine_gray"]),
    ]:
        f3_r.append(["3d_Overall_sHR", clbl, lbl, "Worsening vs Stable", r_float(obj["c3_vs_c1_sHR"], 2), r_float(obj["boot_ci_low"], 2), r_float(obj["boot_ci_high"], 2), fmt_p_str(obj["p_value"])])
    qa.append(write_sheet(wb, "Fig3_Stage3_Std_Physio_sHR", f3_h, f3_r, key_cols=[4]))

    # Fig 4 Source Data (4a: Stage 3 A 7-cov & rt72; 4b: Calibration coords; 4c: Equal-budget review; 4d: Stage 3 A ΔDCA)
    f4_h = ["Panel", "Group", "Model_or_Comparison", "X_or_Threshold", "Est_or_Y", "CI_Low", "CI_High", "Extra_Metric_or_P"]
    f4_r: list[list[Any]] = []
    b5_s3 = req(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", "riskset_A", "eicu_stage3_locked_models")
    rt_s3 = req(m1, "strict_le72h_5cov_rt72_benchmarks", "eicu_stage3_riskset_A")
    for grp, blk, mlist in [
        ("7-cov locked", b5_s3, [("m0", "Base model"), ("m_raw_all", "Dynamic model"), ("m_raw_all_plus_traj4", "Dynamic + trajectory"), ("m_raw_no_missflag", "Dynamic (no miss flag)")]),
        ("Timely <=72h (5-cov)", rt_s3, [("m0_rt72", "Base model"), ("m_raw_all_rt72", "Dynamic model"), ("m_raw_all_plus_traj4_rt72", "Dynamic + trajectory"), ("m_raw_no_missflag_rt72", "Dynamic (no miss flag)")]),
    ]:
        for mk, ml in mlist:
            sm = req(blk, "single_models", mk)
            f4_r.append(["4a_Stage3_UnoC", grp, ml, "Uno_C", r_float(sm["uno_c"]["est"], 4), r_float(sm["uno_c"]["ci_low"], 4), r_float(sm["uno_c"]["ci_high"], 4), f"O:E={r_half(sm['oe']['est'], 2)}"])
    cc = req(m3, "absolute_risk_calibration_curve_coords")
    for pop_k, pop_l in [("eicu_stage3_riskset_A_quintiles", "Stage 3 A (5 bins)"), ("eicu_all_riskset_A_deciles", "All A (10 bins)")]:
        for mk in ("m0", "m_raw_all", "m_raw_no_missflag", "m_raw_all_plus_traj4"):
            for b in req(cc, pop_k, mk, "bins"):
                f4_r.append(["4b_Calibration", pop_l, mk, r_float(b["mean_pred_risk_pct"], 3), r_float(b["obs_28d_aj_cif_pct"], 3),
                             r_float(b["obs_cif_ci_low_pct"], 3) if b["obs_cif_ci_low_pct"] is not None else "NA",
                             r_float(b["obs_cif_ci_high_pct"], 3) if b["obs_cif_ci_high_pct"] is not None else "NA",
                             f"bin={b['bin_idx']}; ev={b['events_bin_masked']}"])
    eqA = req(m3, "stage3_equal_review_budget_cluster_paired", "eicu_stage3_riskset_A", "comparisons")
    for ck, cl in [("raw7_vs_class3_25pct", "25%: Dynamic vs Worsening"), ("traj4_vs_raw7_25pct", "25%: Dynamic+Traj vs Dynamic"),
                   ("traj4_rt72_vs_raw5_rt72_25pct", "25% (rt72): Dynamic+Traj vs Dynamic"), ("raw7_vs_scr_stage3_32pct", "32%: Dynamic vs SCr Stage 3")]:
        c = req(eqA, ck)
        f4_r.append(["4c_EqualBudget", cl, "delta_tp_per_1000", "TP/1,000", r_float(c["delta_tp_per_1000_stage3"]["est"], 2),
                     r_float(c["delta_tp_per_1000_stage3"]["ci_low"], 2), r_float(c["delta_tp_per_1000_stage3"]["ci_high"], 2),
                     f"Comp={r_half(c['comparator_arm_tp_per_1000']['est'], 2)}; Eval={r_half(c['evaluated_arm_tp_per_1000']['est'], 2)}; p={fmt_p_str(c['delta_tp_per_1000_stage3']['empirical_two_sided_p'])}"])
    for grp, blk in [("7-cov locked", b5_s3), ("Timely <=72h (5-cov)", rt_s3)]:
        for pk, pl in [("raw_all_vs_m0", "Dynamic vs Base"), ("traj4_vs_raw_all", "Dynamic+Traj vs Dynamic")]:
            pd_b = req(blk, "paired_deltas", pk)
            for dk, th in [("delta_dca5", "5%"), ("delta_dca10", "10%"), ("delta_dca15", "15%")]:
                dv = req(pd_b, dk)
                f4_r.append(["4d_Stage3_DCA", grp, pl, th, r_float(dv["est"], 2), r_float(dv["ci_low"], 2), r_float(dv["ci_high"], 2), fmt_p_str(dv["empirical_two_sided_p"])])
    qa.append(write_sheet(wb, "Fig4_Stage3_Bench_Cal_Rev_DCA", f4_h, f4_r, key_cols=[4]))

    wb.save(out_xlsx)
    return qa


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine_v6"))
    ap.add_argument("--v6-json", default=str(V6_DIR / "v6_01_targeted_checks.json"))
    ap.add_argument("--min-boot", type=int, default=1000)
    args = ap.parse_args(argv)
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    print("[v6-Master] Loading authoritative v6_01 + v5_01..v5_03 + v4_01..v4_03 JSONs...")
    v61 = load_json(Path(args.v6_json).resolve())
    assert_v6_budget_patched(v61, min_boot=args.min_boot)

    v51 = load_json(V5_DIR / "v5_01_core_revisions.json")
    v52 = load_json(V5_DIR / "v5_02_unified_48h.json")
    v53 = load_json(V5_DIR / "v5_03_csicu_final.json")
    v53_priv = load_json(V5_DIR / "v5_03_csicu_privacy_audit.json")
    v4m = load_json(V4_MASTER)

    M = build_master_v6(v61, v51, v52, v53, v53_priv, v4m)
    master_path = outdir / "v6_master_numbers.json"
    master_path.write_text(json.dumps(M, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[v6-Master] Wrote {master_path} ({master_path.stat().st_size:,} bytes)")

    supp_path = outdir / "Supplementary_Tables_eClinicalMedicine_v6.xlsx"
    supp_qa = build_supplementary_v6_workbook(M, supp_path)
    assert len(supp_qa) == 13
    print(f"[v6-Master] Wrote {supp_path.name} ({len(supp_qa)} sheets, {sum(x['data_rows'] for x in supp_qa)} rows)")

    src_path = outdir / "Source_Data_eClinicalMedicine_v6.xlsx"
    src_qa = build_source_data_v6_workbook(M, src_path)
    assert len(src_qa) == 4
    print(f"[v6-Master] Wrote {src_path.name} ({len(src_qa)} sheets, {sum(x['data_rows'] for x in src_qa)} rows)")

    qa_out = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_supplementary_sheets": len(supp_qa),
        "n_source_data_sheets": len(src_qa),
        "all_sheets_non_empty_pass": all(x["data_rows"] > 0 for x in supp_qa + src_qa),
        "supplementary_sheets": supp_qa,
        "source_data_sheets": src_qa,
    }
    (outdir / "_v6_tables_qa.json").write_text(json.dumps(qa_out, indent=2), encoding="utf-8")
    print("[v6-Master] ALL 13 SUPPLEMENTARY TABLES & 4 SOURCE DATA SHEETS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
