#!/usr/bin/env python3
"""Aggregate master-number consolidator & Excel workbook builder for eClinicalMedicine.

Reads ONLY aggregate audit JSONs (results/audit_round1/, results/audit_round2/)
and aggregate plot coordinate JSONs (submission_eclinicalmedicine/plot_data/).
Produces:
  1. submission_eclinicalmedicine/eclinmed_master_numbers.json
  2. submission_eclinicalmedicine/Source_Data_eClinicalMedicine.xlsx
  3. submission_eclinicalmedicine/Supplementary_Tables_eClinicalMedicine.xlsx

Never reads raw patient files or /Users/z/Desktop/private_hospital_data/.
"""

from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

REPO_ROOT = Path(__file__).resolve().parents[2]


def load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Required aggregate JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def style_sheet(ws, headers: list[str], rows: list[list[Any]]) -> None:
    header_fill = PatternFill(start_color="1F3A5F", end_color="1F3A5F", fill_type="solid")
    header_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.5, color="111111")
    ws.append(headers)
    for col_idx in range(1, len(headers) + 1):
        c = ws.cell(row=1, column=col_idx)
        c.fill = header_fill
        c.font = header_font
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for r in rows:
        ws.append([("" if v is None else v) for v in r])
    for row in ws.iter_rows(min_row=2, max_row=ws.max_row, max_col=len(headers)):
        for cell in row:
            cell.font = body_font
            cell.alignment = Alignment(vertical="center")
    ws.freeze_panes = "A2"
    for col_idx in range(1, len(headers) + 1):
        col_letter = get_column_letter(col_idx)
        max_len = max((len(str(ws.cell(row=r, column=col_idx).value or "")) for r in range(1, ws.max_row + 1)), default=10)
        ws.column_dimensions[col_letter].width = min(46, max(12, max_len + 3))


def safe_get(d: Any, *keys, default=None):
    cur = d
    for k in keys:
        if isinstance(cur, dict) and k in cur:
            cur = cur[k]
        else:
            return default
    return cur


def main() -> int:
    ap = argparse.ArgumentParser(description="Build eClinicalMedicine master JSON and Excel workbooks.")
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--r1-dir", default=str(REPO_ROOT / "results" / "audit_round1"))
    ap.add_argument("--r2-dir", default=str(REPO_ROOT / "results" / "audit_round2"))
    ap.add_argument("--plot-dir", default=str(REPO_ROOT / "submission_eclinicalmedicine" / "plot_data"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine"))
    args = ap.parse_args()

    r1 = Path(args.r1_dir)
    r2 = Path(args.r2_dir)
    pdir = Path(args.plot_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    a1 = load_json(r1 / "audit_01_krt_summary.json")
    a2 = load_json(r1 / "audit_02_48h_fair_eval.json")
    a3 = load_json(r1 / "audit_03_csicu_expansion.json")
    a4 = load_json(r2 / "audit_04_class2_and_ablation.json")
    a5 = load_json(r2 / "audit_05_centers_and_subgroups.json")
    a6 = load_json(r2 / "audit_06_csicu_round2.json")
    us_coords = load_json(pdir / "us_cohorts_plot_coords.json")
    cs_coords = load_json(pdir / "csicu_plot_coords.json")

    eicu_h = safe_get(a5, "part1_eicu_center_heterogeneity", "hospital_summary", "n_hospitals_total", default=191)
    total_h = int(eicu_h) + 2

    master = {
        "journal_target": "eClinicalMedicine (The Lancet Discovery Science)",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "authoritative_cohort_scope": {
            "total_hospitals": total_h,
            "mimic_hospitals": 1,
            "eicu_hospitals": eicu_h,
            "renji_hospitals": 1,
            "renji_enrollment_period": "2024.09-2026.06",
            "mimic_flow": safe_get(us_coords, "landmark72_cif", "mimic", "flow"),
            "eicu_flow": safe_get(us_coords, "landmark72_cif", "eicu", "flow"),
            "renji_flow": safe_get(cs_coords, "flow"),
        },
        "authoritative_endpoint_definitions": {
            "primary_endpoint": "definite_acute_krt_28d (<=672h from ICU admission; death and alive hospital discharge both treated as competing events)",
            "sensitivity_endpoint": "strict_crrt_28d (excluding IHD/PD/filter-change-only/ultrafiltration-only)",
            "secondary_endpoints": ["pure_renal_composite_excl_death (new KRT <=28d or persistent SCr >=2x baseline)", "MAKE-28 composite"],
            "landmark_48h_spec": "Strict 0-48h physical truncation (no cross-48h UO back-allocation); calc_uno_fg_ipcw_cindex(tau=624.0); 9-variable clin48_vars benchmark & 17-feature same-input direct KRT comparator.",
        },
        "reconciliation_notes": {
            "eicu_72h_landmark_7604_vs_7616": (
                "Primary eClinicalMedicine reporting locks n=7,616 (109 post-72h definite acute KRT events <=28d; consistent across Figure 1, "
                "Figure 3b, Audit 4, and Audit 5), which retains 12 admissions with ICU LOS >72h whose hospital discharge timestamp was missing. "
                "Audit 1 (n=7,604, strictly excluding the 12 admissions missing hospital discharge timestamps) is reported as a sensitivity check."
            ),
            "mimic_eicu_dual_comp_sHR_reconciliation": (
                "audit_01 and export_eclinmed_plot_data.R use build_cov_matrix(include_map_covariate=FALSE) from 02_competing_risk.R "
                "(including lactate_missing_flag and non_renal_sofa), whereas audit_04/audit_05 used a 6-variable subset without "
                "lactate_missing_flag. Authoritative reporting locks the build_cov_matrix specification."
            ),
            "eicu_hospital_count_191": (
                "Exact count of distinct hospitalid values among trajectory-assigned eICU admissions is 191 (total 193 hospitals across 3 cohorts)."
            ),
        },
        "fig2_pre_krt_trajectories": {
            "mimic": safe_get(a4, "part1_class2_early_krt_confounding", "pre_krt_censored_0_72h_trajectories", "mimic"),
            "eicu": safe_get(a4, "part1_class2_early_krt_confounding", "pre_krt_censored_0_72h_trajectories", "eicu"),
            "renji": safe_get(a6, "part1_pre_crrt_pure_renal_and_cpb", "pre_crrt_censored_0_72h_trajectories"),
        },
        "fig2_marker_ablation": {
            "us_cohorts": safe_get(a4, "part3_marker_ablation_4_vs_3_vs_2"),
            "renji": safe_get(a6, "part2_ablation_posterior_weight_and_etiology", "marker_ablation_frozen_transfer"),
        },
        "fig2_renji_drift_and_added42": {
            "mean_shift_vs_variance_compression": safe_get(a3, "part2_mean_shift_vs_variance_compression"),
            "three_group_profile": safe_get(a3, "part1_three_group_profile"),
        },
        "fig3_hemodynamics_and_cif": {
            "us_hemodynamics": safe_get(us_coords, "hemodynamics"),
            "renji_hemodynamics": safe_get(cs_coords, "hemodynamics"),
            "us_cif_and_authoritative_sHR": safe_get(us_coords, "landmark72_cif"),
            "renji_cif": safe_get(cs_coords, "landmark72_cif"),
            "forest_inputs": {
                "audit_01_landmark": safe_get(a1, "landmark_72h_recalculated"),
                "audit_04_posterior_weighted": safe_get(a4, "part1_class2_early_krt_confounding", "posterior_weighted_lm72_sensitivity"),
                "audit_05_cluster_boot_sHR": safe_get(a5, "part1_eicu_center_heterogeneity", "hospital_cluster_bootstrap", "lm72_acute_krt_28d_adj_sHR"),
                "audit_05_etiology": safe_get(a5, "part3_etiology_subgroups_ahf_vs_cs"),
                "audit_06_renji_pw": safe_get(a6, "part2_ablation_posterior_weight_and_etiology", "lm72_posterior_weighted_parsimonious_sHR"),
                "audit_06_renji_pure_renal": safe_get(a6, "part1_pre_crrt_pure_renal_and_cpb", "lm72_pure_renal_composite_excl_death"),
            },
        },
        "fig4_48h_pure_frozen": {
            "eicu_coords": safe_get(us_coords, "eicu_48h_pure_frozen_coords"),
            "csicu_coords": safe_get(cs_coords, "csicu_48h_pure_frozen_coords"),
            "csicu_workload": safe_get(a6, "part3_48h_fair_comparator_and_alert_workload"),
            "eicu_center_calibration": {
                "volume_tertiles": safe_get(a5, "part1_eicu_center_heterogeneity", "calibration_by_hospital_volume_tertile"),
                "event_presence": safe_get(a5, "part1_eicu_center_heterogeneity", "calibration_by_event_presence"),
            },
        },
    }

    master_path = outdir / "eclinmed_master_numbers.json"
    master_path.write_text(json.dumps(master, indent=2, ensure_ascii=False), encoding="utf-8")

    # ==========================================================================
    # Build Source_Data_eClinicalMedicine.xlsx (4 sheets matching Fig 1-4)
    # ==========================================================================
    wb_sd = openpyxl.Workbook()
    wb_sd.remove(wb_sd.active)

    # Sheet 1: Fig1_Flow
    ws1 = wb_sd.create_sheet("Fig1_Flow")
    f1_rows = []
    for db_name, fl in [
        ("MIMIC-IV (1 US hospital)", master["authoritative_cohort_scope"]["mimic_flow"]),
        ("eICU-CRD (191 US hospitals)", master["authoritative_cohort_scope"]["eicu_flow"]),
        ("Renji CSICU (1 China hospital, 2024.09-2026.06)", master["authoritative_cohort_scope"]["renji_flow"]),
    ]:
        if isinstance(fl, dict):
            for k, v in fl.items():
                f1_rows.append([db_name, k, v])
    style_sheet(ws1, ["Cohort", "Flow_Metric", "Count_Masked"], f1_rows)

    # Sheet 2: Fig2_Trajectories_Drift
    ws2 = wb_sd.create_sheet("Fig2_Trajectories_Drift")
    f2_rows = []
    for db_k in ("mimic", "eicu"):
        tr = master["fig2_pre_krt_trajectories"].get(db_k) or {}
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for w in tr.get(cls_k, []):
                f2_rows.append([
                    db_k.upper(), cls_k, w.get("window_label"),
                    safe_get(w, "scr_mg_dl", "n_masked"), safe_get(w, "scr_mg_dl", "median"),
                    safe_get(w, "scr_mg_dl", "q25"), safe_get(w, "scr_mg_dl", "q75"),
                    safe_get(w, "urine_output_ml", "median"), safe_get(w, "net_fluid_balance_ml", "median"),
                    safe_get(w, "map_mmhg", "median"),
                ])
    r_tr = master["fig2_pre_krt_trajectories"].get("renji") or {}
    for cls_k in ("Class_1", "Class_2", "Class_3"):
        for w in r_tr.get(cls_k, []):
            f2_rows.append([
                "RENJI_CSICU", cls_k, w.get("window_label"), w.get("n_obs_rows_masked"),
                w.get("scr_mg_dl"), "", "", w.get("urine_ml_12h"), w.get("net_fb_ml_12h"), w.get("map_mmhg"),
            ])
    style_sheet(ws2, ["Cohort", "Subtype", "Window", "N_Obs_Masked", "SCr_Median_or_IQR", "SCr_Q25", "SCr_Q75", "UO_12h_mL", "NetFB_12h_mL", "MAP_mmHg"], f2_rows)

    # Sheet 3: Fig3_Physiology_CIF
    ws3 = wb_sd.create_sheet("Fig3_Physiology_CIF")
    f3_rows = []
    for db_k, blk in [
        ("MIMIC-IV", safe_get(us_coords, "landmark72_cif", "mimic", "cif_curves_0_to_600h") or {}),
        ("eICU-CRD", safe_get(us_coords, "landmark72_cif", "eicu", "cif_curves_0_to_600h") or {}),
        ("Renji CSICU", safe_get(cs_coords, "landmark72_cif", "cif_curves_0_to_600h") or {}),
    ]:
        for cls_k in ("Class_1", "Class_2", "Class_3"):
            for pt in blk.get(cls_k, []):
                f3_rows.append([db_k, cls_k, pt.get("time_hr"), pt.get("cif_pct")])
    style_sheet(ws3, ["Cohort", "Subtype", "Hours_Since_72h_Landmark", "Cumulative_Incidence_Pct"], f3_rows)

    # Sheet 4: Fig4_48h_FairEval
    ws4 = wb_sd.create_sheet("Fig4_48h_FairEval")
    f4_rows = []
    for db_k, blk in [
        ("eICU-CRD", safe_get(us_coords, "eicu_48h_pure_frozen_coords", "strategies") or {}),
        ("Renji CSICU", safe_get(cs_coords, "csicu_48h_pure_frozen_coords", "strategies") or {}),
    ]:
        for sk, sv in blk.items():
            f4_rows.append([
                db_k, sk, sv.get("uno_ipcw_cindex"), sv.get("harrell_cindex"), sv.get("oe_ratio"), sv.get("brier_score"),
            ])
    style_sheet(ws4, ["Cohort", "Strategy", "Uno_IPCW_Cindex", "Harrell_Cindex", "OE_Ratio", "Brier_Score"], f4_rows)

    sd_path = outdir / "Source_Data_eClinicalMedicine.xlsx"
    wb_sd.save(sd_path)

    # ==========================================================================
    # Build Supplementary_Tables_eClinicalMedicine.xlsx (8 audit tables)
    # ==========================================================================
    wb_st = openpyxl.Workbook()
    wb_st.remove(wb_st.active)

    # S1: KRT Modality & Horizon
    ws_s1 = wb_st.create_sheet("S1_KRT_Modality_Horizon")
    s1_rows = []
    for db_k in ("mimic", "eicu"):
        mb = safe_get(a1, "modality_decomposition", db_k) or {}
        for k, v in mb.items():
            s1_rows.append([db_k.upper(), "modality_decomposition", k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v])
        hb = safe_get(a1, "horizon_28d_and_make28", db_k) or {}
        for k, v in hb.items():
            s1_rows.append([db_k.upper(), "horizon_28d_make28", k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v])
    style_sheet(ws_s1, ["Cohort", "Section", "Metric", "Value"], s1_rows)

    # S2: 48h Truncation & Fair Eval
    ws_s2 = wb_st.create_sheet("S2_48h_Trunc_and_FairEval")
    s2_rows = []
    for sec in ("part1_48h_truncation_and_leakage", "part2_pure_frozen_vs_recalibrated", "part3_same_input_direct_krt_and_workload"):
        blk = a2.get(sec) or {}
        for k, v in blk.items():
            s2_rows.append([sec, k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v])
    style_sheet(ws_s2, ["Audit2_Section", "Item", "Summary_Value"], s2_rows)

    # S3: Class 2 Transition Matrix & Posterior-Weighted
    ws_s3 = wb_st.create_sheet("S3_Class2_Transition_Matrix")
    s3_rows = []
    for k in ("mimic_no_early_krt_refit_vs_primary", "eicu_no_early_krt_frozen_vs_primary", "eicu_no_early_krt_refit_vs_primary"):
        blk = safe_get(a4, "part1_class2_early_krt_confounding", k) or {}
        s3_rows.append([
            k, blk.get("n_compared_masked"), blk.get("overall_agreement_pct"),
            blk.get("unweighted_kappa"), blk.get("quadratic_weighted_kappa"),
            safe_get(blk, "per_class", "Class_2", "recall"), safe_get(blk, "per_class", "Class_2", "jaccard"),
            safe_get(blk, "per_class", "Class_3", "recall"), safe_get(blk, "per_class", "Class_3", "jaccard"),
        ])
    style_sheet(ws_s3, ["Comparison", "N_Masked", "Agreement_Pct", "Unweighted_Kappa", "Quad_Weighted_Kappa", "Class2_Recall", "Class2_Jaccard", "Class3_Recall", "Class3_Jaccard"], s3_rows)

    # S4: Marker Ablation (4 vs 3 vs 2)
    ws_s4 = wb_st.create_sheet("S4_Marker_Ablation_4_3_2")
    s4_rows = []
    for mk in ("model_4marker_primary", "model_3marker_no_fb", "model_2marker_scr_uo"):
        arm = safe_get(a4, "part3_marker_ablation_4_vs_3_vs_2", mk) or {}
        for ck in ("mimic", "eicu_frozen"):
            c = arm.get(ck) or {}
            s4_rows.append([
                ck.upper(), arm.get("model"), c.get("n_evaluated_masked"),
                safe_get(c, "fit_quality", "relative_entropy"), safe_get(c, "fit_quality", "min_avepp"),
                safe_get(c, "agreement_vs_4marker", "overall_agreement_pct"),
                safe_get(c, "agreement_vs_4marker", "per_class", "Class_3", "jaccard"),
                safe_get(c, "lm72_acute_krt_28d", "adj_sHR_c3_vs_c1"),
                c.get("early_48h_external_auroc_for_class3"),
            ])
    ab_r = safe_get(a6, "part2_ablation_posterior_weight_and_etiology", "marker_ablation_frozen_transfer") or {}
    for mk, lbl in [("primary_4marker", "4-marker"), ("frozen_3marker_no_fb", "3-marker (no NetFB)"), ("frozen_2marker_scr_uo", "2-marker (SCr+UO)")]:
        c = ab_r.get(mk) or {}
        s4_rows.append([
            "RENJI_CSICU", lbl, a6.get("analysis_cohort_n_masked"),
            safe_get(c, "fit_quality", "relative_entropy"), safe_get(c, "fit_quality", "min_avepp"),
            safe_get(c, "agreement_vs_4marker", "overall_agreement_pct", default=100.0),
            safe_get(c, "agreement_vs_4marker", "class3_jaccard", default=1.0),
            safe_get(c, "lm72_crrt_dual_comp", "pars_adj_sHR"), "",
        ])
    style_sheet(ws_s4, ["Cohort", "Model", "N_Evaluated", "Entropy", "Min_AvePP", "Agreement_vs_4M_Pct", "Class3_Jaccard", "LM72_Adj_sHR", "Early_48h_AUROC"], s4_rows)

    # S5: eICU Real Intake Coverage
    ws_s5 = wb_st.create_sheet("S5_eICU_Intake_Coverage")
    s5_rows = [[k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v]
               for k, v in (a4.get("part2_eicu_real_intake_coverage") or {}).items()]
    style_sheet(ws_s5, ["Metric", "Value"], s5_rows)

    # S6: Center Heterogeneity & Etiology Subgroups
    ws_s6 = wb_st.create_sheet("S6_Center_Heterogeneity")
    s6_rows = []
    for k, v in (safe_get(a5, "part1_eicu_center_heterogeneity", "hospital_summary") or {}).items():
        s6_rows.append(["hospital_summary", k, json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, list)) else v])
    for db_k in ("mimic", "eicu"):
        for sg in ("ahf_without_cs", "cardiogenic_shock"):
            sb = safe_get(a5, "part3_etiology_subgroups_ahf_vs_cs", db_k, sg) or {}
            s6_rows.append([f"{db_k.upper()}_{sg}", "summary", json.dumps(sb, ensure_ascii=False)])
    style_sheet(ws_s6, ["Group", "Metric", "Value"], s6_rows)

    # S7: Renji Added-by-Local-Z 42 Profile
    ws_s7 = wb_st.create_sheet("S7_Renji_Added42_Profile")
    s7_rows = []
    for row in safe_get(a3, "part1_three_group_profile", "clinical_and_outcome_profiles") or []:
        s7_rows.append([
            row.get("variable"), row.get("Core_Class3"), row.get("Added_by_Local_Z"),
            row.get("Concordant_Non_Class3"), row.get("p_core_vs_added"), row.get("p_added_vs_non_c3"),
        ])
    style_sheet(ws_s7, ["Variable", "Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3", "P_Core_vs_Added", "P_Added_vs_NonC3"], s7_rows)

    # S8: Renji Baseline Overall & Pairwise P
    ws_s8 = wb_st.create_sheet("S8_Renji_Baseline_Pairwise")
    s8_rows = []
    for row in safe_get(a6, "part1_pre_crrt_pure_renal_and_cpb", "baseline_overall_and_c3_vs_c1_pairwise") or []:
        s8_rows.append([
            row.get("variable"), row.get("Class_1"), row.get("Class_2"), row.get("Class_3"),
            row.get("overall_kw_p", row.get("overall_fisher_p")),
            row.get("pairwise_c3_vs_c1_wilcox_p", row.get("pairwise_c3_vs_c1_fisher_p")),
        ])
    style_sheet(ws_s8, ["Variable", "Class_1", "Class_2", "Class_3", "Overall_P", "Pairwise_C3_vs_C1_P"], s8_rows)

    st_path = outdir / "Supplementary_Tables_eClinicalMedicine.xlsx"
    wb_st.save(st_path)

    print(f"[eClinMed-Master] Wrote {master_path}, {sd_path}, {st_path} (mode={args.mode})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
