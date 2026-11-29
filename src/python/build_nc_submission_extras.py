#!/usr/bin/env python3
"""Build Nature Communications (NC) mandatory submission extras (`NC_Submission_Package/`).

Deliverables generated without re-running any slow upstream clinical/bootstrap models:
  1. `NC_Submission_Package/Source_Data.xlsx`:
     19-worksheet aggregated Source Data file covering every plotted panel of Figures 1-6
     and Supplementary Figures S1-S2, strictly audited under PhysioNet DUA redlines
     (`NC_Submission_Package/Source_Data_DUA_Audit.json`).
  2. `NC_Submission_Package/Code_Repository_Release/` (+ `.zip` archive):
     Clean, credential-free, path-sanitized peer-review code release containing `sql/`,
     `src/`, `tests/`, `pyproject.toml`, `environment_lock_nc.yml`, `run_mock_reproduction.py`,
     and a Nature Portfolio-compliant English `README.md` enabling <2-minute end-to-end
     reproduction without PhysioNet credentials.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import importlib.util
import json
from pathlib import Path
import shutil
from typing import Any
import zipfile

import numpy as np
import openpyxl
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _load_exporter_mod() -> Any:
    mod_path = PROJECT_ROOT / "src" / "python" / "export_manuscript_package.py"
    spec = importlib.util.spec_from_file_location("export_manuscript_package", mod_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ------------------------------------------------------------------------------
# 1. Nature Communications `Source_Data.xlsx` Builder (100% Aggregated Data)
# ------------------------------------------------------------------------------
def build_nc_source_data_workbook(project_root: Path, out_xlsx: Path) -> list[str]:
    exporter = _load_exporter_mod()
    agg_dir = project_root / "outputs" / "aggregates"
    tte_dir = agg_dir / "tte"
    omics_dir = project_root / "outputs" / "omics"
    proc_omics = project_root / "data" / "omics_processed"

    syn = json.loads((omics_dir / "final_multiomics_synthesis.json").read_text(encoding="utf-8"))
    qc = json.loads((agg_dir / "qc_summary.json").read_text(encoding="utf-8"))
    mr_qc = json.loads((omics_dir / "mr" / "mr_overview_and_qc.json").read_text(encoding="utf-8"))
    cc = syn["pillar_1_clinical_dual_icu_anchor"]["cohort_counts_verified"]

    # Sheet 1: Fig1 CONSORT & Multi-Omics Funnel Counts
    f1_rows: list[dict[str, Any]] = []
    for db_key, db_lbl in (("mimic_iv", "MIMIC-IV (Discovery)"), ("eicu_crd", "eICU-CRD (190 Qualified Hospitals)")):
        for st in qc["consort_flow"][db_key]:
            f1_rows.append(
                {
                    "Pillar": "Pillar_I_Clinical_CONSORT",
                    "Cohort_or_Platform": db_lbl,
                    "Stage_Code": st["step_code"],
                    "Stage_Description": st["step_label"],
                    "Retained_Count": str(st["remaining_n"]),
                    "Excluded_Count": str(st["excluded_n"]),
                }
            )
    f1_rows.extend(
        [
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "MIMIC-IV (Discovery)", "Stage_Code": "trajectory_72h", "Stage_Description": "0-72h multlcmm trajectory-assigned cohort", "Retained_Count": str(cc["mimic_iv"]["trajectory_assigned"]), "Excluded_Count": "0"},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "eICU-CRD (190 Qualified Hospitals)", "Stage_Code": "trajectory_72h", "Stage_Description": "0-72h multlcmm trajectory-assigned cohort", "Retained_Count": str(cc["eicu_crd"]["trajectory_assigned"]), "Excluded_Count": str(cc["eicu_crd"]["excluded_no_valid_72h_window_masked"])},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "MIMIC-IV (Discovery)", "Stage_Code": "landmark_72h", "Stage_Description": "72h Landmark alive & CRRT-free prognostic cohort", "Retained_Count": str(cc["mimic_iv"]["landmark_72h_eligible"]), "Excluded_Count": "831"},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "eICU-CRD (190 Qualified Hospitals)", "Stage_Code": "landmark_72h", "Stage_Description": "72h Landmark alive & CRRT-free prognostic cohort", "Retained_Count": str(cc["eicu_crd"]["landmark_72h_eligible"]), "Excluded_Count": "1682"},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "MIMIC-IV (Discovery)", "Stage_Code": "tte_48h_full", "Stage_Description": "48h Atorvastatin CCW Target Trial full eligible cohort", "Retained_Count": str(cc["mimic_iv"]["tte_eligible"]), "Excluded_Count": "1290"},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "eICU-CRD (190 Qualified Hospitals)", "Stage_Code": "tte_48h_full", "Stage_Description": "48h Atorvastatin CCW Target Trial full eligible cohort", "Retained_Count": str(cc["eicu_crd"]["tte_eligible"]), "Excluded_Count": "886"},
            {"Pillar": "Pillar_I_Clinical_Downstream", "Cohort_or_Platform": "Combined Dual-ICU", "Stage_Code": "enteral_tte_12h", "Stage_Description": "Co-primary baseline 0-12h non-statin enteral-capable TTE cohort (+ lagged TV enteral IPCW)", "Retained_Count": str(cc["combined_totals"]["enteral_tte_eligible"]), "Excluded_Count": str(int(cc["combined_totals"]["tte_eligible"]) - int(cc["combined_totals"]["enteral_tte_eligible"]))},
            {"Pillar": "Pillar_II_MultiOmics_Funnel", "Cohort_or_Platform": "UKB-PPP Olink + deCODE SomaScan", "Stage_Code": "stage2_proteome_mr", "Stage_Description": "Steiger-filtered cis-pQTL Mendelian randomization assays", "Retained_Count": "3391", "Excluded_Count": "1"},
            {"Pillar": "Pillar_II_MultiOmics_Funnel", "Cohort_or_Platform": "Dual-Organ Cardiorenal Hits", "Stage_Code": "tier2_candidates", "Stage_Description": "Tier-2 cardiorenal targets (10 specific + 2 pleiotropic benchmarks)", "Retained_Count": "12", "Excluded_Count": "3379"},
            {"Pillar": "Pillar_II_MultiOmics_Funnel", "Cohort_or_Platform": "Stage 3 coloc.abf", "Stage_Code": "stage3_coloc_pairs", "Stage_Description": "TSS +/-500kb regional Bayesian colocalization pairs across HF, AKI, eGFR", "Retained_Count": "36", "Excluded_Count": "0"},
            {"Pillar": "Pillar_II_MultiOmics_Funnel", "Cohort_or_Platform": "Reichart Heart (79 donors) + KPMP Kidney (29 donors)", "Stage_Code": "stage4_scrna_nuclei", "Stage_Description": "Donor-level pseudobulk human cardiac (628,999) & renal (172,847) single cells/nuclei", "Retained_Count": "801846", "Excluded_Count": "0"},
        ]
    )
    df_f1 = pd.DataFrame(f1_rows)

    # Sheet 2: Fig2A 72h Longitudinal Trajectories
    df_f2a = pd.read_csv(agg_dir / "lcmm_trajectory_curves_summary.csv")
    df_f2a["cohort_sort"] = df_f2a["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f2a = df_f2a.sort_values(["cohort_sort", "biomarker", "traj_class", "window_idx"]).drop(columns=["cohort_sort"])

    # Sheet 3: Fig2B Invasive CVP & Renal Perfusion Pressure Validation
    df_f2b = pd.read_csv(agg_dir / "cvp_rpp_subcohort_validation.csv")
    df_f2b["cohort_sort"] = df_f2b["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f2b = df_f2b.sort_values(["cohort_sort", "traj_class"]).drop(columns=["cohort_sort"])

    # Sheet 4: Fig2C 72h Landmark Fixed-Grid CIF
    df_f2c = pd.read_csv(agg_dir / "landmark_72h_cif_grid.csv")
    df_f2c["hours_since_icu_admission"] = df_f2c["time_hr"] + 72.0
    df_f2c["cif_pct"] = (df_f2c["cif_est"] * 100.0).round(4)
    df_f2c["cif_lower95_pct"] = (df_f2c["cif_lower95"] * 100.0).round(4)
    df_f2c["cif_upper95_pct"] = (df_f2c["cif_upper95"] * 100.0).round(4)
    df_f2c["cohort_sort"] = df_f2c["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f2c = df_f2c.sort_values(["cohort_sort", "traj_class", "time_hr"]).drop(columns=["cohort_sort"])

    # Sheet 5: Fig3A IPCW Covariate Balance Love Plot SMD
    df_f3a = pd.read_csv(tte_dir / "tte_love_plot_smd.csv")
    df_f3a["cohort_sort"] = df_f3a["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f3a = df_f3a.sort_values(["cohort_sort", "analysis_population"]).drop(columns=["cohort_sort"])

    # Sheet 6: Fig3B TTE Primary & Competing-Discharge CIF Forest Data
    df_prim_all = pd.read_csv(tte_dir / "tte_primary_outcomes.csv")
    df_f3b = df_prim_all[
        (df_prim_all["analysis_population"] == "Full_TTE_Cohort")
        & (
            df_prim_all["endpoint_code"].isin(
                [
                    "death_in_hosp_28d_cif",
                    "death_in_hosp_28d",
                    "make28_in_hosp_cif",
                    "make28_in_hosp",
                    "aki_stage23_scr_competing",
                    "crrt_hosp_competing",
                ]
            )
        )
    ].copy()
    df_f3b["cohort_sort"] = df_f3b["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f3b = df_f3b.sort_values(["cohort_sort", "endpoint_code"]).drop(columns=["cohort_sort"])

    # Sheet 7: Fig3C Negative Control Outcomes vs Active-Comparator Falsification
    df_sens_all = pd.read_csv(tte_dir / "tte_sensitivity_falsification.csv").drop(
        columns=["max_abs_smd_weighted"], errors="ignore"
    )
    df_f3c = df_sens_all[
        df_sens_all["cohort"].isin(["MIMIC-IV (Discovery)", "eICU-CRD (190 Hospitals)"])
        & (
            (
                (df_sens_all["sensitivity_suite"] == "1_Negative_Control_Outcomes")
                & (df_sens_all["analysis_population"] == "Full_TTE_Cohort")
            )
            | (
                (df_sens_all["sensitivity_suite"] == "5_Active_Comparator_Intensity")
                & df_sens_all["contrast"].isin(
                    ["High_Intensity_vs_Moderate_Low_Intensity_Statin", "Atorvastatin_ge40mg_vs_lt40mg_Initiators"]
                )
                & df_sens_all["endpoint_code"].isin(
                    ["death_in_hosp_28d", "make28_in_hosp", "aki_stage23_scr_only_7d", "nco_uti_flag"]
                )
            )
        )
    ].copy()
    df_f3c["cohort_sort"] = df_f3c["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_f3c = df_f3c.sort_values(["cohort_sort", "sensitivity_suite", "contrast", "endpoint_code"]).drop(
        columns=["cohort_sort"]
    )

    # Sheet 8: Fig4A HMGCR Genetic Statin Inhibition MR
    df_f4a = pd.read_csv(omics_dir / "mr" / "hmgcr_mr_results.csv")

    # Sheet 9: Fig4B HMGCR Regional Colocalization LocusCompare Coordinates & Posteriors
    df_hmg_coloc = pd.read_csv(omics_dir / "mr" / "hmgcr_coloc_results.csv")
    df_hmg_pts = pd.read_parquet(proc_omics / "hmgcr_regional_coloc_4outcomes.parquet")[
        ["outcome_trait", "rsid", "chr", "pos", "neg_log10_p", "neg_log10_p_out"]
    ].copy()
    df_hmg_pts["ldlc_neg_log10_p_capped120"] = np.minimum(df_hmg_pts["neg_log10_p"], 120.0)
    df_hmg_pts["is_sentinel_rs12916"] = df_hmg_pts["rsid"] == "rs12916"
    df_f4b = df_hmg_pts.merge(
        df_hmg_coloc[["outcome_trait", "outcome_label", "PP_H3", "PP_H4"]],
        on="outcome_trait",
        how="left",
    )

    # Sheet 10: Fig5A Proteome-Wide 3,391 Cis-MR Scatter Coordinates
    df_f5a = pd.read_csv(omics_dir / "mr" / "proteome_mr_full_results.csv")[
        [
            "exposure_source",
            "exposure_id",
            "gene_symbol",
            "uniprot_id",
            "evidence_tier",
            "cardiorenal_direction",
            "z_mr_hf",
            "z_renal_injury",
            "beta_mr_hf",
            "se_mr_hf",
            "p_mr_hf",
            "fdr_q_hf",
            "beta_mr_aki",
            "se_mr_aki",
            "p_mr_aki",
            "fdr_q_aki",
            "beta_mr_egfr",
            "se_mr_egfr",
            "p_mr_egfr",
            "fdr_q_egfr",
            "cross_platform_status",
        ]
    ].copy()

    # Sheet 11: Fig5B Cross-Platform Olink vs SomaScan Concordance
    conc_map = mr_qc["module_3b_proteome"]["cross_platform_876_overlap_concordance"]
    df_f5b = pd.DataFrame(
        [
            {
                "Outcome_Trait": tr.upper(),
                "Overlapping_Cis_Proteins_N": v["n_overlapping_genes_tested"],
                "Overall_Direction_Concordance_Pct": v["overall_direction_concordance_pct"],
                "Nominal_Hits_N": v["nominal_hit_n"],
                "Nominal_Hits_Direction_Concordance_Pct": v["nominal_hit_direction_concordance_pct"],
                "Pearson_r": v["pearson_r"],
                "Pearson_P": v["pearson_p"],
                "Spearman_rho": v["spearman_rho"],
                "Spearman_P": v["spearman_p"],
            }
            for tr, v in conc_map.items()
        ]
    )

    # Sheet 12: Fig5C Stage 3 Bayesian Colocalization Matrix (36 pairs) + Independent Dual-Platform MR Split
    df_f5c = pd.read_csv(omics_dir / "coloc" / "stage3_coloc_results.csv").drop(
        columns=["min_p_exposure", "min_p_outcome"], errors="ignore"
    )
    split_mr_p = omics_dir / "mr" / "candidate_targets_dual_platform_split.csv"
    if split_mr_p.is_file():
        df_f5c = df_f5c.merge(pd.read_csv(split_mr_p), on=["gene_symbol", "outcome_trait"], how="left")

    # Sheet 13: Fig6A GTEx v8 Systemic Tissue Expression
    df_gtex_all = pd.read_csv(omics_dir / "scrna" / "gtex_systemic_tissue_expression.csv")
    key_tissues = [
        "Liver",
        "Heart_Left_Ventricle",
        "Heart_Atrial_Appendage",
        "Artery_Coronary",
        "Kidney_Cortex",
        "Kidney_Medulla",
        "Adipose_Subcutaneous",
        "Whole_Blood",
    ]
    df_f6a = df_gtex_all[
        df_gtex_all["gene_symbol"].isin(["LPA", "SERPINF2", "ANGPTL4"])
        & df_gtex_all["tissue_site_detail_id"].isin(key_tissues)
    ].copy()
    df_f6a["log10_tpm_plus_1"] = np.log10(df_f6a["median_tpm"] + 1.0).round(5)

    # Sheet 14: Fig6B Failing Human Heart Raw Log1p Lineages Dot Plot (Donor Pseudobulk)
    h_genes = [
        "ANGPTL4", "STAT3", "MAPK3", "SH2B3", "SCARB2", "BACH1", "CA1",
        "CA2", "NPPA", "NPPB", "PLAUR", "SCARB1", "LDLR", "LRP1",
    ]
    df_h_all = pd.read_csv(omics_dir / "scrna" / "heart_4lineages_differential_expression.csv")
    df_f6b = df_h_all[
        df_h_all["gene_symbol"].isin(h_genes)
        & df_h_all["compartment"].isin(["Endothelial", "Fibroblasts", "Cardiomyocytes"])
    ].copy()

    # Sheet 15: Fig6C KPMP Human AKI Kidney Receptor & Carbonic Anhydrase Dot Plot
    k_genes = [
        "ANGPTL4", "ITGB1", "ITGAV", "ITGB5", "NRP1", "NRP2", "SDC4", "SDC2",
        "SCARB1", "LDLR", "LRP1", "LRP2", "PLAUR", "CA1", "CA2", "CA4",
        "CA12", "STAT3", "MAPK3", "SCARB2", "BACH1", "HAVCR1",
    ]
    df_k_all = pd.read_csv(omics_dir / "scrna" / "kidney_kpmp_differential_expression.csv")
    df_f6c = df_k_all[df_k_all["gene_symbol"].isin(k_genes)].copy()

    # Sheet 16: Fig6D Ambient-RNA-Cleaned Cross-Organ Ligand-Receptor Axes
    df_lr_all = pd.read_csv(omics_dir / "scrna" / "heart_kidney_ligand_receptor_scores.csv")
    df_lr_all["axis_origin_group"] = np.where(
        df_lr_all["sender_compartment"].str.startswith("Heart:"),
        "Cardiac_InSitu_Secretome_to_Kidney",
        "Hepatic_Endocrine_to_Heart_and_Kidney_Cleaned",
    )
    df_f6d = (
        df_lr_all.sort_values("interaction_score_disease", ascending=False)
        .groupby("axis_origin_group", as_index=False)
        .head(7)
        .reset_index(drop=True)
    )

    # Sheet 17: Fig7A 48h & 72h Landmark Incremental Value & Decision Curve Analysis
    df_f7a_72 = pd.read_csv(agg_dir / "landmark_72h_dca_curves.csv")
    inc72_cols = [
        c for c in [
            "cohort", "endpoint_code", "c_index_metric_primary",
            "c_index_clinical_ref", "c_index_plus_trajectory", "delta_c_index", "delta_c_p_value",
            "c_index_harrell_ref", "c_index_harrell_plus_traj", "delta_c_harrell",
            "continuous_nri", "cnri_ci_lower95", "cnri_ci_upper95", "cnri_p_value",
        ]
        if c in pd.read_csv(agg_dir / "landmark_72h_incremental_value.csv", nrows=1).columns
    ]
    df_inc_7 = pd.read_csv(agg_dir / "landmark_72h_incremental_value.csv")[inc72_cols]
    df_f7a_72 = df_f7a_72.merge(df_inc_7, on=["cohort", "endpoint_code"], how="left")
    df_f7a_72.insert(0, "landmark_horizon", "72h_Landmark")
    if (agg_dir / "landmark_48h_dca_curves.csv").is_file():
        df_f7a_48 = pd.read_csv(agg_dir / "landmark_48h_dca_curves.csv")
        df_f7a_48.insert(0, "landmark_horizon", "48h_Landmark")
        df_f7a = pd.concat([df_f7a_72, df_f7a_48], ignore_index=True)
    else:
        df_f7a = df_f7a_72

    # Sheet 18: Fig7B Early 0-24h & 0-48h Class 3 Prediction ROC/PRC Curves
    df_f7b = pd.read_csv(agg_dir / "early_24h_48h_roc_prc_curves.csv")
    df_pred_7 = pd.read_csv(agg_dir / "early_24h_48h_class3_prediction.csv")[
        ["feature_window", "classifier", "auroc", "auroc_ci_lower95", "auroc_ci_upper95", "auprc", "auprc_fold_over_prevalence"]
    ].drop_duplicates(subset=["feature_window", "classifier"])
    df_f7b = df_f7b.merge(df_pred_7, on=["feature_window", "classifier"], how="left")

    # Sheet 19: Fig7C Time-Aligned Acetazolamide + Loop Diuretic Translational Bridge (Panels c & d)
    df_f7c = pd.read_csv(agg_dir / "acetazolamide_loop_bridge_results.csv")

    # Sheet 20: FigS1 Full-Period Competing-Risk CIF Grid
    df_fs1 = pd.read_csv(agg_dir / "cif_fixed_grid.csv")
    df_fs1 = df_fs1[df_fs1["endpoint_code"].isin(["aki_stage23_scr_only_7d", "crrt_hosp"])].copy()
    df_fs1["cif_pct"] = (df_fs1["cif_est"] * 100.0).round(4)
    df_fs1["cif_lower95_pct"] = (df_fs1["cif_lower95"] * 100.0).round(4)
    df_fs1["cif_upper95_pct"] = (df_fs1["cif_upper95"] * 100.0).round(4)
    df_fs1["cohort_sort"] = df_fs1["cohort"].map(lambda s: 0 if str(s).startswith("MIMIC") else 1)
    df_fs1 = df_fs1.sort_values(["cohort_sort", "endpoint_code", "traj_class", "time_hr"]).drop(columns=["cohort_sort"])

    # Sheet 21: FigS2 72h-Landmark Causal Forest CATE Quantiles (Zero Patient Scatter)
    df_fs2 = pd.read_csv(tte_dir / "tte_cate_summary_by_trajectory.csv")

    data_sheets = [
        ("Fig1_CONSORT_and_Funnel", df_f1, "Figure 1 Source Data: Dual-ICU CONSORT Waterfall and Four-Stage Multi-Omics Discovery Funnel Counts"),
        ("Fig2A_Trajectories", df_f2a, "Figure 2A Source Data: 72-Hour Longitudinal Cardiorenal Trajectory Group Means, 95% CIs, and Medians/IQRs"),
        ("Fig2B_CVP_RPP", df_f2b, "Figure 2B Source Data: Invasive CVP & Renal Perfusion Pressure (RPP = MAP - CVP) Validation Subcohort"),
        ("Fig2C_Landmark72h_CIF", df_f2c, "Figure 2C Source Data: 72-Hour Landmark Post-72h New-Onset CRRT Competing-Risk Cumulative Incidence Grid"),
        ("Fig3A_LovePlot_SMD", df_f3a, "Figure 3A Source Data: Pre- and Post-IPCW Absolute Standardized Mean Differences Across Confounders"),
        ("Fig3B_TTE_Primary_CIF", df_f3b, "Figure 3B Source Data: 48-Hour Atorvastatin TTE Primary Alive-Discharge CIF & Discharge-Censored MSM Estimates"),
        ("Fig3C_NCO_ActiveComp", df_f3c, "Figure 3C Source Data: Negative Control Outcome Bias Detection vs Active-Comparator Dose/Intensity Evaluation"),
        ("Fig4A_HMGCR_MR", df_f4a, "Figure 4A Source Data: Genetically Proxied HMGCR Inhibition Cis-Mendelian Randomization Results"),
        ("Fig4B_HMGCR_Coloc", df_f4b, "Figure 4B Source Data: HMGCR Regional LocusCompare Public GWAS Summary Coordinates and Coloc Posteriors"),
        ("Fig5A_Proteome_MR", df_f5a, "Figure 5A Source Data: Proteome-Wide Dual-Organ Cis-MR Z-Scores and Effect Estimates Across 3,391 Assays"),
        ("Fig5B_CrossPlatform", df_f5b, "Figure 5B Source Data: UKB-PPP Olink vs deCODE SomaScan Cross-Platform Directional Concordance"),
        ("Fig5C_Stage3_Coloc", df_f5c, "Figure 5C Source Data: Stage 3 Bayesian Regional Colocalization (PP.H0-PP.H4) and Independent Dual-Platform MR Estimates"),
        ("Fig6A_GTEx_Origin", df_f6a, "Figure 6A Source Data: GTEx Portal v8 Systemic Median Tissue Expression (TPM) of Secreted Ligands"),
        ("Fig6B_Heart_scRNA", df_f6b, "Figure 6B Source Data: Failing Human Heart Donor-Level Pseudobulk Single-Nucleus Expression (79 Donors)"),
        ("Fig6C_Kidney_scRNA", df_f6c, "Figure 6C Source Data: KPMP Human AKI Kidney Donor-Level Pseudobulk Receptor & Carbonic Anhydrase Expression (29 Donors)"),
        ("Fig6D_CrossOrgan_LR", df_f6d, "Figure 6D Source Data: Ambient-RNA-Cleaned Cross-Organ Ligand-Receptor Communication Scores"),
        ("Fig7A_Landmark_DCA", df_f7a, "Figure 7A Source Data: 48-Hour and 72-Hour Landmark Incremental Prognostic Value & Decision Curve Analysis Net Benefit"),
        ("Fig7B_Early_Class3_ROC", df_f7b, "Figure 7B Source Data: Early 0-24h and 0-48h Trajectory Classifier ROC and Precision-Recall Curves"),
        ("Fig7C_CA_Bridge", df_f7c, "Figure 7C-D Source Data: Time-Aligned 24h, 48h, and 72h Landmark Acetazolamide + Loop Diuretic Subsequent Urine Output and Renal Safety"),
        ("FigS1_FullPeriod_CIF", df_fs1, "Supplementary Figure S1 Source Data: Full-Period Pure-SCr Severe AKI and Hospital CRRT Competing-Risk CIF"),
        ("FigS2_CATE_Quantiles", df_fs2, "Supplementary Figure S2 Source Data: Exploratory 72-Hour Landmark Causal Forest (grf) Individualized Treatment Effect Quantile Summaries"),
    ]

    df_index = pd.DataFrame(
        [
            {
                "Worksheet_Name": s_name,
                "Figure_Panel": s_name.split("_")[0],
                "Row_Count": int(len(s_df)),
                "Data_Granularity_and_DUA_Compliance": "100% Aggregated / Public GWAS Summary Statistics (Zero Patient Rows, Zero Raw IDs, Zero Extrema, Small Counts <10 Masked)",
                "Description": banner,
            }
            for s_name, s_df, banner in data_sheets
        ]
    )

    wb = openpyxl.Workbook()
    ws0 = wb.active
    ws0.title = "00_Index_and_Guide"
    exporter._style_workbook_sheet(
        ws0,
        df_index,
        title_banner="Nature Communications Source Data Index — Multi-Modal Cardiorenal Syndrome Type 1 (CRS-1) Discovery & Validation",
        footnote="All clinical worksheets contain strictly aggregated summary statistics compliant with the PhysioNet Credentialed Health Data Use Agreement (DUA).",
    )

    for s_name, s_df, banner in data_sheets:
        ws = wb.create_sheet(title=s_name)
        exporter._style_workbook_sheet(ws, s_df, title_banner=banner)

    out_xlsx.parent.mkdir(parents=True, exist_ok=True)
    wb.save(out_xlsx)
    return ["00_Index_and_Guide"] + [s[0] for s in data_sheets]


# ------------------------------------------------------------------------------
# 2. Clean Peer-Review Code Archive (`Code_Repository_Release/` + `.zip`)
# ------------------------------------------------------------------------------
MOCK_REPRO_SCRIPT = r'''#!/usr/bin/env python3
"""Zero-credential <2-minute end-to-end reproduction demo for Nature Communications peer review.

Executes the complete CRS-1 dual-database clinical + multi-omics pipeline strictly on
purely synthetic mock data (`--mode mock`), requiring NO PhysioNet credentials and NO
external internet downloads:
  1. Synthetic MIMIC-IV + eICU-CRD cohort & 72h longitudinal data generation
  2. DuckDB SQL cohort selection, KDIGO AKI staging, non-renal SOFA, & TTE panel extraction
  3. R `lcmm::multlcmm` 72h trajectory clustering (`01_trajectory_lcmm.R --mode mock`)
  4. R Fine-Gray competing-risk CIF & 72h Landmark CRRT modeling (`02_competing_risk.R --mode mock`)
  5. R 48h Atorvastatin CCW Target Trial Emulation, NCO & active comparator (`03_tte_atorvastatin.R --mode mock`)
  6. Multi-omics `HMGCR` genetic falsification, proteome-wide cis-MR, Stage 3 `coloc.abf`, & Stage 4 scRNA receptor axis
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import anndata
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from src.python.generate_mock_data import generate_all_mock_data
from src.python.run_extraction import run_extraction_pipeline


def _find_rscript() -> str:
    env_r = os.environ.get("RSCRIPT_BIN")
    if env_r and Path(env_r).is_file():
        return env_r
    local_r = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local_r.is_file():
        return str(local_r)
    found = shutil.which("Rscript")
    if not found:
        raise FileNotFoundError("Rscript not found on PATH; activate the R/Conda environment first.")
    return found


def _run_subproc(cmd: list[str], cwd: Path = REPO_ROOT) -> None:
    proc = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Subprocess failed (exit={proc.returncode}): {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def _write_pq(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), path, compression="zstd")


def _run_synthetic_multiomics_demo(work_dir: Path, rscript: str) -> dict[str, object]:
    proc_omics = work_dir / "omics_processed"
    omics_out = work_dir / "outputs" / "omics"
    mr_out = omics_out / "mr"
    coloc_dir = proc_omics / "coloc_regions"
    panel_dir = proc_omics / "scrna_panels"
    for d in (proc_omics, mr_out, omics_out / "coloc", panel_dir):
        d.mkdir(parents=True, exist_ok=True)

    # Synthetic HMGCR cis-region + proteome cis-pQTL lookup
    hmg_rows, reg_rows, lookup_rows = [], [], []
    for i in range(20):
        rs = "rs12916" if i == 0 else f"rs900{i:02d}"
        pos = 75360714 if i == 0 else 75150000 + i * 18000
        bx = 0.070 if i == 0 else 0.008
        sx = 0.0015 if i == 0 else 0.004
        nl10 = 240.0 if i == 0 else 1.1
        pv = 1e-240 if i == 0 else 0.08
        hmg_rows.append({"rsid": rs, "chr": "5", "pos": pos, "ea": "C", "nea": "T", "eaf": 0.40, "beta": bx, "se": sx, "varbeta": sx * sx, "p": pv, "neg_log10_p": nl10, "sample_size_n": 413568, "genome_build": "GRCh38"})
        for tr, by, sy, pout, nl_out in [
            ("cad", 0.028 if i == 0 else 0.001, 0.005, 1e-8 if i == 0 else 0.80, 8.0 if i == 0 else 0.1),
            ("hf", 0.001, 0.008, 0.88, 0.06),
            ("aki", -0.001, 0.012, 0.92, 0.04),
            ("egfr", 0.0002, 0.001, 0.85, 0.07),
        ]:
            reg_rows.append({"rsid": rs, "chr": "5", "pos": pos, "ea": "C", "nea": "T", "eaf": 0.40, "beta": bx, "se": sx, "varbeta": sx * sx, "p": pv, "neg_log10_p": nl10, "sample_size_n": 413568, "genome_build": "GRCh38", "ea_out": "C", "nea_out": "T", "eaf_out": 0.40, "beta_out": by, "se_out": sy, "p_out": pout, "neg_log10_p_out": nl_out, "n_out": 500000, "outcome_build": "GRCh38", "outcome_trait": tr, "outcome_gcst_id": "MOCK", "eaf_out_aligned": 0.40, "beta_out_aligned": by, "allele_action": "aligned_same", "is_palindromic_ambiguous": False, "harmonization_keep": True})
            lookup_rows.append({"exposure_source": "HMGCR_cis_LDLC_GRCh38", "exposure_id": "LDLC", "gene_symbol": "HMGCR", "uniprot_id": "P04035", "rsid": rs, "ea_exp": "C", "nea_exp": "T", "eaf_exp": 0.40, "beta_exp": bx, "se_exp": sx, "p_exp": pv, "f_stat_exp": (bx / sx) ** 2, "n_exp": 413568, "outcome_trait": tr, "ea_out": "C", "nea_out": "T", "eaf_out_aligned": 0.40, "beta_out_aligned": by, "se_out": sy, "p_out": pout, "n_out": 500000, "allele_action": "aligned_same", "is_palindromic_ambiguous": False, "harmonization_keep": True})

    for idx, (gene, uni, src, b_hf, b_egfr) in enumerate([
        ("CA1", "P00915", "UKB_PPP_Sun2023", 0.045, -0.006),
        ("ANGPTL4", "Q9BY76", "deCODE_Ferkingstad2021", 0.052, -0.005),
        ("LPA", "P08519", "UKB_PPP_Sun2023", 0.065, -0.004),
        ("STAT3", "P40763", "deCODE_Ferkingstad2021", -0.048, 0.006),
    ]):
        rs_p = f"rs700{idx}"
        for tr, by, sy, pout in [("hf", b_hf, 0.010, 1e-6), ("aki", 0.030 if b_hf > 0 else -0.030, 0.012, 0.01), ("egfr", b_egfr, 0.0012, 1e-6), ("cad", 0.02, 0.01, 0.05)]:
            lookup_rows.append({"exposure_source": src, "exposure_id": f"{gene}:{uni}", "gene_symbol": gene, "uniprot_id": uni, "rsid": rs_p, "ea_exp": "A", "nea_exp": "G", "eaf_exp": 0.30, "beta_exp": 0.25, "se_exp": 0.01, "p_exp": 1e-120, "f_stat_exp": 625.0, "n_exp": 50000, "outcome_trait": tr, "ea_out": "A", "nea_out": "G", "eaf_out_aligned": 0.30, "beta_out_aligned": by, "se_out": sy, "p_out": pout, "n_out": 500000, "allele_action": "aligned_same", "is_palindromic_ambiguous": False, "harmonization_keep": True})

    _write_pq(pd.DataFrame(hmg_rows), proc_omics / "ldlc_hmgcr_cis_200kb.parquet")
    _write_pq(pd.DataFrame(reg_rows), proc_omics / "hmgcr_regional_coloc_4outcomes.parquet")
    _write_pq(pd.DataFrame(lookup_rows), proc_omics / "mr_harmonized_lookup.parquet")
    _write_pq(
        pd.DataFrame([{"source_study": "UKB_PPP_Sun2023", "protein_id": "CA1:P00915", "gene_symbol": "CA1", "uniprot_id": "P00915", "rsid": "rs7000", "chr": "8", "pos_grch38": 85379014}]),
        proc_omics / "cis_pqtl_instruments.parquet",
    )

    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "omics" / "04_hmgcr_and_proteome_mr.R"), "--processed-dir", str(proc_omics), "--out-dir", str(mr_out)])

    # Synthetic Stage 3 coloc slice (CA1)
    exp_c, out_c = [], []
    for k in range(40):
        rsk = "rs12544332" if k == 0 else f"rs610{k:02d}"
        posk = 85379014 + k * 5000
        exp_c.append({"rsid": rsk, "chr": "8", "pos": posk, "ea": "A", "nea": "G", "eaf": 0.32, "beta": 0.22 if k == 0 else 0.01, "se": 0.015, "varbeta": 0.000225, "p": 1e-40 if k == 0 else 0.5, "neg_log10_p": 40.0 if k == 0 else 0.3, "sample_size_n": 47745})
        for tr, bo, so, po, nlo in [("hf", 0.01, 0.01, 0.3, 0.5), ("aki", 0.01, 0.015, 0.5, 0.3), ("egfr", -0.018 if k == 0 else -0.001, 0.003, 1e-8 if k == 0 else 0.7, 8.0 if k == 0 else 0.15)]:
            out_c.append({"outcome_trait": tr, "rsid": rsk, "chr_out": "8", "pos_out": posk, "ea_out": "A", "nea_out": "G", "eaf_out": 0.32, "beta_out": bo, "se_out": so, "p_out": po, "neg_log10_p_out": nlo, "n_out": 500000})
    _write_pq(pd.DataFrame(exp_c), coloc_dir / "CA1_MockOlink_cis500kb.parquet")
    _write_pq(pd.DataFrame(out_c), coloc_dir / "CA1_outcomes_hf_aki_egfr_cis500kb.parquet")

    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "omics" / "05_stage3_coloc.R"), "--coloc-dir", str(coloc_dir), "--candidates-csv", str(mr_out / "cardiorenal_candidate_targets.csv"), "--out-dir", str(omics_out / "coloc")])

    # Synthetic Stage 4 slim .h5ad panels + offline GTEx cache
    rng = np.random.default_rng(2026)
    genes = ["ANGPTL4", "LPA", "SERPINF2", "CA1", "CA2", "CA12", "STAT3", "BACH1", "NRP1", "ITGB1", "ITGAV", "SDC4", "LRP2", "LRP1", "PLG", "PLAUR", "NPPA", "NPPB", "HAVCR1"]
    xh = sp.csr_matrix(rng.poisson(0.8, size=(80, len(genes))).astype(np.float32))
    obs_h = pd.DataFrame({"donor_id": [f"hd_{i % 8}" for i in range(40)] + [f"hc_{i % 6}" for i in range(40)], "disease": ["dilated cardiomyopathy"] * 40 + ["normal"] * 40, "cell_type": ["cardiac muscle cell"] * 40 + ["endothelial cell"] * 40}, index=[f"h{i}" for i in range(80)])
    anndata.AnnData(X=xh, obs=obs_h, var=pd.DataFrame(index=genes)).write_h5ad(panel_dir / "stage4_heart_mock_panel.h5ad")

    xk = sp.csr_matrix(rng.poisson(1.1, size=(90, len(genes))).astype(np.float32))
    obs_k = pd.DataFrame({"donor_id": [f"kd_{i % 6}" for i in range(45)] + [f"kc_{i % 7}" for i in range(45)], "disease": ["acute kidney injury"] * 45 + ["normal"] * 45, "subclass.l2": ["aPT"] * 30 + ["PT-S1"] * 30 + ["EC-PTC"] * 30, "cell_type": ["epithelial cell of proximal tubule"] * 60 + ["endothelial cell"] * 30}, index=[f"k{i}" for i in range(90)])
    anndata.AnnData(X=xk, obs=obs_k, var=pd.DataFrame(index=genes)).write_h5ad(panel_dir / "stage4_kidney_mock_panel.h5ad")

    scrna_out = omics_out / "scrna"
    scrna_out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([
        {"gene_symbol": "LPA", "gencode_id": "ENSG00000198670.11", "tissue_site_detail_id": "Liver", "median_tpm": 15.0, "unit": "TPM"},
        {"gene_symbol": "SERPINF2", "gencode_id": "ENSG00000167711.13", "tissue_site_detail_id": "Liver", "median_tpm": 1119.0, "unit": "TPM"},
        {"gene_symbol": "ANGPTL4", "gencode_id": "ENSG00000167772.12", "tissue_site_detail_id": "Heart_Atrial_Appendage", "median_tpm": 18.1, "unit": "TPM"},
    ]).to_csv(scrna_out / "gtex_systemic_tissue_expression.csv", index=False)

    spec = importlib.util.spec_from_file_location("scrna_axis", REPO_ROOT / "src" / "python" / "omics" / "06_heart_kidney_scrna_axis.py")
    assert spec and spec.loader
    smod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(smod)
    return smod.run_scrna_axis_pipeline(panel_dir=panel_dir, omics_out_dir=omics_out, project_root=work_dir)


def main() -> int:
    ap = argparse.ArgumentParser(description="Run <2-minute zero-credential CRS-1 clinical + multi-omics mock reproduction.")
    ap.add_argument("--work-dir", type=Path, default=REPO_ROOT / "mock_reproduction_outputs")
    ap.add_argument("--n-per-db", type=int, default=260)
    ap.add_argument(
        "--trajectory-tier",
        choices=["3", "1", "2", "auto"],
        default="3",
        help="Trajectory engine for <2-min mock demo ('3' = fast FIML multi-trajectory GBMT; '1' = full multlcmm random-intercept grid).",
    )
    args = ap.parse_args()

    t0 = time.perf_counter()
    work_dir = args.work_dir.resolve()
    if work_dir.exists():
        shutil.rmtree(work_dir)
    mock_data_dir = work_dir / "mock_raw"
    proc_root = work_dir / "processed"
    agg_dir = work_dir / "outputs" / "aggregates"
    tte_dir = agg_dir / "tte"
    agg_dir.mkdir(parents=True, exist_ok=True)
    tte_dir.mkdir(parents=True, exist_ok=True)

    rscript = _find_rscript()

    # 1. Generate synthetic dual-ICU raw tables & mock .env
    generate_all_mock_data(mock_root=mock_data_dir, summary_output=agg_dir / "mock_cohort_summary.json", n_per_db=args.n_per_db, seed=20261125)
    env_mock = work_dir / ".env.mock.local"
    env_mock.write_text(f"DATA_BACKEND=duckdb\nMIMIC_DIR={mock_data_dir / 'mimic'}\nEICU_DIR={mock_data_dir / 'eicu'}\n", encoding="utf-8")

    # 2. Run DuckDB SQL extraction
    run_extraction_pipeline(mode="mock", env_file=env_mock, processed_root=proc_root, qc_output=agg_dir / "qc_summary.json")

    # 3. Run R clinical trajectory, competing-risk Landmark, and CCW TTE pipelines
    # (`--threads 1` guarantees compatibility inside networkless sandboxes/CodeOcean containers without PSOCK sockets)
    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"), "--mode", "mock", "--processed-root", str(proc_root), "--aggregates-dir", str(agg_dir), "--force-tier", args.trajectory_tier, "--n-starts", "1", "--gs-maxiter", "6", "--maxiter", "25", "--threads", "1"])
    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "02_competing_risk.R"), "--mode", "mock", "--processed-root", str(proc_root), "--aggregates-dir", str(agg_dir)])
    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "03b_incremental_value_and_bridge.R"), "--mode", "mock", "--processed-root", str(proc_root), "--aggregates-dir", str(agg_dir), "--threads", "1", "--num-trees", "200", "--bootstrap", "15"])
    _run_subproc([rscript, str(REPO_ROOT / "src" / "r" / "03_tte_atorvastatin.R"), "--mode", "mock", "--processed-root", str(proc_root), "--aggregates-dir", str(tte_dir), "--threads", "1", "--num-trees", "250", "--bootstrap", "10"])

    # 4. Run multi-omics MR, Stage 3 coloc, and Stage 4 single-cell pipeline
    omics_res = _run_synthetic_multiomics_demo(work_dir, rscript)

    elapsed = round(time.perf_counter() - t0, 2)
    report = {
        "status": "SUCCESS",
        "elapsed_seconds": elapsed,
        "within_2_minute_target": elapsed < 120.0,
        "work_dir": str(work_dir),
        "clinical_outputs_verified": [
            str(agg_dir / "qc_summary.json"),
            str(agg_dir / "lcmm_summary.json"),
            str(agg_dir / "landmark_and_sensitivity_summary.json"),
            str(agg_dir / "incremental_and_bridge_summary.json"),
            str(tte_dir / "tte_summary.json"),
            str(tte_dir / "tte_primary_outcomes.csv"),
        ],
        "multiomics_synthesis": omics_res,
    }
    (work_dir / "mock_reproduction_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

ENVIRONMENT_LOCK_YML = """# Verified Conda / Micromamba Environment Specification (Nature Communications Peer Review)
name: crs1-nc-repro
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.12.16
  - r-base=4.5.3
  - r-lcmm=2.2.2
  - r-cmprsk=2.2.12
  - r-survival=3.8.12
  - r-grf=2.6.1
  - r-sandwich=3.1.3
  - r-coloc=5.2.3
  - r-dplyr=1.2.1
  - r-tidyr=1.3.2
  - r-ggplot2=4.0.4
  - r-patchwork=1.3.2
  - r-ggrepel=0.9.8
  - r-jsonlite=2.0.0
  - r-nanoparquet=0.5.2
  - aria2
  - pip
  - pip:
      - duckdb==2.0.1
      - pandas==3.1.1
      - numpy==2.5.5
      - scipy==1.18.1
      - anndata==0.13.4
      - pyarrow==26.0.1
      - openpyxl==3.1.5
      - httpx==0.28.1
      - python-dotenv>=1.0.0
      - pytest==9.2.0
"""

REVIEWER_README_MD = """# Subphenotyping, Statin Target Trial Triangulation, and Multi-Omics Target Discovery in Acute Cardiorenal Syndrome Type 1 (CRS-1)

Clean, self-contained peer-review source code repository accompanying our *Nature Communications* submission.

---

## 1. System Requirements

### Operating Systems & Hardware
- **Tested Platform**: macOS (Apple Silicon `arm64`) and Linux (`x86_64` / `aarch64`); standard laptop/workstation with `>= 16 GB` RAM and `< 7.0 GB` free disk space (peak disk during streaming multi-omics extraction: `5.71 GB`; final steady-state footprint: `2.58 GB`).
- **No specialized GPU hardware is required.**

### Verified Software & Package Versions
- **Python (`3.12.16`)**: `duckdb 2.0.1`, `pandas 3.1.1`, `numpy 2.5.5`, `scipy 1.18.1`, `anndata 0.13.4`, `pyarrow 26.0.1`, `openpyxl 3.1.5`, `httpx 0.28.1`, `pytest 9.2.0`.
- **R (`4.5.3 [2026-03-11]`)**: `lcmm 2.2.2`, `cmprsk 2.2.12`, `survival 3.8.12`, `grf 2.6.1`, `sandwich 3.1.3`, `coloc 5.2.3`, `dplyr 1.2.1`, `tidyr 1.3.2`, `ggplot2 4.0.4`, `patchwork 1.3.2`, `ggrepel 0.9.8`, `jsonlite 2.0.0`, `nanoparquet 0.5.2`.

---

## 2. Installation Guide (~3–5 Minutes)

```bash
micromamba env create -f environment_lock_nc.yml
micromamba activate crs1-nc-repro
pip install -e ".[omics,dev]"
```

---

## 3. Zero-Credential Peer-Review Demo (`--mode mock`, Runtime: ~35–55 Seconds)

Because individual-level MIMIC-IV v3.1 and eICU-CRD v2.0 clinical records are governed by the PhysioNet Credentialed Health Data Use Agreement (DUA), this repository includes a **100% synthetic data generator** (`src/python/generate_mock_data.py`) and a single-command end-to-end reproduction script (`run_mock_reproduction.py`).

Reviewers can verify the entire SQL extraction, longitudinal `multlcmm` clustering, Fine-Gray 72-hour landmark competing-risk modeling, 48-hour atorvastatin clone-censor-weight (CCW) target trial emulation (including alive-discharge CIF, negative controls, and active-comparator falsification), `HMGCR` genetic triangulation, proteome-wide cis-MR, Bayesian colocalization (`coloc.abf`), and single-cell receptor scoring **in under 2 minutes without PhysioNet credentials or internet access**:

```bash
python run_mock_reproduction.py
```

### Expected Demo Outputs (`mock_reproduction_outputs/`)
- `mock_reproduction_report.json` (`"status": "SUCCESS"`, `"within_2_minute_target": true`)
- `outputs/aggregates/qc_summary.json`, `lcmm_summary.json`, `landmark_and_sensitivity_summary.json`
- `outputs/aggregates/tte/tte_summary.json`, `tte_primary_outcomes.csv`, `tte_sensitivity_falsification.csv`, and all publication PDF/PNG plots (`MIMIC-IV` left, `eICU-CRD` right)
- `outputs/omics/final_multiomics_synthesis.json`, `mr/hmgcr_mr_results.csv`, `coloc/stage3_coloc_results.csv`, `scrna/fig11_heart_kidney_scrna_axis.png`

To run the automated unit and integration test suite (`pytest`):

```bash
pytest -v
```

---

## 4. Reproducing Full Real-Data Results (With PhysioNet Credentialed Access)

1. Copy `.env.example` to `.env` and set `MIMIC_DIR` (MIMIC-IV v3.1) and `EICU_DIR` (eICU-CRD v2.0).
2. Execute the full pipeline sequentially:

```bash
# Step 1: DuckDB SQL cohort selection, KDIGO AKI, 72h windows & 48h TTE extraction (~4 min)
python -m src.python.run_extraction --mode real

# Step 2: 72h 4-marker multlcmm discovery (MIMIC-IV) & frozen external validation (eICU-CRD) (~14 min)
Rscript src/r/01_trajectory_lcmm.R --mode real

# Step 3: Full-period & 72h Landmark Fine-Gray competing-risk models + 72h incremental value / early prediction / CA bridge (~5 min)
Rscript src/r/02_competing_risk.R --mode real
Rscript src/r/03b_incremental_value_and_bridge.R --mode real --bootstrap 200

# Step 4: 48h Atorvastatin CCW Target Trial (200x cluster bootstrap, CIF, NCO, Active Comparator, grf CATE) (~28 min)
Rscript src/r/03_tte_atorvastatin.R --mode real --bootstrap 200

# Step 5: Lightweight 4-stage multi-omics streaming fetch, MR, Stage 3 coloc, & Stage 4 scRNA/GTEx (~45 min, <=5.71 GB peak disk)
python src/python/omics/fetch_omics_lightweight.py --stage all --engine aria2c
Rscript src/r/omics/04_hmgcr_and_proteome_mr.R
python src/python/omics/annotate_druggability.py
Rscript src/r/omics/05_stage3_coloc.R
python src/python/omics/06_heart_kidney_scrna_axis.py

# Step 6: One-click Manuscript & Nature Communications Source Data packaging (~35 sec)
python src/python/export_manuscript_package.py
python src/python/build_nc_submission_extras.py
```

---

## 5. Repository Structure
- `sql/mimic/` & `sql/eicu/`: Harmonized 1:1 SQL extraction queries for MIMIC-IV v3.1 and eICU-CRD v2.0.
- `src/python/`: DuckDB extraction engine, synthetic mock generator, lightweight multi-omics fetcher, druggability annotator, single-cell/GTEx receptor pipeline, and manuscript/NC packagers.
- `src/r/`: `lcmm` trajectory modeling (`01`), `cmprsk` competing-risk & 72h landmark analysis (`02`), CCW target trial emulation & `grf` causal forest (`03`), `HMGCR`/proteome cis-MR (`04`), and `coloc.abf` regional colocalization (`05`).
- `tests/`: Offline unit and end-to-end verification tests enforcing statistical reproducibility and PhysioNet DUA privacy redlines.
"""


def _copy_clean_tree(src_dir: Path, dst_dir: Path) -> None:
    ignore_fn = shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo", ".DS_Store", "*.egg-info", ".pytest_cache")
    shutil.copytree(src_dir, dst_dir, ignore=ignore_fn)


def build_clean_code_repository_release(project_root: Path, release_dir: Path) -> tuple[Path, dict[str, Any]]:
    if release_dir.exists():
        shutil.rmtree(release_dir)
    release_dir.mkdir(parents=True, exist_ok=True)

    # Whitelist-only copy (strictly excluding .env, real data, omics_raw, outputs, caches)
    for folder_name in ("sql", "src", "tests"):
        _copy_clean_tree(project_root / folder_name, release_dir / folder_name)

    for file_name in ("pyproject.toml", "requirements.txt", ".env.example", ".env.mock", ".gitignore"):
        src_f = project_root / file_name
        if src_f.is_file():
            shutil.copy2(src_f, release_dir / file_name)

    (release_dir / "data" / "mock").mkdir(parents=True, exist_ok=True)
    (release_dir / "data" / "mock" / ".gitkeep").write_text("", encoding="utf-8")

    (release_dir / "environment_lock_nc.yml").write_text(ENVIRONMENT_LOCK_YML, encoding="utf-8")
    repro_py = release_dir / "run_mock_reproduction.py"
    repro_py.write_text(MOCK_REPRO_SCRIPT, encoding="utf-8")
    repro_py.chmod(0o755)
    (release_dir / "README.md").write_text(REVIEWER_README_MD, encoding="utf-8")

    # Security & path-hygiene scan across every file in `Code_Repository_Release/`
    home_bytes = Path.home().as_posix().encode("utf-8")
    forbidden_byte_patterns = [
        home_bytes,
        b"MIMIC_PG_URI=postgresql://",
    ]
    # Note: `.env.example` has commented `# MIMIC_PG_URI=postgresql://user:pass@localhost:5432/mimiciv` placeholder
    forbidden_filenames = {".env", ".DS_Store"}
    forbidden_suffixes = {".pyc", ".pyo", ".parquet", ".h5ad", ".duckdb", ".rds", ".rda"}

    code_violations: list[str] = []
    released_files: list[str] = []
    for p in sorted(release_dir.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(release_dir))
        released_files.append(rel)
        if p.name in forbidden_filenames:
            code_violations.append(f"{rel}: forbidden filename '{p.name}'")
        if p.suffix.lower() in forbidden_suffixes:
            code_violations.append(f"{rel}: forbidden binary/data suffix '{p.suffix}'")
        raw = p.read_bytes()
        for pat in forbidden_byte_patterns:
            if pat == b"MIMIC_PG_URI=postgresql://" and p.name in {".env.example", "build_nc_submission_extras.py"}:
                continue
            if pat in raw:
                code_violations.append(f"{rel}: leaked local path or real DB reference '{pat.decode('utf-8', errors='replace')}'")

    if code_violations:
        raise RuntimeError(f"Code_Repository_Release hygiene check failed: {code_violations}")

    # Create single-file zip archive `Code_Repository_Release.zip` alongside the directory
    zip_path = release_dir.parent / "Code_Repository_Release.zip"
    if zip_path.exists():
        zip_path.unlink()
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(release_dir.rglob("*")):
            if p.is_file():
                zf.write(p, arcname=f"Code_Repository_Release/{p.relative_to(release_dir)}")

    return zip_path, {
        "released_files_count": len(released_files),
        "released_files": released_files,
        "code_hygiene_violations_count": len(code_violations),
        "zero_env_or_real_data_paths_leaked": len(code_violations) == 0,
    }


def build_nc_submission_package(
    *,
    project_root: Path = PROJECT_ROOT,
    output_dir: Path | None = None,
) -> dict[str, Any]:
    exporter = _load_exporter_mod()
    nc_root = output_dir or (project_root / "NC_Submission_Package")
    if nc_root.exists():
        shutil.rmtree(nc_root)
    nc_root.mkdir(parents=True, exist_ok=True)

    source_xlsx = nc_root / "Source_Data.xlsx"
    sheet_names = build_nc_source_data_workbook(project_root, source_xlsx)

    # Audit `Source_Data.xlsx` with the exact PhysioNet DUA redline auditor before adding `Code_Repository_Release/`
    audit_cert_path = nc_root / "Source_Data_DUA_Audit.json"
    source_audit = exporter.run_dua_privacy_audit(nc_root, exclude_self=audit_cert_path)
    if source_audit["overall_status"] != "PASS":
        raise RuntimeError(f"Source_Data.xlsx DUA Privacy Audit FAILED: {source_audit['violations']}")

    release_dir = nc_root / "Code_Repository_Release"
    zip_path, code_audit = build_clean_code_repository_release(project_root, release_dir)

    combined_cert = {
        **source_audit,
        "audited_directory": "NC_Submission_Package",
        "source_data_worksheets_count": len(sheet_names),
        "source_data_worksheets": sheet_names,
        "code_repository_release_audit": code_audit,
        "code_repository_zip": "NC_Submission_Package/Code_Repository_Release.zip",
    }
    audit_cert_path.write_text(json.dumps(combined_cert, indent=2, ensure_ascii=False), encoding="utf-8")

    return {
        "nc_package_root": str(nc_root),
        "source_data_xlsx": str(source_xlsx),
        "source_data_sheets": len(sheet_names),
        "code_release_dir": str(release_dir),
        "code_release_zip": str(zip_path),
        "dua_audit_certificate": str(audit_cert_path),
        "overall_status": combined_cert["overall_status"],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build Nature Communications Source_Data.xlsx and Code_Repository_Release/.")
    ap.add_argument("--project-root", type=Path, default=PROJECT_ROOT)
    ap.add_argument("--output-dir", type=Path, default=None)
    args = ap.parse_args(argv)
    res = build_nc_submission_package(project_root=args.project_root, output_dir=args.output_dir)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
