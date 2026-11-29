"""End-to-end verification tests for `final_multiomics_synthesis.json` & `Manuscript_Tables_and_Figures/`."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import openpyxl
import pandas as pd
import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PKG_ROOT = PROJECT_ROOT / "Manuscript_Tables_and_Figures"

pytestmark = pytest.mark.skipif(
    not PKG_ROOT.exists(),
    reason="Real-data Manuscript_Tables_and_Figures/ is absent in standalone credential-free mock clone.",
)


def _load_exporter():
    mod_path = PROJECT_ROOT / "src" / "python" / "export_manuscript_package.py"
    spec = importlib.util.spec_from_file_location("export_manuscript_package", mod_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_synthesis_json_dynamic_counts_and_scrna_hygiene() -> None:
    syn_path = PROJECT_ROOT / "outputs" / "omics" / "final_multiomics_synthesis.json"
    assert syn_path.exists(), "Missing final_multiomics_synthesis.json"
    syn = json.loads(syn_path.read_text(encoding="utf-8"))

    p1 = syn["pillar_1_clinical_dual_icu_anchor"]
    assert (
        p1["discovery_cohort"]
        == "MIMIC-IV v3.1 (N = 8,612 CRS-1 ICU admissions; N = 8,612 trajectory-assigned; N = 7,781 72h-Landmark eligible; N = 7,322 TTE eligible; N = 6,811 enteral-capable TTE)"
    )
    assert (
        p1["validation_cohort"]
        == "eICU-CRD v2.0, 190 qualified hospitals (N = 9,222 CRS-1 ICU admissions; N = 9,216 trajectory-assigned [<10 without valid 72h windows]; N = 7,534 72h-Landmark eligible; N = 8,330 TTE eligible; N = 5,172 enteral-capable TTE)"
    )

    totals = p1["cohort_counts_verified"]["combined_totals"]
    assert totals == {
        "crs1_admissions": 17834,
        "trajectory_assigned": 17828,
        "landmark_72h_eligible": 15315,
        "tte_eligible": 15652,
        "enteral_tte_eligible": 11983,
    }

    # Verify exact match with TTE table below
    for row in p1["atorvastatin_tte_primary_summary"]:
        if "MIMIC" in row["cohort"]:
            assert int(row["n_eligible_masked"]) == p1["cohort_counts_verified"]["mimic_iv"]["tte_eligible"] == 7322
        elif "eICU" in row["cohort"]:
            assert int(row["n_eligible_masked"]) == p1["cohort_counts_verified"]["eicu_crd"]["tte_eligible"] == 8330

    # Verify scRNA hygiene fixes (`Heart:Myeloid` centered-residual isolated from log1p fold-change & brush-border `LRP2` ambient RNA filtered)
    p6 = syn["pillar_6_stage4_scrna_and_gtex_origin_tracing"]
    assert int(p6["ambient_rna_filtered_pairs_n"]) > 0

    for row in p6["axis_a_cardiac_angptl4_in_situ_secretion"]:
        if row.get("matrix_scale_type") == "centered_scaled_residual":
            assert row["mean_log1p_disease"] is None or pd.isna(row["mean_log1p_disease"])
            assert row["delta_centered_z_disease_vs_control"] is not None
        else:
            assert float(row["mean_log1p_disease"]) >= 0.0
            assert float(row["mean_log1p_control"]) >= 0.0

    for lr_row in p6["top_cross_organ_ligand_receptor_axes"]:
        if lr_row["receptor"] == "LRP2" and lr_row["receiver_compartment"].startswith("Kidney:"):
            assert lr_row["receiver_compartment"] in {
                "Kidney:PT_Canonical_Proximal_Tubule",
                "Kidney:aPT_Injured_Proximal_Tubule",
            }


def test_manuscript_package_completeness_and_cross_table_reconciliation() -> None:
    assert PKG_ROOT.exists(), "Manuscript_Tables_and_Figures/ not generated yet"
    exporter = _load_exporter()

    # 01_Main_Tables
    t_dir = PKG_ROOT / "01_Main_Tables"
    t1_csv = t_dir / "Table_1_Baseline_and_72h_Trajectories.csv"
    t2_csv = t_dir / "Table_2_Landmark72h_and_Atorvastatin_TTE.csv"
    t3_csv = t_dir / "Table_3_Proteome_MR_Coloc_and_2026_Druggability.csv"
    main_xlsx = t_dir / "Main_Tables_1_to_3.xlsx"
    for p in (t1_csv, t2_csv, t3_csv, main_xlsx):
        assert p.exists() and p.stat().st_size > 200, f"Missing or empty {p}"

    df_t1 = pd.read_csv(t1_csv)
    assert "MIMIC_Overall (N=8,612)" in df_t1.columns
    assert "eICU_Overall (N=9,216)" in df_t1.columns
    # Left-MIMIC before Right-eICU column order
    assert df_t1.columns.get_loc("MIMIC_Overall (N=8,612)") < df_t1.columns.get_loc("eICU_Overall (N=9,216)")
    # Strict Domain 1 -> 2 -> 3 -> 4 -> 5 monotonic ordering & renamed non-dialysis CKD label
    dom_nums = [int(str(d).split(".", 1)[0]) for d in df_t1["Domain"]]
    assert dom_nums == sorted(dom_nums) and set(dom_nums) == {1, 2, 3, 4, 5}
    assert "Baseline non-dialysis CKD, n (%)" in set(df_t1["Characteristic"])
    assert "Baseline CKD Stage 3-4, n (%)" not in set(df_t1["Characteristic"])

    df_t2 = pd.read_csv(t2_csv)
    assert "MIMIC_Primary / cNRI P Value" in df_t2.columns
    assert "eICU_Primary / cNRI P Value" in df_t2.columns
    assert "7781" in set(df_t2["MIMIC_Eligible_N"].astype(str))
    assert "7534" in set(df_t2["eICU_Eligible_N"].astype(str))
    assert "7322" in set(df_t2["MIMIC_Eligible_N"].astype(str))
    assert "8330" in set(df_t2["eICU_Eligible_N"].astype(str))

    df_t3 = pd.read_csv(t3_csv)
    assert len(df_t3) == 12
    assert list(df_t3.columns) == [
        "Partition",
        "Gene",
        "Direction",
        "Primary Platform (F)",
        "HF OR (95% CI, P)",
        "AKI OR (95% CI, P)",
        "eGFR Beta (95% CI, q)",
        "Top Coloc Trait (PP.H4 / PP.H3)",
        "Secretome",
        "2026 Stage",
        "Clinical Trial / Drug Anchor",
    ]
    t3_blob = df_t3.to_csv(index=False)
    assert "| Auto:" not in t3_blob
    assert ",nan" not in t3_blob.lower()
    assert "METHOCARBAMOL" not in t3_blob and "POLMACOXIB" not in t3_blob
    assert "HF-concordant (eGFR platform-specific)" in t3_blob
    assert "Preclinical genetic target" in t3_blob
    assert df_t3.loc[df_t3["Gene"] == "MANEA", "Secretome"].iloc[0] == "Golgi Membrane Endo-Mannosidase"
    prot_drugs = " ".join(df_t3.loc[df_t3["Direction"].str.startswith("Protective"), "Clinical Trial / Drug Anchor"].tolist())
    assert "PROTAC" not in prot_drugs
    spec_n = (df_t3["Partition"].str.startswith("Part A")).sum()
    bench_n = (df_t3["Partition"].str.startswith("Part B")).sum()
    assert spec_n == 10 and bench_n == 2

    wb_main = openpyxl.load_workbook(main_xlsx, read_only=True)
    assert wb_main.sheetnames == ["Table_1_Trajectories", "Table_2_Landmark_and_TTE", "Table_3_Proteome_Targets"]
    wb_main.close()

    # 02_Main_Figures (PDF + 600 DPI PNG, Figures 1-7)
    f_dir = PKG_ROOT / "02_Main_Figures"
    expected_figs = [
        "Figure_1_Study_Overview_and_CONSORT_Flow",
        "Figure_2_72h_Cardiorenal_Trajectories_and_Landmark_CIF",
        "Figure_3_Atorvastatin_TTE_NCO_and_Active_Comparator",
        "Figure_4_HMGCR_Genetic_Falsification_and_Coloc",
        "Figure_5_Proteome_Wide_MR_and_Regional_Coloc",
        "Figure_6_GTEx_Origin_and_Heart_Kidney_scRNA_Receptor_Axis",
        "Figure_7_Incremental_Value_Early_Prediction_and_CA_Bridge",
    ]
    for stem in expected_figs:
        pdf_p = f_dir / f"{stem}.pdf"
        png_p = f_dir / f"{stem}.png"
        assert pdf_p.exists() and pdf_p.stat().st_size > 5_000, f"Missing PDF {pdf_p}"
        assert png_p.exists() and png_p.stat().st_size > 50_000, f"Missing PNG {png_p}"
        w_px, h_px, dpi = exporter.inspect_png_dimensions_and_dpi(png_p)
        assert dpi >= 595, f"Expected 600 DPI for {png_p.name}, got {dpi}"
        assert w_px >= 8_000 and h_px >= 4_000

    # 03_Supplementary_Materials
    s_dir = PKG_ROOT / "03_Supplementary_Materials"
    supp_xlsx = s_dir / "Supplementary_Tables_S1_to_S8.xlsx"
    assert supp_xlsx.exists() and supp_xlsx.stat().st_size > 20_000
    wb_supp = openpyxl.load_workbook(supp_xlsx, read_only=True)
    assert len(wb_supp.sheetnames) == 8
    wb_supp.close()

    for s_stem in (
        "Figure_S1_Full_Period_Competing_Risk_CIF",
        "Figure_S2_Causal_Forest_CATE_Quantiles",
    ):
        assert (s_dir / f"{s_stem}.pdf").exists()
        w_px, _h_px, dpi = exporter.inspect_png_dimensions_and_dpi(s_dir / f"{s_stem}.png")
        assert dpi >= 595 and w_px >= 6_000


def test_dua_privacy_audit_certificate_all_green() -> None:
    cert_path = PKG_ROOT / "04_Metadata_and_Compliance" / "DUA_Privacy_Audit_Certificate.json"
    readme_path = PKG_ROOT / "04_Metadata_and_Compliance" / "README_Figure_Legends_and_Key_Numbers.md"
    assert cert_path.exists() and readme_path.exists()

    cert = json.loads(cert_path.read_text(encoding="utf-8"))
    assert cert["overall_status"] == "PASS", f"DUA audit failed: {cert['violations']}"
    assert cert["violations_count"] == 0
    assert all(cert["compliance_assertions"].values())
