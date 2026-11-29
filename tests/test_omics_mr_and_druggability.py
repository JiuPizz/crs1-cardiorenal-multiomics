"""Offline sandboxed unit tests for `04_hmgcr_and_proteome_mr.R` and `annotate_druggability.py`."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import subprocess

import httpx
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from src.python.omics.annotate_druggability import annotate_candidates
from src.python.omics.fetch_omics_lightweight import set_test_http_transport


PROJECT_ROOT = Path(__file__).resolve().parents[1]
_LOCAL_RSCRIPT = PROJECT_ROOT / ".r-env" / "bin" / "Rscript"
RSCRIPT_BIN = _LOCAL_RSCRIPT if _LOCAL_RSCRIPT.is_file() else Path(shutil.which("Rscript") or "Rscript")
R_MR_SCRIPT = PROJECT_ROOT / "src" / "r" / "omics" / "04_hmgcr_and_proteome_mr.R"


def _write_pq(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pandas(df, preserve_index=False), path, compression="zstd")


def test_r_hmgcr_coloc_proteome_mr_and_steiger_filtering(tmp_path: Path) -> None:
    proc_dir = tmp_path / "omics_processed"
    out_dir = tmp_path / "mr_out"

    # 1) Synthetic HMGCR LDL-C cis slice (15 SNPs with colocalized peak at rs12916 for CAD, null for HF/AKI)
    hmg_rows = []
    reg_out_rows = []
    lookup_rows = []

    for i in range(15):
        rs = "rs12916" if i == 0 else ("rs17238484" if i == 7 else f"rs800{i:02d}")
        pos = 75360714 if i == 0 else (75140000 + i * 25000)
        bx = 0.070 if i == 0 else (0.055 if i == 7 else 0.008)
        sx = 0.0015 if i in (0, 7) else 0.004
        nl10 = 250.0 if i == 0 else (140.0 if i == 7 else 1.2)
        p_v = 1e-250 if i == 0 else (1e-140 if i == 7 else 0.06)

        hmg_rows.append(
            {
                "rsid": rs,
                "chr": "5",
                "pos": pos,
                "ea": "C",
                "nea": "T",
                "eaf": 0.40,
                "beta": bx,
                "se": sx,
                "varbeta": sx * sx,
                "p": p_v,
                "neg_log10_p": nl10,
                "sample_size_n": 413568,
                "genome_build": "GRCh38",
            }
        )

        # CAD colocalizes with rs12916 (C raises LDL-C and raises CAD -> statin -1 SD LDL-C lowers CAD OR < 1!)
        for tr, by, sy, pout, nl_out in [
            ("cad", 0.029 if i == 0 else (0.022 if i == 7 else 0.001), 0.005, 6.5e-9 if i == 0 else 0.70, 8.2 if i == 0 else 0.15),
            ("hf", 0.001, 0.009, 0.91, 0.04),
            ("aki", 0.002, 0.015, 0.89, 0.05),
            ("egfr", 0.0002, 0.0005, 0.68, 0.17),
        ]:
            reg_out_rows.append(
                {
                    "rsid": rs,
                    "pos": pos,
                    "ea": "C",
                    "nea": "T",
                    "eaf": 0.40,
                    "beta": bx,
                    "se": sx,
                    "neg_log10_p": nl10,
                    "sample_size_n": 413568,
                    "outcome_trait": tr,
                    "outcome_gcst_id": "GCST_MOCK",
                    "eaf_out_aligned": 0.40,
                    "beta_out_aligned": by,
                    "se_out": sy,
                    "p_out": pout,
                    "neg_log10_p_out": nl_out,
                    "n_out": 500000,
                    "harmonization_keep": True,
                }
            )
            if i in (0, 7):
                lookup_rows.append(
                    {
                        "exposure_source": "HMGCR_cis_LDLC_GRCh38",
                        "exposure_id": "LDLC_HMGCR_cis",
                        "gene_symbol": "HMGCR",
                        "uniprot_id": "P04035",
                        "rsid": rs,
                        "ea_exp": "C",
                        "nea_exp": "T",
                        "eaf_exp": 0.40,
                        "beta_exp": bx,
                        "se_exp": sx,
                        "p_exp": p_v,
                        "neg_log10_p_exp": nl10,
                        "f_stat_exp": (bx / sx) ** 2,
                        "n_exp": 413568,
                        "ea_out": "C",
                        "nea_out": "T",
                        "eaf_out": 0.40,
                        "beta_out": by,
                        "se_out": sy,
                        "p_out": pout,
                        "neg_log10_p_out": nl_out,
                        "n_out": 500000,
                        "outcome_build": "GRCh38",
                        "outcome_trait": tr,
                        "outcome_gcst_id": "GCST_MOCK",
                        "ea_out_raw": "C",
                        "nea_out_raw": "T",
                        "eaf_out_aligned": 0.40,
                        "beta_out_aligned": by,
                        "allele_action": "aligned_same",
                        "is_palindromic_ambiguous": False,
                        "harmonization_keep": True,
                    }
                )

    # 2) Synthetic Proteome Cis-pQTLs testing:
    #   - `NPPB_LIKE` (Tier 1 Pathogenic: beta_HF > 0 FDR<0.05 & beta_AKI > 0 FDR<0.05, passes Steiger on both platforms!)
    #   - `UMOD_LIKE` (Tier 2 Protective: beta_HF < 0 P=0.008 & beta_eGFR > 0 FDR<0.05, passes Steiger!)
    #   - `GFR_ARTIFACT` (Reverse-causal GFR retention trap: tiny protein R2 in N=50000, HUGE eGFR R2 in N=50000 -> MUST BE REJECTED BY STEIGER!)
    pqtl_meta_rows = []
    prot_specs = [
        ("UKB_PPP_Sun2023", "OID_T1", "NPPB_LIKE", "P16860", "rs1001", 54219, 0.45, 0.015, [
            ("hf", 0.090, 0.015, 2.0e-9, 50000),
            ("aki", 0.140, 0.025, 2.1e-8, 50000),
            ("egfr", -0.015, 0.003, 5.0e-7, 50000),
        ]),
        ("deCODE_Ferkingstad2021", "SEQ_T1", "NPPB_LIKE", "P16860", "rs1001", 35559, 0.42, 0.018, [
            ("hf", 0.085, 0.015, 1.5e-8, 50000),
            ("aki", 0.135, 0.025, 6.5e-8, 50000),
            ("egfr", -0.014, 0.003, 3.0e-6, 50000),
        ]),
        ("UKB_PPP_Sun2023", "OID_T2", "UMOD_LIKE", "P07911", "rs2002", 54219, 0.50, 0.020, [
            ("hf", -0.035, 0.015, 0.020, 50000),
            ("aki", -0.030, 0.025, 0.23, 50000),
            ("egfr", 0.028, 0.004, 2.5e-12, 50000),
        ]),
        ("UKB_PPP_Sun2023", "OID_REV", "GFR_ARTIFACT", "P99999", "rs3003", 50000, 0.12, 0.020, [
            ("hf", 0.060, 0.015, 6.0e-5, 50000),
            ("aki", 0.090, 0.020, 6.8e-6, 50000),
            # Extreme primary renal locus (F_out = 900 >> F_exp = 36 in equal N=50000 -> R2_out >> R2_exp!)
            ("egfr", -0.150, 0.005, 1.0e-190, 50000),
        ]),
        *[
            (
                "UKB_PPP_Sun2023",
                f"OID_NULL_{k}",
                f"NULL_GENE_{k}",
                f"Q000{k:02d}",
                f"rs99{k:02d}",
                54219,
                0.40,
                0.020,
                [
                    ("hf", 0.002, 0.015, 0.89, 50000),
                    ("aki", -0.001, 0.020, 0.95, 50000),
                    ("egfr", 0.0005, 0.004, 0.90, 50000),
                ],
            )
            for k in range(15)
        ],
    ]

    for idx_p, (src, pid, gene, uni, rsid, n_exp, b_exp, se_exp, outs) in enumerate(prot_specs):
        pqtl_meta_rows.append(
            {
                "source_study": src,
                "platform": "Olink" if "UKB" in src else "SomaScan",
                "source_sheet": "Mock",
                "protein_id": pid,
                "gene_symbol": gene,
                "uniprot_id": uni,
                "rsid": rsid,
                "variant_id": rsid,
                "chr": "1",
                "pos_grch38": 1000000 + idx_p * 800000,
                "pos_grch37": 1000000 + idx_p * 800000,
                "tss_pos": 1000000 + idx_p * 800000,
                "cis_distance_bp": 100,
                "ea": "A",
                "nea": "G",
                "eaf": 0.30,
                "beta": b_exp,
                "se": se_exp,
                "p_value": 1e-30,
                "neg_log10_p": 30.0,
                "f_stat": (b_exp / se_exp) ** 2,
                "sample_size_n": n_exp,
                "is_primary_sentinel": True,
                "is_palindromic_ambiguous": False,
            }
        )
        for tr, b_o, s_o, p_o, n_o in outs:
            lookup_rows.append(
                {
                    "exposure_source": src,
                    "exposure_id": pid,
                    "gene_symbol": gene,
                    "uniprot_id": uni,
                    "rsid": rsid,
                    "ea_exp": "A",
                    "nea_exp": "G",
                    "eaf_exp": 0.30,
                    "beta_exp": b_exp,
                    "se_exp": se_exp,
                    "p_exp": 1e-30,
                    "neg_log10_p_exp": 30.0,
                    "f_stat_exp": (b_exp / se_exp) ** 2,
                    "n_exp": n_exp,
                    "ea_out": "A",
                    "nea_out": "G",
                    "eaf_out": 0.30,
                    "beta_out": b_o,
                    "se_out": s_o,
                    "p_out": p_o,
                    "neg_log10_p_out": 10.0,
                    "n_out": n_o,
                    "outcome_build": "GRCh38",
                    "outcome_trait": tr,
                    "outcome_gcst_id": "GCST_MOCK",
                    "ea_out_raw": "A",
                    "nea_out_raw": "G",
                    "eaf_out_aligned": 0.30,
                    "beta_out_aligned": b_o,
                    "allele_action": "aligned_same",
                    "is_palindromic_ambiguous": False,
                    "harmonization_keep": True,
                }
            )

    _write_pq(pd.DataFrame(hmg_rows), proc_dir / "ldlc_hmgcr_cis_200kb.parquet")
    _write_pq(pd.DataFrame(reg_out_rows), proc_dir / "hmgcr_regional_coloc_4outcomes.parquet")
    _write_pq(pd.DataFrame(pqtl_meta_rows), proc_dir / "cis_pqtl_instruments.parquet")
    _write_pq(pd.DataFrame(lookup_rows), proc_dir / "mr_harmonized_lookup.parquet")
    (proc_dir / "hmgcr_1000g_eur_ld.json").write_text(
        json.dumps(
            {
                "ld_reference": "mock_1000G_EUR",
                "sentinel_snp": "rs12916",
                "distance_250kb_clumped_snps": ["rs12916"],
                "eur_ld_r2_010_clumped_snps": ["rs12916"],
                "eur_ld_r2_010_corr_matrix": [[1.0]],
                "eur_ld_r2_030_panel_snps": ["rs12916", "rs17238484"],
                "eur_ld_r2_030_corr_matrix": [[1.0, 0.45], [0.45, 1.0]],
            }
        ),
        encoding="utf-8",
    )

    subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(R_MR_SCRIPT),
            "--processed-dir",
            str(proc_dir),
            "--out-dir",
            str(out_dir),
        ],
        check=True,
    )

    # Verify Module 3A HMGCR statin mimicry (-1 SD LDL-C -> CAD OR < 1.0, PP.H4 > 0.80; HF/AKI PP.H4 < 0.20)
    mr_3a = pd.read_csv(out_dir / "hmgcr_mr_results.csv")
    cad_wald = mr_3a[(mr_3a["outcome_trait"] == "cad") & (mr_3a["iv_strategy"] == "a_Sentinel_rs12916_Wald")].iloc[0]
    assert cad_wald["estimate"] < 0.75
    assert cad_wald["ci_upper95"] < 1.0

    coloc_3a = pd.read_csv(out_dir / "hmgcr_coloc_results.csv")
    cad_coloc = coloc_3a[coloc_3a["outcome_trait"] == "cad"].iloc[0]
    aki_coloc = coloc_3a[coloc_3a["outcome_trait"] == "aki"].iloc[0]
    assert cad_coloc["PP_H4"] > 0.80
    assert aki_coloc["PP_H4"] < 0.20
    assert (out_dir / "fig8_hmgcr_genetic_falsification.png").exists()

    # Verify Module 3B Tiering & Steiger Reverse-Causation Rejection
    cand_df = pd.read_csv(out_dir / "cardiorenal_candidate_targets.csv")
    full_df = pd.read_csv(out_dir / "proteome_mr_full_results.csv")
    assert "NPPB_LIKE" in set(cand_df[cand_df["evidence_tier"] == "Tier_1"]["gene_symbol"])
    assert "UMOD_LIKE" in set(cand_df[cand_df["evidence_tier"] == "Tier_2"]["gene_symbol"])

    # GFR_ARTIFACT eGFR pair had R2_out >> R2_exp -> Steiger MUST reject steiger_pass_egfr!
    gfr_row = full_df[full_df["gene_symbol"] == "GFR_ARTIFACT"].iloc[0]
    assert bool(gfr_row["steiger_dir_egfr"]) is False
    assert bool(gfr_row["steiger_pass_egfr"]) is False
    assert (out_dir / "fig9_proteome_wide_cardiorenal_mr.png").exists()

    # Verify independent UKB-PPP Olink vs deCODE SomaScan platform split export
    split_csv = out_dir / "candidate_targets_dual_platform_split.csv"
    assert split_csv.exists()
    split_df = pd.read_csv(split_csv)
    nppb_split = split_df[split_df["gene_symbol"] == "NPPB_LIKE"]
    assert set(nppb_split["outcome_trait"]) == {"hf", "aki", "egfr"}
    assert nppb_split["ukb_ppp_estimate"].notna().all()
    assert nppb_split["decode_estimate"].notna().all()


def test_druggability_annotator_offline_mock(tmp_path: Path) -> None:
    cand_csv = tmp_path / "cardiorenal_candidate_targets.csv"
    pd.DataFrame(
        [
            {
                "exposure_source": "UKB_PPP_Sun2023",
                "gene_symbol": "IL6R",
                "uniprot_id": "P08887",
                "evidence_tier": "Tier_1",
                "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk",
                "cross_platform_status": "Replicated_Tier12_Both_Platforms",
            }
        ]
    ).to_csv(cand_csv, index=False)

    def _mock_api(request: httpx.Request) -> httpx.Response:
        u = str(request.url)
        if "lookup/symbol/homo_sapiens/IL6R" in u:
            return httpx.Response(
                200,
                json={"id": "ENSG00000160712", "seq_region_name": "1", "start": 154405193, "end": 154469450, "strand": 1},
                request=request,
            )
        if "uniprotkb/P08887.json" in u:
            return httpx.Response(
                200,
                json={
                    "primaryAccession": "P08887",
                    "features": [{"type": "Signal"}, {"type": "Transmembrane"}],
                    "comments": [
                        {
                            "commentType": "SUBCELLULAR LOCATION",
                            "subcellularLocations": [{"location": {"value": "Secreted"}}, {"location": {"value": "Cell membrane"}}],
                        }
                    ],
                },
                request=request,
            )
        if "graphql" in u:
            return httpx.Response(
                200,
                json={
                    "data": {
                        "target": {
                            "id": "ENSG00000160712",
                            "approvedSymbol": "IL6R",
                            "subcellularLocations": [{"location": "Plasma membrane", "source": "HPA"}],
                            "tractability": [{"label": "Approved Drug", "modality": "AB", "value": True}],
                            "knownDrugs": {
                                "uniqueDrugs": 2,
                                "rows": [
                                    {
                                        "phase": 4,
                                        "status": "Completed",
                                        "drugType": "Antibody",
                                        "mechanismOfAction": "Interleukin-6 receptor antagonist",
                                        "drug": {"id": "CHEMBL1237022", "name": "TOCILIZUMAB", "maximumClinicalTrialPhase": 4},
                                        "disease": {
                                            "id": "EFO_0000378",
                                            "name": "coronary artery disease",
                                            "therapeuticAreas": [{"id": "EFO_0000319", "name": "cardiovascular disease"}],
                                        },
                                    }
                                ],
                            },
                        }
                    }
                },
                request=request,
            )
        return httpx.Response(404, request=request)

    set_test_http_transport(httpx.MockTransport(_mock_api))
    try:
        summary = annotate_candidates(
            candidates_csv=cand_csv,
            full_mr_csv=None,
            out_dir=tmp_path / "out",
            ensembl_base="http://mock.omics.local/ensembl",
            uniprot_base="http://mock.omics.local/uniprot",
            ot_graphql_url="http://mock.omics.local/graphql",
        )
    finally:
        set_test_http_transport(None)

    assert summary["stage3_cli_genes_arg"] == "IL6R"
    assert summary["clinical_stage_drugged_gene_count"] == 1
    assert summary["targets"][0]["secretome_classification"] == "Secreted_or_Shed_Receptor"
    assert summary["targets"][0]["max_clinical_trial_phase"] == 4
    assert summary["targets"][0]["has_cardiorenal_indication"] is True
