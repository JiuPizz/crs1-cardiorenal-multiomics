"""Offline unit tests for Phase 12:
1. 2025-2026 clinical pipeline overlay (`ANGPTL4` Phase 2b, `LPA` Phase 3, `CA1` Phase 4) & `ABO/SH2B3` benchmark tags;
2. Stage 3 UKB-PPP `.tar` HTTP Range single-chr extraction, `>= 200` row + sentinel assertion, raw burn, and
   strict blocking of Zhao 2023 (`PMID:37563310`) & `metabolomips`;
3. `src/r/omics/05_stage3_coloc.R` execution (`coloc.abf` strong `PP.H4 >= 0.80` vs null `PP.H4 < 0.05` + `fig10`);
4. Stage 4 `backed='r'` `.h5ad` slimming + raw burn + `06_heart_kidney_scrna_axis.py` (`fig11` + `final_multiomics_synthesis.json`).
"""

from __future__ import annotations

import gzip
import importlib.util
import io
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
from urllib.parse import unquote

import anndata
import httpx
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
import scipy.sparse as sp

from src.python.omics.annotate_druggability import annotate_candidates
from src.python.omics.fetch_omics_lightweight import (
    FetchConfig,
    _assert_allowed_stage3_source,
    run_stage3_coloc_extraction,
    run_stage4,
    set_test_http_transport,
)

PROJECT_ROOT = Path(__file__).resolve().parents[1]
_LOCAL_RSCRIPT = PROJECT_ROOT / ".r-env" / "bin" / "Rscript"
RSCRIPT_BIN = _LOCAL_RSCRIPT if _LOCAL_RSCRIPT.is_file() else Path(shutil.which("Rscript") or "Rscript")
COLOC_R_SCRIPT = PROJECT_ROOT / "src" / "r" / "omics" / "05_stage3_coloc.R"


def _load_scrna_module():
    spec = importlib.util.spec_from_file_location(
        "heart_kidney_scrna_axis",
        PROJECT_ROOT / "src" / "python" / "omics" / "06_heart_kidney_scrna_axis.py",
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_curated_2026_druggability_overlay_and_pleiotropic_tags(tmp_path: Path) -> None:
    cand_csv = tmp_path / "candidates.csv"
    pd.DataFrame(
        [
            {"gene_symbol": "ANGPTL4", "uniprot_id": "Q9BY76", "evidence_tier": "Tier_2", "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk", "cross_platform_status": "Directionally_Concordant_Across_Platforms", "exposure_source": "deCODE_Ferkingstad2021"},
            {"gene_symbol": "LPA", "uniprot_id": "P08519", "evidence_tier": "Tier_2", "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk", "cross_platform_status": "Single_Platform_Assayed", "exposure_source": "UKB_PPP_Sun2023"},
            {"gene_symbol": "CA1", "uniprot_id": "P00915", "evidence_tier": "Tier_2", "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk", "cross_platform_status": "Directionally_Concordant_Across_Platforms", "exposure_source": "UKB_PPP_Sun2023"},
            {"gene_symbol": "MAPK3", "uniprot_id": "P27361", "evidence_tier": "Tier_2", "cardiorenal_direction": "Protective_Cardiorenal_Axis", "cross_platform_status": "Directionally_Concordant_Across_Platforms", "exposure_source": "UKB_PPP_Sun2023"},
            {"gene_symbol": "ABO", "uniprot_id": "P16442", "evidence_tier": "Tier_2", "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk", "cross_platform_status": "Directionally_Concordant_Across_Platforms", "exposure_source": "deCODE_Ferkingstad2021"},
        ]
    ).to_csv(cand_csv, index=False)

    def _mock_handler(request: httpx.Request) -> httpx.Response:
        p = request.url.path
        if "/lookup/symbol/homo_sapiens/" in p:
            sym = p.rsplit("/", 1)[-1]
            return httpx.Response(
                200,
                json={"id": f"ENSG_{sym}", "seq_region_name": "19", "start": 8363223, "end": 8374000, "strand": 1},
                request=request,
            )
        if "/uniprotkb/" in p:
            return httpx.Response(
                200,
                json={"primaryAccession": "Q9BY76", "features": [{"type": "Signal"}], "comments": [], "keywords": [{"name": "Secreted"}]},
                request=request,
            )
        if "/graphql" in p:
            # Simulate Open Targets returning 0 drugs for RNAi/biologic targets to verify curated 2025-2026 overlay!
            return httpx.Response(
                200,
                json={"data": {"target": {"id": "ENSG_X", "subcellularLocations": [{"location": "Secreted"}], "tractability": [], "drugAndClinicalCandidates": {"count": 0, "rows": []}}}},
                request=request,
            )
        return httpx.Response(404, text="Not Found", request=request)

    set_test_http_transport(httpx.MockTransport(_mock_handler))
    try:
        out_dir = tmp_path / "out_drug"
        summary = annotate_candidates(
            candidates_csv=cand_csv,
            full_mr_csv=None,
            out_dir=out_dir,
            ensembl_base="http://mock.omics.local/ensembl",
            uniprot_base="http://mock.omics.local/uniprot",
            ot_graphql_url="http://mock.omics.local/graphql",
        )
    finally:
        set_test_http_transport(None)

    assert summary["clinical_stage_drugged_gene_count"] == 3  # ANGPTL4 (Ph2b), LPA (Ph3), CA1 (Ph4); MAPK3 pharmacovigilance excluded!
    df_d = pd.read_csv(out_dir / "cardiorenal_targets_druggability.csv").set_index("gene_symbol")
    assert df_d.loc["ANGPTL4", "clinical_phase_label"] == "Phase 2b"
    assert "MAR001" in df_d.loc["ANGPTL4", "top_drugs_summary"]
    assert "Lipisense (A24110He)" in df_d.loc["ANGPTL4", "top_drugs_summary"]
    assert "LPGN-101" not in df_d.loc["ANGPTL4", "top_drugs_summary"]
    assert "ION449" not in df_d.loc["ANGPTL4", "top_drugs_summary"]
    assert df_d.loc["LPA", "clinical_phase_label"] == "Phase 3"
    assert "Olpasiran" in df_d.loc["LPA", "top_drugs_summary"]
    assert df_d.loc["CA1", "clinical_phase_label"] == "Phase 4"
    assert "ADVOR" in df_d.loc["CA1", "curated_translational_note"]
    assert bool(df_d.loc["MAPK3", "pharmacovigilance_only_flag"]) is True
    assert df_d.loc["MAPK3", "secretome_classification"] == "Intracellular Kinase (Cytoplasm / Nucleus)"
    assert "pharmacovigilance" in df_d.loc["MAPK3", "top_drugs_summary"].lower()
    assert df_d.loc["ABO", "locus_pleiotropy_category"] == "Known_Pleiotropic_Benchmark_Locus"
    assert df_d.loc["ANGPTL4", "locus_pleiotropy_category"] == "Specific_Candidate_Target"


def test_stage3_tar_range_slice_burn_and_coloc_r(tmp_path: Path) -> None:
    # 1) Verify hard blacklist against Zhao 2023 (PMID:37563310) & metabolomips
    with pytest.raises(ValueError, match="Zhao 2023"):
        _assert_allowed_stage3_source("https://ftp.ebi.ac.uk/GCST90274758.tsv.gz", pubmed_id="37563310")
    with pytest.raises(ValueError, match="domain"):
        _assert_allowed_stage3_source("https://metabolomips.org/ukbbpgwas/file.tar")

    # 2) Build synthetic UKB-PPP `.tar` archive containing `discovery_chr19_ANGPTL4.gz` (230 SNPs around chr19:8,363,223)
    #    where `rs116843064` is a shared causal signal with eGFR (strong colocalization PP.H4 > 0.85) and null for HF!
    srv_root = tmp_path / "srv"
    srv_root.mkdir(parents=True, exist_ok=True)

    n_snps = 230
    positions = [8_200_000 + i * 1_200 for i in range(n_snps)]
    positions[100] = 8_364_500  # sentinel rs116843064

    regenie_lines = ["CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA"]
    egfr_lines = ["Chr\tPos_b37\tRSID\tAllele1\tAllele2\tFreq1\tEffect\tStdErr\tP-value\tn_total_sum"]
    hf_lines = ["hm_rsid\thm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_eaf\thm_beta\tstandard_error\tp_value"]
    aki_lines = ["hm_rsid\thm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_eaf\thm_beta\tstandard_error\tp_value"]

    for i, pos38 in enumerate(positions):
        rsid = "rs116843064" if i == 100 else f"rs880{i:04d}"
        if i == 100:
            b_prot, se_prot, l10p_prot = -0.52, 0.035, 49.5
            b_egfr, se_egfr, p_egfr = 0.018, 0.0025, 5.8e-13  # Colocalized signal!
            b_hf, se_hf, p_hf = 0.004, 0.015, 0.79  # Null!
        else:
            b_prot, se_prot, l10p_prot = 0.005, 0.025, 0.12
            b_egfr, se_egfr, p_egfr = 0.0005, 0.0025, 0.84
            b_hf, se_hf, p_hf = -0.002, 0.015, 0.89

        regenie_lines.append(f"19 {pos38} 19:{pos38 - 50000}:G:A:imp:v1 G A 0.03 0.99 54219 ADD {b_prot} {se_prot} 1.0 {l10p_prot} NA")
        egfr_lines.append(f"19\t{pos38 - 50000}\t{rsid}\ta\tg\t0.03\t{b_egfr}\t{se_egfr}\t{p_egfr}\t765348")
        hf_lines.append(f"{rsid}\t19\t{pos38}\tA\tG\t0.03\t{b_hf}\t{se_hf}\t{p_hf}")
        aki_lines.append(f"{rsid}\t19\t{pos38}\tA\tG\t0.03\t{b_hf}\t{se_hf}\t{p_hf}")

    chr19_gz_bytes = gzip.compress(("\n".join(regenie_lines) + "\n").encode("utf-8"))
    other_chr_gz_bytes = gzip.compress(b"CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ BETA SE LOG10P\n1 1000 1:1000:A:G A G 0.2 0.01 0.02 0.2\n")

    tar_path = srv_root / "ANGPTL4_Q9BY76_OID20703_v1_Inflammation.tar"
    with tarfile.open(tar_path, mode="w") as tf:
        for m_name, m_bytes in (
            ("ANGPTL4_bundle/discovery_chr1_ANGPTL4.gz", other_chr_gz_bytes),
            ("ANGPTL4_bundle/discovery_chr19_ANGPTL4.gz", chr19_gz_bytes),
        ):
            ti = tarfile.TarInfo(name=m_name)
            ti.size = len(m_bytes)
            tf.addfile(ti, io.BytesIO(m_bytes))

    # Write local Stage 2 outcome `.gz` files + manifest + cis_pqtl_instruments.parquet
    proc_dir = tmp_path / "data" / "omics_processed"
    raw_dir = tmp_path / "data" / "omics_raw"
    out_omics = tmp_path / "outputs" / "omics"
    (out_omics / "mr").mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)

    pq.write_table(
        pa.Table.from_pandas(
            pd.DataFrame(
                [
                    {
                        "source_study": "UKB_PPP_Sun2023",
                        "protein_id": "ANGPTL4:Q9BY76:OID20703:v1",
                        "gene_symbol": "ANGPTL4",
                        "uniprot_id": "Q9BY76",
                        "rsid": "rs116843064",
                        "chr": "19",
                        "pos_grch38": 8_364_500,
                        "tss_pos": 8_363_223,
                        "ea": "A",
                        "nea": "G",
                        "eaf": 0.03,
                        "beta": -0.52,
                        "se": 0.035,
                        "p": 3.1e-50,
                        "f_stat": 220.8,
                    }
                ]
            ),
            preserve_index=False,
        ),
        proc_dir / "cis_pqtl_instruments.parquet",
    )

    pd.DataFrame(
        [
            {
                "gene_symbol": "ANGPTL4",
                "exposure_source": "UKB_PPP_Sun2023",
                "rsid_hf": "rs116843064",
                "rsid_aki": "rs116843064",
                "rsid_egfr": "rs116843064",
                "supporting_renal_axis": "eGFR",
                "cardiorenal_direction": "Pathogenic_HF_and_Renal_Risk",
            }
        ]
    ).to_csv(out_omics / "mr" / "cardiorenal_candidate_targets.csv", index=False)

    hf_gz = raw_dir / "stage2_gwas" / "hf.h.tsv.gz"
    aki_gz = raw_dir / "stage2_gwas" / "aki.h.tsv.gz"
    egfr_gz = raw_dir / "stage2_gwas" / "egfr.txt.gz"
    hf_gz.parent.mkdir(parents=True, exist_ok=True)
    hf_gz.write_bytes(gzip.compress(("\n".join(hf_lines) + "\n").encode("utf-8")))
    aki_gz.write_bytes(gzip.compress(("\n".join(aki_lines) + "\n").encode("utf-8")))
    egfr_gz.write_bytes(gzip.compress(("\n".join(egfr_lines) + "\n").encode("utf-8")))

    (out_omics / "omics_manifest.json").write_text(
        json.dumps(
            {
                "stage2_gwas": {
                    "hf": {
                        "gcst_id": "GCST009541",
                        "genome_build": "GRCh38",
                        "sample_size_n": 977323,
                        "delimiter": "\t",
                        "effect_transform": "identity_beta",
                        "raw_headers": hf_lines[0].split("\t"),
                        "column_mapping": {"rsid": "hm_rsid", "chr": "hm_chrom", "pos": "hm_pos", "ea": "hm_effect_allele", "nea": "hm_other_allele", "eaf": "hm_eaf", "beta": "hm_beta", "se": "standard_error", "p": "p_value"},
                        "local_gz_path": str(hf_gz),
                    },
                    "aki": {
                        "gcst_id": "GCST90018790",
                        "genome_build": "GRCh38",
                        "sample_size_n": 482266,
                        "delimiter": "\t",
                        "effect_transform": "identity_beta",
                        "raw_headers": aki_lines[0].split("\t"),
                        "column_mapping": {"rsid": "hm_rsid", "chr": "hm_chrom", "pos": "hm_pos", "ea": "hm_effect_allele", "nea": "hm_other_allele", "eaf": "hm_eaf", "beta": "hm_beta", "se": "standard_error", "p": "p_value"},
                        "local_gz_path": str(aki_gz),
                    },
                    "egfr": {
                        "gcst_id": "GCST008059",
                        "genome_build": "GRCh37",
                        "sample_size_n": 765348,
                        "delimiter": "\t",
                        "effect_transform": "identity_beta",
                        "raw_headers": egfr_lines[0].split("\t"),
                        "column_mapping": {"rsid": "RSID", "chr": "Chr", "pos": "Pos_b37", "ea": "Allele1", "nea": "Allele2", "eaf": "Freq1", "beta": "Effect", "se": "StdErr", "p": "P-value"},
                        "local_gz_path": str(egfr_gz),
                    },
                }
            }
        ),
        encoding="utf-8",
    )

    (srv_root / "s3_index.json").write_text(
        json.dumps(
            {
                "ANGPTL4": {
                    "source": "UKB_PPP_Sun2023_AWS",
                    "url": "http://mock.omics.local/ANGPTL4_Q9BY76_OID20703_v1_Inflammation.tar",
                    "archive_format": "ukb_ppp_tar",
                    "tar_size_bytes": tar_path.stat().st_size,
                    "sample_size_n": 54219,
                }
            }
        ),
        encoding="utf-8",
    )

    def _range_handler(request: httpx.Request) -> httpx.Response:
        rel = unquote(request.url.path).lstrip("/")
        fpath = srv_root / rel
        if not fpath.exists():
            return httpx.Response(404, text="Not Found", request=request)
        data = fpath.read_bytes()
        rng = request.headers.get("Range") or request.headers.get("range")
        if rng:
            m = re.match(r"bytes=(\d+)-(\d*)", rng)
            if m:
                s = int(m.group(1))
                e = min(int(m.group(2)) if m.group(2) else len(data) - 1, len(data) - 1)
                sub = data[s : e + 1]
                return httpx.Response(206, content=sub, headers={"Content-Range": f"bytes {s}-{e}/{len(data)}"}, request=request)
        return httpx.Response(200, content=data, request=request)

    cfg = FetchConfig(
        project_root=tmp_path,
        raw_dir=raw_dir,
        processed_dir=proc_dir,
        outputs_dir=out_omics,
        preferred_engine="httpx",
        ukb_ppp_stage3_index_url="http://mock.omics.local/s3_index.json",
        cleanup_raw_stage3=True,
    )

    set_test_http_transport(httpx.MockTransport(_range_handler))
    try:
        s3_res = run_stage3_coloc_extraction(["ANGPTL4"], cfg, window_kb=500, min_rows=200)
    finally:
        set_test_http_transport(None)

    assert len(s3_res) == 1
    assert s3_res[0]["download"]["extraction_mode"] == "s3_http_range_single_chr"
    assert s3_res[0]["download"]["raw_file_pruned_after_slice"] is True
    # Raw stage3 directory must be empty after slice-and-burn!
    assert list((raw_dir / "stage3_coloc").glob("*")) == []

    df_ang_slice = pd.read_parquet(s3_res[0]["coloc_slice"]["output_parquet"])
    assert len(df_ang_slice) == 230
    assert "rs116843064" in set(df_ang_slice["rsid"])

    # 3) Run `05_stage3_coloc.R` on the extracted regional Parquet & verify PP.H4
    coloc_out = out_omics / "coloc"
    proc = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(COLOC_R_SCRIPT),
            "--coloc-dir", str(proc_dir / "coloc_regions"),
            "--candidates-csv", str(out_omics / "mr" / "cardiorenal_candidate_targets.csv"),
            "--manifest-json", str(out_omics / "omics_manifest.json"),
            "--out-dir", str(coloc_out),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "[OK] 05_stage3_coloc.R" in proc.stdout

    df_coloc = pd.read_csv(coloc_out / "stage3_coloc_results.csv").set_index("outcome_trait")
    assert df_coloc.loc["egfr", "PP_H4"] > 0.85
    assert bool(df_coloc.loc["egfr", "strong_coloc_H4_ge_080"]) is True
    assert df_coloc.loc["hf", "PP_H4"] < 0.05
    assert (coloc_out / "fig10_stage3_locuscompare_coloc.png").exists()


def test_stage4_backed_slimming_burn_and_scrna_axis_pipeline(tmp_path: Path) -> None:
    srv_root = tmp_path / "srv_s4"
    (srv_root / "scrna").mkdir(parents=True, exist_ok=True)
    genes = [
        "ANGPTL4", "ITGB1", "ITGAV", "NRP1", "SDC4",
        "LPA", "SERPINF2", "SCARB1", "LDLR", "LRP2", "PLAUR",
        "CA1", "CA2", "CA4", "STAT3", "MAPK3", "SCARB2", "BACH1", "HAVCR1", "VCAM1", "NPPB",
    ]
    rng = np.random.default_rng(7)

    # Create 4 Heart lineage H5ADs (with donor_id; myeloid intentionally carries centered negative Z-residuals) + 1 Kidney KPMP H5AD
    for slug, ct_name in (
        ("endothelial", "endothelial cell"),
        ("fibroblasts", "fibroblast of cardiac tissue"),
        ("myeloid", "macrophage"),
        ("cardiomyocytes", "ventricular cardiac muscle cell"),
    ):
        if slug == "myeloid":
            x_h = rng.normal(loc=0.0, scale=0.8, size=(24, len(genes))).astype(np.float32)
            x_h[:12, 0] += 1.5  # Centered residual shift in Heart:Myeloid
            mat_h = x_h
        else:
            x_h = rng.poisson(lam=1.5, size=(24, len(genes))).astype(np.float32)
            x_h[:12, 0] += 8.0  # Upregulate ANGPTL4 in Heart Failure!
            mat_h = sp.csr_matrix(x_h)
        ad_h = anndata.AnnData(
            X=mat_h,
            obs=pd.DataFrame(
                {
                    "donor_id": [f"hf_d{i // 3}" for i in range(12)] + [f"ctrl_d{i // 3}" for i in range(12)],
                    "disease": ["dilated cardiomyopathy"] * 12 + ["normal"] * 12,
                    "cell_type": [ct_name] * 24,
                },
                index=[f"{slug}_{i}" for i in range(24)],
            ),
            var=pd.DataFrame({"feature_name": genes}, index=[f"ENSG_{g}" for g in genes]),
        )
        ad_h.write_h5ad(srv_root / "scrna" / f"heart_{slug}.h5ad")

    x_k = rng.poisson(lam=1.2, size=(36, len(genes))).astype(np.float32)
    x_k[:8, 1] += 6.0  # Upregulate ITGB1 in AKI aPT!
    ad_k = anndata.AnnData(
        X=sp.csr_matrix(x_k),
        obs=pd.DataFrame(
            {
                "donor_id": (
                    ["aki_1"] * 4 + ["aki_2"] * 4 + ["ref_1"] * 2 + ["ref_2"] * 2
                    + ["aki_1"] * 3 + ["aki_3"] * 2 + ["ckd_1"] * 3 + ["ref_1"] * 2 + ["ref_3"] * 2
                    + ["aki_2"] * 3 + ["aki_3"] * 3 + ["ref_2"] * 3 + ["ref_3"] * 3
                ),
                "disease": (
                    ["acute kidney failure"] * 8 + ["normal"] * 4
                    + ["acute kidney failure"] * 5 + ["chronic kidney disease"] * 3 + ["normal"] * 4
                    + ["acute kidney failure"] * 6 + ["normal"] * 6
                ),
                "cell_type": ["kidney proximal tubule epithelial cell"] * 24 + ["endothelial cell"] * 12,
                "subclass.l2": ["aPT"] * 12 + ["PT-S1"] * 12 + ["EC-PTC"] * 12,
            },
            index=[f"kid_{i}" for i in range(36)],
        ),
        var=pd.DataFrame({"feature_name": genes}, index=[f"ENSG_{g}" for g in genes]),
    )
    ad_k.write_h5ad(srv_root / "scrna" / "kidney_kpmp.h5ad")

    base_url = "http://mock.omics.local"
    cxg_dir = srv_root / "curation" / "v1" / "collections"
    cxg_dir.mkdir(parents=True, exist_ok=True)
    (cxg_dir / "e75342a8-0f3b-4ec5-8ee1-245a23e0f7cb").write_text(
        json.dumps(
            {
                "datasets": [
                    {
                        "dataset_id": f"ds-{slug}",
                        "title": f"Heart {slug} cells",
                        "cell_count": 24,
                        "disease": [{"label": "dilated cardiomyopathy"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/heart_{slug}.h5ad", "filesize": (srv_root / "scrna" / f"heart_{slug}.h5ad").stat().st_size}],
                    }
                    for slug in ("endothelial", "fibroblasts", "myeloid", "cardiomyocytes")
                ]
            }
        ),
        encoding="utf-8",
    )
    (cxg_dir / "bcb61471-2a44-4d00-a0af-ff085512674c").write_text(
        json.dumps(
            {
                "datasets": [
                    {
                        "dataset_id": "ds-kpmp",
                        "title": "KPMP Kidney sc/snRNA Atlas",
                        "cell_count": 36,
                        "disease": [{"label": "acute kidney failure"}, {"label": "chronic kidney disease"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/kidney_kpmp.h5ad", "filesize": (srv_root / "scrna" / "kidney_kpmp.h5ad").stat().st_size}],
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    def _s4_handler(request: httpx.Request) -> httpx.Response:
        p = unquote(request.url.path).lstrip("/")
        if p.startswith("gtex/reference/gene"):
            sym = request.url.params.get("geneId", "LPA")
            return httpx.Response(200, json={"data": [{"geneSymbolUpper": sym.upper(), "gencodeId": f"ENSG_{sym}.11"}]}, request=request)
        if p.startswith("gtex/expression/medianGeneExpression"):
            gid = request.url.params.get("gencodeId", "")
            is_hepatic = ("LPA" in gid) or ("SERPINF2" in gid)
            return httpx.Response(
                200,
                json={
                    "data": [
                        {"tissueSiteDetailId": "Liver", "median": 280.0 if is_hepatic else 35.0, "unit": "TPM"},
                        {"tissueSiteDetailId": "Heart_Left_Ventricle", "median": 0.1 if is_hepatic else 28.0, "unit": "TPM"},
                        {"tissueSiteDetailId": "Kidney_Cortex", "median": 0.2 if is_hepatic else 18.0, "unit": "TPM"},
                    ]
                },
                request=request,
            )
        target = srv_root / p
        if not target.exists():
            return httpx.Response(404, text="Not Found", request=request)
        data = target.read_bytes()
        return httpx.Response(200, content=data, headers={"Content-Length": str(len(data))}, request=request)

    cfg = FetchConfig(
        project_root=tmp_path,
        raw_dir=tmp_path / "data" / "omics_raw",
        processed_dir=tmp_path / "data" / "omics_processed",
        outputs_dir=tmp_path / "outputs" / "omics",
        preferred_engine="httpx",
        cellxgene_api_base=f"{base_url}/curation/v1",
        cleanup_raw_stage4=True,
    )

    scrna_mod = _load_scrna_module()
    set_test_http_transport(httpx.MockTransport(_s4_handler))
    try:
        s4_summary = run_stage4(cfg)
        assert s4_summary["dataset_count"] == 5  # 4 Heart lineages + 1 Kidney KPMP
        # Verify raw H5AD files were deleted immediately after slim panel extraction!
        assert list((cfg.raw_dir / "stage4_scrna").glob("*.h5ad")) == []
        assert len(list((cfg.processed_dir / "scrna_panels").glob("*_panel.h5ad"))) == 5

        axis_res = scrna_mod.run_scrna_axis_pipeline(
            panel_dir=cfg.processed_dir / "scrna_panels",
            omics_out_dir=cfg.outputs_dir,
            project_root=tmp_path,
            gtex_api_base=f"{base_url}/gtex",
        )
    finally:
        set_test_http_transport(None)

    assert axis_res["heart_de_rows"] > 0
    assert axis_res["kidney_de_rows"] > 0
    assert axis_res["gtex_rows"] > 0
    assert axis_res["lr_rows"] > 0
    assert Path(axis_res["fig11_png"]).exists()
    assert Path(axis_res["synthesis_json"]).exists()

    # Verify donor-level pseudobulk statistical unit, sole Mann-Whitney primary test, & Heart:Myeloid centered-residual safeguard
    qc_sc = pd.read_csv(cfg.outputs_dir / "scrna" / "scrna_donor_and_layer_qc_summary.csv")
    assert len(qc_sc) == 5
    contrib_sc = pd.read_csv(cfg.outputs_dir / "scrna" / "scrna_compartment_donor_contributions.csv")
    assert len(contrib_sc) >= 6
    assert (contrib_sc["primary_statistical_test"] == "two_sided_donor_mann_whitney_wilcoxon").all()
    h_de = pd.read_csv(cfg.outputs_dir / "scrna" / "heart_4lineages_differential_expression.csv")
    assert (h_de["statistical_unit"] == "donor_pseudobulk").all()
    assert (h_de["primary_statistical_test"] == "two_sided_donor_mann_whitney_wilcoxon").all()
    assert "sensitivity_welch_p" in h_de.columns and "p_value_welch" not in h_de.columns
    myeloid_rows = h_de[h_de["compartment"] == "Myeloid"]
    ec_rows = h_de[h_de["compartment"] == "Endothelial"]
    assert len(myeloid_rows) > 0 and len(ec_rows) > 0
    assert (myeloid_rows["matrix_scale_type"] == "centered_scaled_residual").all()
    assert myeloid_rows["log2fc_disease_vs_control"].isna().all()
    assert myeloid_rows["delta_centered_z_disease_vs_control"].notna().all()
    assert ec_rows["log2fc_disease_vs_control"].notna().all()
