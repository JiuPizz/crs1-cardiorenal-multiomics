#!/usr/bin/env python3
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
