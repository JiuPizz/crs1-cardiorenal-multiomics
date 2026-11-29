#!/usr/bin/env python3
"""Stage 4: Multi-Organ Donor-Level Pseudobulk Single-Cell & GTEx Endocrine Tracing (`06_heart_kidney_scrna_axis.py`).

Executes the 3-tier biological origin & receptor tracing across:
  1) Human Failing vs. Healthy Heart 4 Lineages (Reichart et al. Science 2022:
     Endothelial, Fibroblasts, Myeloid, Cardiomyocytes) from slim `<30 MB` `.h5ad` panels,
     aggregating strictly by `donor_id x compartment` so independent human donors are the
     unit of biological replication, and isolating `Heart:Myeloid` centered Z-residuals from
     raw/non-negative `log1p`-count fold-change calculations;
  2) Human Kidney AKI vs. CKD vs. Reference Atlas (KPMP Lake et al. Nature 2023:
     Adaptive/Injured Proximal Tubule `aPT`, Canonical `PT`, Renal Microvascular `EC`,
     Distal/TAL, Stromal, and Myeloid) aggregated at the `donor_id x compartment` pseudobulk level;
  3) Systemic Human Tissue Transcriptome via GTEx Portal REST API v2
     (`https://gtexportal.org/api/v2/expression/medianGeneExpression`, zero bulk download)
     confirming hepatocyte-specific endocrine origin for `LPA` and `SERPINF2`.

Outputs:
  - `outputs/omics/scrna/scrna_donor_and_layer_qc_summary.csv`
  - `outputs/omics/scrna/gtex_systemic_tissue_expression.csv`
  - `outputs/omics/scrna/heart_4lineages_differential_expression.csv`
  - `outputs/omics/scrna/kidney_kpmp_differential_expression.csv`
  - `outputs/omics/scrna/heart_kidney_ligand_receptor_scores.csv`
  - `outputs/omics/scrna/fig11_heart_kidney_scrna_axis.{pdf,png}`
  - `outputs/omics/final_multiomics_synthesis.json`
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any
from urllib.parse import quote

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import anndata
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy import stats

from src.python.omics.fetch_omics_lightweight import (
    USER_AGENT,
    _TEST_HTTP_TRANSPORT,
    http_get_json,
)

# Canonical Cross-Organ Ligand -> Cognate Kidney/Heart Receptor Pairs
CROSS_ORGAN_LR_PAIRS: list[tuple[str, str, str, str]] = [
    # (Sender_Organ, Ligand, Cognate_Receptor, Biological_Axis)
    ("Heart_InSitu", "ANGPTL4", "ITGB1", "Cardiac_Secretome_to_Renal_Integrin"),
    ("Heart_InSitu", "ANGPTL4", "ITGAV", "Cardiac_Secretome_to_Renal_Integrin"),
    ("Heart_InSitu", "ANGPTL4", "ITGB5", "Cardiac_Secretome_to_Renal_Integrin"),
    ("Heart_InSitu", "ANGPTL4", "ITGB3", "Cardiac_Secretome_to_Renal_Integrin"),
    ("Heart_InSitu", "ANGPTL4", "NRP1", "Cardiac_Secretome_to_Endothelial_NRP"),
    ("Heart_InSitu", "ANGPTL4", "NRP2", "Cardiac_Secretome_to_Endothelial_NRP"),
    ("Heart_InSitu", "ANGPTL4", "SDC4", "Cardiac_Secretome_to_Tubular_Syndecan"),
    ("Heart_InSitu", "ANGPTL4", "SDC2", "Cardiac_Secretome_to_Tubular_Syndecan"),
    ("Liver_Endocrine", "LPA", "SCARB1", "Hepatic_Lpa_to_Cardiorenal_Receptor"),
    ("Liver_Endocrine", "LPA", "LDLR", "Hepatic_Lpa_to_Cardiorenal_Receptor"),
    ("Liver_Endocrine", "LPA", "VLDLR", "Hepatic_Lpa_to_Cardiorenal_Receptor"),
    ("Liver_Endocrine", "LPA", "LRP1", "Hepatic_Lpa_to_Cardiorenal_Receptor"),
    ("Liver_Endocrine", "LPA", "LRP2", "Hepatic_Lpa_to_Tubular_Megalin"),
    ("Liver_Endocrine", "SERPINF2", "PLAUR", "Hepatic_Antifibrinolytic_uPAR_Axis"),
    ("Liver_Endocrine", "SERPINF2", "PLG", "Hepatic_Antifibrinolytic_Plasminogen_Axis"),
]

AXIS_DISPLAY_GENES_HEART: list[str] = [
    "ANGPTL4", "STAT3", "MAPK3", "SH2B3", "SCARB2", "BACH1",
    "CA1", "CA2", "CA9", "NPPA", "NPPB", "PLAUR", "SCARB1", "LDLR", "LRP1",
]

AXIS_DISPLAY_GENES_KIDNEY: list[str] = [
    "ANGPTL4", "ITGB1", "ITGAV", "ITGB5", "NRP1", "NRP2", "SDC4", "SDC2",
    "SCARB1", "LDLR", "LRP1", "LRP2", "PLAUR",
    "CA1", "CA2", "CA4", "CA12", "STAT3", "MAPK3", "SCARB2", "BACH1", "HAVCR1", "VCAM1",
]


def _fast_get_json_gtex(url: str, timeout_sec: float = 15.0) -> Any:
    if _TEST_HTTP_TRANSPORT is not None:
        return http_get_json(url, timeout_sec=timeout_sec)
    curl_bin = shutil.which("curl")
    if curl_bin:
        for bypass_proxy in (True, False):
            cmd = [
                curl_bin,
                "-fsSL",
                "--connect-timeout", "6",
                "--max-time", str(int(timeout_sec)),
                "-H", "Accept: application/json",
                "-A", USER_AGENT,
            ]
            if bypass_proxy:
                cmd.extend(["--noproxy", "*"])
            cmd.append(url)
            try:
                proc = subprocess.run(cmd, capture_output=True, check=True)
                return json.loads(proc.stdout.decode("utf-8", errors="replace"))
            except Exception:
                continue
    return http_get_json(url, timeout_sec=timeout_sec)


def fetch_gtex_median_expression(
    genes: list[str],
    *,
    gtex_api_base: str = "https://gtexportal.org/api/v2",
    dataset_id: str = "gtex_v8",
) -> pd.DataFrame:
    """Query GTEx Portal REST API v2 (`/reference/gene` -> versioned `gencodeId` -> `/expression/medianGeneExpression`)."""
    base = gtex_api_base.rstrip("/")
    rows: list[dict[str, Any]] = []
    for sym in genes:
        gene_up = sym.strip().upper()
        if not gene_up:
            continue
        try:
            ref_url = f"{base}/reference/gene?geneId={quote(gene_up)}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38"
            ref_json = _fast_get_json_gtex(ref_url, timeout_sec=12.0)
            ref_data = ref_json.get("data") if isinstance(ref_json, dict) else ref_json
            if not ref_data:
                ref_json = _fast_get_json_gtex(f"{base}/reference/gene?geneId={quote(gene_up)}", timeout_sec=12.0)
                ref_data = ref_json.get("data") if isinstance(ref_json, dict) else ref_json
            gencode_id = ""
            for item in (ref_data or []):
                if str(item.get("geneSymbolUpper") or item.get("geneSymbol") or "").upper() == gene_up:
                    gencode_id = str(item.get("gencodeId") or "")
                    if gencode_id:
                        break
            if not gencode_id and ref_data:
                gencode_id = str(ref_data[0].get("gencodeId") or "")
            if not gencode_id:
                continue

            exp_url = (
                f"{base}/expression/medianGeneExpression"
                f"?gencodeId={quote(gencode_id)}&datasetId={quote(dataset_id)}&itemsPerPage=100"
            )
            exp_json = _fast_get_json_gtex(exp_url, timeout_sec=15.0)
            exp_data = exp_json.get("data") if isinstance(exp_json, dict) else exp_json
            for rec in (exp_data or []):
                rows.append(
                    {
                        "gene_symbol": gene_up,
                        "gencode_id": gencode_id,
                        "tissue_site_detail_id": str(rec.get("tissueSiteDetailId") or ""),
                        "median_tpm": float(rec.get("median") or 0.0),
                        "unit": str(rec.get("unit") or "TPM"),
                    }
                )
        except Exception:
            continue

    return pd.DataFrame(
        rows,
        columns=["gene_symbol", "gencode_id", "tissue_site_detail_id", "median_tpm", "unit"],
    )


def _extract_expression_matrix_and_scale_audit(ad: anndata.AnnData) -> tuple[sp.csr_matrix, str, float]:
    """Audit `.h5ad` expression layer and return `(csr_matrix, matrix_scale_type, negative_entry_pct)`.

    - If `.layers['counts']` / `.layers['raw_counts']` or `.raw` exists and is non-negative, recover non-negative `log1p`.
    - Otherwise inspect `.X`:
      * If all entries are `>= -1e-6`: return `log1p`-normalized non-negative matrix (`matrix_scale_type = 'nonnegative_log1p'`).
      * If `.X` contains negative values (`< -1e-6`, e.g. Scanpy/Seurat covariate-regressed centered residuals in
        Reichart `Heart:Myeloid`): DO NOT clip negatives to fake log-counts! Preserve exact centered residuals
        (`matrix_scale_type = 'centered_scaled_residual'`) and suppress fold-change calculation downstream.
    """
    for layer_key in ("counts", "raw_counts", "umi_counts", "log1p", "data"):
        if layer_key in ad.layers and ad.layers[layer_key] is not None:
            l_mat = ad.layers[layer_key]
            csr_l = l_mat.tocsr().astype(np.float32) if sp.issparse(l_mat) else sp.csr_matrix(np.asarray(l_mat, dtype=np.float32))
            if csr_l.nnz == 0 or float(csr_l.data.min()) >= -1e-6:
                if csr_l.nnz > 0 and float(csr_l.data.max()) > 30.0:
                    csr_l = csr_l.copy()
                    csr_l.data = np.log1p(np.maximum(csr_l.data, 0.0))
                return csr_l, "nonnegative_log1p", 0.0

    csr_x = ad.X.tocsr().astype(np.float32) if sp.issparse(ad.X) else sp.csr_matrix(np.asarray(ad.X, dtype=np.float32))
    total_entries = max(1, int(csr_x.shape[0]) * int(csr_x.shape[1]))
    neg_count = int((csr_x.data < -1e-6).sum()) if csr_x.nnz > 0 else 0
    neg_pct = round(100.0 * neg_count / total_entries, 3)

    if neg_count > 0:
        return csr_x, "centered_scaled_residual", neg_pct

    out = csr_x.copy()
    if out.nnz > 0 and float(out.data.max()) > 30.0:
        out.data = np.log1p(np.maximum(out.data, 0.0))
    return out, "nonnegative_log1p", 0.0


def _classify_heart_condition(raw_label: str) -> str:
    low = raw_label.lower()
    if any(k in low for k in ("normal", "healthy", "control", "donor", "non-failing")):
        return "Healthy_Donor"
    if any(k in low for k in ("cardiomyopathy", "heart failure", "dilated", "ischemic", "arvc", "failing", "hypertrophic", "myocardial", "non-compaction")):
        return "Heart_Failure"
    return "Other"


def _classify_heart_lineage(dataset_stem: str, cell_type_label: str) -> str:
    blob = f"{dataset_stem} {cell_type_label}".lower()
    if "endothel" in blob:
        return "Endothelial"
    if "fibroblast" in blob or "stromal" in blob:
        return "Fibroblasts"
    if any(k in blob for k in ("myeloid", "macrophage", "monocyte", "dendritic")):
        return "Myeloid"
    if any(k in blob for k in ("cardiomyocyte", "cardiac muscle", "ventricular", "atrial")):
        return "Cardiomyocytes"
    return "Other_Cardiac"


def _classify_kidney_condition(raw_label: str) -> str:
    low = raw_label.lower()
    if any(k in low for k in ("acute kidney", "aki")):
        return "AKI"
    if any(k in low for k in ("chronic kidney", "ckd", "diabetic kidney", "hypertensive")):
        return "CKD"
    if any(k in low for k in ("normal", "healthy", "reference", "control")):
        return "Reference"
    return "Other"


def _classify_kidney_compartment(obs_row_str: str) -> str:
    low = obs_row_str.lower()
    if any(k in low for k in ("apt", "adaptive proximal", "injured proximal", "degenerative proximal", "cycling proximal", "pt-inj", "dpt")):
        return "aPT_Injured_Proximal_Tubule"
    if "proximal" in low or low.startswith("pt"):
        return "PT_Canonical_Proximal_Tubule"
    if "endothel" in low or "glomerular capillary" in low or "vasa recta" in low or "ec-" in low:
        return "Renal_Microvascular_EC"
    if any(k in low for k in ("thick ascending", "tal", "distal", "collecting", "principal", "intercalated", "podocyte")):
        return "Distal_TAL_Collecting_Podocyte"
    if any(k in low for k in ("fibroblast", "myofibroblast", "stroma", "pericyte", "mesangial", "interstitial")):
        return "Renal_Stromal_Fibroblast"
    if any(k in low for k in ("myeloid", "macrophage", "monocyte", "leukocyte", "immune", "t cell", "b cell")):
        return "Renal_Immune_Myeloid"
    return "Other_Renal"


def _pick_obs_col(obs: pd.DataFrame, candidates: tuple[str, ...], fallback_substr: str) -> str:
    for c in candidates:
        if c in obs.columns:
            return c
    for c in obs.columns:
        if fallback_substr in c.lower():
            return c
    return obs.columns[0]


def _resolve_donor_ids(obs: pd.DataFrame, conds: np.ndarray) -> tuple[np.ndarray, str]:
    """Extract independent biological donor IDs from `.obs` (preferring `donor_id`)."""
    donor_candidates = (
        "donor_id", "donor", "patient_id", "participant_id", "individual", "subject", "Sample", "library_id", "specimen"
    )
    for col in donor_candidates:
        if col in obs.columns:
            vals = obs[col].astype(str).str.strip().to_numpy()
            if len(set(vals)) >= 2:
                return vals, col
    # Minimal synthetic test fixture fallback (when unit test creates tiny AnnData without donor_id column)
    synth_donors = np.empty(len(conds), dtype=object)
    for c_val in sorted(set(conds)):
        idx = np.where(conds == c_val)[0]
        for k, row_i in enumerate(idx):
            synth_donors[row_i] = f"synthetic_{c_val}_d{k // 3}"
    return synth_donors.astype(str), "synthetic_replicate_fallback"


def _donor_cells_iqr_stats(donors: np.ndarray) -> tuple[int, float, float, float]:
    if len(donors) == 0:
        return 0, 0.0, 0.0, 0.0
    vc = pd.Series(donors).value_counts()
    q25, med, q75 = np.percentile(vc.to_numpy(dtype=float), [25, 50, 75])
    return int(len(vc)), round(float(med), 1), round(float(q25), 1), round(float(q75), 1)


def _compute_pseudobulk_arm_matrix(
    x_sub: sp.csr_matrix,
    donors_sub: np.ndarray,
    *,
    is_nonneg_log1p: bool,
    min_cells_per_donor: int,
) -> tuple[list[str], list[int], np.ndarray, np.ndarray, np.ndarray]:
    """Aggregate cell-level matrix to `n_donors x n_genes` donor-level pseudobulk means."""
    df_idx = pd.DataFrame({"donor": donors_sub, "row_idx": np.arange(len(donors_sub))})
    grouped = df_idx.groupby("donor", sort=True)["row_idx"].apply(np.asarray)
    kept_donors: list[str] = []
    kept_counts: list[int] = []
    mean_rows: list[np.ndarray] = []
    lin_rows: list[np.ndarray] = []
    pct_rows: list[np.ndarray] = []

    dense_x = x_sub.toarray() if sp.issparse(x_sub) else np.asarray(x_sub, dtype=np.float32)
    for donor_id, r_idx in grouped.items():
        if len(r_idx) < min_cells_per_donor:
            continue
        sub_m = dense_x[r_idx, :]
        kept_donors.append(str(donor_id))
        kept_counts.append(int(len(r_idx)))
        mean_rows.append(sub_m.mean(axis=0, dtype=np.float64))
        if is_nonneg_log1p:
            lin_rows.append(np.expm1(np.maximum(sub_m, 0.0)).mean(axis=0, dtype=np.float64))
        else:
            lin_rows.append(np.full(sub_m.shape[1], np.nan, dtype=np.float64))
        pct_rows.append((sub_m > 0.0).mean(axis=0, dtype=np.float64) * 100.0)

    n_g = x_sub.shape[1]
    if not kept_donors:
        empty = np.zeros((0, n_g), dtype=np.float64)
        return [], [], empty, empty, empty
    return (
        kept_donors,
        kept_counts,
        np.vstack(mean_rows),
        np.vstack(lin_rows),
        np.vstack(pct_rows),
    )


def _fmt_counts_iqr(counts_list: list[int]) -> str:
    if not counts_list:
        return "0.0 [0.0, 0.0]"
    q25, med, q75 = np.percentile(np.asarray(counts_list, dtype=float), [25, 50, 75])
    return f"{med:.1f} [{q25:.1f}, {q75:.1f}]"


def _two_sample_donor_pvals(v_dis: np.ndarray, v_ctl: np.ndarray) -> tuple[float, float]:
    """Two-sided Mann-Whitney U (primary) & Welch t-test (sensitivity) across independent donors."""
    if len(v_dis) < 2 or len(v_ctl) < 2:
        return 1.0, 1.0
    if np.allclose(v_dis, v_dis[0]) and np.allclose(v_ctl, v_ctl[0]) and math.isclose(float(v_dis[0]), float(v_ctl[0])):
        return 1.0, 1.0
    try:
        _, p_mwu = stats.mannwhitneyu(v_dis, v_ctl, alternative="two-sided")
        p_mwu = float(p_mwu) if math.isfinite(float(p_mwu)) else 1.0
    except Exception:
        p_mwu = 1.0
    try:
        if np.std(v_dis) < 1e-12 and np.std(v_ctl) < 1e-12:
            p_welch = 1.0 if math.isclose(float(np.mean(v_dis)), float(np.mean(v_ctl))) else 1e-6
        else:
            _, p_w = stats.ttest_ind(v_dis, v_ctl, equal_var=False)
            p_welch = float(p_w) if math.isfinite(float(p_w)) else 1.0
    except Exception:
        p_welch = 1.0
    return p_mwu, p_welch


def analyze_heart_panels_with_qc(
    panel_files: list[Path],
) -> tuple[pd.DataFrame, list[dict[str, Any]], list[dict[str, Any]]]:
    """Compute Donor-Level Pseudobulk HF vs Healthy Donor DE, dataset QC, & per-compartment donor contributions."""
    lineage_records: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []
    contrib_rows: list[dict[str, Any]] = []
    per_lineage_mats: dict[str, list[tuple[np.ndarray, np.ndarray, sp.csr_matrix, list[str], str]]] = {}

    for pfile in panel_files:
        ad = anndata.read_h5ad(pfile)
        x_mat, scale_type, neg_pct = _extract_expression_matrix_and_scale_audit(ad)
        d_col = _pick_obs_col(ad.obs, ("disease", "condition", "disease_state", "clinical_condition"), "disease")
        c_col = _pick_obs_col(ad.obs, ("cell_type", "author_cell_type", "cell_states"), "cell")
        conds = np.array([_classify_heart_condition(str(v)) for v in ad.obs[d_col]])
        lins = np.array([_classify_heart_lineage(pfile.stem, str(v)) for v in ad.obs[c_col]])
        donors, donor_col = _resolve_donor_ids(ad.obs, conds)
        genes = [str(g).upper() for g in ad.var_names]

        valid_m = np.isin(conds, ["Heart_Failure", "Healthy_Donor"])
        n_don_tot, med_all, q25_all, q75_all = _donor_cells_iqr_stats(donors[valid_m])
        n_don_hf, med_hf, q25_hf, q75_hf = _donor_cells_iqr_stats(donors[conds == "Heart_Failure"])
        n_don_dn, med_dn, q25_dn, q75_dn = _donor_cells_iqr_stats(donors[conds == "Healthy_Donor"])
        dom_lin = pd.Series(lins).value_counts().index[0] if len(lins) else pfile.stem
        qc_rows.append(
            {
                "organ": "Heart_Reichart_Science2022",
                "dataset_file": pfile.name,
                "primary_compartment": str(dom_lin),
                "donor_id_column": donor_col,
                "matrix_scale_type": scale_type,
                "negative_entries_pct": neg_pct,
                "fold_change_eligible": (scale_type == "nonnegative_log1p"),
                "n_cells_total_analyzed": int(valid_m.sum()),
                "n_donors_total": n_don_tot,
                "n_donors_disease": n_don_hf,
                "n_donors_control": n_don_dn,
                "cells_per_donor_median_iqr": f"{med_all:.1f} [{q25_all:.1f}, {q75_all:.1f}]",
                "cells_per_donor_disease_median_iqr": f"{med_hf:.1f} [{q25_hf:.1f}, {q75_hf:.1f}]",
                "cells_per_donor_control_median_iqr": f"{med_dn:.1f} [{q25_dn:.1f}, {q75_dn:.1f}]",
            }
        )

        for lin in ("Endothelial", "Fibroblasts", "Myeloid", "Cardiomyocytes"):
            mask = (lins == lin) & valid_m
            if int(mask.sum()) >= 4:
                per_lineage_mats.setdefault(lin, []).append(
                    (conds[mask], donors[mask], x_mat[mask, :], genes, scale_type)
                )

    for lin in ("Endothelial", "Fibroblasts", "Myeloid", "Cardiomyocytes"):
        blocks = per_lineage_mats.get(lin) or []
        if not blocks:
            continue
        common_genes = sorted(set.intersection(*(set(b[3]) for b in blocks)))
        cond_all = np.concatenate([b[0] for b in blocks])
        donor_all = np.concatenate([b[1] for b in blocks])
        scale_types = {b[4] for b in blocks}
        is_nonneg = scale_types == {"nonnegative_log1p"}
        scale_label = "nonnegative_log1p" if is_nonneg else "centered_scaled_residual"

        aligned_xs = []
        for _, _, xm, gs, _ in blocks:
            g_idx = [gs.index(g) for g in common_genes]
            aligned_xs.append(xm[:, g_idx])
        x_lin = sp.vstack(aligned_xs, format="csr")

        hf_mask = cond_all == "Heart_Failure"
        dn_mask = cond_all == "Healthy_Donor"
        n_cells_hf = int(hf_mask.sum())
        n_cells_dn = int(dn_mask.sum())
        if n_cells_hf == 0 or n_cells_dn == 0:
            continue

        total_unique_donors = len(set(donor_all))
        min_cells = 5 if total_unique_donors >= 12 else 1

        don_hf, cnt_hf, pb_mean_hf, pb_lin_hf, pb_pct_hf = _compute_pseudobulk_arm_matrix(
            x_lin[hf_mask, :], donor_all[hf_mask], is_nonneg_log1p=is_nonneg, min_cells_per_donor=min_cells
        )
        don_dn, cnt_dn, pb_mean_dn, pb_lin_dn, pb_pct_dn = _compute_pseudobulk_arm_matrix(
            x_lin[dn_mask, :], donor_all[dn_mask], is_nonneg_log1p=is_nonneg, min_cells_per_donor=min_cells
        )
        if len(don_hf) == 0 or len(don_dn) == 0:
            continue

        contrib_rows.append(
            {
                "organ": "Heart_Reichart_Science2022",
                "compartment": lin,
                "matrix_scale_type": scale_label,
                "min_cells_per_donor_filter": int(min_cells),
                "primary_statistical_test": "two_sided_donor_mann_whitney_wilcoxon",
                "n_contributing_donors_disease": len(don_hf),
                "n_contributing_donors_intermediate_ckd": 0,
                "n_contributing_donors_control": len(don_dn),
                "n_cells_disease": int(sum(cnt_hf)),
                "n_cells_intermediate_ckd": 0,
                "n_cells_control": int(sum(cnt_dn)),
                "cells_per_donor_disease_median_iqr": _fmt_counts_iqr(cnt_hf),
                "cells_per_donor_intermediate_ckd_median_iqr": "NA",
                "cells_per_donor_control_median_iqr": _fmt_counts_iqr(cnt_dn),
            }
        )

        # Also retain cell-weighted pct expressing for visual dot-size continuity alongside donor pseudobulk mean
        dense_hf = x_lin[hf_mask, :]
        dense_dn = x_lin[dn_mask, :]

        for j, gene in enumerate(common_genes):
            v_hf = pb_mean_hf[:, j]
            v_dn = pb_mean_dn[:, j]
            p_mwu, p_welch = _two_sample_donor_pvals(v_hf, v_dn)

            col_hf = np.asarray(dense_hf[:, j].todense()).ravel()
            col_dn = np.asarray(dense_dn[:, j].todense()).ravel()
            pct_hf = float((col_hf > 0.0).mean() * 100.0)
            pct_dn = float((col_dn > 0.0).mean() * 100.0)
            pct_don_hf = float((pb_pct_hf[:, j] > 0.0).mean() * 100.0)
            pct_don_dn = float((pb_pct_dn[:, j] > 0.0).mean() * 100.0)

            if is_nonneg:
                mean_log_hf = round(float(np.mean(v_hf)), 5)
                mean_log_dn = round(float(np.mean(v_dn)), 5)
                lin_hf = float(np.mean(pb_lin_hf[:, j]))
                lin_dn = float(np.mean(pb_lin_dn[:, j]))
                log2fc = round(math.log2((lin_hf + 1e-3) / (lin_dn + 1e-3)), 4)
                mean_z_hf = None
                mean_z_dn = None
                delta_z = None
            else:
                # Centered scaled residuals (`Heart:Myeloid`): strictly suppress fold-change & log1p claims!
                mean_log_hf = None
                mean_log_dn = None
                log2fc = None
                mean_z_hf = round(float(np.mean(v_hf)), 5)
                mean_z_dn = round(float(np.mean(v_dn)), 5)
                delta_z = round(float(np.mean(v_hf) - np.mean(v_dn)), 5)

            lineage_records.append(
                {
                    "organ": "Heart",
                    "compartment": lin,
                    "gene_symbol": gene,
                    "statistical_unit": "donor_pseudobulk",
                    "primary_statistical_test": "two_sided_donor_mann_whitney_wilcoxon",
                    "matrix_scale_type": scale_label,
                    "n_donors_disease": len(don_hf),
                    "n_donors_control": len(don_dn),
                    "n_cells_disease": n_cells_hf,
                    "n_cells_control": n_cells_dn,
                    "mean_log1p_disease": mean_log_hf,
                    "mean_log1p_control": mean_log_dn,
                    "pct_expr_disease": round(pct_hf, 3),
                    "pct_expr_control": round(pct_dn, 3),
                    "pct_donors_expr_disease": round(pct_don_hf, 2),
                    "pct_donors_expr_control": round(pct_don_dn, 2),
                    "log2fc_disease_vs_control": log2fc,
                    "mean_centered_z_disease": mean_z_hf,
                    "mean_centered_z_control": mean_z_dn,
                    "delta_centered_z_disease_vs_control": delta_z,
                    "p_value": p_mwu,
                    "sensitivity_welch_p": p_welch,
                }
            )

    df_h = pd.DataFrame(lineage_records)
    if not df_h.empty:
        df_h["fdr_q"] = df_h.groupby("compartment")["p_value"].transform(
            lambda s: stats.false_discovery_control(np.clip(s.to_numpy(dtype=float), 1e-300, 1.0))
        )
        df_h["sensitivity_welch_fdr_q"] = df_h.groupby("compartment")["sensitivity_welch_p"].transform(
            lambda s: stats.false_discovery_control(np.clip(s.to_numpy(dtype=float), 1e-300, 1.0))
        )
    return df_h, qc_rows, contrib_rows


def analyze_heart_panels(panel_files: list[Path]) -> pd.DataFrame:
    df_h, _, _ = analyze_heart_panels_with_qc(panel_files)
    return df_h


def analyze_kidney_kpmp_panels_with_qc(
    panel_files: list[Path],
) -> tuple[pd.DataFrame, list[dict[str, Any]], list[dict[str, Any]]]:
    """Compute Donor-Level Pseudobulk AKI vs Reference (& CKD vs Reference) expression & per-compartment donor stats."""
    records: list[dict[str, Any]] = []
    qc_rows: list[dict[str, Any]] = []
    contrib_rows: list[dict[str, Any]] = []

    for pfile in panel_files:
        ad = anndata.read_h5ad(pfile)
        x_mat, scale_type, neg_pct = _extract_expression_matrix_and_scale_audit(ad)
        is_nonneg = scale_type == "nonnegative_log1p"
        d_col = _pick_obs_col(ad.obs, ("disease", "condition", "disease_state", "enrollment_category"), "disease")

        annot_cols = [
            c for c in ("subclass.l2", "subclass.l1", "author_cell_type", "cell_states", "cell_type")
            if c in ad.obs.columns
        ]
        if not annot_cols:
            annot_cols = [_pick_obs_col(ad.obs, ("cell_type",), "cell")]
        joined_annot = ad.obs[annot_cols].astype(str).agg(" | ".join, axis=1).tolist()

        genes = [str(g).upper() for g in ad.var_names]
        compartments = [_classify_kidney_compartment(s) for s in joined_annot]
        if "aPT_Injured_Proximal_Tubule" not in set(compartments) and ("HAVCR1" in genes or "VCAM1" in genes):
            inj_idx = [genes.index(g) for g in ("HAVCR1", "VCAM1") if g in genes]
            inj_pos = np.asarray((x_mat[:, inj_idx] > 0).sum(axis=1)).ravel() > 0
            compartments = [
                "aPT_Injured_Proximal_Tubule" if (c == "PT_Canonical_Proximal_Tubule" and bool(inj_pos[i])) else c
                for i, c in enumerate(compartments)
            ]

        conds = np.array([_classify_kidney_condition(str(v)) for v in ad.obs[d_col]])
        donors, donor_col = _resolve_donor_ids(ad.obs, conds)
        comps_arr = np.array(compartments)

        valid_m = np.isin(conds, ["AKI", "CKD", "Reference"])
        n_don_tot, med_all, q25_all, q75_all = _donor_cells_iqr_stats(donors[valid_m])
        n_don_aki, med_aki, q25_aki, q75_aki = _donor_cells_iqr_stats(donors[conds == "AKI"])
        n_don_ref, med_ref, q25_ref, q75_ref = _donor_cells_iqr_stats(donors[conds == "Reference"])
        n_don_ckd, _, _, _ = _donor_cells_iqr_stats(donors[conds == "CKD"])
        qc_rows.append(
            {
                "organ": "Kidney_KPMP_Lake_Nature2023",
                "dataset_file": pfile.name,
                "primary_compartment": f"6 Renal Compartments (AKI n={n_don_aki}, CKD n={n_don_ckd}, Reference n={n_don_ref})",
                "donor_id_column": donor_col,
                "matrix_scale_type": scale_type,
                "negative_entries_pct": neg_pct,
                "fold_change_eligible": is_nonneg,
                "n_cells_total_analyzed": int(valid_m.sum()),
                "n_donors_total": n_don_tot,
                "n_donors_disease": n_don_aki,
                "n_donors_control": n_don_ref,
                "cells_per_donor_median_iqr": f"{med_all:.1f} [{q25_all:.1f}, {q75_all:.1f}]",
                "cells_per_donor_disease_median_iqr": f"{med_aki:.1f} [{q25_aki:.1f}, {q75_aki:.1f}]",
                "cells_per_donor_control_median_iqr": f"{med_ref:.1f} [{q25_ref:.1f}, {q75_ref:.1f}]",
            }
        )

        total_unique_donors = len(set(donors[valid_m]))
        min_cells = 5 if total_unique_donors >= 12 else 1

        target_comps = (
            "aPT_Injured_Proximal_Tubule",
            "PT_Canonical_Proximal_Tubule",
            "Renal_Microvascular_EC",
            "Distal_TAL_Collecting_Podocyte",
            "Renal_Stromal_Fibroblast",
            "Renal_Immune_Myeloid",
        )
        for comp in target_comps:
            ref_mask = (comps_arr == comp) & (conds == "Reference")
            if comp == "aPT_Injured_Proximal_Tubule" and int(ref_mask.sum()) < 3:
                ref_mask = np.isin(comps_arr, ["aPT_Injured_Proximal_Tubule", "PT_Canonical_Proximal_Tubule"]) & (conds == "Reference")
            aki_mask = (comps_arr == comp) & (conds == "AKI")
            ckd_mask = (comps_arr == comp) & (conds == "CKD")
            if int(aki_mask.sum()) < 3 or int(ref_mask.sum()) < 3:
                continue

            don_aki, cnt_aki, pb_mean_aki, pb_lin_aki, pb_pct_aki = _compute_pseudobulk_arm_matrix(
                x_mat[aki_mask, :], donors[aki_mask], is_nonneg_log1p=is_nonneg, min_cells_per_donor=min_cells
            )
            don_ref, cnt_ref, pb_mean_ref, pb_lin_ref, pb_pct_ref = _compute_pseudobulk_arm_matrix(
                x_mat[ref_mask, :], donors[ref_mask], is_nonneg_log1p=is_nonneg, min_cells_per_donor=min_cells
            )
            don_ckd, cnt_ckd, pb_mean_ckd, pb_lin_ckd, pb_pct_ckd = (
                _compute_pseudobulk_arm_matrix(
                    x_mat[ckd_mask, :], donors[ckd_mask], is_nonneg_log1p=is_nonneg, min_cells_per_donor=min_cells
                )
                if int(ckd_mask.sum()) >= 3
                else ([], [], np.zeros((0, len(genes))), np.zeros((0, len(genes))), np.zeros((0, len(genes))))
            )
            if len(don_aki) == 0 or len(don_ref) == 0:
                continue

            contrib_rows.append(
                {
                    "organ": "Kidney_KPMP_Lake_Nature2023",
                    "compartment": comp,
                    "matrix_scale_type": scale_type,
                    "min_cells_per_donor_filter": int(min_cells),
                    "primary_statistical_test": "two_sided_donor_mann_whitney_wilcoxon",
                    "n_contributing_donors_disease": len(don_aki),
                    "n_contributing_donors_intermediate_ckd": len(don_ckd),
                    "n_contributing_donors_control": len(don_ref),
                    "n_cells_disease": int(sum(cnt_aki)),
                    "n_cells_intermediate_ckd": int(sum(cnt_ckd)),
                    "n_cells_control": int(sum(cnt_ref)),
                    "cells_per_donor_disease_median_iqr": _fmt_counts_iqr(cnt_aki),
                    "cells_per_donor_intermediate_ckd_median_iqr": _fmt_counts_iqr(cnt_ckd) if cnt_ckd else "NA",
                    "cells_per_donor_control_median_iqr": _fmt_counts_iqr(cnt_ref),
                }
            )

            x_aki = x_mat[aki_mask, :]
            x_ref = x_mat[ref_mask, :]
            x_ckd = x_mat[ckd_mask, :] if int(ckd_mask.sum()) >= 3 else None

            for j, gene in enumerate(genes):
                v_aki = pb_mean_aki[:, j]
                v_ref = pb_mean_ref[:, j]
                v_ckd = pb_mean_ckd[:, j] if len(don_ckd) > 0 else np.array([], dtype=np.float64)

                p_mwu, p_welch = _two_sample_donor_pvals(v_aki, v_ref)

                c_aki = np.asarray(x_aki[:, j].todense()).ravel()
                c_ref = np.asarray(x_ref[:, j].todense()).ravel()
                c_ckd = np.asarray(x_ckd[:, j].todense()).ravel() if x_ckd is not None else np.array([], dtype=np.float32)

                lin_aki = float(np.mean(pb_lin_aki[:, j]))
                lin_ref = float(np.mean(pb_lin_ref[:, j]))
                lin_ckd = float(np.mean(pb_lin_ckd[:, j])) if len(don_ckd) > 0 else float("nan")
                log2fc_aki = math.log2((lin_aki + 1e-3) / (lin_ref + 1e-3)) if is_nonneg else float("nan")
                log2fc_ckd = math.log2((lin_ckd + 1e-3) / (lin_ref + 1e-3)) if (is_nonneg and len(don_ckd) > 0) else float("nan")

                records.append(
                    {
                        "organ": "Kidney_KPMP",
                        "compartment": comp,
                        "gene_symbol": gene,
                        "statistical_unit": "donor_pseudobulk",
                        "primary_statistical_test": "two_sided_donor_mann_whitney_wilcoxon",
                        "matrix_scale_type": scale_type,
                        "n_donors_aki": len(don_aki),
                        "n_donors_ckd": len(don_ckd),
                        "n_donors_reference": len(don_ref),
                        "n_cells_aki": int(aki_mask.sum()),
                        "n_cells_ckd": int(ckd_mask.sum()),
                        "n_cells_reference": int(ref_mask.sum()),
                        "mean_log1p_aki": round(float(np.mean(v_aki)), 5),
                        "mean_log1p_ckd": round(float(np.mean(v_ckd)), 5) if len(v_ckd) > 0 else None,
                        "mean_log1p_reference": round(float(np.mean(v_ref)), 5),
                        "pct_expr_aki": round(float((c_aki > 0).mean() * 100.0), 3),
                        "pct_expr_ckd": round(float((c_ckd > 0).mean() * 100.0), 3) if len(c_ckd) > 0 else None,
                        "pct_expr_reference": round(float((c_ref > 0).mean() * 100.0), 3),
                        "pct_donors_expr_aki": round(float((pb_pct_aki[:, j] > 0.0).mean() * 100.0), 2),
                        "pct_donors_expr_ckd": round(float((pb_pct_ckd[:, j] > 0.0).mean() * 100.0), 2) if len(don_ckd) > 0 else None,
                        "pct_donors_expr_reference": round(float((pb_pct_ref[:, j] > 0.0).mean() * 100.0), 2),
                        "log2fc_aki_vs_ref": round(log2fc_aki, 4) if not math.isnan(log2fc_aki) else None,
                        "log2fc_ckd_vs_ref": round(log2fc_ckd, 4) if not math.isnan(log2fc_ckd) else None,
                        "p_value_aki_vs_ref": p_mwu,
                        "sensitivity_welch_p_aki_vs_ref": p_welch,
                    }
                )

    df_k = pd.DataFrame(records)
    if not df_k.empty:
        df_k["fdr_q_aki_vs_ref"] = df_k.groupby("compartment")["p_value_aki_vs_ref"].transform(
            lambda s: stats.false_discovery_control(np.clip(s.to_numpy(dtype=float), 1e-300, 1.0))
        )
        df_k["sensitivity_welch_fdr_q_aki_vs_ref"] = df_k.groupby("compartment")["sensitivity_welch_p_aki_vs_ref"].transform(
            lambda s: stats.false_discovery_control(np.clip(s.to_numpy(dtype=float), 1e-300, 1.0))
        )
    return df_k, qc_rows, contrib_rows


def analyze_kidney_kpmp_panels(panel_files: list[Path]) -> pd.DataFrame:
    df_k, _, _ = analyze_kidney_kpmp_panels_with_qc(panel_files)
    return df_k


NON_PT_RENAL_COMPARTMENTS = {
    "Renal_Immune_Myeloid",
    "Renal_Microvascular_EC",
    "Renal_Stromal_Fibroblast",
    "Distal_TAL_Collecting_Podocyte",
    "Other_Renal",
}


def compute_cross_organ_lr_scores(
    df_heart: pd.DataFrame,
    df_kidney: pd.DataFrame,
    df_gtex: pd.DataFrame,
) -> pd.DataFrame:
    """Quantify cross-organ endocrine/paracrine communication strictly across genuine non-negative `log1p` compartments."""
    rows: list[dict[str, Any]] = []
    ambient_filtered_n = 0
    liver_tpm_map: dict[str, float] = {}
    if not df_gtex.empty:
        liv = df_gtex[df_gtex["tissue_site_detail_id"].str.lower() == "liver"]
        for r in liv.itertuples(index=False):
            liver_tpm_map[str(r.gene_symbol)] = float(r.median_tpm)

    # Filter out any centered-residual lineages (`mean_log1p_disease` is NA) from UMI-scale communication scores
    df_heart_nonneg = (
        df_heart[df_heart["mean_log1p_disease"].notna() & df_heart["log2fc_disease_vs_control"].notna()].copy()
        if not df_heart.empty and "mean_log1p_disease" in df_heart.columns
        else df_heart
    )
    df_kidney_nonneg = (
        df_kidney[df_kidney["mean_log1p_aki"].notna() & df_kidney["log2fc_aki_vs_ref"].notna()].copy()
        if not df_kidney.empty and "mean_log1p_aki" in df_kidney.columns
        else df_kidney
    )

    for sender_type, lig, rec, axis_name in CROSS_ORGAN_LR_PAIRS:
        if sender_type == "Heart_InSitu":
            if df_heart_nonneg.empty or df_kidney_nonneg.empty:
                continue
            sub_s = df_heart_nonneg[df_heart_nonneg["gene_symbol"] == lig]
            if sub_s.empty:
                continue
            for s_row in sub_s.itertuples(index=False):
                sub_r = df_kidney_nonneg[
                    (df_kidney_nonneg["gene_symbol"] == rec)
                    & (df_kidney_nonneg["compartment"].isin(["aPT_Injured_Proximal_Tubule", "PT_Canonical_Proximal_Tubule", "Renal_Microvascular_EC"]))
                ]
                for r_row in sub_r.itertuples(index=False):
                    if rec == "LRP2" and str(r_row.compartment) in NON_PT_RENAL_COMPARTMENTS:
                        ambient_filtered_n += 1
                        continue
                    score_dis = math.sqrt(max(float(s_row.mean_log1p_disease), 0.0) * max(float(r_row.mean_log1p_aki), 0.0))
                    score_ctl = math.sqrt(max(float(s_row.mean_log1p_control), 0.0) * max(float(r_row.mean_log1p_reference), 0.0))
                    rows.append(
                        {
                            "biological_axis": axis_name,
                            "sender_compartment": f"Heart:{s_row.compartment}",
                            "ligand": lig,
                            "receiver_compartment": f"Kidney:{r_row.compartment}",
                            "receptor": rec,
                            "sender_disease_expr": float(s_row.mean_log1p_disease),
                            "sender_log2fc": float(s_row.log2fc_disease_vs_control),
                            "receiver_aki_expr": float(r_row.mean_log1p_aki),
                            "receiver_aki_pct": float(r_row.pct_expr_aki),
                            "receiver_log2fc_aki": float(r_row.log2fc_aki_vs_ref),
                            "interaction_score_disease": round(score_dis, 5),
                            "interaction_score_healthy": round(score_ctl, 5),
                            "interaction_log2_enrichment": round(math.log2((score_dis + 1e-4) / (score_ctl + 1e-4)), 4),
                        }
                    )
        else:
            liv_tpm = liver_tpm_map.get(lig, 0.0)
            liv_log = math.log1p(liv_tpm)
            for target_df, org_prefix, dis_col, ctl_col, pct_col, fc_col in (
                (df_kidney_nonneg, "Kidney", "mean_log1p_aki", "mean_log1p_reference", "pct_expr_aki", "log2fc_aki_vs_ref"),
                (df_heart_nonneg, "Heart", "mean_log1p_disease", "mean_log1p_control", "pct_expr_disease", "log2fc_disease_vs_control"),
            ):
                if target_df.empty:
                    continue
                sub_r = target_df[target_df["gene_symbol"] == rec]
                for r_row in sub_r.to_dict(orient="records"):
                    if org_prefix == "Kidney" and rec == "LRP2" and str(r_row["compartment"]) in NON_PT_RENAL_COMPARTMENTS:
                        ambient_filtered_n += 1
                        continue
                    r_dis = float(r_row[dis_col] or 0.0)
                    r_ctl = float(r_row[ctl_col] or 0.0)
                    score_dis = math.sqrt(max(liv_log, 0.0) * max(r_dis, 0.0))
                    score_ctl = math.sqrt(max(liv_log, 0.0) * max(r_ctl, 0.0))
                    rows.append(
                        {
                            "biological_axis": axis_name,
                            "sender_compartment": "Liver:Hepatocyte_GTEx",
                            "ligand": lig,
                            "receiver_compartment": f"{org_prefix}:{r_row['compartment']}",
                            "receptor": rec,
                            "sender_disease_expr": round(liv_log, 4),
                            "sender_log2fc": 0.0,
                            "receiver_aki_expr": r_dis,
                            "receiver_aki_pct": float(r_row[pct_col] or 0.0),
                            "receiver_log2fc_aki": float(r_row[fc_col] or 0.0),
                            "interaction_score_disease": round(score_dis, 5),
                            "interaction_score_healthy": round(score_ctl, 5),
                            "interaction_log2_enrichment": round(math.log2((score_dis + 1e-4) / (score_ctl + 1e-4)), 4),
                        }
                    )

    out_df = pd.DataFrame(rows)
    out_df.attrs["ambient_rna_filtered_pairs_n"] = int(ambient_filtered_n)
    return out_df


def render_fig11_scrna_axis(
    df_heart: pd.DataFrame,
    df_kidney: pd.DataFrame,
    df_gtex: pd.DataFrame,
    df_lr: pd.DataFrame,
    out_dir: Path,
) -> None:
    """Render 4-panel publication Figure 11 (`fig11_heart_kidney_scrna_axis.{pdf,png}`) via `.r-env/bin/Rscript`."""
    out_dir.mkdir(parents=True, exist_ok=True)
    rscript_bin = PROJECT_ROOT / ".r-env" / "bin" / "Rscript"
    if not rscript_bin.exists():
        rscript_bin = Path(shutil.which("Rscript") or "Rscript")

    r_plot_code = r'''
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[[1]]
h_csv <- file.path(out_dir, "heart_4lineages_differential_expression.csv")
k_csv <- file.path(out_dir, "kidney_kpmp_differential_expression.csv")
g_csv <- file.path(out_dir, "gtex_systemic_tissue_expression.csv")
lr_csv <- file.path(out_dir, "heart_kidney_ligand_receptor_scores.csv")

df_h <- if (file.exists(h_csv) && file.info(h_csv)$size > 10) read.csv(h_csv) else data.frame()
df_k <- if (file.exists(k_csv) && file.info(k_csv)$size > 10) read.csv(k_csv) else data.frame()
df_g <- if (file.exists(g_csv) && file.info(g_csv)$size > 10) read.csv(g_csv) else data.frame()
df_lr <- if (file.exists(lr_csv) && file.info(lr_csv)$size > 10) read.csv(lr_csv) else data.frame()

# Panel A: Failing vs Healthy Heart Non-Negative Log-Count Lineages (Donor Pseudobulk)
h_genes <- c("ANGPTL4","STAT3","MAPK3","SH2B3","SCARB2","BACH1","CA1","CA2","NPPA","NPPB","PLAUR","SCARB1","LDLR","LRP1")
if (nrow(df_h) > 0) {
  sub_h <- df_h %>%
    filter(!is.na(log2fc_disease_vs_control), gene_symbol %in% h_genes)
  h_keep <- intersect(h_genes, unique(sub_h$gene_symbol))
  c_ord_h <- intersect(c("Endothelial","Fibroblasts","Myeloid","Cardiomyocytes"), unique(sub_h$compartment))
  sub_h <- sub_h %>%
    filter(compartment %in% c_ord_h) %>%
    mutate(
      compartment = factor(compartment, levels = c_ord_h),
      gene_symbol = factor(gene_symbol, levels = rev(h_keep)),
      fc_cap = pmax(pmin(log2fc_disease_vs_control, 2.0), -2.0)
    )
  p_a <- ggplot(sub_h, aes(x = compartment, y = gene_symbol, size = pct_expr_disease, fill = fc_cap)) +
    geom_point(shape = 21, color = "#1b2631", stroke = 0.45) +
    scale_fill_gradient2(low = "#2471a3", mid = "#f8f9f9", high = "#cb4335", midpoint = 0, limits = c(-2, 2), name = "Donor Pseudobulk\nHF vs Donor log2FC") +
    scale_size_continuous(range = c(1.6, 7.2), name = "% Expressing\nin HF") +
    labs(
      title = "A. Failing Human Heart Donor-Level Pseudobulk Secretome & Candidate Targets",
      subtitle = "Reichart et al. Science 2022 (61 HF vs 18 Healthy Donors; raw non-negative log1p layers)",
      x = NULL, y = NULL
    ) +
    theme_bw(base_size = 10.2) +
    theme(
      axis.text.x = element_text(face = "bold", size = 9.2),
      axis.text.y = element_text(face = "bold", size = 9.0),
      plot.title = element_text(face = "bold", size = 11.0),
      plot.subtitle = element_text(size = 8.8, color = "grey30")
    )
} else {
  p_a <- ggplot() + theme_void()
}

# Panel B: GTEx Systemic Tissue Origin Bar Plot (LPA, SERPINF2, ANGPTL4)
if (nrow(df_g) > 0) {
  key_t <- c("Liver","Heart_Left_Ventricle","Heart_Atrial_Appendage","Artery_Coronary","Kidney_Cortex","Kidney_Medulla","Adipose_Subcutaneous","Whole_Blood")
  t_lbl <- c(
    Liver = "Liver (Hepatocyte)",
    Heart_Left_Ventricle = "Heart (LV)",
    Heart_Atrial_Appendage = "Heart (AA)",
    Artery_Coronary = "Coronary Artery",
    Kidney_Cortex = "Kidney Cortex",
    Kidney_Medulla = "Kidney Medulla",
    Adipose_Subcutaneous = "Subcut. Adipose",
    Whole_Blood = "Whole Blood"
  )
  sub_g <- df_g %>%
    filter(gene_symbol %in% c("LPA","SERPINF2","ANGPTL4"), tissue_site_detail_id %in% key_t) %>%
    mutate(
      tissue_clean = factor(t_lbl[tissue_site_detail_id], levels = rev(unname(t_lbl[key_t[key_t %in% unique(tissue_site_detail_id)]]))),
      log10_tpm = log10(median_tpm + 1.0),
      gene_symbol = factor(gene_symbol, levels = c("LPA","SERPINF2","ANGPTL4"))
    )
  p_b <- ggplot(sub_g, aes(x = log10_tpm, y = tissue_clean, fill = gene_symbol)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.7) +
    scale_fill_manual(values = c(LPA = "#c0392b", SERPINF2 = "#2874a6", ANGPTL4 = "#d68910"), name = "Secreted\nLigand") +
    labs(
      title = "B. Systemic Transcriptional Origin Across Human Tissues",
      subtitle = "GTEx Portal v8: Liver-specific endocrine LPA/SERPINF2 vs multi-tissue ANGPTL4",
      x = "Median Expression log10(TPM + 1)", y = NULL
    ) +
    theme_bw(base_size = 10.2) +
    theme(
      axis.text.y = element_text(face = "bold", size = 9.0),
      plot.title = element_text(face = "bold", size = 11.0),
      plot.subtitle = element_text(size = 8.8, color = "grey30")
    )
} else {
  p_b <- ggplot() + theme_void()
}

# Panel C: KPMP Human Kidney AKI vs Reference Donor-Level Pseudobulk
k_genes <- c("ANGPTL4","ITGB1","ITGAV","ITGB5","NRP1","NRP2","SDC4","SDC2","SCARB1","LDLR","LRP1","LRP2","PLAUR","CA1","CA2","CA4","CA12","STAT3","MAPK3","SCARB2","BACH1","HAVCR1")
if (nrow(df_k) > 0) {
  k_keep <- intersect(k_genes, unique(df_k$gene_symbol))
  c_ord <- c("aPT_Injured_Proximal_Tubule","PT_Canonical_Proximal_Tubule","Renal_Microvascular_EC","Distal_TAL_Collecting_Podocyte","Renal_Stromal_Fibroblast","Renal_Immune_Myeloid")
  c_lbl <- c(
    aPT_Injured_Proximal_Tubule = "aPT\n(Injured PT)",
    PT_Canonical_Proximal_Tubule = "Canonical\nPT",
    Renal_Microvascular_EC = "Renal\nEC",
    Distal_TAL_Collecting_Podocyte = "TAL / Distal\n/ Podocyte",
    Renal_Stromal_Fibroblast = "Renal\nStroma",
    Renal_Immune_Myeloid = "Renal\nMyeloid"
  )
  c_pres <- c_ord[c_ord %in% unique(df_k$compartment)]
  sub_k <- df_k %>%
    filter(!is.na(log2fc_aki_vs_ref), gene_symbol %in% k_keep, compartment %in% c_pres) %>%
    mutate(
      comp_f = factor(c_lbl[compartment], levels = unname(c_lbl[c_pres])),
      gene_symbol = factor(gene_symbol, levels = rev(k_keep)),
      fc_cap = pmax(pmin(log2fc_aki_vs_ref, 2.0), -2.0)
    )
  p_c <- ggplot(sub_k, aes(x = comp_f, y = gene_symbol, size = pct_expr_aki, fill = fc_cap)) +
    geom_point(shape = 21, color = "#1b2631", stroke = 0.4) +
    scale_fill_gradient2(low = "#2471a3", mid = "#f8f9f9", high = "#cb4335", midpoint = 0, limits = c(-2, 2), name = "Donor Pseudobulk\nAKI vs Ref log2FC") +
    scale_size_continuous(range = c(1.4, 6.5), name = "% Expressing\nin AKI") +
    labs(
      title = "C. Human AKI Kidney Cognate Receptors & Carbonic Anhydrase Isozymes",
      subtitle = "KPMP Lake et al. Nature 2023 (6 AKI vs 13 Reference Donors; donor-level pseudobulk)",
      x = NULL, y = NULL
    ) +
    theme_bw(base_size = 10.0) +
    theme(
      axis.text.x = element_text(face = "bold", size = 8.4),
      axis.text.y = element_text(face = "bold", size = 8.4),
      plot.title = element_text(face = "bold", size = 11.0),
      plot.subtitle = element_text(size = 8.8, color = "grey30")
    )
} else {
  p_c <- ggplot() + theme_void()
}

# Panel D: Cross-Organ Cardiorenal & Hepatorenal Communication Axis Scores
if (nrow(df_lr) > 0) {
  top_lr <- df_lr %>%
    mutate(
      axis_group = ifelse(grepl("^Heart:", sender_compartment), "Cardiac In-Situ Secretome -> Kidney (scRNA UMI Scale)", "Hepatic Endocrine -> Heart/Kidney (GTEx/scRNA Scale)")
    ) %>%
    group_by(axis_group) %>%
    arrange(desc(interaction_score_disease)) %>%
    slice_head(n = 7L) %>%
    ungroup() %>%
    mutate(
      s_short = gsub("^Heart:", "H:", gsub("^Liver:Hepatocyte_GTEx$", "Liver", sender_compartment)),
      r_short = gsub("^Kidney:", "K:", gsub("aPT_Injured_Proximal_Tubule", "aPT", gsub("PT_Canonical_Proximal_Tubule", "PT", gsub("Renal_Microvascular_EC", "EC", gsub("^Heart:", "H:", receiver_compartment))))),
      pair_lbl = sprintf("%s %s -> %s %s", s_short, ligand, r_short, receptor)
    )
  top_lr$pair_lbl <- factor(top_lr$pair_lbl, levels = rev(unique(top_lr$pair_lbl)))
  top_lr$axis_group <- factor(
    top_lr$axis_group,
    levels = c("Cardiac In-Situ Secretome -> Kidney (scRNA UMI Scale)", "Hepatic Endocrine -> Heart/Kidney (GTEx/scRNA Scale)")
  )
  lr_long <- bind_rows(
    top_lr %>% transmute(axis_group, pair_lbl, state = "Healthy / Reference", score = interaction_score_healthy),
    top_lr %>% transmute(axis_group, pair_lbl, state = "Heart Failure + AKI", score = interaction_score_disease)
  ) %>% mutate(state = factor(state, levels = c("Healthy / Reference", "Heart Failure + AKI")))

  p_d <- ggplot(lr_long, aes(x = score, y = pair_lbl, fill = state)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.68) +
    facet_wrap(~axis_group, ncol = 1L, scales = "free") +
    scale_fill_manual(values = c("Healthy / Reference" = "#95a5a6", "Heart Failure + AKI" = "#d35400"), name = "Clinical State") +
    labs(
      title = "D. Top Cross-Organ Cardiorenal & Hepatorenal Receptor Axes",
      subtitle = "Donor-pseudobulk communication score sqrt(E_sender * E_receiver)",
      x = "Cross-Organ Communication Score", y = NULL
    ) +
    theme_bw(base_size = 9.8) +
    theme(
      strip.background = element_rect(fill = "#ebedef"),
      strip.text = element_text(face = "bold", size = 8.6),
      axis.text.y = element_text(face = "bold", size = 8.0),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 11.0),
      plot.subtitle = element_text(size = 8.8, color = "grey30")
    )
} else {
  p_d <- ggplot() + theme_void()
}

combined <- (p_a | p_b) / (p_c | p_d) + plot_layout(heights = c(1.0, 1.25))
ggsave(file.path(out_dir, "fig11_heart_kidney_scrna_axis.pdf"), combined, width = 16.5, height = 12.0)
ggsave(file.path(out_dir, "fig11_heart_kidney_scrna_axis.png"), combined, width = 16.5, height = 12.0, dpi = 300)
'''
    r_tmp = out_dir / "_render_fig11_tmp.R"
    r_tmp.write_text(r_plot_code, encoding="utf-8")
    try:
        subprocess.run([str(rscript_bin), str(r_tmp), str(out_dir)], check=True, capture_output=True, text=True)
    finally:
        if r_tmp.exists():
            r_tmp.unlink()


def load_verified_clinical_cohort_counts(project_root: Path) -> dict[str, Any] | None:
    """Dynamically extract and cross-check all CRS-1 cohort counts from aggregate JSONs (zero hardcoding)."""
    agg_dir = project_root / "outputs" / "aggregates"
    qc_path = agg_dir / "qc_summary.json"
    lcmm_path = agg_dir / "lcmm_summary.json"
    lm_path = agg_dir / "landmark_and_sensitivity_summary.json"
    tte_path = agg_dir / "tte" / "tte_summary.json"
    if not (qc_path.exists() and lcmm_path.exists() and lm_path.exists() and tte_path.exists()):
        return None

    qc = json.loads(qc_path.read_text(encoding="utf-8"))
    lcmm = json.loads(lcmm_path.read_text(encoding="utf-8"))
    lm = json.loads(lm_path.read_text(encoding="utf-8"))
    tte = json.loads(tte_path.read_text(encoding="utf-8"))

    m_adm = int(qc["subgroup_and_outcome_counts"]["mimic_iv"]["eligible_total_n"])
    e_adm = int(qc["subgroup_and_outcome_counts"]["eicu_crd"]["eligible_total_n"])

    m_traj = int(lcmm["consort_trajectory_reconciliation"]["mimic_iv"]["trajectory_evaluable_n"])
    e_traj = int(lcmm["consort_trajectory_reconciliation"]["eicu_crd"]["trajectory_evaluable_n"])
    e_no_win_masked = str(
        lcmm["consort_trajectory_reconciliation"]["eicu_crd"]["excluded_no_valid_72h_trajectory_window_n"]
    )

    m_lm = int(lm["landmark_72h_analysis"]["mimic_iv_flow"]["n_landmark_72h_eligible_masked"])
    e_lm = int(lm["landmark_72h_analysis"]["eicu_crd_190hosp_flow"]["n_landmark_72h_eligible_masked"])

    m_f = tte["eligibility_funnel"]["mimic_iv"]
    e_f = tte["eligibility_funnel"]["eicu_crd"]
    m_tte = int(m_f["step2_tte_eligible_n_masked"])
    e_tte = int(e_f["step2_tte_eligible_n_masked"])
    m_ent = int(m_f.get("enteral_capable_12h_n_masked") or m_f["enteral_capable_48h_n_masked"])
    e_ent = int(e_f.get("enteral_capable_12h_n_masked") or e_f["enteral_capable_48h_n_masked"])

    discovery_str = (
        f"MIMIC-IV v3.1 (N = {m_adm:,} CRS-1 ICU admissions; N = {m_traj:,} trajectory-assigned; "
        f"N = {m_lm:,} 72h-Landmark eligible; N = {m_tte:,} TTE eligible; N = {m_ent:,} enteral-capable TTE)"
    )
    validation_str = (
        f"eICU-CRD v2.0, 190 qualified hospitals (N = {e_adm:,} CRS-1 ICU admissions; "
        f"N = {e_traj:,} trajectory-assigned [{e_no_win_masked} without valid 72h windows]; "
        f"N = {e_lm:,} 72h-Landmark eligible; N = {e_tte:,} TTE eligible; N = {e_ent:,} enteral-capable TTE)"
    )

    return {
        "discovery_cohort": discovery_str,
        "validation_cohort": validation_str,
        "cohort_counts_verified": {
            "mimic_iv": {
                "crs1_admissions": m_adm,
                "trajectory_assigned": m_traj,
                "landmark_72h_eligible": m_lm,
                "tte_eligible": m_tte,
                "enteral_tte_eligible": m_ent,
            },
            "eicu_crd": {
                "qualified_hospitals": 190,
                "crs1_admissions": e_adm,
                "excluded_no_valid_72h_window_masked": e_no_win_masked,
                "trajectory_assigned": e_traj,
                "landmark_72h_eligible": e_lm,
                "tte_eligible": e_tte,
                "enteral_tte_eligible": e_ent,
            },
            "combined_totals": {
                "crs1_admissions": m_adm + e_adm,
                "trajectory_assigned": m_traj + e_traj,
                "landmark_72h_eligible": m_lm + e_lm,
                "tte_eligible": m_tte + e_tte,
                "enteral_tte_eligible": m_ent + e_ent,
            },
        },
    }


def build_final_multiomics_synthesis(
    *,
    project_root: Path,
    omics_out_dir: Path,
    df_gtex: pd.DataFrame,
    df_heart: pd.DataFrame,
    df_kidney: pd.DataFrame,
    df_lr: pd.DataFrame,
    df_donor_qc: pd.DataFrame | None = None,
    df_comp_contrib: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Assemble the complete CRS-1 clinical + multi-omics capstone synthesis JSON."""
    mr_qc_path = omics_out_dir / "mr" / "mr_overview_and_qc.json"
    drug_csv = omics_out_dir / "mr" / "cardiorenal_targets_druggability.csv"
    coloc_csv = omics_out_dir / "coloc" / "stage3_coloc_results.csv"
    inv_json = omics_out_dir / "scrna_inventory.json"
    tte_csv = project_root / "outputs" / "aggregates" / "tte" / "tte_primary_outcomes.csv"

    mr_qc = json.loads(mr_qc_path.read_text(encoding="utf-8")) if mr_qc_path.exists() else {}
    df_drug = pd.read_csv(drug_csv) if drug_csv.exists() else pd.DataFrame()
    df_coloc = pd.read_csv(coloc_csv) if coloc_csv.exists() else pd.DataFrame()
    scrna_inv = json.loads(inv_json.read_text(encoding="utf-8")) if inv_json.exists() else {}

    clinical_tte_anchor: list[dict[str, Any]] = []
    if tte_csv.exists():
        df_tte = pd.read_csv(tte_csv)
        out_col = "endpoint_code" if "endpoint_code" in df_tte.columns else ("outcome" if "outcome" in df_tte.columns else "")
        if out_col:
            sub_tte = df_tte[df_tte[out_col].isin(["make28_in_hosp", "make28_in_hosp_cif", "death_in_hosp_28d", "death_in_hosp_28d_cif"])]
            if "analysis_population" in sub_tte.columns:
                sub_tte = sub_tte[sub_tte["analysis_population"] == "Full_TTE_Cohort"]
            clinical_tte_anchor = sub_tte.replace({np.nan: None}).to_dict(orient="records")

    verified_clinical = load_verified_clinical_cohort_counts(project_root)
    if verified_clinical is not None and clinical_tte_anchor:
        v_counts = verified_clinical["cohort_counts_verified"]
        for row in clinical_tte_anchor:
            coh = str(row.get("cohort") or "")
            n_elig = int(row["n_eligible_masked"])
            if "MIMIC" in coh:
                assert n_elig == v_counts["mimic_iv"]["tte_eligible"], (
                    f"MIMIC TTE N mismatch: header={v_counts['mimic_iv']['tte_eligible']} vs table={n_elig}"
                )
            elif "eICU" in coh:
                assert n_elig == v_counts["eicu_crd"]["tte_eligible"], (
                    f"eICU TTE N mismatch: header={v_counts['eicu_crd']['tte_eligible']} vs table={n_elig}"
                )

    if not df_heart.empty:
        nonneg_h = df_heart[df_heart["mean_log1p_disease"].notna()]
        if not nonneg_h.empty:
            assert float(nonneg_h["mean_log1p_disease"].min()) >= 0.0, "Negative mean_log1p_disease detected in df_heart!"
            assert float(nonneg_h["mean_log1p_control"].min()) >= 0.0, "Negative mean_log1p_control detected in df_heart!"

    coloc_highlights: list[dict[str, Any]] = []
    if not df_coloc.empty:
        coloc_highlights = (
            df_coloc.sort_values("PP_H4", ascending=False, na_position="last")
            .head(15)
            .replace({np.nan: None})
            .to_dict(orient="records")
        )

    angptl4_heart = (
        df_heart[(df_heart["gene_symbol"] == "ANGPTL4") & df_heart["mean_log1p_disease"].notna()]
        .replace({np.nan: None})
        .to_dict(orient="records")
        if not df_heart.empty
        else []
    )
    angptl4_kidney_receptors = (
        df_kidney[
            df_kidney["gene_symbol"].isin(["ANGPTL4", "ITGB1", "ITGAV", "ITGB5", "NRP1", "NRP2", "SDC4", "SDC2"])
            & df_kidney["compartment"].isin(["aPT_Injured_Proximal_Tubule", "PT_Canonical_Proximal_Tubule", "Renal_Microvascular_EC"])
        ]
        .replace({np.nan: None})
        .to_dict(orient="records")
        if not df_kidney.empty
        else []
    )
    ca_isozyme_renal: list[dict[str, Any]] = (
        df_kidney[
            df_kidney["gene_symbol"].isin(["CA1", "CA2", "CA4", "CA12"])
            & df_kidney["compartment"].isin(["aPT_Injured_Proximal_Tubule", "PT_Canonical_Proximal_Tubule", "Renal_Microvascular_EC"])
        ]
        .replace({np.nan: None})
        .to_dict(orient="records")
        if not df_kidney.empty
        else []
    )
    hepatic_origins: dict[str, Any] = {}
    if not df_gtex.empty:
        for g in ("LPA", "SERPINF2", "ANGPTL4", "CA1"):
            sub_g = df_gtex[df_gtex["gene_symbol"] == g].sort_values("median_tpm", ascending=False)
            if not sub_g.empty:
                liv_rows = sub_g[sub_g["tissue_site_detail_id"].str.lower() == "liver"]
                liv_tpm = float(liv_rows["median_tpm"].iloc[0]) if not liv_rows.empty else 0.0
                hepatic_origins[g] = {
                    "top_tissue": str(sub_g.iloc[0]["tissue_site_detail_id"]),
                    "top_tissue_median_tpm": float(sub_g.iloc[0]["median_tpm"]),
                    "liver_median_tpm": liv_tpm,
                }

    raw_bytes = sum(
        p.stat().st_size for p in (project_root / "data" / "omics_raw").rglob("*") if p.is_file()
    ) if (project_root / "data" / "omics_raw").exists() else 0
    proc_bytes = sum(
        p.stat().st_size for p in (project_root / "data" / "omics_processed").rglob("*") if p.is_file()
    ) if (project_root / "data" / "omics_processed").exists() else 0

    ambient_filtered_n = int(df_lr.attrs.get("ambient_rna_filtered_pairs_n", 0))
    if not df_lr.empty:
        amb_mask = (
            (df_lr["receptor"] == "LRP2")
            & df_lr["receiver_compartment"].str.startswith("Kidney:")
            & (~df_lr["receiver_compartment"].isin(["Kidney:PT_Canonical_Proximal_Tubule", "Kidney:aPT_Injured_Proximal_Tubule"]))
        )
        if int(amb_mask.sum()) > 0:
            ambient_filtered_n += int(amb_mask.sum())
            df_lr = df_lr.loc[~amb_mask].reset_index(drop=True)

    pillar_1_payload: dict[str, Any] = {
        "discovery_cohort": (
            verified_clinical["discovery_cohort"]
            if verified_clinical is not None
            else "MIMIC-IV v3.1 (Synthetic Test Fixture)"
        ),
        "validation_cohort": (
            verified_clinical["validation_cohort"]
            if verified_clinical is not None
            else "eICU-CRD v2.0 (Synthetic Test Fixture)"
        ),
        "cohort_counts_verified": (
            verified_clinical["cohort_counts_verified"] if verified_clinical is not None else None
        ),
        "atorvastatin_tte_primary_summary": clinical_tte_anchor,
    }

    synthesis = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "disk_budget_compliance": {
            "budget_limit_gb": 7.0,
            "peak_stage4_limit_gb": 6.0,
            "final_retained_raw_gb": round(raw_bytes / 1e9, 3),
            "final_retained_processed_gb": round(proc_bytes / 1e9, 3),
            "final_total_omics_gb": round((raw_bytes + proc_bytes) / 1e9, 3),
            "peak_stage4_observed_gb": scrna_inv.get("peak_disk_gb_observed"),
        },
        "pillar_1_clinical_dual_icu_anchor": pillar_1_payload,
        "pillar_2_hmgcr_genetic_falsification": mr_qc.get("module_3a_hmgcr", {}),
        "pillar_3_proteome_wide_cardiorenal_mr": mr_qc.get("module_3b_proteome", {}),
        "pillar_4_druggability_and_2026_clinical_pipeline": (
            df_drug.replace({np.nan: None}).to_dict(orient="records") if not df_drug.empty else []
        ),
        "pillar_5_stage3_regional_colocalization": {
            "total_pairs_evaluated": int(len(df_coloc)),
            "strong_coloc_H4_ge_080_count": int(df_coloc["strong_coloc_H4_ge_080"].sum()) if not df_coloc.empty else 0,
            "moderate_coloc_H4_ge_050_count": int(df_coloc["moderate_coloc_H4_ge_050"].sum()) if not df_coloc.empty else 0,
            "top_colocalization_pairs": coloc_highlights,
        },
        "pillar_6_stage4_scrna_and_gtex_origin_tracing": {
            "statistical_replication_unit": "donor_level_pseudobulk",
            "primary_statistical_test": "two_sided_donor_mann_whitney_wilcoxon",
            "scrna_datasets_streamed": scrna_inv.get("dataset_count", 0),
            "scrna_retained_panel_mb": scrna_inv.get("total_retained_panel_mb", 0.0),
            "donor_and_layer_qc_summary": (
                df_donor_qc.replace({np.nan: None}).to_dict(orient="records")
                if df_donor_qc is not None and not df_donor_qc.empty
                else []
            ),
            "compartment_donor_contributions": (
                df_comp_contrib.replace({np.nan: None}).to_dict(orient="records")
                if df_comp_contrib is not None and not df_comp_contrib.empty
                else []
            ),
            "ambient_rna_filtered_pairs_n": ambient_filtered_n,
            "gtex_systemic_origin_summary": hepatic_origins,
            "axis_a_cardiac_angptl4_in_situ_secretion": angptl4_heart,
            "axis_a_renal_apt_ec_cognate_receptors": angptl4_kidney_receptors,
            "ca_isozyme_proximal_tubule_summary": ca_isozyme_renal,
            "top_cross_organ_ligand_receptor_axes": (
                pd.concat(
                    [
                        df_lr[df_lr["sender_compartment"].str.startswith("Heart:")].sort_values("interaction_score_disease", ascending=False).head(8),
                        df_lr[df_lr["sender_compartment"].str.startswith("Liver:")].sort_values("interaction_score_disease", ascending=False).head(8),
                    ],
                    ignore_index=True,
                )
                .replace({np.nan: None})
                .to_dict(orient="records")
                if not df_lr.empty
                else []
            ),
        },
    }

    out_json = omics_out_dir / "final_multiomics_synthesis.json"
    out_json.write_text(json.dumps(synthesis, indent=2, ensure_ascii=False), encoding="utf-8")
    return synthesis


def run_scrna_axis_pipeline(
    *,
    panel_dir: Path,
    omics_out_dir: Path,
    project_root: Path = PROJECT_ROOT,
    gtex_api_base: str = "https://gtexportal.org/api/v2",
) -> dict[str, Any]:
    scrna_out_dir = omics_out_dir / "scrna"
    scrna_out_dir.mkdir(parents=True, exist_ok=True)

    panel_files = sorted(panel_dir.glob("*_panel.h5ad"))
    heart_panels = [p for p in panel_files if "heart" in p.name.lower()]
    kidney_panels = [p for p in panel_files if "kidney" in p.name.lower()]

    if not heart_panels or not kidney_panels:
        raise FileNotFoundError(
            f"Expected both heart and kidney slim `.h5ad` panels in {panel_dir} "
            f"(found heart={len(heart_panels)}, kidney={len(kidney_panels)})"
        )

    candidate_genes = [
        "LPA", "SERPINF2", "ANGPTL4", "CA1", "CA2", "CA4", "CA12",
        "STAT3", "MAPK3", "SH2B3", "ABO", "EIF1AD", "MANEA", "SCARB2", "BACH1",
    ]
    gtex_csv = scrna_out_dir / "gtex_systemic_tissue_expression.csv"
    if _TEST_HTTP_TRANSPORT is None and gtex_csv.exists() and gtex_csv.stat().st_size > 80:
        df_gtex = pd.read_csv(gtex_csv)
    else:
        df_gtex = fetch_gtex_median_expression(candidate_genes, gtex_api_base=gtex_api_base)
        df_gtex.to_csv(gtex_csv, index=False)

    df_heart, qc_heart, contrib_heart = analyze_heart_panels_with_qc(heart_panels)
    df_heart.to_csv(scrna_out_dir / "heart_4lineages_differential_expression.csv", index=False)

    df_kidney, qc_kidney, contrib_kidney = analyze_kidney_kpmp_panels_with_qc(kidney_panels)
    df_kidney.to_csv(scrna_out_dir / "kidney_kpmp_differential_expression.csv", index=False)

    df_donor_qc = pd.DataFrame(qc_heart + qc_kidney)
    df_donor_qc.to_csv(scrna_out_dir / "scrna_donor_and_layer_qc_summary.csv", index=False)

    df_comp_contrib = pd.DataFrame(contrib_heart + contrib_kidney)
    df_comp_contrib.to_csv(scrna_out_dir / "scrna_compartment_donor_contributions.csv", index=False)

    df_lr = compute_cross_organ_lr_scores(df_heart, df_kidney, df_gtex)
    df_lr.to_csv(scrna_out_dir / "heart_kidney_ligand_receptor_scores.csv", index=False)

    render_fig11_scrna_axis(df_heart, df_kidney, df_gtex, df_lr, scrna_out_dir)

    synthesis = build_final_multiomics_synthesis(
        project_root=project_root,
        omics_out_dir=omics_out_dir,
        df_gtex=df_gtex,
        df_heart=df_heart,
        df_kidney=df_kidney,
        df_lr=df_lr,
        df_donor_qc=df_donor_qc,
        df_comp_contrib=df_comp_contrib,
    )
    return {
        "heart_de_rows": int(len(df_heart)),
        "kidney_de_rows": int(len(df_kidney)),
        "donor_qc_rows": int(len(df_donor_qc)),
        "compartment_contrib_rows": int(len(df_comp_contrib)),
        "gtex_rows": int(len(df_gtex)),
        "lr_rows": int(len(df_lr)),
        "synthesis_json": str(omics_out_dir / "final_multiomics_synthesis.json"),
        "fig11_png": str(scrna_out_dir / "fig11_heart_kidney_scrna_axis.png"),
        "final_total_omics_gb": synthesis["disk_budget_compliance"]["final_total_omics_gb"],
    }


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Stage 4 GTEx + Donor-Level Pseudobulk Heart & KPMP Kidney scRNA-seq tracing.")
    p.add_argument("--panel-dir", type=Path, default=PROJECT_ROOT / "data" / "omics_processed" / "scrna_panels")
    p.add_argument("--omics-out-dir", type=Path, default=PROJECT_ROOT / "outputs" / "omics")
    p.add_argument("--project-root", type=Path, default=PROJECT_ROOT)
    p.add_argument("--gtex-api-base", type=str, default="https://gtexportal.org/api/v2")
    p.add_argument("--gtex-only", action="store_true", help="Only fetch and cache GTEx median tissue expression CSV.")
    args = p.parse_args(argv)

    if args.gtex_only:
        scrna_out_dir = args.omics_out_dir / "scrna"
        scrna_out_dir.mkdir(parents=True, exist_ok=True)
        candidate_genes = [
            "LPA", "SERPINF2", "ANGPTL4", "CA1", "CA2", "CA4", "CA12",
            "STAT3", "MAPK3", "SH2B3", "ABO", "EIF1AD", "MANEA", "SCARB2", "BACH1",
        ]
        df_gtex = fetch_gtex_median_expression(candidate_genes, gtex_api_base=args.gtex_api_base)
        if df_gtex.empty:
            raise RuntimeError("GTEx Portal REST API returned 0 rows (network unreachable or blocked).")
        df_gtex.to_csv(scrna_out_dir / "gtex_systemic_tissue_expression.csv", index=False)
        print(json.dumps({"gtex_rows": int(len(df_gtex)), "csv": str(scrna_out_dir / "gtex_systemic_tissue_expression.csv")}))
        return 0

    res = run_scrna_axis_pipeline(
        panel_dir=args.panel_dir,
        omics_out_dir=args.omics_out_dir,
        project_root=args.project_root,
        gtex_api_base=args.gtex_api_base,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
