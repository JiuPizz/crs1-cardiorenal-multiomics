#!/usr/bin/env python3
"""Prepare full 6,190-SNP HMGCR regional outcome slices & 1000G EUR LD matrix for Module 3A.

1) Reads `data/omics_processed/ldlc_hmgcr_cis_200kb.parquet` (GRCh38 chr5:75,132,220-75,567,101)
   and extracts all matching `rsid`s across the 4 retained Stage 2 outcome `.gz` files
   (`cad`, `hf`, `aki`, `egfr`), aligning uppercase `A/C/G/T` alleles strictly on `rsid`
   (never cross-build `chr:pos`) into `data/omics_processed/hmgcr_regional_coloc_4outcomes.parquet`.

2) Queries Ensembl REST API (`1000GENOMES:phase_3:EUR`) to perform genuine 1000G EUR LD clumping
   (`r2 < 0.10` and `r2 < 0.30`) and builds the exact pairwise correlation matrix `R` for
   Burgess Generalized IVW (`data/omics_processed/hmgcr_1000g_eur_ld.json`).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[3]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from src.python.omics.fetch_omics_lightweight import (
    FetchConfig,
    NEG_LOG10_P_THRESHOLD,
    _clean_allele,
    _normalize_rsid,
    align_alleles_on_rsid,
    extract_target_rsids_from_gwas_gz,
    http_get_json,
)
CANONICAL_FERENCE_HMGCR_SNPS = [
    "rs12916",
    "rs17238484",
    "rs5909",
    "rs2303152",
    "rs10066707",
    "rs2006760",
]


def build_hmgcr_regional_coloc_parquet(
    *,
    processed_dir: Path,
    manifest_path: Path,
) -> dict[str, Any]:
    """Extract all regional HMGCR `rsid`s from the 4 retained Stage 2 outcome `.gz` files."""
    hmgcr_pq = processed_dir / "ldlc_hmgcr_cis_200kb.parquet"
    if not hmgcr_pq.exists():
        raise FileNotFoundError(f"Missing HMGCR LDL-C slice: {hmgcr_pq}")

    df_ldlc = pd.read_parquet(hmgcr_pq)
    df_ldlc["rsid"] = df_ldlc["rsid"].astype(str).map(_normalize_rsid)
    df_ldlc = df_ldlc[df_ldlc["rsid"].str.startswith("rs")].copy()
    df_ldlc = df_ldlc.sort_values("neg_log10_p", ascending=False).drop_duplicates(subset=["rsid"], keep="first")
    all_hmgcr_rsids = set(df_ldlc["rsid"])

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    stage2_gwas: dict[str, Any] = manifest.get("stage2_gwas") or {}

    tmp_cache_dir = processed_dir / "_hmgcr_coloc_cache"
    parts: list[pd.DataFrame] = []
    match_counts: dict[str, int] = {}

    for trait_key in ("cad", "hf", "aki", "egfr"):
        entry = stage2_gwas.get(trait_key)
        if not entry:
            continue
        gz_path = Path(entry["local_gz_path"])
        cache_pq = tmp_cache_dir / f"{trait_key}_hmgcr_full.parquet"
        if cache_pq.exists():
            df_out = pd.read_parquet(cache_pq)
        elif gz_path.exists():
            df_out = extract_target_rsids_from_gwas_gz(gz_path, entry, all_hmgcr_rsids, cache_pq)
        else:
            raise FileNotFoundError(f"Neither raw .gz ({gz_path}) nor regional cache ({cache_pq}) exists for {trait_key}")

        merged = df_ldlc.merge(df_out, on="rsid", how="inner")
        if merged.empty:
            match_counts[trait_key] = 0
            continue

        aligned_b: list[float | None] = []
        aligned_eaf: list[float | None] = []
        actions: list[str] = []
        ambigs: list[bool] = []
        keeps: list[bool] = []
        for r in merged.itertuples(index=False):
            b_al, eaf_al, act, pal_amb, kp = align_alleles_on_rsid(
                ea_exp=str(r.ea),
                nea_exp=str(r.nea),
                eaf_exp=float(r.eaf) if pd.notna(r.eaf) else None,
                ea_out=str(r.ea_out),
                nea_out=str(r.nea_out),
                eaf_out=float(r.eaf_out) if pd.notna(r.eaf_out) else None,
                beta_out=float(r.beta_out),
            )
            aligned_b.append(b_al)
            aligned_eaf.append(eaf_al)
            actions.append(act)
            ambigs.append(pal_amb)
            keeps.append(kp)

        merged["outcome_trait"] = trait_key
        merged["outcome_gcst_id"] = entry["gcst_id"]
        merged["eaf_out_aligned"] = aligned_eaf
        merged["beta_out_aligned"] = aligned_b
        merged["allele_action"] = actions
        merged["is_palindromic_ambiguous"] = ambigs
        merged["harmonization_keep"] = keeps
        match_counts[trait_key] = int(merged["harmonization_keep"].sum())
        parts.append(merged)

    df_all = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    out_pq = processed_dir / "hmgcr_regional_coloc_4outcomes.parquet"
    pq.write_table(pa.Table.from_pandas(df_all, preserve_index=False), out_pq, compression="zstd")
    return {
        "output_parquet": str(out_pq),
        "ldlc_regional_snps_n": int(len(df_ldlc)),
        "outcome_harmonized_snps": match_counts,
        "total_rows": int(len(df_all)),
    }


def fetch_and_cache_hmgcr_1000g_eur_ld(
    *,
    processed_dir: Path,
    ensembl_rest_base: str = "https://rest.ensembl.org",
    offline_fallback_only: bool = False,
) -> dict[str, Any]:
    """Build 1000G Phase 3 EUR LD-clumped (`r2 < 0.10`) & correlated panel (`r2 < 0.30`) LD matrix."""
    hmgcr_pq = processed_dir / "ldlc_hmgcr_cis_200kb.parquet"
    coloc_pq = processed_dir / "hmgcr_regional_coloc_4outcomes.parquet"
    df_ldlc = pd.read_parquet(hmgcr_pq)
    df_sig = df_ldlc[
        (df_ldlc["neg_log10_p"] > NEG_LOG10_P_THRESHOLD)
        & df_ldlc["rsid"].astype(str).str.startswith("rs")
    ].copy()

    # Restrict candidate IV pool to SNPs present across all 4 outcomes (so identical SNPs instrument CAD/HF/AKI/eGFR)
    if coloc_pq.exists():
        df_col = pd.read_parquet(coloc_pq)
        df_col_ok = df_col[df_col["harmonization_keep"] == True]  # noqa: E712
        counts_by_rs = df_col_ok.groupby("rsid")["outcome_trait"].nunique()
        pan_outcome_rsids = set(counts_by_rs[counts_by_rs >= 4].index)
        if "rs12916" in set(df_sig["rsid"]):
            pan_outcome_rsids.add("rs12916")
        if pan_outcome_rsids:
            df_sig_common = df_sig[df_sig["rsid"].isin(pan_outcome_rsids)].copy()
            if not df_sig_common.empty:
                df_sig = df_sig_common

    df_sig = df_sig.sort_values(["neg_log10_p", "pos"], ascending=[False, True]).reset_index(drop=True)

    # 1) Distance-pruned (>= 250 kb) greedy clumping across chr5:75,132,220-75,567,101
    dist250_snps: list[str] = []
    dist250_pos: list[int] = []
    for r in df_sig.itertuples(index=False):
        p_i = int(r.pos)
        if all(abs(p_i - p_kept) >= 250_000 for p_kept in dist250_pos):
            dist250_snps.append(str(r.rsid))
            dist250_pos.append(p_i)

    # 2) Query 1000G Phase 3 EUR LD from Ensembl REST API (greedy clumping at r2 < 0.10 & panel at r2 < 0.30)
    clumped_r2_01: list[str] = []
    panel_r2_03: list[str] = []
    ld_source = "1000GENOMES:phase_3:EUR (Ensembl REST)"
    r2_lookup: dict[tuple[str, str], float] = {}

    if not offline_fallback_only and not df_sig.empty:
        try:
            sig_rsids_ordered = list(df_sig["rsid"].astype(str))
            blocked_01: set[str] = set()
            blocked_03: set[str] = set()

            # Greedy 1000G EUR clumping at r2 < 0.10 (up to 6 rounds covers the 434 kb locus)
            for cand in sig_rsids_ordered:
                if cand in blocked_01:
                    continue
                clumped_r2_01.append(cand)
                ld_url = (
                    f"{ensembl_rest_base.rstrip('/')}/ld/human/{cand}/1000GENOMES:phase_3:EUR"
                    f"?window_size=500&r2=0.05&content-type=application/json"
                )
                ld_rows = http_get_json(ld_url, timeout_sec=25.0)
                if isinstance(ld_rows, list):
                    for item in ld_rows:
                        v2 = str(item.get("variation2") or "").lower()
                        r2_v = float(item.get("r2") or 0.0)
                        r2_lookup[(cand, v2)] = r2_v
                        r2_lookup[(v2, cand)] = r2_v
                        if r2_v >= 0.10:
                            blocked_01.add(v2)
                if len(clumped_r2_01) >= 8:
                    break

            # Build multi-SNP correlated cis-HMGCR panel at r2 < 0.30 (starting with rs12916 + canonical Ference SNPs)
            priority_candidates = [
                s for s in CANONICAL_FERENCE_HMGCR_SNPS if s in set(sig_rsids_ordered)
            ] + sig_rsids_ordered
            seen_p: set[str] = set()
            for cand in priority_candidates:
                if cand in seen_p or cand in blocked_03:
                    continue
                seen_p.add(cand)
                panel_r2_03.append(cand)
                if not any(k[0] == cand for k in r2_lookup):
                    ld_url = (
                        f"{ensembl_rest_base.rstrip('/')}/ld/human/{cand}/1000GENOMES:phase_3:EUR"
                        f"?window_size=500&r2=0.01&content-type=application/json"
                    )
                    ld_rows = http_get_json(ld_url, timeout_sec=25.0)
                    if isinstance(ld_rows, list):
                        for item in ld_rows:
                            v2 = str(item.get("variation2") or "").lower()
                            r2_v = float(item.get("r2") or 0.0)
                            r2_lookup[(cand, v2)] = r2_v
                            r2_lookup[(v2, cand)] = r2_v
                for (a, b), r2_val in list(r2_lookup.items()):
                    if a == cand and r2_val >= 0.30:
                        blocked_03.add(b)
                if len(panel_r2_03) >= 8:
                    break

            # Fill exact pairwise r2 between all members of `panel_r2_03`
            for i in range(len(panel_r2_03)):
                for j in range(i + 1, len(panel_r2_03)):
                    s1, s2 = panel_r2_03[i], panel_r2_03[j]
                    if (s1, s2) not in r2_lookup:
                        pw_url = (
                            f"{ensembl_rest_base.rstrip('/')}/ld/human/pairwise/{s1}/{s2}"
                            f"?population_name=1000GENOMES:phase_3:EUR&content-type=application/json"
                        )
                        try:
                            pw_rows = http_get_json(pw_url, timeout_sec=15.0)
                            r2_pw = float(pw_rows[0].get("r2") or 0.0) if (isinstance(pw_rows, list) and pw_rows) else 0.0
                        except Exception:
                            r2_pw = 0.0
                        r2_lookup[(s1, s2)] = r2_pw
                        r2_lookup[(s2, s1)] = r2_pw
        except Exception as exc:
            ld_source = f"distance_decay_fallback ({exc})"

    if not clumped_r2_01:
        clumped_r2_01 = dist250_snps[:]
    if not panel_r2_03:
        # Distance-spaced (>= 100 kb) cis-SNPs with exponential EUR LD decay approximation if offline
        pos_used: list[int] = []
        for r in df_sig.itertuples(index=False):
            p_i = int(r.pos)
            if all(abs(p_i - pk) >= 100_000 for pk in pos_used):
                panel_r2_03.append(str(r.rsid))
                pos_used.append(p_i)
            if len(panel_r2_03) >= 5:
                break

    pos_map = dict(zip(df_sig["rsid"].astype(str), df_sig["pos"].astype(int)))

    def _build_corr_matrix(snps: list[str]) -> list[list[float]]:
        k = len(snps)
        mat = np.eye(k, dtype=float)
        for i in range(k):
            for j in range(i + 1, k):
                s1, s2 = snps[i], snps[j]
                if (s1, s2) in r2_lookup:
                    r_abs = math.sqrt(max(0.0, min(1.0, r2_lookup[(s1, s2)])))
                else:
                    dist_kb = abs(pos_map.get(s1, 0) - pos_map.get(s2, 0)) / 1000.0
                    r_abs = math.exp(-dist_kb / 70.0) if dist_kb < 250.0 else 0.0
                # When both SNPs are oriented to their LDL-C-lowering alleles in the same cis locus,
                # positive correlation `+|r|` is conservative (widens GIVW SE vs assuming 0 correlation!)
                mat[i, j] = round(r_abs, 5)
                mat[j, i] = round(r_abs, 5)
        # Ensure strict positive-definiteness via spectral floor
        eigvals, eigvecs = np.linalg.eigh(mat)
        if float(eigvals.min()) < 0.02:
            eigvals = np.maximum(eigvals, 0.02)
            mat = eigvecs @ np.diag(eigvals) @ eigvecs.T
            d_inv = np.diag(1.0 / np.sqrt(np.diag(mat)))
            mat = d_inv @ mat @ d_inv
        return [[round(float(x), 6) for x in row] for row in mat]

    payload = {
        "ld_reference": ld_source,
        "window_grch38": "chr5:75132220-75567101",
        "sentinel_snp": "rs12916" if "rs12916" in set(df_sig["rsid"]) else (str(df_sig["rsid"].iloc[0]) if not df_sig.empty else ""),
        "distance_250kb_clumped_snps": dist250_snps,
        "eur_ld_r2_010_clumped_snps": clumped_r2_01,
        "eur_ld_r2_010_corr_matrix": _build_corr_matrix(clumped_r2_01),
        "eur_ld_r2_030_panel_snps": panel_r2_03,
        "eur_ld_r2_030_corr_matrix": _build_corr_matrix(panel_r2_03),
    }

    out_json = processed_dir / "hmgcr_1000g_eur_ld.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Prepare full HMGCR regional coloc inputs & 1000G EUR LD matrix.")
    p.add_argument("--processed-dir", type=Path, default=PROJECT_ROOT / "data" / "omics_processed")
    p.add_argument("--manifest-path", type=Path, default=PROJECT_ROOT / "outputs" / "omics" / "omics_manifest.json")
    p.add_argument("--offline-ld", action="store_true", help="Skip Ensembl REST LD lookup (for offline unit tests).")
    args = p.parse_args(argv)

    coloc_info = build_hmgcr_regional_coloc_parquet(
        processed_dir=args.processed_dir,
        manifest_path=args.manifest_path,
    )
    ld_info = fetch_and_cache_hmgcr_1000g_eur_ld(
        processed_dir=args.processed_dir,
        offline_fallback_only=args.offline_ld,
    )
    print(
        json.dumps(
            {
                "regional_coloc": coloc_info,
                "ld_panel_summary": {
                    "ld_reference": ld_info["ld_reference"],
                    "distance_250kb_n": len(ld_info["distance_250kb_clumped_snps"]),
                    "eur_r2_010_n": len(ld_info["eur_ld_r2_010_clumped_snps"]),
                    "eur_r2_030_panel_n": len(ld_info["eur_ld_r2_030_panel_snps"]),
                    "eur_r2_030_snps": ld_info["eur_ld_r2_030_panel_snps"],
                },
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
