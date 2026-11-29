"""Offline loopback unit tests for `src/python/omics/fetch_omics_lightweight.py`."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
import re
from urllib.parse import unquote

import anndata
import httpx
import numpy as np
import openpyxl
import pandas as pd
import pytest
import scipy.sparse as sp

from src.python.omics.fetch_omics_lightweight import (
    FetchConfig,
    assert_valid_hmgcr_grch38_slice,
    download_file_resumable,
    ebi_gwas_study_dir_url,
    main as omics_cli_main,
    run_probe_all,
    run_stage1,
    run_stage2,
    run_stage3_coloc_extraction,
    run_stage4,
    set_test_http_transport,
)


def _make_directory_transport(srv_root: Path) -> httpx.MockTransport:
    """In-memory `httpx.MockTransport` serving `srv_root` with HEAD, GET, dir listings, and HTTP 206 Range."""

    def _handler(request: httpx.Request) -> httpx.Response:
        rel = unquote(request.url.path).lstrip("/")
        target = (srv_root / rel).resolve()
        if not str(target).startswith(str(srv_root.resolve())) or not target.exists():
            return httpx.Response(404, text="Not Found", request=request)

        if target.is_dir():
            entries = sorted(target.iterdir(), key=lambda p: p.name)
            links = "".join(
                f'<li><a href="{p.name}{"/" if p.is_dir() else ""}">{p.name}{"/" if p.is_dir() else ""}</a></li>'
                for p in entries
            )
            html = f"<html><body><ul>{links}</ul></body></html>".encode("utf-8")
            return httpx.Response(
                200,
                headers={"Content-Type": "text/html; charset=utf-8", "Content-Length": str(len(html))},
                content=b"" if request.method == "HEAD" else html,
                request=request,
            )

        data = target.read_bytes()
        total = len(data)
        ctype = "application/json" if target.suffix == ".json" or "collections" in str(target) else "application/octet-stream"
        if target.suffix == ".html":
            ctype = "text/html; charset=utf-8"

        if request.method == "HEAD":
            return httpx.Response(
                200,
                headers={
                    "Content-Type": ctype,
                    "Accept-Ranges": "bytes",
                    "Content-Length": str(total),
                },
                content=b"",
                request=request,
            )

        range_hdr = request.headers.get("Range") or request.headers.get("range")
        if range_hdr:
            m = re.match(r"bytes=(\d+)-(\d*)", range_hdr)
            if m:
                start = int(m.group(1))
                end = int(m.group(2)) if m.group(2) else (total - 1)
                end = min(end, total - 1)
                if start >= total:
                    return httpx.Response(416, text="Range Not Satisfiable", request=request)
                sliced = data[start : end + 1]
                return httpx.Response(
                    206,
                    headers={
                        "Content-Type": ctype,
                        "Accept-Ranges": "bytes",
                        "Content-Range": f"bytes {start}-{end}/{total}",
                        "Content-Length": str(len(sliced)),
                    },
                    content=sliced,
                    request=request,
                )

        return httpx.Response(
            200,
            headers={
                "Content-Type": ctype,
                "Accept-Ranges": "bytes",
                "Content-Length": str(total),
            },
            content=data,
            request=request,
        )

    return httpx.MockTransport(_handler)


def _write_gz_tsv(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as gzf:
        gzf.write(text)


def _build_mock_xlsx(path: Path, study: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.Workbook()
    ws_meta = wb.active
    ws_meta.title = "Protein_Annotation"
    ws_meta.append(["Note: Mock protein TSS table"])
    ws_meta.append(["OlinkID", "HGNC symbol", "UniProt", "chr", "TSS"])
    ws_meta.append(["OID001", "PCSK9", "Q8NBP7", "1", 55039476])
    ws_meta.append(["OID002", "IL6R", "P08887", "1", 154405193])
    ws_meta.append(["OID003", "C4A", "P0C0L4", "6", 31982057])  # MHC -> must be excluded!
    ws_meta.append(["OID004", "UMOD", "P07911", "16", 20353000])

    ws_pqtl = wb.create_sheet("Sentinel_pQTLs")
    ws_pqtl.append([f"Supplementary Table: {study} sentinel pQTLs"])
    ws_pqtl.append(
        ["OlinkID", "HGNC symbol", "rsid", "CHROM", "GENPOS", "A0", "A1", "A1FREQ", "BETA", "SE", "LOG10P", "cis_trans"]
    )
    # 1) Valid strong cis-pQTL (PCSK9, |pos - TSS| = 5,000 bp, LOG10P=180, F=400 > 30)
    ws_pqtl.append(["OID001", "PCSK9", "rs11591147", "1", 55044476, "G", "T", 0.02, -0.80, 0.04, 180.0, "cis"])
    # 2) Valid strong cis-pQTL (UMOD, |pos - TSS| = 12,000 bp, LOG10P=45, F=144 > 30)
    ws_pqtl.append(["OID004", "UMOD", "rs4293393", "16", 20365000, "T", "C", 0.18, -0.36, 0.03, 45.2, "cis"])
    # 3) Excluded: MHC region chr6:26-34 Mb
    ws_pqtl.append(["OID003", "C4A", "rs999999", "6", 31990000, "A", "G", 0.25, 0.50, 0.05, 30.0, "cis"])
    # 4) Excluded: trans-pQTL (> 1 Mb away)
    ws_pqtl.append(["OID002", "IL6R", "rs2228145_trans", "12", 111000000, "A", "C", 0.35, 0.25, 0.02, 25.0, "trans"])
    # 5) Excluded: weak instrument F = (0.10 / 0.04)^2 = 6.25 <= 30
    ws_pqtl.append(["OID002", "IL6R", "rs_weak", "1", 154410000, "A", "C", 0.30, 0.10, 0.04, 8.5, "cis"])
    # 6) Excluded: non-significant P >= 5e-8 (LOG10P = 5.0 <= 7.301)
    ws_pqtl.append(["OID002", "IL6R", "rs_nonsig", "1", 154412000, "G", "A", 0.20, 0.40, 0.05, 5.0, "cis"])
    wb.save(path)


def _build_mock_h5ad(path: Path, diseases: list[str], cell_types: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    n_cells = len(diseases)
    x_mat = sp.csr_matrix(np.ones((n_cells, 5), dtype=np.float32))
    obs = pd.DataFrame(
        {"disease": pd.Categorical(diseases), "cell_type": pd.Categorical(cell_types)},
        index=[f"cell_{i}" for i in range(n_cells)],
    )
    var = pd.DataFrame(index=["PCSK9", "HMGCR", "UMOD", "IL6R", "NPPB"])
    adata = anndata.AnnData(X=x_mat, obs=obs, var=var)
    adata.write_h5ad(path)


@pytest.fixture(scope="module")
def loopback_omics_server(tmp_path_factory: pytest.TempPathFactory):
    srv_root = tmp_path_factory.mktemp("mock_omics_http")

    # 1) Stage 1 Nature HTML + supplementary .xlsx
    _build_mock_xlsx(srv_root / "esm" / "41586_2023_6592_MOESM3_ESM.xlsx", "Sun2023")
    _build_mock_xlsx(srv_root / "esm" / "41588_2021_978_MOESM2_ESM.xlsx", "Ferkingstad2021")
    (srv_root / "sun2023.html").write_text(
        '<html><body><a href="/esm/41586_2023_6592_MOESM3_ESM.xlsx">'
        "Supplementary Tables 1-20</a><p>Sentinel cis-pQTL associations</p></body></html>",
        encoding="utf-8",
    )
    (srv_root / "ferk2021.html").write_text(
        '<html><body><a href="/esm/41588_2021_978_MOESM2_ESM.xlsx">'
        "Supplementary Table 2</a><p>Summary of cis and trans pQTLs</p></body></html>",
        encoding="utf-8",
    )

    # 2) Stage 2 EBI GWAS directories (including harmonised/ GRCh38 for LDL-C with >=500 HMGCR chr5 variants)
    gwas_base = srv_root / "gwas"
    ldlc_harm = gwas_base / "GCST90239001-GCST90240000" / "GCST90239658" / "harmonised"
    hmgcr_bg_lines = [
        f"rs9000{i:03d}\t5\t{75132300 + i * 500}\tA\tG\t0.25\t-0.015\t0.004\t1.8e-4"
        for i in range(505)
    ]
    _write_gz_tsv(
        ldlc_harm / "GCST90239658.h.tsv.gz",
        "hm_rsid\thm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_eaf\thm_beta\tstandard_error\tp_value\n"
        "rs12916\t5\t75360714\tC\tT\t0.39\t-0.073\t0.002\t1.2e-290\n"
        "rs17238484\t5\t75352776\tG\tT\t0.75\t-0.058\t0.002\t4.5e-180\n"
        "rs11591147\t1\t55044476\tT\tG\t0.02\t-0.450\t0.015\t1.0e-190\n"
        "rs4293393\t16\t20365000\tC\tT\t0.18\t-0.005\t0.003\t0.095\n"
        "rs_outside_window\t5\t10000000\tA\tG\t0.25\t0.012\t0.003\t6.0e-5\n"
        + "\n".join(hmgcr_bg_lines)
        + "\n",
    )
    (ldlc_harm / "GCST90239658.h.tsv.gz-meta.yaml").write_text("genome_assembly: GRCh38\n", encoding="utf-8")

    other_gwas = [
        ("GCST90132001-GCST90133000", "GCST90132314", True),
        ("GCST009001-GCST010000", "GCST009541", False),
        ("GCST90018001-GCST90019000", "GCST90018790", True),
        ("GCST008001-GCST009000", "GCST008059", False),
    ]
    for bucket, gcst, has_harm in other_gwas:
        if has_harm:
            d = gwas_base / bucket / gcst / "harmonised"
            _write_gz_tsv(
                d / f"{gcst}.h.tsv.gz",
                "hm_rsid\thm_chrom\thm_pos\thm_effect_allele\thm_other_allele\thm_eaf\thm_beta\tstandard_error\tp_value\n"
                "rs12916\t5\t75360714\tC\tT\t0.39\t-0.045\t0.008\t1.8e-8\n"
                "rs11591147\t1\t55044476\tT\tG\t0.02\t-0.280\t0.040\t2.5e-12\n"
                "rs4293393\t16\t20365000\tT\tC\t0.82\t0.110\t0.020\t3.8e-8\n",
            )
        elif gcst == "GCST008059":
            # Simulate CKDGen GRCh37 primary file with LOWERCASE Allele1/Allele2 and flipped orientation
            d = gwas_base / bucket / gcst
            _write_gz_tsv(
                d / "20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz",
                "Chr\tPos_b37\tRSID\tAllele1\tAllele2\tFreq1\tEffect\tStdErr\tP-value\tn_total_sum\n"
                "5\t74656539\trs12916\tt\tc\t0.61\t-0.004\t0.001\t6.3e-5\t765348\n"
                "16\t20376321\trs4293393\tt\tc\t0.82\t-0.025\t0.002\t1.0e-35\t765348\n"
                "1\t55505647\trs11591147\tt\tg\t0.02\t0.003\t0.005\t0.54\t765348\n",
            )
        else:
            d = gwas_base / bucket / gcst
            _write_gz_tsv(
                d / f"{gcst}_buildGRCh37.tsv.gz",
                "SNP\tCHR\tBP\tA1\tA2\tEAF\tOR\tSE\tP\tN\n"
                "rs12916\t5\t74656539\tC\tT\t0.39\t0.94\t0.010\t2.1e-9\t977323\n"
                "rs11591147\t1\t55505647\tT\tG\t0.02\t0.88\t0.030\t4.0e-5\t977323\n"
                "rs4293393\t16\t20376321\tC\tT\t0.18\t0.96\t0.015\t0.008\t977323\n",
            )

    # 3) Stage 3 single-protein file for UMOD (chr16 TSS 20,353,000 +/- 500 kb)
    _write_gz_tsv(
        srv_root / "stage3" / "10001_2_UMOD_Uromodulin.txt.gz",
        "rsids\tChrom\tPos\teffectAllele\totherAllele\tImpMAF\tBeta\tSE\tPval\tN\n"
        "rs4293393\tchr16\t20365000\tC\tT\t0.18\t-0.36\t0.03\t6.3e-46\t35559\n"
        "rs13333226\tchr16\t20354100\tG\tA\t0.19\t-0.35\t0.03\t1.2e-44\t35559\n"
        "rs_far_away\tchr16\t50000000\tA\tG\t0.40\t0.01\t0.02\t0.61\t35559\n",
    )

    # 4) Stage 4 `.h5ad` assets (monolithic + split subsets for Heart; AKI + normal for Kidney)
    h_mono = srv_root / "scrna" / "heart_all_cells_merged.h5ad"
    h_cm = srv_root / "scrna" / "heart_cardiomyocytes.h5ad"
    h_mye = srv_root / "scrna" / "heart_myeloid.h5ad"
    k_aki = srv_root / "scrna" / "kidney_kpmp_sc_snrna.h5ad"
    k_spatial = srv_root / "scrna" / "kidney_visium_spatial.h5ad"

    _build_mock_h5ad(h_mono, ["dilated cardiomyopathy"] * 12 + ["normal"] * 12, ["cell"] * 24)
    _build_mock_h5ad(
        h_cm,
        ["dilated cardiomyopathy"] * 8 + ["normal"] * 6,
        ["ventricular cardiac muscle cell"] * 14,
    )
    _build_mock_h5ad(
        h_mye,
        ["dilated cardiomyopathy"] * 5 + ["normal"] * 5,
        ["macrophage"] * 6 + ["monocyte"] * 4,
    )
    _build_mock_h5ad(
        k_aki,
        ["acute kidney failure"] * 10 + ["normal"] * 10,
        ["kidney proximal convoluted tubule epithelial cell"] * 12 + ["endothelial cell"] * 8,
    )
    _build_mock_h5ad(k_spatial, ["acute kidney failure"] * 4, ["spot"] * 4)

    base_url = "http://mock.omics.local"

    # Write CELLxGENE Curation v1 collection JSONs & Stage 3 index
    cxg_dir = srv_root / "curation" / "v1" / "collections"
    cxg_dir.mkdir(parents=True, exist_ok=True)
    (cxg_dir / "e75342a8-0f3b-4ec5-8ee1-245a23e0f7cb").write_text(
        json.dumps(
            {
                "collection_id": "e75342a8-0f3b-4ec5-8ee1-245a23e0f7cb",
                "datasets": [
                    {
                        "dataset_id": "ds-heart-all",
                        "title": "All cells merged global heart atlas",
                        "cell_count": 881081,
                        "disease": [{"label": "dilated cardiomyopathy"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/heart_all_cells_merged.h5ad", "filesize": h_mono.stat().st_size}],
                    },
                    {
                        "dataset_id": "ds-heart-cm",
                        "title": "Cardiomyocytes subset",
                        "cell_count": 14,
                        "disease": [{"label": "dilated cardiomyopathy"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/heart_cardiomyocytes.h5ad", "filesize": h_cm.stat().st_size}],
                    },
                    {
                        "dataset_id": "ds-heart-myeloid",
                        "title": "Myeloid immune cells",
                        "cell_count": 10,
                        "disease": [{"label": "dilated cardiomyopathy"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/heart_myeloid.h5ad", "filesize": h_mye.stat().st_size}],
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    (cxg_dir / "bcb61471-2a44-4d00-a0af-ff085512674c").write_text(
        json.dumps(
            {
                "collection_id": "bcb61471-2a44-4d00-a0af-ff085512674c",
                "datasets": [
                    {
                        "dataset_id": "ds-kpmp-scrna",
                        "title": "KPMP Integrated sc/snRNA Kidney Atlas",
                        "cell_count": 20,
                        "disease": [{"label": "acute kidney failure"}, {"label": "normal"}],
                        "assay": [{"label": "10x 3' v3"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/kidney_kpmp_sc_snrna.h5ad", "filesize": k_aki.stat().st_size}],
                    },
                    {
                        "dataset_id": "ds-kpmp-spatial",
                        "title": "KPMP Visium Spatial Kidney",
                        "cell_count": 4,
                        "disease": [{"label": "acute kidney failure"}],
                        "assay": [{"label": "Visium Spatial Gene Expression"}],
                        "assets": [{"filetype": "H5AD", "url": f"{base_url}/scrna/kidney_visium_spatial.h5ad", "filesize": k_spatial.stat().st_size}],
                    },
                ],
            }
        ),
        encoding="utf-8",
    )
    (srv_root / "decode_index.html").write_text(
        f'<html><body><a href="{base_url}/stage3/10001_2_UMOD_Uromodulin.txt.gz">'
        "10001_2_UMOD_Uromodulin.txt.gz</a></body></html>",
        encoding="utf-8",
    )

    # Corrupted gzip fixture to verify header integrity rejection
    (srv_root / "corrupt.tsv.gz").write_text("<!DOCTYPE html><html>Error 502</html>", encoding="utf-8")

    set_test_http_transport(_make_directory_transport(srv_root))
    try:
        yield base_url
    finally:
        set_test_http_transport(None)


def _make_test_cfg(tmp_path: Path, base_url: str) -> FetchConfig:
    return FetchConfig(
        project_root=tmp_path,
        raw_dir=tmp_path / "data" / "omics_raw",
        processed_dir=tmp_path / "data" / "omics_processed",
        outputs_dir=tmp_path / "outputs" / "omics",
        max_total_gb=7.0,
        preferred_engine="httpx",
        sun2023_article_url=f"{base_url}/sun2023.html",
        ferkingstad2021_article_url=f"{base_url}/ferk2021.html",
        ebi_gwas_ftp_base=f"{base_url}/gwas",
        ebi_gwas_api_base=f"{base_url}/gwas_api",
        decode_summary_url=f"{base_url}/decode_index.html",
        cellxgene_api_base=f"{base_url}/curation/v1",
    )


def test_ebi_bucket_formula_and_gitignore_guard() -> None:
    assert ebi_gwas_study_dir_url("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics", "GCST90239658") == (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90239001-GCST90240000/GCST90239658/"
    )
    assert ebi_gwas_study_dir_url("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics", "GCST009541") == (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST009001-GCST010000/GCST009541/"
    )
    assert ebi_gwas_study_dir_url("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics", "GCST008059") == (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/"
    )

    gitignore = (Path(__file__).resolve().parents[1] / ".gitignore").read_text(encoding="utf-8")
    assert "data/omics_raw/" in gitignore
    assert "data/omics_processed/" in gitignore
    assert "*.h5ad" in gitignore


def test_probe_only_and_budget_guard(tmp_path: Path, loopback_omics_server: str) -> None:
    cfg = _make_test_cfg(tmp_path, loopback_omics_server)
    cfg_json = tmp_path / "cfg.json"
    cfg_json.write_text(
        json.dumps({k: str(v) if isinstance(v, Path) else v for k, v in cfg.__dict__.items()}),
        encoding="utf-8",
    )

    rc = omics_cli_main(["--probe-only", "--config-json", str(cfg_json), "--engine", "httpx"])
    assert rc == 0

    probe_file = cfg.outputs_dir / "download_probe_report.json"
    assert probe_file.exists()
    rep = json.loads(probe_file.read_text(encoding="utf-8"))
    assert rep["all_targets_ok"] is True
    assert rep["within_budget"] is True
    assert set(rep["stage_summaries"].keys()) == {"stage_1", "stage_2", "stage_3", "stage_4"}

    # Verify Stage 4 excluded monolithic 881k-cell Heart file and Visium Spatial Kidney file
    s4_ids = [t["item_id"] for t in rep["targets"] if t["stage"] == 4]
    assert len(s4_ids) == 3  # 2 split Heart subsets + 1 KPMP sc/snRNA Kidney
    assert not any("all_cells_merged" in x for x in s4_ids)
    assert not any("spatial" in x for x in s4_ids)

    # Verify strict budget guard fails when max_total_gb is tiny
    cfg_tiny = _make_test_cfg(tmp_path / "tiny", loopback_omics_server)
    cfg_tiny.max_total_gb = 0.0000001
    rep_tiny = run_probe_all(cfg_tiny)
    assert rep_tiny["within_budget"] is False


def test_resumable_download_and_corrupt_gzip_rejection(tmp_path: Path, loopback_omics_server: str) -> None:
    url = f"{loopback_omics_server}/gwas/GCST90239001-GCST90240000/GCST90239658/harmonised/GCST90239658.h.tsv.gz"
    dest = tmp_path / "partial_test.tsv.gz"
    part = dest.with_suffix(".gz.part")

    # Download full copy once, slice first 40 bytes into `.part`, then resume via HTTP 206 Range
    full_copy = tmp_path / "full_ref.tsv.gz"
    info_ref = download_file_resumable(url, full_copy, engine="httpx")
    raw_bytes = full_copy.read_bytes()
    assert len(raw_bytes) > 60
    part.write_bytes(raw_bytes[:40])

    info_resumed = download_file_resumable(
        url, dest, engine="httpx", expected_bytes=info_ref["size_bytes"], magic_type="gzip"
    )
    assert dest.read_bytes() == raw_bytes
    assert info_resumed["size_bytes"] == info_ref["size_bytes"]

    # Corrupt HTML masquerading as `.gz` must be rejected by magic header check
    bad_dest = tmp_path / "bad.tsv.gz"
    with pytest.raises(ValueError, match="Invalid gzip magic header"):
        download_file_resumable(f"{loopback_omics_server}/corrupt.tsv.gz", bad_dest, engine="httpx", magic_type="gzip")


def test_all_four_stages_end_to_end(tmp_path: Path, loopback_omics_server: str) -> None:
    cfg = _make_test_cfg(tmp_path, loopback_omics_server)

    # Stage 1: Cis-pQTL QC (keeps PCSK9 + UMOD across 2 studies = 4 rows; drops MHC, trans, weak F, non-sig P)
    s1 = run_stage1(cfg)
    pqtl_df = pd.read_parquet(cfg.processed_dir / "cis_pqtl_instruments.parquet")
    assert len(pqtl_df) == 4
    assert set(pqtl_df["gene_symbol"]) == {"PCSK9", "UMOD"}
    assert "C4A" not in set(pqtl_df["gene_symbol"])  # MHC chr6:26-34 Mb excluded
    assert (pqtl_df["f_stat"] > 30.0).all()
    assert (pqtl_df["cis_distance_bp"] <= 1_000_000).all()
    assert s1["qc_summary"]["excluded_mhc_chr6_26_34mb"] == 2

    # Stage 2: 5 GWAS files + immediate HMGCR chr5 +/- 200 kb slice + log(OR) handling
    s2 = run_stage2(cfg)
    assert set(s2.keys()) == {"ldlc", "cad", "hf", "aki", "egfr"}
    assert s2["ldlc"]["genome_build"] == "GRCh38"
    assert s2["hf"]["genome_build"] == "GRCh37"
    assert s2["hf"]["effect_transform"] == "log_odds_ratio"
    assert s2["hf"]["sample_size_n"] == 977323

    hmgcr_df = pd.read_parquet(cfg.processed_dir / "ldlc_hmgcr_cis_200kb.parquet")
    assert len(hmgcr_df) == 507  # >= 500 assertion passed before raw .gz prune!
    assert {"rs17238484", "rs12916"}.issubset(set(hmgcr_df["rsid"]))
    assert (hmgcr_df["chr"] == "5").all()
    assert hmgcr_df["pos"].between(75_132_220, 75_567_101).all()
    # Verify LDL-C raw .gz was pruned after passing assertions, while other 4 .gz files are retained
    assert s2["ldlc"]["raw_gz_pruned_after_slice"] is True
    assert not Path(s2["ldlc"]["local_gz_path"]).exists()
    assert Path(s2["egfr"]["local_gz_path"]).exists()

    # Verify GRCh37 guard blocks HMGCR assertion if wrong build or < 500 rows
    with pytest.raises(AssertionError, match="GRCh38"):
        assert_valid_hmgcr_grch38_slice(hmgcr_df, genome_build="GRCh37", min_rows=500)
    with pytest.raises(AssertionError, match="minimum"):
        assert_valid_hmgcr_grch38_slice(hmgcr_df.head(10), genome_build="GRCh38", min_rows=500)

    # Verify `mr_harmonized_lookup.parquet` & `stage1_2_qc_report.json` (uppercase alleles + flipped rsid alignment)
    lookup_df = pd.read_parquet(cfg.processed_dir / "mr_harmonized_lookup.parquet")
    assert set(lookup_df["outcome_trait"]) == {"ldlc", "cad", "hf", "aki", "egfr"}
    assert lookup_df["ea_out_raw"].str.isupper().all()
    assert lookup_df["nea_out_raw"].str.isupper().all()
    # In UMOD exposure: rs4293393 has ea_exp='C', nea_exp='T'; in eGFR GRCh37: Allele1='t', Allele2='c', Effect=-0.025
    # Aligned to 'C' must flip beta_out_aligned to +0.025 and eaf_out_aligned to 0.18!
    umod_egfr = lookup_df[
        (lookup_df["gene_symbol"] == "UMOD") & (lookup_df["outcome_trait"] == "egfr")
    ].iloc[0]
    assert umod_egfr["allele_action"] == "aligned_flipped"
    assert pytest.approx(umod_egfr["beta_out_aligned"], rel=1e-5) == 0.025
    assert pytest.approx(umod_egfr["eaf_out_aligned"], rel=1e-5) == 0.18

    qc_rep = json.loads((cfg.outputs_dir / "stage1_2_qc_report.json").read_text(encoding="utf-8"))
    assert qc_rep["hmgcr_grch38_validation"]["contains_rs12916"] is True
    assert qc_rep["stage2_outcome_rsid_match_summary"]["egfr"]["ukb_ppp_rsid_match_rate_pct"] == 100.0
    assert qc_rep["stage2_outcome_rsid_match_summary"]["ldlc"]["ukb_ppp_rsid_match_rate_pct"] == 100.0

    # Stage 3: On-demand colocalization regional slice (+/- 500 kb around UMOD TSS)
    s3 = run_stage3_coloc_extraction(["UMOD"], cfg, window_kb=500)
    assert len(s3) == 1
    umod_coloc = pd.read_parquet(s3[0]["coloc_slice"]["output_parquet"])
    assert len(umod_coloc) == 2
    assert set(umod_coloc["rsid"]) == {"rs13333226", "rs4293393"}
    assert "varbeta" in umod_coloc.columns

    # Stage 4: CELLxGENE `.h5ad` backed='r' verification & inventory
    s4 = run_stage4(cfg)
    assert s4["dataset_count"] == 3
    inv_json = json.loads((cfg.outputs_dir / "scrna_inventory.json").read_text(encoding="utf-8"))
    roles = {d["organ_role"] for d in inv_json["datasets"]}
    assert roles == {"heart_sender", "kidney_receiver"}
    kidney_ds = [d for d in inv_json["datasets"] if d["organ_role"] == "kidney_receiver"][0]
    assert kidney_ds["disease_counts"] == {"acute kidney failure": 10, "normal": 10}
    assert kidney_ds["backed_mode"] == "r"
