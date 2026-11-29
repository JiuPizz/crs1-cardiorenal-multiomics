"""End-to-end verification tests for Nature Communications `NC_Submission_Package/` deliverables."""

from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import time
import zipfile

import openpyxl
import pytest

PROJECT_ROOT = Path(__file__).resolve().parents[1]
NC_ROOT = PROJECT_ROOT / "NC_Submission_Package"

pytestmark = pytest.mark.skipif(
    not NC_ROOT.exists(),
    reason="NC_Submission_Package/ is absent in standalone credential-free mock clone.",
)

EXPECTED_SHEETS = [
    "00_Index_and_Guide",
    "Fig1_CONSORT_and_Funnel",
    "Fig2A_Trajectories",
    "Fig2B_CVP_RPP",
    "Fig2C_Landmark72h_CIF",
    "Fig3A_LovePlot_SMD",
    "Fig3B_TTE_Primary_CIF",
    "Fig3C_NCO_ActiveComp",
    "Fig4A_HMGCR_MR",
    "Fig4B_HMGCR_Coloc",
    "Fig5A_Proteome_MR",
    "Fig5B_CrossPlatform",
    "Fig5C_Stage3_Coloc",
    "Fig6A_GTEx_Origin",
    "Fig6B_Heart_scRNA",
    "Fig6C_Kidney_scRNA",
    "Fig6D_CrossOrgan_LR",
    "Fig7A_Landmark_DCA",
    "Fig7B_Early_Class3_ROC",
    "Fig7C_CA_Bridge",
    "FigS1_FullPeriod_CIF",
    "FigS2_CATE_Quantiles",
]


def test_nc_source_data_xlsx_sheets_and_dua_certificate() -> None:
    src_xlsx = NC_ROOT / "Source_Data.xlsx"
    cert_json = NC_ROOT / "Source_Data_DUA_Audit.json"
    assert src_xlsx.is_file() and src_xlsx.stat().st_size > 200_000
    assert cert_json.is_file()

    cert = json.loads(cert_json.read_text(encoding="utf-8"))
    assert cert["overall_status"] == "PASS", f"DUA violations: {cert['violations']}"
    assert cert["violations_count"] == 0
    assert cert["code_repository_release_audit"]["zero_env_or_real_data_paths_leaked"] is True

    wb = openpyxl.load_workbook(src_xlsx, read_only=True, data_only=True)
    assert wb.sheetnames == EXPECTED_SHEETS
    for s_name in EXPECTED_SHEETS:
        ws = wb[s_name]
        rows = list(ws.iter_rows(max_row=6, values_only=True))
        assert len(rows) >= 4, f"Worksheet {s_name} appears empty"
    wb.close()


def test_clean_code_repository_release_hygiene_and_under_2min_mock_repro(tmp_path: Path) -> None:
    rel_dir = NC_ROOT / "Code_Repository_Release"
    zip_file = NC_ROOT / "Code_Repository_Release.zip"
    assert rel_dir.is_dir()
    assert zip_file.is_file() and zip_file.stat().st_size > 30_000

    # Strictly zero .env, real data, caches, or bytecode
    assert not (rel_dir / ".env").exists()
    assert not (rel_dir / "data" / "processed").exists()
    assert not (rel_dir / "data" / "omics_raw").exists()
    assert (rel_dir / "README.md").is_file()
    assert (rel_dir / "environment_lock_nc.yml").is_file()
    assert (rel_dir / "run_mock_reproduction.py").is_file()

    readme_txt = (rel_dir / "README.md").read_text(encoding="utf-8")
    assert "3.12.16" in readme_txt and "4.5.3" in readme_txt
    assert "run_mock_reproduction.py" in readme_txt

    home_bytes = Path.home().as_posix().encode("utf-8")
    for p in rel_dir.rglob("*"):
        if p.is_file():
            assert p.suffix.lower() not in {".pyc", ".pyo", ".parquet", ".h5ad", ".duckdb"}
            raw = p.read_bytes()
            assert home_bytes not in raw, f"Leaked local home path in {p}"

    # Unpack `Code_Repository_Release.zip` like a peer reviewer and run `--mode mock` demo (<120s)
    unpack_root = tmp_path / "reviewer_unpacked"
    with zipfile.ZipFile(zip_file, "r") as zf:
        zf.extractall(unpack_root)
    unpacked_repo = unpack_root / "Code_Repository_Release"
    demo_out = tmp_path / "nc_reviewer_demo_run"
    r_bin_dir = PROJECT_ROOT / ".r-env" / "bin"
    demo_env = dict(os.environ)
    if r_bin_dir.is_dir():
        demo_env["PATH"] = f"{r_bin_dir}:{demo_env.get('PATH', '')}"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [sys.executable, str(unpacked_repo / "run_mock_reproduction.py"), "--work-dir", str(demo_out)],
        cwd=str(unpacked_repo),
        env=demo_env,
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.perf_counter() - t0
    assert proc.returncode == 0, f"Reviewer mock reproduction failed:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    assert elapsed < 120.0, f"Expected <120s reviewer mock demo, took {elapsed:.1f}s"

    rep = json.loads((demo_out / "mock_reproduction_report.json").read_text(encoding="utf-8"))
    assert rep["status"] == "SUCCESS"
    assert rep["within_2_minute_target"] is True
    assert (demo_out / "outputs" / "omics" / "final_multiomics_synthesis.json").is_file()
