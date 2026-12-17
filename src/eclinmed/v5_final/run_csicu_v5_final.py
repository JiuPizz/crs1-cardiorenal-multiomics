#!/usr/bin/env python3
"""run_csicu_v5_final.py — Renji Hospital CSICU final precision audit (Script 3 of 3).

Strictly reuses `src/python/csicu/preprocess.py` and `src/python/csicu/privacy.py`:
  * Never accesses `/Users/z/Desktop/private_hospital_data/` in mock mode.
  * Passes ONLY surrogate-ID parquets to `v5_03_csicu_final.R` inside a 0700 temp dir destroyed in `finally`.
  * Runs automated privacy audit and writes `results/v5_final/v5_03_csicu_privacy_audit.json`
    (strictly asserting `overall_status == "PASS"`).

Usage:
  .venv/bin/python src/eclinmed/v5_final/run_csicu_v5_final.py --mode mock
  .venv/bin/python src/eclinmed/v5_final/run_csicu_v5_final.py --mode real --input <xlsx_path>
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from src.eclinmed.v4_final.v4_common import assert_no_forbidden_keys, find_rscript, make_logger  # noqa: E402
from src.python.csicu.mock_generator import write_mock_workbook  # noqa: E402
from src.python.csicu.preprocess import prepare  # noqa: E402
from src.python.csicu.privacy import (  # noqa: E402
    PROTECTED_PRIVATE_DIR,
    assert_input_allowed,
    audit_output_directory,
    install_dataframe_print_guard,
    normalise_xlsx_path,
)

log = make_logger("v5_03")
DEFAULT_MOCK_XLSX = REPO_ROOT / "data" / "mock" / "mock_CSICU_Dataset.xlsx"
R_HELPER = Path(__file__).resolve().parent / "v5_03_csicu_final.R"


def main(argv: list[str] | None = None) -> int:
    install_dataframe_print_guard()
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None, help="Path to Excel workbook (required for --mode real).")
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v5_final"))
    ap.add_argument("--n-boot", type=int, default=None, help="Bootstrap replicates (default: 40 mock, 1000 real)")
    ap.add_argument("--cores", type=int, default=None, help="Parallel cores (default: 2 mock, 6 real)")
    ap.add_argument("--tie-draws", type=int, default=200)
    ap.add_argument("--mask-small-cells", action="store_true", help="Enable <10 small-cell masking.")
    args = ap.parse_args(argv)

    n_boot = args.n_boot if args.n_boot is not None else (40 if args.mode == "mock" else 1000)
    cores = args.cores if args.cores is not None else (2 if args.mode == "mock" else 6)

    if args.mode == "mock":
        in_path = normalise_xlsx_path(args.input) if args.input else DEFAULT_MOCK_XLSX
        if not in_path.is_file():
            log(f"Generating synthetic mock workbook -> {in_path}")
            write_mock_workbook(in_path, n_patients=60)
    else:
        if not args.input:
            raise SystemExit("--input <xlsx_path> is required in --mode real")
        in_path = normalise_xlsx_path(args.input)

    assert_input_allowed(args.mode, in_path)

    lcmm_summary = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"
    v5_strict48_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v5_strict48_models.rds"
    for req_f, lbl in [
        (lcmm_summary, "MIMIC frozen LCMM summary JSON"),
        (v5_strict48_rds, "v5 frozen unified 48-h models RDS (run v5_02_unified_48h_boundary.R first)"),
    ]:
        if not req_f.is_file():
            raise FileNotFoundError(f"Required frozen artifact missing ({lbl}): {req_f}")

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"Preparing Renji CSICU workbook (mode={args.mode}, n_boot={n_boot}, cores={cores}, mask={args.mask_small_cells})...")

    prepared = prepare(in_path)
    coh_df = prepared.cohort.copy()
    lng_df = prepared.long.copy()

    tmp_dir = Path(tempfile.mkdtemp(prefix="v5_03_csicu_"))
    os.chmod(tmp_dir, stat.S_IRWXU)
    out_json = outdir / "v5_03_csicu_final.json"
    audit_json = outdir / "v5_03_csicu_privacy_audit.json"
    try:
        assert "patient_id" not in coh_df.columns, "Raw patient_id must not exist in prepared.cohort"
        assert "patient_id" not in lng_df.columns, "Raw patient_id must not exist in prepared.long"
        coh_df.to_parquet(tmp_dir / "cohort.parquet", index=False)
        lng_df.to_parquet(tmp_dir / "long.parquet", index=False)

        cmd = [
            find_rscript(),
            str(R_HELPER),
            "--in-dir", str(tmp_dir),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(lcmm_summary),
            "--strict48-rds", str(v5_strict48_rds),
            "--n-boot", str(n_boot),
            "--cores", str(cores),
            "--tie-draws", str(args.tie_draws),
            "--mask-small-cells", "true" if args.mask_small_cells else "false",
        ]
        log("Launching v5_03_csicu_final.R ...")
        rc = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False).returncode
        if rc != 0:
            raise RuntimeError(f"v5_03_csicu_final.R failed with exit code {rc}")
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    temp_removed = not tmp_dir.exists()
    assert_no_forbidden_keys(json.loads(out_json.read_text(encoding="utf-8")))

    audit_tmp = Path(tempfile.mkdtemp(prefix="v5_03_audit_"))
    os.chmod(audit_tmp, stat.S_IRWXU)
    try:
        shutil.copy2(out_json, audit_tmp / out_json.name)
        private_strings = {str(in_path.resolve()), str(in_path.resolve().parent)}
        if args.mode == "real":
            private_strings.add(str(PROTECTED_PRIVATE_DIR))
        audit = audit_output_directory(
            audit_tmp,
            prepared.patient_ids,
            prepared.sensitive_timestamps,
            private_strings,
            args.mask_small_cells,
            temp_removed,
        )
        report = {
            "report_version": "1.0.0",
            "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "execution_mode": args.mode,
            "r_layer_success": True,
            **audit,
        }
        audit_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    finally:
        shutil.rmtree(audit_tmp, ignore_errors=True)

    status = report.get("overall_status")
    log(f"Privacy audit status={status} -> {audit_json}")
    if status != "PASS":
        raise RuntimeError(f"PRIVACY AUDIT FAILED for {out_json}! Inspect {audit_json}")
    log(f"Completed v5_03 in {time.time() - t0:.1f} s -> {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
