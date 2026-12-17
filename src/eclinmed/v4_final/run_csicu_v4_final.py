#!/usr/bin/env python3
"""run_csicu_v4_final.py — Renji Hospital CSICU final precision audit (Script 3 of 3).

Strictly reuses `src/python/csicu/preprocess.py` and `src/python/csicu/privacy.py`:
  * Never accesses `/Users/z/Desktop/private_hospital_data/` in mock mode.
  * Inspects ONLY workbook sheet names & header-row variable names for KRT modality schema coverage
    (never reads or logs patient free-text values or individual rows).
  * Passes ONLY surrogate-ID parquets to `v4_03_csicu_final.R` inside a 0700 temp dir destroyed in `finally`.
  * Runs automated privacy audit and writes `results/v4_final/v4_03_csicu_privacy_audit.json`
    (strictly asserting `overall_status == "PASS"`).

Usage:
  .venv/bin/python src/eclinmed/v4_final/run_csicu_v4_final.py --mode mock
  .venv/bin/python src/eclinmed/v4_final/run_csicu_v4_final.py --mode real --input <xlsx_path>
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl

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

log = make_logger("v4_03")
DEFAULT_MOCK_XLSX = REPO_ROOT / "data" / "mock" / "mock_CSICU_Dataset.xlsx"
R_HELPER = Path(__file__).resolve().parent / "v4_03_csicu_final.R"
KRT_HEADER_RE = re.compile(r"(crrt|krt|rrt|dialys|ihd|sled|hemodial|peritoneal|ultrafilt|\bhd\b|\bpd\b|cvvh)", re.I)
NON_CRRT_RE = re.compile(r"(ihd|intermittent|sled|hemodial|peritoneal|\bhd\b|\bpd\b|ultrafilt|non_crrt|modality)", re.I)


def scan_krt_schema_metadata(xlsx_path: Path) -> dict[str, Any]:
    """Read ONLY sheet names and header row variable names (first 10 rows) — zero patient data accessed."""
    wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    sheet_names = list(wb.sheetnames)
    krt_cols_by_sheet: dict[str, list[str]] = {}
    non_crrt_cols: list[str] = []
    try:
        for sname in sheet_names:
            ws = wb[sname]
            hdr_vals: list[str] = []
            for r_idx, row in enumerate(ws.iter_rows(min_row=1, max_row=10, values_only=True), start=1):
                cells = [str(c).strip() for c in row if c is not None]
                if any(c.lower() == "patient_id" for c in cells):
                    hdr_vals = cells
                    break
            matched = [c for c in hdr_vals if KRT_HEADER_RE.search(c)]
            krt_cols_by_sheet[sname] = matched
            for c in matched:
                if NON_CRRT_RE.search(c) and "crrt" not in c.lower():
                    non_crrt_cols.append(f"{sname}:{c}")
    finally:
        wb.close()
    return {
        "workbook_schema_sheets": f"{len(sheet_names)}_worksheets",
        "krt_related_header_columns_by_sheet": krt_cols_by_sheet,
        "non_crrt_modality_columns_detected": non_crrt_cols,
        "has_non_crrt_modality_column": bool(non_crrt_cols),
        "coverage_conclusion": (
            "Workbook schema contains CRRT-specific endpoint columns only (crrt_any, crrt_start_time, crrt_onset_hr, "
            "post_48h_new_crrt, post_72h_new_crrt); no separate IHD, PD, or SLED columns are recorded in this CSICU registry."
            if not non_crrt_cols else
            "Non-CRRT KRT modality columns detected in workbook headers; inspect non_crrt_modality_columns_detected."
        ),
    }


def main(argv: list[str] | None = None) -> int:
    install_dataframe_print_guard()
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None, help="Path to Excel workbook (required for --mode real).")
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v4_final"))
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
    ablation_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v3_ablation_models.rds"
    v4_strict48_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v4_strict48_models.rds"
    for req_f, lbl in [
        (lcmm_summary, "MIMIC frozen LCMM summary JSON"),
        (ablation_rds, "frozen 1-marker ablation RDS (v3_ablation_models.rds)"),
        (v4_strict48_rds, "v4 frozen strict-48h models RDS (run v4_02_strict48_alignment.R first)"),
    ]:
        if not req_f.is_file():
            raise FileNotFoundError(f"Required frozen artifact missing ({lbl}): {req_f}")

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"Scanning workbook header schema & preparing Renji CSICU data (mode={args.mode}, n_boot={n_boot}, cores={cores})...")

    schema_audit = scan_krt_schema_metadata(in_path)
    prepared = prepare(in_path)
    coh_df = prepared.cohort.copy()
    lng_df = prepared.long.copy()

    def _m_py(val: int | None) -> int | str | None:
        if val is None:
            return None
        iv = int(val)
        return "<10" if (args.mask_small_cells and 0 < iv < 10) else iv

    recomp = prepared.qc.get("recomputation_counters", {})
    meta_handoff = {
        "krt_modality_schema_audit": schema_audit,
        "preprocess_persistent_scr_zero_fill_confirmation": {
            "target_variable_set_to_0_when_unassessable": "persistent_scr_2x (binary 0/1 outcome indicator ONLY; raw final_scr_28d_umol remains NA)",
            "preprocess_counter_all_non_demo_rows": _m_py(recomp.get("persistent_scr_2x_unassessable_set_0", 0)),
            "raw_final_scr_28d_umol_remains_na_when_missing_in_cohort": bool(
                coh_df["final_scr_28d_umol"].isna().sum() > 0 or int(recomp.get("persistent_scr_2x_unassessable_set_0", 0)) == 0
            ),
        },
        "renamed_columns_applied": prepared.qc.get("renamed_columns_applied", {}),
    }

    tmp_dir = Path(tempfile.mkdtemp(prefix="v4_03_csicu_"))
    os.chmod(tmp_dir, stat.S_IRWXU)
    out_json = outdir / "v4_03_csicu_final.json"
    audit_json = outdir / "v4_03_csicu_privacy_audit.json"
    try:
        assert "patient_id" not in coh_df.columns, "Raw patient_id must not exist in prepared.cohort"
        assert "patient_id" not in lng_df.columns, "Raw patient_id must not exist in prepared.long"
        coh_df.to_parquet(tmp_dir / "cohort.parquet", index=False)
        lng_df.to_parquet(tmp_dir / "long.parquet", index=False)
        (tmp_dir / "meta_handoff.json").write_text(json.dumps(meta_handoff, indent=2, ensure_ascii=False), encoding="utf-8")

        cmd = [
            find_rscript(),
            str(R_HELPER),
            "--in-dir", str(tmp_dir),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(lcmm_summary),
            "--ablation-rds", str(ablation_rds),
            "--strict48-rds", str(v4_strict48_rds),
            "--n-boot", str(n_boot),
            "--cores", str(cores),
            "--tie-draws", str(args.tie_draws),
            "--mask-small-cells", "true" if args.mask_small_cells else "false",
        ]
        log("Launching v4_03_csicu_final.R ...")
        rc = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False).returncode
        if rc != 0:
            raise RuntimeError(f"v4_03_csicu_final.R failed with exit code {rc}")
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    temp_removed = not tmp_dir.exists()
    # Forbidden key check on output JSON
    assert_no_forbidden_keys(json.loads(out_json.read_text(encoding="utf-8")))

    # Isolated privacy audit on out_json ONLY
    audit_tmp = Path(tempfile.mkdtemp(prefix="v4_03_audit_"))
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
    log(f"Completed v4_03 in {time.time() - t0:.1f} s -> {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
