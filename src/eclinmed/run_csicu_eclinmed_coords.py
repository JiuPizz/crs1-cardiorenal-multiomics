#!/usr/bin/env python3
"""Safe wrapper for Renji CSICU aggregate plot coordinates (eClinicalMedicine).

Reuses src/python/csicu/preprocess.py and privacy.py. Destroys 0700 temp dir
in `finally` and writes `eclinmed_csicu_privacy_audit.json` (must PASS).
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
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.python.csicu.preprocess import prepare  # noqa: E402
from src.python.csicu.privacy import (  # noqa: E402
    PROTECTED_PRIVATE_DIR,
    assert_input_allowed,
    audit_output_directory,
    install_dataframe_print_guard,
    normalise_xlsx_path,
)

R_SCRIPT = REPO_ROOT / "src" / "eclinmed" / "export_csicu_eclinmed_coords.R"


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found.")
    return found


def main() -> int:
    install_dataframe_print_guard()
    ap = argparse.ArgumentParser(description="Export aggregate Renji CSICU plot coordinates for eClinicalMedicine.")
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None)
    ap.add_argument("--outdir", default=str(REPO_ROOT / "submission_eclinicalmedicine" / "plot_data"))
    ap.add_argument("--mask-small-cells", action="store_true")
    args = ap.parse_args()

    if args.mode == "mock":
        in_xlsx = normalise_xlsx_path(args.input) if args.input else (REPO_ROOT / "data" / "mock" / "mock_CSICU_Dataset.xlsx")
    else:
        if not args.input:
            raise ValueError("--input is required when --mode real.")
        in_xlsx = normalise_xlsx_path(args.input)

    assert_input_allowed(args.mode, in_xlsx)
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    out_json = outdir / "csicu_plot_coords.json"
    audit_json = outdir / "eclinmed_csicu_privacy_audit.json"

    lcmm_summary = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"
    early_models = REPO_ROOT / "models" / "frozen" / args.mode / "mimic_early_class3_models.rds"
    direct_krt_models = REPO_ROOT / "models" / "frozen" / args.mode / "audit_05_direct_krt_models.rds"
    for lbl, p in [("early models", early_models), ("Audit 5 direct-KRT models", direct_krt_models)]:
        if not p.is_file():
            raise FileNotFoundError(f"Missing {lbl} for mode={args.mode}: {p}")

    tmp_dir = Path(tempfile.mkdtemp(prefix="eclinmed_csicu_"))
    os.chmod(tmp_dir, stat.S_IRWXU)
    audit_tmp = Path(tempfile.mkdtemp(prefix="eclinmed_csicu_scan_"))
    os.chmod(audit_tmp, stat.S_IRWXU)
    r_ok = False

    try:
        prepared = prepare(in_xlsx)
        prepared.cohort.to_parquet(tmp_dir / "cohort.parquet", index=False)
        prepared.long.to_parquet(tmp_dir / "long.parquet", index=False)
        cmd = [
            find_rscript(), str(R_SCRIPT),
            "--in-dir", str(tmp_dir),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(lcmm_summary),
            "--early-models", str(early_models),
            "--direct-krt-models", str(direct_krt_models),
            "--mask-small-cells", "true" if args.mask_small_cells else "false",
        ]
        res = subprocess.run(cmd, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"export_csicu_eclinmed_coords.R exited with code {res.returncode}")
        r_ok = True
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    temp_removed = not tmp_dir.exists()
    try:
        if out_json.is_file():
            shutil.copy2(out_json, audit_tmp / out_json.name)
        priv = {str(in_xlsx.resolve()), str(in_xlsx.resolve().parent)}
        if args.mode == "real":
            priv.add(str(PROTECTED_PRIVATE_DIR))
        audit = audit_output_directory(
            audit_tmp,
            prepared.patient_ids,
            prepared.sensitive_timestamps,
            priv,
            args.mask_small_cells,
            temp_removed,
        )
        report = {
            "report_version": "1.0.0",
            "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "execution_mode": args.mode,
            "r_layer_success": r_ok,
            **audit,
        }
        audit_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        print(
            f"[eClinMed-CSICU] Privacy audit: {report['overall_status']} "
            f"({len(report['violations'])} violation(s), {len(report['warnings'])} warning(s)) -> {audit_json}"
        )
        if report["overall_status"] != "PASS":
            raise RuntimeError(f"Privacy audit FAILED: {report['violations']}")
    finally:
        shutil.rmtree(audit_tmp, ignore_errors=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
