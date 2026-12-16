#!/usr/bin/env python3
"""Audit 6: Renji CSICU Round-2 Final Audit (Pre-CRRT Trajectories, Pure Renal
Composite, CPB & Pairwise Baseline P, Marker Ablation, Posterior-Weighted sHR,
and Purely Frozen 48h Fair Comparator + Alert Workload).

Strictly reuses src/python/csicu/preprocess.py and privacy.py.
Temporary surrogate-ID hand-off files live in a 0700 directory and are destroyed
in `finally`. Zero patient IDs, timestamps, or clinical extrema are exported.

Usage:
  .venv/bin/python src/audit/run_csicu_audit_round2.py --mode mock
  .venv/bin/python src/audit/run_csicu_audit_round2.py --mode real --input <xlsx> --outdir results/audit_round2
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

R_SCRIPT = REPO_ROOT / "src" / "audit" / "audit_06_csicu_round2.R"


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
    ap = argparse.ArgumentParser(description="Audit 6: Renji CSICU Round-2 Final Audit.")
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None, help="Path to CSICU Excel workbook (required in --mode real).")
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "audit_round2"))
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
    out_json = outdir / "audit_06_csicu_round2.json"
    audit_json = outdir / "audit_06_privacy_audit.json"

    lcmm_summary = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"
    early_models = REPO_ROOT / "models" / "frozen" / args.mode / "mimic_early_class3_models.rds"
    ablation_models = REPO_ROOT / "models" / "frozen" / args.mode / "audit_04_ablation_models.rds"
    direct_krt_models = REPO_ROOT / "models" / "frozen" / args.mode / "audit_05_direct_krt_models.rds"

    for req_label, req_path in [
        ("frozen early models", early_models),
        ("Audit 4 frozen ablation models", ablation_models),
        ("Audit 5 frozen direct-KRT & 9-var benchmark models", direct_krt_models),
    ]:
        if not req_path.is_file():
            raise FileNotFoundError(
                f"Required {req_label} not found for mode={args.mode}: {req_path}. "
                "Refusing silent fallback; run Audits 4 and 5 first."
            )

    tmp_dir = Path(tempfile.mkdtemp(prefix="audit06_csicu_"))
    os.chmod(tmp_dir, stat.S_IRWXU)
    audit_tmp = Path(tempfile.mkdtemp(prefix="audit06_scan_"))
    os.chmod(audit_tmp, stat.S_IRWXU)
    r_ok = False
    raw_ids: list[str] = []

    try:
        prepared = prepare(in_xlsx)
        raw_ids = list(prepared.patient_ids)
        prepared.cohort.to_parquet(tmp_dir / "cohort.parquet", index=False)
        prepared.long.to_parquet(tmp_dir / "long.parquet", index=False)

        cmd = [
            find_rscript(),
            str(R_SCRIPT),
            "--in-dir", str(tmp_dir),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(lcmm_summary),
            "--early-models", str(early_models),
            "--ablation-models", str(ablation_models),
            "--direct-krt-models", str(direct_krt_models),
            "--mask-small-cells", "true" if args.mask_small_cells else "false",
        ]
        res = subprocess.run(cmd, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"audit_06_csicu_round2.R exited with code {res.returncode}")
        r_ok = True
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    temp_removed = not tmp_dir.exists()
    # Audit strictly the Audit 6 JSON in an isolated scan dir
    try:
        if out_json.is_file():
            shutil.copy2(out_json, audit_tmp / out_json.name)
        private_strings = {str(in_xlsx.resolve()), str(in_xlsx.resolve().parent)}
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
            "r_layer_success": r_ok,
            **audit,
        }
        audit_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        print(
            f"[Audit-06] Privacy audit: {report['overall_status']} "
            f"({len(report['violations'])} violation(s), {len(report['warnings'])} warning(s)) -> {audit_json}"
        )
        if report["overall_status"] != "PASS":
            raise RuntimeError(f"Privacy audit FAILED: {report['violations']}")
    finally:
        shutil.rmtree(audit_tmp, ignore_errors=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
