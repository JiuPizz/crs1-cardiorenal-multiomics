#!/usr/bin/env python3
"""Audit 3: Renji CSICU local-Z expansion 3-group profile, mean-shift vs
variance-compression decomposition, 48h pure-frozen risk audit, and 6-window
observed-data check.

Strictly reuses src/python/csicu/preprocess.py and src/python/csicu/privacy.py.
Hand-off to R uses a 0700 temp directory deleted in `finally`. Outputs only
privacy-audited aggregate JSONs:
  - results/audit_round1/audit_03_csicu_expansion.json
  - results/audit_round1/audit_03_privacy_audit.json

Usage:
  .venv/bin/python src/audit/run_csicu_audit_round1.py --mode mock
  .venv/bin/python src/audit/run_csicu_audit_round1.py --mode real --input <xlsx_path>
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
    PrivacyViolation, assert_input_allowed, audit_output_directory,
    install_dataframe_print_guard, normalise_xlsx_path,
)
from src.python.csicu.schema import MOCK_XLSX, PROTECTED_PRIVATE_DIR  # noqa: E402

R_SCRIPT = REPO_ROOT / "src" / "audit" / "audit_03_csicu_expansion.R"
LCMM_SUMMARY = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None, help="CSICU workbook (.xlsx suffix optional). Mock default: data/mock/mock_CSICU_Dataset.xlsx")
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "audit_round1"))
    ap.add_argument("--mask-small-cells", action="store_true")
    ap.add_argument("--early-models", default=None)
    ap.add_argument("--seed", type=int, default=20261211)
    args = ap.parse_args(argv)

    install_dataframe_print_guard()
    if args.mode == "mock":
        input_path = normalise_xlsx_path(args.input) if args.input else MOCK_XLSX
    else:
        if not args.input:
            ap.error("--mode real requires --input <xlsx_path>")
        input_path = normalise_xlsx_path(args.input)

    assert_input_allowed(args.mode, input_path)
    outdir = Path(args.outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    early_rds = Path(args.early_models) if args.early_models else (REPO_ROOT / "models" / "frozen" / args.mode / "mimic_early_class3_models.rds")
    if not early_rds.is_file():
        raise FileNotFoundError(f"Frozen early models not found: {early_rds}")

    prepared = prepare(input_path, seed=args.seed)

    # Hand-off via isolated 0700 temp dir (deleted in finally)
    tmp = Path(tempfile.mkdtemp(prefix="audit03_csicu_handoff_"))
    os.chmod(tmp, stat.S_IRWXU)
    out_json = outdir / "audit_03_csicu_expansion.json"
    audit_tmp_dir = Path(tempfile.mkdtemp(prefix="audit03_privacy_scan_"))
    os.chmod(audit_tmp_dir, stat.S_IRWXU)
    r_ok = False
    try:
        prepared.cohort.to_parquet(tmp / "cohort.parquet", index=False)
        prepared.long.to_parquet(tmp / "long.parquet", index=False)
        cmd = [
            find_rscript(), str(R_SCRIPT),
            "--in-dir", str(tmp),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(LCMM_SUMMARY),
            "--early-models", str(early_rds),
            "--mask-small-cells", "1" if args.mask_small_cells else "0",
        ]
        res = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
        for ln in res.stdout.splitlines():
            if ln.startswith("[Audit-03"):
                print(ln, flush=True)
        r_ok = (res.returncode == 0)
        if not r_ok:
            print("[Audit-03] R script failed:\n" + res.stderr[-1500:], file=sys.stderr)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    temp_removed = not tmp.exists()

    # Run automated privacy audit specifically on audit_03_csicu_expansion.json
    try:
        if out_json.is_file():
            shutil.copy2(out_json, audit_tmp_dir / out_json.name)
        private_strings = {str(input_path.resolve()), str(input_path.resolve().parent)}
        if args.mode == "real":
            private_strings.add(str(PROTECTED_PRIVATE_DIR))
        audit = audit_output_directory(
            audit_tmp_dir,
            prepared.patient_ids,
            prepared.sensitive_timestamps,
            private_strings,
            args.mask_small_cells,
            temp_removed,
        )
    finally:
        shutil.rmtree(audit_tmp_dir, ignore_errors=True)

    audit_payload = {
        "report_version": "1.0.0",
        "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "r_layer_success": r_ok,
        **audit,
    }
    audit_path = outdir / "audit_03_privacy_audit.json"
    audit_path.write_text(json.dumps(audit_payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[Audit-03] Privacy audit: {audit_payload['overall_status']} ({len(audit_payload['violations'])} violation(s), {len(audit_payload['warnings'])} warning(s)) -> {audit_path}")
    if not r_ok:
        return 2
    return 0 if audit_payload["overall_status"] == "PASS" else 3


if __name__ == "__main__":
    sys.exit(main())
