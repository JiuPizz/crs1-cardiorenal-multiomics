#!/usr/bin/env python3
"""CSICU cross-continental independent external validation pipeline (CRS-1, frozen MIMIC-IV models).

Usage
-----
Development / self-test (synthetic data only)::

    .venv/bin/python run_csicu_validation.py --mode mock

Real hospital data (run by the investigator in an independent terminal)::

    .venv/bin/python run_csicu_validation.py --mode real \
        --input /Users/z/Desktop/private_hospital_data/CSICU_300_CRS1_Dataset[.xlsx] \
        --outdir /path/to/aggregate_outputs [--mask-small-cells]

Pipeline
--------
1. Privacy guards (path red lines, DataFrame print guard) -> load the double-header workbook
   (row 5 = English names) -> drop template demo rows -> status/eligibility rules -> defensive
   recomputation of every formula column -> surrogate IDs (original IDs never leave Python).
2. Patient-level hand-off to R via a secure 0700 temp dir *outside* outdir (deleted in ``finally``).
3. ``src/r/csicu/csicu_external_validation.R``: frozen multlcmm transfer (+ sensitivity), invasive
   haemodynamics, 72h landmark Fine-Gray / Cox / modified Poisson (+ Firth), frozen 24h/48h early
   warning, 48h landmark incremental value & DCA, tables and the 6-panel vector figure.
4. ``csicu_qc_report.json`` + provenance + automated ``csicu_privacy_audit.json`` (exit code 3 on FAIL).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

from src.python.csicu.preprocess import prepare  # noqa: E402
from src.python.csicu.privacy import (  # noqa: E402
    PrivacyViolation, assert_input_allowed, assert_outdir_allowed, audit_output_directory,
    install_dataframe_print_guard, mask_count, normalise_xlsx_path, sha256_file,
)
from src.python.csicu.schema import MOCK_XLSX, PROTECTED_PRIVATE_DIR  # noqa: E402

R_SCRIPT = REPO_ROOT / "src" / "r" / "csicu" / "csicu_external_validation.R"
EXPORT_SCRIPT = REPO_ROOT / "src" / "r" / "csicu" / "export_frozen_mimic_early_models.R"
LCMM_SUMMARY = REPO_ROOT / "outputs" / "aggregates" / "lcmm_summary.json"
DEFAULT_MOCK_OUTDIR = REPO_ROOT / "results" / "csicu_external_validation" / "mock"
KNOWN_OUTPUTS = {
    "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv",
    "Table_CSICU_Landmark_and_48h_Incremental_Value.csv",
    "Table_CSICU_Trajectory_Transfer_and_Early_Warning.csv",
    "Figure_CSICU_Source_Data.csv",
    "Figure_CSICU_External_Validation.pdf",
    "Figure_CSICU_External_Validation.png",
    "csicu_validation_summary.json",
    "csicu_qc_report.json",
    "csicu_privacy_audit.json",
}
QC_UNMASKED_KEYS = {
    "header_row_1based",
    "n_template_columns_detected",
    "n_extra_columns_dropped",
    "expected_template_columns",
}


def log(msg: str) -> None:
    print(f"[CSICU] {msg}", flush=True)


def find_rscript(explicit: str | None) -> str:
    if explicit:
        return explicit
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found (expected .r-env/bin/Rscript or Rscript on PATH)")
    return found


def mask_qc(obj, enabled: bool, key: str = ""):
    if isinstance(obj, dict):
        return {k: mask_qc(v, enabled, k) for k, v in obj.items()}
    if isinstance(obj, list):
        return [mask_qc(v, enabled, key) for v in obj]
    if isinstance(obj, bool) or key in QC_UNMASKED_KEYS:
        return obj
    if isinstance(obj, int):
        return mask_count(obj, enabled)
    return obj


def sanitize_r_stderr(text: str, limit: int = 25) -> str:
    keep = [ln[:300] for ln in text.splitlines() if ln.startswith(("Error", "[CSICU", "Execution halted", "Warning", "In ", "Calls:"))]
    return "\n".join(keep[-limit:])


def ensure_frozen_early_models(mode: str, rscript: str, explicit: str | None) -> Path:
    rds = Path(explicit) if explicit else REPO_ROOT / "models" / "frozen" / mode / "mimic_early_class3_models.rds"
    manifest = rds.with_name("mimic_early_class3_models_manifest.json")
    if not rds.is_file() and mode == "mock":
        log("Mock frozen early classifiers missing -> exporting from synthetic MIMIC-IV mock cohort (data/processed/mock)")
        res = subprocess.run([rscript, str(EXPORT_SCRIPT), "--mode", "mock"], cwd=REPO_ROOT, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError("mock frozen-model export failed:\n" + sanitize_r_stderr(res.stderr))
    if not rds.is_file():
        raise FileNotFoundError(
            f"Frozen MIMIC-IV early classifiers not found at {rds}.\n"
            "Run once on the real MIMIC-IV discovery cohort (after reviewing the script):\n"
            "  .r-env/bin/Rscript src/r/csicu/export_frozen_mimic_early_models.R --mode real")
    if mode == "real":
        meta = json.loads(manifest.read_text(encoding="utf-8")).get("meta", {}) if manifest.is_file() else {}
        if meta.get("execution_mode") != "real":
            raise PrivacyViolation("real mode requires frozen early classifiers exported from the REAL MIMIC-IV cohort")
    return rds


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="CSICU cross-continental external validation (frozen MIMIC-IV CRS-1 models)")
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", help="CSICU workbook (.xlsx suffix optional). Mock default: data/mock/mock_CSICU_Dataset.xlsx")
    ap.add_argument("--outdir", help="Aggregate-only output directory. Mock default: results/csicu_external_validation/mock")
    ap.add_argument("--mask-small-cells", action="store_true", help="Mask counts 1-9 as '<10' (and suppress continuous summaries of n<10)")
    ap.add_argument("--bootstrap", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261211)
    ap.add_argument("--regenerate-mock", action="store_true", help="(mock) rebuild the 60-patient synthetic workbook first")
    ap.add_argument("--early-models", default=None, help="override path to frozen early-classifier .rds")
    ap.add_argument("--rscript", default=None)
    ap.add_argument("--wald-firth-ci", action="store_true", help="use Wald instead of profile-likelihood CI for Firth models (faster)")
    args = ap.parse_args(argv)

    t0 = time.time()
    started = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    install_dataframe_print_guard()  # no patient-level DataFrame/Series may ever be rendered

    # ---- 1. Paths & privacy red lines --------------------------------------------------------
    if args.mode == "mock":
        input_path = normalise_xlsx_path(args.input) if args.input else MOCK_XLSX
        if args.regenerate_mock or not input_path.is_file():
            from src.python.csicu.mock_generator import write_mock_workbook
            from src.python.csicu.schema import MOCK_DIR
            resolved = input_path.expanduser().resolve()
            if not str(resolved).startswith(str(MOCK_DIR.resolve()) + os.sep):
                raise PrivacyViolation("synthetic workbooks may only be generated under data/mock/")
            write_mock_workbook(resolved)
            log("Synthetic 60-patient mock workbook generated")
        outdir = Path(args.outdir) if args.outdir else DEFAULT_MOCK_OUTDIR
    else:
        if not args.input or not args.outdir:
            ap.error("--mode real requires --input and --outdir")
        input_path = normalise_xlsx_path(args.input)
        outdir = Path(args.outdir)
    assert_input_allowed(args.mode, input_path)
    assert_outdir_allowed(args.mode, outdir)
    outdir = outdir.expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    stray = [p.name for p in outdir.iterdir() if p.name not in KNOWN_OUTPUTS and not p.name.startswith(".")]
    if stray:
        raise PrivacyViolation(f"outdir must be dedicated to aggregate CSICU outputs; found {len(stray)} unrelated file(s)")
    for name in KNOWN_OUTPUTS:
        (outdir / name).unlink(missing_ok=True)

    rscript = find_rscript(args.rscript)
    early_rds = ensure_frozen_early_models(args.mode, rscript, args.early_models)
    if not LCMM_SUMMARY.is_file():
        raise FileNotFoundError("frozen MIMIC-IV lcmm_summary.json not found under outputs/aggregates/")
    log(f"mode={args.mode} | masking={'on' if args.mask_small_cells else 'off'} | bootstrap={args.bootstrap}")

    # ---- 2. Load + defensive recomputation + QC ---------------------------------------------
    prepared = prepare(input_path, seed=args.seed)
    flow = prepared.qc["cohort_flow"]
    for step in flow:
        log(f"  {step['step']}: {mask_count(step['n'], args.mask_small_cells)}")

    # ---- 3. Secure patient-level hand-off to R ----------------------------------------------
    tmp = Path(tempfile.mkdtemp(prefix="csicu_secure_handoff_"))
    os.chmod(tmp, stat.S_IRWXU)
    assert not str(tmp.resolve()).startswith(str(outdir)), "hand-off dir must not live inside outdir"
    r_ok = False
    try:
        prepared.cohort.to_parquet(tmp / "cohort.parquet", index=False)
        prepared.long.to_parquet(tmp / "long.parquet", index=False)
        cmd = [rscript, str(R_SCRIPT), "--in-dir", str(tmp), "--out-dir", str(outdir), "--mode", args.mode,
               "--lcmm-summary", str(LCMM_SUMMARY), "--early-models", str(early_rds), "--bootstrap", str(args.bootstrap),
               "--mask-small-cells", "1" if args.mask_small_cells else "0", "--seed", str(args.seed),
               "--profile-ci", "0" if args.wald_firth_ci else "1"]
        res = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
        for ln in res.stdout.splitlines():
            if ln.startswith("[CSICU"):
                print(ln, flush=True)
        r_ok = res.returncode == 0
        if not r_ok:
            log("R statistical layer failed (sanitised stderr follows):\n" + sanitize_r_stderr(res.stderr))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    temp_removed = not tmp.exists()

    # ---- 4. QC report, provenance, privacy audit --------------------------------------------
    qc = mask_qc(prepared.qc, args.mask_small_cells)
    qc_out = {
        "report_version": "1.0.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "privacy_note": "Aggregate counts only; no patient identifiers, timestamps or extrema are reported.",
        "mask_small_cells": bool(args.mask_small_cells),
        **qc,
    }
    (outdir / "csicu_qc_report.json").write_text(json.dumps(qc_out, ensure_ascii=False, indent=2), encoding="utf-8")

    summ_path = outdir / "csicu_validation_summary.json"
    if summ_path.is_file():
        summ = json.loads(summ_path.read_text(encoding="utf-8"))
        summ["provenance"] = {
            "input_workbook_sha256": sha256_file(input_path),
            "frozen_lcmm_summary_sha256": sha256_file(LCMM_SUMMARY),
            "frozen_early_models_sha256": sha256_file(early_rds),
            "python_version": platform.python_version(),
            "run_started_utc": started,
            "runtime_seconds": round(time.time() - t0, 1),
            "entry_point": "run_csicu_validation.py",
        }
        summ_path.write_text(json.dumps(summ, ensure_ascii=False, indent=2), encoding="utf-8")

    private_strings = {str(input_path.resolve()), str(input_path.resolve().parent)}
    if args.mode == "real":
        private_strings.add(str(PROTECTED_PRIVATE_DIR))
    audit = audit_output_directory(
        outdir, prepared.patient_ids, prepared.sensitive_timestamps, private_strings,
        args.mask_small_cells, temp_removed,
    )
    audit = {"report_version": "1.0.0", "audited_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
             "execution_mode": args.mode, "r_layer_success": r_ok, **audit}
    (outdir / "csicu_privacy_audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")
    log(f"Privacy audit: {audit['overall_status']} ({len(audit['violations'])} violation(s), {len(audit['warnings'])} warning(s))")
    for v in audit["violations"]:
        log(f"  VIOLATION: {v}")
    log(f"Outputs written to {outdir} in {time.time() - t0:.1f}s")
    if not r_ok:
        return 2
    return 0 if audit["overall_status"] == "PASS" else 3


if __name__ == "__main__":
    sys.exit(main())
