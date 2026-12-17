#!/usr/bin/env python3
"""run_csicu_v3_unified.py

Single Source of Truth (Script 4 of 4) — Renji Hospital CSICU Unified Final Audit.

Strictly reuses `src/python/csicu/preprocess.py` and `src/python/csicu/privacy.py`:
  - Never accesses `/Users/z/Desktop/private_hospital_data/` in mock mode.
  - Passes ONLY surrogate-ID parquets to R inside a 0700 temp directory destroyed in `finally`.
  - Runs automated privacy audit on output JSON and emits `v3_04_csicu_privacy_audit.json`
    (asserting `overall_status == "PASS"`).

Audit scope:
  1. Preprocessing branch trigger audit (preprocess.py L366-389 survivor outcome-time fallbacks,
     L410-418 unassessable final SCr -> 0) & exact 12-case screening exclusion breakdown.
  2. 72h within-KDIGO-stage (0/1/2/3) x Trajectory Class (1/2/3) descriptive cross-table.
  3. Fixed-Winsorization (MIMIC [P01, P99] locked) scaling-drift counterfactual decomposition
     + exact Added-by-Local-Z 72h landmark CRRT numerator/denominator vs full-group mortality.
  4. Common-sample 1/2/3/4-marker ablation (strict mode-matched load of Script 2 RDS)
     + Class 2 paired first-to-last pre-CRRT SCr change + Renji 0-48h SCr slope alignment
     & 6-strategy strict-zero-leakage 48h landmark evaluation (strict mode-matched load of
     Script 3 RDS) with 200-draw random tie-broken 100/150 alert workload + full 3-class baseline.

Usage:
  .venv/bin/python src/eclinmed/v3_unified/run_csicu_v3_unified.py --mode mock
  .venv/bin/python src/eclinmed/v3_unified/run_csicu_v3_unified.py --mode real --input <xlsx_path>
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
from typing import Any

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))

from src.python.csicu.mock_generator import write_mock_workbook  # noqa: E402
from src.python.csicu.preprocess import prepare  # noqa: E402
from src.python.csicu.privacy import (  # noqa: E402
    PROTECTED_PRIVATE_DIR,
    assert_input_allowed,
    audit_output_directory,
    install_dataframe_print_guard,
    normalise_xlsx_path,
)

DEFAULT_MOCK_XLSX = REPO_ROOT / "data" / "mock" / "mock_CSICU_Dataset.xlsx"
R_HELPER = Path(__file__).resolve().parent / "v3_04_csicu_unified.R"


def log(msg: str) -> None:
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] [v3_04] {msg}", flush=True)


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def resolve_input_xlsx(raw_path: str) -> Path:
    p = Path(raw_path).expanduser()
    if p.is_file():
        return p.resolve()
    if p.suffix.lower() != ".xlsx":
        p_xlsx = Path(str(p) + ".xlsx")
        if p_xlsx.is_file():
            return p_xlsx.resolve()
    raise FileNotFoundError(f"Input Excel workbook not found: {raw_path}")


def main(argv: list[str] | None = None) -> int:
    install_dataframe_print_guard()
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--input", default=None, help="Path to Excel workbook (required for --mode real).")
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v3_unified"))
    ap.add_argument("--n-boot", type=int, default=None, help="Bootstrap replicates (default: 40 mock, 1000 real)")
    ap.add_argument("--cores", type=int, default=None, help="Parallel cores (default: 2 mock, 6 real)")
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
    strict48_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v3_strict48_models.rds"
    for req_f, lbl in [
        (lcmm_summary, "MIMIC frozen LCMM summary JSON"),
        (ablation_rds, "Script 2 frozen 1/2/3/4-marker ablation RDS (run v3_02 first)"),
        (strict48_rds, "Script 3 frozen strict-48h models RDS (run v3_03 first)"),
    ]:
        if not req_f.is_file():
            raise FileNotFoundError(f"Required frozen artifact missing ({lbl}): {req_f}")

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"Preparing Renji CSICU workbook (mode={args.mode}, n_boot={n_boot}, cores={cores})...")

    prepared = prepare(in_path)
    qc = prepared.qc
    recomp = qc.get("recomputation_counters", {})
    flow = qc.get("cohort_flow", {})

    # Audit exact trigger counts specifically inside the final analyzed cohort (pure integer counts, zero IDs)
    coh_df = prepared.cohort.copy()
    lng_df = prepared.long.copy()
    n_final = int(len(coh_df))
    n_final_scr_unassessable = int((coh_df["final_scr_28d_umol"].isna() | coh_df["baseline_scr_umol"].isna()).sum()) if "final_scr_28d_umol" in coh_df.columns else None
    n_final_scr_missing_only = int(coh_df["final_scr_28d_umol"].isna().sum()) if "final_scr_28d_umol" in coh_df.columns else None
    n_final_base_scr_missing = int(coh_df["baseline_scr_umol"].isna().sum()) if "baseline_scr_umol" in coh_df.columns else None
    n_final_scr_unassessable_alive = int(((coh_df["final_scr_28d_umol"].isna() | coh_df["baseline_scr_umol"].isna()) & (coh_df["death_28d"] == 0)).sum()) if "final_scr_28d_umol" in coh_df.columns else None
    n_final_scr_unassessable_died = int(((coh_df["final_scr_28d_umol"].isna() | coh_df["baseline_scr_umol"].isna()) & (coh_df["death_28d"] == 1)).sum()) if "final_scr_28d_umol" in coh_df.columns else None

    # Exact 12-case exclusion breakdown + preprocessing branch trigger audit
    def _m_py(val: int | None) -> int | str | None:
        if val is None:
            return None
        iv = int(val)
        return "<10" if (args.mask_small_cells and 0 < iv < 10) else iv

    flow_masked = (
        [{"step": r["step"], "n": _m_py(r["n"])} for r in flow]
        if isinstance(flow, list) else flow
    )
    preprocess_audit = {
        "cohort_flow_screening_and_exclusions": flow_masked,
        "preprocess_py_branch_triggers_all_non_demo_rows": {
            "L376_outcome_time_hr_alive_fallback_to_icu_los_hr": _m_py(recomp.get("outcome_time_hr__alive_fallback_to_icu_los_hr", 0)),
            "L377_outcome_time_hr_alive_fallback_to_672h": _m_py(recomp.get("outcome_time_hr__alive_fallback_to_672h", 0)),
            "L382_outcome_time_hr_alive_raised_to_icu_los_hr": _m_py(recomp.get("outcome_time_hr__alive_raised_to_icu_los_hr", 0)),
            "L386_death_recorded_after_672h_recoded_alive_at_28d": _m_py(recomp.get("death_recorded_after_672h_recoded_alive_at_28d", 0)),
            "L415_persistent_scr_2x_unassessable_set_0": _m_py(recomp.get("persistent_scr_2x_unassessable_set_0", 0)),
            "crrt_onset_before_icu_clamped_to_0h": _m_py(recomp.get("crrt_onset_before_icu_admission_clamped_to_0h", 0)),
            "crrt_flag_1_but_onset_unknown": _m_py(recomp.get("crrt_flag_1_but_onset_unknown", 0)),
            "landmark_48h_cache_overridden": _m_py(recomp.get("landmark_48h_alive_crrt_free__cache_discrepant_overridden", 0)),
            "landmark_72h_cache_overridden": _m_py(recomp.get("landmark_72h_alive_crrt_free__cache_discrepant_overridden", 0)),
        },
        "final_analysis_cohort_final_scr_evaluability": {
            "n_analysis_cohort": _m_py(n_final),
            "persistent_scr_2x_unassessable_in_final_cohort": _m_py(n_final_scr_unassessable),
            "missing_final_scr_28d_in_final_cohort": _m_py(n_final_scr_missing_only),
            "missing_baseline_scr_in_final_cohort": _m_py(n_final_base_scr_missing),
            "unassessable_among_28d_survivors": _m_py(n_final_scr_unassessable_alive),
            "unassessable_among_28d_deaths": _m_py(n_final_scr_unassessable_died),
        },
        "vital_status_ama_critical_count": _m_py(int(coh_df["vital_status_ama_critical"].sum()) if "vital_status_ama_critical" in coh_df.columns else 0),
        "renamed_columns_applied": qc.get("renamed_columns_applied", {}),
    }

    # Secure 0700 temp hand-off directory (strictly surrogate IDs only; destroyed in finally)
    tmp_dir = Path(tempfile.mkdtemp(prefix="v3_04_csicu_"))
    os.chmod(tmp_dir, stat.S_IRWXU)
    out_json = outdir / "v3_04_csicu_unified.json"
    audit_json = outdir / "v3_04_csicu_privacy_audit.json"
    try:
        # Assert zero raw patient_id or raw timestamps leaked to temp parquets
        assert "patient_id" not in coh_df.columns, "Raw patient_id must not exist in prepared.cohort"
        assert "patient_id" not in lng_df.columns, "Raw patient_id must not exist in prepared.long"
        coh_df.to_parquet(tmp_dir / "cohort.parquet", index=False)
        lng_df.to_parquet(tmp_dir / "long.parquet", index=False)
        (tmp_dir / "preprocess_audit.json").write_text(json.dumps(preprocess_audit, indent=2, ensure_ascii=False), encoding="utf-8")

        cmd = [
            find_rscript(),
            str(R_HELPER),
            "--in-dir", str(tmp_dir),
            "--out-json", str(out_json),
            "--mode", args.mode,
            "--lcmm-summary", str(lcmm_summary),
            "--ablation-rds", str(ablation_rds),
            "--strict48-rds", str(strict48_rds),
            "--n-boot", str(n_boot),
            "--cores", str(cores),
            "--mask-small-cells", "true" if args.mask_small_cells else "false",
        ]
        log("Launching v3_04_csicu_unified.R...")
        res = subprocess.run(cmd, cwd=REPO_ROOT, text=True, check=False)
        if res.returncode != 0:
            raise RuntimeError(f"v3_04_csicu_unified.R failed with exit code {res.returncode}")
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)

    temp_removed = not tmp_dir.exists()
    # Privacy audit on isolated staging dir containing only v3_04_csicu_unified.json
    audit_tmp = Path(tempfile.mkdtemp(prefix="v3_04_audit_"))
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
        raise RuntimeError(f"PRIVACY AUDIT FAILED for v3_04_csicu_unified.json! Inspect {audit_json}")

    log(f"Completed v3_04 in {time.time() - t0:.1f}s -> {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
