#!/usr/bin/env python3
"""Audit 1: Cross-database KRT endpoint purification, 28-day horizon check, and
recalculated 72-hour landmark Fine-Gray risk gradients (MIMIC-IV & eICU-CRD).

Read-only audit script. Never modifies existing pipeline outputs or touches
/Users/z/Desktop/private_hospital_data/. All counts 1-9 are masked as "<10"
per PhysioNet DUA; zero patient IDs, timestamps, or clinical extrema are exported.

Usage:
  .venv/bin/python src/audit/audit_01_krt_and_horizon.py --mode mock
  .venv/bin/python src/audit/audit_01_krt_and_horizon.py --mode real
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
from typing import Any

import duckdb
import numpy as np
import pandas as pd
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

SMALL_CELL = 10
R_HELPER = REPO_ROOT / "src" / "audit" / "audit_01_krt_landmark.R"


def mask_n(n: int) -> int | str:
    n_i = int(n)
    return f"<{SMALL_CELL}" if 0 < n_i < SMALL_CELL else n_i


def med_iqr(arr: np.ndarray, digits: int = 2) -> dict[str, Any]:
    v = arr[np.isfinite(arr)]
    n = int(len(v))
    if n < SMALL_CELL:
        return {"n_masked": mask_n(n), "median": None, "q25": None, "q75": None, "note": "suppressed (<10)"}
    q25, q50, q75 = np.quantile(v, [0.25, 0.50, 0.75])
    return {
        "n_masked": mask_n(n),
        "median": round(float(q50), digits),
        "q25": round(float(q25), digits),
        "q75": round(float(q75), digits),
    }


def resolve_dirs(mode: str, env_file: Path | None) -> tuple[Path, Path]:
    ef = env_file or (REPO_ROOT / (".env.mock" if mode == "mock" else ".env"))
    if not ef.is_file():
        raise FileNotFoundError(f"Env file not found: {ef}")
    vals = dotenv_values(ef)
    m_raw = vals.get("MIMIC_DIR")
    e_raw = vals.get("EICU_DIR")
    if not m_raw or not e_raw:
        raise ValueError(f"MIMIC_DIR / EICU_DIR missing in {ef}")
    m_dir = Path(m_raw) if Path(m_raw).is_absolute() else (REPO_ROOT / m_raw)
    e_dir = Path(e_raw) if Path(e_raw).is_absolute() else (REPO_ROOT / e_raw)
    if mode == "mock" and ("mimic-iv-3.1" in str(m_dir) or "eicu数据库" in str(e_dir)):
        raise RuntimeError("PRIVACY GUARD: mock mode refused real database directory.")
    return m_dir, e_dir


def find_rscript() -> str:
    local = REPO_ROOT / ".r-env" / "bin" / "Rscript"
    if local.is_file():
        return str(local)
    found = shutil.which("Rscript")
    if not found:
        raise RuntimeError("Rscript not found")
    return found


def audit_mimic(con: duckdb.DuckDBPyConnection, mimic_dir: Path, traj_pq: Path) -> tuple[dict[str, Any], pd.DataFrame]:
    for tbl in ("icustays", "procedureevents"):
        fpath, fmt = _resolve_table_file(mimic_dir / "icu", tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "mimic_icu", tbl, fpath, fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE m_traj AS SELECT * FROM read_parquet('{pq_esc}');")

    # Modality-specific onset hours per stay_id (strictly post-ICU admission: starttime > intime)
    mod_df = con.execute(
        """
        WITH pe_post AS (
            SELECT
                t.cohort_stay_id,
                CAST(pe.itemid AS INTEGER) AS itemid,
                ROUND(date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(pe.starttime AS TIMESTAMP)) / 60.0, 3) AS onset_hr
            FROM m_traj t
            JOIN mimic_icu.icustays icu ON t.cohort_stay_id = icu.stay_id
            JOIN mimic_icu.procedureevents pe ON t.cohort_stay_id = pe.stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN (225802, 225803, 225805, 225809, 225441, 225436)
              AND CAST(pe.starttime AS TIMESTAMP) > CAST(icu.intime AS TIMESTAMP)
        ),
        agg AS (
            SELECT
                cohort_stay_id,
                MIN(onset_hr) AS orig_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid IN (225802, 225803, 225809)) AS strict_crrt_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid IN (225802, 225803, 225809, 225441, 225805)) AS acute_krt_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid = 225441) AS ihd_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid = 225805) AS pd_onset_hr,
                MIN(onset_hr) FILTER (WHERE itemid = 225436) AS filter_change_onset_hr,
                MAX(CASE WHEN itemid IN (225802, 225803, 225809) THEN 1 ELSE 0 END) AS has_strict_crrt,
                MAX(CASE WHEN itemid = 225441 THEN 1 ELSE 0 END) AS has_ihd,
                MAX(CASE WHEN itemid = 225805 THEN 1 ELSE 0 END) AS has_pd,
                MAX(CASE WHEN itemid = 225436 THEN 1 ELSE 0 END) AS has_filter_change
            FROM pe_post
            GROUP BY cohort_stay_id
        )
        SELECT
            t.*,
            a.orig_onset_hr,
            a.strict_crrt_onset_hr,
            a.acute_krt_onset_hr,
            a.ihd_onset_hr,
            a.pd_onset_hr,
            a.filter_change_onset_hr,
            COALESCE(a.has_strict_crrt, 0) AS has_strict_crrt,
            COALESCE(a.has_ihd, 0) AS has_ihd,
            COALESCE(a.has_pd, 0) AS has_pd,
            COALESCE(a.has_filter_change, 0) AS has_filter_change
        FROM m_traj t
        LEFT JOIN agg a ON t.cohort_stay_id = a.cohort_stay_id
        """
    ).df()

    n_tot = len(mod_df)
    has_orig = mod_df["crrt_onset_hr"].notna()
    has_strict = mod_df["strict_crrt_onset_hr"].notna()
    has_akrt = mod_df["acute_krt_onset_hr"].notna()
    filter_only = (mod_df["has_filter_change"] == 1) & ~has_akrt
    ihd_only = (mod_df["has_ihd"] == 1) & ~has_strict & (mod_df["has_pd"] == 0)
    pd_only = (mod_df["has_pd"] == 1) & ~has_strict & (mod_df["has_ihd"] == 0)

    diff_strict = (mod_df["strict_crrt_onset_hr"] - mod_df["crrt_onset_hr"]).to_numpy(dtype=float)
    diff_akrt = (mod_df["acute_krt_onset_hr"] - mod_df["crrt_onset_hr"]).to_numpy(dtype=float)

    summary = {
        "n_cohort_with_traj_masked": mask_n(n_tot),
        "modality_decomposition": {
            "original_crrt_def_any_n_masked": mask_n(int(has_orig.sum())),
            "strict_crrt_only_codes_225802_225803_225809_n_masked": mask_n(int(has_strict.sum())),
            "definite_acute_krt_crrt_ihd_pd_n_masked": mask_n(int(has_akrt.sum())),
            "ihd_225441_any_n_masked": mask_n(int((mod_df["has_ihd"] == 1).sum())),
            "ihd_only_without_strict_crrt_n_masked": mask_n(int(ihd_only.sum())),
            "pd_225805_any_n_masked": mask_n(int((mod_df["has_pd"] == 1).sum())),
            "pd_only_without_strict_crrt_n_masked": mask_n(int(pd_only.sum())),
            "ultrafiltration_or_nonspecific_only_n_masked": 0,
            "filter_change_225436_only_without_other_krt_n_masked": mask_n(int(filter_only.sum())),
            "onset_shift_hr_strict_crrt_minus_orig": med_iqr(diff_strict),
            "onset_shift_hr_acute_krt_minus_orig": med_iqr(diff_akrt),
        },
        "horizon_over_672h_and_make28": _horizon_and_make28_summary(mod_df),
    }
    return summary, mod_df


def audit_eicu(con: duckdb.DuckDBPyConnection, eicu_dir: Path, traj_pq: Path) -> tuple[dict[str, Any], pd.DataFrame]:
    for tbl in ("treatment", "intakeOutput"):
        fpath, fmt = _resolve_table_file(eicu_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE e_traj AS SELECT * FROM read_parquet('{pq_esc}');")

    mod_df = con.execute(
        """
        WITH tx_cls AS (
            SELECT
                t.cohort_stay_id,
                ROUND(TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0, 3) AS onset_hr,
                LOWER(COALESCE(tx.treatmentstring, '')) AS tstr
            FROM e_traj t
            JOIN eicu.treatment tx ON t.cohort_stay_id = tx.patientunitstayid
            WHERE TRY_CAST(tx.treatmentoffset AS DOUBLE) > 0.0
              AND (
                  LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%dialysis%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%c v v h%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%cvvh%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%crrt%'
                  OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%ultrafiltration%'
              )
        ),
        tx_agg AS (
            SELECT
                cohort_stay_id,
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%'
                       OR tstr LIKE '%continuous%'
                ) AS strict_crrt_onset_hr,
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%'
                       OR tstr LIKE '%continuous%' OR tstr LIKE '%dialysis%'
                ) AS tx_dialysis_or_crrt_onset_hr,
                MIN(onset_hr) FILTER (
                    WHERE tstr LIKE '%ultrafiltration%'
                      AND NOT (tstr LIKE '%dialysis%' OR tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%')
                ) AS tx_uf_only_onset_hr,
                MAX(CASE WHEN tstr LIKE '%dialysis%' AND NOT (tstr LIKE '%c v v h%' OR tstr LIKE '%cvvh%' OR tstr LIKE '%crrt%' OR tstr LIKE '%continuous%') THEN 1 ELSE 0 END) AS has_general_dialysis
            FROM tx_cls
            GROUP BY cohort_stay_id
        ),
        io_agg AS (
            SELECT
                t.cohort_stay_id,
                MIN(ROUND(TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0, 3)) AS io_dialysis_onset_hr
            FROM e_traj t
            JOIN eicu.intakeOutput io ON t.cohort_stay_id = io.patientunitstayid
            WHERE ABS(COALESCE(TRY_CAST(io.dialysistotal AS DOUBLE), 0.0)) > 0.0
              AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
            GROUP BY t.cohort_stay_id
        )
        SELECT
            t.*,
            a.strict_crrt_onset_hr,
            a.tx_dialysis_or_crrt_onset_hr,
            a.tx_uf_only_onset_hr,
            io.io_dialysis_onset_hr,
            -- Definite acute KRT: explicit CRRT or explicit dialysis in treatment (excludes UF-only & IO-only nonspecific records)
            a.tx_dialysis_or_crrt_onset_hr AS acute_krt_onset_hr,
            -- Broader acute KRT including intakeOutput.dialysistotal (excludes UF-only)
            CASE
                WHEN a.tx_dialysis_or_crrt_onset_hr IS NOT NULL AND io.io_dialysis_onset_hr IS NOT NULL
                    THEN LEAST(a.tx_dialysis_or_crrt_onset_hr, io.io_dialysis_onset_hr)
                ELSE COALESCE(a.tx_dialysis_or_crrt_onset_hr, io.io_dialysis_onset_hr)
            END AS acute_krt_incl_io_onset_hr,
            COALESCE(a.has_general_dialysis, 0) AS has_general_dialysis
        FROM e_traj t
        LEFT JOIN tx_agg a ON t.cohort_stay_id = a.cohort_stay_id
        LEFT JOIN io_agg io ON t.cohort_stay_id = io.cohort_stay_id
        """
    ).df()

    n_tot = len(mod_df)
    has_orig = mod_df["crrt_onset_hr"].notna()
    has_strict = mod_df["strict_crrt_onset_hr"].notna()
    has_akrt = mod_df["acute_krt_onset_hr"].notna()
    has_akrt_io = mod_df["acute_krt_incl_io_onset_hr"].notna()
    uf_only = mod_df["tx_uf_only_onset_hr"].notna() & ~has_akrt_io
    io_only = mod_df["io_dialysis_onset_hr"].notna() & ~has_akrt & mod_df["tx_uf_only_onset_hr"].isna()
    uf_or_nonspec_only = has_orig & ~has_akrt

    diff_strict = (mod_df["strict_crrt_onset_hr"] - mod_df["crrt_onset_hr"]).to_numpy(dtype=float)
    diff_akrt = (mod_df["acute_krt_onset_hr"] - mod_df["crrt_onset_hr"]).to_numpy(dtype=float)

    summary = {
        "n_cohort_with_traj_masked": mask_n(n_tot),
        "modality_decomposition": {
            "original_crrt_def_any_n_masked": mask_n(int(has_orig.sum())),
            "strict_crrt_explicit_cvvh_crrt_n_masked": mask_n(int(has_strict.sum())),
            "general_dialysis_in_treatment_n_masked": mask_n(int((mod_df["has_general_dialysis"] == 1).sum())),
            "definite_acute_krt_tx_crrt_or_dialysis_n_masked": mask_n(int(has_akrt.sum())),
            "acute_krt_including_io_dialysistotal_n_masked": mask_n(int(has_akrt_io.sum())),
            "ultrafiltration_only_n_masked": mask_n(int(uf_only.sum())),
            "io_dialysistotal_only_without_tx_string_n_masked": mask_n(int(io_only.sum())),
            "ultrafiltration_or_nonspecific_io_only_total_n_masked": mask_n(int(uf_or_nonspec_only.sum())),
            "filter_change_only_n_masked": 0,
            "onset_shift_hr_strict_crrt_minus_orig": med_iqr(diff_strict),
            "onset_shift_hr_acute_krt_minus_orig": med_iqr(diff_akrt),
        },
        "horizon_over_672h_and_make28": _horizon_and_make28_summary(mod_df),
    }
    return summary, mod_df


def _horizon_and_make28_summary(df: pd.DataFrame) -> dict[str, Any]:
    out_ep = {}
    for lbl, col in [
        ("original_crrt_def", "crrt_onset_hr"),
        ("strict_crrt", "strict_crrt_onset_hr"),
        ("definite_acute_krt", "acute_krt_onset_hr"),
    ]:
        hr = pd.to_numeric(df[col], errors="coerce")
        post48 = hr.notna() & (hr > 48.0)
        post72 = hr.notna() & (hr > 72.0)
        over672 = hr.notna() & (hr > 672.0)
        out_ep[lbl] = {
            "total_post48h_n_masked": mask_n(int(post48.sum())),
            "post48h_occurring_after_672h_n_masked": mask_n(int((post48 & over672).sum())),
            "total_post72h_n_masked": mask_n(int(post72.sum())),
            "post72h_occurring_after_672h_n_masked": mask_n(int((post72 & over672).sum())),
        }

    # MAKE-28 component breakdown (overall & 72h landmark)
    def _mk_block(sub: pd.DataFrame) -> dict[str, Any]:
        n = len(sub)
        d28 = (pd.to_numeric(sub["death_in_hosp_28d"], errors="coerce") == 1)
        krt_any = pd.to_numeric(sub["crrt_onset_hr"], errors="coerce").notna()
        krt_28 = krt_any & (pd.to_numeric(sub["crrt_onset_hr"], errors="coerce") <= 672.0)
        scr2x = (pd.to_numeric(sub["last_scr_ge_2x_baseline_flag"], errors="coerce") == 1)
        mk = (pd.to_numeric(sub["make28_in_hosp"], errors="coerce") == 1)
        mk_28_strict = d28 | krt_28 | scr2x
        n_mk = int(mk.sum())
        return {
            "n_cohort_masked": mask_n(n),
            "make28_orig_n_masked": mask_n(n_mk),
            "make28_orig_pct": round(100.0 * n_mk / max(1, n), 2),
            "make28_strict_krt_le_672h_n_masked": mask_n(int(mk_28_strict.sum())),
            "component_death_28d_n_masked": mask_n(int(d28.sum())),
            "component_death_28d_share_of_make28_pct": round(100.0 * int((mk & d28).sum()) / max(1, n_mk), 2),
            "component_krt_any_hosp_n_masked": mask_n(int(krt_any.sum())),
            "component_krt_le_672h_n_masked": mask_n(int(krt_28.sum())),
            "component_krt_any_share_of_make28_pct": round(100.0 * int((mk & krt_any).sum()) / max(1, n_mk), 2),
            "component_persistent_scr_2x_n_masked": mask_n(int(scr2x.sum())),
            "component_persistent_scr_2x_share_of_make28_pct": round(100.0 * int((mk & scr2x).sum()) / max(1, n_mk), 2),
            "non_death_renal_only_make28_n_masked": mask_n(int((mk & ~d28).sum())),
        }

    disch = pd.to_numeric(df["hosp_disch_hr_from_icu"], errors="coerce")
    death = pd.to_numeric(df["in_hosp_death_hr_from_icu"], errors="coerce")
    crrt = pd.to_numeric(df["crrt_onset_hr"], errors="coerce")
    lm72_mask = disch.notna() & (disch > 72.0) & (death.isna() | (death > 72.0)) & (crrt.isna() | (crrt > 72.0))

    return {
        "beyond_672h_krt_counts": out_ep,
        "make28_components_overall": _mk_block(df),
        "make28_components_72h_landmark": _mk_block(df[lm72_mask]),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "audit_round1"))
    args = ap.parse_args(argv)

    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect(":memory:")
    m_sum, m_df = audit_mimic(con, m_dir, proc / "mimic" / "cohort_with_traj.parquet")
    e_sum, e_df = audit_eicu(con, e_dir, proc / "eicu" / "cohort_with_traj.parquet")
    con.close()

    # Hand off to R in a secure 0700 temp directory for Fine-Gray competing-risk recalculation
    tmp = Path(tempfile.mkdtemp(prefix="audit01_handoff_"))
    os.chmod(tmp, stat.S_IRWXU)
    lm_res: dict[str, Any] = {}
    try:
        keep_cols = [
            "traj_class", "age_years", "gender", "baseline_ckd_flag", "non_renal_sofa_w0",
            "baseline_lactate_imputed", "lactate_missing_flag", "map_72h_mean_mmhg",
            "hosp_disch_hr_from_icu", "in_hosp_death_hr_from_icu", "death_in_hosp",
            "crrt_onset_hr", "strict_crrt_onset_hr", "acute_krt_onset_hr",
        ]
        m_df[[c for c in keep_cols if c in m_df.columns]].to_parquet(tmp / "mimic_audit01.parquet", index=False)
        e_df[[c for c in keep_cols if c in e_df.columns]].to_parquet(tmp / "eicu_audit01.parquet", index=False)
        lm_json = tmp / "lm_out.json"
        res = subprocess.run(
            [find_rscript(), str(R_HELPER), "--in-dir", str(tmp), "--out-json", str(lm_json)],
            cwd=REPO_ROOT, capture_output=True, text=True, check=False,
        )
        if res.returncode != 0:
            raise RuntimeError(f"audit_01_krt_landmark.R failed:\n{res.stderr[-2000:]}")
        lm_res = json.loads(lm_json.read_text(encoding="utf-8"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    payload = {
        "audit_id": "audit_01_krt_and_horizon",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "privacy_guard": {
            "individual_rows_exported": False,
            "extrema_excluded": True,
            "small_cell_threshold": SMALL_CELL,
        },
        "mimic_iv": m_sum,
        "eicu_crd": e_sum,
        "landmark_72h_purified_krt_fine_gray": lm_res,
    }
    out_path = outdir / "audit_01_krt_summary.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[Audit-01] Completed mode={args.mode} -> {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
