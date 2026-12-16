#!/usr/bin/env python3
"""Shared read-only DuckDB prep helper for Round-2 audits (Audits 4 & 5).

Extracts ONLY:
  1. mimic_krt.parquet: cohort_stay_id, acute_krt_onset_hr (definite acute KRT:
     CRRT 225802/225803/225809 + IHD 225441 + PD 225805, starttime > intime)
  2. eicu_krt_hosp.parquet: cohort_stay_id, hospitalid, acute_krt_onset_hr
     (definite acute KRT: explicit CRRT or general dialysis in treatment, offset > 0)

Writes only to a caller-supplied 0700 temp directory that the caller deletes on exit.
Never prints patient IDs, timestamps, or clinical extrema.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import duckdb
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402


def resolve_dirs(mode: str, env_file: Path | None) -> tuple[Path, Path]:
    ef = env_file or (REPO_ROOT / (".env.mock" if mode == "mock" else ".env"))
    if not ef.is_file():
        raise FileNotFoundError(f"Env file not found: {ef}")
    vals = dotenv_values(ef)
    m_raw, e_raw = vals.get("MIMIC_DIR"), vals.get("EICU_DIR")
    if not m_raw or not e_raw:
        raise ValueError(f"MIMIC_DIR / EICU_DIR missing in {ef}")
    m_dir = Path(m_raw) if Path(m_raw).is_absolute() else (REPO_ROOT / m_raw)
    e_dir = Path(e_raw) if Path(e_raw).is_absolute() else (REPO_ROOT / e_raw)
    if mode == "mock" and ("mimic-iv-3.1" in str(m_dir) or "eicu数据库" in str(e_dir)):
        raise RuntimeError("PRIVACY GUARD: mock mode refused real database directory.")
    return m_dir, e_dir


def main() -> int:
    ap = argparse.ArgumentParser(description="Round-2 read-only DuckDB KRT & hospitalid prep.")
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--tmp-dir", required=True, help="Caller-managed 0700 temp dir.")
    ap.add_argument("--env-file", default=None)
    args = ap.parse_args()

    tmp_dir = Path(args.tmp_dir).resolve()
    tmp_dir.mkdir(parents=True, exist_ok=True)
    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    m_pq = REPO_ROOT / "data" / "processed" / args.mode / "mimic" / "cohort_with_traj.parquet"
    e_pq = REPO_ROOT / "data" / "processed" / args.mode / "eicu" / "cohort_with_traj.parquet"

    con = duckdb.connect(database=":memory:")
    con.execute("PRAGMA threads=4;")

    # --- MIMIC-IV definite acute KRT ---
    for tbl in ("icustays", "procedureevents"):
        fpath, fmt = _resolve_table_file(m_dir / "icu", tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "mimic_icu", tbl, fpath, fmt)
    m_esc = str(m_pq).replace("'", "''")
    m_out = str(tmp_dir / "mimic_krt.parquet").replace("'", "''")
    con.execute(
        f"""
        COPY (
            WITH m_traj AS (SELECT cohort_stay_id FROM read_parquet('{m_esc}')),
            pe_post AS (
                SELECT
                    t.cohort_stay_id,
                    ROUND(date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(pe.starttime AS TIMESTAMP)) / 60.0, 3) AS onset_hr
                FROM m_traj t
                JOIN mimic_icu.icustays icu ON t.cohort_stay_id = icu.stay_id
                JOIN mimic_icu.procedureevents pe ON t.cohort_stay_id = pe.stay_id
                WHERE CAST(pe.itemid AS INTEGER) IN (225802, 225803, 225809, 225441, 225805)
                  AND CAST(pe.starttime AS TIMESTAMP) > CAST(icu.intime AS TIMESTAMP)
            ),
            agg AS (
                SELECT cohort_stay_id, MIN(onset_hr) AS acute_krt_onset_hr
                FROM pe_post
                GROUP BY cohort_stay_id
            )
            SELECT t.cohort_stay_id, a.acute_krt_onset_hr
            FROM m_traj t
            LEFT JOIN agg a ON t.cohort_stay_id = a.cohort_stay_id
        ) TO '{m_out}' (FORMAT PARQUET);
        """
    )

    # --- eICU-CRD hospitalid + definite acute KRT ---
    for tbl in ("patient", "treatment"):
        fpath, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)
    e_esc = str(e_pq).replace("'", "''")
    e_out = str(tmp_dir / "eicu_krt_hosp.parquet").replace("'", "''")
    con.execute(
        f"""
        COPY (
            WITH e_traj AS (SELECT cohort_stay_id FROM read_parquet('{e_esc}')),
            tx_post AS (
                SELECT
                    t.cohort_stay_id,
                    ROUND(TRY_CAST(tx.treatmentoffset AS DOUBLE) / 60.0, 3) AS onset_hr
                FROM e_traj t
                JOIN eicu.treatment tx ON t.cohort_stay_id = tx.patientunitstayid
                WHERE TRY_CAST(tx.treatmentoffset AS DOUBLE) > 0.0
                  AND (
                      LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%crrt%'
                      OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%cvvh%'
                      OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous renal%'
                      OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%continuous venovenous%'
                      OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%scuf%'
                      OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%sled%'
                      OR (
                          (
                              LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%dialysis%'
                              OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%hemodialysis%'
                              OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%peritoneal dialysis%'
                              OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%renal replacement%'
                          )
                          AND LOWER(COALESCE(tx.treatmentstring, '')) NOT LIKE '%ultrafiltration%'
                      )
                  )
            ),
            agg AS (
                SELECT cohort_stay_id, MIN(onset_hr) AS acute_krt_onset_hr
                FROM tx_post
                GROUP BY cohort_stay_id
            )
            SELECT
                t.cohort_stay_id,
                CAST(p.hospitalid AS INTEGER) AS hospitalid,
                a.acute_krt_onset_hr
            FROM e_traj t
            LEFT JOIN eicu.patient p ON t.cohort_stay_id = p.patientunitstayid
            LEFT JOIN agg a ON t.cohort_stay_id = a.cohort_stay_id
        ) TO '{e_out}' (FORMAT PARQUET);
        """
    )

    con.close()
    print(f"[Audit-R2-Prep] Prepared KRT & hospitalid tables (mode={args.mode})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
