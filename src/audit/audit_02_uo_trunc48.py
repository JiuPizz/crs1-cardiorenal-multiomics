#!/usr/bin/env python3
"""Helper for Audit 2: Strictly truncate raw urine output records at t <= 48.0h
(prohibiting cross-48h back-allocation from t > 48h records) and export stay-level
strict-48h UO & KDIGO stage to a caller-managed temporary directory."""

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
    vals = dotenv_values(ef)
    m_raw, e_raw = vals.get("MIMIC_DIR"), vals.get("EICU_DIR")
    if not m_raw or not e_raw:
        raise ValueError(f"MIMIC_DIR / EICU_DIR missing in {ef}")
    m_dir = Path(m_raw) if Path(m_raw).is_absolute() else (REPO_ROOT / m_raw)
    e_dir = Path(e_raw) if Path(e_raw).is_absolute() else (REPO_ROOT / e_raw)
    if mode == "mock" and ("mimic-iv-3.1" in str(m_dir) or "eicu数据库" in str(e_dir)):
        raise RuntimeError("PRIVACY GUARD: mock mode refused real database directory.")
    return m_dir, e_dir


def compute_mimic_strict48(con: duckdb.DuckDBPyConnection, mimic_dir: Path, traj_pq: Path, out_pq: Path) -> None:
    for tbl in ("icustays", "outputevents"):
        fpath, fmt = _resolve_table_file(mimic_dir / "icu", tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "mimic_icu", tbl, fpath, fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE m_traj AS SELECT * FROM read_parquet('{pq_esc}');")
    out_esc = str(out_pq).replace("'", "''")
    con.execute(
        f"""
        COPY (
            WITH uo_raw AS (
                SELECT
                    t.cohort_stay_id,
                    t.weight_kg,
                    date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(oe.charttime AS TIMESTAMP)) / 60.0 AS chart_hr,
                    SUM(CASE WHEN CAST(oe.itemid AS INTEGER) = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
                             ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE)) END) AS uo_ml
                FROM m_traj t
                JOIN mimic_icu.icustays icu ON t.cohort_stay_id = icu.stay_id
                JOIN mimic_icu.outputevents oe ON t.cohort_stay_id = oe.stay_id
                WHERE CAST(oe.itemid AS INTEGER) IN (
                    226559, 226560, 226561, 226584, 226563, 226564, 226565, 226567, 226557, 226558,
                    227488, 227489, 226627, 226631
                )
                  AND CAST(oe.charttime AS TIMESTAMP) > CAST(icu.intime AS TIMESTAMP)
                  -- STRICT PHYSICAL 48h TRUNCATION: discard all records with charttime > intime + 48h
                  AND CAST(oe.charttime AS TIMESTAMP) <= LEAST(CAST(icu.outtime AS TIMESTAMP), CAST(icu.intime AS TIMESTAMP) + INTERVAL 48 HOUR)
                GROUP BY t.cohort_stay_id, t.weight_kg, CAST(icu.intime AS TIMESTAMP), CAST(oe.charttime AS TIMESTAMP)
            ),
            uo_spans AS (
                SELECT
                    cohort_stay_id, weight_kg,
                    CAST(FLOOR(COALESCE(LAG(chart_hr) OVER (PARTITION BY cohort_stay_id ORDER BY chart_hr ASC),
                                        GREATEST(0.0, chart_hr - 6.0))) AS INTEGER) AS start_hr_int,
                    CAST(GREATEST(1, CEIL(chart_hr)) AS INTEGER) AS end_hr_int,
                    GREATEST(0.0, uo_ml) AS uo_ml
                FROM uo_raw
            ),
            iv AS (
                SELECT
                    cohort_stay_id, weight_kg,
                    GREATEST(start_hr_int, end_hr_int - 12) AS start_hr_int,
                    LEAST(48, end_hr_int) AS end_hr_int,
                    uo_ml / GREATEST(1.0, CAST(LEAST(48, end_hr_int) - GREATEST(start_hr_int, end_hr_int - 12) AS DOUBLE)) AS hourly_uo_ml
                FROM uo_spans
                WHERE LEAST(48, end_hr_int) > GREATEST(start_hr_int, end_hr_int - 12)
            ),
            bounds AS (
                SELECT cohort_stay_id, MAX(weight_kg) AS weight_kg, MAX(end_hr_int) AS max_hr
                FROM iv GROUP BY cohort_stay_id
            ),
            grid AS (
                SELECT b.cohort_stay_id, b.weight_kg, gs.hr_int
                FROM bounds b CROSS JOIN generate_series(1, 48) AS gs(hr_int)
                WHERE gs.hr_int <= b.max_hr
            ),
            hr_uo AS (
                SELECT g.cohort_stay_id, g.weight_kg, g.hr_int, SUM(iv.hourly_uo_ml) AS uo_ml_hr
                FROM grid g
                LEFT JOIN iv ON g.cohort_stay_id = iv.cohort_stay_id AND g.hr_int > iv.start_hr_int AND g.hr_int <= iv.end_hr_int
                GROUP BY g.cohort_stay_id, g.weight_kg, g.hr_int
            ),
            roll AS (
                SELECT
                    cohort_stay_id, hr_int, uo_ml_hr,
                    CASE WHEN hr_int >= 6 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) = 6
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r6,
                    CASE WHEN hr_int >= 12 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) = 12
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r12,
                    CASE WHEN hr_int >= 24 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) = 24
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r24
                FROM hr_uo
            ),
            uo_agg AS (
                SELECT
                    cohort_stay_id,
                    SUM(uo_ml_hr) AS uo_48h_strict_ml,
                    MAX(CASE
                        WHEN r6 IS NULL AND r12 IS NULL AND r24 IS NULL THEN NULL
                        WHEN (r24 IS NOT NULL AND r24 < 0.3) OR (r12 IS NOT NULL AND r12 < 0.05) THEN 3
                        WHEN r12 IS NOT NULL AND r12 < 0.5 THEN 2
                        WHEN r6 IS NOT NULL AND r6 < 0.5 THEN 1
                        ELSE 0
                    END) AS uo_stage_48h_strict
                FROM roll
                GROUP BY cohort_stay_id
            )
            SELECT
                t.cohort_stay_id,
                u.uo_48h_strict_ml,
                u.uo_stage_48h_strict
            FROM m_traj t
            LEFT JOIN uo_agg u ON t.cohort_stay_id = u.cohort_stay_id
        ) TO '{out_esc}' (FORMAT PARQUET);
        """
    )


def compute_eicu_strict48(con: duckdb.DuckDBPyConnection, eicu_dir: Path, traj_pq: Path, out_pq: Path) -> None:
    fpath, fmt = _resolve_table_file(eicu_dir, "intakeOutput", required=True)
    assert fpath is not None and fmt is not None
    _create_source_view(con, "eicu", "intakeOutput", fpath, fmt)

    pq_esc = str(traj_pq).replace("'", "''")
    con.execute(f"CREATE OR REPLACE TEMP TABLE e_traj AS SELECT * FROM read_parquet('{pq_esc}');")
    out_esc = str(out_pq).replace("'", "''")
    con.execute(
        f"""
        COPY (
            WITH uo_raw AS (
                SELECT
                    t.cohort_stay_id,
                    t.weight_kg,
                    TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0 AS chart_hr,
                    SUM(GREATEST(0.0, COALESCE(TRY_CAST(io.cellvaluenumeric AS DOUBLE), 0.0))) AS uo_ml
                FROM e_traj t
                JOIN eicu.intakeOutput io ON t.cohort_stay_id = io.patientunitstayid
                WHERE (LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%' OR LOWER(COALESCE(io.cellpath, '')) LIKE '%urine%')
                  AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
                  -- STRICT PHYSICAL 48h TRUNCATION: discard all records with offset > 2880 min (48h)
                  AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= 2880.0
                GROUP BY t.cohort_stay_id, t.weight_kg, TRY_CAST(io.intakeoutputoffset AS DOUBLE)
            ),
            uo_spans AS (
                SELECT
                    cohort_stay_id, weight_kg,
                    CAST(FLOOR(COALESCE(LAG(chart_hr) OVER (PARTITION BY cohort_stay_id ORDER BY chart_hr ASC),
                                        GREATEST(0.0, chart_hr - 6.0))) AS INTEGER) AS start_hr_int,
                    CAST(GREATEST(1, CEIL(chart_hr)) AS INTEGER) AS end_hr_int,
                    GREATEST(0.0, uo_ml) AS uo_ml
                FROM uo_raw
            ),
            iv AS (
                SELECT
                    cohort_stay_id, weight_kg,
                    GREATEST(start_hr_int, end_hr_int - 12) AS start_hr_int,
                    LEAST(48, end_hr_int) AS end_hr_int,
                    uo_ml / GREATEST(1.0, CAST(LEAST(48, end_hr_int) - GREATEST(start_hr_int, end_hr_int - 12) AS DOUBLE)) AS hourly_uo_ml
                FROM uo_spans
                WHERE LEAST(48, end_hr_int) > GREATEST(start_hr_int, end_hr_int - 12)
            ),
            bounds AS (
                SELECT cohort_stay_id, MAX(weight_kg) AS weight_kg, MAX(end_hr_int) AS max_hr
                FROM iv GROUP BY cohort_stay_id
            ),
            grid AS (
                SELECT b.cohort_stay_id, b.weight_kg, gs.hr_int
                FROM bounds b CROSS JOIN generate_series(1, 48) AS gs(hr_int)
                WHERE gs.hr_int <= b.max_hr
            ),
            hr_uo AS (
                SELECT g.cohort_stay_id, g.weight_kg, g.hr_int, SUM(iv.hourly_uo_ml) AS uo_ml_hr
                FROM grid g
                LEFT JOIN iv ON g.cohort_stay_id = iv.cohort_stay_id AND g.hr_int > iv.start_hr_int AND g.hr_int <= iv.end_hr_int
                GROUP BY g.cohort_stay_id, g.weight_kg, g.hr_int
            ),
            roll AS (
                SELECT
                    cohort_stay_id, hr_int, uo_ml_hr,
                    CASE WHEN hr_int >= 6 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) = 6
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 5 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r6,
                    CASE WHEN hr_int >= 12 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) = 12
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 11 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r12,
                    CASE WHEN hr_int >= 24 AND COUNT(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) = 24
                         THEN AVG(uo_ml_hr) OVER (PARTITION BY cohort_stay_id ORDER BY hr_int ROWS BETWEEN 23 PRECEDING AND CURRENT ROW) / weight_kg ELSE NULL END AS r24
                FROM hr_uo
            ),
            uo_agg AS (
                SELECT
                    cohort_stay_id,
                    SUM(uo_ml_hr) AS uo_48h_strict_ml,
                    MAX(CASE
                        WHEN r6 IS NULL AND r12 IS NULL AND r24 IS NULL THEN NULL
                        WHEN (r24 IS NOT NULL AND r24 < 0.3) OR (r12 IS NOT NULL AND r12 < 0.05) THEN 3
                        WHEN r12 IS NOT NULL AND r12 < 0.5 THEN 2
                        WHEN r6 IS NOT NULL AND r6 < 0.5 THEN 1
                        ELSE 0
                    END) AS uo_stage_48h_strict
                FROM roll
                GROUP BY cohort_stay_id
            )
            SELECT
                t.cohort_stay_id,
                u.uo_48h_strict_ml,
                u.uo_stage_48h_strict
            FROM e_traj t
            LEFT JOIN uo_agg u ON t.cohort_stay_id = u.cohort_stay_id
        ) TO '{out_esc}' (FORMAT PARQUET);
        """
    )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()
    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect(":memory:")
    compute_mimic_strict48(con, m_dir, proc / "mimic" / "cohort_with_traj.parquet", out_dir / "mimic_strict48.parquet")
    compute_eicu_strict48(con, e_dir, proc / "eicu" / "cohort_with_traj.parquet", out_dir / "eicu_strict48.parquet")
    con.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
