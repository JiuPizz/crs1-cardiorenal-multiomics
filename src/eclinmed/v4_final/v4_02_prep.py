#!/usr/bin/env python3
"""v4_02 prep — raw-table alignment features for every 48-h-eligible `cohort_wide` stay (row-level output to a
caller-supplied 0700 temporary directory ONLY; never printed, never written to results/).

For ALL cohort_wide stays (with or without a 72-h trajectory):
  * eICU `hospitalid` mapped directly from raw `eicu.patient` + optional `eicu.hospital` (bed size & teaching)
    (guarantees zero NA hospitals/strata for no-trajectory stays);
  * unified locked definite acute KRT onset (identical v3 dictionary) + index-ICU-only KRT onset for every stay
    (never falls back to unpurified `crrt_onset_hr`);
  * <= 48 h real-time identifiability clues:
      eICU  : HF/CS diagnosis <= 2880 min (diagnosis, admissionDx, apacheadmissiondx), BNP/NT-proBNP <= 48 h,
              dobutamine/milrinone <= 48 h, cardiac/CVICU unittype;
      MIMIC : NT-proBNP (50963) <= 48 h, dobutamine/milrinone (221653/221986) <= 48 h, CCU/CVICU first_careunit
              (MIMIC diagnoses_icd has no admission timestamp and is discharge billing only).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import duckdb

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from src.eclinmed.v4_final.v4_common import (  # noqa: E402
    EICU_DEFINITE_KRT_SQL,
    MIMIC_DEFINITE_KRT_ITEMIDS,
    REPO_ROOT,
    make_logger,
    resolve_dirs,
)
from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

log = make_logger("v4_02-prep")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--cores", type=int, default=4)
    args = ap.parse_args()
    out_dir = Path(args.out_dir).resolve()
    if "private_hospital_data" in str(out_dir):
        raise RuntimeError("PRIVACY GUARD: refusing protected directory.")
    out_dir.mkdir(parents=True, exist_ok=True)
    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = REPO_ROOT / "data" / "processed" / args.mode

    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(args.cores, 8))};")
    for sub, tbl in [("icu", "icustays"), ("icu", "procedureevents"), ("icu", "inputevents"), ("hosp", "labevents")]:
        fp, fmt = _resolve_table_file(m_dir / sub, tbl, required=True)
        assert fp is not None and fmt is not None
        _create_source_view(con, f"mimic_{sub}", tbl, fp, fmt)
    for tbl in ("patient", "treatment", "diagnosis", "admissionDx", "lab", "infusionDrug"):
        fp, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fp is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fp, fmt)
    hp, hfmt = _resolve_table_file(e_dir, "hospital", required=False)
    has_hosp_tbl = hp is not None and hfmt is not None
    if has_hosp_tbl:
        assert hp is not None and hfmt is not None
        _create_source_view(con, "eicu", "hospital", hp, hfmt)

    m_w = str(proc / "mimic" / "cohort_wide.parquet").replace("'", "''")
    e_w = str(proc / "eicu" / "cohort_wide.parquet").replace("'", "''")
    defi = ",".join(str(i) for i in MIMIC_DEFINITE_KRT_ITEMIDS)

    log("MIMIC-IV: unified KRT onset + <=48 h identifiability clues for all cohort_wide stays")
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE m_b AS
        SELECT w.cohort_stay_id, icu.subject_id, CAST(icu.intime AS TIMESTAMP) AS intime,
               CAST(icu.outtime AS TIMESTAMP) AS outtime, LOWER(COALESCE(CAST(icu.first_careunit AS VARCHAR), '')) AS fcu
        FROM read_parquet('{m_w}') w JOIN mimic_icu.icustays icu ON w.cohort_stay_id = icu.stay_id;
    """)
    m_df = con.execute(f"""
        WITH pe AS (
            SELECT b.cohort_stay_id,
                   date_diff('minute', b.intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0 AS hr,
                   CASE WHEN CAST(pe.starttime AS TIMESTAMP) <= b.outtime THEN 1 ELSE 0 END AS in_icu
            FROM m_b b JOIN mimic_icu.procedureevents pe ON pe.stay_id = b.cohort_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN ({defi}) AND CAST(pe.starttime AS TIMESTAMP) > b.intime
        ),
        krt AS (
            SELECT cohort_stay_id, MIN(hr) AS v4_krt_onset_hr,
                   MIN(hr) FILTER (WHERE in_icu = 1) AS v4_icu_krt_onset_hr
            FROM pe GROUP BY cohort_stay_id
        ),
        bnp AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS bnp_le48
            FROM m_b b JOIN mimic_hosp.labevents le ON le.subject_id = b.subject_id
            WHERE CAST(le.itemid AS INTEGER) = 50963
              AND CAST(le.charttime AS TIMESTAMP) >= b.intime - INTERVAL 24 HOUR
              AND CAST(le.charttime AS TIMESTAMP) <= b.intime + INTERVAL 48 HOUR
        ),
        ino AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS inotrope_le48
            FROM m_b b JOIN mimic_icu.inputevents ie ON ie.stay_id = b.cohort_stay_id
            WHERE CAST(ie.itemid AS INTEGER) IN (221653, 221986)
              AND CAST(ie.starttime AS TIMESTAMP) <= b.intime + INTERVAL 48 HOUR
        )
        SELECT b.cohort_stay_id, k.v4_krt_onset_hr, k.v4_icu_krt_onset_hr,
               CAST(NULL AS DOUBLE) AS raw_hospitalid,
               CAST(NULL AS VARCHAR) AS raw_numbedscategory, CAST(NULL AS VARCHAR) AS raw_teachingstatus,
               0 AS hf_dx_le48,
               CASE WHEN b.fcu LIKE '%coronary%' OR b.fcu LIKE '%ccu%' OR b.fcu LIKE '%cardiac%' OR b.fcu LIKE '%cvicu%' THEN 1 ELSE 0 END AS cardiac_unit_flag,
               COALESCE(bn.bnp_le48, 0) AS bnp_le48, COALESCE(i.inotrope_le48, 0) AS inotrope_le48
        FROM m_b b LEFT JOIN krt k ON b.cohort_stay_id = k.cohort_stay_id
        LEFT JOIN bnp bn ON b.cohort_stay_id = bn.cohort_stay_id
        LEFT JOIN ino i ON b.cohort_stay_id = i.cohort_stay_id
    """).df()

    log("eICU-CRD: raw hospitalid, unified KRT onset + <=48 h identifiability clues for all cohort_wide stays")
    con.execute(f"CREATE OR REPLACE TEMP TABLE e_b AS SELECT cohort_stay_id FROM read_parquet('{e_w}');")
    hosp_join = ""
    bed_expr = "CAST(NULL AS VARCHAR)"
    tch_expr = "CAST(NULL AS VARCHAR)"
    if has_hosp_tbl:
        hcols = {r[0].lower(): r[0] for r in con.execute("DESCRIBE SELECT * FROM eicu.hospital").fetchall()}
        if "numbedscategory" in hcols:
            bed_expr = f"CAST(h.{hcols['numbedscategory']} AS VARCHAR)"
        if "teachingstatus" in hcols:
            tch_expr = f"CAST(h.{hcols['teachingstatus']} AS VARCHAR)"
        hosp_join = "LEFT JOIN eicu.hospital h ON CAST(p.hospitalid AS INTEGER) = CAST(h.hospitalid AS INTEGER)"

    e_df = con.execute(f"""
        WITH tx AS (
            SELECT b.cohort_stay_id, TRY_CAST(t.treatmentoffset AS DOUBLE) / 60.0 AS hr,
                   TRY_CAST(p.unitdischargeoffset AS DOUBLE) / 60.0 AS u_disch_hr,
                   LOWER(COALESCE(t.treatmentstring, '')) AS tstr
            FROM e_b b JOIN eicu.patient p ON p.patientunitstayid = b.cohort_stay_id
            JOIN eicu.treatment t ON t.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(t.treatmentoffset AS DOUBLE) > 0.0
        ),
        krt AS (
            SELECT cohort_stay_id,
                   MIN(hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL}) AS v4_krt_onset_hr,
                   MIN(hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL} AND (u_disch_hr IS NULL OR hr <= u_disch_hr)) AS v4_icu_krt_onset_hr
            FROM tx GROUP BY cohort_stay_id
        ),
        dx AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS hf_dx
            FROM e_b b JOIN eicu.diagnosis d ON d.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(d.diagnosisoffset AS DOUBLE) <= 2880.0
              AND (LOWER(COALESCE(d.diagnosisstring, '')) LIKE '%heart failure%'
                   OR LOWER(COALESCE(d.diagnosisstring, '')) LIKE '%cardiogenic shock%'
                   OR LOWER(COALESCE(d.diagnosisstring, '')) LIKE '%chf%'
                   OR LOWER(COALESCE(d.diagnosisstring, '')) LIKE '%cardiomyopathy%')
        ),
        adx AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS hf_adx
            FROM e_b b JOIN eicu.admissionDx a ON a.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(a.admitdxenteredoffset AS DOUBLE) <= 2880.0
              AND (LOWER(COALESCE(a.admitdxpath, '') || ' ' || COALESCE(a.admitdxname, '')) LIKE '%chf%'
                   OR LOWER(COALESCE(a.admitdxpath, '') || ' ' || COALESCE(a.admitdxname, '')) LIKE '%heart failure%'
                   OR LOWER(COALESCE(a.admitdxpath, '') || ' ' || COALESCE(a.admitdxname, '')) LIKE '%cardiogenic%'
                   OR LOWER(COALESCE(a.admitdxpath, '') || ' ' || COALESCE(a.admitdxname, '')) LIKE '%cardiomyopathy%')
        ),
        bnp AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS bnp_le48
            FROM e_b b JOIN eicu.lab l ON l.patientunitstayid = b.cohort_stay_id
            WHERE LOWER(COALESCE(l.labname, '')) LIKE '%bnp%'
              AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -1440.0 AND 2880.0
        ),
        ino AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS inotrope_le48
            FROM e_b b JOIN eicu.infusionDrug i ON i.patientunitstayid = b.cohort_stay_id
            WHERE (LOWER(COALESCE(i.drugname, '')) LIKE '%dobutamine%' OR LOWER(COALESCE(i.drugname, '')) LIKE '%milrinone%')
              AND TRY_CAST(i.infusionoffset AS DOUBLE) <= 2880.0
        )
        SELECT b.cohort_stay_id, k.v4_krt_onset_hr, k.v4_icu_krt_onset_hr,
               CAST(p.hospitalid AS DOUBLE) AS raw_hospitalid,
               {bed_expr} AS raw_numbedscategory, {tch_expr} AS raw_teachingstatus,
               CASE WHEN dx.hf_dx = 1 OR adx.hf_adx = 1
                         OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%chf%'
                         OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%heart failure%'
                         OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%cardiogenic%' THEN 1 ELSE 0 END AS hf_dx_le48,
               CASE WHEN LOWER(COALESCE(CAST(p.unittype AS VARCHAR), '')) LIKE '%ccu%'
                         OR LOWER(COALESCE(CAST(p.unittype AS VARCHAR), '')) LIKE '%cardiac%'
                         OR LOWER(COALESCE(CAST(p.unittype AS VARCHAR), '')) LIKE '%cticu%'
                         OR LOWER(COALESCE(CAST(p.unittype AS VARCHAR), '')) LIKE '%csicu%' THEN 1 ELSE 0 END AS cardiac_unit_flag,
               COALESCE(bn.bnp_le48, 0) AS bnp_le48, COALESCE(i.inotrope_le48, 0) AS inotrope_le48
        FROM e_b b
        LEFT JOIN eicu.patient p ON p.patientunitstayid = b.cohort_stay_id
        {hosp_join}
        LEFT JOIN krt k ON b.cohort_stay_id = k.cohort_stay_id
        LEFT JOIN dx ON b.cohort_stay_id = dx.cohort_stay_id
        LEFT JOIN adx ON b.cohort_stay_id = adx.cohort_stay_id
        LEFT JOIN bnp bn ON b.cohort_stay_id = bn.cohort_stay_id
        LEFT JOIN ino i ON b.cohort_stay_id = i.cohort_stay_id
    """).df()
    con.close()
    m_df.to_parquet(out_dir / "v4_02_prep_mimic.parquet", index=False)
    e_df.to_parquet(out_dir / "v4_02_prep_eicu.parquet", index=False)
    log(f"Wrote prep tables to temp dir (MIMIC N={len(m_df)}, eICU N={len(e_df)}, eicu.hospital={has_hosp_tbl})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
