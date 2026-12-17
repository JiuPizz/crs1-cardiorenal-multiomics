#!/usr/bin/env python3
"""v4_01 — Observation-boundary anchoring, strict t <= 72 h KDIGO rebuild and 72-h raw-marker benchmark.

Read-only aggregate audit (MIMIC-IV + eICU-CRD). Never modifies v3_unified or earlier scripts; it re-reads the
locked v3 single-source-of-truth parquets plus raw tables through DuckDB views (paths from `.env` / `.env.mock`).

Part 1  KRT capture boundary: index ICU vs later ICU stays of the same hospitalisation (MIMIC hadm_id /
        eICU patientHealthSystemStayID, time-aligned & de-duplicated) + MIMIC hospital ICD-PCS/ICD-9 dialysis codes.
        Locks two parallel 72-h risk sets with hospital counts computed directly from the analysis table:
          A  strictly observable: still in index ICU at 72 h, no definite KRT <= 72 h; outcome = first in-ICU
             definite KRT <= 672 h; ICU death and alive ICU discharge are competing events.
          B  hospital-wide: alive in hospital at 72 h, no definite KRT <= 72 h (extended capture); index-capture vs
             extended-capture outcomes; strict CRRT re-evaluated on the SAME locked set B.
Part 2  Strict physical truncation (t <= 72.0 h) KDIGO rebuild from raw SCr + UO + <= 72 h weight only; zero dialysis
        triggers; evidenced stage 0 vs not assessable; pathway decomposition, persistence, baseline-source audit,
        strict anuria and SCr-only sensitivities. Within-stage CIF/ARD bootstraps are delegated to v4_01_kdigo72_reg.R.
Part 3  72-h model benchmark (fit MIMIC, frozen to eICU) and renal-composite timing/overlap audit (R helper).

Outputs ONLY masked aggregates to results/v4_final/v4_01_boundary_kdigo72_bench.json. Row-level intermediates live
in a 0700 temporary directory that is destroyed before exit.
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

import duckdb
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from src.eclinmed.v4_final.v4_common import (  # noqa: E402
    EICU_DEFINITE_KRT_SQL,
    EICU_STRICT_CRRT_SQL,
    HORIZON_HR,
    MIMIC_DEFINITE_KRT_ITEMIDS,
    MIMIC_DIALYSIS_ICD,
    MIMIC_STRICT_CRRT_ITEMIDS,
    MIMIC_UO_ITEMIDS,
    REPO_ROOT,
    SMALL_CELL,
    assert_no_forbidden_keys,
    baseline_scr,
    combine_kdigo,
    crosstab_masked,
    find_rscript,
    make_logger,
    mask_n,
    med_iqr,
    pct_safe,
    resolve_dirs,
    scr_channel,
    uo_channel,
)
from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

log = make_logger("v4_01")
R_HELPER = REPO_ROOT / "src" / "eclinmed" / "v4_final" / "v4_01_kdigo72_reg.R"
KD_LEVELS = ["0", "1", "2", "3", "not_assessable"]
CLS_LEVELS = ["1", "2", "3"]


def _ints(seq: tuple[int, ...]) -> str:
    return ",".join(str(int(x)) for x in seq)


def _strs(seq: tuple[str, ...]) -> str:
    return ",".join("'" + s + "'" for s in seq)


# ----------------------------------------------------------------------------------------------
# Raw extraction (all filtering in DuckDB SQL; never full-loads chartevents / labevents)
# ----------------------------------------------------------------------------------------------
def extract_mimic_raw(con: duckdb.DuckDBPyConnection, m_dir: Path, locked: pd.DataFrame) -> dict[str, pd.DataFrame]:
    log("MIMIC-IV: registering raw views (icustays, procedureevents, outputevents, chartevents, inputevents, labevents, admissions, procedures_icd)")
    for sub, tbl in [("icu", "icustays"), ("icu", "procedureevents"), ("icu", "outputevents"), ("icu", "chartevents"),
                     ("icu", "inputevents"), ("hosp", "labevents"), ("hosp", "admissions"), ("hosp", "procedures_icd")]:
        fpath, fmt = _resolve_table_file(m_dir / sub, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, f"mimic_{sub}", tbl, fpath, fmt)
    con.register("m_lock_df", locked[["cohort_stay_id", "gender"]])
    con.execute("""
        CREATE OR REPLACE TEMP TABLE m_base AS
        SELECT l.cohort_stay_id, icu.subject_id, icu.hadm_id, UPPER(CAST(l.gender AS VARCHAR)) AS gender,
               CAST(icu.intime AS TIMESTAMP) AS intime, CAST(icu.outtime AS TIMESTAMP) AS outtime
        FROM m_lock_df l JOIN mimic_icu.icustays icu ON l.cohort_stay_id = icu.stay_id;
    """)
    defi, strict = _ints(MIMIC_DEFINITE_KRT_ITEMIDS), _ints(MIMIC_STRICT_CRRT_ITEMIDS)

    krt = con.execute(f"""
        WITH later AS (
            SELECT b.cohort_stay_id, o.stay_id AS later_stay_id
            FROM m_base b JOIN mimic_icu.icustays o
              ON o.hadm_id = b.hadm_id AND o.stay_id <> b.cohort_stay_id AND CAST(o.intime AS TIMESTAMP) > b.intime
        ),
        pe_later AS (
            SELECT l.cohort_stay_id, CAST(pe.itemid AS INTEGER) AS itemid,
                   date_diff('minute', b.intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0 AS onset_hr
            FROM later l JOIN m_base b ON l.cohort_stay_id = b.cohort_stay_id
            JOIN mimic_icu.procedureevents pe ON pe.stay_id = l.later_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN ({defi})
        ),
        pe_idx AS (
            SELECT b.cohort_stay_id, CAST(pe.itemid AS INTEGER) AS itemid,
                   date_diff('minute', b.intime, CAST(pe.starttime AS TIMESTAMP)) / 60.0 AS onset_hr,
                   CASE WHEN CAST(pe.starttime AS TIMESTAMP) <= b.outtime THEN 1 ELSE 0 END AS in_icu
            FROM m_base b JOIN mimic_icu.procedureevents pe ON pe.stay_id = b.cohort_stay_id
            WHERE CAST(pe.itemid AS INTEGER) IN ({defi}) AND CAST(pe.starttime AS TIMESTAMP) > b.intime
        ),
        icd AS (
            SELECT b.cohort_stay_id,
                   date_diff('minute', b.intime, CAST(pi.chartdate AS TIMESTAMP)) / 60.0 + 12.0 AS icd_mid_hr,
                   CASE WHEN CAST(pi.chartdate AS DATE) > CAST(b.outtime AS DATE) THEN 1 ELSE 0 END AS after_index_icu_date
            FROM m_base b JOIN mimic_hosp.procedures_icd pi ON pi.hadm_id = b.hadm_id
            WHERE REPLACE(CAST(pi.icd_code AS VARCHAR), '.', '') IN ({_strs(MIMIC_DIALYSIS_ICD)})
        ),
        n_later AS (SELECT cohort_stay_id, COUNT(*) AS n_later_icu FROM later GROUP BY cohort_stay_id)
        SELECT b.cohort_stay_id,
               COALESCE(nl.n_later_icu, 0) AS n_later_icu,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id) AS krt_idx_hr,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.in_icu = 1) AS krt_icu_hr,
               (SELECT MIN(onset_hr) FROM pe_idx p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.itemid IN ({strict})) AS crrt_idx_hr,
               (SELECT MIN(onset_hr) FROM pe_later p WHERE p.cohort_stay_id = b.cohort_stay_id) AS krt_later_hr,
               (SELECT MIN(onset_hr) FROM pe_later p WHERE p.cohort_stay_id = b.cohort_stay_id AND p.itemid IN ({strict})) AS crrt_later_hr,
               (SELECT MIN(icd_mid_hr) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id AND i.after_index_icu_date = 1) AS icd_after_icu_hr,
               (SELECT COUNT(*) FROM icd i WHERE i.cohort_stay_id = b.cohort_stay_id) AS n_icd_dialysis_codes
        FROM m_base b LEFT JOIN n_later nl ON b.cohort_stay_id = nl.cohort_stay_id
    """).df()

    scr = con.execute("""
        SELECT b.cohort_stay_id,
               date_diff('minute', b.intime, CAST(le.charttime AS TIMESTAMP)) / 60.0 AS t,
               TRY_CAST(le.valuenum AS DOUBLE) AS v
        FROM m_base b JOIN mimic_hosp.labevents le ON le.subject_id = b.subject_id
        WHERE CAST(le.itemid AS INTEGER) = 50912
          AND TRY_CAST(le.valuenum AS DOUBLE) BETWEEN 0.1 AND 25.0
          AND CAST(le.charttime AS TIMESTAMP) >= b.intime - INTERVAL 7 DAY
          AND CAST(le.charttime AS TIMESTAMP) <= b.intime + INTERVAL 672 HOUR
          AND (CAST(le.charttime AS TIMESTAMP) <= b.intime OR le.hadm_id IS NULL OR le.hadm_id = b.hadm_id)
    """).df()

    uo = con.execute(f"""
        SELECT b.cohort_stay_id,
               GREATEST(0.01, date_diff('minute', b.intime, CAST(oe.charttime AS TIMESTAMP)) / 60.0) AS t,
               SUM(CASE WHEN CAST(oe.itemid AS INTEGER) = 227488 THEN -1.0 * GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE))
                        ELSE GREATEST(0.0, TRY_CAST(oe.value AS DOUBLE)) END) AS ml
        FROM m_base b JOIN mimic_icu.outputevents oe ON oe.stay_id = b.cohort_stay_id
        WHERE CAST(oe.itemid AS INTEGER) IN ({_ints(MIMIC_UO_ITEMIDS)})
          AND TRY_CAST(oe.value AS DOUBLE) BETWEEN 0.0 AND 5000.0
          AND CAST(oe.charttime AS TIMESTAMP) > b.intime
          AND CAST(oe.charttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
        GROUP BY b.cohort_stay_id, CAST(oe.charttime AS TIMESTAMP), b.intime
    """).df()

    wt = con.execute("""
        WITH c AS (
            SELECT b.cohort_stay_id, TRY_CAST(ce.valuenum AS DOUBLE) AS w, 1 AS prio, CAST(ce.charttime AS TIMESTAMP) AS ts
            FROM m_base b JOIN mimic_icu.chartevents ce ON ce.stay_id = b.cohort_stay_id
            WHERE CAST(ce.itemid AS INTEGER) IN (226512, 224639)
              AND TRY_CAST(ce.valuenum AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND CAST(ce.charttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
            UNION ALL
            SELECT b.cohort_stay_id, TRY_CAST(ie.patientweight AS DOUBLE) AS w, 2 AS prio, CAST(ie.starttime AS TIMESTAMP) AS ts
            FROM m_base b JOIN mimic_icu.inputevents ie ON ie.stay_id = b.cohort_stay_id
            WHERE TRY_CAST(ie.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND CAST(ie.starttime AS TIMESTAMP) <= b.intime + INTERVAL 72 HOUR
        ),
        pick AS (
            SELECT cohort_stay_id, w, prio,
                   ROW_NUMBER() OVER (PARTITION BY cohort_stay_id ORDER BY prio ASC, ts ASC) AS rn
            FROM c
        )
        SELECT b.cohort_stay_id,
               COALESCE(p.w, CASE WHEN b.gender = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg,
               CASE WHEN p.prio = 1 THEN 'chartevents_le72h' WHEN p.prio = 2 THEN 'inputevents_le72h' ELSE 'gender_default' END AS weight_source
        FROM m_base b LEFT JOIN (SELECT * FROM pick WHERE rn = 1) p ON b.cohort_stay_id = p.cohort_stay_id
    """).df()
    return {"krt": krt, "scr": scr, "uo": uo, "wt": wt}


def extract_eicu_raw(con: duckdb.DuckDBPyConnection, e_dir: Path, locked: pd.DataFrame) -> dict[str, pd.DataFrame]:
    log("eICU-CRD: registering raw views (patient, treatment, lab, intakeOutput, infusionDrug)")
    for tbl in ("patient", "treatment", "lab", "intakeOutput", "infusionDrug"):
        fpath, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)
    con.register("e_lock_df", locked[["cohort_stay_id", "gender"]])
    con.execute("""
        CREATE OR REPLACE TEMP TABLE e_base AS
        SELECT l.cohort_stay_id, UPPER(CAST(l.gender AS VARCHAR)) AS gender,
               p.patienthealthsystemstayid AS phss,
               TRY_CAST(p.hospitaladmitoffset AS DOUBLE) AS hadm_off,
               TRY_CAST(p.unitdischargeoffset AS DOUBLE) AS unit_disch_off,
               CAST(p.hospitalid AS INTEGER) AS raw_hospital,
               TRY_CAST(p.admissionweight AS DOUBLE) AS adm_wt
        FROM e_lock_df l JOIN eicu.patient p ON l.cohort_stay_id = p.patientunitstayid;
    """)
    krt = con.execute(f"""
        WITH later AS (
            SELECT b.cohort_stay_id, o.patientunitstayid AS later_id,
                   b.hadm_off - TRY_CAST(o.hospitaladmitoffset AS DOUBLE) AS rel_admit_min
            FROM e_base b JOIN eicu.patient o
              ON o.patienthealthsystemstayid = b.phss AND o.patientunitstayid <> b.cohort_stay_id
            WHERE b.hadm_off - TRY_CAST(o.hospitaladmitoffset AS DOUBLE) > 0
        ),
        tx_later AS (
            SELECT l.cohort_stay_id,
                   (TRY_CAST(t.treatmentoffset AS DOUBLE) + l.rel_admit_min) / 60.0 AS onset_hr,
                   LOWER(COALESCE(t.treatmentstring, '')) AS tstr
            FROM later l JOIN eicu.treatment t ON t.patientunitstayid = l.later_id
            WHERE TRY_CAST(t.treatmentoffset AS DOUBLE) IS NOT NULL
        ),
        tx_idx AS (
            SELECT b.cohort_stay_id, TRY_CAST(t.treatmentoffset AS DOUBLE) / 60.0 AS onset_hr,
                   CASE WHEN b.unit_disch_off IS NULL OR TRY_CAST(t.treatmentoffset AS DOUBLE) <= b.unit_disch_off THEN 1 ELSE 0 END AS in_icu,
                   LOWER(COALESCE(t.treatmentstring, '')) AS tstr
            FROM e_base b JOIN eicu.treatment t ON t.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(t.treatmentoffset AS DOUBLE) > 0.0
        ),
        agg_idx AS (
            SELECT cohort_stay_id,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL}) AS krt_idx_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL} AND in_icu = 1) AS krt_icu_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_STRICT_CRRT_SQL}) AS crrt_idx_hr
            FROM tx_idx GROUP BY cohort_stay_id
        ),
        agg_later AS (
            SELECT cohort_stay_id,
                   MIN(onset_hr) FILTER (WHERE {EICU_DEFINITE_KRT_SQL} AND onset_hr > 0) AS krt_later_hr,
                   MIN(onset_hr) FILTER (WHERE {EICU_STRICT_CRRT_SQL} AND onset_hr > 0) AS crrt_later_hr
            FROM tx_later GROUP BY cohort_stay_id
        ),
        n_later AS (SELECT cohort_stay_id, COUNT(*) AS n_later_icu FROM later GROUP BY cohort_stay_id)
        SELECT b.cohort_stay_id, b.raw_hospital, COALESCE(nl.n_later_icu, 0) AS n_later_icu,
               ai.krt_idx_hr, ai.krt_icu_hr, ai.crrt_idx_hr, al.krt_later_hr, al.crrt_later_hr,
               CAST(NULL AS DOUBLE) AS icd_after_icu_hr, 0 AS n_icd_dialysis_codes
        FROM e_base b
        LEFT JOIN agg_idx ai ON b.cohort_stay_id = ai.cohort_stay_id
        LEFT JOIN agg_later al ON b.cohort_stay_id = al.cohort_stay_id
        LEFT JOIN n_later nl ON b.cohort_stay_id = nl.cohort_stay_id
    """).df()

    scr = con.execute("""
        SELECT b.cohort_stay_id, TRY_CAST(l.labresultoffset AS DOUBLE) / 60.0 AS t, TRY_CAST(l.labresult AS DOUBLE) AS v
        FROM e_base b JOIN eicu.lab l ON l.patientunitstayid = b.cohort_stay_id
        WHERE LOWER(TRIM(COALESCE(l.labname, ''))) = 'creatinine'
          AND TRY_CAST(l.labresult AS DOUBLE) BETWEEN 0.1 AND 25.0
          AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -10080.0 AND 40320.0
    """).df()

    uo = con.execute("""
        SELECT b.cohort_stay_id, GREATEST(0.01, TRY_CAST(io.intakeoutputoffset AS DOUBLE) / 60.0) AS t,
               SUM(GREATEST(0.0, TRY_CAST(io.cellvaluenumeric AS DOUBLE))) AS ml
        FROM e_base b JOIN eicu.intakeOutput io ON io.patientunitstayid = b.cohort_stay_id
        WHERE (LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
               OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
               OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%')
          AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) BETWEEN 0.0 AND 5000.0
          AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
          AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) <= 4320.0
        GROUP BY b.cohort_stay_id, TRY_CAST(io.intakeoutputoffset AS DOUBLE)
    """).df()

    wt = con.execute("""
        WITH inf AS (
            SELECT b.cohort_stay_id, AVG(TRY_CAST(i.patientweight AS DOUBLE)) AS w
            FROM e_base b JOIN eicu.infusionDrug i ON i.patientunitstayid = b.cohort_stay_id
            WHERE TRY_CAST(i.patientweight AS DOUBLE) BETWEEN 25.0 AND 300.0
              AND TRY_CAST(i.infusionoffset AS DOUBLE) <= 4320.0
            GROUP BY b.cohort_stay_id
        )
        SELECT b.cohort_stay_id,
               COALESCE(CASE WHEN b.adm_wt BETWEEN 25.0 AND 300.0 THEN b.adm_wt END, inf.w,
                        CASE WHEN b.gender = 'M' THEN 78.0 ELSE 66.0 END) AS weight_kg,
               CASE WHEN b.adm_wt BETWEEN 25.0 AND 300.0 THEN 'admissionweight'
                    WHEN inf.w IS NOT NULL THEN 'infusiondrug_le72h' ELSE 'gender_default' END AS weight_source
        FROM e_base b LEFT JOIN inf ON b.cohort_stay_id = inf.cohort_stay_id
    """).df()
    return {"krt": krt, "scr": scr, "uo": uo, "wt": wt}


# ----------------------------------------------------------------------------------------------
# Per-stay strict KDIGO derivation (in memory only)
# ----------------------------------------------------------------------------------------------
def _group_arrays(df: pd.DataFrame, cols: tuple[str, str]) -> dict[Any, tuple[np.ndarray, np.ndarray]]:
    if df.empty:
        return {}
    d = df.dropna(subset=list(cols)).sort_values(["cohort_stay_id", cols[0]], kind="mergesort")
    out: dict[Any, tuple[np.ndarray, np.ndarray]] = {}
    for sid, g in d.groupby("cohort_stay_id", sort=False):
        out[sid] = (g[cols[0]].to_numpy(dtype=float), g[cols[1]].to_numpy(dtype=float))
    return out


def derive_strict_kdigo(lock: pd.DataFrame, raw: dict[str, pd.DataFrame], hosp_end: pd.Series, tag: str) -> pd.DataFrame:
    scr_g = _group_arrays(raw["scr"], ("t", "v"))
    uo_g = _group_arrays(raw["uo"], ("t", "ml"))
    wt = raw["wt"].set_index("cohort_stay_id")
    rows = []
    empty = (np.array([], dtype=float), np.array([], dtype=float))
    ids = lock["cohort_stay_id"].to_numpy()
    he = hosp_end.to_numpy(dtype=float)
    for i, sid in enumerate(ids):
        if i and i % 2000 == 0:
            log(f"{tag}: strict KDIGO derivation progress {i}/{len(ids)}")
        st, sv = scr_g.get(sid, empty)
        # Hospital-stay bound for post-ICU SCr (never read post-discharge outpatient values)
        bound = min(HORIZON_HR, he[i]) if np.isfinite(he[i]) else HORIZON_HR
        keep = (st <= 0.0) | (st <= bound)
        st, sv = st[keep], sv[keep]
        base, src = baseline_scr(st, sv)
        sc = scr_channel(st, sv, base, 72.0)
        ut, um = uo_g.get(sid, empty)
        k72 = ut <= 72.0
        w = float(wt.loc[sid, "weight_kg"]) if sid in wt.index else float("nan")
        uc = uo_channel(ut[k72], um[k72], w, 72)
        kd = combine_kdigo(sc, uc)
        post = (st > 72.0) & (st <= bound)
        post_any = (st > 0.0) & (st <= bound)
        last_t = float(st[post_any][-1]) if post_any.any() else np.nan
        last_v = float(sv[post_any][-1]) if post_any.any() else np.nan
        rows.append({
            "cohort_stay_id": sid, "base_scr_strict": base, "baseline_src_strict": src,
            "scr72_last": sc["scr_last_val"], "scr72_t_last": sc["scr_t_last"], "scr_eval": sc["scr_eval"],
            "uo_eval": uc["uo_eval"], "uo72_rate_mean": uc["uo_rate_mean"], "uo72_total_ml": uc["uo_total_ml"],
            "uo_hours_covered": uc["uo_hours_covered"], "uo_anuria_proxy": uc["uo_anuria_proxy_lt005"],
            "uo_anuria_exact_zero": uc["uo_anuria_exact_zero_12h"], "weight_kg_le72": w,
            "weight_source": str(wt.loc[sid, "weight_source"]) if sid in wt.index else "missing",
            "n_scr_post72": int(post.sum()), "last_scr_t": last_t, "last_scr_v": last_v, **kd,
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------
# Risk sets
# ----------------------------------------------------------------------------------------------
def _cr(lm: float, ev: pd.Series, comps: list[pd.Series], at_risk: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    t1 = ev.where(ev.notna() & (ev > lm) & (ev <= HORIZON_HR), np.inf).to_numpy(dtype=float)
    tc = np.full(len(ev), np.inf)
    for c in comps:
        cc = c.where(c.notna() & (c > lm) & (c <= HORIZON_HR), np.inf).to_numpy(dtype=float)
        tc = np.minimum(tc, cc)
    tend = np.minimum(np.minimum(t1, tc), HORIZON_HR)
    stt = np.where((t1 <= tc) & np.isfinite(t1), 1, np.where(np.isfinite(tc), 2, 0))
    tm = np.maximum(0.05, tend - lm)
    ar = at_risk.to_numpy(dtype=bool)
    return np.where(ar, tm, np.nan), np.where(ar, stt, -1)


def build_risk_sets(d: pd.DataFrame) -> pd.DataFrame:
    out = d.copy()
    icu_los = pd.to_numeric(out["icu_los_hours"], errors="coerce")
    dflag = pd.to_numeric(out["death_in_hosp"], errors="coerce").fillna(0).astype(int)
    t_death = pd.to_numeric(out["in_hosp_death_hr_from_icu"], errors="coerce").where(dflag == 1)
    eff_disch = pd.to_numeric(out["v3_eff_disch_hr"], errors="coerce")
    alive_disch = eff_disch.where(dflag == 0)
    icu_death = t_death.where(t_death.notna() & (t_death <= icu_los + 1.0))
    icu_alive_exit = icu_los.where(icu_death.isna())
    krt_idx = pd.to_numeric(out["krt_idx_hr"], errors="coerce")
    krt_icu = pd.to_numeric(out["krt_icu_hr"], errors="coerce")
    krt_later = pd.to_numeric(out["krt_later_hr"], errors="coerce")
    icd_post = pd.to_numeric(out["icd_after_icu_hr"], errors="coerce")
    crrt_ext = pd.concat([pd.to_numeric(out["crrt_idx_hr"], errors="coerce"),
                          pd.to_numeric(out["crrt_later_hr"], errors="coerce")], axis=1).min(axis=1)
    krt_pre = pd.concat([krt_idx, krt_later], axis=1).min(axis=1)  # exclusion uses record-level capture only
    out["hosp_end_hr"] = t_death.where(t_death.notna(), eff_disch)

    for lm, tag in [(48.0, "48"), (72.0, "72")]:
        alive = t_death.isna() | (t_death > lm)
        no_krt = krt_pre.isna() | (krt_pre > lm)
        a = (icu_los > lm) & alive & no_krt
        b = (eff_disch > lm) & alive & no_krt
        out[f"rsA{tag}"] = a.astype(int)
        out[f"rsB{tag}"] = b.astype(int)
        icd_use = icd_post.where(icd_post > lm)
        krt_ext = pd.concat([krt_idx, krt_later, icd_use], axis=1).min(axis=1)
        out[f"krt_ext_post{tag}_hr"] = krt_ext
        out[f"A{tag}_tm"], out[f"A{tag}_st"] = _cr(lm, krt_icu.where(krt_icu <= icu_los + 1e-6), [icu_death, icu_alive_exit], a)
        out[f"A{tag}_comp_death"] = (a & (out[f"A{tag}_st"] == 2) & icu_death.notna() & (icu_death <= HORIZON_HR)).astype(int)
        out[f"B{tag}_tm_idx"], out[f"B{tag}_st_idx"] = _cr(lm, krt_idx, [t_death, alive_disch], b)
        out[f"B{tag}_tm_ext"], out[f"B{tag}_st_ext"] = _cr(lm, krt_ext, [t_death, alive_disch], b)
        out[f"B{tag}_comp_death"] = (b & (out[f"B{tag}_st_ext"] == 2) & t_death.notna() & (t_death <= HORIZON_HR)).astype(int)
        out[f"B{tag}_tm_crrt"], out[f"B{tag}_st_crrt"] = _cr(lm, crrt_ext, [t_death, alive_disch], b)
        # Extended-capture source of first post-landmark event (B set)
        src = np.full(len(out), "none", dtype=object)
        ev_ext = (out[f"B{tag}_st_ext"] == 1).to_numpy()
        e_t = krt_ext.to_numpy(dtype=float)
        is_idx = np.isclose(krt_idx.fillna(np.inf).to_numpy(dtype=float), e_t)
        is_later = np.isclose(krt_later.fillna(np.inf).to_numpy(dtype=float), e_t)
        src[ev_ext & is_idx & (krt_idx.to_numpy(dtype=float) <= icu_los.to_numpy(dtype=float) + 1e-6)] = "index_icu_record_within_icu_stay"
        src[ev_ext & is_idx & (krt_idx.to_numpy(dtype=float) > icu_los.to_numpy(dtype=float) + 1e-6)] = "index_stay_record_after_index_icu_outtime"
        src[ev_ext & ~is_idx & is_later] = "later_icu_stay_same_hospitalisation"
        src[ev_ext & ~is_idx & ~is_later] = "hospital_icd_dialysis_code_after_index_icu"
        out[f"B{tag}_ext_source"] = src
        out[f"A{tag}_obs_hr"] = np.where(a, np.minimum(np.minimum(icu_los, HORIZON_HR), t_death.fillna(np.inf)) - lm, np.nan)
        out[f"B{tag}_obs_hr"] = np.where(b, np.minimum(out["hosp_end_hr"].fillna(HORIZON_HR), HORIZON_HR) - lm, np.nan)
    # 28-day renal composite components (hospital-wide, extended capture)
    krt_any = pd.concat([krt_idx, krt_later, icd_post], axis=1).min(axis=1)
    out["krt28_ext"] = (krt_any.notna() & (krt_any <= HORIZON_HR)).astype(int)
    out["death28"] = (t_death.notna() & (t_death <= HORIZON_HR)).astype(int)
    base = pd.to_numeric(out["base_scr_strict"], errors="coerce")
    lastv = pd.to_numeric(out["last_scr_v"], errors="coerce")
    out["scr2x_last"] = ((base > 0) & lastv.notna() & (lastv >= 2.0 * base)).astype(int)
    out["renal_only_comp"] = ((out["krt28_ext"] == 1) | (out["scr2x_last"] == 1)).astype(int)
    out["has_scr_post72"] = (pd.to_numeric(out["n_scr_post72"], errors="coerce").fillna(0) > 0).astype(int)
    out["in_icu_at72"] = (icu_los > 72.0).astype(int)
    out["hrs_since_last_scr_at72"] = 72.0 - pd.to_numeric(out["scr72_t_last"], errors="coerce")
    return out


# ----------------------------------------------------------------------------------------------
# Aggregate summaries (Python side)
# ----------------------------------------------------------------------------------------------
def _kd_label(x: Any) -> str:
    return str(int(x)) if pd.notna(x) and np.isfinite(float(x)) else "not_assessable"


def _n_hosp(df: pd.DataFrame, mask: pd.Series) -> int | None:
    if "hospitalid" not in df.columns:
        return 1 if bool(mask.any()) else 0
    return int(df.loc[mask, "hospitalid"].dropna().nunique())


def summarise_boundary(df: pd.DataFrame, is_eicu: bool) -> dict[str, Any]:
    res: dict[str, Any] = {
        "n_trajectory_cohort_masked": mask_n(len(df)),
        "hospitals_in_trajectory_cohort": _n_hosp(df, pd.Series(True, index=df.index)),
        "index_icu_stays_with_later_icu_stay_same_hospitalisation_n_masked": mask_n(int((df["n_later_icu"] > 0).sum())),
        "index_icu_stays_with_later_icu_stay_pct": pct_safe(int((df["n_later_icu"] > 0).sum()), len(df)),
    }
    if not is_eicu:
        res["stays_with_any_hospital_icd_dialysis_code_n_masked"] = mask_n(int((df["n_icd_dialysis_codes"] > 0).sum()))
        no_pe = df["krt_idx_hr"].isna() & df["krt_later_hr"].isna()
        res["stays_with_icd_dialysis_but_no_procedureevents_krt_n_masked"] = mask_n(int(((df["n_icd_dialysis_codes"] > 0) & no_pe).sum()))
    v3_idx = pd.to_numeric(df["v3_acute_krt_onset_hr"], errors="coerce")
    re_idx = pd.to_numeric(df["krt_idx_hr"], errors="coerce")
    res["reproduction_check_index_capture_vs_v3_locked"] = {
        "both_missing_or_equal_within_0_01h_n_masked": mask_n(int(((v3_idx.isna() & re_idx.isna()) | (v3_idx - re_idx).abs().le(0.01)).sum())),
        "discordant_n_masked": mask_n(int((~((v3_idx.isna() & re_idx.isna()) | (v3_idx - re_idx).abs().le(0.01))).sum())),
    }
    for tag in ("48", "72"):
        lm = float(tag)
        a = df[f"rsA{tag}"] == 1
        b = df[f"rsB{tag}"] == 1
        v3_ar = df[f"v3_lm{tag}_at_risk"] == 1
        st_idx, st_ext = df[f"B{tag}_st_idx"], df[f"B{tag}_st_ext"]
        extra = b & (st_ext == 1) & (st_idx != 1)
        srcs = df.loc[b & (st_ext == 1), f"B{tag}_ext_source"].value_counts().to_dict()
        early_ext_only = (df[f"v3_lm{tag}_at_risk"] == 1) & ~b & (df["v3_eff_disch_hr"] > lm)
        res[f"landmark_{tag}h"] = {
            "risk_set_A_strict_index_icu": {
                "n_masked": mask_n(int(a.sum())),
                "hospitals_nonmissing": _n_hosp(df, a),
                "cluster_units_for_bootstrap": _n_hosp(df, a),
                "events_in_icu_krt_le672h_masked": mask_n(int((a & (df[f"A{tag}_st"] == 1)).sum())),
                "competing_icu_death_or_alive_icu_discharge_masked": mask_n(int((a & (df[f"A{tag}_st"] == 2)).sum())),
                "competing_icu_death_masked": mask_n(int(df[f"A{tag}_comp_death"].sum())),
                "competing_alive_icu_discharge_masked": mask_n(int((a & (df[f"A{tag}_st"] == 2) & (df[f"A{tag}_comp_death"] == 0)).sum())),
                "administratively_censored_day28_masked": mask_n(int((a & (df[f"A{tag}_st"] == 0)).sum())),
                "observable_hours_after_landmark_med_iqr": med_iqr(df.loc[a, f"A{tag}_obs_hr"], 1),
                "outcome_record_source": "index ICU stay records only (MIMIC procedureevents on index stay_id with starttime <= outtime; eICU treatment offset <= unitdischargeoffset)",
            },
            "risk_set_B_hospital_wide": {
                "n_masked": mask_n(int(b.sum())),
                "hospitals_nonmissing": _n_hosp(df, b),
                "cluster_units_for_bootstrap": _n_hosp(df, b),
                "n_v3_locked_landmark_masked": mask_n(int(v3_ar.sum())),
                "v3_locked_minus_B_n_masked": mask_n(int((v3_ar & ~b).sum())),
                "B_minus_v3_locked_n_masked": mask_n(int((b & ~v3_ar).sum())),
                "excluded_from_B_due_to_later_icu_krt_le_landmark_n_masked": mask_n(int(early_ext_only.sum())),
                "pct_still_in_index_icu_at_landmark": pct_safe(int((b & (df["icu_los_hours"] > lm)).sum()), int(b.sum())),
                "events_index_capture_masked": mask_n(int((b & (st_idx == 1)).sum())),
                "events_extended_capture_masked": mask_n(int((b & (st_ext == 1)).sum())),
                "competing_in_hosp_death_masked": mask_n(int(df[f"B{tag}_comp_death"].sum())),
                "competing_alive_hosp_discharge_masked": mask_n(int((b & (st_ext == 2) & (df[f"B{tag}_comp_death"] == 0)).sum())),
                "administratively_censored_day28_masked": mask_n(int((b & (st_ext == 0)).sum())),
                "extra_events_captured_beyond_index_stay_records_masked": mask_n(int(extra.sum())),
                "extended_event_source_breakdown_masked": {str(k): mask_n(int(v)) for k, v in srcs.items()},
                "strict_crrt_events_same_locked_set_B_masked": mask_n(int((b & (df[f"B{tag}_st_crrt"] == 1)).sum())),
                "observable_hours_after_landmark_med_iqr": med_iqr(df.loc[b, f"B{tag}_obs_hr"], 1),
                "outcome_record_source": ("index stay records + later ICU stays of the same hospitalisation + hospital ICD dialysis codes dated after index ICU (chartdate midpoint)"
                                          if not is_eicu else
                                          "index unit-stay treatment records + later unit stays of the same patientHealthSystemStayID (offset re-aligned to index unit admission)"),
            },
        }
    return res


def summarise_by_stage_class(df: pd.DataFrame) -> dict[str, Any]:
    b = df[df["rsB72"] == 1]
    a = df[df["rsA72"] == 1]
    def _cell(bb: pd.DataFrame, aa: pd.DataFrame) -> dict[str, Any]:
        return {
            "B_n_masked": mask_n(len(bb)),
            "B_pct_still_in_index_icu_at_72h": pct_safe(int((bb["icu_los_hours"] > 72).sum()), len(bb)),
            "B_observable_hours_med_iqr": med_iqr(bb["B72_obs_hr"], 1),
            "A_n_masked": mask_n(len(aa)),
            "A_observable_hours_med_iqr": med_iqr(aa["A72_obs_hr"], 1),
        }
    out: dict[str, Any] = {
        "by_class_overall": {f"Class_{c}": _cell(b[b["traj_class"].astype(str) == c], a[a["traj_class"].astype(str) == c]) for c in CLS_LEVELS},
        "by_kdigo72_strict_overall": {f"kdigo72_strict_{kd}": _cell(b[b["kd_label"] == kd], a[a["kd_label"] == kd]) for kd in KD_LEVELS},
        "by_kdigo72_strict_x_class": {},
    }
    for kd in KD_LEVELS:
        out["by_kdigo72_strict_x_class"][f"kdigo72_strict_{kd}"] = {
            f"Class_{c}": _cell(b[(b["kd_label"] == kd) & (b["traj_class"].astype(str) == c)],
                                a[(a["kd_label"] == kd) & (a["traj_class"].astype(str) == c)])
            for c in CLS_LEVELS
        }
    return out


def summarise_kdigo(df: pd.DataFrame) -> dict[str, Any]:
    old = df["kdigo_stage_72h"].map(_kd_label)
    new = df["kd_label"]
    ev = df["kd72s_evidence"].value_counts().to_dict()
    st = df["kd72s_assess_status"].value_counts().to_dict()
    ws = df["weight_source"].value_counts().to_dict()
    bsrc = {}
    for c in CLS_LEVELS + ["all"]:
        sub = df if c == "all" else df[df["traj_class"].astype(str) == c]
        vc = sub["baseline_src_strict"].value_counts().to_dict()
        bsrc[f"Class_{c}" if c != "all" else "all"] = {
            "n_masked": mask_n(len(sub)),
            **{f"{k}_n_masked": mask_n(int(vc.get(k, 0))) for k in ("pre_icu_7d", "icu_0_6h", "icu_6_24h", "missing")},
            **{f"{k}_pct": pct_safe(int(vc.get(k, 0)), len(sub)) for k in ("pre_icu_7d", "icu_0_6h", "icu_6_24h", "missing")},
        }
    lock_src = df["baseline_scr_source"].astype(str).value_counts().to_dict() if "baseline_scr_source" in df.columns else {}
    pw = {}
    for stg in ("2", "3"):
        sub = df[(df["kd_label"] == stg) & (df["rsB72"] == 1)]
        pw[f"stage_{stg}_riskset_B"] = {k: mask_n(int(v)) for k, v in sub["kd72s_pathway"].value_counts().to_dict().items()}
        sub_a = df[(df["kd_label"] == stg) & (df["rsA72"] == 1)]
        pw[f"stage_{stg}_riskset_A"] = {k: mask_n(int(v)) for k, v in sub_a["kd72s_pathway"].value_counts().to_dict().items()}
    sa = df["kd72s_strict_anuria"].map(_kd_label)
    so = df["kd72s_scr_only"].map(_kd_label)
    return {
        "physical_truncation_rule": "Raw SCr (t in [-168, 72] h for staging), urine output (0 < t <= 72.0 h, hourly allocation never crossing 72 h) and weight (<= 72 h charted / admission weight; gender default 78/66 kg) only; no dialysis / filter-change / ultrafiltration / dialysistotal triggers; no discharge weight; non-finite never zero-filled.",
        "n_masked": mask_n(len(df)),
        "scr_channel_assessable_n_masked": mask_n(int(df["scr_eval"].sum())),
        "uo_channel_assessable_n_masked": mask_n(int(df["uo_eval"].sum())),
        "assessability_status_masked": {k: mask_n(int(v)) for k, v in st.items()},
        "evidence_category_masked": {k: mask_n(int(v)) for k, v in ev.items()},
        "weight_source_le72h_masked": {k: mask_n(int(v)) for k, v in ws.items()},
        "transfer_matrix_old_kdigo_stage_72h_to_kdigo_72h_strict_masked": crosstab_masked(old, new, KD_LEVELS, KD_LEVELS),
        "old_vs_strict_identical_pct": pct_safe(int((old == new).sum()), len(df)),
        "strict_anuria_exact_zero_12h_vs_proxy_transfer_masked": crosstab_masked(new, sa, KD_LEVELS, KD_LEVELS),
        "scr_only_kdigo_vs_strict_transfer_masked": crosstab_masked(new, so, KD_LEVELS, KD_LEVELS),
        "uo_anuria_proxy_lt005_n_masked": mask_n(int(df["uo_anuria_proxy"].sum())),
        "uo_anuria_exact_zero_12h_n_masked": mask_n(int(df["uo_anuria_exact_zero"].sum())),
        "pathway_counts_within_stage_2_3_masked": pw,
        "hours_since_last_scr_at_72h_by_stage_med_iqr": {
            kd: med_iqr(df.loc[df["kd_label"] == kd, "hrs_since_last_scr_at72"], 1) for kd in KD_LEVELS
        },
        "hours_since_last_scr_at_72h_by_stage_and_class_riskset_B_med_iqr": {
            f"stage_{stg}": {
                f"Class_{c}": med_iqr(df.loc[(df["rsB72"] == 1) & (df["kd_label"] == stg) & (df["traj_class"].astype(str) == c), "hrs_since_last_scr_at72"], 1)
                for c in CLS_LEVELS
            } for stg in ("2", "3")
        },
        "hours_since_last_scr_at_72h_by_pathway_stage23_riskset_B_med_iqr": {
            f"stage_{stg}_{p}": med_iqr(df.loc[(df["rsB72"] == 1) & (df["kd_label"] == stg) & (df["kd72s_pathway"] == p), "hrs_since_last_scr_at72"], 1)
            for stg in ("2", "3") for p in ("uo_only", "scr_only", "both", "other_channel_not_assessable")
        },
        "baseline_scr_source_strict_by_class": bsrc,
        "baseline_scr_source_locked_v3_masked": {str(k): mask_n(int(v)) for k, v in lock_src.items()},
    }


def summarise_renal_audit(df: pd.DataFrame) -> dict[str, Any]:
    b = df[df["rsB72"] == 1].copy()
    lt = pd.to_numeric(b["last_scr_t"], errors="coerce")
    he = pd.to_numeric(b["hosp_end_hr"], errors="coerce").clip(upper=HORIZON_HR)
    combos = {}
    for d in (0, 1):
        for k in (0, 1):
            for s in (0, 1):
                n = int(((b["death28"] == d) & (b["krt28_ext"] == k) & (b["scr2x_last"] == s)).sum())
                combos[f"death{d}_krt{k}_scr2x{s}"] = mask_n(n)
    return {
        "risk_set": "B (hospital-wide 72 h landmark)",
        "n_masked": mask_n(len(b)),
        "last_scr_le28d_hours_from_icu_admission_med_iqr": med_iqr(lt, 1),
        "last_scr_to_death_or_discharge_hours_med_iqr": med_iqr(he - lt, 1),
        "without_any_scr_after_72h_n_masked": mask_n(int((b["has_scr_post72"] == 0).sum())),
        "without_any_scr_after_72h_pct": pct_safe(int((b["has_scr_post72"] == 0).sum()), len(b)),
        "by_class_without_scr_after_72h_pct": {
            f"Class_{c}": pct_safe(int(((b["traj_class"].astype(str) == c) & (b["has_scr_post72"] == 0)).sum()),
                                   int((b["traj_class"].astype(str) == c).sum())) for c in CLS_LEVELS
        },
        "component_counts_masked": {
            "death_le672h": mask_n(int(b["death28"].sum())),
            "definite_krt_le672h_extended_capture": mask_n(int(b["krt28_ext"].sum())),
            "last_in_hospital_scr_ge_2x_baseline": mask_n(int(b["scr2x_last"].sum())),
            "renal_only_composite_krt_or_scr2x": mask_n(int(b["renal_only_comp"].sum())),
            "make28_any": mask_n(int(((b["death28"] + b["krt28_ext"] + b["scr2x_last"]) > 0).sum())),
        },
        "exact_overlap_matrix_masked": combos,
    }


# ----------------------------------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v4_final"))
    ap.add_argument("--n-boot", type=int, default=None)
    ap.add_argument("--cores", type=int, default=None)
    args = ap.parse_args(argv)
    n_boot = args.n_boot if args.n_boot is not None else (40 if args.mode == "mock" else 1000)
    cores = args.cores if args.cores is not None else (2 if args.mode == "mock" else 8)
    log(f"Starting v4_01 (mode={args.mode}, n_boot={n_boot}, cores={cores})")

    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    lock_dir = proc / "v3_unified"
    m_lock = pd.read_parquet(lock_dir / "mimic_v3_locked.parquet")
    e_lock = pd.read_parquet(lock_dir / "eicu_v3_locked.parquet")
    ab_rds = REPO_ROOT / "models" / "frozen" / args.mode / "v3_ablation_models.rds"
    if not ab_rds.is_file():
        raise FileNotFoundError(f"Required frozen 1-marker bundle missing: {ab_rds}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(cores, 8))};")
    m_raw = extract_mimic_raw(con, m_dir, m_lock)
    e_raw = extract_eicu_raw(con, e_dir, e_lock)
    con.close()
    log(f"Raw extraction done: MIMIC SCr rows={len(m_raw['scr'])}, UO rows={len(m_raw['uo'])}; eICU SCr rows={len(e_raw['scr'])}, UO rows={len(e_raw['uo'])}")

    analysis = {}
    summaries: dict[str, Any] = {}
    for tag, lock, raw, is_e in (("mimic", m_lock, m_raw, False), ("eicu", e_lock, e_raw, True)):
        d = lock.merge(raw["krt"], on="cohort_stay_id", how="left")
        if is_e:
            raw_h = pd.to_numeric(d["raw_hospital"], errors="coerce")
            lock_h = pd.to_numeric(d["hospitalid"], errors="coerce")
            n_mismatch = int(((raw_h != lock_h) & raw_h.notna() & lock_h.notna()).sum())
            d["hospitalid"] = raw_h.where(raw_h.notna(), lock_h)
        dflag = pd.to_numeric(d["death_in_hosp"], errors="coerce").fillna(0).astype(int)
        t_death = pd.to_numeric(d["in_hosp_death_hr_from_icu"], errors="coerce").where(dflag == 1)
        hosp_end = t_death.where(t_death.notna(), pd.to_numeric(d["v3_eff_disch_hr"], errors="coerce"))
        kd = derive_strict_kdigo(d, raw, hosp_end, tag)
        d = d.merge(kd, on="cohort_stay_id", how="left")
        d = build_risk_sets(d)
        d["kd_label"] = d["kd72s"].map(_kd_label)
        d["cohort"] = tag
        s = summarise_boundary(d, is_e)
        if is_e:
            s["hospitalid_raw_vs_locked_mismatch_n_masked"] = mask_n(n_mismatch)
        s["remaining_in_icu_and_observability_by_kdigo72_strict_and_class"] = summarise_by_stage_class(d)
        summaries[tag] = {"boundary_and_risk_sets": s, "kdigo72_strict_rebuild": summarise_kdigo(d),
                          "renal_composite_timing_overlap": summarise_renal_audit(d)}
        analysis[tag] = d
        log(f"{tag}: A72={int(d['rsA72'].sum())}, B72={int(d['rsB72'].sum())}, A48={int(d['rsA48'].sum())}, B48={int(d['rsB48'].sum())}")

    keep_cols = [
        "cohort", "cohort_stay_id", "traj_class", "age_years", "gender", "baseline_ckd_flag", "has_cardiogenic_shock",
        "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0", "icu_los_hours",
        "kdigo_stage_72h", "kd72s", "kd72s_strict_anuria", "kd72s_scr_only", "kd72s_pathway", "kd72s_persistent_at_72h",
        "kd72s_evidence", "baseline_src_strict", "base_scr_strict", "scr72_last", "uo72_rate_mean", "scr_eval", "uo_eval",
        "rsA72", "A72_tm", "A72_st", "rsB72", "B72_tm_idx", "B72_st_idx", "B72_tm_ext", "B72_st_ext", "B72_tm_crrt", "B72_st_crrt",
        "has_scr_post72", "renal_only_comp", "death28", "krt28_ext", "scr2x_last", "in_icu_at72",
    ]
    tmp = Path(tempfile.mkdtemp(prefix="v4_01_"))
    os.chmod(tmp, stat.S_IRWXU)
    try:
        frames = []
        for tag, d in analysis.items():
            dd = d.copy()
            if "hospitalid" not in dd.columns:
                dd["hospitalid"] = np.nan
            if "tx_cov" not in dd.columns:
                dd["tx_cov"] = np.nan
            frames.append(dd[keep_cols + ["hospitalid", "tx_cov"]])
        ana = pd.concat(frames, ignore_index=True)
        ana["gender"] = ana["gender"].astype(str)
        ana["kd72s_pathway"] = ana["kd72s_pathway"].astype(str)
        ana["kd72s_evidence"] = ana["kd72s_evidence"].astype(str)
        ana["baseline_src_strict"] = ana["baseline_src_strict"].astype(str)
        for c in ana.columns:
            if c not in ("cohort", "gender", "kd72s_pathway", "kd72s_evidence", "baseline_src_strict"):
                ana[c] = pd.to_numeric(ana[c], errors="coerce").astype(float)
        ana_pq = tmp / "analysis.parquet"
        ana.to_parquet(ana_pq, index=False)
        reg_json = tmp / "reg.json"
        cmd = [find_rscript(), str(R_HELPER), "--mode", args.mode, "--analysis-pq", str(ana_pq),
               "--ts-mimic", str(proc / "mimic" / "timeseries_72h_long.parquet"),
               "--ts-eicu", str(proc / "eicu" / "timeseries_72h_long.parquet"),
               "--ablation-rds", str(ab_rds), "--out-json", str(reg_json),
               "--n-boot", str(n_boot), "--cores", str(cores)]
        log("Launching R helper v4_01_kdigo72_reg.R ...")
        rc = subprocess.run(cmd, cwd=REPO_ROOT, check=False).returncode
        if rc != 0:
            raise RuntimeError(f"v4_01_kdigo72_reg.R failed with exit code {rc}")
        reg = json.loads(reg_json.read_text(encoding="utf-8"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    temp_removed = not tmp.exists()

    payload = {
        "audit_id": "v4_01_boundary_kdigo72_and_bench",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "n_boot": n_boot,
        "elapsed_sec": round(time.time() - t0, 1),
        "definitions": {
            "risk_set_A": "Alive and still in the index ICU at the landmark with no definite KRT recorded <= landmark (index or later ICU stays); outcome = first definite acute KRT recorded within the index ICU stay <= 672 h; ICU death and alive ICU discharge are competing events; administrative censoring at 672 h.",
            "risk_set_B": "Alive in hospital at the landmark (hospital discharge with fallback to ICU discharge, identical to v3) with no definite KRT recorded <= landmark; outcomes: index-stay capture (v3 definition) and extended capture (later ICU stays of the same hospitalisation; MIMIC hospital ICD dialysis codes dated after index ICU at chartdate + 12 h); in-hospital death and alive hospital discharge are competing events.",
            "strict_crrt_on_locked_B": "First strict CRRT (index + later ICU stays) evaluated on exactly the same locked risk set B; non-CRRT KRT does not remove patients from follow-up.",
            "hospital_counts": "Distinct non-missing eICU hospitalid (mapped from the raw patient table) computed directly from each analysis table.",
            "primary_covariates_7": ["age_per_10yr", "gender_male", "baseline_ckd_flag", "has_cardiogenic_shock", "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0"],
            "cif_horizon": "Aalen-Johansen CIF at 600 h after the 72 h landmark (day 28 = 672 h).",
        },
        "privacy_guard": {"individual_rows_exported": False, "extrema_excluded": True, "small_cell_threshold": SMALL_CELL,
                          "temp_dir_mode": "0700", "temp_dir_removed": temp_removed},
        "mimic_iv": summaries["mimic"],
        "eicu_crd": summaries["eicu"],
        "regression_bootstrap_and_benchmark": reg,
    }
    assert_no_forbidden_keys(payload)
    out_path = outdir / "v4_01_boundary_kdigo72_bench.json"
    out_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False,
                                   default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")
    log(f"Completed v4_01 in {payload['elapsed_sec']} s -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
