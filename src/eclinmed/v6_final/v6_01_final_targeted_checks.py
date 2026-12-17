#!/usr/bin/env python3
"""v6_01_final_targeted_checks.py — Lightweight final pre-submission targeted checks (MIMIC-IV + eICU-CRD).

Strictly read-only on locked v3 parquets and raw MIMIC-IV / eICU-CRD tables (paths from `.env` / `.env.mock`).
NEVER accesses `/Users/z/Desktop/private_hospital_data/`, NEVER modifies earlier scripts, NEVER exports
individual rows, patient IDs, timestamps, or clinical extrema; all US counts 1..9 are strictly masked as "<10".

Delivers 4 targeted revision modules -> results/v6_final/v6_01_targeted_checks.json:
  Module 1: 72-h predictor timing audit (exact MIMIC/eICU SQL eligibility code inventory summary,
            eICU `stage 3`/`stage 4` non-renal text false-hit audit, eICU shock & CKD source/timing
            breakdown <=72 h vs >72 h, and strict <=72 h 5-covariate `rt72` model suite evaluated on
            unchanged Risk Set A overall, Stage 3 A [n=716], and eICU <=72 h early-identifiable subset).
  Module 2: Peak physiological AKI Stage 3 pathway standardisation expansion (paired attenuation
            `crude - std` 95% CI, 4 standard population weight schemes [own, pooled MIMIC+eICU,
            stable Class 1, worsening Class 3], eICU 4-stratum sensitivity retaining
            `scr_stage_uo_not_assessable`, exact 12-h zero-mL anuria standardised ARD, and independent
            cross-cohort additive interaction difference replacing unstable zero-event multiplicative Wald).
  Module 3: eICU Stage 3 equal-review-budget hospital-cluster paired CIs (25.0% and 32.0% budgets for
            `m_raw_all` vs Class 3, `m_raw_all_plus_traj4` vs `m_raw_all` [both 7-cov & rt72 5-cov],
            and `m_raw_all` vs SCr-reached-Stage-3), absolute-risk calibration curve coordinates
            (10 bins overall A, 5 bins Stage 3 A, DUA-safe), and `raw_missing` 2x2 decomposition +
            zeroed-coefficient O:E counterfactual (without refitting).
  Module 4: Strictly time-aligned subsequent renal-only composite on locked Risk Set B (post-72h valid
            KRT OR last in-hospital SCr at t > 72 h & <= death/discharge >= 2x baseline; complete-case
            and plausible missingness bounds), dual-channel completeness check inside
            `no_measurable_aki_at_72h`, and two 48-h checks reusing `v5_02_prep.py` (count of both-channel
            missing stays set to `kdigo48 = 0`, plus `suite_A48_strict_index_icu` no-diuretic sensitivity
            removing `log1p_furo` with 400 hospital-cluster replicates).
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

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT))
from src.eclinmed.v4_final.v4_common import (  # noqa: E402
    HORIZON_HR,
    SMALL_CELL,
    assert_no_forbidden_keys,
    baseline_scr,
    find_rscript,
    make_logger,
    mask_n,
    med_iqr,
    pct_safe,
    resolve_dirs,
)
from src.eclinmed.v5_final.v5_01_pathway_std_status72_and_stage3_bench import (  # noqa: E402
    build_risk_sets_v5,
    combine_kdigo_v5,
    extract_eicu_raw_v5,
    extract_mimic_raw_v5,
    scr_channel_v5,
    uo_channel_v5,
)
from src.python.run_extraction import _create_source_view, _resolve_table_file  # noqa: E402

log = make_logger("v6_01")
R_HELPER = Path(__file__).resolve().parent / "v6_01_stats.R"
V5_02_PREP = REPO_ROOT / "src" / "eclinmed" / "v5_final" / "v5_02_prep.py"


# ==============================================================================
# 1. Exact SQL Eligibility Code Inventory Summary (for Supplementary Table)
# ==============================================================================
def build_sql_eligibility_inventory() -> dict[str, Any]:
    """Structured inventory matching sql/mimic/01_cohort_selection.sql and sql/eicu/01_cohort_selection.sql."""
    return {
        "source_files": {
            "mimic_iv": "sql/mimic/01_cohort_selection.sql",
            "eicu_crd": "sql/eicu/01_cohort_selection.sql",
        },
        "mimic_iv": {
            "table": "mimic_hosp.diagnoses_icd (+ mimic_icu.procedureevents for pre-ICU RRT)",
            "timing_scope": "Hospitalisation-level discharge ICD-9/ICD-10 billing codes (untimed within index hadm_id).",
            "inclusion_ahf_or_cshock": {
                "icd10_any_seq": ["I5021", "I5023", "I5031", "I5033", "I5041", "I5043", "I50811", "I50813", "I110", "I130", "I132", "R570"],
                "icd10_seq_le_2": ["I509", "I5020", "I5030", "I5040"],
                "icd9_any_seq": ["42821", "42823", "42831", "42833", "42841", "42843", "4281", "78551"],
                "icd9_seq_le_2": ["4280", "4289"],
            },
            "cardiogenic_shock_flag": {"icd10": ["R570"], "icd9": ["78551"]},
            "exclusion_esrd_dialysis_tx": {
                "icd10": ["N186", "Z992", "Z940", "Z49%", "T861%"],
                "icd9": ["5856", "V4511", "V4512", "V420", "99681", "V56%"],
                "pre_icu_rrt_procedureevents_starttime_le_intime": [225802, 225803, 225805, 225809, 225441, 225436],
            },
            "baseline_ckd_flag": {
                "stage_3": {"icd10": ["N183%"], "icd9": ["5853"]},
                "stage_4": {"icd10": ["N184"], "icd9": ["5854"]},
                "unspecified": {"icd10": ["N189"], "icd9": ["5859"]},
            },
            "other_criteria": ["age_years >= 18", "first ICU stay per subject_id", "icu_los_hours >= 24.0"],
        },
        "eicu_crd": {
            "tables": ["eicu.patient (apacheadmissiondx)", "eicu.admissionDx", "eicu.diagnosis", "eicu.pastHistory", "eicu.treatment"],
            "timing_scope": "Cohort selection aggregated across full stay (no <=72 h offset filter on diagnosis/pastHistory); audited explicitly in Module 1.",
            "inclusion_ahf_or_cshock": {
                "apacheadmissiondx_and_admissionDx_substrings": ["%heart failure%", "%cardiogenic shock%", "%pulmonary edema%"],
                "diagnosis_substrings": ["%heart failure%", "%cardiogenic shock%", "%pulmonary edema%"],
                "diagnosis_icd9code_substrings": ["%428.%", "%785.51%", "%I50.%", "%R57.0%"],
            },
            "cardiogenic_shock_flag": {
                "substrings": ["%cardiogenic shock%"],
                "diagnosis_icd9code_substrings": ["%785.51%", "%R57.0%"],
            },
            "exclusion_esrd_dialysis_tx": {
                "diagnosis_substrings": ["%end stage renal%", "%esrd%", "%renal transplant%"],
                "diagnosis_icd9code_substrings": ["%585.6%", "%N18.6%", "%Z99.2%", "%Z94.0%"],
                "pastHistory_substrings": ["%hemodialysis%", "%peritoneal dialysis%", "%renal transplant%"],
                "pre_icu_treatment_offset_le_0": ["%dialysis%", "%c v v h%", "%ultrafiltration%"],
            },
            "baseline_ckd_flag": {
                "diagnosis_stage3": ["LOWER(diagnosisstring) LIKE '%stage 3%'", "%585.3%", "%N18.3%"],
                "diagnosis_stage4": ["LOWER(diagnosisstring) LIKE '%stage 4%'", "%585.4%", "%N18.4%"],
                "diagnosis_ckd_any": ["%chronic kidney disease% or %chronic renal insufficiency% (excl. stage 5/esrd/end stage)"],
                "pastHistory_stage3": ["%chronic kidney disease%stage 3%", "LOWER(pasthistoryvaluetext) LIKE '%stage 3%'"],
                "pastHistory_stage4": ["%chronic kidney disease%stage 4%", "LOWER(pasthistoryvaluetext) LIKE '%stage 4%'"],
                "pastHistory_unspec": ["%renal insufficiency%", "%chronic kidney disease%stage 2%"],
                "known_text_specificity_caveat": "SQL LIKE '%stage 3%' / '%stage 4%' on diagnosisstring and pasthistoryvaluetext lacked an explicit kidney/renal context guard; false-positive count is quantified in eicu_stage34_text_misclassification_audit.",
            },
            "other_criteria": ["age_years >= 18", "first ICU stay per uniquepid (unitvisitnumber=1 & earliest)", "icu_los_hours >= 24.0", "hospital SCr & UO interface qualification"],
        },
    }


# ==============================================================================
# 2. Module 1: eICU Diagnosis Source/Timing, Stage 3/4 False Hits, & <=72h Clues
# ==============================================================================
def extract_eicu_dx_timing_and_clues(
    con: duckdb.DuckDBPyConnection,
    e_dir: Path,
    e_lock: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Audit eICU shock/CKD timing, non-renal stage 3/4 text hits, and <=72h cardiac identifiability."""
    log("eICU-CRD: registering diagnosis/pastHistory/admissionDx/lab/infusionDrug/medication views for Module 1...")
    for tbl in ("patient", "diagnosis", "pastHistory", "admissionDx", "lab", "infusionDrug", "medication"):
        fpath, fmt = _resolve_table_file(e_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)

    con.register("e_v6_ids", e_lock[["cohort_stay_id", "baseline_ckd_flag", "has_cardiogenic_shock"]])

    per_stay = con.execute("""
        WITH b AS (
            SELECT l.cohort_stay_id,
                   COALESCE(CAST(l.baseline_ckd_flag AS INTEGER), 0) AS lock_ckd,
                   COALESCE(CAST(l.has_cardiogenic_shock AS INTEGER), 0) AS lock_shock,
                   LOWER(COALESCE(p.apacheadmissiondx, '')) AS apache_dx,
                   LOWER(COALESCE(CAST(p.unittype AS VARCHAR), '')) AS unittype_l
            FROM e_v6_ids l
            JOIN eicu.patient p ON l.cohort_stay_id = p.patientunitstayid
        ),
        adx AS (
            SELECT b.cohort_stay_id,
                   MAX(CASE WHEN LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%cardiogenic shock%'
                            THEN 1 ELSE 0 END) AS admdx_shock_any,
                   MAX(CASE WHEN (TRY_CAST(a.admitdxenteredoffset AS DOUBLE) IS NULL OR TRY_CAST(a.admitdxenteredoffset AS DOUBLE) <= 4320.0)
                             AND LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%cardiogenic shock%'
                            THEN 1 ELSE 0 END) AS admdx_shock_le72,
                   MAX(CASE WHEN (TRY_CAST(a.admitdxenteredoffset AS DOUBLE) IS NULL OR TRY_CAST(a.admitdxenteredoffset AS DOUBLE) <= 4320.0)
                             AND (LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%heart failure%'
                                  OR LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%cardiogenic%'
                                  OR LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%pulmonary edema%'
                                  OR LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%chf%'
                                  OR LOWER(COALESCE(a.admitdxpath,'') || ' ' || COALESCE(a.admitdxname,'')) LIKE '%cardiomyopathy%')
                            THEN 1 ELSE 0 END) AS admdx_cardiac_le72
            FROM b LEFT JOIN eicu.admissionDx a ON b.cohort_stay_id = a.patientunitstayid
            GROUP BY b.cohort_stay_id
        ),
        dx_rows AS (
            SELECT b.cohort_stay_id,
                   TRY_CAST(d.diagnosisoffset AS DOUBLE) AS off_min,
                   LOWER(COALESCE(d.diagnosisstring, '')) AS dstr,
                   UPPER(COALESCE(d.icd9code, '')) AS icd_u
            FROM b JOIN eicu.diagnosis d ON b.cohort_stay_id = d.patientunitstayid
        ),
        dx_flags AS (
            SELECT cohort_stay_id,
                   -- Shock timing
                   MAX(CASE WHEN dstr LIKE '%cardiogenic shock%' OR icd_u LIKE '%785.51%' OR icd_u LIKE '%R57.0%'
                            THEN 1 ELSE 0 END) AS dx_shock_any,
                   MAX(CASE WHEN (off_min IS NULL OR off_min <= 4320.0)
                             AND (dstr LIKE '%cardiogenic shock%' OR icd_u LIKE '%785.51%' OR icd_u LIKE '%R57.0%')
                            THEN 1 ELSE 0 END) AS dx_shock_le72,
                   MAX(CASE WHEN off_min > 4320.0
                             AND (dstr LIKE '%cardiogenic shock%' OR icd_u LIKE '%785.51%' OR icd_u LIKE '%R57.0%')
                            THEN 1 ELSE 0 END) AS dx_shock_gt72,
                   -- Early <=72h cardiac dx
                   MAX(CASE WHEN (off_min IS NULL OR off_min <= 4320.0)
                             AND (dstr LIKE '%heart failure%' OR dstr LIKE '%cardiogenic%' OR dstr LIKE '%pulmonary edema%'
                                  OR dstr LIKE '%chf%' OR dstr LIKE '%cardiomyopathy%'
                                  OR icd_u LIKE '%428.%' OR icd_u LIKE '%785.51%' OR icd_u LIKE '%I50.%' OR icd_u LIKE '%R57.0%')
                            THEN 1 ELSE 0 END) AS dx_cardiac_le72,
                   -- Original SQL CKD rules & timing
                   MAX(CASE WHEN dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%'
                             OR icd_u LIKE '%585.3%' OR icd_u LIKE '%585.4%' OR icd_u LIKE '%N18.3%' OR icd_u LIKE '%N18.4%'
                             OR ((dstr LIKE '%chronic kidney disease%' OR dstr LIKE '%chronic renal insufficiency%')
                                 AND dstr NOT LIKE '%stage 5%' AND dstr NOT LIKE '%esrd%' AND dstr NOT LIKE '%end stage%')
                            THEN 1 ELSE 0 END) AS dx_ckd_sql_any,
                   MAX(CASE WHEN (off_min IS NULL OR off_min <= 4320.0)
                             AND (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%'
                                  OR icd_u LIKE '%585.3%' OR icd_u LIKE '%585.4%' OR icd_u LIKE '%N18.3%' OR icd_u LIKE '%N18.4%'
                                  OR ((dstr LIKE '%chronic kidney disease%' OR dstr LIKE '%chronic renal insufficiency%')
                                      AND dstr NOT LIKE '%stage 5%' AND dstr NOT LIKE '%esrd%' AND dstr NOT LIKE '%end stage%'))
                            THEN 1 ELSE 0 END) AS dx_ckd_sql_le72,
                   MAX(CASE WHEN off_min > 4320.0
                             AND (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%'
                                  OR icd_u LIKE '%585.3%' OR icd_u LIKE '%585.4%' OR icd_u LIKE '%N18.3%' OR icd_u LIKE '%N18.4%'
                                  OR ((dstr LIKE '%chronic kidney disease%' OR dstr LIKE '%chronic renal insufficiency%')
                                      AND dstr NOT LIKE '%stage 5%' AND dstr NOT LIKE '%esrd%' AND dstr NOT LIKE '%end stage%'))
                            THEN 1 ELSE 0 END) AS dx_ckd_sql_gt72,
                   -- True renal-context CKD in diagnosis
                   MAX(CASE WHEN icd_u LIKE '%585.3%' OR icd_u LIKE '%585.4%' OR icd_u LIKE '%N18.3%' OR icd_u LIKE '%N18.4%'
                             OR ((dstr LIKE '%chronic kidney disease%' OR dstr LIKE '%chronic renal insufficiency%')
                                 AND dstr NOT LIKE '%stage 5%' AND dstr NOT LIKE '%esrd%' AND dstr NOT LIKE '%end stage%')
                             OR ((dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                                 AND (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%'))
                            THEN 1 ELSE 0 END) AS dx_ckd_true_renal_any,
                   MAX(CASE WHEN (off_min IS NULL OR off_min <= 4320.0)
                             AND (icd_u LIKE '%585.3%' OR icd_u LIKE '%585.4%' OR icd_u LIKE '%N18.3%' OR icd_u LIKE '%N18.4%'
                                  OR ((dstr LIKE '%chronic kidney disease%' OR dstr LIKE '%chronic renal insufficiency%')
                                      AND dstr NOT LIKE '%stage 5%' AND dstr NOT LIKE '%esrd%' AND dstr NOT LIKE '%end stage%')
                                  OR ((dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                                      AND (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%')))
                            THEN 1 ELSE 0 END) AS dx_ckd_true_renal_le72,
                   -- Non-renal stage 3 / stage 4 text false hits in diagnosis
                   MAX(CASE WHEN (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                             AND NOT (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%'
                                      OR icd_u LIKE '%585.%' OR icd_u LIKE '%N18.%')
                            THEN 1 ELSE 0 END) AS dx_stage34_nonrenal_hit,
                   MAX(CASE WHEN (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                             AND NOT (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%' OR icd_u LIKE '%585.%' OR icd_u LIKE '%N18.%')
                             AND (dstr LIKE '%cancer%' OR dstr LIKE '%carcinoma%' OR dstr LIKE '%tumor%' OR dstr LIKE '%tumour%'
                                  OR dstr LIKE '%neoplasm%' OR dstr LIKE '%oncolog%' OR dstr LIKE '%lymphoma%' OR dstr LIKE '%melanoma%' OR dstr LIKE '%malignan%')
                            THEN 1 ELSE 0 END) AS nr_ctx_oncology,
                   MAX(CASE WHEN (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                             AND NOT (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%' OR icd_u LIKE '%585.%' OR icd_u LIKE '%N18.%')
                             AND (dstr LIKE '%ulcer%' OR dstr LIKE '%decubitus%' OR dstr LIKE '%wound%' OR dstr LIKE '%skin%' OR dstr LIKE '%pressure%')
                            THEN 1 ELSE 0 END) AS nr_ctx_ulcer_wound,
                   MAX(CASE WHEN (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                             AND NOT (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%' OR icd_u LIKE '%585.%' OR icd_u LIKE '%N18.%')
                             AND (dstr LIKE '%heart%' OR dstr LIKE '%cardio%' OR dstr LIKE '%nyha%' OR dstr LIKE '%hypertension%' OR dstr LIKE '%chf%')
                            THEN 1 ELSE 0 END) AS nr_ctx_cardiovascular,
                   MAX(CASE WHEN (dstr LIKE '%stage 3%' OR dstr LIKE '%stage 4%')
                             AND NOT (dstr LIKE '%kidney%' OR dstr LIKE '%renal%' OR dstr LIKE '%ckd%' OR dstr LIKE '%nephro%' OR icd_u LIKE '%585.%' OR icd_u LIKE '%N18.%')
                             AND (dstr LIKE '%pulmonary%' OR dstr LIKE '%copd%' OR dstr LIKE '%respirat%' OR dstr LIKE '%sarcoid%' OR dstr LIKE '%lung%')
                            THEN 1 ELSE 0 END) AS nr_ctx_pulmonary
            FROM dx_rows GROUP BY cohort_stay_id
        ),
        phx_rows AS (
            SELECT b.cohort_stay_id,
                   TRY_CAST(ph.pasthistoryoffset AS DOUBLE) AS off_min,
                   LOWER(COALESCE(ph.pasthistorypath, '')) AS ppath,
                   LOWER(COALESCE(ph.pasthistoryvaluetext, '')) AS pval
            FROM b JOIN eicu.pastHistory ph ON b.cohort_stay_id = ph.patientunitstayid
        ),
        phx_flags AS (
            SELECT cohort_stay_id,
                   MAX(CASE WHEN ppath LIKE '%chronic kidney disease%stage 3%' OR ppath LIKE '%chronic kidney disease%stage 4%'
                             OR ppath LIKE '%renal insufficiency%' OR ppath LIKE '%chronic kidney disease%stage 2%'
                             OR pval LIKE '%stage 3%' OR pval LIKE '%stage 4%'
                            THEN 1 ELSE 0 END) AS phx_ckd_sql_any,
                   MAX(CASE WHEN (off_min IS NULL OR off_min <= 4320.0)
                             AND (ppath LIKE '%chronic kidney disease%stage 3%' OR ppath LIKE '%chronic kidney disease%stage 4%'
                                  OR ppath LIKE '%renal insufficiency%' OR ppath LIKE '%chronic kidney disease%stage 2%'
                                  OR pval LIKE '%stage 3%' OR pval LIKE '%stage 4%')
                            THEN 1 ELSE 0 END) AS phx_ckd_sql_le72,
                   MAX(CASE WHEN off_min > 4320.0
                             AND (ppath LIKE '%chronic kidney disease%stage 3%' OR ppath LIKE '%chronic kidney disease%stage 4%'
                                  OR ppath LIKE '%renal insufficiency%' OR ppath LIKE '%chronic kidney disease%stage 2%'
                                  OR pval LIKE '%stage 3%' OR pval LIKE '%stage 4%')
                            THEN 1 ELSE 0 END) AS phx_ckd_sql_gt72,
                   MAX(CASE WHEN ppath LIKE '%chronic kidney disease%stage 3%' OR ppath LIKE '%chronic kidney disease%stage 4%'
                             OR ppath LIKE '%renal insufficiency%' OR ppath LIKE '%chronic kidney disease%stage 2%'
                             OR ((pval LIKE '%stage 3%' OR pval LIKE '%stage 4%')
                                 AND (ppath LIKE '%kidney%' OR ppath LIKE '%renal%' OR ppath LIKE '%ckd%' OR ppath LIKE '%nephro%'))
                            THEN 1 ELSE 0 END) AS phx_ckd_true_renal_any,
                   MAX(CASE WHEN (pval LIKE '%stage 3%' OR pval LIKE '%stage 4%')
                             AND NOT (ppath LIKE '%kidney%' OR ppath LIKE '%renal%' OR ppath LIKE '%ckd%' OR ppath LIKE '%nephro%')
                            THEN 1 ELSE 0 END) AS phx_stage34_nonrenal_hit
            FROM phx_rows GROUP BY cohort_stay_id
        ),
        bnp72 AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS bnp_le72
            FROM b JOIN eicu.lab l ON b.cohort_stay_id = l.patientunitstayid
            WHERE LOWER(COALESCE(l.labname, '')) LIKE '%bnp%'
              AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -1440.0 AND 4320.0
        ),
        ino72 AS (
            SELECT DISTINCT b.cohort_stay_id, 1 AS inotrope_le72
            FROM b JOIN eicu.infusionDrug i ON b.cohort_stay_id = i.patientunitstayid
            WHERE (LOWER(COALESCE(i.drugname, '')) LIKE '%dobutamine%' OR LOWER(COALESCE(i.drugname, '')) LIKE '%milrinone%')
              AND TRY_CAST(i.infusionoffset AS DOUBLE) <= 4320.0
        ),
        loop72 AS (
            SELECT DISTINCT cohort_stay_id, 1 AS iv_loop_le72 FROM (
                SELECT b.cohort_stay_id
                FROM b JOIN eicu.infusionDrug i ON b.cohort_stay_id = i.patientunitstayid
                WHERE (LOWER(COALESCE(i.drugname,'')) LIKE '%furosemide%' OR LOWER(COALESCE(i.drugname,'')) LIKE '%lasix%'
                       OR LOWER(COALESCE(i.drugname,'')) LIKE '%bumetanide%' OR LOWER(COALESCE(i.drugname,'')) LIKE '%torsemide%')
                  AND TRY_CAST(i.infusionoffset AS DOUBLE) <= 4320.0
                UNION
                SELECT b.cohort_stay_id
                FROM b JOIN eicu.medication m ON b.cohort_stay_id = m.patientunitstayid
                WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
                  AND TRY_CAST(m.drugstartoffset AS DOUBLE) <= 4320.0
                  AND (LOWER(COALESCE(m.drugname,'')) LIKE '%furosemide%' OR LOWER(COALESCE(m.drugname,'')) LIKE '%lasix%'
                       OR LOWER(COALESCE(m.drugname,'')) LIKE '%bumetanide%' OR LOWER(COALESCE(m.drugname,'')) LIKE '%torsemide%')
                  AND (LOWER(COALESCE(m.routeadmin,'')) LIKE '%iv%' OR LOWER(COALESCE(m.routeadmin,'')) LIKE '%intraven%'
                       OR COALESCE(TRIM(CAST(m.routeadmin AS VARCHAR)), '') = '')
            )
        )
        SELECT b.cohort_stay_id, b.lock_ckd, b.lock_shock,
               CASE WHEN b.apache_dx LIKE '%cardiogenic shock%' THEN 1 ELSE 0 END AS apache_shock,
               CASE WHEN b.apache_dx LIKE '%heart failure%' OR b.apache_dx LIKE '%cardiogenic%'
                         OR b.apache_dx LIKE '%pulmonary edema%' OR b.apache_dx LIKE '%chf%'
                         OR b.apache_dx LIKE '%cardiomyopathy%' THEN 1 ELSE 0 END AS apache_cardiac,
               CASE WHEN b.unittype_l LIKE '%ccu%' OR b.unittype_l LIKE '%cardiac%'
                         OR b.unittype_l LIKE '%cticu%' OR b.unittype_l LIKE '%csicu%'
                         OR b.unittype_l LIKE '%cardio%' THEN 1 ELSE 0 END AS cardiac_icu_unit,
               COALESCE(a.admdx_shock_any, 0) AS admdx_shock_any,
               COALESCE(a.admdx_shock_le72, 0) AS admdx_shock_le72,
               COALESCE(a.admdx_cardiac_le72, 0) AS admdx_cardiac_le72,
               COALESCE(d.dx_shock_any, 0) AS dx_shock_any,
               COALESCE(d.dx_shock_le72, 0) AS dx_shock_le72,
               COALESCE(d.dx_shock_gt72, 0) AS dx_shock_gt72,
               COALESCE(d.dx_cardiac_le72, 0) AS dx_cardiac_le72,
               COALESCE(d.dx_ckd_sql_any, 0) AS dx_ckd_sql_any,
               COALESCE(d.dx_ckd_sql_le72, 0) AS dx_ckd_sql_le72,
               COALESCE(d.dx_ckd_sql_gt72, 0) AS dx_ckd_sql_gt72,
               COALESCE(d.dx_ckd_true_renal_any, 0) AS dx_ckd_true_renal_any,
               COALESCE(d.dx_ckd_true_renal_le72, 0) AS dx_ckd_true_renal_le72,
               COALESCE(d.dx_stage34_nonrenal_hit, 0) AS dx_stage34_nonrenal_hit,
               COALESCE(d.nr_ctx_oncology, 0) AS nr_ctx_oncology,
               COALESCE(d.nr_ctx_ulcer_wound, 0) AS nr_ctx_ulcer_wound,
               COALESCE(d.nr_ctx_cardiovascular, 0) AS nr_ctx_cardiovascular,
               COALESCE(d.nr_ctx_pulmonary, 0) AS nr_ctx_pulmonary,
               COALESCE(p.phx_ckd_sql_any, 0) AS phx_ckd_sql_any,
               COALESCE(p.phx_ckd_sql_le72, 0) AS phx_ckd_sql_le72,
               COALESCE(p.phx_ckd_sql_gt72, 0) AS phx_ckd_sql_gt72,
               COALESCE(p.phx_ckd_true_renal_any, 0) AS phx_ckd_true_renal_any,
               COALESCE(p.phx_stage34_nonrenal_hit, 0) AS phx_stage34_nonrenal_hit,
               COALESCE(bn.bnp_le72, 0) AS bnp_le72,
               COALESCE(ino.inotrope_le72, 0) AS inotrope_le72,
               COALESCE(lp.iv_loop_le72, 0) AS iv_loop_le72
        FROM b
        LEFT JOIN adx a ON b.cohort_stay_id = a.cohort_stay_id
        LEFT JOIN dx_flags d ON b.cohort_stay_id = d.cohort_stay_id
        LEFT JOIN phx_flags p ON b.cohort_stay_id = p.cohort_stay_id
        LEFT JOIN bnp72 bn ON b.cohort_stay_id = bn.cohort_stay_id
        LEFT JOIN ino72 ino ON b.cohort_stay_id = ino.cohort_stay_id
        LEFT JOIN loop72 lp ON b.cohort_stay_id = lp.cohort_stay_id
    """).df()

    # Derived indicators per stay
    per_stay["dx_explicit_cardiac_le72"] = (
        (per_stay["apache_cardiac"] == 1) | (per_stay["admdx_cardiac_le72"] == 1) | (per_stay["dx_cardiac_le72"] == 1)
    ).astype(int)
    per_stay["eicu_early_identifiable_le72h"] = (
        (per_stay["dx_explicit_cardiac_le72"] == 1)
        | (per_stay["bnp_le72"] == 1)
        | (per_stay["inotrope_le72"] == 1)
        | (per_stay["iv_loop_le72"] == 1)
        | (per_stay["cardiac_icu_unit"] == 1)
    ).astype(int)
    per_stay["any_nonrenal_stage34_hit"] = (
        (per_stay["dx_stage34_nonrenal_hit"] == 1) | (per_stay["phx_stage34_nonrenal_hit"] == 1)
    ).astype(int)
    per_stay["true_renal_ckd_any"] = (
        (per_stay["dx_ckd_true_renal_any"] == 1) | (per_stay["phx_ckd_true_renal_any"] == 1)
    ).astype(int)
    per_stay["ckd_solely_nonrenal_stage34_false_hit"] = (
        (per_stay["lock_ckd"] == 1) & (per_stay["any_nonrenal_stage34_hit"] == 1) & (per_stay["true_renal_ckd_any"] == 0)
    ).astype(int)
    return per_stay, {}


def summarise_eicu_dx_audit(df: pd.DataFrame, mask_col: str | None = None) -> dict[str, Any]:
    """Strictly aggregate & DUA-masked summary of eICU stage 3/4 false hits, shock/CKD timing, and <=72h clues."""
    sub = df if mask_col is None else df[df[mask_col] == 1]
    n = len(sub)
    sh = sub[sub["lock_shock"] == 1]
    ck = sub[sub["lock_ckd"] == 1]
    n_sh, n_ck = len(sh), len(ck)

    sh_adm = (sh["apache_shock"] == 1) | (sh["admdx_shock_any"] == 1)
    sh_dx_le72 = sh["dx_shock_le72"] == 1
    sh_dx_gt72_only = (~sh_adm) & (~sh_dx_le72) & (sh["dx_shock_gt72"] == 1)
    sh_avail_le72 = sh_adm | sh_dx_le72

    ck_phx = ck["phx_ckd_sql_any"] == 1
    ck_phx_le72 = ck["phx_ckd_sql_le72"] == 1
    ck_phx_gt72_only = (~ck_phx_le72) & (ck["phx_ckd_sql_gt72"] == 1)
    ck_dx_le72 = ck["dx_ckd_sql_le72"] == 1
    ck_dx_gt72_only = (~ck_phx) & (~ck_dx_le72) & (ck["dx_ckd_sql_gt72"] == 1)
    ck_avail_le72 = ck_phx_le72 | ck_dx_le72

    nr_sole = sub["ckd_solely_nonrenal_stage34_false_hit"] == 1
    nr_any = sub["any_nonrenal_stage34_hit"] == 1
    nr_dx = sub["dx_stage34_nonrenal_hit"] == 1
    nr_phx = sub["phx_stage34_nonrenal_hit"] == 1

    def _entry(k: int, denom: int) -> dict[str, Any]:
        if 0 < denom < SMALL_CELL:
            return {"n_masked": mask_n(k), "pct": None}
        return {"n_masked": mask_n(k), "pct": pct_safe(k, denom)}

    return {
        "n_cohort_masked": mask_n(n),
        "eicu_stage34_text_misclassification_audit": {
            "total_baseline_ckd_flag_1": _entry(n_ck, n),
            "any_nonrenal_stage34_text_hit_in_cohort": _entry(int(nr_any.sum()), n),
            "dx_diagnosisstring_nonrenal_stage34_hit": _entry(int(nr_dx.sum()), n),
            "phx_valuetext_nonrenal_stage34_hit": _entry(int(nr_phx.sum()), n),
            "baseline_ckd_solely_from_nonrenal_stage34_false_hit": _entry(int(nr_sole.sum()), n),
            "solely_false_hit_share_of_flagged_ckd": _entry(int(nr_sole.sum()), n_ck),
            "nonrenal_stage34_context_categories_among_solely_false_hits": {
                "oncology_cancer_stage34": _entry(int((nr_sole & (sub["nr_ctx_oncology"] == 1)).sum()), max(1, int(nr_sole.sum()))),
                "pressure_ulcer_or_wound_stage34": _entry(int((nr_sole & (sub["nr_ctx_ulcer_wound"] == 1)).sum()), max(1, int(nr_sole.sum()))),
                "cardiovascular_nyha_or_htn_stage34": _entry(int((nr_sole & (sub["nr_ctx_cardiovascular"] == 1)).sum()), max(1, int(nr_sole.sum()))),
                "pulmonary_copd_stage34": _entry(int((nr_sole & (sub["nr_ctx_pulmonary"] == 1)).sum()), max(1, int(nr_sole.sum()))),
            },
        },
        "eicu_shock_source_and_timing_among_flagged": {
            "n_shock_flagged_masked": mask_n(n_sh),
            "pct_of_cohort": pct_safe(n_sh, n),
            "from_apacheadmissiondx": _entry(int((sh["apache_shock"] == 1).sum()), n_sh),
            "from_admissionDx_any": _entry(int((sh["admdx_shock_any"] == 1).sum()), n_sh),
            "from_admissionDx_le72h": _entry(int((sh["admdx_shock_le72"] == 1).sum()), n_sh),
            "from_diagnosis_offset_le72h": _entry(int(sh_dx_le72.sum()), n_sh),
            "from_diagnosis_offset_gt72h_only": _entry(int(sh_dx_gt72_only.sum()), n_sh),
            "available_by_72h_total": _entry(int(sh_avail_le72.sum()), n_sh),
        },
        "eicu_ckd_source_and_timing_among_flagged": {
            "n_ckd_flagged_masked": mask_n(n_ck),
            "pct_of_cohort": pct_safe(n_ck, n),
            "from_pastHistory_any": _entry(int(ck_phx.sum()), n_ck),
            "from_pastHistory_offset_le72h_or_null": _entry(int(ck_phx_le72.sum()), n_ck),
            "from_pastHistory_offset_gt72h_only": _entry(int(ck_phx_gt72_only.sum()), n_ck),
            "from_diagnosis_offset_le72h": _entry(int(ck_dx_le72.sum()), n_ck),
            "from_diagnosis_offset_gt72h_only": _entry(int(ck_dx_gt72_only.sum()), n_ck),
            "available_by_72h_total": _entry(int(ck_avail_le72.sum()), n_ck),
            "true_renal_context_any": _entry(int((ck["true_renal_ckd_any"] == 1).sum()), n_ck),
        },
        "eicu_early_identifiable_le72h_clues": {
            "explicit_cardiac_dx_le72h": _entry(int((sub["dx_explicit_cardiac_le72"] == 1).sum()), n),
            "bnp_or_ntprobnp_le72h": _entry(int((sub["bnp_le72"] == 1).sum()), n),
            "inotrope_infusion_le72h": _entry(int((sub["inotrope_le72"] == 1).sum()), n),
            "iv_loop_diuretic_le72h": _entry(int((sub["iv_loop_le72"] == 1).sum()), n),
            "dedicated_cardiac_or_csicu_unit": _entry(int((sub["cardiac_icu_unit"] == 1).sum()), n),
            "any_early_identifiable_clue_le72h": _entry(int((sub["eicu_early_identifiable_le72h"] == 1).sum()), n),
        },
    }


# ==============================================================================
# 3. Extended KDIGO + Post-72h Strictly In-Hospital SCr Derivation (in-memory)
# ==============================================================================
def _group_arrays(df: pd.DataFrame, cols: tuple[str, str]) -> dict[Any, tuple[np.ndarray, np.ndarray]]:
    if df.empty:
        return {}
    d = df.dropna(subset=list(cols)).sort_values(["cohort_stay_id", cols[0]], kind="mergesort")
    return {sid: (g[cols[0]].to_numpy(dtype=float), g[cols[1]].to_numpy(dtype=float)) for sid, g in d.groupby("cohort_stay_id", sort=False)}


def derive_v6_per_stay_kdigo_and_post72_scr(
    lock: pd.DataFrame,
    raw: dict[str, pd.DataFrame],
    hosp_end: pd.Series,
    tag: str,
) -> pd.DataFrame:
    scr_g = _group_arrays(raw["scr"], ("t", "v"))
    uo_g = _group_arrays(raw["uo"], ("t", "ml"))
    wt = raw["wt"].set_index("cohort_stay_id")
    rows = []
    empty = (np.array([], dtype=float), np.array([], dtype=float))
    ids = lock["cohort_stay_id"].to_numpy()
    he = hosp_end.to_numpy(dtype=float)

    for i, sid in enumerate(ids):
        if i and i % 2500 == 0:
            log(f"{tag}: strict KDIGO + strict-anuria pathway + post-72h in-hosp SCr progress {i}/{len(ids)}")
        st, sv = scr_g.get(sid, empty)
        bound = min(HORIZON_HR, he[i]) if np.isfinite(he[i]) else HORIZON_HR
        keep = (st <= 0.0) | (st <= bound)
        st, sv = st[keep], sv[keep]
        base, src = baseline_scr(st, sv)
        sc = scr_channel_v5(st, sv, base, 72.0)

        # Strictly post-72h AND strictly <= min(672, death/discharge) in-hospital SCr
        p72_mask = (st > 72.0) & (st <= bound)
        has_p72 = int(p72_mask.any())
        last_p72_scr = float(sv[p72_mask][-1]) if has_p72 else np.nan
        scr2x_p72 = np.nan
        if has_p72 and np.isfinite(base) and base > 0.0:
            scr2x_p72 = float(last_p72_scr >= 2.0 * base)

        # 48-h SCr channel check (strictly (0, 48] h)
        has_scr_gt0_le48 = int(((st > 0.0) & (st <= 48.0)).any())

        ut, um = uo_g.get(sid, empty)
        k72 = ut <= 72.0
        w = float(wt.loc[sid, "weight_kg"]) if sid in wt.index else float("nan")
        uc = uo_channel_v5(ut[k72], um[k72], w, 72)
        kd = combine_kdigo_v5(sc, uc)

        # Exact 12-h zero-mL anuria directional pathway (Module 2)
        se, ue = int(sc["scr_eval"]), int(uc["uo_eval"])
        ss = sc["scr_stage"] if se else np.nan
        us_a = uc["uo_stage_strict_anuria"] if ue else np.nan
        kd_a = kd["kd72s_strict_anuria"]
        pw_anuria = "not_applicable"
        if np.isfinite(kd_a) and kd_a >= 1:
            s_hit = se and ss >= kd_a
            u_hit = ue and us_a >= kd_a
            if s_hit and u_hit:
                pw_anuria = "both"
            elif s_hit and ue:
                pw_anuria = "scr_only"
            elif u_hit and se:
                pw_anuria = "uo_only"
            elif s_hit and not ue:
                pw_anuria = "scr_stage_uo_not_assessable"
            else:
                pw_anuria = "uo_stage_scr_not_assessable"

        rows.append({
            "cohort_stay_id": sid,
            "base_scr_strict": base,
            "baseline_src_strict": src,
            "scr72_last": sc["scr_last_val"],
            "scr72_t_last": sc["scr_t_last"],
            "scr_eval": se,
            "uo_eval": ue,
            "uo72_rate_mean": uc["uo_rate_mean"],
            "uo72_total_ml": uc["uo_total_ml"],
            "uo_hours_covered": uc["uo_hours_covered"],
            "kd72s_strict_anuria_pathway_dir": pw_anuria,
            "has_scr_post72_in_hosp": has_p72,
            "last_scr_post72_in_hosp": last_p72_scr,
            "scr2x_post72_in_hosp": scr2x_p72,
            "has_scr_gt0_le48": has_scr_gt0_le48,
            **kd,
        })
    return pd.DataFrame(rows)


# ==============================================================================
# 4. Module 4.3A: Audit v5_02_prep.py kdigo48=0 when BOTH SCr & UO Missing
# ==============================================================================
def audit_48h_both_missing_kdigo0(
    s48_df: pd.DataFrame,
    p5_df: pd.DataFrame,
    wide_df: pd.DataFrame,
    has_scr_gt0_le48_map: dict[Any, int],
) -> dict[str, Any]:
    """Count stays in v5_02_prep.py where BOTH SCr and UO channels are missing and kdigo_stage_48h_strict == 0."""
    d = wide_df[["cohort_stay_id", "icu_los_hours", "hosp_disch_hr_from_icu", "in_hosp_death_hr_from_icu", "death_in_hosp"]].merge(
        s48_df[["cohort_stay_id", "baseline_scr_s48", "scr_last_s48", "scr_stage_s48", "uo_stage_s48", "kdigo_stage_48h_strict"]],
        on="cohort_stay_id", how="inner",
    ).merge(p5_df[["cohort_stay_id", "v5_pre_krt_hr"]], on="cohort_stay_id", how="left")

    icu_los = pd.to_numeric(d["icu_los_hours"], errors="coerce")
    eff_dis = pd.to_numeric(d["hosp_disch_hr_from_icu"], errors="coerce")
    eff_dis = eff_dis.where(eff_dis.notna() & (eff_dis > 0), icu_los.where(icu_los.notna() & (icu_los > 0), 672.0))
    t_dth = pd.to_numeric(d["in_hosp_death_hr_from_icu"], errors="coerce").where(d["death_in_hosp"] == 1)
    t_pre = pd.to_numeric(d["v5_pre_krt_hr"], errors="coerce")

    at_A48 = (icu_los > 48.0) & (t_dth.isna() | (t_dth > 48.0)) & (t_pre.isna() | (t_pre > 48.0))
    at_B48 = (eff_dis > 48.0) & (t_dth.isna() | (t_dth > 48.0)) & (t_pre.isna() | (t_pre > 48.0))

    has_gt0 = d["cohort_stay_id"].map(has_scr_gt0_le48_map).fillna(0).astype(int)
    scr_ok_prep = d["baseline_scr_s48"].notna() & (has_gt0 == 1)
    scr_ok_any48 = d["baseline_scr_s48"].notna() & d["scr_last_s48"].notna()
    uo_ok = d["uo_stage_s48"].notna()
    kd0 = pd.to_numeric(d["kdigo_stage_48h_strict"], errors="coerce") == 0

    def _summ(mask: pd.Series) -> dict[str, Any]:
        n = int(mask.sum())
        both_miss_strict = mask & (~scr_ok_prep) & (~uo_ok)
        both_miss_any48 = mask & (~scr_ok_any48) & (~uo_ok)
        both_miss_kd0 = both_miss_strict & kd0
        scr_miss = mask & (~scr_ok_prep)
        uo_miss = mask & (~uo_ok)
        both_ok = mask & scr_ok_prep & uo_ok
        return {
            "n_masked": mask_n(n),
            "both_scr_and_uo_missing_strict_gt0_48h_n_masked": mask_n(int(both_miss_strict.sum())),
            "both_scr_and_uo_missing_strict_gt0_48h_pct": pct_safe(int(both_miss_strict.sum()), n),
            "both_scr_and_uo_missing_set_to_kdigo48_eq_0_n_masked": mask_n(int(both_miss_kd0.sum())),
            "both_scr_and_uo_missing_set_to_kdigo48_eq_0_pct": pct_safe(int(both_miss_kd0.sum()), n),
            "both_missing_including_t0_scr_n_masked": mask_n(int(both_miss_any48.sum())),
            "scr_channel_missing_n_masked": mask_n(int(scr_miss.sum())),
            "scr_channel_missing_pct": pct_safe(int(scr_miss.sum()), n),
            "uo_channel_missing_n_masked": mask_n(int(uo_miss.sum())),
            "uo_channel_missing_pct": pct_safe(int(uo_miss.sum()), n),
            "both_channels_assessable_n_masked": mask_n(int(both_ok.sum())),
            "both_channels_assessable_pct": pct_safe(int(both_ok.sum()), n),
        }

    return {
        "full_wide_cohort": _summ(pd.Series(True, index=d.index)),
        "suite_A48_strict_index_icu": _summ(at_A48),
        "suite_B48_hospital_wide_extended": _summ(at_B48),
    }


# ==============================================================================
# 5. Main Driver
# ==============================================================================
def main(argv: list[str] | None = None) -> int:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["mock", "real"], required=True)
    ap.add_argument("--env-file", default=None)
    ap.add_argument("--processed-root", default=str(REPO_ROOT / "data" / "processed"))
    ap.add_argument("--outdir", default=str(REPO_ROOT / "results" / "v6_final"))
    ap.add_argument("--n-boot", type=int, default=None)
    ap.add_argument("--n-boot-48h", type=int, default=None)
    ap.add_argument("--num-trees", type=int, default=None)
    ap.add_argument("--cores", type=int, default=None)
    args = ap.parse_args(argv)

    n_boot = args.n_boot if args.n_boot is not None else (40 if args.mode == "mock" else 1000)
    n_boot_48h = args.n_boot_48h if args.n_boot_48h is not None else (40 if args.mode == "mock" else 400)
    num_trees = args.num_trees if args.num_trees is not None else (200 if args.mode == "mock" else 1500)
    cores = args.cores if args.cores is not None else (2 if args.mode == "mock" else 8)
    log(f"Starting v6_01 (mode={args.mode}, n_boot={n_boot}, n_boot_48h={n_boot_48h}, num_trees={num_trees}, cores={cores})")

    m_dir, e_dir = resolve_dirs(args.mode, Path(args.env_file) if args.env_file else None)
    proc = Path(args.processed_root) / args.mode
    lock_dir = proc / "v3_unified"
    m_lock = pd.read_parquet(lock_dir / "mimic_v3_locked.parquet")
    e_lock = pd.read_parquet(lock_dir / "eicu_v3_locked.parquet")
    e_hattrs = pd.read_parquet(lock_dir / "eicu_hospital_attrs.parquet")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. Raw extraction reusing v5_01 extractors + Module 1 eICU diagnosis timing/false-hit query
    con = duckdb.connect(":memory:")
    con.execute(f"PRAGMA threads={max(1, min(cores, 8))};")
    m_raw = extract_mimic_raw_v5(con, m_dir, m_lock)
    e_raw = extract_eicu_raw_v5(con, e_dir, e_lock)
    e_dx_per_stay, _ = extract_eicu_dx_timing_and_clues(con, e_dir, e_lock)
    con.close()
    log(f"Raw extraction done: MIMIC SCr={len(m_raw['scr'])}, UO={len(m_raw['uo'])}; eICU SCr={len(e_raw['scr'])}, UO={len(e_raw['uo'])}")

    analysis: dict[str, pd.DataFrame] = {}
    has_scr_48_maps: dict[str, dict[Any, int]] = {}
    for tag, lock, raw, is_e in (("mimic", m_lock, m_raw, False), ("eicu", e_lock, e_raw, True)):
        d = lock.merge(raw["krt"], on="cohort_stay_id", how="left")
        if is_e:
            raw_h = pd.to_numeric(d["raw_hospital"], errors="coerce")
            lock_h = pd.to_numeric(d["hospitalid"], errors="coerce")
            d["hospitalid"] = raw_h.where(raw_h.notna(), lock_h)
            ha = e_hattrs[["hospitalid", "tx_cov", "pos_intake_cov"]].drop_duplicates("hospitalid").copy()
            ha["hospitalid"] = pd.to_numeric(ha["hospitalid"], errors="coerce")
            d = d.drop(columns=[c for c in ("tx_cov", "pos_intake_cov") if c in d.columns]).merge(ha, on="hospitalid", how="left")
            d["pos_intake_cov"] = pd.to_numeric(d["pos_intake_cov"], errors="coerce").fillna(0.0)
            d["tx_cov"] = pd.to_numeric(d["tx_cov"], errors="coerce").fillna(0.0)
            d = d.merge(e_dx_per_stay[["cohort_stay_id", "eicu_early_identifiable_le72h", "ckd_solely_nonrenal_stage34_false_hit"]], on="cohort_stay_id", how="left")
        else:
            d["eicu_early_identifiable_le72h"] = 1
            d["ckd_solely_nonrenal_stage34_false_hit"] = 0

        dflag = pd.to_numeric(d["death_in_hosp"], errors="coerce").fillna(0).astype(int)
        t_death = pd.to_numeric(d["in_hosp_death_hr_from_icu"], errors="coerce").where(dflag == 1)
        hosp_end = t_death.where(t_death.notna(), pd.to_numeric(d["v3_eff_disch_hr"], errors="coerce"))
        kd = derive_v6_per_stay_kdigo_and_post72_scr(d, raw, hosp_end, tag)
        has_scr_48_maps[tag] = dict(zip(kd["cohort_stay_id"], kd["has_scr_gt0_le48"]))
        d = d.merge(kd, on="cohort_stay_id", how="left")
        d = build_risk_sets_v5(d)
        d["cohort"] = tag
        analysis[tag] = d
        log(f"{tag}: N={len(d)}, A72={int(d['rsA72'].sum())}, B72={int(d['rsB72'].sum())}")

    # Module 1 eICU diagnosis misclassification & timing audit (Overall, Risk Set A, Stage 3 A)
    e_audit_df = e_dx_per_stay.merge(
        analysis["eicu"][["cohort_stay_id", "rsA72", "kd72s"]],
        on="cohort_stay_id", how="left",
    )
    e_audit_df["rsA72_stage3"] = ((e_audit_df["rsA72"] == 1) & (e_audit_df["kd72s"] == 3.0)).astype(int)
    eicu_dx_timing_audit = {
        "overall_trajectory_cohort": summarise_eicu_dx_audit(e_audit_df, None),
        "riskset_A_72h": summarise_eicu_dx_audit(e_audit_df, "rsA72"),
        "riskset_A_stage3": summarise_eicu_dx_audit(e_audit_df, "rsA72_stage3"),
    }

    # 2. Run unmodified v5_02_prep.py into 0700 temp dir for Module 4 (48-h both-missing audit & A48 no-furo)
    tmp = Path(tempfile.mkdtemp(prefix="v6_01_"))
    os.chmod(tmp, stat.S_IRWXU)
    try:
        prep48_dir = tmp / "prep48"
        prep48_dir.mkdir(mode=0o700, parents=True, exist_ok=True)
        py_bin = str(REPO_ROOT / ".venv" / "bin" / "python") if (REPO_ROOT / ".venv" / "bin" / "python").is_file() else sys.executable
        p48_cmd = [py_bin, str(V5_02_PREP), "--mode", args.mode, "--out-dir", str(prep48_dir), "--cores", str(cores)]
        if args.env_file:
            p48_cmd.extend(["--env-file", args.env_file])
        log("Running read-only v5_02_prep.py into 0700 temp dir for Module 4 48-h checks...")
        rc_p48 = subprocess.run(p48_cmd, cwd=REPO_ROOT, text=True, check=False).returncode
        if rc_p48 != 0:
            raise RuntimeError(f"v5_02_prep.py failed with exit code {rc_p48}")

        m_wide = pd.read_parquet(proc / "mimic" / "cohort_wide.parquet")
        e_wide = pd.read_parquet(proc / "eicu" / "cohort_wide.parquet")
        m_s48 = pd.read_parquet(prep48_dir / "mimic_strict48_clean.parquet")
        e_s48 = pd.read_parquet(prep48_dir / "eicu_strict48_clean.parquet")
        m_p5 = pd.read_parquet(prep48_dir / "v5_02_prep_mimic.parquet")
        e_p5 = pd.read_parquet(prep48_dir / "v5_02_prep_eicu.parquet")

        kdigo48_both_missing_audit = {
            "mimic_iv": audit_48h_both_missing_kdigo0(m_s48, m_p5, m_wide, has_scr_48_maps["mimic"]),
            "eicu_crd": audit_48h_both_missing_kdigo0(e_s48, e_p5, e_wide, has_scr_48_maps["eicu"]),
            "note": "Audits stays where BOTH 0-48 h SCr (baseline + >0..48 h SCr) and 0-48 h UO channels were unassessable yet v5_02_prep.py assigned kdigo_stage_48h_strict = 0 via COALESCE(..., 0).",
        }

        # Write unified v6 72-h analysis parquet to temp dir
        keep_cols = [
            "cohort", "cohort_stay_id", "traj_class", "age_years", "gender",
            "baseline_ckd_flag", "has_cardiogenic_shock",
            "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0",
            "icu_los_hours", "is_cardiac_icu",
            "eicu_early_identifiable_le72h", "ckd_solely_nonrenal_stage34_false_hit",
            "kd72s", "kd72s_strict_anuria", "kd72s_scr_only", "kd72s_uo_only",
            "kd72s_pathway_dir", "kd72s_strict_anuria_pathway_dir",
            "status_at_72h", "status_at_72h_no_aki_detail",
            "recent_scr_eval_48_72", "recent_uo_eval_60_72",
            "base_scr_strict", "scr72_last", "uo72_rate_mean", "scr_eval", "uo_eval",
            "has_scr_post72_in_hosp", "scr2x_post72_in_hosp",
            "rsA72", "A72_tm", "A72_st",
            "rsB72", "B72_tm_ext", "B72_st_ext",
        ]
        frames = []
        for tag, d in analysis.items():
            dd = d.copy()
            for opt in ("hospitalid", "tx_cov", "pos_intake_cov"):
                if opt not in dd.columns:
                    dd[opt] = np.nan
            frames.append(dd[keep_cols + ["hospitalid", "tx_cov", "pos_intake_cov"]])
        ana = pd.concat(frames, ignore_index=True)
        str_cols = {
            "cohort", "gender", "kd72s_pathway_dir", "kd72s_strict_anuria_pathway_dir",
            "status_at_72h", "status_at_72h_no_aki_detail",
        }
        for c in ana.columns:
            if c in str_cols:
                ana[c] = ana[c].astype(str)
            else:
                ana[c] = pd.to_numeric(ana[c], errors="coerce").astype(float)
        ana_pq = tmp / "v6_01_analysis.parquet"
        ana.to_parquet(ana_pq, index=False)

        r_out = tmp / "v6_01_r_results.json"
        r_cmd = [
            find_rscript(), str(R_HELPER),
            "--mode", args.mode,
            "--analysis-pq", str(ana_pq),
            "--prep48-dir", str(prep48_dir),
            "--proc-dir", str(proc),
            "--out-json", str(r_out),
            "--n-boot", str(n_boot),
            "--n-boot-48h", str(n_boot_48h),
            "--num-trees", str(num_trees),
            "--cores", str(cores),
        ]
        log("Launching v6_01_stats.R ...")
        rc_r = subprocess.run(r_cmd, cwd=REPO_ROOT, text=True, check=False).returncode
        if rc_r != 0:
            raise RuntimeError(f"v6_01_stats.R failed with exit code {rc_r}")
        r_res = json.loads(r_out.read_text(encoding="utf-8"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    payload = {
        "audit_id": "v6_01_targeted_checks",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": args.mode,
        "n_boot": n_boot,
        "n_boot_48h": n_boot_48h,
        "num_trees_48h": num_trees,
        "elapsed_sec": round(time.time() - t0, 1),
        "privacy_guard": {
            "individual_rows_exported": False,
            "small_cell_threshold": SMALL_CELL,
            "extrema_excluded": True,
            "temp_dir_destroyed": not tmp.exists(),
        },
        "module1_72h_predictor_timing_and_dx_audit": {
            "sql_eligibility_code_inventory": build_sql_eligibility_inventory(),
            "eicu_diagnosis_misclassification_and_timing": eicu_dx_timing_audit,
            "strict_le72h_5cov_rt72_benchmarks": r_res["module1_rt72_benchmarks"],
        },
        "module2_stage3_pathway_standardisation_expansion": r_res["module2_pathway_std_expansion"],
        "module3_stage3_equal_budget_calibration_and_raw_missing": r_res["module3_budget_cal_rawmiss"],
        "module4_renal_composite_status72_and_48h_checks": {
            "time_aligned_renal_only_composite_riskset_B": r_res["module4_time_aligned_renal_composite"],
            "status72_no_measurable_aki_dual_channel_audit": r_res["module4_no_measurable_aki_dual_channel"],
            "kdigo48_both_channels_missing_zero_audit": kdigo48_both_missing_audit,
            "suite_A48_no_diuretic_log1p_furo_sensitivity": r_res["module4_suite_A48_no_furo"],
        },
        "method_notes": r_res["method_notes"],
    }
    assert_no_forbidden_keys(payload)
    # Automated PhysioNet DUA small-cell (<10) check on every *_masked count field
    bad_cells: list[tuple[str, Any]] = []
    def _scan_masked(obj: Any, path: str = "") -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                p = f"{path}.{k}" if path else k
                if "masked" in k and isinstance(v, (int, float)) and not isinstance(v, bool) and 0 < v < SMALL_CELL:
                    bad_cells.append((p, v))
                _scan_masked(v, p)
        elif isinstance(obj, list):
            for i, el in enumerate(obj):
                _scan_masked(el, f"{path}[{i}]")
    _scan_masked(payload)
    if bad_cells:
        raise RuntimeError(f"DUA SMALL-CELL GUARD FAILED: unmasked 1..9 counts in {bad_cells[:10]}")
    payload["privacy_guard"]["zero_unmasked_small_cells_pass"] = True
    out_file = outdir / "v6_01_targeted_checks.json"
    out_file.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    log(f"Completed v6_01 in {payload['elapsed_sec']} s -> {out_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
