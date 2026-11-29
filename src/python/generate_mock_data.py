"""High-fidelity synthetic data generator for CRS-1 dual-database development.

Generates purely synthetic tables mirroring MIMIC-IV v3.1 (`hosp/` & `icu/`) and
eICU-CRD v2.0 (`core`) schemas under `data/mock/`.

Clinical Simulation Design (default N=300 stays per database):
- 240 eligible CRS-1 target cohort stays:
  * Age >= 18 (including '> 89' / 91y elderly representations)
  * First ICU stay, ICU LOS >= 24h, Acute Heart Failure / Cardiogenic Shock diagnosis
  * Baseline CKD stratification preserved: No CKD (150), CKD Stage 3 (55), CKD Stage 4 (35)
  * 3 latent 72h trajectories across 6 x 12h windows (SCr, 3h urine output for 6h rolling KDIGO,
    MAP, CVP, loop diuretic IV/PO doses, vasopressors for VIS, non-renal SOFA labs/GCS):
      - Class 1 (108, 45%): Rapid decongestion & stable renal function
      - Class 2 (84, 35%): Persistent venous congestion & diuretic resistance
      - Class 3 (48, 20%): Cardiogenic shock & rapid CRS-1 progression
  * Competing outcomes: KDIGO AKI progression, post-admission CRRT initiation, and
    in-hospital mortality (both with and without prior CRRT).
- 60 exclusion edge-case stays (12 per exclusion criterion, all N >= 10):
  * Age < 18 (12), ICU LOS < 24h (12), Repeat ICU stay (12),
    Baseline ESRD / maintenance dialysis / renal transplant (12), Non-AHF ICU control (12).
- Simulates eICU `infusionDrug` mixed units (`mcg/kg/min`, `mcg/min`, `ml/hr`) and string noise.
- Emits strictly sanitized aggregate summary (`N >= 10`, no extrema, no individual IDs) to
  `outputs/aggregates/mock_cohort_summary.json`.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

DEFAULT_SEED = 20261125
MIN_CELL_COUNT = 10


@dataclass(frozen=True)
class SyntheticStaySpec:
    """Internal blueprint for one synthetic ICU stay before formatting into DB tables."""

    idx: int
    cohort_group: str  # 'eligible' or exclusion tag
    ckd_strata: str  # 'No_CKD', 'CKD_Stage_3', 'CKD_Stage_4', 'ESRD'
    traj_class: int  # 1, 2, 3 (0 for non-AHF/excluded)
    age_num: int
    age_eicu_str: str
    gender: str
    weight_kg: float
    los_hours: float
    is_repeat_stay: bool
    has_ahf: bool
    has_shock: bool
    has_esrd_or_tx: bool
    baseline_scr: float
    crrt_initiated: bool
    crrt_offset_hours: float | None
    died_in_hosp: bool
    death_offset_hours: float | None
    kdigo_aki_any: bool
    kdigo_aki_stage23: bool


def _fmt_ts(dt: datetime) -> str:
    return dt.strftime("%Y-%m-%d %H:%M:%S")


def _build_stay_blueprints(n_per_db: int, rng: np.random.Generator) -> list[SyntheticStaySpec]:
    """Construct deterministic clinical phenotypes satisfying N >= 10 per stratum."""
    if n_per_db < 150:
        raise ValueError("`n_per_db` must be >= 150 so all stratified cells maintain N >= 10.")

    n_excl_each = max(10, round(n_per_db * 0.04))
    excl_tags = (
        ["excl_underage"] * n_excl_each
        + ["excl_short_los"] * n_excl_each
        + ["excl_repeat_icu"] * n_excl_each
        + ["excl_esrd_dialysis_tx"] * n_excl_each
        + ["excl_no_ahf"] * n_excl_each
    )
    n_eligible = n_per_db - len(excl_tags)

    # Stratify eligible patients across CKD stages (62.5% No CKD, 23% Stage 3, 14.5% Stage 4)
    n_ckd3 = max(12, round(n_eligible * 0.23))
    n_ckd4 = max(12, round(n_eligible * 0.145))
    n_nockd = n_eligible - n_ckd3 - n_ckd4
    ckd_pool = (["No_CKD"] * n_nockd) + (["CKD_Stage_3"] * n_ckd3) + (["CKD_Stage_4"] * n_ckd4)
    rng.shuffle(ckd_pool)

    # Latent trajectory classes: 45% Class 1, 35% Class 2, 20% Class 3
    n_c1 = round(n_eligible * 0.45)
    n_c2 = round(n_eligible * 0.35)
    n_c3 = n_eligible - n_c1 - n_c2
    traj_pool = ([1] * n_c1) + ([2] * n_c2) + ([3] * n_c3)
    rng.shuffle(traj_pool)

    specs: list[SyntheticStaySpec] = []

    for i in range(n_per_db):
        gender = "M" if rng.random() < 0.56 else "F"
        weight_kg = float(np.round(np.clip(rng.normal(78.0 if gender == "M" else 67.0, 14.0), 45.0, 135.0), 1))

        if i < n_eligible:
            group = "eligible"
            ckd = ckd_pool[i]
            t_class = traj_pool[i]
            raw_age = int(np.clip(rng.normal(71, 12), 24, 93))
            age_num = 91 if raw_age > 89 else raw_age
            age_eicu = "> 89" if raw_age > 89 else str(raw_age)
            is_repeat = False
            has_ahf = True
            has_shock = bool(t_class == 3 or (t_class == 2 and rng.random() < 0.22))
            has_esrd = False

            if ckd == "No_CKD":
                base_scr = float(np.round(np.clip(rng.normal(0.95, 0.18), 0.55, 1.32), 2))
            elif ckd == "CKD_Stage_3":
                base_scr = float(np.round(np.clip(rng.normal(1.75, 0.24), 1.35, 2.28), 2))
            else:
                base_scr = float(np.round(np.clip(rng.normal(2.75, 0.32), 2.25, 3.60), 2))

            # Competing outcomes calibrated by trajectory class, baseline CKD, & Class-3 Atorvastatin HTE
            # (with ~30% early 0-72h CRRT and ~70% post-72h Landmark CRRT + post-72h 28d deaths)
            will_get_atorva = (i % 3 != 0) and (i % 16 != 0)
            ckd_bump = 0.08 if ckd != "No_CKD" else 0.0
            if t_class == 1:
                los_hours = float(np.round(rng.uniform(84.0, 168.0), 1))
                p_crrt, p_death = 0.04 + ckd_bump * 0.5, 0.06
            elif t_class == 2:
                los_hours = float(np.round(rng.uniform(96.0, 216.0), 1))
                atorva_mult = 0.82 if will_get_atorva else 1.05
                p_crrt, p_death = (0.22 + ckd_bump) * atorva_mult, 0.18 * atorva_mult
            else:
                los_hours = float(np.round(rng.uniform(84.0, 240.0), 1))
                atorva_mult = 0.55 if will_get_atorva else 1.22
                p_crrt, p_death = min(0.85, (0.48 + ckd_bump) * atorva_mult), min(0.80, 0.42 * atorva_mult)

            crrt_init = bool(rng.random() < p_crrt)
            died = bool(rng.random() < p_death)

            crrt_hr: float | None = None
            death_hr: float | None = None
            is_early_crrt = (i % 3 == 0)  # ~1/3 early (<=72h) CRRT, ~2/3 post-72h Landmark CRRT
            if crrt_init and died:
                if is_early_crrt:
                    crrt_hr = float(np.round(rng.uniform(28.0, 66.0), 1))
                    death_hr = float(np.round(rng.uniform(78.0, los_hours + 24.0), 1))
                else:
                    crrt_hr = float(np.round(rng.uniform(76.0, max(82.0, los_hours - 8.0)), 1))
                    death_hr = float(np.round(rng.uniform(crrt_hr + 8.0, los_hours + 36.0), 1))
            elif crrt_init:
                if is_early_crrt:
                    crrt_hr = float(np.round(rng.uniform(30.0, 68.0), 1))
                else:
                    crrt_hr = float(np.round(rng.uniform(76.0, max(84.0, los_hours - 4.0)), 1))
            elif died:
                # ~80% post-72h in-hospital deaths (within 28d Landmark window), ~20% early <72h ICU deaths
                if i % 5 == 0:
                    death_hr = float(np.round(rng.uniform(32.0, 68.0), 1))
                else:
                    death_hr = float(np.round(rng.uniform(78.0, los_hours + 36.0), 1))

            aki_any = bool(t_class in (2, 3) or rng.random() < 0.14)
            aki_23 = bool(t_class == 3 or (t_class == 2 and rng.random() < 0.78) or crrt_init)
        else:
            group = excl_tags[i - n_eligible]
            t_class = 1 if rng.random() < 0.6 else 2
            ckd = "ESRD" if group == "excl_esrd_dialysis_tx" else "No_CKD"
            if group == "excl_underage":
                age_num = int(rng.integers(15, 18))
                age_eicu = str(age_num)
            else:
                age_num = int(rng.integers(42, 82))
                age_eicu = str(age_num)

            los_hours = (
                float(np.round(rng.uniform(6.0, 21.0), 1))
                if group == "excl_short_los"
                else float(np.round(rng.uniform(72.0, 144.0), 1))
            )
            is_repeat = group == "excl_repeat_icu"
            has_ahf = group != "excl_no_ahf"
            has_shock = False
            has_esrd = group == "excl_esrd_dialysis_tx"
            base_scr = float(np.round(rng.uniform(4.8, 7.5) if has_esrd else rng.uniform(0.8, 1.2), 2))
            crrt_init = has_esrd
            crrt_hr = -6.0 if has_esrd else None  # Pre-ICU dialysis for ESRD exclusion test
            died = bool(rng.random() < 0.08)
            death_hr = float(np.round(los_hours + 12.0, 1)) if died else None
            aki_any = False
            aki_23 = False

        specs.append(
            SyntheticStaySpec(
                idx=i,
                cohort_group=group,
                ckd_strata=ckd,
                traj_class=t_class,
                age_num=age_num,
                age_eicu_str=age_eicu,
                gender=gender,
                weight_kg=weight_kg,
                los_hours=los_hours,
                is_repeat_stay=is_repeat,
                has_ahf=has_ahf,
                has_shock=has_shock,
                has_esrd_or_tx=has_esrd,
                baseline_scr=base_scr,
                crrt_initiated=crrt_init,
                crrt_offset_hours=crrt_hr,
                died_in_hosp=died,
                death_offset_hours=death_hr,
                kdigo_aki_any=aki_any,
                kdigo_aki_stage23=aki_23,
            )
        )

    return specs


def _simulate_72h_trajectories(
    spec: SyntheticStaySpec, rng: np.random.Generator
) -> dict[str, list[tuple[float, float]]]:
    """Simulate longitudinal physiologic series across 0..72h (6 x 12h windows + 3h urine bins)."""
    max_obs_hr = min(72.0, spec.los_hours)
    if spec.death_offset_hours is not None:
        max_obs_hr = min(max_obs_hr, spec.death_offset_hours)

    scr_points: list[tuple[float, float]] = [(-6.0, spec.baseline_scr)]
    map_points: list[tuple[float, float]] = []
    cvp_points: list[tuple[float, float]] = []
    diuretic_iv_points: list[tuple[float, float]] = []  # (hour_start, mg bolus/infusion over 12h)
    norepi_points: list[tuple[float, float]] = []  # (hour_start, mcg/kg/min)
    dobut_points: list[tuple[float, float]] = []  # (hour_start, mcg/kg/min)
    uo_3h_points: list[tuple[float, float]] = []  # (hour_end, mL over 3h)

    # Realistic inter-individual physiological heterogeneity around class mean
    subj_uo_factor = float(np.clip(rng.normal(1.0, 0.22), 0.55, 1.55))

    for w in range(6):
        win_start = w * 12.0
        if win_start >= max_obs_hr:
            break

        if spec.traj_class == 1:
            map_mu = 78.0 + 1.4 * w
            cvp_mu = 14.2 - 1.1 * w
            furo_mg = max(20.0, 40.0 - 4.0 * w)
            uo_rate = (1.25 - 0.03 * w) * subj_uo_factor
            scr_val = max(0.5, spec.baseline_scr - 0.04 * (w + 1) + rng.normal(0.0, 0.03))
            ne_rate = 0.02 if (spec.has_shock and w == 0) else 0.0
            dob_rate = 2.0 if (spec.has_shock and w <= 1) else 0.0
        elif spec.traj_class == 2:
            map_mu = 68.5 - 0.5 * w
            cvp_mu = 16.0 + 0.65 * w
            furo_mg = 50.0 + 12.0 * w
            uo_rate = (0.52 - 0.02 * w) * subj_uo_factor
            scr_val = spec.baseline_scr + 0.11 * (w + 1) + rng.normal(0.0, 0.03)
            ne_rate = 0.05 + 0.01 * w if (spec.has_shock or w >= 3) else 0.0
            dob_rate = 3.0 if spec.has_shock else 0.0
        else:
            map_mu = 58.0 - 0.7 * w
            cvp_mu = 19.2 + 0.75 * w
            furo_mg = 120.0 + 28.0 * w
            uo_rate = (0.25 - 0.02 * w) * subj_uo_factor
            scr_val = spec.baseline_scr + 0.42 * (w + 1) + rng.normal(0.0, 0.04)
            ne_rate = 0.14 + 0.03 * w
            dob_rate = 5.0 + 0.8 * w

        # Two vital measurements & one SCr measurement per 12h window
        for sub_off in (3.0, 9.0):
            t_hr = win_start + sub_off
            if t_hr <= max_obs_hr:
                map_points.append((t_hr, float(np.round(np.clip(rng.normal(map_mu, 3.2), 38.0, 125.0), 1))))
                # ~3% realistic MCAR missingness on CVP (while keeping >=1 obs in almost all windows)
                if rng.random() > 0.03:
                    cvp_points.append((t_hr, float(np.round(np.clip(rng.normal(cvp_mu, 1.6), 2.0, 32.0), 1))))

        t_lab = min(win_start + 6.0, max_obs_hr)
        scr_points.append((t_lab, float(np.round(max(0.45, scr_val), 2))))
        diuretic_iv_points.append((win_start + 1.0, float(np.round(furo_mg, 1))))

        if ne_rate > 0:
            norepi_points.append((win_start + 0.5, float(np.round(ne_rate, 3))))
        if dob_rate > 0:
            dobut_points.append((win_start + 0.5, float(np.round(dob_rate, 2))))

        # 3-hour urine output buckets (4 buckets per 12h window) for 6h rolling KDIGO UO
        for b in range(4):
            u_end = win_start + (b + 1) * 3.0
            if u_end <= max_obs_hr:
                ml_3h = max(5.0, uo_rate * spec.weight_kg * 3.0 * rng.normal(1.0, 0.10))
                uo_3h_points.append((u_end, float(np.round(ml_3h, 1))))

    # Add a day-5 (108h) creatinine if stay is long enough to test 7-day KDIGO & MAKE28 >=2x baseline
    if spec.los_hours >= 112.0 and (spec.death_offset_hours is None or spec.death_offset_hours >= 112.0):
        last_scr = scr_points[-1][1]
        day5_scr = last_scr * (1.28 if spec.traj_class in (2, 3) else 0.96)
        scr_points.append((108.0, float(np.round(day5_scr, 2))))

    return {
        "scr": scr_points,
        "map": map_points,
        "cvp": cvp_points,
        "diuretic_iv": diuretic_iv_points,
        "norepi": norepi_points,
        "dobut": dobut_points,
        "uo_3h": uo_3h_points,
    }


def _write_mimic_mock(specs: list[SyntheticStaySpec], mimic_root: Path, rng: np.random.Generator) -> None:
    """Write synthetic MIMIC-IV v3.1 `.csv.gz` tables under `hosp/` and `icu/`."""
    hosp_dir = mimic_root / "hosp"
    icu_dir = mimic_root / "icu"
    hosp_dir.mkdir(parents=True, exist_ok=True)
    icu_dir.mkdir(parents=True, exist_ok=True)

    # Dictionary tables
    d_icd_diag = pd.DataFrame(
        [
            ("I5021", 10, "Acute systolic (congestive) heart failure"),
            ("I5023", 10, "Acute on chronic systolic (congestive) heart failure"),
            ("I5031", 10, "Acute diastolic (congestive) heart failure"),
            ("R570", 10, "Cardiogenic shock"),
            ("N183", 10, "Chronic kidney disease, stage 3 (moderate)"),
            ("N184", 10, "Chronic kidney disease, stage 4 (severe)"),
            ("N186", 10, "End stage renal disease"),
            ("Z992", 10, "Dependence on renal dialysis"),
            ("Z940", 10, "Kidney transplant status"),
            ("A419", 10, "Sepsis, unspecified organism"),
            ("N390", 10, "Urinary tract infection, site not specified"),
            ("L8990", 10, "Pressure ulcer of unspecified site, unspecified stage"),
            ("42821", 9, "Acute systolic heart failure"),
            ("5853", 9, "Chronic kidney disease, Stage III (moderate)"),
            ("5854", 9, "Chronic kidney disease, Stage IV (severe)"),
            ("5856", 9, "End stage renal disease"),
        ],
        columns=["icd_code", "icd_version", "long_title"],
    )
    d_icd_proc = pd.DataFrame(
        [
            ("5A1D70Z", 10, "Performance of Urinary Filtration, Intermittent, Less than 6 Hours Per Day"),
            ("5A1D90Z", 10, "Performance of Urinary Filtration, Continuous, Greater than 18 Hours Per Day"),
        ],
        columns=["icd_code", "icd_version", "long_title"],
    )
    d_labitems = pd.DataFrame(
        [
            (50912, "Creatinine", "Blood", "Chemistry"),
            (51006, "Urea Nitrogen", "Blood", "Chemistry"),
            (50885, "Bilirubin, Total", "Blood", "Chemistry"),
            (51265, "Platelet Count", "Blood", "Hematology"),
            (50971, "Potassium", "Blood", "Chemistry"),
            (50983, "Sodium", "Blood", "Chemistry"),
            (50813, "Lactate", "Blood", "Blood Gas"),
            (50820, "pH", "Blood", "Blood Gas"),
            (50821, "pO2", "Blood", "Blood Gas"),
            (50882, "Bicarbonate", "Blood", "Chemistry"),
            (50963, "NTproBNP", "Blood", "Chemistry"),
            (50861, "Alanine Aminotransferase (ALT)", "Blood", "Chemistry"),
            (50878, "Aspartate Aminotransferase (AST)", "Blood", "Chemistry"),
            (50910, "Creatine Kinase (CK)", "Blood", "Chemistry"),
            (50905, "Cholesterol, LDL, Calculated", "Blood", "Chemistry"),
            (50904, "Cholesterol, HDL", "Blood", "Chemistry"),
            (50907, "Cholesterol, Total", "Blood", "Chemistry"),
            (51000, "Triglycerides", "Blood", "Chemistry"),
        ],
        columns=["itemid", "label", "fluid", "category"],
    )
    d_items = pd.DataFrame(
        [
            (220052, "Arterial Blood Pressure mean", "ABPm", "chartevents", "Routine Vital Signs", "mmHg", "Numeric", 70.0, 110.0),
            (220181, "Non Invasive Blood Pressure mean", "NBPm", "chartevents", "Routine Vital Signs", "mmHg", "Numeric", 70.0, 110.0),
            (220074, "Central Venous Pressure", "CVP", "chartevents", "Hemodynamics", "mmHg", "Numeric", 2.0, 8.0),
            (226512, "Admission Weight (Kg)", "Admission Weight (Kg)", "chartevents", "General", "kg", "Numeric", None, None),
            (223835, "Inspired O2 Fraction", "FiO2", "chartevents", "Respiratory", "%", "Numeric", 21.0, 100.0),
            (220739, "GCS - Eye Opening", "Eye Opening", "chartevents", "Neurological", None, "Text", None, None),
            (223900, "GCS - Verbal Response", "Verbal Response", "chartevents", "Neurological", None, "Text", None, None),
            (223901, "GCS - Motor Response", "Motor Response", "chartevents", "Neurological", None, "Text", None, None),
            (226559, "Foley", "Foley", "outputevents", "Output", "ml", "Numeric", None, None),
            (221794, "Furosemide (Lasix)", "Furosemide", "inputevents", "Medications", "mg", "Solution", None, None),
            (221906, "Norepinephrine", "Norepinephrine", "inputevents", "Medications", "mg", "Solution", None, None),
            (221653, "Dobutamine", "Dobutamine", "inputevents", "Medications", "mg", "Solution", None, None),
            (225158, "NaCl 0.9%", "NaCl 0.9%", "inputevents", "Fluids/Intake", "ml", "Solution", None, None),
            (225802, "Dialysis - CRRT", "Dialysis - CRRT", "procedureevents", "Dialysis", None, "Processes", None, None),
        ],
        columns=[
            "itemid", "label", "abbreviation", "linksto", "category",
            "unitname", "param_type", "lownormalvalue", "highnormalvalue",
        ],
    )

    patients_rows: list[dict[str, Any]] = []
    admissions_rows: list[dict[str, Any]] = []
    icustays_rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    proc_icd_rows: list[dict[str, Any]] = []
    lab_rows: list[dict[str, Any]] = []
    rx_rows: list[dict[str, Any]] = []
    chart_rows: list[dict[str, Any]] = []
    out_rows: list[dict[str, Any]] = []
    in_rows: list[dict[str, Any]] = []
    proc_ev_rows: list[dict[str, Any]] = []

    labevent_id = 1000001
    order_id = 500001
    base_epoch = datetime(2150, 1, 1, 8, 0, 0)

    seen_subjects: set[int] = set()
    eligible_subject_ids: list[int] = []

    for spec in specs:
        if spec.is_repeat_stay and eligible_subject_ids:
            # Reuse an existing synthetic subject_id with a later admission/ICU stay (+90 days)
            subject_id = eligible_subject_ids[spec.idx % len(eligible_subject_ids)]
            icu_in = base_epoch + timedelta(days=(spec.idx % 60) + 120, hours=int(rng.integers(0, 12)))
        else:
            subject_id = 90000001 + spec.idx
            if spec.cohort_group == "eligible":
                eligible_subject_ids.append(subject_id)
            icu_in = base_epoch + timedelta(days=spec.idx % 90, hours=int(rng.integers(0, 12)))

        hadm_id = 92000001 + spec.idx
        stay_id = 93000001 + spec.idx

        hosp_in = icu_in - timedelta(hours=4)
        icu_out = icu_in + timedelta(hours=spec.los_hours)
        if spec.died_in_hosp and spec.death_offset_hours is not None:
            death_dt = icu_in + timedelta(hours=spec.death_offset_hours)
            hosp_out = death_dt
            icu_out = min(icu_out, death_dt)
            dod_str = death_dt.strftime("%Y-%m-%d")
            deathtime_str = _fmt_ts(death_dt)
            expire_flag = 1
        else:
            hosp_out = icu_out + timedelta(hours=48)
            # Simulate post-discharge 28d / 90d out-of-hospital mortality in ~10% of discharged Class 2/3 stays
            if spec.cohort_group == "eligible" and spec.traj_class in (2, 3) and (spec.idx % 9 == 0):
                post_days = 18 if (spec.idx % 2 == 0) else 55
                dod_str = (icu_in + timedelta(days=post_days)).strftime("%Y-%m-%d")
            else:
                dod_str = ""
            deathtime_str = ""
            expire_flag = 0

        if subject_id not in seen_subjects:
            seen_subjects.add(subject_id)
            patients_rows.append(
                {
                    "subject_id": subject_id,
                    "gender": spec.gender,
                    "anchor_age": spec.age_num,
                    "anchor_year": 2150,
                    "anchor_year_group": "2017 - 2019",
                    "dod": dod_str,
                }
            )

        admissions_rows.append(
            {
                "subject_id": subject_id,
                "hadm_id": hadm_id,
                "admittime": _fmt_ts(hosp_in),
                "dischtime": _fmt_ts(hosp_out),
                "deathtime": deathtime_str,
                "admission_type": "EW EMER.",
                "admit_provider_id": "P001",
                "admission_location": "EMERGENCY ROOM",
                "discharge_location": "DIED" if expire_flag else "HOME",
                "insurance": "Medicare" if spec.age_num >= 65 else "Private",
                "language": "English",
                "marital_status": "MARRIED",
                "race": "WHITE",
                "edregtime": _fmt_ts(hosp_in - timedelta(hours=3)),
                "edouttime": _fmt_ts(hosp_in),
                "hospital_expire_flag": expire_flag,
            }
        )

        actual_los_days = round((icu_out - icu_in).total_seconds() / 86400.0, 4)
        icustays_rows.append(
            {
                "subject_id": subject_id,
                "hadm_id": hadm_id,
                "stay_id": stay_id,
                "first_careunit": "Coronary Care Unit (CCU)",
                "last_careunit": "Coronary Care Unit (CCU)",
                "intime": _fmt_ts(icu_in),
                "outtime": _fmt_ts(icu_out),
                "los": actual_los_days,
            }
        )

        # ICD diagnoses
        seq = 1
        if spec.has_ahf:
            ahf_code = "I5023" if rng.random() < 0.6 else "I5031"
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": ahf_code, "icd_version": 10})
            seq += 1
        else:
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "A419", "icd_version": 10})
            seq += 1

        if spec.has_shock:
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "R570", "icd_version": 10})
            seq += 1

        if spec.ckd_strata == "CKD_Stage_3":
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "N183", "icd_version": 10})
            seq += 1
        elif spec.ckd_strata == "CKD_Stage_4":
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "N184", "icd_version": 10})
            seq += 1
        elif spec.has_esrd_or_tx:
            esrd_code = str(rng.choice(["N186", "Z992", "Z940"]))
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": esrd_code, "icd_version": 10})
            seq += 1

        # Prespecified Negative Control Outcomes (UTI `N390` ~14%, Pressure Ulcer `L8990` ~12%, N >= 25 each)
        if spec.idx % 7 == 1:
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "N390", "icd_version": 10})
            seq += 1
        if spec.idx % 8 == 2:
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": "L8990", "icd_version": 10})
            seq += 1

        # Phase 8 confounders (deterministic, zero extra RNG draws): ACS/AMI indication (enriched among
        # Atorvastatin initiators) + Charlson components (DM, DM w/ complications, CAD, stroke, COPD, liver, cancer)
        enteral_capable = not ((spec.idx % 3 == 0 and spec.idx % 23 < 9) or (spec.idx % 3 != 0 and spec.idx % 29 == 7))
        phase8_codes: list[str] = []
        if (spec.idx % 3 != 0 and spec.idx % 4 == 1) or spec.idx % 10 == 7:
            phase8_codes.append("I214")
        if spec.idx % 5 == 1:
            phase8_codes.append("E119")
        if spec.idx % 11 == 2:
            phase8_codes.append("E1122")
        if spec.idx % 4 == 1:
            phase8_codes.append("I2510")
        if spec.idx % 13 == 3:
            phase8_codes.append("I639")
        if spec.idx % 7 == 5:
            phase8_codes.append("J449")
        if spec.idx % 17 == 4:
            phase8_codes.append("K7030")
        if spec.idx % 19 == 5:
            phase8_codes.append("C349")
        if spec.idx % 37 == 6:
            phase8_codes.append("C787")
        for p8_code in phase8_codes:
            diag_rows.append({"subject_id": subject_id, "hadm_id": hadm_id, "seq_num": seq, "icd_code": p8_code, "icd_version": 10})
            seq += 1

        # Simulate 72h dynamic trajectories
        series = _simulate_72h_trajectories(spec, rng)

        # Admission weight + non-renal SOFA baseline vitals (GCS, FiO2)
        chart_rows.append(
            {
                "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 101,
                "charttime": _fmt_ts(icu_in + timedelta(minutes=20)),
                "storetime": _fmt_ts(icu_in + timedelta(minutes=25)),
                "itemid": 226512, "value": str(spec.weight_kg), "valuenum": spec.weight_kg, "valueuom": "kg", "warning": 0,
            }
        )
        fio2_val = 60.0 if spec.traj_class == 3 else (40.0 if spec.traj_class == 2 else 28.0)
        for gcs_item, gcs_num in ((220739, 4.0), (223900, 5.0 if spec.traj_class != 3 else 3.0), (223901, 6.0)):
            chart_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 101,
                    "charttime": _fmt_ts(icu_in + timedelta(hours=2)),
                    "storetime": _fmt_ts(icu_in + timedelta(hours=2, minutes=5)),
                    "itemid": gcs_item, "value": str(int(gcs_num)), "valuenum": gcs_num, "valueuom": "", "warning": 0,
                }
            )
        chart_rows.append(
            {
                "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 101,
                "charttime": _fmt_ts(icu_in + timedelta(hours=2)),
                "storetime": _fmt_ts(icu_in + timedelta(hours=2, minutes=5)),
                "itemid": 223835, "value": str(fio2_val), "valuenum": fio2_val, "valueuom": "%", "warning": 0,
            }
        )

        for t_hr, map_v in series["map"]:
            ct = _fmt_ts(icu_in + timedelta(hours=t_hr))
            chart_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 102,
                    "charttime": ct, "storetime": ct, "itemid": 220052,
                    "value": str(map_v), "valuenum": map_v, "valueuom": "mmHg", "warning": 0,
                }
            )
        # Simulate realistic ~50% invasive CVP monitoring prevalence (so `cvp_subcohort` has ~120 stays, >=20 per class)
        if spec.idx % 2 == 0:
            for t_hr, cvp_v in series["cvp"]:
                ct = _fmt_ts(icu_in + timedelta(hours=t_hr))
                chart_rows.append(
                    {
                        "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 102,
                        "charttime": ct, "storetime": ct, "itemid": 220074,
                        "value": str(cvp_v), "valuenum": cvp_v, "valueuom": "mmHg", "warning": 0,
                    }
                )

        # Labs: SCr series + baseline Bilirubin, Platelets, PaO2, BNP, BUN
        for t_hr, scr_v in series["scr"]:
            ct = _fmt_ts(icu_in + timedelta(hours=t_hr))
            lab_rows.append(
                {
                    "labevent_id": labevent_id, "subject_id": subject_id, "hadm_id": hadm_id,
                    "specimen_id": 7000000 + labevent_id, "itemid": 50912, "order_provider_id": "P002",
                    "charttime": ct, "storetime": ct, "value": str(scr_v), "valuenum": scr_v,
                    "valueuom": "mg/dL", "ref_range_lower": 0.5, "ref_range_upper": 1.2,
                    "flag": "abnormal" if scr_v > 1.2 else "", "priority": "STAT", "comments": "",
                }
            )
            labevent_id += 1

        bili_val = round(float(rng.uniform(1.3, 3.2) if spec.traj_class == 3 else rng.uniform(0.4, 1.4)), 2)
        plt_val = round(float(rng.uniform(85.0, 160.0) if spec.traj_class == 3 else rng.uniform(160.0, 290.0)), 1)
        pao2_val = round(float(rng.uniform(68.0, 95.0) if spec.traj_class == 3 else rng.uniform(85.0, 125.0)), 1)
        bnp_val = round(float(rng.uniform(2200.0, 9500.0) if spec.has_ahf else rng.uniform(80.0, 350.0)), 0)
        lac_val = round(float(rng.uniform(2.4, 5.8) if spec.traj_class == 3 else rng.uniform(0.9, 2.1)), 2)
        is_contra = (spec.idx % 16 == 0)
        alt_val = round(float(rng.uniform(240.0, 380.0) if is_contra else rng.uniform(18.0, 65.0)), 1)
        ast_val = round(float(rng.uniform(250.0, 410.0) if is_contra else rng.uniform(20.0, 72.0)), 1)
        ck_val = round(float(rng.uniform(1150.0, 1800.0) if is_contra else rng.uniform(55.0, 240.0)), 1)
        ldl_val = round(float(rng.uniform(70.0, 155.0)), 1)
        hdl_val = round(float(rng.uniform(32.0, 62.0)), 1)
        tchol_val = round(float(ldl_val + hdl_val + 28.0), 1)
        trig_val = round(float(rng.uniform(85.0, 240.0)), 1)

        give_acetazolamide = (
            spec.cohort_group == "eligible"
            and (spec.idx % 3 == 1 or (spec.traj_class == 3 and spec.idx % 2 == 1))
        )
        if spec.idx % 7 == 0 and spec.los_hours >= 88.0:
            acet_start_hr = 76.0
        elif spec.idx % 4 == 1:
            acet_start_hr = 50.0
        else:
            acet_start_hr = 26.0

        bicarb_val = round(25.0 + (spec.idx % 7) * 1.2 + (2.4 if (give_acetazolamide and spec.idx % 3 != 0) else 0.0), 1)
        ph_val = round(7.37 + (spec.idx % 6) * 0.015 + (0.03 if (give_acetazolamide and spec.idx % 2 == 0) else 0.0), 2)

        base_lab_tuples: list[tuple[int, float, str, float, float]] = [
            (50885, bili_val, "mg/dL", 0.2, 1.2),
            (51265, plt_val, "K/uL", 150.0, 400.0),
            (50821, pao2_val, "mmHg", 80.0, 105.0),
            (50882, bicarb_val, "mmol/L", 22.0, 29.0),
            (50820, ph_val, "units", 7.35, 7.45),
            (50861, alt_val, "IU/L", 0.0, 40.0),
            (50878, ast_val, "IU/L", 0.0, 40.0),
            (50910, ck_val, "IU/L", 30.0, 200.0),
            (50905, ldl_val, "mg/dL", 0.0, 100.0),
            (50904, hdl_val, "mg/dL", 40.0, 60.0),
            (50907, tchol_val, "mg/dL", 0.0, 200.0),
            (51000, trig_val, "mg/dL", 0.0, 150.0),
        ]
        # ~50% baseline BNP availability; ~80% baseline Lactate availability (20% missing -> `lactate_missing_flag = 1`)
        if spec.idx % 2 == 0:
            base_lab_tuples.append((50963, bnp_val, "pg/mL", 0.0, 125.0))
        if spec.idx % 5 != 0:
            base_lab_tuples.append((50813, lac_val, "mmol/L", 0.5, 2.0))

        for item_id, val, uom, lo, hi in base_lab_tuples:
            ct = _fmt_ts(icu_in + timedelta(hours=2))
            lab_rows.append(
                {
                    "labevent_id": labevent_id, "subject_id": subject_id, "hadm_id": hadm_id,
                    "specimen_id": 7000000 + labevent_id, "itemid": item_id, "order_provider_id": "P002",
                    "charttime": ct, "storetime": ct, "value": str(val), "valuenum": val,
                    "valueuom": uom, "ref_range_lower": lo, "ref_range_upper": hi,
                    "flag": "", "priority": "STAT", "comments": "",
                }
            )
            labevent_id += 1

        # Urine output (3h intervals; omit window 4 [48.0, 60.0)h in ~8% of stays to verify NULL non-zero-fill!)
        skip_io_w4 = (spec.cohort_group == "eligible" and (spec.idx % 12 == 5))
        for t_hr, uo_ml in series["uo_3h"]:
            if skip_io_w4 and (48.0 <= t_hr < 60.0):
                continue
            adj_uo = round(uo_ml + (65.0 if (give_acetazolamide and spec.traj_class == 3 and t_hr >= acet_start_hr) else 0.0), 1)
            ct = _fmt_ts(icu_in + timedelta(hours=t_hr))
            out_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 103,
                    "charttime": ct, "storetime": ct, "itemid": 226559, "value": adj_uo, "valueuom": "ml",
                }
            )
        max_icu_active_hr = min(spec.los_hours, spec.death_offset_hours if spec.death_offset_hours is not None else 999.0)
        for post_hr in (78.0, 84.0, 90.0, 96.0):
            if post_hr <= max_icu_active_hr:
                base_post_uo = 420.0 if spec.traj_class == 1 else (240.0 if spec.traj_class == 2 else 160.0)
                if give_acetazolamide and post_hr >= acet_start_hr:
                    base_post_uo += 160.0 if spec.traj_class == 3 else 110.0
                ct_p = _fmt_ts(icu_in + timedelta(hours=post_hr))
                out_rows.append(
                    {
                        "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 103,
                        "charttime": ct_p, "storetime": ct_p, "itemid": 226559, "value": base_post_uo, "valueuom": "ml",
                    }
                )

        # IV Furosemide (~80% of stays -> `iv_loop_diuretic_72h_flag = 1`, ~20% `= 0`), Crystalloid Intake & Vasopressors
        give_iv_loop = (spec.idx % 5 != 4)
        for w_idx, (t_hr, furo_mg) in enumerate(series["diuretic_iv"]):
            if skip_io_w4 and w_idx == 4:
                continue
            if give_iv_loop:
                st = _fmt_ts(icu_in + timedelta(hours=t_hr))
                et = _fmt_ts(icu_in + timedelta(hours=t_hr + 1.0))
                in_rows.append(
                    {
                        "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 104,
                        "starttime": st, "endtime": et, "storetime": st, "itemid": 221794,
                        "amount": furo_mg, "amountuom": "mg", "rate": furo_mg, "rateuom": "mg/hr",
                        "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "02-Fluids (Crystalloids)",
                        "secondaryordercategoryname": "", "ordercomponenttypedescription": "Main Order Parameter",
                        "ordercategorydescription": "Continuous IV", "patientweight": spec.weight_kg,
                        "totalamount": 50.0, "totalamountuom": "ml", "isopenbag": 0, "continueinnextdept": 0,
                        "statusdescription": "FinishedRunning", "originalamount": furo_mg, "originalrate": furo_mg,
                    }
                )
                order_id += 1

            # 12h IV crystalloid fluid intake (`itemid = 225158`, `amountuom = 'ml'`)
            cryst_ml = 350.0 if spec.traj_class == 1 else (750.0 if spec.traj_class == 2 else 1100.0)
            c_st = _fmt_ts(icu_in + timedelta(hours=w_idx * 12.0 + 0.5))
            c_et = _fmt_ts(icu_in + timedelta(hours=w_idx * 12.0 + 10.5))
            in_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 104,
                    "starttime": c_st, "endtime": c_et, "storetime": c_st, "itemid": 225158,
                    "amount": cryst_ml, "amountuom": "ml", "rate": round(cryst_ml / 10.0, 1), "rateuom": "ml/hr",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "02-Fluids (Crystalloids)",
                    "secondaryordercategoryname": "", "ordercomponenttypedescription": "Main Order Parameter",
                    "ordercategorydescription": "Continuous IV", "patientweight": spec.weight_kg,
                    "totalamount": cryst_ml, "totalamountuom": "ml", "isopenbag": 0, "continueinnextdept": 0,
                    "statusdescription": "FinishedRunning", "originalamount": cryst_ml, "originalrate": round(cryst_ml / 10.0, 1),
                }
            )
            order_id += 1

        if give_iv_loop and max_icu_active_hr >= 80.0:
            st_78 = _fmt_ts(icu_in + timedelta(hours=78.0))
            et_78 = _fmt_ts(icu_in + timedelta(hours=79.0))
            in_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 104,
                    "starttime": st_78, "endtime": et_78, "storetime": st_78, "itemid": 221794,
                    "amount": 40.0, "amountuom": "mg", "rate": 40.0, "rateuom": "mg/hr",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "02-Fluids (Crystalloids)",
                    "secondaryordercategoryname": "", "ordercomponenttypedescription": "Main Order Parameter",
                    "ordercategorydescription": "Continuous IV", "patientweight": spec.weight_kg,
                    "totalamount": 50.0, "totalamountuom": "ml", "isopenbag": 0, "continueinnextdept": 0,
                    "statusdescription": "FinishedRunning", "originalamount": 40.0, "originalrate": 40.0,
                }
            )
            order_id += 1

        if spec.has_ahf and rng.random() < 0.25 and enteral_capable:
            rx_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "pharmacy_id": 800000 + spec.idx,
                    "poe_id": f"{subject_id}-1", "poe_seq": 1, "order_provider_id": "P003",
                    "starttime": _fmt_ts(icu_in + timedelta(hours=12)),
                    "stoptime": _fmt_ts(icu_in + timedelta(hours=36)),
                    "drug_type": "MAIN", "drug": "Torsemide", "formulary_drug_cd": "TORS20",
                    "gsn": "019605", "ndc": "00054006325", "prod_strength": "20mg Tablet",
                    "form_rx": "TAB", "dose_val_rx": "20", "dose_unit_rx": "mg",
                    "form_val_disp": "1", "form_unit_disp": "TAB", "doses_per_24_hrs": 1.0, "route": "PO",
                }
            )

        # Pre-ICU statin exposure (`starttime < icu_in`) in ~25% of stays for TTE prevalent vs new-user flag
        if spec.idx % 4 == 0:
            rx_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "pharmacy_id": 805000 + spec.idx,
                    "poe_id": f"{subject_id}-pre", "poe_seq": 1, "order_provider_id": "P003",
                    "starttime": _fmt_ts(icu_in - timedelta(hours=10)),
                    "stoptime": _fmt_ts(icu_in - timedelta(hours=1)),
                    "drug_type": "MAIN", "drug": "Atorvastatin", "formulary_drug_cd": "ATOR40",
                    "gsn": "029967", "ndc": "00071015723", "prod_strength": "40mg Tablet",
                    "form_rx": "TAB", "dose_val_rx": "40", "dose_unit_rx": "mg",
                    "form_val_disp": "1", "form_unit_disp": "TAB", "doses_per_24_hrs": 1.0, "route": "PO",
                }
            )

        # 48h multi-class medications (varied statin initiation hours & doses, Simvastatin class flag, + <10 rare drug)
        atorva_hr = float([2, 6, 14, 22, 34][spec.idx % 5])
        atorva_dose = "80" if spec.idx % 23 < 3 else ("40" if spec.idx % 23 < 10 else "20")
        extra_rx_candidates: list[tuple[str, str, str, float, bool]] = [
            ("Metoprolol Tartrate", "25", "PO", 4.0, spec.idx % 2 == 0 and enteral_capable),
            ("Aspirin", "81", "PO", 4.0, spec.idx % 2 == 1 and enteral_capable),
            ("Atorvastatin", atorva_dose, "PO", atorva_hr, spec.idx % 3 != 0 and not is_contra),
            ("Simvastatin", "20", "PO", 8.0, spec.idx % 6 == 1 and not is_contra),
            ("Insulin", "6", "SC", 3.0, spec.idx % 3 == 0),
            ("Spironolactone", "25", "PO", 5.0, spec.idx % 4 == 0 and enteral_capable),
            ("Lisinopril", "10", "PO", 6.0, spec.idx % 5 == 0 and enteral_capable),
            ("Hydrocortisone Na Succ.", "50", "IV", 4.0, spec.idx % 6 == 0),
            ("Acetazolamide Sodium", "500", "IV", acet_start_hr, give_acetazolamide),
            ("Empagliflozin", "10", "PO", 6.0, spec.cohort_group == "eligible" and spec.idx < 5 and enteral_capable),
        ]
        for rx_seq_off, (d_name, d_val, d_route, start_hr_off, cond) in enumerate(extra_rx_candidates, start=2):
            if cond:
                rx_rows.append(
                    {
                        "subject_id": subject_id, "hadm_id": hadm_id, "pharmacy_id": 810000 + spec.idx * 10 + rx_seq_off,
                        "poe_id": f"{subject_id}-{rx_seq_off}", "poe_seq": rx_seq_off, "order_provider_id": "P003",
                        "starttime": _fmt_ts(icu_in + timedelta(hours=start_hr_off)),
                        "stoptime": _fmt_ts(icu_in + timedelta(hours=start_hr_off + 36.0)),
                        "drug_type": "MAIN", "drug": d_name, "formulary_drug_cd": d_name[:6].upper(),
                        "gsn": "000001", "ndc": "00000000001", "prod_strength": f"{d_val}mg",
                        "form_rx": "TAB", "dose_val_rx": d_val, "dose_unit_rx": "mg",
                        "form_val_disp": "1", "form_unit_disp": "TAB", "doses_per_24_hrs": 1.0, "route": d_route,
                    }
                )

        for t_hr, ne_rate in series["norepi"]:
            if skip_io_w4 and (48.0 <= t_hr < 60.0):
                continue
            st = _fmt_ts(icu_in + timedelta(hours=t_hr))
            et = _fmt_ts(icu_in + timedelta(hours=t_hr + 11.0))
            amt_mg = round(ne_rate * spec.weight_kg * 60.0 * 11.0 / 1000.0, 3)
            in_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 104,
                    "starttime": st, "endtime": et, "storetime": st, "itemid": 221906,
                    "amount": amt_mg, "amountuom": "mg", "rate": ne_rate, "rateuom": "mcg/kg/min",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "01-Drips",
                    "secondaryordercategoryname": "", "ordercomponenttypedescription": "Main Order Parameter",
                    "ordercategorydescription": "Continuous Med", "patientweight": spec.weight_kg,
                    "totalamount": 250.0, "totalamountuom": "ml", "isopenbag": 0, "continueinnextdept": 0,
                    "statusdescription": "FinishedRunning", "originalamount": amt_mg, "originalrate": ne_rate,
                }
            )
            order_id += 1

        for t_hr, dob_rate in series["dobut"]:
            if skip_io_w4 and (48.0 <= t_hr < 60.0):
                continue
            st = _fmt_ts(icu_in + timedelta(hours=t_hr))
            et = _fmt_ts(icu_in + timedelta(hours=t_hr + 11.0))
            amt_mg = round(dob_rate * spec.weight_kg * 60.0 * 11.0 / 1000.0, 2)
            in_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 104,
                    "starttime": st, "endtime": et, "storetime": st, "itemid": 221653,
                    "amount": amt_mg, "amountuom": "mg", "rate": dob_rate, "rateuom": "mcg/kg/min",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "01-Drips",
                    "secondaryordercategoryname": "", "ordercomponenttypedescription": "Main Order Parameter",
                    "ordercategorydescription": "Continuous Med", "patientweight": spec.weight_kg,
                    "totalamount": 250.0, "totalamountuom": "ml", "isopenbag": 0, "continueinnextdept": 0,
                    "statusdescription": "FinishedRunning", "originalamount": amt_mg, "originalrate": dob_rate,
                }
            )
            order_id += 1

        # Phase 8: Invasive mechanical ventilation (`procedureevents` 225792) overlapping [0, 48h)
        if spec.cohort_group == "eligible" and (spec.traj_class == 3 or spec.idx % 11 == 4):
            mv_start = icu_in + timedelta(hours=1.0 if spec.traj_class == 3 else 14.0)
            mv_end = mv_start + timedelta(hours=40.0)
            proc_ev_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 105,
                    "starttime": _fmt_ts(mv_start), "endtime": _fmt_ts(mv_end), "storetime": _fmt_ts(mv_start),
                    "itemid": 225792, "value": 2400.0, "valueuom": "min", "location": "", "locationcategory": "",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "Ventilation",
                    "ordercategorydescription": "Task", "patientweight": spec.weight_kg, "isopenbag": 0,
                    "continueinnextdept": 0, "statusdescription": "FinishedRunning",
                    "originalamount": 2400.0, "originalrate": 1.0,
                }
            )
            order_id += 1

        # CRRT / Dialysis procedure events
        if spec.crrt_initiated and spec.crrt_offset_hours is not None:
            crrt_start = icu_in + timedelta(hours=spec.crrt_offset_hours)
            crrt_end = crrt_start + timedelta(hours=24)
            proc_ev_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "stay_id": stay_id, "caregiver_id": 105,
                    "starttime": _fmt_ts(crrt_start), "endtime": _fmt_ts(crrt_end), "storetime": _fmt_ts(crrt_start),
                    "itemid": 225802, "value": 1440.0, "valueuom": "min", "location": "", "locationcategory": "",
                    "orderid": order_id, "linkorderid": order_id, "ordercategoryname": "Dialysis",
                    "ordercategorydescription": "Task", "patientweight": spec.weight_kg, "isopenbag": 0,
                    "continueinnextdept": 0, "statusdescription": "FinishedRunning",
                    "originalamount": 1440.0, "originalrate": 1.0,
                }
            )
            proc_icd_rows.append(
                {
                    "subject_id": subject_id, "hadm_id": hadm_id, "seq_num": 1,
                    "chartdate": crrt_start.strftime("%Y-%m-%d"), "icd_code": "5A1D90Z", "icd_version": 10,
                }
            )
            order_id += 1

    # Persist all 14 MIMIC-IV v3.1 tables
    pd.DataFrame(patients_rows).to_csv(hosp_dir / "patients.csv.gz", index=False, compression="gzip")
    pd.DataFrame(admissions_rows).to_csv(hosp_dir / "admissions.csv.gz", index=False, compression="gzip")
    d_icd_diag.to_csv(hosp_dir / "d_icd_diagnoses.csv.gz", index=False, compression="gzip")
    pd.DataFrame(diag_rows).to_csv(hosp_dir / "diagnoses_icd.csv.gz", index=False, compression="gzip")
    d_icd_proc.to_csv(hosp_dir / "d_icd_procedures.csv.gz", index=False, compression="gzip")
    pd.DataFrame(proc_icd_rows).to_csv(hosp_dir / "procedures_icd.csv.gz", index=False, compression="gzip")
    d_labitems.to_csv(hosp_dir / "d_labitems.csv.gz", index=False, compression="gzip")
    pd.DataFrame(lab_rows).to_csv(hosp_dir / "labevents.csv.gz", index=False, compression="gzip")
    pd.DataFrame(rx_rows).to_csv(hosp_dir / "prescriptions.csv.gz", index=False, compression="gzip")

    pd.DataFrame(icustays_rows).to_csv(icu_dir / "icustays.csv.gz", index=False, compression="gzip")
    d_items.to_csv(icu_dir / "d_items.csv.gz", index=False, compression="gzip")
    pd.DataFrame(chart_rows).to_csv(icu_dir / "chartevents.csv.gz", index=False, compression="gzip")
    pd.DataFrame(out_rows).to_csv(icu_dir / "outputevents.csv.gz", index=False, compression="gzip")
    pd.DataFrame(in_rows).to_csv(icu_dir / "inputevents.csv.gz", index=False, compression="gzip")
    pd.DataFrame(proc_ev_rows).to_csv(icu_dir / "procedureevents.csv.gz", index=False, compression="gzip")


def _write_eicu_mock(specs: list[SyntheticStaySpec], eicu_root: Path, rng: np.random.Generator) -> None:
    """Write synthetic eICU-CRD v2.0 `.csv.gz` tables with mixed infusion units."""
    eicu_root.mkdir(parents=True, exist_ok=True)

    patient_rows: list[dict[str, Any]] = []
    admdrug_rows: list[dict[str, Any]] = []
    diag_rows: list[dict[str, Any]] = []
    admdx_rows: list[dict[str, Any]] = []
    pasthx_rows: list[dict[str, Any]] = []
    lab_rows: list[dict[str, Any]] = []
    vital_p_rows: list[dict[str, Any]] = []
    vital_ap_rows: list[dict[str, Any]] = []
    nurse_rows: list[dict[str, Any]] = []
    resp_chart_rows: list[dict[str, Any]] = []
    aps_rows: list[dict[str, Any]] = []
    apr_rows: list[dict[str, Any]] = []
    io_rows: list[dict[str, Any]] = []
    inf_rows: list[dict[str, Any]] = []
    med_rows: list[dict[str, Any]] = []
    tx_rows: list[dict[str, Any]] = []

    admdrug_id, diag_id, admdx_id, phx_id, lab_id = 1, 1, 1, 1, 1
    vp_id, vap_id, nc_id, rc_id, aps_id, io_id, inf_id, med_id, tx_id = 1, 1, 1, 1, 1, 1, 1, 1, 1

    eligible_uniquepids: list[str] = []

    for spec in specs:
        unit_stay_id = 8000001 + spec.idx
        hosp_stay_id = 8100001 + spec.idx

        if spec.is_repeat_stay and eligible_uniquepids:
            uniquepid = eligible_uniquepids[spec.idx % len(eligible_uniquepids)]
            visit_num = 2
        else:
            uniquepid = f"099-{10000 + spec.idx}"
            visit_num = 1
            if spec.cohort_group == "eligible":
                eligible_uniquepids.append(uniquepid)

        icu_disc_min = int(round(spec.los_hours * 60.0))
        if spec.died_in_hosp and spec.death_offset_hours is not None:
            death_min = int(round(spec.death_offset_hours * 60.0))
            icu_disc_min = min(icu_disc_min, death_min)
            hosp_disc_min = death_min
            hosp_status = "Expired"
            unit_status = "Expired" if death_min <= icu_disc_min else "Alive"
        else:
            hosp_disc_min = icu_disc_min + 2880
            hosp_status = "Alive"
            unit_status = "Alive"

        apache_dx = (
            "Cardiogenic shock"
            if spec.has_shock
            else ("Congestive heart failure" if spec.has_ahf else "Sepsis, pulmonary")
        )

        # Hospital stratification across 14 eICU hospitals:
        # - `298, 299` (12 eligible stays): unqualified hospitals with NO urine-output interface reporting (excluded at Step 6!)
        # - `210, 211` (36 eligible stays): qualified hospitals with <50% dual-completeness (`eicu_high_completeness_hosp = 0`)
        # - `200..209` (192 eligible stays): 10 high-completeness hospitals (`>=50%` dual-complete, `eicu_high_completeness_hosp = 1`)
        if spec.cohort_group == "eligible" and spec.idx < 12:
            hosp_id = 298 + (spec.idx % 2)
        elif spec.cohort_group == "eligible" and 12 <= spec.idx < 48:
            hosp_id = 210 + (spec.idx % 2)
        else:
            hosp_id = 200 + (spec.idx % 10)

        patient_rows.append(
            {
                "patientunitstayid": unit_stay_id,
                "patienthealthsystemstayid": hosp_stay_id,
                "gender": "Male" if spec.gender == "M" else "Female",
                "age": spec.age_eicu_str,
                "ethnicity": "Caucasian",
                "hospitalid": hosp_id,
                "wardid": hosp_id + 200,
                "apacheadmissiondx": apache_dx,
                "admissionheight": 172.0 if spec.gender == "M" else 161.0,
                "hospitaladmittime24": "06:00:00",
                "hospitaladmitoffset": -240,
                "hospitaladmitsource": "Emergency Department",
                "hospitaldischargeyear": 2015,
                "hospitaldischargetime24": "14:00:00",
                "hospitaldischargeoffset": hosp_disc_min,
                "hospitaldischargelocation": "Death" if hosp_status == "Expired" else "Home",
                "hospitaldischargestatus": hosp_status,
                "unittype": "CCU-CTICU",
                "unitadmittime24": "10:00:00",
                "unitadmitsource": "Emergency Department",
                "unitvisitnumber": visit_num,
                "unitstaytype": "readmit" if visit_num > 1 else "admit",
                "admissionweight": spec.weight_kg,
                "dischargeweight": round(spec.weight_kg - (2.2 if spec.traj_class == 1 else -0.5), 1),
                "unitdischargetime24": "12:00:00",
                "unitdischargeoffset": icu_disc_min,
                "unitdischargelocation": "Death" if unit_status == "Expired" else "Floor",
                "unitdischargestatus": unit_status,
                "uniquepid": uniquepid,
            }
        )

        admdx_rows.append(
            {
                "admissiondxid": admdx_id,
                "patientunitstayid": unit_stay_id,
                "admitdxenteredoffset": 15,
                "admitdxpath": f"admission diagnosis|All Diagnosis|Non-operative|Diagnosis|Cardiovascular|{apache_dx}",
                "admitdxname": apache_dx,
                "admitdxtext": apache_dx,
            }
        )
        admdx_id += 1

        if spec.has_ahf:
            diag_rows.append(
                {
                    "diagnosisid": diag_id,
                    "patientunitstayid": unit_stay_id,
                    "activeupondischarge": True,
                    "diagnosisoffset": 30,
                    "diagnosisstring": "cardiovascular|ventricular dysfunction|congestive heart failure",
                    "icd9code": "428.23, I50.23",
                    "diagnosispriority": "Primary",
                }
            )
            diag_id += 1
        if spec.has_shock:
            diag_rows.append(
                {
                    "diagnosisid": diag_id,
                    "patientunitstayid": unit_stay_id,
                    "activeupondischarge": True,
                    "diagnosisoffset": 35,
                    "diagnosisstring": "cardiovascular|shock / hypotension|cardiogenic shock",
                    "icd9code": "785.51, R57.0",
                    "diagnosispriority": "Major",
                }
            )
            diag_id += 1

        # Prespecified Negative Control Outcomes in eICU (`diagnosisoffset > 2880` min)
        if spec.idx % 7 == 1:
            diag_rows.append(
                {
                    "diagnosisid": diag_id, "patientunitstayid": unit_stay_id, "activeupondischarge": True,
                    "diagnosisoffset": 3100, "diagnosisstring": "infectious diseases|infections|urinary tract infection",
                    "icd9code": "599.0, N39.0", "diagnosispriority": "Other",
                }
            )
            diag_id += 1
        if spec.idx % 8 == 2:
            diag_rows.append(
                {
                    "diagnosisid": diag_id, "patientunitstayid": unit_stay_id, "activeupondischarge": True,
                    "diagnosisoffset": 3200, "diagnosisstring": "burns/trauma|dermatology|decubitus ulcer",
                    "icd9code": "707.0, L89.9", "diagnosispriority": "Other",
                }
            )
            diag_id += 1

        # Phase 8 confounders (deterministic): ACS/AMI diagnosis + Charlson components via diagnosis strings
        enteral_capable_e = not ((spec.idx % 3 == 0 and spec.idx % 23 < 9) or (spec.idx % 3 != 0 and spec.idx % 29 == 7))
        phase8_dx: list[tuple[str, str]] = []
        if (spec.idx % 3 != 0 and spec.idx % 4 == 1) or spec.idx % 10 == 7:
            phase8_dx.append(("cardiovascular|chest pain / ASHD|acute coronary syndrome|acute myocardial infarction (no ST elevation)", "410.71, I21.4"))
        if spec.idx % 5 == 1:
            phase8_dx.append(("endocrine|glucose metabolism|diabetes mellitus|Type II", "250.00, E11.9"))
        if spec.idx % 11 == 2:
            phase8_dx.append(("endocrine|glucose metabolism|diabetes mellitus|diabetic nephropathy", "250.40, E11.21"))
        if spec.idx % 13 == 3:
            phase8_dx.append(("neurologic|disorders of vasculature|stroke|ischemic stroke", "434.91, I63.9"))
        if spec.idx % 7 == 5:
            phase8_dx.append(("pulmonary|disorders of the airways|COPD", "491.20, J44.9"))
        if spec.idx % 19 == 5:
            phase8_dx.append(("oncology|chest tumors|primary lung cancer", "162.9, C34.90"))
        for p8_str, p8_icd in phase8_dx:
            diag_rows.append(
                {
                    "diagnosisid": diag_id, "patientunitstayid": unit_stay_id, "activeupondischarge": True,
                    "diagnosisoffset": 60, "diagnosisstring": p8_str, "icd9code": p8_icd, "diagnosispriority": "Other",
                }
            )
            diag_id += 1
        phase8_phx: list[str] = []
        if spec.idx % 4 == 1:
            phase8_phx.append("notes/Progress Notes/Past History/Organ Systems/Cardiovascular (R)/Coronary Artery Disease/known coronary artery disease")
        if spec.idx % 17 == 4:
            phase8_phx.append("notes/Progress Notes/Past History/Organ Systems/Gastrointestinal (R)/Cirrhosis/cirrhosis")
        if spec.idx % 37 == 6:
            phase8_phx.append("notes/Progress Notes/Past History/Organ Systems/Hematology/Oncology (R)/Cancer/Metastases/liver")
        for p8_path in phase8_phx:
            pasthx_rows.append(
                {
                    "pasthistoryid": phx_id, "patientunitstayid": unit_stay_id, "pasthistoryoffset": 15,
                    "pasthistoryenteredoffset": 20, "pasthistorynotetype": "Comprehensive Progress",
                    "pasthistorypath": p8_path, "pasthistoryvalue": "Yes", "pasthistoryvaluetext": "Yes",
                }
            )
            phx_id += 1

        # Pre-admission home statin in `admissionDrug` (~25% of stays)
        if spec.idx % 4 == 0:
            admdrug_rows.append(
                {
                    "admissiondrugid": admdrug_id, "patientunitstayid": unit_stay_id,
                    "drugoffset": -180, "drugenteredoffset": -120, "drugnotetype": "Comprehensive Progress",
                    "specialtytype": "cardiology", "usertype": "THC Physician",
                    "rxincluded": True, "writtenineicu": False,
                    "drugname": "ATORVASTATIN CALCIUM", "drugdosage": 40.0, "drugunit": "mg",
                    "drugadmitfrequency": "DAILY", "drughiclseqno": 12456,
                }
            )
            admdrug_id += 1

        # Baseline CKD Stage 3/4 vs ESRD in pastHistory & diagnosis
        if spec.ckd_strata == "CKD_Stage_3":
            pasthx_rows.append(
                {
                    "pasthistoryid": phx_id,
                    "patientunitstayid": unit_stay_id,
                    "pasthistoryoffset": 20,
                    "pasthistoryenteredoffset": 25,
                    "pasthistorynotetype": "Comprehensive Progress",
                    "pasthistorypath": "notes/Progress Notes/Past History/Organ Systems/Renal  (R)/Chronic Kidney Disease/stage 3",
                    "pasthistoryvalue": "stage 3",
                    "pasthistoryvaluetext": "stage 3",
                }
            )
            phx_id += 1
            diag_rows.append(
                {
                    "diagnosisid": diag_id,
                    "patientunitstayid": unit_stay_id,
                    "activeupondischarge": True,
                    "diagnosisoffset": 40,
                    "diagnosisstring": "renal|disorder of kidney|chronic kidney disease|stage 3",
                    "icd9code": "585.3, N18.3",
                    "diagnosispriority": "Other",
                }
            )
            diag_id += 1
        elif spec.ckd_strata == "CKD_Stage_4":
            pasthx_rows.append(
                {
                    "pasthistoryid": phx_id,
                    "patientunitstayid": unit_stay_id,
                    "pasthistoryoffset": 20,
                    "pasthistoryenteredoffset": 25,
                    "pasthistorynotetype": "Comprehensive Progress",
                    "pasthistorypath": "notes/Progress Notes/Past History/Organ Systems/Renal  (R)/Chronic Kidney Disease/stage 4",
                    "pasthistoryvalue": "stage 4",
                    "pasthistoryvaluetext": "stage 4",
                }
            )
            phx_id += 1
            diag_rows.append(
                {
                    "diagnosisid": diag_id,
                    "patientunitstayid": unit_stay_id,
                    "activeupondischarge": True,
                    "diagnosisoffset": 40,
                    "diagnosisstring": "renal|disorder of kidney|chronic kidney disease|stage 4",
                    "icd9code": "585.4, N18.4",
                    "diagnosispriority": "Other",
                }
            )
            diag_id += 1
        elif spec.has_esrd_or_tx:
            phx_path = str(
                rng.choice(
                    [
                        "notes/Progress Notes/Past History/Organ Systems/Renal  (R)/Renal Failure/hemodialysis",
                        "notes/Progress Notes/Past History/Organ Systems/Renal  (R)/s/p Renal Transplant/s/p renal transplant",
                    ]
                )
            )
            pasthx_rows.append(
                {
                    "pasthistoryid": phx_id,
                    "patientunitstayid": unit_stay_id,
                    "pasthistoryoffset": 15,
                    "pasthistoryenteredoffset": 20,
                    "pasthistorynotetype": "Comprehensive Progress",
                    "pasthistorypath": phx_path,
                    "pasthistoryvalue": "Yes",
                    "pasthistoryvaluetext": "Yes",
                }
            )
            phx_id += 1

        series = _simulate_72h_trajectories(spec, rng)

        # Labs (`creatinine`, `total bilirubin`, `platelets x 1000`, `paO2`, `BNP`)
        for t_hr, scr_v in series["scr"]:
            off_min = int(round(t_hr * 60.0))
            lab_rows.append(
                {
                    "labid": lab_id, "patientunitstayid": unit_stay_id, "labresultoffset": off_min,
                    "labtypeid": 3, "labname": "creatinine", "labresult": scr_v, "labresulttext": str(scr_v),
                    "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL",
                    "labresultrevisedoffset": off_min + 10,
                }
            )
            lab_id += 1

        bili_val = round(float(rng.uniform(1.3, 3.2) if spec.traj_class == 3 else rng.uniform(0.4, 1.4)), 2)
        plt_val = round(float(rng.uniform(85.0, 160.0) if spec.traj_class == 3 else rng.uniform(160.0, 290.0)), 1)
        pao2_val = round(float(rng.uniform(68.0, 95.0) if spec.traj_class == 3 else rng.uniform(85.0, 125.0)), 1)
        bnp_e_val = round(float(rng.uniform(900.0, 4200.0) if spec.has_ahf else rng.uniform(50.0, 180.0)), 0)
        lac_e_val = round(float(rng.uniform(2.3, 5.5) if spec.traj_class == 3 else rng.uniform(0.8, 2.0)), 2)
        is_contra_e = (spec.idx % 16 == 0)
        alt_e = round(float(rng.uniform(240.0, 360.0) if is_contra_e else rng.uniform(18.0, 62.0)), 1)
        ast_e = round(float(rng.uniform(245.0, 390.0) if is_contra_e else rng.uniform(20.0, 68.0)), 1)
        ck_e = round(float(rng.uniform(1120.0, 1750.0) if is_contra_e else rng.uniform(50.0, 220.0)), 1)
        ldl_e = round(float(rng.uniform(72.0, 152.0)), 1)
        hdl_e = round(float(rng.uniform(33.0, 60.0)), 1)
        tchol_e = round(float(ldl_e + hdl_e + 26.0), 1)
        trig_e = round(float(rng.uniform(85.0, 235.0)), 1)
        give_acetazolamide_e = (
            spec.cohort_group == "eligible"
            and (spec.idx % 3 == 1 or (spec.traj_class == 3 and spec.idx % 2 == 1))
        )
        if spec.idx % 7 == 0 and spec.los_hours >= 88.0:
            acet_start_hr_e = 76.0
        elif spec.idx % 4 == 1:
            acet_start_hr_e = 50.0
        else:
            acet_start_hr_e = 26.0
        bicarb_e = round(25.0 + (spec.idx % 7) * 1.2 + (2.4 if (give_acetazolamide_e and spec.idx % 3 != 0) else 0.0), 1)
        ph_e = round(7.37 + (spec.idx % 6) * 0.015 + (0.03 if (give_acetazolamide_e and spec.idx % 2 == 0) else 0.0), 2)

        e_lab_tuples: list[tuple[str, float, str]] = [
            ("total bilirubin", bili_val, "mg/dL"),
            ("platelets x 1000", plt_val, "K/mcL"),
            ("paO2", pao2_val, "mmHg"),
            ("bicarbonate", bicarb_e, "mmol/L"),
            ("pH", ph_e, "units"),
            ("ALT (SGPT)", alt_e, "Units/L"),
            ("AST (SGOT)", ast_e, "Units/L"),
            ("CPK", ck_e, "Units/L"),
            ("LDL", ldl_e, "mg/dL"),
            ("HDL", hdl_e, "mg/dL"),
            ("total cholesterol", tchol_e, "mg/dL"),
            ("triglycerides", trig_e, "mg/dL"),
        ]
        if spec.idx % 2 == 0:
            e_lab_tuples.append(("BNP", bnp_e_val, "pg/mL"))
        if spec.idx % 5 != 0:
            e_lab_tuples.append(("lactate", lac_e_val, "mmol/L"))

        for lname, lval, luom in e_lab_tuples:
            lab_rows.append(
                {
                    "labid": lab_id, "patientunitstayid": unit_stay_id, "labresultoffset": 120,
                    "labtypeid": 3, "labname": lname, "labresult": lval, "labresulttext": str(lval),
                    "labmeasurenamesystem": luom, "labmeasurenameinterface": luom, "labresultrevisedoffset": 130,
                }
            )
            lab_id += 1

        # Vitals: `vitalPeriodic` (MAP & ~50% invasive CVP), `vitalAperiodic` (NIBP mean), `nurseCharting` (GCS)
        cvp_by_hr = dict(series["cvp"]) if (spec.idx % 2 == 0) else {}
        for t_hr, map_v in series["map"]:
            off_min = int(round(t_hr * 60.0))
            cvp_v = cvp_by_hr.get(t_hr)
            vital_p_rows.append(
                {
                    "vitalperiodicid": vp_id, "patientunitstayid": unit_stay_id, "observationoffset": off_min,
                    "temperature": 36.8, "sao2": 96, "heartrate": 92, "respiration": 20,
                    "cvp": cvp_v, "etco2": None, "systemicsystolic": round(map_v + 28.0, 1),
                    "systemicdiastolic": round(map_v - 14.0, 1), "systemicmean": map_v,
                    "pasystolic": None, "padiastolic": None, "pamean": None,
                    "st1": None, "st2": None, "st3": None, "icp": None,
                }
            )
            vp_id += 1
            vital_ap_rows.append(
                {
                    "vitalaperiodicid": vap_id, "patientunitstayid": unit_stay_id, "observationoffset": off_min + 5,
                    "noninvasivesystolic": round(map_v + 26.0, 1),
                    "noninvasivediastolic": round(map_v - 13.0, 1),
                    "noninvasivemean": round(map_v + 0.5, 1),
                    "paop": None, "cardiacoutput": None, "cardiacinput": None,
                    "svr": None, "svri": None, "pvr": None, "pvri": None,
                }
            )
            vap_id += 1

        gcs_total = "13" if spec.traj_class == 3 else "15"
        nurse_rows.append(
            {
                "nursingchartid": nc_id, "patientunitstayid": unit_stay_id,
                "nursingchartoffset": 120, "nursingchartentryoffset": 125,
                "nursingchartcelltypecat": "Scores", "nursingchartcelltypevallabel": "Glasgow coma score",
                "nursingchartcelltypevalname": "GCS Total", "nursingchartvalue": gcs_total,
            }
        )
        nc_id += 1

        fio2_pct = "60" if spec.traj_class == 3 else ("40" if spec.traj_class == 2 else "28")
        resp_chart_rows.append(
            {
                "respchartid": rc_id, "patientunitstayid": unit_stay_id,
                "respchartoffset": 120, "respchartentryoffset": 125,
                "respcharttypecat": "respFlowSettings", "respchartvaluelabel": "FiO2",
                "respchartvalue": fio2_pct,
            }
        )
        rc_id += 1

        aps_rows.append(
            {
                "apacheapsvarid": aps_id, "patientunitstayid": unit_stay_id,
                "intubated": 1 if spec.traj_class == 3 else 0,
                "vent": 1 if spec.traj_class == 3 else 0,
                "dialysis": 1 if spec.has_esrd_or_tx else 0,
                "eyes": 4, "motor": 6, "verbal": 3 if spec.traj_class == 3 else 5,
                "meds": 0, "urine": 1200, "wbc": 10.5, "temperature": 36.8,
                "respiratoryrate": 20, "sodium": 138, "heartrate": 92,
                "meanbp": 58 if spec.traj_class == 3 else 75, "ph": 7.38,
                "hematocrit": 35.0, "creatinine": spec.baseline_scr, "albumin": 3.4,
                "pao2": 78 if spec.traj_class == 3 else 98, "pco2": 38, "bun": 28,
                "glucose": 135, "bilirubin": 1.8 if spec.traj_class == 3 else 0.8,
                "fio2": int(fio2_pct),
            }
        )
        apr_rows.append(
            {
                "apachepatientresultsid": aps_id,
                "patientunitstayid": unit_stay_id,
                "physicianspeciality": "cardiology",
                "physicianinterventioncategory": "I",
                "acutephysiologyscore": 68 if spec.traj_class == 3 else 42,
                "apachescore": 82 if spec.traj_class == 3 else 54,
                "apacheversion": "IVa",
                "predictedicumortality": 0.28 if spec.traj_class == 3 else 0.06,
                "actualicumortality": "EXPIRED" if unit_status == "Expired" else "ALIVE",
                "predictediculos": 5.5,
                "actualiculos": round(spec.los_hours / 24.0, 2),
                "predictedhospitalmortality": 0.34 if spec.traj_class == 3 else 0.09,
                "actualhospitalmortality": "EXPIRED" if hosp_status == "Expired" else "ALIVE",
                "predictedhospitallos": 9.2,
                "actualhospitallos": round(hosp_disc_min / 1440.0, 2),
                "preopmi": 0,
                "preopcardiaccath": 0,
                "ptcawithin24h": 0,
                "unabridgedunitlos": round(spec.los_hours / 24.0, 2),
                "unabridgedhosplos": round(hosp_disc_min / 1440.0, 2),
                "actualventdays": 2 if spec.traj_class == 3 else 0,
                "predventdays": 2.0,
                "unabridgedactualventdays": 2 if spec.traj_class == 3 else 0,
            }
        )
        aps_id += 1

        # Urine output & fluid intake in `intakeOutput`
        # - Unqualified hospitals (`298, 299`): 0% UO interface reporting
        # - Moderate-completeness hospitals (`210, 211`): ~33% UO reporting (`< 50%` threshold)
        # - High-completeness hospitals (`200..209`): 100% UO reporting (`>= 50%` threshold)
        has_uo_interface = (hosp_id not in (298, 299)) and not (hosp_id in (210, 211) and (spec.idx % 3 != 0))
        max_icu_active_hr_e = min(spec.los_hours, spec.death_offset_hours if spec.death_offset_hours is not None else 999.0)
        intake_3h = 95.0 if spec.traj_class == 1 else (195.0 if spec.traj_class == 2 else 275.0)
        if has_uo_interface:
            for t_hr, uo_ml in series["uo_3h"]:
                off_min = int(round(t_hr * 60.0))
                adj_uo_e = round(uo_ml + (65.0 if (give_acetazolamide_e and spec.traj_class == 3 and t_hr >= acet_start_hr_e) else 0.0), 1)
                io_rows.append(
                    {
                        "intakeoutputid": io_id, "patientunitstayid": unit_stay_id, "intakeoutputoffset": off_min,
                        "intaketotal": intake_3h, "outputtotal": adj_uo_e, "dialysistotal": 0.0, "nettotal": round(intake_3h - adj_uo_e, 1),
                        "intakeoutputentryoffset": off_min + 5,
                        "cellpath": "flowsheets|Flowsheet Cell Labels|I&O|Output (ml)|Urine",
                        "celllabel": "Urine", "cellvaluenumeric": adj_uo_e, "cellvaluetext": str(adj_uo_e),
                    }
                )
                io_id += 1
            for post_hr_e in (78.0, 84.0, 90.0, 96.0):
                if post_hr_e <= max_icu_active_hr_e:
                    off_min_p = int(round(post_hr_e * 60.0))
                    base_post_uo_e = 420.0 if spec.traj_class == 1 else (240.0 if spec.traj_class == 2 else 160.0)
                    if give_acetazolamide_e and post_hr_e >= acet_start_hr_e:
                        base_post_uo_e += 160.0 if spec.traj_class == 3 else 110.0
                    io_rows.append(
                        {
                            "intakeoutputid": io_id, "patientunitstayid": unit_stay_id, "intakeoutputoffset": off_min_p,
                            "intaketotal": intake_3h * 2.0, "outputtotal": base_post_uo_e, "dialysistotal": 0.0,
                            "nettotal": round(intake_3h * 2.0 - base_post_uo_e, 1),
                            "intakeoutputentryoffset": off_min_p + 5,
                            "cellpath": "flowsheets|Flowsheet Cell Labels|I&O|Output (ml)|Urine",
                            "celllabel": "Urine", "cellvaluenumeric": base_post_uo_e, "cellvaluetext": str(base_post_uo_e),
                        }
                    )
                    io_id += 1

        # Loop diuretics (~80% IV, ~20% PO) & multi-class 48h medications in `medication`
        diur_route_eicu = "IV" if (spec.idx % 5 != 4) else "PO"
        for t_hr, furo_mg in series["diuretic_iv"]:
            off_min = int(round(t_hr * 60.0))
            med_rows.append(
                {
                    "medicationid": med_id, "patientunitstayid": unit_stay_id,
                    "drugorderoffset": off_min - 10, "drugstartoffset": off_min,
                    "drugivadmixture": "No", "drugordercancelled": "No",
                    "drugname": "FUROSEMIDE 10 MG/ML IJ SOLN" if diur_route_eicu == "IV" else "FUROSEMIDE 40 MG PO TAB",
                    "drughiclseqno": 3660,
                    "dosage": f"{furo_mg} mg", "routeadmin": diur_route_eicu, "frequency": "Q12H",
                    "loadingdose": "", "prn": "No", "drugstopoffset": off_min + 60, "gtc": 41,
                }
            )
            med_id += 1
        if max_icu_active_hr_e >= 80.0:
            med_rows.append(
                {
                    "medicationid": med_id, "patientunitstayid": unit_stay_id,
                    "drugorderoffset": 4670, "drugstartoffset": 4680,
                    "drugivadmixture": "No", "drugordercancelled": "No",
                    "drugname": "FUROSEMIDE 10 MG/ML IJ SOLN" if diur_route_eicu == "IV" else "FUROSEMIDE 40 MG PO TAB",
                    "drughiclseqno": 3660,
                    "dosage": "40.0 mg", "routeadmin": diur_route_eicu, "frequency": "Q12H",
                    "loadingdose": "", "prn": "No", "drugstopoffset": 4740, "gtc": 41,
                }
            )
            med_id += 1

        atorva_min_e = [120, 360, 840, 1320, 2040][spec.idx % 5]
        atorva_dose_e = "80 mg" if spec.idx % 23 < 3 else ("40 mg" if spec.idx % 23 < 10 else "20 mg")
        for d_name, d_dose, d_route, st_min_e, cond in (
            ("METOPROLOL TARTRATE 25 MG PO TAB", "25 mg", "PO", 240, spec.idx % 2 == 0 and enteral_capable_e),
            ("ASPIRIN 81 MG PO EC TAB", "81 mg", "PO", 240, spec.idx % 2 == 1 and enteral_capable_e),
            ("ATORVASTATIN CALCIUM PO TAB", atorva_dose_e, "PO", atorva_min_e, spec.idx % 3 != 0 and not is_contra_e),
            ("SIMVASTATIN 20 MG PO TAB", "20 mg", "PO", 480, spec.idx % 6 == 1 and not is_contra_e),
            ("INSULIN REGULAR HUMAN", "6 Units", "SC", 180, spec.idx % 3 == 0),
            ("SPIRONOLACTONE 25 MG PO TAB", "25 mg", "PO", 300, spec.idx % 4 == 0 and enteral_capable_e),
            ("LISINOPRIL 10 MG PO TAB", "10 mg", "PO", 360, spec.idx % 5 == 0 and enteral_capable_e),
            ("HYDROCORTISONE SOD SUCCINATE 50 MG IV", "50 mg", "IV", 240, spec.idx % 6 == 0),
            ("ACETAZOLAMIDE SODIUM 500 MG IV SOLR", "500 mg", "IV", int(round(acet_start_hr_e * 60.0)), give_acetazolamide_e),
            ("TACROLIMUS 1 MG PO CAP", "1 mg", "PO", 240, spec.cohort_group == "eligible" and 20 <= spec.idx < 26 and enteral_capable_e),
        ):
            if cond:
                med_rows.append(
                    {
                        "medicationid": med_id, "patientunitstayid": unit_stay_id,
                        "drugorderoffset": st_min_e - 30, "drugstartoffset": st_min_e,
                        "drugivadmixture": "No", "drugordercancelled": "No",
                        "drugname": d_name, "drughiclseqno": 1000,
                        "dosage": d_dose, "routeadmin": d_route, "frequency": "DAILY",
                        "loadingdose": "", "prn": "No", "drugstopoffset": st_min_e + 2160, "gtc": 20,
                    }
                )
                med_id += 1

        # Deliberate unit mixing in `infusionDrug` (`mcg/kg/min` vs `mcg/min` vs `ml/hr` + dirty strings)
        for w_idx, (t_hr, ne_rate) in enumerate(series["norepi"]):
            off_min = int(round(t_hr * 60.0))
            mode_roll = (spec.idx + w_idx) % 4
            if mode_roll in (0, 1):
                # Standard mcg/kg/min
                dname = "Norepinephrine (mcg/kg/min)"
                drate_str = str(ne_rate)
                inf_rate = round(ne_rate * spec.weight_kg * 60.0 / 16.0, 2)
                damt, vol = 4.0, 250.0
            elif mode_roll == 2:
                # Unindexed mcg/min requiring division by patientweight
                dname = "Norepinephrine (mcg/min)"
                mcg_min = round(ne_rate * spec.weight_kg, 2)
                drate_str = str(mcg_min)
                inf_rate = round(mcg_min * 60.0 / 16.0, 2)
                damt, vol = 4.0, 250.0
            else:
                # Volumetric mL/hr (4 mg in 250 mL = 16 mcg/mL) requiring concentration conversion!
                dname = "Norepinephrine (ml/hr)"
                ml_hr = round(ne_rate * spec.weight_kg * 60.0 / 16.0, 2)
                drate_str = str(ml_hr)
                inf_rate = ml_hr
                damt, vol = 4.0, 250.0

            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": off_min,
                    "drugname": dname, "drugrate": drate_str, "infusionrate": inf_rate,
                    "drugamount": damt, "volumeoffluid": vol, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1

        # Add dirty string & unconfirmed-concentration `ml/hr` edge rows in `infusionDrug` to test 95x VIS guard
        if spec.idx % 18 == 0:
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": 90,
                    "drugname": "Norepinephrine (mcg/kg/min)", "drugrate": "OFF", "infusionrate": 0.0,
                    "drugamount": 4.0, "volumeoffluid": 250.0, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1
        if spec.cohort_group == "eligible" and spec.idx % 14 == 2:
            # Unconfirmed mL/hr without drugamount/volumeoffluid (MUST evaluate to NULL, never 42.0 * 100 = 4200!)
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": 150,
                    "drugname": "Norepinephrine (ml/hr)", "drugrate": "42.0", "infusionrate": 42.0,
                    "drugamount": None, "volumeoffluid": None, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": 160,
                    "drugname": "Vasopressin (ml/hr)", "drugrate": "6.0", "infusionrate": 6.0,
                    "drugamount": None, "volumeoffluid": None, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1
        if spec.has_shock and spec.idx % 4 == 1:
            # Valid Vasopressin (units/min) + Phenylephrine (mcg/kg/min)
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": 180,
                    "drugname": "Vasopressin (units/min)", "drugrate": "0.04", "infusionrate": 6.0,
                    "drugamount": 20.0, "volumeoffluid": 100.0, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": 185,
                    "drugname": "Phenylephrine (mcg/kg/min)", "drugrate": "0.40", "infusionrate": 12.0,
                    "drugamount": 40.0, "volumeoffluid": 250.0, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1

        for t_hr, dob_rate in series["dobut"]:
            off_min = int(round(t_hr * 60.0))
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": unit_stay_id, "infusionoffset": off_min,
                    "drugname": "Dobutamine (mcg/kg/min)", "drugrate": str(dob_rate), "infusionrate": 15.0,
                    "drugamount": 250.0, "volumeoffluid": 250.0, "patientweight": spec.weight_kg,
                }
            )
            inf_id += 1

        # Phase 8: timed invasive mechanical ventilation in `treatment` (APACHE `intubated` covers Class 3)
        if spec.cohort_group == "eligible" and spec.idx % 11 == 4:
            tx_rows.append(
                {
                    "treatmentid": tx_id, "patientunitstayid": unit_stay_id, "treatmentoffset": 840,
                    "treatmentstring": "pulmonary|ventilation and oxygenation|mechanical ventilation",
                    "activeupondischarge": False,
                }
            )
            tx_id += 1

        # CRRT / Dialysis in `treatment`
        if spec.crrt_initiated and spec.crrt_offset_hours is not None:
            tx_rows.append(
                {
                    "treatmentid": tx_id, "patientunitstayid": unit_stay_id,
                    "treatmentoffset": int(round(spec.crrt_offset_hours * 60.0)),
                    "treatmentstring": "renal|dialysis|C V V H D",
                    "activeupondischarge": False,
                }
            )
            tx_id += 1

    # Persist all 16 eICU-CRD v2.0 tables
    pd.DataFrame(patient_rows).to_csv(eicu_root / "patient.csv.gz", index=False, compression="gzip")
    pd.DataFrame(admdrug_rows).to_csv(eicu_root / "admissionDrug.csv.gz", index=False, compression="gzip")
    pd.DataFrame(diag_rows).to_csv(eicu_root / "diagnosis.csv.gz", index=False, compression="gzip")
    pd.DataFrame(admdx_rows).to_csv(eicu_root / "admissionDx.csv.gz", index=False, compression="gzip")
    pd.DataFrame(pasthx_rows).to_csv(eicu_root / "pastHistory.csv.gz", index=False, compression="gzip")
    pd.DataFrame(lab_rows).to_csv(eicu_root / "lab.csv.gz", index=False, compression="gzip")
    pd.DataFrame(vital_p_rows).to_csv(eicu_root / "vitalPeriodic.csv.gz", index=False, compression="gzip")
    pd.DataFrame(vital_ap_rows).to_csv(eicu_root / "vitalAperiodic.csv.gz", index=False, compression="gzip")
    pd.DataFrame(nurse_rows).to_csv(eicu_root / "nurseCharting.csv.gz", index=False, compression="gzip")
    pd.DataFrame(resp_chart_rows).to_csv(eicu_root / "respiratoryCharting.csv.gz", index=False, compression="gzip")
    pd.DataFrame(aps_rows).to_csv(eicu_root / "apacheApsVar.csv.gz", index=False, compression="gzip")
    pd.DataFrame(apr_rows).to_csv(eicu_root / "apachePatientResult.csv.gz", index=False, compression="gzip")
    pd.DataFrame(io_rows).to_csv(eicu_root / "intakeOutput.csv.gz", index=False, compression="gzip")
    pd.DataFrame(inf_rows).to_csv(eicu_root / "infusionDrug.csv.gz", index=False, compression="gzip")
    pd.DataFrame(med_rows).to_csv(eicu_root / "medication.csv.gz", index=False, compression="gzip")
    pd.DataFrame(tx_rows).to_csv(eicu_root / "treatment.csv.gz", index=False, compression="gzip")


def _summarize_cohort_sanitized(specs: list[SyntheticStaySpec], db_label: str) -> dict[str, Any]:
    """Compute strictly de-identified aggregate counts & IQR/mean metrics (all N >= 10, no extrema)."""
    eligible = [s for s in specs if s.cohort_group == "eligible"]
    group_counts: dict[str, int] = {}
    for s in specs:
        group_counts[s.cohort_group] = group_counts.get(s.cohort_group, 0) + 1

    ckd_counts: dict[str, int] = {}
    traj_counts: dict[str, int] = {}
    for s in eligible:
        ckd_counts[s.ckd_strata] = ckd_counts.get(s.ckd_strata, 0) + 1
        key = f"class_{s.traj_class}"
        traj_counts[key] = traj_counts.get(key, 0) + 1

    n_aki23 = sum(1 for s in eligible if s.kdigo_aki_stage23)
    n_crrt = sum(1 for s in eligible if s.crrt_initiated)
    n_death = sum(1 for s in eligible if s.died_in_hosp)
    n_competing_death_no_crrt = sum(1 for s in eligible if s.died_in_hosp and not s.crrt_initiated)

    all_checked_cells = {
        **group_counts,
        **ckd_counts,
        **traj_counts,
        "kdigo_aki_stage23": n_aki23,
        "crrt_initiated": n_crrt,
        "in_hospital_death": n_death,
        "competing_death_without_crrt": n_competing_death_no_crrt,
    }
    for cell_name, cnt in all_checked_cells.items():
        if cnt < MIN_CELL_COUNT:
            raise RuntimeError(
                f"[{db_label}] Privacy/statistical cell threshold violated for '{cell_name}': N={cnt} < {MIN_CELL_COUNT}"
            )

    ages = np.array([s.age_num for s in eligible], dtype=float)
    scrs = np.array([s.baseline_scr for s in eligible], dtype=float)

    return {
        "total_stays_n": len(specs),
        "eligible_crs1_n": len(eligible),
        "cohort_flow_counts": group_counts,
        "baseline_ckd_strata_counts": ckd_counts,
        "latent_trajectory_class_counts": traj_counts,
        "outcomes_eligible_counts": {
            "kdigo_aki_stage23_n": n_aki23,
            "crrt_initiated_n": n_crrt,
            "in_hospital_mortality_n": n_death,
            "competing_death_without_crrt_n": n_competing_death_no_crrt,
        },
        "continuous_summary_no_extrema": {
            "age_years": {
                "mean": round(float(np.mean(ages)), 2),
                "sd": round(float(np.std(ages, ddof=1)), 2),
                "median": round(float(np.median(ages)), 2),
                "q25": round(float(np.percentile(ages, 25)), 2),
                "q75": round(float(np.percentile(ages, 75)), 2),
            },
            "baseline_scr_mg_dl": {
                "mean": round(float(np.mean(scrs)), 2),
                "sd": round(float(np.std(scrs, ddof=1)), 2),
                "median": round(float(np.median(scrs)), 2),
                "q25": round(float(np.percentile(scrs, 25)), 2),
                "q75": round(float(np.percentile(scrs, 75)), 2),
            },
        },
    }


def generate_all_mock_data(
    mock_root: str | Path = "data/mock",
    summary_output: str | Path = "outputs/aggregates/mock_cohort_summary.json",
    n_per_db: int = 300,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Generate synthetic MIMIC-IV v3.1 and eICU-CRD v2.0 mock tables and sanitized summary."""
    rng_mimic = np.random.default_rng(seed)
    rng_eicu = np.random.default_rng(seed + 101)

    root = Path(mock_root)
    mimic_specs = _build_stay_blueprints(n_per_db=n_per_db, rng=rng_mimic)
    eicu_specs = _build_stay_blueprints(n_per_db=n_per_db, rng=rng_eicu)

    _write_mimic_mock(mimic_specs, root / "mimic", rng_mimic)
    _write_eicu_mock(eicu_specs, root / "eicu", rng_eicu)

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "synthetic_only": True,
        "seed": seed,
        "min_cell_size_enforced": MIN_CELL_COUNT,
        "databases": {
            "mimic_iv_mock": _summarize_cohort_sanitized(mimic_specs, "mimic_iv_mock"),
            "eicu_crd_mock": _summarize_cohort_sanitized(eicu_specs, "eicu_crd_mock"),
        },
    }

    sum_path = Path(summary_output)
    sum_path.parent.mkdir(parents=True, exist_ok=True)
    sum_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    m_sum = summary["databases"]["mimic_iv_mock"]
    e_sum = summary["databases"]["eicu_crd_mock"]
    print(
        "[MockGenerator] Generated synthetic dual-ICU datasets "
        f"(seed={seed}): "
        f"MIMIC-IV total_N={m_sum['total_stays_n']} (eligible_CRS1_N={m_sum['eligible_crs1_n']}); "
        f"eICU-CRD total_N={e_sum['total_stays_n']} (eligible_CRS1_N={e_sum['eligible_crs1_n']})."
    )
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate high-fidelity synthetic MIMIC-IV v3.1 & eICU-CRD v2.0 mock data."
    )
    parser.add_argument("--mock-root", default="data/mock", help="Root folder for synthetic data.")
    parser.add_argument(
        "--summary-output",
        default="outputs/aggregates/mock_cohort_summary.json",
        help="Path for sanitized aggregate cohort summary JSON.",
    )
    parser.add_argument("--n-per-db", type=int, default=300, help="Number of synthetic stays per database.")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="Deterministic RNG seed.")
    args = parser.parse_args()
    generate_all_mock_data(
        mock_root=args.mock_root,
        summary_output=args.summary_output,
        n_per_db=args.n_per_db,
        seed=args.seed,
    )


if __name__ == "__main__":
    main()
