"""Dual-database CRS-1 cohort extraction, 72h timeseries, RPP subcohort, & Statin TTE pipeline.

Supports `--mode mock` (closed-loop testing on `data/mock/`) and `--mode real`
(local execution on `.env` real MIMIC-IV & eICU-CRD datasets).

Executes modular SQL scripts `01` -> `02` -> `03` -> `04` for each database and writes
ZSTD-compressed Parquet files strictly to git-ignored `data/processed/{mode}/{mimic,eicu}/`:
  - `cohort_wide.parquet`
  - `timeseries_72h_long.parquet`
  - `cvp_subcohort_72h.parquet` (`RPP = MAP - CVP` physiological subcohort)
  - `tte_cohort.parquet` (Atorvastatin / Simvastatin TTE patient-level table)
  - `tte_statin_hourly_48h.parquet` (48h post-Time-Zero hourly exposure panel)

Emits ONLY sanitized aggregate QC metrics (`<10` small-cell masking, zero extrema,
zero individual IDs/rows) to `outputs/aggregates/qc_summary.json` and stdout.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
from typing import Any

import duckdb
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[2]
SMALL_CELL_THRESHOLD = 10

CSV_COLUMN_TYPE_OVERRIDES: dict[str, dict[str, str]] = {
    "labevents": {"value": "VARCHAR", "valuenum": "DOUBLE"},
    "prescriptions": {"dose_val_rx": "VARCHAR", "form_val_disp": "VARCHAR", "doses_per_24_hrs": "DOUBLE"},
    "chartevents": {"value": "VARCHAR", "valuenum": "DOUBLE"},
    "outputevents": {"value": "DOUBLE"},
    "inputevents": {
        "amount": "DOUBLE",
        "rate": "DOUBLE",
        "totalamount": "DOUBLE",
        "patientweight": "DOUBLE",
        "originalamount": "DOUBLE",
        "originalrate": "DOUBLE",
    },
    "procedureevents": {
        "value": "DOUBLE",
        "patientweight": "DOUBLE",
        "originalamount": "DOUBLE",
        "originalrate": "DOUBLE",
    },
    "patient": {
        "age": "VARCHAR",
        "uniquepid": "VARCHAR",
        "admissionheight": "DOUBLE",
        "admissionweight": "DOUBLE",
        "dischargeweight": "DOUBLE",
    },
    "admissionDrug": {
        "drugdosage": "DOUBLE",
        "rxincluded": "VARCHAR",
        "writtenineicu": "VARCHAR",
    },
    "lab": {"labresult": "DOUBLE", "labresulttext": "VARCHAR"},
    "vitalPeriodic": {
        "temperature": "VARCHAR",
        "sao2": "DOUBLE",
        "heartrate": "DOUBLE",
        "respiration": "DOUBLE",
        "cvp": "DOUBLE",
        "etco2": "VARCHAR",
        "systemicsystolic": "DOUBLE",
        "systemicdiastolic": "DOUBLE",
        "systemicmean": "DOUBLE",
        "pasystolic": "VARCHAR",
        "padiastolic": "VARCHAR",
        "pamean": "VARCHAR",
        "icp": "VARCHAR",
    },
    "vitalAperiodic": {
        "noninvasivesystolic": "DOUBLE",
        "noninvasivediastolic": "DOUBLE",
        "noninvasivemean": "DOUBLE",
        "paop": "VARCHAR",
        "cardiacoutput": "VARCHAR",
        "cardiacinput": "VARCHAR",
        "svr": "VARCHAR",
        "svri": "VARCHAR",
        "pvr": "VARCHAR",
        "pvri": "VARCHAR",
    },
    "nurseCharting": {"nursingchartvalue": "VARCHAR"},
    "respiratoryCharting": {"respchartvalue": "VARCHAR"},
    "intakeOutput": {
        "intaketotal": "DOUBLE",
        "outputtotal": "DOUBLE",
        "dialysistotal": "DOUBLE",
        "nettotal": "DOUBLE",
        "cellvaluenumeric": "DOUBLE",
        "cellvaluetext": "VARCHAR",
    },
    "infusionDrug": {
        "drugrate": "VARCHAR",
        "infusionrate": "DOUBLE",
        "drugamount": "DOUBLE",
        "volumeoffluid": "DOUBLE",
        "patientweight": "DOUBLE",
    },
    "medication": {
        "dosage": "VARCHAR",
        "drugivadmixture": "VARCHAR",
        "drugordercancelled": "VARCHAR",
        "prn": "VARCHAR",
    },
}

MIMIC_REQUIRED_TABLES: dict[str, tuple[str, ...]] = {
    "hosp": (
        "patients",
        "admissions",
        "diagnoses_icd",
        "procedures_icd",
        "d_labitems",
        "labevents",
        "prescriptions",
    ),
    "icu": ("icustays", "chartevents", "outputevents", "inputevents", "procedureevents"),
}

EICU_REQUIRED_TABLES: tuple[str, ...] = (
    "patient",
    "diagnosis",
    "admissionDx",
    "pastHistory",
    "lab",
    "vitalPeriodic",
    "vitalAperiodic",
    "nurseCharting",
    "respiratoryCharting",
    "apacheApsVar",
    "intakeOutput",
    "infusionDrug",
    "medication",
    "treatment",
)

MIMIC_OPTIONAL_TABLES: dict[str, tuple[str, ...]] = {
    "icu": ("d_items",),
}

EICU_OPTIONAL_TABLES: tuple[str, ...] = ("admissionDrug",)

SQL_PIPELINE_SCRIPTS: tuple[str, ...] = (
    "01_cohort_selection.sql",
    "02_kdigo_outcome.sql",
    "03_72h_timeseries.sql",
    "04_tte_drug_exposure.sql",
)

CONTINUOUS_QC_SPECS: tuple[tuple[str, str, str, str], ...] = (
    ("wide", "age_years", "age_years", "years"),
    ("wide", "weight_kg", "weight_kg", "kg"),
    ("wide", "icu_los_hours", "icu_los_hours", "hours"),
    ("wide", "baseline_scr_mg_dl", "baseline_scr_mg_dl", "mg/dL"),
    ("wide", "baseline_lactate_mmol_l", "baseline_lactate_mmol_l", "mmol/L"),
    ("wide", "peak_scr_7d_mg_dl", "peak_scr_7d_mg_dl", "mg/dL"),
    ("wide", "min_uo_6h_ml_kg_h", "min_uo_6h_ml_kg_h", "mL/kg/h"),
    ("long", "scr_mg_dl", "win12h_scr_mg_dl", "mg/dL"),
    ("long", "scr_slope_12h", "win12h_scr_slope", "mg/dL/12h"),
    ("long", "urine_output_ml", "win12h_urine_output_ml", "mL/12h"),
    ("long", "urine_rate_ml_kg_h", "win12h_urine_rate_ml_kg_h", "mL/kg/h"),
    ("long", "furosemide_eq_mg", "win12h_furosemide_eq_mg", "mg/12h"),
    ("long", "diuretic_efficiency_ml_per_40mg", "win12h_diuretic_efficiency", "mL/40mg"),
    ("long", "map_mmhg", "win12h_map_mmhg", "mmHg"),
    ("long", "cvp_mmhg", "win12h_cvp_mmhg", "mmHg"),
    ("cvp", "rpp_mmhg", "win12h_rpp_mmhg", "mmHg"),
    ("long", "vis_score", "win12h_vis_score", "score"),
    ("long", "net_fluid_balance_ml", "win12h_net_fluid_balance_ml", "mL/12h"),
    ("long", "non_renal_sofa", "win12h_non_renal_sofa", "score"),
)


def _resolve_table_file(folder: Path, table_name: str, required: bool = True) -> tuple[Path | None, str | None]:
    """Locate `.parquet`, `.csv.gz`, or `.csv` file for `table_name` under `folder`."""
    for suffix, fmt in ((".parquet", "parquet"), (".csv.gz", "csv.gz"), (".csv", "csv")):
        candidate = folder / f"{table_name}{suffix}"
        if candidate.is_file():
            return candidate, fmt
    target_lower = table_name.lower()
    if folder.is_dir():
        for entry in folder.iterdir():
            if not entry.is_file():
                continue
            name_low = entry.name.lower()
            for suffix, fmt in ((".parquet", "parquet"), (".csv.gz", "csv.gz"), (".csv", "csv")):
                if name_low == f"{target_lower}{suffix}":
                    return entry, fmt
    if required:
        raise FileNotFoundError(f"Required table '{table_name}' not found in {folder.name}/")
    return None, None


def _create_source_view(
    con: duckdb.DuckDBPyConnection,
    schema_name: str,
    table_name: str,
    file_path: Path,
    file_format: str,
) -> None:
    """Register a streaming DuckDB view with explicit type overrides on mixed CSV columns."""
    escaped = str(file_path).replace("'", "''")
    con.execute(f"CREATE SCHEMA IF NOT EXISTS {schema_name};")

    if file_format == "parquet":
        con.execute(
            f"CREATE OR REPLACE VIEW {schema_name}.{table_name} AS SELECT * FROM read_parquet('{escaped}');"
        )
        return

    overrides = CSV_COLUMN_TYPE_OVERRIDES.get(table_name, {})
    types_clause = ""
    if overrides:
        desc_rows = con.execute(
            f"DESCRIBE SELECT * FROM read_csv_auto('{escaped}', header=true, sample_size=64, ignore_errors=true)"
        ).fetchall()
        present_cols = {str(r[0]) for r in desc_rows}
        applicable = {col: dtype for col, dtype in overrides.items() if col in present_cols}
        if applicable:
            pairs = ", ".join(f"'{col}': '{dtype}'" for col, dtype in applicable.items())
            types_clause = f", types={{{pairs}}}"

    con.execute(
        f"CREATE OR REPLACE VIEW {schema_name}.{table_name} AS "
        f"SELECT * FROM read_csv_auto('{escaped}', header=true, sample_size=2048, ignore_errors=true{types_clause});"
    )


def _register_all_duckdb_views(con: duckdb.DuckDBPyConnection, mimic_dir: Path, eicu_dir: Path) -> None:
    """Mount MIMIC-IV (`mimic_hosp`, `mimic_icu`) and eICU-CRD (`eicu`) streaming views."""
    for sub_mod, tables in MIMIC_REQUIRED_TABLES.items():
        schema_name = f"mimic_{sub_mod}"
        mod_folder = mimic_dir / sub_mod
        for tbl in tables:
            fpath, fmt = _resolve_table_file(mod_folder, tbl, required=True)
            assert fpath is not None and fmt is not None
            _create_source_view(con, schema_name, tbl, fpath, fmt)

    for sub_mod, opt_tables in MIMIC_OPTIONAL_TABLES.items():
        schema_name = f"mimic_{sub_mod}"
        mod_folder = mimic_dir / sub_mod
        for tbl in opt_tables:
            fpath, fmt = _resolve_table_file(mod_folder, tbl, required=False)
            if fpath is not None and fmt is not None:
                _create_source_view(con, schema_name, tbl, fpath, fmt)
            else:
                con.execute(
                    f"""
                    CREATE SCHEMA IF NOT EXISTS {schema_name};
                    CREATE OR REPLACE VIEW {schema_name}.d_items AS
                    SELECT CAST(NULL AS BIGINT) AS itemid,
                           CAST(NULL AS VARCHAR) AS label
                    WHERE FALSE;
                    """
                )

    for tbl in EICU_REQUIRED_TABLES:
        fpath, fmt = _resolve_table_file(eicu_dir, tbl, required=True)
        assert fpath is not None and fmt is not None
        _create_source_view(con, "eicu", tbl, fpath, fmt)

    for tbl in EICU_OPTIONAL_TABLES:
        fpath, fmt = _resolve_table_file(eicu_dir, tbl, required=False)
        if fpath is not None and fmt is not None:
            _create_source_view(con, "eicu", tbl, fpath, fmt)
        else:
            # Create empty schema-compatible fallback view if `admissionDrug` absent in custom unit fixtures
            con.execute(
                """
                CREATE SCHEMA IF NOT EXISTS eicu;
                CREATE OR REPLACE VIEW eicu.admissionDrug AS
                SELECT CAST(NULL AS BIGINT) AS admissiondrugid,
                       CAST(NULL AS BIGINT) AS patientunitstayid,
                       CAST(NULL AS VARCHAR) AS drugname,
                       CAST(NULL AS DOUBLE) AS drugdosage
                WHERE FALSE;
                """
            )


def _build_wide_table_and_export(
    con: duckdb.DuckDBPyConnection,
    work_schema: str,
    out_dir: Path,
) -> None:
    """Build harmonized `cohort_wide` and export all 5 ZSTD Parquet tables per database."""
    out_dir.mkdir(parents=True, exist_ok=True)
    wide_pq = str(out_dir / "cohort_wide.parquet").replace("'", "''")
    long_pq = str(out_dir / "timeseries_72h_long.parquet").replace("'", "''")
    cvp_pq = str(out_dir / "cvp_subcohort_72h.parquet").replace("'", "''")
    tte_c_pq = str(out_dir / "tte_cohort.parquet").replace("'", "''")
    tte_h_pq = str(out_dir / "tte_statin_hourly_48h.parquet").replace("'", "''")

    con.execute(f"SET schema = '{work_schema}';")
    con.execute(
        """
        CREATE OR REPLACE TABLE cohort_wide AS
        WITH ts_agg AS (
            SELECT
                cohort_stay_id,
                COUNT(*) AS active_windows_72h_n,
                MAX(scr_mg_dl) FILTER (WHERE window_idx = 0) AS scr_w0_mg_dl,
                MAX(scr_mg_dl) FILTER (WHERE window_idx = 5) AS scr_w5_mg_dl,
                AVG(scr_slope_12h) AS scr_slope_72h_mean,
                SUM(urine_output_ml) AS urine_output_72h_ml,
                AVG(urine_rate_ml_kg_h) AS urine_rate_72h_ml_kg_h,
                SUM(furosemide_eq_mg) AS furosemide_eq_72h_mg,
                CASE
                    WHEN SUM(furosemide_eq_mg) > 0.0
                    THEN ROUND(SUM(urine_output_ml) / (SUM(furosemide_eq_mg) / 40.0), 2)
                    ELSE NULL
                END AS diuretic_efficiency_72h_ml_per_40mg,
                ROUND(AVG(map_mmhg), 2) AS map_72h_mean_mmhg,
                ROUND(AVG(cvp_mmhg), 2) AS cvp_72h_mean_mmhg,
                ROUND(MAX(vis_score), 2) AS vis_72h_max,
                ROUND(SUM(net_fluid_balance_ml), 2) AS net_fluid_balance_72h_ml,
                MAX(non_renal_sofa) FILTER (WHERE window_idx = 0) AS non_renal_sofa_w0,
                MAX(non_renal_sofa) AS non_renal_sofa_72h_max
            FROM timeseries_72h
            GROUP BY cohort_stay_id
        ),
        rpp_agg AS (
            SELECT
                cohort_stay_id,
                ROUND(AVG(rpp_mmhg), 2) AS rpp_72h_mean_mmhg
            FROM cvp_subcohort_72h
            GROUP BY cohort_stay_id
        )
        SELECT
            cb.database_source,
            cb.cohort_stay_id,
            cb.hosp_stay_id,
            cb.age_years,
            cb.gender,
            cb.weight_kg,
            cb.weight_imputed_flag,
            cb.icu_los_hours,
            cb.hosp_los_hours,
            cb.has_cardiogenic_shock,
            cb.baseline_ckd_flag,
            cb.baseline_ckd_stage,
            cb.eicu_high_completeness_hosp,
            cb.iv_loop_diuretic_72h_flag,
            ko.baseline_scr_mg_dl,
            ko.baseline_scr_source,
            ko.scr_24h_last_mg_dl,
            ko.scr_48h_last_mg_dl,
            ko.scr_72h_last_mg_dl,
            ko.peak_scr_7d_mg_dl,
            ko.last_hosp_scr_28d_mg_dl,
            ko.min_uo_6h_ml_kg_h,
            ko.kdigo_scr_stage,
            ko.kdigo_uo_stage,
            ko.kdigo_stage_24h,
            ko.kdigo_stage_48h,
            ko.kdigo_stage_72h,
            ko.kdigo_aki_stage,
            ko.scr_rise_03_post24h,
            ko.scr_rise_03_post48h,
            ko.scr_rise_03_post72h,
            ko.aki_any_flag,
            ko.aki_24h_established_flag,
            ko.aki_stage23_flag,
            ko.aki_stage23_scr_only_7d,
            ko.aki_onset_hr,
            ko.aki_stage23_onset_hr,
            ko.scr_aki23_onset_hr,
            ko.crrt_7d_flag,
            ko.crrt_hosp_flag,
            ko.crrt_onset_hr,
            ko.death_in_hosp,
            ko.death_in_hosp_28d,
            ko.death_28d,
            ko.death_90d,
            ko.last_scr_ge_2x_baseline_flag,
            ko.make28_in_hosp,
            ko.in_hosp_death_hr_from_icu,
            ko.hosp_disch_hr_from_icu,
            ko.followup_days,
            ko.fg_crrt_status,
            ko.fg_crrt_time_hr,
            ko.fg_aki23_status,
            ko.fg_aki23_time_hr,
            ko.fg_aki23_scr_status,
            ko.fg_aki23_scr_time_hr,
            bb.baseline_lactate_mmol_l,
            bb.lactate_missing_flag,
            bb.baseline_lactate_imputed,
            bb.baseline_bnp_pg_ml,
            bb.bnp_present_flag,
            bb.baseline_cvp_mmhg,
            bb.cvp_monitored_72h_flag,
            bb.bicarb_pre24h_mmol_l,
            bb.bicarb_pre48h_mmol_l,
            bb.bicarb_pre72h_mmol_l,
            bb.ph_pre24h,
            bb.ph_pre48h,
            bb.ph_pre72h,
            COALESCE(tc.mech_vent_48h_flag, 0) AS mech_vent_48h_flag,
            tc.mech_vent_onset_hr,
            CASE WHEN tc.mech_vent_onset_hr IS NOT NULL AND tc.mech_vent_onset_hr <= 24.0 THEN 1 ELSE 0 END AS mech_vent_pre24h_flag,
            CASE WHEN COALESCE(tc.mech_vent_48h_flag, 0) = 1 THEN 1 ELSE 0 END AS mech_vent_pre48h_flag,
            COALESCE(ta.active_windows_72h_n, 0) AS active_windows_72h_n,
            ta.scr_w0_mg_dl,
            ta.scr_w5_mg_dl,
            ROUND(ta.scr_slope_72h_mean, 4) AS scr_slope_72h_mean,
            ROUND(ta.urine_output_72h_ml, 2) AS urine_output_72h_ml,
            ROUND(ta.urine_rate_72h_ml_kg_h, 4) AS urine_rate_72h_ml_kg_h,
            ROUND(ta.furosemide_eq_72h_mg, 2) AS furosemide_eq_72h_mg,
            ta.diuretic_efficiency_72h_ml_per_40mg,
            ta.map_72h_mean_mmhg,
            ta.cvp_72h_mean_mmhg,
            ra.rpp_72h_mean_mmhg,
            ta.vis_72h_max,
            ta.net_fluid_balance_72h_ml,
            ta.non_renal_sofa_w0,
            ta.non_renal_sofa_72h_max,
            COALESCE(ac.acetazolamide_72h_flag, 0) AS acetazolamide_72h_flag,
            COALESCE(ac.acetazolamide_icu_flag, 0) AS acetazolamide_icu_flag,
            ac.first_acetazolamide_hr,
            COALESCE(ac.acetazolamide_iv_flag, 0) AS acetazolamide_iv_flag,
            ac.acetazolamide_72h_mg,
            COALESCE(ac.acet_pre24h_flag, 0) AS acet_pre24h_flag,
            COALESCE(ac.acet_new_24_48h_flag, 0) AS acet_new_24_48h_flag,
            COALESCE(ac.acet_new_24_72h_flag, 0) AS acet_new_24_72h_flag,
            COALESCE(ac.acet_pre48h_flag, 0) AS acet_pre48h_flag,
            COALESCE(ac.acet_new_48_72h_flag, 0) AS acet_new_48_72h_flag,
            COALESCE(ac.acet_new_48_96h_flag, 0) AS acet_new_48_96h_flag,
            COALESCE(ac.acet_new_72_120h_flag, 0) AS acet_new_72_120h_flag,
            COALESCE(ac.loop_24_48h_flag, 0) AS loop_24_48h_flag,
            COALESCE(ac.loop_24_72h_flag, 0) AS loop_24_72h_flag,
            COALESCE(ac.loop_48_72h_flag, 0) AS loop_48_72h_flag,
            COALESCE(ac.loop_72_120h_flag, 0) AS loop_72_120h_flag,
            ac.uo_48_96h_per24h_ml,
            ac.uo_72_120h_per24h_ml,
            COALESCE(ac.acetazolamide_plus_loop_72h_flag, 0) AS acetazolamide_plus_loop_72h_flag,
            COALESCE(ac.acetazolamide_plus_loop_icu_flag, 0) AS acetazolamide_plus_loop_icu_flag
        FROM cohort_base cb
        JOIN kdigo_outcomes ko ON cb.cohort_stay_id = ko.cohort_stay_id
        JOIN baseline_biomarkers bb ON cb.cohort_stay_id = bb.cohort_stay_id
        LEFT JOIN tte_cohort tc ON cb.cohort_stay_id = tc.cohort_stay_id
        LEFT JOIN ts_agg ta ON cb.cohort_stay_id = ta.cohort_stay_id
        LEFT JOIN rpp_agg ra ON cb.cohort_stay_id = ra.cohort_stay_id
        LEFT JOIN acetazolamide_exposures ac ON cb.cohort_stay_id = ac.cohort_stay_id
        ORDER BY cb.cohort_stay_id;
        """
    )

    con.execute(f"COPY {work_schema}.cohort_wide TO '{wide_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);")
    con.execute(f"COPY {work_schema}.timeseries_72h TO '{long_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);")
    con.execute(f"COPY {work_schema}.cvp_subcohort_72h TO '{cvp_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);")
    con.execute(f"COPY {work_schema}.tte_cohort TO '{tte_c_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);")
    con.execute(f"COPY {work_schema}.tte_statin_hourly_48h TO '{tte_h_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);")


def _mask_count(n: int, threshold: int = SMALL_CELL_THRESHOLD) -> int | str:
    """Mask positive small cells (`1 <= n < threshold`) as `'<10'` per PhysioNet DUA rule."""
    if 0 < n < threshold:
        return f"<{threshold}"
    return int(n)


def _query_db_aggregates(con: duckdb.DuckDBPyConnection, work_schema: str) -> dict[str, Any]:
    """Compute strictly de-identified aggregate statistics (counts, missingness, RPP, & TTE summary)."""
    total_wide_n = int(con.execute(f"SELECT COUNT(*) FROM {work_schema}.cohort_wide").fetchone()[0])
    total_long_n = int(con.execute(f"SELECT COUNT(*) FROM {work_schema}.timeseries_72h").fetchone()[0])

    # 1. CONSORT Waterfall + Trajectory Evaluability Reconciliation (0-72h valid marker window check)
    consort_rows = con.execute(
        f"""
        SELECT step_order, step_code, step_label, remaining_n, excluded_n
        FROM {work_schema}.consort_flow
        ORDER BY step_order
        """
    ).fetchall()
    consort_list = [
        {
            "step_order": int(r[0]),
            "step_code": str(r[1]),
            "step_label": str(r[2]),
            "remaining_n": _mask_count(int(r[3])),
            "excluded_n": _mask_count(int(r[4])),
        }
        for r in consort_rows
    ]
    evaluable_traj_n = int(
        con.execute(
            f"""
            SELECT COUNT(DISTINCT cohort_stay_id)
            FROM {work_schema}.timeseries_72h
            WHERE scr_mg_dl IS NOT NULL
               OR urine_output_ml IS NOT NULL
               OR net_fluid_balance_ml IS NOT NULL
               OR map_mmhg IS NOT NULL
            """
        ).fetchone()[0]
    )
    excluded_no_traj_win_n = max(0, total_wide_n - evaluable_traj_n)
    trajectory_reconciliation = {
        "eligible_cohort_wide_n": _mask_count(total_wide_n),
        "excluded_no_valid_72h_trajectory_window_n": _mask_count(excluded_no_traj_win_n),
        "trajectory_evaluable_n": _mask_count(evaluable_traj_n),
        "exclusion_reason": (
            "Zero non-missing observations across all 4 primary longitudinal trajectory markers "
            "(SCr, urine output, net fluid balance, MAP) within 0-72h"
        ),
    }

    # 2. Subgroup & Outcome Counts
    def _group_counts(tbl: str, col: str) -> dict[str, int | str]:
        rows = con.execute(
            f"SELECT CAST({col} AS VARCHAR), COUNT(*) FROM {work_schema}.{tbl} GROUP BY 1 ORDER BY 1"
        ).fetchall()
        return {str(k): _mask_count(int(v)) for k, v in rows}

    subgroup_counts = {
        "eligible_total_n": _mask_count(total_wide_n),
        "active_12h_windows_n": _mask_count(total_long_n),
        "eicu_high_completeness_hosp": _group_counts("cohort_wide", "eicu_high_completeness_hosp"),
        "iv_loop_diuretic_72h_flag": _group_counts("cohort_wide", "iv_loop_diuretic_72h_flag"),
        "lactate_missing_flag": _group_counts("cohort_wide", "lactate_missing_flag"),
        "cvp_monitored_72h_flag": _group_counts("cohort_wide", "cvp_monitored_72h_flag"),
        "bnp_present_flag": _group_counts("cohort_wide", "bnp_present_flag"),
        "baseline_ckd_flag": _group_counts("cohort_wide", "baseline_ckd_flag"),
        "baseline_ckd_stage": _group_counts("cohort_wide", "baseline_ckd_stage"),
        "baseline_scr_source": _group_counts("cohort_wide", "baseline_scr_source"),
        "has_cardiogenic_shock": _group_counts("cohort_wide", "has_cardiogenic_shock"),
        "kdigo_stage_72h": _group_counts("cohort_wide", "kdigo_stage_72h"),
        "kdigo_aki_stage": _group_counts("cohort_wide", "kdigo_aki_stage"),
        "aki_24h_established_flag": _group_counts("cohort_wide", "aki_24h_established_flag"),
        "aki_stage23_flag": _group_counts("cohort_wide", "aki_stage23_flag"),
        "aki_stage23_scr_only_7d": _group_counts("cohort_wide", "aki_stage23_scr_only_7d"),
        "acetazolamide_72h_flag": _group_counts("cohort_wide", "acetazolamide_72h_flag"),
        "acetazolamide_icu_flag": _group_counts("cohort_wide", "acetazolamide_icu_flag"),
        "acetazolamide_plus_loop_72h_flag": _group_counts("cohort_wide", "acetazolamide_plus_loop_72h_flag"),
        "acetazolamide_plus_loop_icu_flag": _group_counts("cohort_wide", "acetazolamide_plus_loop_icu_flag"),
        "crrt_7d_flag": _group_counts("cohort_wide", "crrt_7d_flag"),
        "crrt_hosp_flag": _group_counts("cohort_wide", "crrt_hosp_flag"),
        "death_in_hosp": _group_counts("cohort_wide", "death_in_hosp"),
        "death_in_hosp_28d": _group_counts("cohort_wide", "death_in_hosp_28d"),
        "death_28d": _group_counts("cohort_wide", "death_28d"),
        "death_90d": _group_counts("cohort_wide", "death_90d"),
        "last_scr_ge_2x_baseline_flag": _group_counts("cohort_wide", "last_scr_ge_2x_baseline_flag"),
        "make28_in_hosp": _group_counts("cohort_wide", "make28_in_hosp"),
        "fg_crrt_status": _group_counts("cohort_wide", "fg_crrt_status"),
        "fg_aki23_status": _group_counts("cohort_wide", "fg_aki23_status"),
        "fg_aki23_scr_status": _group_counts("cohort_wide", "fg_aki23_scr_status"),
    }

    # 3. CVP Physiological Subcohort (`RPP = MAP - CVP`) Summary
    cvp_row = con.execute(
        f"""
        SELECT
            COUNT(DISTINCT cohort_stay_id) AS stays_n,
            COUNT(*) AS win_n,
            COUNT(*) FILTER (WHERE rpp_lt_60_flag = 1) AS rpp_lt60_n,
            COUNT(*) FILTER (WHERE cvp_gt_12_flag = 1) AS cvp_gt12_n
        FROM {work_schema}.cvp_subcohort_72h
        """
    ).fetchone()
    cvp_sub_summary = {
        "monitored_stays_n": _mask_count(int(cvp_row[0])),
        "monitored_12h_windows_n": _mask_count(int(cvp_row[1])),
        "windows_rpp_lt_60mmhg_n": _mask_count(int(cvp_row[2])),
        "windows_cvp_gt_12mmhg_n": _mask_count(int(cvp_row[3])),
    }

    # 4. Target Trial Emulation (`04_tte_drug_exposure.sql`) Sanitized Summary
    tte_row = con.execute(
        f"""
        SELECT
            COUNT(*) FILTER (WHERE pre_icu_any_statin_flag = 1),
            COUNT(*) FILTER (WHERE atorva_48h_flag = 1),
            COUNT(*) FILTER (WHERE atorva_high_intensity_48h_flag = 1),
            COUNT(*) FILTER (WHERE new_initiator_atorva_48h_flag = 1),
            COUNT(*) FILTER (WHERE simva_48h_flag = 1),
            COUNT(*) FILTER (WHERE any_statin_48h_flag = 1),
            COUNT(*) FILTER (WHERE statin_safety_contraindication_flag = 1),
            COUNT(*) FILTER (WHERE liver_safety_measured_flag = 1),
            COUNT(*) FILTER (WHERE lipid_panel_measured_flag = 1),
            COUNT(*) FILTER (WHERE nco_uti_flag = 1),
            COUNT(*) FILTER (WHERE nco_pressure_ulcer_flag = 1),
            QUANTILE_CONT(first_atorva_hr_48h, 0.25),
            QUANTILE_CONT(first_atorva_hr_48h, 0.50),
            QUANTILE_CONT(first_atorva_hr_48h, 0.75)
        FROM {work_schema}.tte_cohort
        """
    ).fetchone()
    tte_hourly_n = int(con.execute(f"SELECT COUNT(*) FROM {work_schema}.tte_statin_hourly_48h").fetchone()[0])
    atorva_n = int(tte_row[1] or 0)
    tte_summary = {
        "hourly_grace_panel_rows_n": _mask_count(tte_hourly_n),
        "pre_icu_any_statin_n": _mask_count(int(tte_row[0])),
        "atorvastatin_48h_exposed_n": _mask_count(atorva_n),
        "atorvastatin_high_intensity_48h_n": _mask_count(int(tte_row[2])),
        "atorvastatin_new_initiator_48h_n": _mask_count(int(tte_row[3])),
        "simvastatin_48h_exposed_n": _mask_count(int(tte_row[4])),
        "any_statin_class_48h_exposed_n": _mask_count(int(tte_row[5])),
        "statin_safety_contraindication_n": _mask_count(int(tte_row[6])),
        "liver_safety_measured_n": _mask_count(int(tte_row[7])),
        "lipid_panel_measured_n": _mask_count(int(tte_row[8])),
        "nco_uti_events_n": _mask_count(int(tte_row[9])),
        "nco_pressure_ulcer_events_n": _mask_count(int(tte_row[10])),
        "atorvastatin_init_hr_iqr": (
            {
                "q25": round(float(tte_row[11]), 2),
                "median": round(float(tte_row[12]), 2),
                "q75": round(float(tte_row[13]), 2),
            }
            if atorva_n >= SMALL_CELL_THRESHOLD and tte_row[12] is not None
            else None
        ),
    }

    # 5. Variable Missingness (%)
    wide_missing_cols = (
        "age_years",
        "weight_kg",
        "baseline_scr_mg_dl",
        "baseline_lactate_mmol_l",
        "baseline_bnp_pg_ml",
        "baseline_cvp_mmhg",
        "rpp_72h_mean_mmhg",
        "map_72h_mean_mmhg",
        "net_fluid_balance_72h_ml",
        "non_renal_sofa_w0",
    )
    long_missing_cols = (
        "scr_mg_dl",
        "scr_slope_12h",
        "urine_output_ml",
        "urine_rate_ml_kg_h",
        "map_mmhg",
        "net_fluid_balance_ml",
        "cvp_mmhg",
        "furosemide_eq_mg",
        "diuretic_efficiency_ml_per_40mg",
        "non_renal_sofa",
    )

    missing_wide = {
        col: round(
            100.0
            * int(con.execute(f"SELECT COUNT(*) FILTER (WHERE {col} IS NULL) FROM {work_schema}.cohort_wide").fetchone()[0])
            / max(1, total_wide_n),
            2,
        )
        for col in wide_missing_cols
    }
    missing_long = {
        col: round(
            100.0
            * int(con.execute(f"SELECT COUNT(*) FILTER (WHERE {col} IS NULL) FROM {work_schema}.timeseries_72h").fetchone()[0])
            / max(1, total_long_n),
            2,
        )
        for col in long_missing_cols
    }

    # 6. Continuous Distribution Summaries (strictly Mean/SD/Median/Q25/Q75/IQR — NEVER min/max!)
    tbl_map = {"wide": "cohort_wide", "long": "timeseries_72h", "cvp": "cvp_subcohort_72h"}
    distributions: dict[str, dict[str, Any]] = {}
    for tbl_kind, col, metric_key, unit in CONTINUOUS_QC_SPECS:
        tbl_name = tbl_map[tbl_kind]
        row = con.execute(
            f"""
            SELECT
                COUNT({col}) AS n_obs,
                AVG(CAST({col} AS DOUBLE)) AS mean_v,
                STDDEV_SAMP(CAST({col} AS DOUBLE)) AS sd_v,
                QUANTILE_CONT(CAST({col} AS DOUBLE), 0.25) AS q25_v,
                QUANTILE_CONT(CAST({col} AS DOUBLE), 0.50) AS med_v,
                QUANTILE_CONT(CAST({col} AS DOUBLE), 0.75) AS q75_v
            FROM {work_schema}.{tbl_name}
            WHERE {col} IS NOT NULL
            """
        ).fetchone()
        n_obs = int(row[0] or 0)
        if n_obs >= SMALL_CELL_THRESHOLD and row[1] is not None:
            q25 = round(float(row[3]), 3)
            q75 = round(float(row[5]), 3)
            distributions[metric_key] = {
                "unit": unit,
                "n_non_null": n_obs,
                "mean": round(float(row[1]), 3),
                "sd": round(float(row[2] or 0.0), 3),
                "median": round(float(row[4]), 3),
                "q25": q25,
                "q75": q75,
                "iqr": round(q75 - q25, 3),
            }
        else:
            distributions[metric_key] = {
                "unit": unit,
                "n_non_null": _mask_count(n_obs),
                "mean": None,
                "sd": None,
                "median": None,
                "q25": None,
                "q75": None,
                "iqr": None,
            }

    # Dedicated active vasoactive window (`vis_score > 0`) distribution with P95 (never min/max)
    vis_nz_row = con.execute(
        f"""
        SELECT
            COUNT(vis_score) AS n_obs,
            AVG(CAST(vis_score AS DOUBLE)) AS mean_v,
            STDDEV_SAMP(CAST(vis_score AS DOUBLE)) AS sd_v,
            QUANTILE_CONT(CAST(vis_score AS DOUBLE), 0.25) AS q25_v,
            QUANTILE_CONT(CAST(vis_score AS DOUBLE), 0.50) AS med_v,
            QUANTILE_CONT(CAST(vis_score AS DOUBLE), 0.75) AS q75_v,
            QUANTILE_CONT(CAST(vis_score AS DOUBLE), 0.95) AS p95_v
        FROM {work_schema}.timeseries_72h
        WHERE vis_score IS NOT NULL AND vis_score > 0.0
        """
    ).fetchone()
    n_vis_nz = int(vis_nz_row[0] or 0)
    if n_vis_nz >= SMALL_CELL_THRESHOLD and vis_nz_row[1] is not None:
        vz_q25 = round(float(vis_nz_row[3]), 3)
        vz_q75 = round(float(vis_nz_row[5]), 3)
        distributions["win12h_vis_score_nonzero"] = {
            "unit": "score (active VIS>0)",
            "n_non_null": n_vis_nz,
            "mean": round(float(vis_nz_row[1]), 3),
            "sd": round(float(vis_nz_row[2] or 0.0), 3),
            "median": round(float(vis_nz_row[4]), 3),
            "q25": vz_q25,
            "q75": vz_q75,
            "iqr": round(vz_q75 - vz_q25, 3),
            "p95": round(float(vis_nz_row[6]), 3),
        }
    else:
        distributions["win12h_vis_score_nonzero"] = {
            "unit": "score (active VIS>0)",
            "n_non_null": _mask_count(n_vis_nz),
            "mean": None,
            "sd": None,
            "median": None,
            "q25": None,
            "q75": None,
            "iqr": None,
            "p95": None,
        }

    # Per-12h-window Fluid Intake, Output, Urine Output & Uncaptured Infusion Carrier Decomposition (Zero Extrema)
    win_io_rows: list[dict[str, Any]] = []
    db_lbl = "MIMIC-IV (Discovery)" if "mimic" in work_schema else "eICU-CRD (190 Qualified Hospitals)"
    for w_idx in range(6):
        n_active_w = int(
            con.execute(f"SELECT COUNT(*) FROM {work_schema}.timeseries_72h WHERE window_idx = {w_idx}").fetchone()[0]
        )
        for col_expr, tbl_join, var_code, var_label in (
            ("t.fluid_in_ml", "", "fluid_in_ml", "Recorded Fluid Intake (mL/12h)"),
            ("t.fluid_out_ml", "", "fluid_out_ml", "Recorded Total Fluid Output (mL/12h)"),
            ("t.urine_output_ml", "", "urine_output_ml", "Recorded Urine Output (mL/12h)"),
            ("t.net_fluid_balance_ml", "", "net_fluid_balance_ml", "Recorded Net Fluid Balance (mL/12h)"),
            (
                "ca.uncaptured_infusion_carrier_ml",
                f"LEFT JOIN {work_schema}.window_infusion_carrier_audit ca ON t.cohort_stay_id = ca.cohort_stay_id AND t.window_idx = ca.window_idx",
                "uncaptured_infusion_carrier_ml",
                "Estimated Continuous IV Infusion Carrier Not in intakeOutput (mL/12h)",
            ),
            (
                "(t.net_fluid_balance_ml + COALESCE(ca.uncaptured_infusion_carrier_ml, 0.0))",
                f"LEFT JOIN {work_schema}.window_infusion_carrier_audit ca ON t.cohort_stay_id = ca.cohort_stay_id AND t.window_idx = ca.window_idx",
                "carrier_adjusted_net_fluid_balance_ml",
                "Carrier-Adjusted Net Fluid Balance (mL/12h)",
            ),
        ):
            r_w = con.execute(
                f"""
                SELECT
                    COUNT({col_expr}),
                    AVG(CAST({col_expr} AS DOUBLE)),
                    QUANTILE_CONT(CAST({col_expr} AS DOUBLE), 0.25),
                    QUANTILE_CONT(CAST({col_expr} AS DOUBLE), 0.50),
                    QUANTILE_CONT(CAST({col_expr} AS DOUBLE), 0.75)
                FROM {work_schema}.timeseries_72h t
                {tbl_join}
                WHERE t.window_idx = {w_idx} AND {col_expr} IS NOT NULL
                """
            ).fetchone()
            n_obs_w = int(r_w[0] or 0)
            obs_pct = round(100.0 * n_obs_w / max(1, n_active_w), 2)
            if n_obs_w >= SMALL_CELL_THRESHOLD and r_w[3] is not None:
                q25_w = round(float(r_w[2]), 1)
                med_w = round(float(r_w[3]), 1)
                q75_w = round(float(r_w[4]), 1)
                mean_w = round(float(r_w[1]), 1)
                iqr_str = f"{med_w:.1f} [{q25_w:.1f}, {q75_w:.1f}]"
            else:
                q25_w = med_w = q75_w = mean_w = None
                iqr_str = "Suppressed (<10)" if n_obs_w > 0 else "0.0 [0.0, 0.0]"
            win_io_rows.append(
                {
                    "cohort": db_lbl,
                    "window_idx": w_idx,
                    "window_hours": f"{w_idx * 12}-{(w_idx + 1) * 12}h",
                    "variable_code": var_code,
                    "variable_label": var_label,
                    "active_stays_in_window_n": _mask_count(n_active_w),
                    "observed_n": _mask_count(n_obs_w),
                    "observed_pct": obs_pct,
                    "mean_ml": mean_w,
                    "median_ml": med_w,
                    "q25_ml": q25_w,
                    "q75_ml": q75_w,
                    "median_iqr_formatted": iqr_str,
                }
            )

    return {
        "raw_eligible_n": total_wide_n,
        "raw_windows_n": total_long_n,
        "consort_flow": consort_list,
        "trajectory_reconciliation": trajectory_reconciliation,
        "subgroup_counts": subgroup_counts,
        "cvp_subcohort_summary": cvp_sub_summary,
        "tte_statin_summary": tte_summary,
        "window_12h_fluid_io_decomposition": win_io_rows,
        "missingness_rates_pct": {
            "cohort_wide": missing_wide,
            "timeseries_72h_long": missing_long,
        },
        "distributions": distributions,
    }


def _compute_cross_db_comparison_and_unit_checks(
    mimic_agg: dict[str, Any], eicu_agg: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build side-by-side MIMIC vs eICU distribution & SMD table and automated unit sanity checks."""
    comparison: dict[str, Any] = {}
    for _, _, metric_key, unit in (*CONTINUOUS_QC_SPECS, ("long", "vis_score", "win12h_vis_score_nonzero", "score (active VIS>0)")):
        m_d = mimic_agg["distributions"][metric_key]
        e_d = eicu_agg["distributions"][metric_key]
        smd: float | None = None
        if m_d["mean"] is not None and e_d["mean"] is not None:
            denom = math.sqrt(((m_d["sd"] ** 2) + (e_d["sd"] ** 2)) / 2.0)
            smd = round(abs(m_d["mean"] - e_d["mean"]) / denom, 3) if denom > 1e-9 else 0.0
        comparison[metric_key] = {
            "unit": unit,
            "mimic_iv": {k: v for k, v in m_d.items() if k != "unit"},
            "eicu_crd": {k: v for k, v in e_d.items() if k != "unit"},
            "standardized_mean_diff_smd": smd,
        }

    bounds_rules = {
        "baseline_scr_mg_dl": (0.4, 5.0, "mg/dL (guards against umol/L 88.4x scaling error)"),
        "weight_kg": (45.0, 130.0, "kg (guards against lbs 2.2x scaling error)"),
        "win12h_map_mmhg": (50.0, 115.0, "mmHg"),
        "win12h_rpp_mmhg": (30.0, 105.0, "mmHg (Renal Perfusion Pressure = MAP - CVP)"),
        "win12h_non_renal_sofa": (0.0, 20.0, "0..20 non-renal SOFA score"),
    }
    checks: dict[str, Any] = {}
    for key, (lo, hi, desc) in bounds_rules.items():
        m_med = mimic_agg["distributions"][key]["median"]
        e_med = eicu_agg["distributions"][key]["median"]
        m_ok = (m_med is None and mimic_agg["distributions"][key]["n_non_null"] == 0) or (
            m_med is not None and (lo <= m_med <= hi)
        )
        e_ok = (e_med is None and eicu_agg["distributions"][key]["n_non_null"] == 0) or (
            e_med is not None and (lo <= e_med <= hi)
        )
        checks[key] = {
            "expected_median_range": [lo, hi],
            "rule_description": desc,
            "mimic_median": m_med,
            "eicu_median": e_med,
            "status": "PASS" if (m_ok and e_ok) else "WARN",
        }

    # Active vasoactive window (`VIS > 0`) plausibility gate: catches 95x mL/hr vs mcg/kg/min errors!
    m_vz = mimic_agg["distributions"]["win12h_vis_score_nonzero"]
    e_vz = eicu_agg["distributions"]["win12h_vis_score_nonzero"]

    def _vis_nz_ok(d: dict[str, Any]) -> bool:
        if d["mean"] is None:
            return d["n_non_null"] in (0, "<10")
        return (
            float(d["mean"]) < 30.0
            and float(d["p95"]) < 150.0
            and (0.5 <= float(d["median"]) <= 50.0)
        )

    checks["win12h_vis_score"] = {
        "rule_description": "Active vasoactive windows (VIS > 0): mean < 30.0, P95 < 150.0, median in [0.5, 50.0]",
        "expected_nonzero_mean_lt": 30.0,
        "expected_nonzero_p95_lt": 150.0,
        "expected_nonzero_median_range": [0.5, 50.0],
        "mimic_nonzero_n": m_vz["n_non_null"],
        "mimic_nonzero_mean": m_vz["mean"],
        "mimic_nonzero_median": m_vz["median"],
        "mimic_nonzero_p95": m_vz["p95"],
        "eicu_nonzero_n": e_vz["n_non_null"],
        "eicu_nonzero_mean": e_vz["mean"],
        "eicu_nonzero_median": e_vz["median"],
        "eicu_nonzero_p95": e_vz["p95"],
        "status": "PASS" if (_vis_nz_ok(m_vz) and _vis_nz_ok(e_vz)) else "WARN",
    }

    return comparison, checks


def _assert_sanitized_qc_payload(payload: dict[str, Any]) -> None:
    """Block any accidental leakage of extrema (`min`/`max`) or patient identifiers in QC JSON."""
    forbidden_keys = {
        "min",
        "max",
        "minimum",
        "maximum",
        "subject_id",
        "hadm_id",
        "stay_id",
        "patientunitstayid",
        "uniquepid",
        "hospitalid",
        "sample_rows",
    }

    def _walk(node: Any) -> None:
        if isinstance(node, dict):
            bad = forbidden_keys.intersection(node.keys())
            if bad:
                raise RuntimeError(f"Privacy guard blocked forbidden QC keys: {sorted(bad)}")
            for v in node.values():
                _walk(v)
        elif isinstance(node, list):
            for item in node:
                _walk(item)

    _walk(payload)


def run_extraction_pipeline(
    mode: str = "mock",
    env_file: str | Path | None = None,
    processed_root: str | Path | None = None,
    qc_output: str | Path | None = None,
    sql_root: str | Path | None = None,
    memory_limit: str = "8GB",
    threads: int = 4,
) -> dict[str, Any]:
    """Execute modular MIMIC-IV & eICU-CRD SQL pipeline (`01`..`04`) and emit sanitized QC report."""
    mode_clean = mode.strip().lower()
    if mode_clean not in {"mock", "real"}:
        raise ValueError(f"Unsupported `--mode {mode}`. Choose 'mock' or 'real'.")

    resolved_env = Path(env_file) if env_file else (REPO_ROOT / (".env.mock" if mode_clean == "mock" else ".env"))
    if not resolved_env.exists():
        raise FileNotFoundError(f"Configuration file not found: {resolved_env}")

    cfg = {k: (v.strip() if isinstance(v, str) else "") for k, v in dotenv_values(resolved_env).items()}
    backend = (cfg.get("DATA_BACKEND") or "duckdb").split("#")[0].strip().lower()
    if backend != "duckdb":
        raise NotImplementedError(
            f"Direct extraction runner currently executes via DuckDB (`DATA_BACKEND={backend}`)."
        )

    mimic_raw = (cfg.get("MIMIC_DIR") or "").split("#")[0].strip()
    eicu_raw = (cfg.get("EICU_DIR") or "").split("#")[0].strip()
    mimic_dir = Path(mimic_raw) if Path(mimic_raw).is_absolute() else (REPO_ROOT / mimic_raw)
    eicu_dir = Path(eicu_raw) if Path(eicu_raw).is_absolute() else (REPO_ROOT / eicu_raw)

    proc_base = (Path(processed_root) if processed_root else (REPO_ROOT / "data" / "processed")) / mode_clean
    qc_path = Path(qc_output) if qc_output else (REPO_ROOT / "outputs" / "aggregates" / "qc_summary.json")
    sql_base = Path(sql_root) if sql_root else (REPO_ROOT / "sql")

    con = duckdb.connect(database=":memory:")
    try:
        con.execute(f"SET memory_limit = '{memory_limit}';")
        con.execute(f"SET threads = {int(threads)};")

        _register_all_duckdb_views(con, mimic_dir=mimic_dir, eicu_dir=eicu_dir)

        con.execute("CREATE SCHEMA IF NOT EXISTS crs1_mimic; SET schema = 'crs1_mimic';")
        for script_name in SQL_PIPELINE_SCRIPTS:
            sql_text = (sql_base / "mimic" / script_name).read_text(encoding="utf-8")
            con.execute(sql_text)
        _build_wide_table_and_export(con, "crs1_mimic", proc_base / "mimic")

        con.execute("CREATE SCHEMA IF NOT EXISTS crs1_eicu; SET schema = 'crs1_eicu';")
        for script_name in SQL_PIPELINE_SCRIPTS:
            sql_text = (sql_base / "eicu" / script_name).read_text(encoding="utf-8")
            con.execute(sql_text)
        _build_wide_table_and_export(con, "crs1_eicu", proc_base / "eicu")

        mimic_agg = _query_db_aggregates(con, "crs1_mimic")
        eicu_agg = _query_db_aggregates(con, "crs1_eicu")
    finally:
        con.close()

    dist_comp, unit_checks = _compute_cross_db_comparison_and_unit_checks(mimic_agg, eicu_agg)

    qc_report: dict[str, Any] = {
        "report_version": "2.0.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": mode_clean,
        "locked_methodological_rules": {
            "eicu_unqualified_hospitals_excluded": True,
            "primary_72h_trajectory_variables": [
                "scr_slope_12h",
                "map_mmhg",
                "urine_rate_ml_kg_h",
                "net_fluid_balance_ml",
            ],
            "cvp_and_bnp_role": "descriptive_table1_and_rpp_subcohort_only",
            "lactate_covariate_handling": "median_with_lactate_missing_flag",
            "tte_target_drug": "atorvastatin_48h_with_simvastatin_class_marker",
        },
        "privacy_guard": {
            "individual_rows_exported_to_json": False,
            "extrema_excluded": True,
            "small_cell_suppression_threshold": SMALL_CELL_THRESHOLD,
        },
        "consort_flow": {
            "mimic_iv": mimic_agg["consort_flow"],
            "eicu_crd": eicu_agg["consort_flow"],
        },
        "consort_trajectory_reconciliation": {
            "mimic_iv": mimic_agg["trajectory_reconciliation"],
            "eicu_crd": eicu_agg["trajectory_reconciliation"],
        },
        "subgroup_and_outcome_counts": {
            "mimic_iv": mimic_agg["subgroup_counts"],
            "eicu_crd": eicu_agg["subgroup_counts"],
        },
        "cvp_rpp_subcohort_summary": {
            "mimic_iv": mimic_agg["cvp_subcohort_summary"],
            "eicu_crd": eicu_agg["cvp_subcohort_summary"],
        },
        "tte_statin_48h_summary": {
            "mimic_iv": mimic_agg["tte_statin_summary"],
            "eicu_crd": eicu_agg["tte_statin_summary"],
        },
        "window_12h_fluid_io_decomposition": (
            mimic_agg["window_12h_fluid_io_decomposition"] + eicu_agg["window_12h_fluid_io_decomposition"]
        ),
        "missingness_rates_pct": {
            "mimic_iv": mimic_agg["missingness_rates_pct"],
            "eicu_crd": eicu_agg["missingness_rates_pct"],
        },
        "cross_database_distribution_comparison": dist_comp,
        "unit_plausibility_checks": unit_checks,
    }
    _assert_sanitized_qc_payload(qc_report)

    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.write_text(json.dumps(qc_report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    import csv as _csv
    io_csv_path = qc_path.parent / "window_12h_fluid_io_decomposition.csv"
    io_rows_all = qc_report["window_12h_fluid_io_decomposition"]
    if io_rows_all:
        with io_csv_path.open("w", newline="", encoding="utf-8") as fh:
            writer = _csv.DictWriter(fh, fieldnames=list(io_rows_all[0].keys()))
            writer.writeheader()
            writer.writerows(io_rows_all)

    all_units_ok = all(v["status"] == "PASS" for v in unit_checks.values())
    print(
        f"[CRS1-Extraction] Completed `--mode {mode_clean}`: "
        f"MIMIC-IV eligible_N={_mask_count(mimic_agg['raw_eligible_n'])} "
        f"(atorva48h_N={mimic_agg['tte_statin_summary']['atorvastatin_48h_exposed_n']}); "
        f"eICU-CRD eligible_N={_mask_count(eicu_agg['raw_eligible_n'])} "
        f"(atorva48h_N={eicu_agg['tte_statin_summary']['atorvastatin_48h_exposed_n']}); "
        f"unit_checks={'ALL_PASS' if all_units_ok else 'CHECK_WARN'}."
    )
    return qc_report


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run CRS-1 dual-database SQL extraction (`01`..`04`) and generate sanitized QC report."
    )
    parser.add_argument(
        "--mode",
        choices=("mock", "real"),
        default="mock",
        help="Execution target: 'mock' (`data/mock/`) or 'real' (`.env` local databases).",
    )
    parser.add_argument("--env-file", default=None, help="Optional override path to .env file.")
    parser.add_argument(
        "--processed-root",
        default=None,
        help="Root directory for git-ignored Parquet outputs (default: data/processed).",
    )
    parser.add_argument(
        "--qc-output",
        default=None,
        help="Output path for sanitized aggregate QC JSON (default: outputs/aggregates/qc_summary.json).",
    )
    parser.add_argument("--memory-limit", default="8GB", help="DuckDB memory limit (e.g. 8GB).")
    parser.add_argument("--threads", type=int, default=4, help="DuckDB worker thread count.")
    args = parser.parse_args()

    run_extraction_pipeline(
        mode=args.mode,
        env_file=args.env_file,
        processed_root=args.processed_root,
        qc_output=args.qc_output,
        memory_limit=args.memory_limit,
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
