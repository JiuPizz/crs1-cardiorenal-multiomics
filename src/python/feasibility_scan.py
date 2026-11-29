"""Lightweight <5-minute CRS-1 Dual-Database Read-Only Feasibility Scanner.

Script: `src/python/feasibility_scan.py`

Strict PhysioNet DUA & Privacy Guarantees:
1. Read-only aggregate scanning (`DATA_BACKEND=duckdb` or `postgres`), zero mutations.
2. Never reads, prints, or exports any individual patient row, raw patient/stay/hospital ID,
   clinical free-text, or specific date/timestamp.
3. Strict Small-Cell Suppression: EVERY cell with count `< 10` (`0 <= n < 10`) has both
   its count and paired percentage masked as `"suppressed"` to prevent back-calculation.
4. Evaluates 5 core feasibility dimensions across MIMIC-IV and eICU-CRD:
   (1) Table asset inventory (including `mimiciv_derived` & eICU core 7 tables);
   (2) Inclusion/exclusion funnel (`All ICU -> Adult First ICU >=24h -> AHF/CShock -> Non-ESRD`)
       + preserved baseline CKD proportion;
   (3) 72h patient-level completeness (`>=2` SCr, Urine Output, MAP, CVP, BNP/NT-proBNP,
       Lactate, IV Loop Diuretics) + eICU hospital-level SCr+UO qualification count;
   (4) Crude outcome event rates (7d SCr AKI >= +0.3 mg/dL or >= 1.5x first ICU SCr,
       RRT/CRRT trigger, in-hospital mortality);
   (5) 48h Top-25 standardized generic drug exposures across 5 target therapeutic classes
       (cardiovascular, vasoactive, anti-inflammatory, immunomodulatory, antidiabetic)
       & cross-database overlap list with exposure >= 300 in both cohorts.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys
import time
from typing import Any

import duckdb
import pandas as pd
from dotenv import dotenv_values

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.python.run_extraction import CSV_COLUMN_TYPE_OVERRIDES

SUPPRESSION_THRESHOLD = 10
SUPPRESSED_TOKEN = "suppressed"

MIMIC_CORE_ASSETS: dict[str, tuple[str, ...]] = {
    "hosp": (
        "patients",
        "admissions",
        "diagnoses_icd",
        "d_icd_diagnoses",
        "labevents",
        "d_labitems",
        "prescriptions",
        "procedures_icd",
    ),
    "icu": (
        "icustays",
        "chartevents",
        "outputevents",
        "inputevents",
        "procedureevents",
        "d_items",
    ),
}

MIMIC_DERIVED_CANDIDATES: tuple[str, ...] = (
    "kdigo_stages",
    "kdigo_creatinine",
    "kdigo_uo",
    "sofa",
    "first_day_sofa",
    "vasoactive_agent",
)

EICU_CORE_7_TABLES: tuple[str, ...] = (
    "patient",
    "diagnosis",
    "lab",
    "intakeOutput",
    "infusionDrug",
    "medication",
    "apachePatientResult",
)

EICU_AUX_TABLES: tuple[str, ...] = (
    "admissionDx",
    "pastHistory",
    "vitalPeriodic",
    "vitalAperiodic",
    "treatment",
)

# Curated Pharmaco-Ontology (~70 standardized INN generics across the 5 target classes)
# Only standardized `canonical_generic` names are ever exported (zero raw free-text leakage).
DRUG_ONTOLOGY: tuple[tuple[str, str, str], ...] = (
    # 1. Vasoactive & Inotropes
    ("norepinephrine", "vasoactive", r"norepinephrine|levophed|noradrenaline"),
    ("epinephrine", "vasoactive", r"(^|[^a-z])epinephrine|adrenaline"),
    ("dopamine", "vasoactive", r"dopamine"),
    ("dobutamine", "vasoactive", r"dobutamine"),
    ("phenylephrine", "vasoactive", r"phenylephrine|neosynephrine"),
    ("vasopressin", "vasoactive", r"vasopressin|pitressin"),
    ("milrinone", "vasoactive", r"milrinone|primacor"),
    ("midodrine", "vasoactive", r"midodrine"),
    ("isoproterenol", "vasoactive", r"isoproterenol|isuprel"),
    # 2. Cardiovascular (Diuretics, GDMT, Vasodilators, Antiplatelets, Statins, Anticoagulants, Antiarrhythmics)
    ("furosemide", "cardiovascular", r"furosemide|lasix"),
    ("torsemide", "cardiovascular", r"torsemide|demadex"),
    ("bumetanide", "cardiovascular", r"bumetanide|bumex"),
    ("metolazone", "cardiovascular", r"metolazone|zaroxolyn"),
    ("chlorothiazide", "cardiovascular", r"chlorothiazide|diuril"),
    ("hydrochlorothiazide", "cardiovascular", r"hydrochlorothiazide|hctz"),
    ("chlorthalidone", "cardiovascular", r"chlorthalidone"),
    ("acetazolamide", "cardiovascular", r"acetazolamide|diamox"),
    ("spironolactone", "cardiovascular", r"spironolactone|aldactone"),
    ("eplerenone", "cardiovascular", r"eplerenone|inspra"),
    ("metoprolol", "cardiovascular", r"metoprolol|lopressor|toprol"),
    ("carvedilol", "cardiovascular", r"carvedilol|coreg"),
    ("bisoprolol", "cardiovascular", r"bisoprolol"),
    ("labetalol", "cardiovascular", r"labetalol"),
    ("esmolol", "cardiovascular", r"esmolol|brevibloc"),
    ("lisinopril", "cardiovascular", r"lisinopril|prinivil|zestril"),
    ("enalapril", "cardiovascular", r"enalapril|vasotec"),
    ("ramipril", "cardiovascular", r"ramipril|altace"),
    ("captopril", "cardiovascular", r"captopril|capoten"),
    ("losartan", "cardiovascular", r"losartan|cozaar"),
    ("valsartan", "cardiovascular", r"(^|[^a-z])valsartan|diovan"),
    ("sacubitril_valsartan", "cardiovascular", r"sacubitril|entresto"),
    ("hydralazine", "cardiovascular", r"hydralazine|apresoline"),
    ("isosorbide_dinitrate", "cardiovascular", r"isosorbide dinitrate|isordil"),
    ("isosorbide_mononitrate", "cardiovascular", r"isosorbide mononitrate|imdur"),
    ("nitroglycerin", "cardiovascular", r"nitroglycerin|ntg"),
    ("nitroprusside", "cardiovascular", r"nitroprusside|nipride"),
    ("amlodipine", "cardiovascular", r"amlodipine|norvasc"),
    ("nicardipine", "cardiovascular", r"nicardipine|cardene"),
    ("clevidipine", "cardiovascular", r"clevidipine|cleviprex"),
    ("diltiazem", "cardiovascular", r"diltiazem|cardizem"),
    ("verapamil", "cardiovascular", r"verapamil"),
    ("digoxin", "cardiovascular", r"digoxin|lanoxin"),
    ("amiodarone", "cardiovascular", r"amiodarone|cordarone|pacerone"),
    ("aspirin", "cardiovascular", r"aspirin|acetylsalicylic|\basa\b"),
    ("clopidogrel", "cardiovascular", r"clopidogrel|plavix"),
    ("ticagrelor", "cardiovascular", r"ticagrelor|brilinta"),
    ("prasugrel", "cardiovascular", r"prasugrel|effient"),
    ("atorvastatin", "cardiovascular", r"atorvastatin|lipitor"),
    ("rosuvastatin", "cardiovascular", r"rosuvastatin|crestor"),
    ("simvastatin", "cardiovascular", r"simvastatin|zocor"),
    ("pravastatin", "cardiovascular", r"pravastatin|pravachol"),
    ("heparin", "cardiovascular", r"(^|[^a-z])heparin"),
    ("enoxaparin", "cardiovascular", r"enoxaparin|lovenox"),
    ("warfarin", "cardiovascular", r"warfarin|coumadin"),
    ("apixaban", "cardiovascular", r"apixaban|Eliquis|eliquis"),
    ("rivaroxaban", "cardiovascular", r"rivaroxaban|xarelto"),
    # 3. Anti-inflammatory & Corticosteroids
    ("hydrocortisone", "anti_inflammatory", r"hydrocortisone|solu-cortef"),
    ("methylprednisolone", "anti_inflammatory", r"methylprednisolone|solu-medrol"),
    ("prednisone", "anti_inflammatory", r"(^|[^a-z])prednisone"),
    ("prednisolone", "anti_inflammatory", r"(^|[^a-z])prednisolone"),
    ("dexamethasone", "anti_inflammatory", r"dexamethasone|decadron"),
    ("colchicine", "anti_inflammatory", r"colchicine"),
    ("ketorolac", "anti_inflammatory", r"ketorolac|toradol"),
    ("ibuprofen", "anti_inflammatory", r"ibuprofen|motrin|advil"),
    ("celecoxib", "anti_inflammatory", r"celecoxib|celebrex"),
    # 4. Immunomodulatory
    ("tacrolimus", "immunomodulatory", r"tacrolimus|prograf"),
    ("cyclosporine", "immunomodulatory", r"cyclosporine|neoral|sandimmune"),
    ("mycophenolate", "immunomodulatory", r"mycophenolate|cellcept|myfortic"),
    ("azathioprine", "immunomodulatory", r"azathioprine|imuran"),
    ("sirolimus", "immunomodulatory", r"sirolimus|rapamune"),
    ("hydroxychloroquine", "immunomodulatory", r"hydroxychloroquine|plaquenil"),
    ("tocilizumab", "immunomodulatory", r"tocilizumab|actemra"),
    # 5. Antidiabetic
    ("insulin", "antidiabetic", r"insulin|humulin|novolin|lantus|humalog|novolog|glargine|lispro|aspart|detemir"),
    ("metformin", "antidiabetic", r"metformin|glucophage"),
    ("glipizide", "antidiabetic", r"glipizide|glucotrol"),
    ("glyburide", "antidiabetic", r"glyburide|diabeta"),
    ("glimepiride", "antidiabetic", r"glimepiride|amaryl"),
    ("sitagliptin", "antidiabetic", r"sitagliptin|januvia"),
    ("linagliptin", "antidiabetic", r"linagliptin|tradjenta"),
    ("empagliflozin", "antidiabetic", r"empagliflozin|jardiance"),
    ("dapagliflozin", "antidiabetic", r"dapagliflozin|farxiga"),
    ("canagliflozin", "antidiabetic", r"canagliflozin|invokana"),
    ("liraglutide", "antidiabetic", r"liraglutide|victoza"),
    ("semaglutide", "antidiabetic", r"semaglutide|ozempic"),
)


def suppress_cell(n: int, threshold: int = SUPPRESSION_THRESHOLD) -> int | str:
    """Suppress any count `< 10` (`0 <= n < 10`) to `'suppressed'` per PhysioNet DUA rule."""
    val = int(n)
    if val < threshold:
        return SUPPRESSED_TOKEN
    return val


def suppress_rate(n: int, denom: int, threshold: int = SUPPRESSION_THRESHOLD) -> dict[str, int | float | str]:
    """Return synchronized `n` and `pct`; both become `'suppressed'` if `n < 10` or `denom < 10`."""
    n_int = int(n)
    d_int = int(denom)
    if n_int < threshold or d_int < threshold:
        return {"n": SUPPRESSED_TOKEN, "pct": SUPPRESSED_TOKEN}
    return {"n": n_int, "pct": round(100.0 * n_int / d_int, 2)}


def _find_table_file_optional(folder: Path, table_name: str) -> tuple[Path | None, str | None]:
    """Non-throwing check for `.parquet`, `.csv.gz`, or `.csv` under `folder`."""
    if not folder.is_dir():
        return None, None
    for suffix, fmt in ((".parquet", "parquet"), (".csv.gz", "csv.gz"), (".csv", "csv")):
        cand = folder / f"{table_name}{suffix}"
        if cand.is_file():
            return cand, fmt
    target_low = table_name.lower()
    for entry in folder.iterdir():
        if not entry.is_file():
            continue
        low = entry.name.lower()
        for suffix, fmt in ((".parquet", "parquet"), (".csv.gz", "csv.gz"), (".csv", "csv")):
            if low == f"{target_low}{suffix}":
                return entry, fmt
    return None, None


def _mount_csv_or_parquet_view(
    con: duckdb.DuckDBPyConnection,
    schema_name: str,
    table_name: str,
    file_path: Path,
    file_format: str,
) -> None:
    """Mount read-only DuckDB view with type-safe overrides."""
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
        applicable = {c: t for c, t in overrides.items() if c in present_cols}
        if applicable:
            pairs = ", ".join(f"'{c}': '{t}'" for c, t in applicable.items())
            types_clause = f", types={{{pairs}}}"

    con.execute(
        f"CREATE OR REPLACE VIEW {schema_name}.{table_name} AS "
        f"SELECT * FROM read_csv_auto('{escaped}', header=true, sample_size=2048, ignore_errors=true{types_clause});"
    )


def _setup_backend_and_inventory(
    con: duckdb.DuckDBPyConnection, cfg: dict[str, str]
) -> dict[str, Any]:
    """Mount read-only views for DuckDB or PostgreSQL and return Metric 1 Table Asset Inventory."""
    backend = (cfg.get("DATA_BACKEND") or "duckdb").split("#")[0].strip().lower()

    if backend == "duckdb":
        mimic_raw = (cfg.get("MIMIC_DIR") or "").split("#")[0].strip()
        eicu_raw = (cfg.get("EICU_DIR") or "").split("#")[0].strip()
        if not mimic_raw or not eicu_raw:
            raise ValueError("`MIMIC_DIR` and `EICU_DIR` must be set in `.env` when `DATA_BACKEND=duckdb`.")
        mimic_dir = Path(mimic_raw) if Path(mimic_raw).is_absolute() else (REPO_ROOT / mimic_raw)
        eicu_dir = Path(eicu_raw) if Path(eicu_raw).is_absolute() else (REPO_ROOT / eicu_raw)

        mimic_core_status: dict[str, dict[str, Any]] = {"hosp": {}, "icu": {}}
        for mod, tables in MIMIC_CORE_ASSETS.items():
            for tbl in tables:
                fpath, fmt = _find_table_file_optional(mimic_dir / mod, tbl)
                mimic_core_status[mod][tbl] = {"present": fpath is not None, "format": fmt}
                if fpath and fmt:
                    _mount_csv_or_parquet_view(con, f"mimic_{mod}", tbl, fpath, fmt)

        # Check optional `mimiciv_derived` / `derived` directory
        derived_status: dict[str, bool] = {}
        derived_dirs = [mimic_dir / "derived", mimic_dir / "mimiciv_derived", mimic_dir.parent / "mimiciv_derived"]
        for cand_tbl in MIMIC_DERIVED_CANDIDATES:
            found = any(_find_table_file_optional(d, cand_tbl)[0] is not None for d in derived_dirs)
            derived_status[cand_tbl] = found

        eicu_core_status: dict[str, Any] = {}
        for tbl in EICU_CORE_7_TABLES:
            fpath, fmt = _find_table_file_optional(eicu_dir, tbl)
            eicu_core_status[tbl] = {"present": fpath is not None, "format": fmt}
            if fpath and fmt:
                _mount_csv_or_parquet_view(con, "eicu", tbl, fpath, fmt)

        eicu_aux_status: dict[str, Any] = {}
        for tbl in EICU_AUX_TABLES:
            fpath, fmt = _find_table_file_optional(eicu_dir, tbl)
            eicu_aux_status[tbl] = {"present": fpath is not None, "format": fmt}
            if fpath and fmt:
                _mount_csv_or_parquet_view(con, "eicu", tbl, fpath, fmt)

    elif backend == "postgres":
        mimic_uri = (cfg.get("MIMIC_PG_URI") or "").split("#")[0].strip()
        eicu_uri = (cfg.get("EICU_PG_URI") or "").split("#")[0].strip()
        if not mimic_uri or not eicu_uri:
            raise ValueError("`MIMIC_PG_URI` and `EICU_PG_URI` must be set when `DATA_BACKEND=postgres`.")

        con.execute("LOAD postgres;")
        con.execute(f"ATTACH '{mimic_uri.replace(chr(39), chr(39)*2)}' AS pg_mimic (TYPE POSTGRES, READ_ONLY);")
        con.execute(f"ATTACH '{eicu_uri.replace(chr(39), chr(39)*2)}' AS pg_eicu (TYPE POSTGRES, READ_ONLY);")

        m_tables = {
            (str(r[0]), str(r[1]))
            for r in con.execute(
                "SELECT table_schema, table_name FROM pg_mimic.information_schema.tables"
            ).fetchall()
        }
        e_tables = {
            (str(r[0]), str(r[1]))
            for r in con.execute(
                "SELECT table_schema, table_name FROM pg_eicu.information_schema.tables"
            ).fetchall()
        }

        mimic_core_status = {"hosp": {}, "icu": {}}
        for mod, tables in MIMIC_CORE_ASSETS.items():
            con.execute(f"CREATE SCHEMA IF NOT EXISTS mimic_{mod};")
            for tbl in tables:
                pg_schema = f"mimiciv_{mod}" if (f"mimiciv_{mod}", tbl) in m_tables else mod
                ok = (pg_schema, tbl) in m_tables
                mimic_core_status[mod][tbl] = {"present": ok, "format": "postgres"}
                if ok:
                    con.execute(f"CREATE OR REPLACE VIEW mimic_{mod}.{tbl} AS SELECT * FROM pg_mimic.{pg_schema}.{tbl};")

        derived_status = {
            cand: (("mimiciv_derived", cand) in m_tables or ("derived", cand) in m_tables)
            for cand in MIMIC_DERIVED_CANDIDATES
        }

        con.execute("CREATE SCHEMA IF NOT EXISTS eicu;")
        eicu_core_status = {}
        for tbl in EICU_CORE_7_TABLES:
            pg_schema = "eicu_crd" if ("eicu_crd", tbl.lower()) in {(s, t.lower()) for s, t in e_tables} else "public"
            ok = any(t.lower() == tbl.lower() for _, t in e_tables)
            eicu_core_status[tbl] = {"present": ok, "format": "postgres"}
            if ok:
                con.execute(f"CREATE OR REPLACE VIEW eicu.{tbl} AS SELECT * FROM pg_eicu.{pg_schema}.{tbl};")

        eicu_aux_status = {}
        for tbl in EICU_AUX_TABLES:
            pg_schema = "eicu_crd" if ("eicu_crd", tbl.lower()) in {(s, t.lower()) for s, t in e_tables} else "public"
            ok = any(t.lower() == tbl.lower() for _, t in e_tables)
            eicu_aux_status[tbl] = {"present": ok, "format": "postgres"}
            if ok:
                con.execute(f"CREATE OR REPLACE VIEW eicu.{tbl} AS SELECT * FROM pg_eicu.{pg_schema}.{tbl};")
    else:
        raise ValueError(f"Unsupported DATA_BACKEND='{backend}'. Expected 'duckdb' or 'postgres'.")

    mimic_all_core_ok = all(
        info["present"] for mod_dict in mimic_core_status.values() for info in mod_dict.values()
    )
    eicu_core_7_ok = all(info["present"] for info in eicu_core_status.values())
    derived_any = any(derived_status.values())

    return {
        "backend": backend,
        "mimic_iv": {
            "all_core_raw_tables_present": mimic_all_core_ok,
            "core_tables": mimic_core_status,
            "mimiciv_derived": {
                "any_derived_present": derived_any,
                "tables_checked": derived_status,
                "resolution_note": (
                    "Precomputed mimiciv_derived tables detected."
                    if derived_any
                    else "mimiciv_derived not present locally; KDIGO & non-renal SOFA computed directly from raw hosp/icu tables."
                ),
            },
        },
        "eicu_crd": {
            "all_core_7_tables_present": eicu_core_7_ok,
            "core_7_tables": eicu_core_status,
            "auxiliary_tables": eicu_aux_status,
        },
    }


def _scan_mimic_feasibility(con: duckdb.DuckDBPyConnection) -> dict[str, Any]:
    """Run single-pass read-only feasibility aggregations on MIMIC-IV."""
    # Metric 2: Funnel (`All ICU -> Adult First ICU >=24h -> AHF/CShock -> Exclude ESRD/Dialysis`)
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _m_dx AS
        SELECT
            subject_id,
            hadm_id,
            MAX(
                CASE
                    WHEN icd_version = 10 AND (
                        UPPER(TRIM(icd_code)) LIKE 'I50%'
                        OR UPPER(TRIM(icd_code)) IN ('I110', 'I130', 'I132', 'R570')
                    ) THEN 1
                    WHEN icd_version = 9 AND (
                        TRIM(icd_code) LIKE '428%'
                        OR TRIM(icd_code) = '78551'
                    ) THEN 1
                    ELSE 0
                END
            ) AS has_ahf_cshock,
            MAX(
                CASE
                    WHEN icd_version = 10 AND (
                        UPPER(TRIM(icd_code)) IN ('N186', 'Z992', 'Z940')
                        OR UPPER(TRIM(icd_code)) LIKE 'Z49%'
                        OR UPPER(TRIM(icd_code)) LIKE 'T861%'
                    ) THEN 1
                    WHEN icd_version = 9 AND (
                        TRIM(icd_code) IN ('5856', 'V4511', 'V4512', 'V420', '99681')
                        OR TRIM(icd_code) LIKE 'V56%'
                    ) THEN 1
                    ELSE 0
                END
            ) AS has_esrd_tx,
            MAX(
                CASE
                    WHEN (icd_version = 10 AND (UPPER(TRIM(icd_code)) LIKE 'N183%' OR UPPER(TRIM(icd_code)) IN ('N184', 'N189')))
                      OR (icd_version = 9 AND TRIM(icd_code) IN ('5853', '5854', '5859'))
                    THEN 1 ELSE 0
                END
            ) AS has_baseline_ckd
        FROM mimic_hosp.diagnoses_icd
        GROUP BY subject_id, hadm_id;

        CREATE OR REPLACE TEMP TABLE _m_pre_rrt AS
        SELECT DISTINCT icu.stay_id, 1 AS pre_rrt
        FROM mimic_icu.icustays icu
        JOIN mimic_icu.procedureevents pe ON icu.stay_id = pe.stay_id
        WHERE pe.itemid IN (225802, 225803, 225805, 225809, 225441, 225436)
          AND CAST(pe.starttime AS TIMESTAMP) <= CAST(icu.intime AS TIMESTAMP);

        CREATE OR REPLACE TEMP TABLE _m_all_stays AS
        SELECT
            icu.stay_id,
            icu.subject_id,
            icu.hadm_id,
            CAST(icu.intime AS TIMESTAMP) AS intime,
            CAST(icu.outtime AS TIMESTAMP) AS outtime,
            CASE
                WHEN pat.anchor_age >= 89 THEN 91.0
                ELSE CAST(pat.anchor_age AS DOUBLE)
                     + GREATEST(0.0, CAST(EXTRACT(YEAR FROM CAST(adm.admittime AS TIMESTAMP)) - pat.anchor_year AS DOUBLE))
            END AS age_years,
            ROW_NUMBER() OVER (
                PARTITION BY icu.subject_id ORDER BY CAST(icu.intime AS TIMESTAMP) ASC, icu.stay_id ASC
            ) AS stay_rank,
            date_diff('minute', CAST(icu.intime AS TIMESTAMP), CAST(icu.outtime AS TIMESTAMP)) / 60.0 AS los_hr,
            COALESCE(dx.has_ahf_cshock, 0) AS has_ahf_cshock,
            CASE WHEN COALESCE(dx.has_esrd_tx, 0) = 1 OR COALESCE(pr.pre_rrt, 0) = 1 THEN 1 ELSE 0 END AS has_esrd,
            COALESCE(dx.has_baseline_ckd, 0) AS has_baseline_ckd,
            CASE WHEN COALESCE(CAST(adm.hospital_expire_flag AS INT), 0) = 1 OR adm.deathtime IS NOT NULL THEN 1 ELSE 0 END AS hosp_death
        FROM mimic_icu.icustays icu
        JOIN mimic_hosp.admissions adm ON icu.subject_id = adm.subject_id AND icu.hadm_id = adm.hadm_id
        JOIN mimic_hosp.patients pat ON icu.subject_id = pat.subject_id
        LEFT JOIN _m_dx dx ON icu.subject_id = dx.subject_id AND icu.hadm_id = dx.hadm_id
        LEFT JOIN _m_pre_rrt pr ON icu.stay_id = pr.stay_id;
        """
    )

    f_row = con.execute(
        """
        SELECT
            COUNT(*) AS n_total,
            COUNT(*) FILTER (WHERE age_years >= 18.0 AND stay_rank = 1 AND los_hr >= 24.0) AS n_adult_first_24h,
            COUNT(*) FILTER (WHERE age_years >= 18.0 AND stay_rank = 1 AND los_hr >= 24.0 AND has_ahf_cshock = 1) AS n_ahf,
            COUNT(*) FILTER (
                WHERE age_years >= 18.0 AND stay_rank = 1 AND los_hr >= 24.0 AND has_ahf_cshock = 1 AND has_esrd = 0
            ) AS n_final,
            COUNT(*) FILTER (
                WHERE age_years >= 18.0 AND stay_rank = 1 AND los_hr >= 24.0 AND has_ahf_cshock = 1 AND has_esrd = 0
                  AND has_baseline_ckd = 1
            ) AS n_ckd
        FROM _m_all_stays
        """
    ).fetchone()
    n_total, n_af24, n_ahf, n_final, n_ckd = (int(x) for x in f_row)

    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _m_cohort AS
        SELECT stay_id, subject_id, hadm_id, intime, outtime, hosp_death
        FROM _m_all_stays
        WHERE age_years >= 18.0 AND stay_rank = 1 AND los_hr >= 24.0 AND has_ahf_cshock = 1 AND has_esrd = 0;
        """
    )

    # Identify BNP/NT-proBNP & Lactate itemids dynamically from `d_labitems`
    bnp_ids = [
        int(r[0])
        for r in con.execute(
            """
            SELECT DISTINCT itemid FROM mimic_hosp.d_labitems
            WHERE itemid = 50963
               OR LOWER(COALESCE(label, '')) LIKE '%bnp%'
               OR LOWER(COALESCE(label, '')) LIKE '%natriuretic%'
            """
        ).fetchall()
    ] or [50963]
    lac_ids = [
        int(r[0])
        for r in con.execute(
            """
            SELECT DISTINCT itemid FROM mimic_hosp.d_labitems
            WHERE itemid = 50813 OR LOWER(TRIM(COALESCE(label, ''))) = 'lactate'
            """
        ).fetchall()
    ] or [50813]
    bnp_sql = ",".join(str(x) for x in bnp_ids)
    lac_sql = ",".join(str(x) for x in lac_ids)
    all_lab_sql = ",".join(str(x) for x in sorted(set([50912] + bnp_ids + lac_ids)))

    # Single-pass scan of `labevents` for Metric 3 (72h completeness) + Metric 4 (7d crude SCr AKI)
    lab_row = con.execute(
        f"""
        WITH le_sub AS (
            SELECT
                c.stay_id,
                le.itemid,
                date_diff('minute', c.intime, CAST(le.charttime AS TIMESTAMP)) / 60.0 AS hr,
                TRY_CAST(le.valuenum AS DOUBLE) AS val
            FROM mimic_hosp.labevents le
            JOIN _m_cohort c ON le.subject_id = c.subject_id
            WHERE le.itemid IN ({all_lab_sql})
              AND TRY_CAST(le.valuenum AS DOUBLE) > 0.0
              AND CAST(le.charttime AS TIMESTAMP) BETWEEN (c.intime - INTERVAL 6 HOUR) AND (c.intime + INTERVAL 7 DAY)
        ),
        per_stay AS (
            SELECT
                stay_id,
                COUNT(*) FILTER (WHERE itemid = 50912 AND hr >= 0.0 AND hr <= 72.0) AS scr_72h_n,
                COUNT(*) FILTER (WHERE itemid IN ({bnp_sql}) AND hr >= -6.0 AND hr <= 72.0) AS bnp_m6_72h_n,
                COUNT(*) FILTER (WHERE itemid IN ({bnp_sql}) AND hr >= 0.0 AND hr <= 72.0) AS bnp_72h_n,
                COUNT(*) FILTER (WHERE itemid IN ({lac_sql}) AND hr >= -6.0 AND hr <= 72.0) AS lac_m6_72h_n,
                COUNT(*) FILTER (WHERE itemid IN ({lac_sql}) AND hr >= 0.0 AND hr <= 72.0) AS lac_72h_n,
                ARG_MIN(val, hr) FILTER (WHERE itemid = 50912 AND hr >= -6.0 AND hr <= 24.0) AS first_scr,
                MAX(val) FILTER (WHERE itemid = 50912 AND hr > 0.0 AND hr <= 168.0) AS max_scr_7d
            FROM le_sub
            GROUP BY stay_id
        )
        SELECT
            COUNT(*) FILTER (WHERE scr_72h_n >= 2),
            COUNT(*) FILTER (WHERE bnp_m6_72h_n >= 1),
            COUNT(*) FILTER (WHERE bnp_72h_n >= 2),
            COUNT(*) FILTER (WHERE lac_m6_72h_n >= 1),
            COUNT(*) FILTER (WHERE lac_72h_n >= 2),
            COUNT(*) FILTER (
                WHERE first_scr IS NOT NULL AND max_scr_7d IS NOT NULL
                  AND ((max_scr_7d - first_scr) >= 0.3 OR (max_scr_7d / first_scr) >= 1.5)
            )
        FROM per_stay
        """
    ).fetchone()

    # Single-pass scan of `chartevents` for MAP & CVP 72h completeness
    ce_row = con.execute(
        """
        WITH ce_sub AS (
            SELECT
                c.stay_id,
                COUNT(*) FILTER (WHERE ce.itemid IN (220052, 220181, 225312)) AS map_n,
                COUNT(*) FILTER (WHERE ce.itemid = 220074) AS cvp_n
            FROM mimic_icu.chartevents ce
            JOIN _m_cohort c ON ce.stay_id = c.stay_id
            WHERE ce.itemid IN (220052, 220181, 225312, 220074)
              AND TRY_CAST(ce.valuenum AS DOUBLE) IS NOT NULL
              AND CAST(ce.charttime AS TIMESTAMP) BETWEEN c.intime AND (c.intime + INTERVAL 72 HOUR)
            GROUP BY c.stay_id
        )
        SELECT
            COUNT(*) FILTER (WHERE map_n >= 2),
            COUNT(*) FILTER (WHERE cvp_n >= 1),
            COUNT(*) FILTER (WHERE cvp_n >= 2)
        FROM ce_sub
        """
    ).fetchone()

    # Single-pass scan of `outputevents` for Urine Output 72h completeness
    uo_row = con.execute(
        """
        WITH uo_sub AS (
            SELECT c.stay_id, COUNT(*) AS uo_n
            FROM mimic_icu.outputevents oe
            JOIN _m_cohort c ON oe.stay_id = c.stay_id
            WHERE oe.itemid IN (
                226559, 226560, 226561, 226584, 226563, 226564,
                226565, 226567, 226557, 226558, 227489
            )
              AND TRY_CAST(oe.value AS DOUBLE) >= 0.0
              AND CAST(oe.charttime AS TIMESTAMP) BETWEEN c.intime AND (c.intime + INTERVAL 72 HOUR)
            GROUP BY c.stay_id
        )
        SELECT COUNT(*) FILTER (WHERE uo_n >= 1), COUNT(*) FILTER (WHERE uo_n >= 2)
        FROM uo_sub
        """
    ).fetchone()

    # IV Loop Diuretic 72h completeness + CRRT/RRT outcome + Mortality
    iv_loop_n = int(
        con.execute(
            """
            SELECT COUNT(DISTINCT stay_id) FROM (
                SELECT c.stay_id
                FROM mimic_icu.inputevents ie
                JOIN _m_cohort c ON ie.stay_id = c.stay_id
                WHERE ie.itemid IN (221794, 228340, 221342, 229639)
                  AND CAST(ie.starttime AS TIMESTAMP) < (c.intime + INTERVAL 72 HOUR)
                  AND COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP) + INTERVAL 1 MINUTE) > c.intime
                UNION
                SELECT c.stay_id
                FROM mimic_hosp.prescriptions rx
                JOIN _m_cohort c ON rx.subject_id = c.subject_id AND rx.hadm_id = c.hadm_id
                WHERE LOWER(COALESCE(rx.route, '')) LIKE '%iv%'
                  AND (
                      LOWER(COALESCE(rx.drug, '')) LIKE '%furosemide%'
                      OR LOWER(COALESCE(rx.drug, '')) LIKE '%lasix%'
                      OR LOWER(COALESCE(rx.drug, '')) LIKE '%torsemide%'
                      OR LOWER(COALESCE(rx.drug, '')) LIKE '%bumetanide%'
                  )
                  AND CAST(rx.starttime AS TIMESTAMP) < (c.intime + INTERVAL 72 HOUR)
                  AND COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 1 HOUR) > c.intime
            )
            """
        ).fetchone()[0]
    )

    crrt_n = int(
        con.execute(
            """
            SELECT COUNT(DISTINCT c.stay_id)
            FROM _m_cohort c
            JOIN mimic_icu.procedureevents pe ON c.stay_id = pe.stay_id
            WHERE pe.itemid IN (225802, 225803, 225805, 225809, 225441, 225436)
              AND CAST(pe.starttime AS TIMESTAMP) > c.intime
            """
        ).fetchone()[0]
    )
    death_n = int(con.execute("SELECT SUM(hosp_death) FROM _m_cohort").fetchone()[0] or 0)

    # Metric 5: 48h Standardized Generic Drug Exposures (deduplicate strings BEFORE regex matching!)
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _m_drugs_48h AS
        SELECT DISTINCT c.stay_id, LOWER(TRIM(rx.drug)) AS raw_drug
        FROM mimic_hosp.prescriptions rx
        JOIN _m_cohort c ON rx.subject_id = c.subject_id AND rx.hadm_id = c.hadm_id
        WHERE rx.drug IS NOT NULL
          AND CAST(rx.starttime AS TIMESTAMP) < (c.intime + INTERVAL 48 HOUR)
          AND COALESCE(CAST(rx.stoptime AS TIMESTAMP), CAST(rx.starttime AS TIMESTAMP) + INTERVAL 1 HOUR) > c.intime
        UNION
        SELECT DISTINCT c.stay_id, LOWER(TRIM(di.label)) AS raw_drug
        FROM mimic_icu.inputevents ie
        JOIN _m_cohort c ON ie.stay_id = c.stay_id
        JOIN mimic_icu.d_items di ON ie.itemid = di.itemid
        WHERE di.label IS NOT NULL
          AND CAST(ie.starttime AS TIMESTAMP) < (c.intime + INTERVAL 48 HOUR)
          AND COALESCE(CAST(ie.endtime AS TIMESTAMP), CAST(ie.starttime AS TIMESTAMP) + INTERVAL 1 MINUTE) > c.intime;
        """
    )
    drug_counts_raw = _map_and_count_drugs_48h(con, "_m_drugs_48h")

    return {
        "final_n_raw": n_final,
        "cohort_funnel": [
            {"step": "1_all_icu_stays", "label": "Total ICU stays", "remaining_n": suppress_cell(n_total), "excluded_n": 0},
            {
                "step": "2_adult_first_icu_ge_24h",
                "label": "Adult (>=18y), first ICU stay, LOS >= 24h",
                "remaining_n": suppress_cell(n_af24),
                "excluded_n": suppress_cell(n_total - n_af24),
            },
            {
                "step": "3_acute_hf_or_cshock",
                "label": "Acute heart failure or cardiogenic shock (ICD-9 428.x/785.51, ICD-10 I50.x/R57.0)",
                "remaining_n": suppress_cell(n_ahf),
                "excluded_n": suppress_cell(n_af24 - n_ahf),
            },
            {
                "step": "4_exclude_esrd_dialysis",
                "label": "Exclude ESRD / prior maintenance dialysis / renal transplant (Final Cohort)",
                "remaining_n": suppress_cell(n_final),
                "excluded_n": suppress_cell(n_ahf - n_final),
            },
        ],
        "baseline_ckd_in_final": suppress_rate(n_ckd, n_final),
        "completeness_72h": {
            "scr_ge2_0_72h": suppress_rate(int(lab_row[0]), n_final),
            "urine_output_ge1_0_72h": suppress_rate(int(uo_row[0]), n_final),
            "urine_output_ge2_0_72h": suppress_rate(int(uo_row[1]), n_final),
            "map_ge2_0_72h": suppress_rate(int(ce_row[0]), n_final),
            "cvp_ge1_0_72h": suppress_rate(int(ce_row[1]), n_final),
            "cvp_ge2_0_72h": suppress_rate(int(ce_row[2]), n_final),
            "bnp_ntprobnp_ge1_m6_72h": suppress_rate(int(lab_row[1]), n_final),
            "bnp_ntprobnp_ge2_0_72h": suppress_rate(int(lab_row[2]), n_final),
            "lactate_ge1_m6_72h": suppress_rate(int(lab_row[3]), n_final),
            "lactate_ge2_0_72h": suppress_rate(int(lab_row[4]), n_final),
            "iv_loop_diuretic_ge1_0_72h": suppress_rate(iv_loop_n, n_final),
        },
        "crude_outcomes": {
            "approx_aki_7d_scr_rise": suppress_rate(int(lab_row[5]), n_final),
            "dialysis_crrt_trigger": suppress_rate(crrt_n, n_final),
            "in_hospital_mortality": suppress_rate(death_n, n_final),
        },
        "drug_counts_raw": drug_counts_raw,
    }


def _scan_eicu_feasibility(con: duckdb.DuckDBPyConnection) -> dict[str, Any]:
    """Run single-pass read-only feasibility aggregations on eICU-CRD (including hospital qualification)."""
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_dx AS
        SELECT
            patientunitstayid,
            MAX(
                CASE
                    WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%heart failure%'
                      OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%cardiogenic shock%'
                      OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%pulmonary edema%'
                      OR COALESCE(icd9code, '') LIKE '%428%'
                      OR COALESCE(icd9code, '') LIKE '%785.51%'
                      OR UPPER(COALESCE(icd9code, '')) LIKE '%I50%'
                      OR UPPER(COALESCE(icd9code, '')) LIKE '%R57.0%'
                    THEN 1 ELSE 0
                END
            ) AS dx_ahf,
            MAX(
                CASE
                    WHEN LOWER(COALESCE(diagnosisstring, '')) LIKE '%end stage renal%'
                      OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%esrd%'
                      OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%renal transplant%'
                      OR COALESCE(icd9code, '') LIKE '%585.6%'
                      OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.6%'
                      OR UPPER(COALESCE(icd9code, '')) LIKE '%Z99.2%'
                      OR UPPER(COALESCE(icd9code, '')) LIKE '%Z94.0%'
                    THEN 1 ELSE 0
                END
            ) AS dx_esrd,
            MAX(
                CASE
                    WHEN (
                        LOWER(COALESCE(diagnosisstring, '')) LIKE '%chronic kidney disease%'
                        OR LOWER(COALESCE(diagnosisstring, '')) LIKE '%chronic renal insufficiency%'
                        OR COALESCE(icd9code, '') LIKE '%585.3%'
                        OR COALESCE(icd9code, '') LIKE '%585.4%'
                        OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.3%'
                        OR UPPER(COALESCE(icd9code, '')) LIKE '%N18.4%'
                    )
                     AND LOWER(COALESCE(diagnosisstring, '')) NOT LIKE '%esrd%'
                     AND LOWER(COALESCE(diagnosisstring, '')) NOT LIKE '%end stage%'
                    THEN 1 ELSE 0
                END
            ) AS dx_ckd
        FROM eicu.diagnosis
        GROUP BY patientunitstayid;
        """
    )

    # Check optional auxiliary tables safely (`admissionDx`, `pastHistory`, `treatment`)
    present_eicu_views = {
        str(r[0]).lower()
        for r in con.execute(
            "SELECT table_name FROM information_schema.tables WHERE table_schema = 'eicu'"
        ).fetchall()
    }

    if "admissiondx" in present_eicu_views:
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE _e_admdx AS
            SELECT patientunitstayid,
                   MAX(CASE WHEN LOWER(COALESCE(admitdxpath, '')) LIKE '%heart failure%'
                              OR LOWER(COALESCE(admitdxname, '')) LIKE '%heart failure%'
                              OR LOWER(COALESCE(admitdxname, '')) LIKE '%cardiogenic shock%'
                            THEN 1 ELSE 0 END) AS adm_ahf
            FROM eicu.admissionDx GROUP BY patientunitstayid;
            """
        )
    else:
        con.execute("CREATE OR REPLACE TEMP TABLE _e_admdx (patientunitstayid BIGINT, adm_ahf INT);")

    if "pasthistory" in present_eicu_views:
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE _e_phx AS
            SELECT patientunitstayid,
                   MAX(CASE WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%hemodialysis%'
                              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%peritoneal dialysis%'
                              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%renal transplant%'
                            THEN 1 ELSE 0 END) AS phx_esrd,
                   MAX(CASE WHEN LOWER(COALESCE(pasthistorypath, '')) LIKE '%chronic kidney disease%stage 3%'
                              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%chronic kidney disease%stage 4%'
                              OR LOWER(COALESCE(pasthistorypath, '')) LIKE '%renal insufficiency%'
                            THEN 1 ELSE 0 END) AS phx_ckd
            FROM eicu.pastHistory GROUP BY patientunitstayid;
            """
        )
    else:
        con.execute("CREATE OR REPLACE TEMP TABLE _e_phx (patientunitstayid BIGINT, phx_esrd INT, phx_ckd INT);")

    if "treatment" in present_eicu_views:
        con.execute(
            """
            CREATE OR REPLACE TEMP TABLE _e_pre_rrt AS
            SELECT DISTINCT patientunitstayid, 1 AS pre_rrt
            FROM eicu.treatment
            WHERE (LOWER(COALESCE(treatmentstring, '')) LIKE '%dialysis%'
                OR LOWER(COALESCE(treatmentstring, '')) LIKE '%c v v h%'
                OR LOWER(COALESCE(treatmentstring, '')) LIKE '%ultrafiltration%')
              AND TRY_CAST(treatmentoffset AS BIGINT) <= 0;
            """
        )
    else:
        con.execute("CREATE OR REPLACE TEMP TABLE _e_pre_rrt (patientunitstayid BIGINT, pre_rrt INT);")

    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_all_stays AS
        SELECT
            p.patientunitstayid AS stay_id,
            p.hospitalid,
            CASE
                WHEN TRIM(CAST(p.age AS VARCHAR)) LIKE '>%89%' THEN 91.0
                ELSE TRY_CAST(TRIM(CAST(p.age AS VARCHAR)) AS DOUBLE)
            END AS age_years,
            COALESCE(TRY_CAST(p.unitvisitnumber AS INT), 1) AS visit_num,
            ROW_NUMBER() OVER (
                PARTITION BY COALESCE(NULLIF(TRIM(CAST(p.uniquepid AS VARCHAR)), ''), CAST(p.patientunitstayid AS VARCHAR))
                ORDER BY
                    COALESCE(TRY_CAST(p.hospitaldischargeyear AS INT), 2014) ASC,
                    COALESCE(TRY_CAST(p.unitvisitnumber AS INT), 1) ASC,
                    p.patientunitstayid ASC
            ) AS pid_rank,
            COALESCE(TRY_CAST(p.unitdischargeoffset AS DOUBLE), 0.0) / 60.0 AS los_hr,
            CASE
                WHEN LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%heart failure%'
                  OR LOWER(COALESCE(p.apacheadmissiondx, '')) LIKE '%cardiogenic shock%'
                  OR COALESCE(ad.adm_ahf, 0) = 1
                  OR COALESCE(dx.dx_ahf, 0) = 1
                THEN 1 ELSE 0
            END AS has_ahf_cshock,
            CASE
                WHEN COALESCE(dx.dx_esrd, 0) = 1 OR COALESCE(ph.phx_esrd, 0) = 1 OR COALESCE(pr.pre_rrt, 0) = 1
                THEN 1 ELSE 0
            END AS has_esrd,
            CASE WHEN COALESCE(dx.dx_ckd, 0) = 1 OR COALESCE(ph.phx_ckd, 0) = 1 THEN 1 ELSE 0 END AS has_baseline_ckd,
            CASE
                WHEN LOWER(TRIM(COALESCE(p.hospitaldischargestatus, ''))) = 'expired'
                  OR LOWER(TRIM(COALESCE(p.unitdischargestatus, ''))) = 'expired'
                THEN 1 ELSE 0
            END AS hosp_death
        FROM eicu.patient p
        LEFT JOIN _e_admdx ad ON p.patientunitstayid = ad.patientunitstayid
        LEFT JOIN _e_dx dx ON p.patientunitstayid = dx.patientunitstayid
        LEFT JOIN _e_phx ph ON p.patientunitstayid = ph.patientunitstayid
        LEFT JOIN _e_pre_rrt pr ON p.patientunitstayid = pr.patientunitstayid;
        """
    )

    f_row = con.execute(
        """
        SELECT
            COUNT(*) AS n_total,
            COUNT(*) FILTER (WHERE age_years >= 18.0 AND visit_num = 1 AND pid_rank = 1 AND los_hr >= 24.0) AS n_af24,
            COUNT(*) FILTER (
                WHERE age_years >= 18.0 AND visit_num = 1 AND pid_rank = 1 AND los_hr >= 24.0 AND has_ahf_cshock = 1
            ) AS n_ahf,
            COUNT(*) FILTER (
                WHERE age_years >= 18.0 AND visit_num = 1 AND pid_rank = 1 AND los_hr >= 24.0
                  AND has_ahf_cshock = 1 AND has_esrd = 0
            ) AS n_final,
            COUNT(*) FILTER (
                WHERE age_years >= 18.0 AND visit_num = 1 AND pid_rank = 1 AND los_hr >= 24.0
                  AND has_ahf_cshock = 1 AND has_esrd = 0 AND has_baseline_ckd = 1
            ) AS n_ckd
        FROM _e_all_stays
        """
    ).fetchone()
    n_total, n_af24, n_ahf, n_final, n_ckd = (int(x) for x in f_row)

    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_cohort AS
        SELECT stay_id, hospitalid, hosp_death
        FROM _e_all_stays
        WHERE age_years >= 18.0 AND visit_num = 1 AND pid_rank = 1 AND los_hr >= 24.0
          AND has_ahf_cshock = 1 AND has_esrd = 0;
        """
    )

    # Single-pass scan of `eicu.lab`
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_lab_per_stay AS
        SELECT
            c.stay_id,
            COUNT(*) FILTER (WHERE LOWER(TRIM(l.labname)) = 'creatinine' AND off_hr >= 0.0 AND off_hr <= 72.0) AS scr_72h_n,
            COUNT(*) FILTER (WHERE LOWER(TRIM(l.labname)) LIKE '%bnp%' AND off_hr >= -6.0 AND off_hr <= 72.0) AS bnp_m6_72h_n,
            COUNT(*) FILTER (WHERE LOWER(TRIM(l.labname)) LIKE '%bnp%' AND off_hr >= 0.0 AND off_hr <= 72.0) AS bnp_72h_n,
            COUNT(*) FILTER (WHERE LOWER(TRIM(l.labname)) = 'lactate' AND off_hr >= -6.0 AND off_hr <= 72.0) AS lac_m6_72h_n,
            COUNT(*) FILTER (WHERE LOWER(TRIM(l.labname)) = 'lactate' AND off_hr >= 0.0 AND off_hr <= 72.0) AS lac_72h_n,
            ARG_MIN(val, off_hr) FILTER (WHERE LOWER(TRIM(l.labname)) = 'creatinine' AND off_hr >= -6.0 AND off_hr <= 24.0) AS first_scr,
            MAX(val) FILTER (WHERE LOWER(TRIM(l.labname)) = 'creatinine' AND off_hr > 0.0 AND off_hr <= 168.0) AS max_scr_7d
        FROM (
            SELECT
                l.patientunitstayid,
                l.labname,
                TRY_CAST(l.labresultoffset AS DOUBLE) / 60.0 AS off_hr,
                TRY_CAST(l.labresult AS DOUBLE) AS val
            FROM eicu.lab l
            WHERE TRY_CAST(l.labresult AS DOUBLE) > 0.0
              AND TRY_CAST(l.labresultoffset AS DOUBLE) BETWEEN -360.0 AND 10080.0
              AND (
                  LOWER(TRIM(COALESCE(l.labname, ''))) IN ('creatinine', 'lactate')
                  OR LOWER(TRIM(COALESCE(l.labname, ''))) LIKE '%bnp%'
              )
        ) l
        JOIN _e_cohort c ON l.patientunitstayid = c.stay_id
        GROUP BY c.stay_id;
        """
    )
    lab_row = con.execute(
        """
        SELECT
            COUNT(*) FILTER (WHERE scr_72h_n >= 2),
            COUNT(*) FILTER (WHERE bnp_m6_72h_n >= 1),
            COUNT(*) FILTER (WHERE bnp_72h_n >= 2),
            COUNT(*) FILTER (WHERE lac_m6_72h_n >= 1),
            COUNT(*) FILTER (WHERE lac_72h_n >= 2),
            COUNT(*) FILTER (
                WHERE first_scr IS NOT NULL AND max_scr_7d IS NOT NULL
                  AND ((max_scr_7d - first_scr) >= 0.3 OR (max_scr_7d / first_scr) >= 1.5)
            )
        FROM _e_lab_per_stay
        """
    ).fetchone()

    # MAP & CVP 72h completeness (`vitalPeriodic` + `vitalAperiodic`)
    if "vitalperiodic" in present_eicu_views:
        vp_sql = """
            SELECT c.stay_id,
                   COUNT(*) FILTER (WHERE TRY_CAST(vp.systemicmean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS sys_map_n,
                   COUNT(*) FILTER (WHERE TRY_CAST(vp.cvp AS DOUBLE) BETWEEN -5.0 AND 40.0) AS cvp_n
            FROM eicu.vitalPeriodic vp
            JOIN _e_cohort c ON vp.patientunitstayid = c.stay_id
            WHERE TRY_CAST(vp.observationoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
            GROUP BY c.stay_id
        """
    else:
        vp_sql = "SELECT CAST(NULL AS BIGINT) AS stay_id, 0 AS sys_map_n, 0 AS cvp_n WHERE FALSE"

    if "vitalaperiodic" in present_eicu_views:
        vap_sql = """
            SELECT c.stay_id,
                   COUNT(*) FILTER (WHERE TRY_CAST(vap.noninvasivemean AS DOUBLE) BETWEEN 25.0 AND 180.0) AS nibp_map_n
            FROM eicu.vitalAperiodic vap
            JOIN _e_cohort c ON vap.patientunitstayid = c.stay_id
            WHERE TRY_CAST(vap.observationoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
            GROUP BY c.stay_id
        """
    else:
        vap_sql = "SELECT CAST(NULL AS BIGINT) AS stay_id, 0 AS nibp_map_n WHERE FALSE"

    vital_row = con.execute(
        f"""
        WITH vp AS ({vp_sql}),
             vap AS ({vap_sql}),
             joined AS (
                 SELECT c.stay_id,
                        COALESCE(vp.sys_map_n, 0) + COALESCE(vap.nibp_map_n, 0) AS map_n,
                        COALESCE(vp.cvp_n, 0) AS cvp_n
                 FROM _e_cohort c
                 LEFT JOIN vp ON c.stay_id = vp.stay_id
                 LEFT JOIN vap ON c.stay_id = vap.stay_id
             )
        SELECT
            COUNT(*) FILTER (WHERE map_n >= 2),
            COUNT(*) FILTER (WHERE cvp_n >= 1),
            COUNT(*) FILTER (WHERE cvp_n >= 2)
        FROM joined
        """
    ).fetchone()

    # Urine output 72h completeness (`intakeOutput`)
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_uo_per_stay AS
        SELECT
            c.stay_id,
            COUNT(*) AS uo_72h_n
        FROM eicu.intakeOutput io
        JOIN _e_cohort c ON io.patientunitstayid = c.stay_id
        WHERE (
            LOWER(COALESCE(io.cellpath, '')) LIKE '%output (ml)%urine%'
            OR LOWER(COALESCE(io.celllabel, '')) LIKE '%urine%'
            OR LOWER(COALESCE(io.celllabel, '')) LIKE '%foley%'
        )
          AND TRY_CAST(io.cellvaluenumeric AS DOUBLE) >= 0.0
          AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
        GROUP BY c.stay_id;
        """
    )
    uo_row = con.execute(
        "SELECT COUNT(*) FILTER (WHERE uo_72h_n >= 1), COUNT(*) FILTER (WHERE uo_72h_n >= 2) FROM _e_uo_per_stay"
    ).fetchone()

    # eICU Hospital-level qualification (`hospitalid` having both SCr and UO recorded; NO raw hospitalid exported!)
    hosp_qual_row = con.execute(
        """
        WITH stay_flags AS (
            SELECT
                c.stay_id,
                c.hospitalid,
                CASE WHEN COALESCE(l.scr_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_scr,
                CASE WHEN COALESCE(u.uo_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_uo,
                CASE WHEN COALESCE(l.scr_72h_n, 0) >= 2 AND COALESCE(u.uo_72h_n, 0) >= 1 THEN 1 ELSE 0 END AS has_strict_both
            FROM _e_cohort c
            LEFT JOIN _e_lab_per_stay l ON c.stay_id = l.stay_id
            LEFT JOIN _e_uo_per_stay u ON c.stay_id = u.stay_id
        ),
        per_hosp AS (
            SELECT
                hospitalid,
                COUNT(*) AS hosp_stays_n,
                SUM(has_scr) AS scr_stays_n,
                SUM(has_uo) AS uo_stays_n,
                AVG(CAST(has_strict_both AS DOUBLE)) AS strict_both_prop
            FROM stay_flags
            WHERE hospitalid IS NOT NULL
            GROUP BY hospitalid
        )
        SELECT
            COUNT(*) AS total_hospitals,
            COUNT(*) FILTER (WHERE scr_stays_n > 0 AND uo_stays_n > 0) AS qual_hospitals,
            COALESCE(SUM(hosp_stays_n) FILTER (WHERE scr_stays_n > 0 AND uo_stays_n > 0), 0) AS qual_covered_patients,
            COUNT(*) FILTER (WHERE strict_both_prop >= 0.50) AS strict_qual_hospitals,
            COALESCE(SUM(hosp_stays_n) FILTER (WHERE strict_both_prop >= 0.50), 0) AS strict_covered_patients
        FROM per_hosp
        """
    ).fetchone()

    # IV Loop Diuretics 72h + CRRT/Dialysis + Mortality
    iv_loop_n = int(
        con.execute(
            """
            SELECT COUNT(DISTINCT stay_id) FROM (
                SELECT c.stay_id
                FROM eicu.medication m
                JOIN _e_cohort c ON m.patientunitstayid = c.stay_id
                WHERE COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
                  AND LOWER(COALESCE(m.routeadmin, '')) LIKE '%iv%'
                  AND (
                      LOWER(COALESCE(m.drugname, '')) LIKE '%furosemide%'
                      OR LOWER(COALESCE(m.drugname, '')) LIKE '%lasix%'
                      OR LOWER(COALESCE(m.drugname, '')) LIKE '%torsemide%'
                      OR LOWER(COALESCE(m.drugname, '')) LIKE '%bumetanide%'
                  )
                  AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 4320.0
                  AND COALESCE(TRY_CAST(m.drugstopoffset AS DOUBLE), TRY_CAST(m.drugstartoffset AS DOUBLE) + 60.0) > 0.0
                UNION
                SELECT c.stay_id
                FROM eicu.infusionDrug inf
                JOIN _e_cohort c ON inf.patientunitstayid = c.stay_id
                WHERE (
                      LOWER(COALESCE(inf.drugname, '')) LIKE '%furosemide%'
                      OR LOWER(COALESCE(inf.drugname, '')) LIKE '%lasix%'
                      OR LOWER(COALESCE(inf.drugname, '')) LIKE '%torsemide%'
                      OR LOWER(COALESCE(inf.drugname, '')) LIKE '%bumetanide%'
                  )
                  AND TRY_CAST(inf.infusionoffset AS DOUBLE) BETWEEN 0.0 AND 4320.0
            )
            """
        ).fetchone()[0]
    )

    tx_crrt_sql = (
        """
        SELECT c.stay_id
        FROM eicu.treatment tx
        JOIN _e_cohort c ON tx.patientunitstayid = c.stay_id
        WHERE (
            LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%dialysis%'
            OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%c v v h%'
            OR LOWER(COALESCE(tx.treatmentstring, '')) LIKE '%ultrafiltration%'
        )
          AND TRY_CAST(tx.treatmentoffset AS DOUBLE) > 0.0
        UNION
        """
        if "treatment" in present_eicu_views
        else ""
    )
    crrt_n = int(
        con.execute(
            f"""
            SELECT COUNT(DISTINCT stay_id) FROM (
                {tx_crrt_sql}
                SELECT c.stay_id
                FROM eicu.intakeOutput io
                JOIN _e_cohort c ON io.patientunitstayid = c.stay_id
                WHERE ABS(COALESCE(TRY_CAST(io.dialysistotal AS DOUBLE), 0.0)) > 0.0
                  AND TRY_CAST(io.intakeoutputoffset AS DOUBLE) > 0.0
            )
            """
        ).fetchone()[0]
    )
    death_n = int(con.execute("SELECT SUM(hosp_death) FROM _e_cohort").fetchone()[0] or 0)

    # Metric 5: 48h Standardized Generic Drug Exposures
    con.execute(
        """
        CREATE OR REPLACE TEMP TABLE _e_drugs_48h AS
        SELECT DISTINCT c.stay_id, LOWER(TRIM(m.drugname)) AS raw_drug
        FROM eicu.medication m
        JOIN _e_cohort c ON m.patientunitstayid = c.stay_id
        WHERE m.drugname IS NOT NULL
          AND COALESCE(LOWER(TRIM(CAST(m.drugordercancelled AS VARCHAR))), 'false') NOT IN ('true', 'yes', '1')
          AND TRY_CAST(m.drugstartoffset AS DOUBLE) < 2880.0
          AND COALESCE(TRY_CAST(m.drugstopoffset AS DOUBLE), TRY_CAST(m.drugstartoffset AS DOUBLE) + 60.0) > 0.0
        UNION
        SELECT DISTINCT c.stay_id, LOWER(TRIM(inf.drugname)) AS raw_drug
        FROM eicu.infusionDrug inf
        JOIN _e_cohort c ON inf.patientunitstayid = c.stay_id
        WHERE inf.drugname IS NOT NULL
          AND TRY_CAST(inf.infusionoffset AS DOUBLE) BETWEEN 0.0 AND 2880.0;
        """
    )
    drug_counts_raw = _map_and_count_drugs_48h(con, "_e_drugs_48h")

    return {
        "final_n_raw": n_final,
        "cohort_funnel": [
            {"step": "1_all_icu_stays", "label": "Total ICU stays", "remaining_n": suppress_cell(n_total), "excluded_n": 0},
            {
                "step": "2_adult_first_icu_ge_24h",
                "label": "Adult (>=18y), first ICU stay, LOS >= 24h",
                "remaining_n": suppress_cell(n_af24),
                "excluded_n": suppress_cell(n_total - n_af24),
            },
            {
                "step": "3_acute_hf_or_cshock",
                "label": "Acute heart failure or cardiogenic shock (ICD-9/10 + diagnosisstring + admissionDx)",
                "remaining_n": suppress_cell(n_ahf),
                "excluded_n": suppress_cell(n_af24 - n_ahf),
            },
            {
                "step": "4_exclude_esrd_dialysis",
                "label": "Exclude ESRD / prior maintenance dialysis / renal transplant (Final Cohort)",
                "remaining_n": suppress_cell(n_final),
                "excluded_n": suppress_cell(n_ahf - n_final),
            },
        ],
        "baseline_ckd_in_final": suppress_rate(n_ckd, n_final),
        "completeness_72h": {
            "scr_ge2_0_72h": suppress_rate(int(lab_row[0]), n_final),
            "urine_output_ge1_0_72h": suppress_rate(int(uo_row[0]), n_final),
            "urine_output_ge2_0_72h": suppress_rate(int(uo_row[1]), n_final),
            "map_ge2_0_72h": suppress_rate(int(vital_row[0]), n_final),
            "cvp_ge1_0_72h": suppress_rate(int(vital_row[1]), n_final),
            "cvp_ge2_0_72h": suppress_rate(int(vital_row[2]), n_final),
            "bnp_ntprobnp_ge1_m6_72h": suppress_rate(int(lab_row[1]), n_final),
            "bnp_ntprobnp_ge2_0_72h": suppress_rate(int(lab_row[2]), n_final),
            "lactate_ge1_m6_72h": suppress_rate(int(lab_row[3]), n_final),
            "lactate_ge2_0_72h": suppress_rate(int(lab_row[4]), n_final),
            "iv_loop_diuretic_ge1_0_72h": suppress_rate(iv_loop_n, n_final),
        },
        "eicu_hospital_qualification": {
            "total_cohort_hospitals_n": suppress_cell(int(hosp_qual_row[0])),
            "qualified_hospitals_with_scr_and_uo_n": suppress_cell(int(hosp_qual_row[1])),
            "qualified_hospitals_covered_patients": suppress_rate(int(hosp_qual_row[2]), n_final),
            "strict_hospitals_ge50pct_dual_complete_n": suppress_cell(int(hosp_qual_row[3])),
            "strict_hospitals_covered_patients": suppress_rate(int(hosp_qual_row[4]), n_final),
        },
        "crude_outcomes": {
            "approx_aki_7d_scr_rise": suppress_rate(int(lab_row[5]), n_final),
            "dialysis_crrt_trigger": suppress_rate(crrt_n, n_final),
            "in_hospital_mortality": suppress_rate(death_n, n_final),
        },
        "drug_counts_raw": drug_counts_raw,
    }


def _map_and_count_drugs_48h(
    con: duckdb.DuckDBPyConnection, temp_table_name: str
) -> list[tuple[str, str, int]]:
    """Map deduplicated raw drug strings against curated INN generic regexes & count patients."""
    ont_df = pd.DataFrame(DRUG_ONTOLOGY, columns=["canonical_generic", "therapeutic_class", "regex_pattern"])
    con.register("_ont_df", ont_df)
    rows = con.execute(
        f"""
        WITH distinct_strings AS (
            SELECT DISTINCT raw_drug FROM {temp_table_name} WHERE raw_drug <> ''
        ),
        mapped_strings AS (
            SELECT ds.raw_drug, o.canonical_generic, o.therapeutic_class
            FROM distinct_strings ds
            JOIN _ont_df o ON regexp_matches(ds.raw_drug, o.regex_pattern)
        )
        SELECT
            ms.canonical_generic,
            ms.therapeutic_class,
            COUNT(DISTINCT d.stay_id) AS patient_n
        FROM {temp_table_name} d
        JOIN mapped_strings ms ON d.raw_drug = ms.raw_drug
        GROUP BY ms.canonical_generic, ms.therapeutic_class
        ORDER BY patient_n DESC, ms.canonical_generic ASC
        """
    ).fetchall()
    con.unregister("_ont_df")
    return [(str(r[0]), str(r[1]), int(r[2])) for r in rows]


def _build_drug_overlap_section(
    mimic_drugs: list[tuple[str, str, int]],
    mimic_n: int,
    eicu_drugs: list[tuple[str, str, int]],
    eicu_n: int,
    overlap_min_n: int = 300,
) -> dict[str, Any]:
    """Build sanitized Top-25 drug tables and cross-database `>= overlap_min_n` overlap list."""

    def _top25_sanitized(items: list[tuple[str, str, int]], denom: int) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        for rank, (gen, cls, cnt) in enumerate(items[:25], start=1):
            masked = suppress_rate(cnt, denom)
            out.append(
                {
                    "rank": rank,
                    "canonical_generic": gen,
                    "therapeutic_class": cls,
                    "exposed_patients_n": masked["n"],
                    "exposed_patients_pct": masked["pct"],
                }
            )
        return out

    m_map = {gen: (cls, cnt) for gen, cls, cnt in mimic_drugs}
    e_map = {gen: (cls, cnt) for gen, cls, cnt in eicu_drugs}

    effective_min = max(SUPPRESSION_THRESHOLD, int(overlap_min_n))
    overlap_list: list[dict[str, Any]] = []
    for gen in sorted(set(m_map).intersection(e_map)):
        cls, m_cnt = m_map[gen]
        _, e_cnt = e_map[gen]
        if m_cnt >= effective_min and e_cnt >= effective_min:
            m_rate = suppress_rate(m_cnt, mimic_n)
            e_rate = suppress_rate(e_cnt, eicu_n)
            overlap_list.append(
                {
                    "canonical_generic": gen,
                    "therapeutic_class": cls,
                    "mimic_exposed_n": m_rate["n"],
                    "mimic_exposed_pct": m_rate["pct"],
                    "eicu_exposed_n": e_rate["n"],
                    "eicu_exposed_pct": e_rate["pct"],
                }
            )
    overlap_list.sort(
        key=lambda x: (
            -(int(x["mimic_exposed_n"]) + int(x["eicu_exposed_n"]))
            if isinstance(x["mimic_exposed_n"], int) and isinstance(x["eicu_exposed_n"], int)
            else 0
        )
    )

    return {
        "overlap_min_exposure_threshold": effective_min,
        "mimic_iv_top25_48h": _top25_sanitized(mimic_drugs, mimic_n),
        "eicu_crd_top25_48h": _top25_sanitized(eicu_drugs, eicu_n),
        "dual_cohort_overlap_drugs_ge_threshold": overlap_list,
    }


def _fmt_npct_md(cell: dict[str, Any]) -> str:
    if cell["n"] == SUPPRESSED_TOKEN or cell["pct"] == SUPPRESSED_TOKEN:
        return SUPPRESSED_TOKEN
    return f"{cell['n']} ({cell['pct']:.2f}%)"


def _render_markdown_summary(report: dict[str, Any]) -> str:
    """Render readable GitHub-Flavored Markdown feasibility report (`feasibility_summary.md`)."""
    lines: list[str] = []
    lines.append("# CRS-1 本地双重症库可行性快扫报告")
    lines.append("")
    lines.append(
        f"- **执行模式 (`mode`)**: `{report['execution_mode']}` | "
        f"**数据后端 (`DATA_BACKEND`)**: `{report['backend']}` | "
        f"**扫描耗时**: `{report['elapsed_seconds']}s` | "
        f"**小样本脱敏阈值**: `< {report['suppression_threshold']} -> \"{SUPPRESSED_TOKEN}\"`"
    )
    lines.append("")

    # 1. Table Assets
    ta = report["1_table_asset_completeness"]
    m_der = ta["mimic_iv"]["mimiciv_derived"]
    lines.append("## 1. 表资产完整性核验")
    lines.append("")
    lines.append("| 数据库 / 模块 | 核验项 | 状态 | 备注 |")
    lines.append("| :--- | :--- | :--- | :--- |")
    lines.append(
        f"| **MIMIC-IV (`hosp` + `icu`)** | 核心原始表 (14 张) | "
        f"{'PASS' if ta['mimic_iv']['all_core_raw_tables_present'] else 'MISSING'} | 直连原始表 |"
    )
    lines.append(
        f"| **MIMIC-IV (`mimiciv_derived`)** | `kdigo_stages` / `sofa` 预计算表 | "
        f"{'PRESENT' if m_der['any_derived_present'] else 'ABSENT (Raw Fallback Ready)'} | {m_der['resolution_note']} |"
    )
    lines.append(
        f"| **eICU-CRD (Core 7)** | `patient`, `diagnosis`, `lab`, `intakeOutput`, `infusionDrug`, `medication`, `apachePatientResult` | "
        f"{'PASS' if ta['eicu_crd']['all_core_7_tables_present'] else 'MISSING'} | 核心 7 表齐全性 |"
    )
    lines.append("")

    # 2. Inclusion / Exclusion Funnel
    fn = report["2_cohort_selection_funnel"]
    lines.append("## 2. CRS-1 纳排漏斗与基线 CKD 占比")
    lines.append("")
    lines.append("| 纳排层级 | MIMIC-IV 剩余人数 (剔除) | eICU-CRD 剩余人数 (剔除) |")
    lines.append("| :--- | :--- | :--- |")
    for m_step, e_step in zip(fn["mimic_iv"]["funnel"], fn["eicu_crd"]["funnel"]):
        lines.append(
            f"| {m_step['label']} | {m_step['remaining_n']} (excl: {m_step['excluded_n']}) | "
            f"{e_step['remaining_n']} (excl: {e_step['excluded_n']}) |"
        )
    lines.append(
        f"| **最终队列中合并基线 CKD (非透析) 占比** | "
        f"**{_fmt_npct_md(fn['mimic_iv']['baseline_ckd_in_final'])}** | "
        f"**{_fmt_npct_md(fn['eicu_crd']['baseline_ckd_in_final'])}** |"
    )
    lines.append("")

    # 3. 72h Completeness + eICU Hospital Qualification
    cp = report["3_72h_completeness_and_eicu_hospitals"]
    lines.append("## 3. 入 ICU 72h 动态指标患者级完整率")
    lines.append("")
    comp_labels = (
        ("scr_ge2_0_72h", "血肌酐 >= 2 次 (`[0, 72h]`)"),
        ("urine_output_ge1_0_72h", "尿量记录 >= 1 次 (`[0, 72h]`)"),
        ("urine_output_ge2_0_72h", "尿量记录 >= 2 次 (`[0, 72h]`)"),
        ("map_ge2_0_72h", "平均动脉压 MAP >= 2 次 (`[0, 72h]`)"),
        ("cvp_ge1_0_72h", "中心静脉压 CVP >= 1 次 (`[0, 72h]`)"),
        ("cvp_ge2_0_72h", "中心静脉压 CVP >= 2 次 (`[0, 72h]`)"),
        ("bnp_ntprobnp_ge1_m6_72h", "BNP / NT-proBNP >= 1 次 (`[-6h, +72h]`)"),
        ("bnp_ntprobnp_ge2_0_72h", "BNP / NT-proBNP >= 2 次 (`[0, 72h]`)"),
        ("lactate_ge1_m6_72h", "血乳酸 >= 1 次 (`[-6h, +72h]`)"),
        ("lactate_ge2_0_72h", "血乳酸 >= 2 次 (`[0, 72h]`)"),
        ("iv_loop_diuretic_ge1_0_72h", "静脉襻利尿剂暴露 (`[0, 72h]`)"),
    )
    lines.append("| 指标项 | MIMIC-IV 覆盖人数 (%) | eICU-CRD 覆盖人数 (%) |")
    lines.append("| :--- | :--- | :--- |")
    for key, label in comp_labels:
        lines.append(
            f"| {label} | {_fmt_npct_md(cp['mimic_iv'][key])} | {_fmt_npct_md(cp['eicu_crd'][key])} |"
        )
    hq = cp["eicu_hospital_qualification"]
    lines.append("")
    lines.append(
        f"- **eICU 医院级覆盖核验（按 `hospitalid` 聚合，不输出医院 ID）**：共覆盖医院 `{hq['total_cohort_hospitals_n']}` 家；"
        f"同时具备血肌酐与尿量记录的合格医院 `{hq['qualified_hospitals_with_scr_and_uo_n']}` 家"
        f"（覆盖队列患者 `{_fmt_npct_md(hq['qualified_hospitals_covered_patients'])}`）；"
        f"院内 `>=50%` 患者个体同时满足 `>=2` 次肌酐 + 尿量记录的高完备度医院 `{hq['strict_hospitals_ge50pct_dual_complete_n']}` 家"
        f"（覆盖队列患者 `{_fmt_npct_md(hq['strict_hospitals_covered_patients'])}`）。"
    )
    lines.append("")

    # 4. Crude Outcomes
    oc = report["4_crude_outcome_rates"]
    lines.append("## 4. 粗略临床结局事件率")
    lines.append("")
    lines.append("| 结局事件 | MIMIC-IV 事件数 (%) | eICU-CRD 事件数 (%) |")
    lines.append("| :--- | :--- | :--- |")
    lines.append(
        f"| 入 ICU 7d 内血肌酐升高 >= 0.3 mg/dL 或 >= 1.5x 入科首值 | "
        f"{_fmt_npct_md(oc['mimic_iv']['approx_aki_7d_scr_rise'])} | {_fmt_npct_md(oc['eicu_crd']['approx_aki_7d_scr_rise'])} |"
    )
    lines.append(
        f"| 住院期间透析 / CRRT 触发 | "
        f"{_fmt_npct_md(oc['mimic_iv']['dialysis_crrt_trigger'])} | {_fmt_npct_md(oc['eicu_crd']['dialysis_crrt_trigger'])} |"
    )
    lines.append(
        f"| 院内全因死亡 | "
        f"{_fmt_npct_md(oc['mimic_iv']['in_hospital_mortality'])} | {_fmt_npct_md(oc['eicu_crd']['in_hospital_mortality'])} |"
    )
    lines.append("")

    # 5. 48h Drug Exposure Overlap
    dr = report["5_48h_drug_exposure_overlap"]
    thr = dr["overlap_min_exposure_threshold"]
    lines.append(f"## 5. 入科 48h 药物暴露 Top 25 与跨库重叠清单（双库阈值 >= {thr} 例）")
    lines.append("")
    lines.append(f"### 5.1 两库暴露人数均 >= {thr} 例的重叠药物（共 {len(dr['dual_cohort_overlap_drugs_ge_threshold'])} 种）")
    lines.append("")
    if dr["dual_cohort_overlap_drugs_ge_threshold"]:
        lines.append("| 标准化通用名 (INN) | 药理类别 | MIMIC-IV 暴露人数 (%) | eICU-CRD 暴露人数 (%) |")
        lines.append("| :--- | :--- | :--- | :--- |")
        for item in dr["dual_cohort_overlap_drugs_ge_threshold"]:
            lines.append(
                f"| `{item['canonical_generic']}` | `{item['therapeutic_class']}` | "
                f"{item['mimic_exposed_n']} ({item['mimic_exposed_pct']}%) | "
                f"{item['eicu_exposed_n']} ({item['eicu_exposed_pct']}%) |"
            )
    else:
        lines.append(f"> 当前队列规模下暂无同时满足两库均 >= {thr} 例的药物（Mock 小样本模式属预期现象）。")
    lines.append("")

    lines.append("### 5.2 各库入科 48h 用药频次 Top 25（标准化通用名）")
    lines.append("")
    lines.append("| 排名 | MIMIC-IV 通用名 (类别) | MIMIC-IV 人数 (%) | eICU-CRD 通用名 (类别) | eICU-CRD 人数 (%) |")
    lines.append("| :--- | :--- | :--- | :--- | :--- |")
    m_top = dr["mimic_iv_top25_48h"]
    e_top = dr["eicu_crd_top25_48h"]
    max_len = max(len(m_top), len(e_top))
    for i in range(max_len):
        m_cell = m_top[i] if i < len(m_top) else None
        e_cell = e_top[i] if i < len(e_top) else None
        m_name = f"`{m_cell['canonical_generic']}` ({m_cell['therapeutic_class']})" if m_cell else "-"
        m_val = (
            SUPPRESSED_TOKEN
            if (m_cell and m_cell["exposed_patients_n"] == SUPPRESSED_TOKEN)
            else (f"{m_cell['exposed_patients_n']} ({m_cell['exposed_patients_pct']}%)" if m_cell else "-")
        )
        e_name = f"`{e_cell['canonical_generic']}` ({e_cell['therapeutic_class']})" if e_cell else "-"
        e_val = (
            SUPPRESSED_TOKEN
            if (e_cell and e_cell["exposed_patients_n"] == SUPPRESSED_TOKEN)
            else (f"{e_cell['exposed_patients_n']} ({e_cell['exposed_patients_pct']}%)" if e_cell else "-")
        )
        lines.append(f"| {i + 1} | {m_name} | {m_val} | {e_name} | {e_val} |")
    lines.append("")

    return "\n".join(lines)


def _assert_zero_small_cells_or_ids(payload: Any) -> None:
    """Audit recursive JSON structure ensuring no integer in `1..9` or forbidden ID key exists."""
    forbidden_keys = {"subject_id", "hadm_id", "stay_id", "patientunitstayid", "uniquepid", "hospitalid"}

    def _walk(node: Any, parent_key: str = "") -> None:
        if isinstance(node, dict):
            bad = forbidden_keys.intersection(node.keys())
            if bad:
                raise RuntimeError(f"Privacy guard blocked forbidden ID keys: {sorted(bad)}")
            for k, v in node.items():
                _walk(v, k)
        elif isinstance(node, list):
            for item in node:
                _walk(item, parent_key)
        elif isinstance(node, int) and not isinstance(node, bool):
            # Structural non-count metadata keys (`rank`, `suppression_threshold`, `overlap_min_exposure_threshold`)
            if parent_key not in {"rank", "suppression_threshold", "overlap_min_exposure_threshold", "excluded_n"}:
                if 0 < node < SUPPRESSION_THRESHOLD:
                    raise RuntimeError(
                        f"Unsuppressed small cell detected at key '{parent_key}': {node} < {SUPPRESSION_THRESHOLD}"
                    )
            if parent_key == "excluded_n" and 0 < node < SUPPRESSION_THRESHOLD:
                raise RuntimeError(f"Unsuppressed small exclusion count: {node}")

    _walk(payload)


def run_feasibility_scan(
    mode: str = "mock",
    env_file: str | Path | None = None,
    json_output: str | Path | None = None,
    md_output: str | Path | None = None,
    overlap_min_n: int = 300,
    memory_limit: str = "8GB",
    threads: int = 4,
) -> dict[str, Any]:
    """Execute read-only 5-point CRS-1 feasibility scan and write JSON + Markdown summaries."""
    t0 = time.perf_counter()
    mode_clean = mode.strip().lower()
    if mode_clean not in {"mock", "real"}:
        raise ValueError("`--mode` must be 'mock' or 'real'.")

    resolved_env = Path(env_file) if env_file else (REPO_ROOT / (".env.mock" if mode_clean == "mock" else ".env"))
    if not resolved_env.exists():
        raise FileNotFoundError(f"Environment file not found: {resolved_env}")

    cfg = {k: (v.strip() if isinstance(v, str) else "") for k, v in dotenv_values(resolved_env).items()}
    json_path = Path(json_output) if json_output else (REPO_ROOT / "outputs" / "aggregates" / "feasibility_report.json")
    md_path = Path(md_output) if md_output else (REPO_ROOT / "outputs" / "aggregates" / "feasibility_summary.md")

    con = duckdb.connect(database=":memory:")
    try:
        con.execute(f"SET memory_limit = '{memory_limit}';")
        con.execute(f"SET threads = {int(threads)};")

        asset_inventory = _setup_backend_and_inventory(con, cfg)
        mimic_res = _scan_mimic_feasibility(con)
        eicu_res = _scan_eicu_feasibility(con)
    finally:
        con.close()

    drug_overlap = _build_drug_overlap_section(
        mimic_drugs=mimic_res["drug_counts_raw"],
        mimic_n=mimic_res["final_n_raw"],
        eicu_drugs=eicu_res["drug_counts_raw"],
        eicu_n=eicu_res["final_n_raw"],
        overlap_min_n=overlap_min_n,
    )

    elapsed = round(time.perf_counter() - t0, 2)
    report: dict[str, Any] = {
        "report_version": "1.0.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "execution_mode": mode_clean,
        "backend": asset_inventory["backend"],
        "elapsed_seconds": elapsed,
        "suppression_threshold": SUPPRESSION_THRESHOLD,
        "suppression_token": SUPPRESSED_TOKEN,
        "1_table_asset_completeness": {
            "mimic_iv": asset_inventory["mimic_iv"],
            "eicu_crd": asset_inventory["eicu_crd"],
        },
        "2_cohort_selection_funnel": {
            "mimic_iv": {
                "funnel": mimic_res["cohort_funnel"],
                "baseline_ckd_in_final": mimic_res["baseline_ckd_in_final"],
            },
            "eicu_crd": {
                "funnel": eicu_res["cohort_funnel"],
                "baseline_ckd_in_final": eicu_res["baseline_ckd_in_final"],
            },
        },
        "3_72h_completeness_and_eicu_hospitals": {
            "mimic_iv": mimic_res["completeness_72h"],
            "eicu_crd": eicu_res["completeness_72h"],
            "eicu_hospital_qualification": eicu_res["eicu_hospital_qualification"],
        },
        "4_crude_outcome_rates": {
            "mimic_iv": mimic_res["crude_outcomes"],
            "eicu_crd": eicu_res["crude_outcomes"],
        },
        "5_48h_drug_exposure_overlap": drug_overlap,
    }

    _assert_zero_small_cells_or_ids(report)

    json_path.parent.mkdir(parents=True, exist_ok=True)
    md_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    md_path.write_text(_render_markdown_summary(report) + "\n", encoding="utf-8")

    print(
        f"[FeasibilityScan] Completed `--mode {mode_clean}` in {elapsed}s: "
        f"MIMIC-IV final_N={suppress_cell(mimic_res['final_n_raw'])}, "
        f"eICU-CRD final_N={suppress_cell(eicu_res['final_n_raw'])}, "
        f"overlap_drugs_ge_{max(10, overlap_min_n)}={len(drug_overlap['dual_cohort_overlap_drugs_ge_threshold'])}."
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run lightweight <5-min read-only CRS-1 feasibility scan on MIMIC-IV and eICU-CRD."
    )
    parser.add_argument("--mode", choices=("mock", "real"), default="mock", help="Scan 'mock' or 'real' data.")
    parser.add_argument("--env-file", default=None, help="Optional override path to .env file.")
    parser.add_argument(
        "--json-output",
        default=None,
        help="Output JSON path (default: outputs/aggregates/feasibility_report.json).",
    )
    parser.add_argument(
        "--md-output",
        default=None,
        help="Output Markdown path (default: outputs/aggregates/feasibility_summary.md).",
    )
    parser.add_argument(
        "--overlap-min-n",
        type=int,
        default=300,
        help="Minimum patient exposure count in BOTH databases to flag overlapping drugs (default: 300).",
    )
    parser.add_argument("--memory-limit", default="8GB", help="DuckDB memory cap.")
    parser.add_argument("--threads", type=int, default=4, help="DuckDB worker threads.")
    args = parser.parse_args()

    run_feasibility_scan(
        mode=args.mode,
        env_file=args.env_file,
        json_output=args.json_output,
        md_output=args.md_output,
        overlap_min_n=args.overlap_min_n,
        memory_limit=args.memory_limit,
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
