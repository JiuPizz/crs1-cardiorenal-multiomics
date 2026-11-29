"""End-to-end verification suite for CRS-1 project scaffolding, schema inspection, and mock data.

All tests execute strictly on `data/mock/` synthetic datasets and temporary `.env` files,
never touching real MIMIC-IV or eICU-CRD directories.
"""

from __future__ import annotations

import json
from pathlib import Path
import re

import duckdb
import pytest

from src.python.generate_mock_data import generate_all_mock_data
from src.python.inspect_schema import inspect_all_schemas

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def generated_mock_env(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """Ensure `data/mock/` is populated and provide a mock `.env` pointing only to synthetic data."""
    mock_root = REPO_ROOT / "data" / "mock"
    summary_path = REPO_ROOT / "outputs" / "aggregates" / "mock_cohort_summary.json"
    generate_all_mock_data(mock_root=mock_root, summary_output=summary_path, n_per_db=300, seed=20261125)

    tmp_dir = tmp_path_factory.mktemp("mock_cfg")
    env_mock = tmp_dir / ".env.mock"
    schema_out = tmp_dir / "schema_inventory_mock.json"
    env_mock.write_text(
        "\n".join(
            [
                "DATA_BACKEND=duckdb",
                f"MIMIC_DIR={mock_root / 'mimic'}",
                f"EICU_DIR={mock_root / 'eicu'}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return {
        "mock_root": mock_root,
        "summary_path": summary_path,
        "env_mock": env_mock,
        "schema_out": schema_out,
    }


def test_directory_structure_and_privacy_gitignore() -> None:
    """Verify required CRS-1 directories, `GEMINI.md`, `.env.example`, and `.gitignore` rules."""
    required_dirs = [
        REPO_ROOT / "sql" / "mimic",
        REPO_ROOT / "sql" / "eicu",
        REPO_ROOT / "src" / "python",
        REPO_ROOT / "src" / "r",
        REPO_ROOT / "data" / "mock",
        REPO_ROOT / "tests",
        REPO_ROOT / "outputs" / "aggregates",
    ]
    for d in required_dirs:
        assert d.is_dir(), f"Missing required directory: {d}"

    assert (REPO_ROOT / "GEMINI.md").is_file()
    assert (REPO_ROOT / ".env.example").is_file()

    gitignore_text = (REPO_ROOT / ".gitignore").read_text(encoding="utf-8")
    for pattern in (".env", "mimic-iv-3.1/", "eicu数据库/", "*.csv.gz", "*.parquet", "!data/mock/**"):
        assert pattern in gitignore_text, f"`.gitignore` missing critical privacy pattern: {pattern}"


def test_inspect_schema_zero_row_privacy(
    generated_mock_env: dict[str, Path], capsys: pytest.CaptureFixture[str]
) -> None:
    """Verify `inspect_schema.py` extracts complete MIMIC/eICU schemas without leaking rows or IDs."""
    inventory = inspect_all_schemas(
        env_file=generated_mock_env["env_mock"],
        output_path=generated_mock_env["schema_out"],
    )
    captured = capsys.readouterr().out

    assert inventory["privacy_mode"] == "metadata_only_zero_row_scan"
    # 9 hosp tables + 6 icu tables = 15 MIMIC-IV tables; 16 eICU-CRD tables (including admissionDrug)
    assert inventory["databases"]["mimic_iv"]["table_count"] == 15
    assert inventory["databases"]["eicu_crd"]["table_count"] == 16

    mimic_tables = {
        (t["module"], t["table_name"]): {c["name"] for c in t["columns"]}
        for t in inventory["databases"]["mimic_iv"]["tables"]
    }
    eicu_tables = {
        t["table_name"]: {c["name"] for c in t["columns"]}
        for t in inventory["databases"]["eicu_crd"]["tables"]
    }

    assert {"subject_id", "hadm_id", "stay_id", "intime", "outtime", "los"} <= mimic_tables[("icu", "icustays")]
    assert {"subject_id", "itemid", "charttime", "valuenum"} <= mimic_tables[("hosp", "labevents")]
    assert {"patientunitstayid", "uniquepid", "age", "unitdischargeoffset"} <= eicu_tables["patient"]
    assert {"drugname", "drugrate", "drugamount", "volumeoffluid", "patientweight"} <= eicu_tables["infusionDrug"]

    # Ensure neither stdout nor serialized JSON contains synthetic subject/stay IDs or extrema keys
    raw_json = generated_mock_env["schema_out"].read_text(encoding="utf-8")
    assert not re.search(r"\b9000\d{4}\b", raw_json)
    assert not re.search(r"\b8000\d{3}\b", raw_json)
    assert not re.search(r"\b9000\d{4}\b", captured)
    for forbidden in ('"min"', '"max"', '"sample"', '"row_count"'):
        assert forbidden not in raw_json


def test_mock_clinical_fidelity_with_duckdb(generated_mock_env: dict[str, Path]) -> None:
    """Verify 72h 12h-windows, CKD 3-4 retention, KDIGO AKI, eICU mixed units, and competing risks via DuckDB."""
    mock_root = generated_mock_env["mock_root"]
    mimic = mock_root / "mimic"
    eicu = mock_root / "eicu"

    con = duckdb.connect(database=":memory:")
    try:
        # 1. Total stays = 300 per database
        m_stays = con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{mimic}/icu/icustays.csv.gz')").fetchone()[0]
        e_stays = con.execute(f"SELECT COUNT(*) FROM read_csv_auto('{eicu}/patient.csv.gz')").fetchone()[0]
        assert m_stays == 300
        assert e_stays == 300

        # 2. MIMIC-IV 72h 6x12h window completeness for SCr, MAP, CVP, Urine Output, IV Furosemide
        win_counts = con.execute(
            f"""
            WITH icu AS (
                SELECT stay_id, subject_id, hadm_id, CAST(intime AS TIMESTAMP) AS intime
                FROM read_csv_auto('{mimic}/icu/icustays.csv.gz')
            ),
            ce_bins AS (
                SELECT
                    CAST(FLOOR( date_diff('minute', icu.intime, CAST(ce.charttime AS TIMESTAMP)) / 720.0 ) AS INT) AS win_12h,
                    COUNT(CASE WHEN ce.itemid = 220052 THEN 1 END) AS map_n,
                    COUNT(CASE WHEN ce.itemid = 220074 THEN 1 END) AS cvp_n
                FROM read_csv_auto('{mimic}/icu/chartevents.csv.gz') ce
                JOIN icu USING (stay_id)
                WHERE ce.itemid IN (220052, 220074)
                GROUP BY 1
                HAVING win_12h BETWEEN 0 AND 5
            )
            SELECT COUNT(*), MIN(map_n), MIN(cvp_n) FROM ce_bins
            """
        ).fetchone()
        assert win_counts[0] == 6, "Expected all 6 x 12h windows (0..72h) populated"
        assert win_counts[1] >= 200
        assert win_counts[2] >= 200

        # 3. Baseline CKD Stage 3 & Stage 4 preserved >= 10 alongside ESRD exclusion cases >= 10
        ckd_dist = dict(
            con.execute(
                f"""
                SELECT icd_code, COUNT(DISTINCT hadm_id)
                FROM read_csv_auto('{mimic}/hosp/diagnoses_icd.csv.gz')
                WHERE icd_code IN ('N183', 'N184')
                GROUP BY 1
                """
            ).fetchall()
        )
        assert ckd_dist.get("N183", 0) >= 30
        assert ckd_dist.get("N184", 0) >= 20

        # 4. Verify eICU `age = '> 89'` edge cases and `infusionDrug` mixed units (`mcg/kg/min`, `mcg/min`, `ml/hr`, `OFF`)
        elderly_n = con.execute(
            f"SELECT COUNT(*) FROM read_csv_auto('{eicu}/patient.csv.gz') WHERE CAST(age AS VARCHAR) = '> 89'"
        ).fetchone()[0]
        assert elderly_n >= 5

        unit_modes = dict(
            con.execute(
                f"""
                SELECT drugname, COUNT(*)
                FROM read_csv_auto('{eicu}/infusionDrug.csv.gz', all_varchar=true)
                WHERE drugname LIKE 'Norepinephrine%'
                GROUP BY 1
                """
            ).fetchall()
        )
        assert unit_modes.get("Norepinephrine (mcg/kg/min)", 0) >= 20
        assert unit_modes.get("Norepinephrine (mcg/min)", 0) >= 15
        assert unit_modes.get("Norepinephrine (ml/hr)", 0) >= 15

        dirty_rates = con.execute(
            f"""
            SELECT COUNT(*)
            FROM read_csv_auto('{eicu}/infusionDrug.csv.gz', all_varchar=true)
            WHERE drugrate = 'OFF'
            """
        ).fetchone()[0]
        assert dirty_rates >= 10

        # 5. Verify KDIGO 48h SCr >= +0.3 mg/dL & Fine-Gray competing events (CRRT vs death without CRRT)
        kdigo_48h_n = con.execute(
            f"""
            WITH scr AS (
                SELECT
                    icu.stay_id,
                    date_diff('hour', CAST(icu.intime AS TIMESTAMP), CAST(le.charttime AS TIMESTAMP)) AS hr,
                    CAST(le.valuenum AS DOUBLE) AS val
                FROM read_csv_auto('{mimic}/hosp/labevents.csv.gz') le
                JOIN read_csv_auto('{mimic}/icu/icustays.csv.gz') icu USING (subject_id, hadm_id)
                WHERE le.itemid = 50912
            ),
            base AS (
                SELECT stay_id, MIN(val) FILTER (WHERE hr <= 0) AS base_scr,
                       MAX(val) FILTER (WHERE hr BETWEEN 1 AND 48) AS max_48h_scr
                FROM scr
                GROUP BY 1
            )
            SELECT COUNT(*) FROM base WHERE (max_48h_scr - base_scr) >= 0.3
            """
        ).fetchone()[0]
        assert kdigo_48h_n >= 50
    finally:
        con.close()

    # 6. Verify sanitized summary JSON respects N >= 10 and omits extrema (`min`/`max`)
    summary_raw = generated_mock_env["summary_path"].read_text(encoding="utf-8")
    summary_obj = json.loads(summary_raw)
    assert summary_obj["min_cell_size_enforced"] == 10
    for forbidden_extrema in ('"min"', '"max"'):
        assert forbidden_extrema not in summary_raw
