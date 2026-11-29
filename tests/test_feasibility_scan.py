"""Unit and privacy redline tests for `src/python/feasibility_scan.py` (`--mode mock`)."""

from __future__ import annotations

import json
from pathlib import Path
import re

import pytest

from src.python.feasibility_scan import (
    SUPPRESSED_TOKEN,
    run_feasibility_scan,
    suppress_cell,
    suppress_rate,
)
from src.python.generate_mock_data import generate_all_mock_data

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def feasibility_mock_outputs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, object]:
    """Ensure mock data includes all 15 eICU tables, then execute `feasibility_scan.py --mode mock`."""
    generate_all_mock_data(
        mock_root=REPO_ROOT / "data" / "mock",
        summary_output=REPO_ROOT / "outputs" / "aggregates" / "mock_cohort_summary.json",
        n_per_db=300,
        seed=20261125,
    )
    tmp_dir = tmp_path_factory.mktemp("feas_mock")
    json_out = tmp_dir / "feasibility_report.mock.json"
    md_out = tmp_dir / "feasibility_summary.mock.md"
    report = run_feasibility_scan(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        json_output=json_out,
        md_output=md_out,
        overlap_min_n=300,
    )
    return {"report": report, "json_path": json_out, "md_path": md_out}


def test_five_feasibility_dimensions_complete(feasibility_mock_outputs: dict[str, object]) -> None:
    """Verify all 5 feasibility sections, core table checks, funnel counts, and eICU hospital metrics."""
    rep = feasibility_mock_outputs["report"]  # type: ignore[assignment]
    md_text = Path(feasibility_mock_outputs["md_path"]).read_text(encoding="utf-8")  # type: ignore[arg-type]

    # 1. Table assets
    assets = rep["1_table_asset_completeness"]  # type: ignore[index]
    assert assets["mimic_iv"]["all_core_raw_tables_present"] is True
    assert assets["eicu_crd"]["all_core_7_tables_present"] is True
    assert "kdigo_stages" in assets["mimic_iv"]["mimiciv_derived"]["tables_checked"]

    # 2. Funnel (`300 -> 264 -> 252 -> 240`) & CKD proportion (`90 / 240 = 37.5%`)
    for db in ("mimic_iv", "eicu_crd"):
        fn = rep["2_cohort_selection_funnel"][db]  # type: ignore[index]
        rem = [s["remaining_n"] for s in fn["funnel"]]
        assert rem == [300, 264, 252, 240], f"{db} funnel mismatch: {rem}"
        assert fn["baseline_ckd_in_final"] == {"n": 90, "pct": 37.5}

    # 3. 72h Completeness & eICU Hospital Qualification (14 total -> 12 qualified -> 10 high-completeness)
    comp = rep["3_72h_completeness_and_eicu_hospitals"]  # type: ignore[index]
    assert comp["mimic_iv"]["scr_ge2_0_72h"]["n"] == 240
    assert comp["eicu_crd"]["scr_ge2_0_72h"]["n"] == 240
    assert comp["mimic_iv"]["bnp_ntprobnp_ge1_m6_72h"]["n"] >= 100
    assert comp["eicu_crd"]["lactate_ge1_m6_72h"]["n"] >= 180
    assert comp["mimic_iv"]["iv_loop_diuretic_ge1_0_72h"]["n"] >= 180

    hq = comp["eicu_hospital_qualification"]
    assert hq["total_cohort_hospitals_n"] == 14
    assert hq["qualified_hospitals_with_scr_and_uo_n"] == 12
    assert hq["qualified_hospitals_covered_patients"]["n"] == 228
    assert hq["strict_hospitals_ge50pct_dual_complete_n"] == 10

    # 4. Crude outcomes
    for db in ("mimic_iv", "eicu_crd"):
        oc = rep["4_crude_outcome_rates"][db]  # type: ignore[index]
        assert isinstance(oc["approx_aki_7d_scr_rise"]["n"], int) and oc["approx_aki_7d_scr_rise"]["n"] >= 50
        assert isinstance(oc["dialysis_crrt_trigger"]["n"], int) and oc["dialysis_crrt_trigger"]["n"] >= 30
        assert isinstance(oc["in_hospital_mortality"]["n"], int) and oc["in_hospital_mortality"]["n"] >= 30

    # 5. Markdown readability
    for heading in ("## 1.", "## 2.", "## 3.", "## 4.", "## 5."):
        assert heading in md_text


def test_drug_overlap_and_strict_suppressed_masking(
    feasibility_mock_outputs: dict[str, object], tmp_path: Path
) -> None:
    """Verify `<10 -> 'suppressed'` masking (both n & pct) and `>= threshold` drug overlap detection."""
    rep = feasibility_mock_outputs["report"]  # type: ignore[assignment]
    raw_json = Path(feasibility_mock_outputs["json_path"]).read_text(encoding="utf-8")  # type: ignore[arg-type]
    raw_md = Path(feasibility_mock_outputs["md_path"]).read_text(encoding="utf-8")  # type: ignore[arg-type]

    # Rare drugs seeded in <10 mock patients (`empagliflozin` N=5 in MIMIC, `tacrolimus` N=6 in eICU)
    # MUST have both count and percentage masked as `"suppressed"`!
    m_drugs = {d["canonical_generic"]: d for d in rep["5_48h_drug_exposure_overlap"]["mimic_iv_top25_48h"]}  # type: ignore[index]
    e_drugs = {d["canonical_generic"]: d for d in rep["5_48h_drug_exposure_overlap"]["eicu_crd_top25_48h"]}  # type: ignore[index]

    assert "furosemide" in m_drugs and m_drugs["furosemide"]["exposed_patients_n"] >= 180
    assert "furosemide" in e_drugs and e_drugs["furosemide"]["exposed_patients_n"] == 240

    assert m_drugs["empagliflozin"]["exposed_patients_n"] == SUPPRESSED_TOKEN
    assert m_drugs["empagliflozin"]["exposed_patients_pct"] == SUPPRESSED_TOKEN
    assert e_drugs["tacrolimus"]["exposed_patients_n"] == SUPPRESSED_TOKEN
    assert e_drugs["tacrolimus"]["exposed_patients_pct"] == SUPPRESSED_TOKEN
    assert SUPPRESSED_TOKEN in raw_md

    # Verify overlap list activates cleanly when threshold is set to 50 on 240-patient mock data
    rep_low_thr = run_feasibility_scan(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        json_output=tmp_path / "f.json",
        md_output=tmp_path / "f.md",
        overlap_min_n=50,
    )
    overlap_generics = {
        d["canonical_generic"]
        for d in rep_low_thr["5_48h_drug_exposure_overlap"]["dual_cohort_overlap_drugs_ge_threshold"]
    }
    assert {"furosemide", "norepinephrine", "metoprolol", "aspirin", "atorvastatin", "insulin"} <= overlap_generics

    # Verify helper edge cases (`0..9` -> `'suppressed'`, `10` -> `10`)
    for small_n in (0, 1, 5, 9):
        assert suppress_cell(small_n) == SUPPRESSED_TOKEN
        assert suppress_rate(small_n, 240) == {"n": SUPPRESSED_TOKEN, "pct": SUPPRESSED_TOKEN}
    assert suppress_cell(10) == 10

    # Zero patient or hospital raw IDs leaked in JSON or Markdown
    for text in (raw_json, raw_md):
        assert not re.search(r"\b9[023]00\d{4}\b", text)
        assert not re.search(r"\b8[01]00\d{3}\b", text)
        assert "patientunitstayid" not in text
        assert "subject_id" not in text
