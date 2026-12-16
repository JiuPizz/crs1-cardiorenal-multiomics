"""End-to-end & unit tests for the CSICU cross-continental external validation pipeline (mock only)."""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.python.csicu import privacy
from src.python.csicu.mock_generator import write_mock_workbook
from src.python.csicu.preprocess import prepare
from src.python.csicu.schema import MOCK_XLSX, PROTECTED_PRIVATE_DIR

REPO_ROOT = Path(__file__).resolve().parents[1]
ENTRY = REPO_ROOT / "run_csicu_validation.py"
EXPECTED = [
    "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv",
    "Table_CSICU_Landmark_and_48h_Incremental_Value.csv",
    "Table_CSICU_Trajectory_Transfer_and_Early_Warning.csv",
    "Figure_CSICU_External_Validation.pdf",
    "Figure_CSICU_External_Validation.png",
    "Figure_CSICU_Source_Data.csv",
    "csicu_validation_summary.json",
    "csicu_qc_report.json",
    "csicu_privacy_audit.json",
]


@pytest.fixture(scope="module")
def mock_xlsx() -> Path:
    return write_mock_workbook(MOCK_XLSX)


@pytest.fixture(scope="module")
def prepared(mock_xlsx):
    privacy.install_dataframe_print_guard()
    try:
        yield prepare(mock_xlsx)
    finally:
        privacy.uninstall_dataframe_print_guard()


# ---------------------------------------------------------------------------------------------
# Privacy guards
# ---------------------------------------------------------------------------------------------
def test_mock_mode_refuses_protected_hospital_dir():
    with pytest.raises((privacy.PrivacyViolation, AssertionError)):
        privacy.assert_input_allowed("mock", PROTECTED_PRIVATE_DIR / "CSICU_300_CRS1_Dataset.xlsx")


def test_real_mode_refuses_mock_workbook(mock_xlsx):
    with pytest.raises(privacy.PrivacyViolation):
        privacy.assert_input_allowed("real", mock_xlsx)


def test_outdir_cannot_be_inside_mock_dir():
    with pytest.raises(privacy.PrivacyViolation):
        privacy.assert_outdir_allowed("mock", REPO_ROOT / "data" / "mock" / "out")


def test_xlsx_suffix_optional(tmp_path):
    p = tmp_path / "wb.xlsx"
    p.write_bytes(b"x")
    assert privacy.normalise_xlsx_path(tmp_path / "wb") == p
    assert privacy.normalise_xlsx_path(p) == p


def test_dataframe_print_guard_blocks_head_and_repr():
    privacy.install_dataframe_print_guard()
    try:
        df = pd.DataFrame({"a": [1, 2]})
        for fn in (df.head, df.tail, df.to_string, lambda: repr(df), lambda: str(df["a"])):
            with pytest.raises(privacy.PrivacyViolation):
                fn()
    finally:
        privacy.uninstall_dataframe_print_guard()


# ---------------------------------------------------------------------------------------------
# Workbook parsing & defensive recomputation
# ---------------------------------------------------------------------------------------------
def test_structure_demo_rows_status_and_eligibility(prepared):
    qc = prepared.qc
    assert qc["workbook_structure"]["main_sheet"]["n_template_columns_detected"] == 56
    assert qc["workbook_structure"]["long_sheet"]["n_template_columns_detected"] == 31
    assert qc["template_demo_rows_detected_and_removed"] == 3
    flow = {s["step"]: s["n"] for s in qc["cohort_flow"]}
    assert flow["Excluded: record_status == '真实病例-排除'"] == 2
    assert flow["Excluded: age < 18 years"] == 1
    assert flow["Excluded: ICU stay < 24 h (recomputed from timestamps)"] == 1
    assert flow["Excluded: ESRD / pre-ICU maintenance dialysis / kidney transplant"] == 1
    assert flow["Final CSICU analysis cohort"] == 55
    # forgot-to-update / blank statuses with valid data are retained
    assert qc["records_included_despite_status_not_verified"]["status_pending_or_blank_with_valid_data"] >= 6
    assert len(prepared.cohort) == 55 and len(prepared.long) == 55 * 6


def test_no_identifiers_or_timestamps_leave_python(prepared):
    for df in (prepared.cohort, prepared.long):
        assert "patient_id" not in df.columns
        assert not any("datetime" in str(t) for t in df.dtypes)
    assert sorted(prepared.cohort["cohort_stay_id"]) == list(range(1, 56))


def test_formula_columns_recomputed_despite_empty_cache(prepared):
    lg = prepared.long
    ok = lg["scr_umol"].notna()
    assert np.allclose(lg.loc[ok, "scr_mgdl"], lg.loc[ok, "scr_umol"] / 88.4)
    assert np.allclose(lg.loc[ok, "log_scr"], np.log(lg.loc[ok, "scr_mgdl"]))
    ok = lg["urine_ml_12h"].notna()
    assert np.allclose(lg.loc[ok, "log1p_uo"], np.log1p(lg.loc[ok, "urine_ml_12h"]))
    ok = lg["net_fb_ml_12h"].notna()
    assert np.allclose(lg.loc[ok, "asinh_fb"], np.arcsinh(lg.loc[ok, "net_fb_ml_12h"] / 500))
    ok = lg["rpp_mmhg"].notna()
    assert np.allclose(lg.loc[ok, "rpp_mmhg"], lg.loc[ok, "map_mmhg"] - lg.loc[ok, "cvp_mmhg"])
    assert lg["map_mmhg"].notna().mean() > 0.95  # MAP rebuilt from SBP/DBP where direct MAP is blank
    assert prepared.qc["recomputation_counters"]["cvp_converted_from_cmH2O"] > 0
    assert prepared.qc["recomputation_counters"]["crrt_onset_hr__cache_discrepant_overridden"] > 0
    c = prepared.cohort
    assert np.allclose(c["baseline_scr_mgdl"], c["baseline_scr_umol"] / 88.4)
    assert set(c["baseline_scr_source"]) <= {"pre_icu_7d_lowest", "icu_0_6h_lowest", "icu_6_24h_first"}
    assert (c["icu_los_hr"] >= 24).all()


def test_landmark_and_composite_definitions(prepared):
    c = prepared.cohort
    early = (c["crrt_any"] == 1) & (c["crrt_onset_hr"] <= 72)
    assert ((c["landmark_72h_alive_crrt_free"] == 1) & early).sum() == 0
    assert ((c["post_72h_new_crrt"] == 1) & ~(c["crrt_onset_hr"] > 72)).sum() == 0
    mk = (c["death_28d"] == 1) | ((c["crrt_any"] == 1) & (c["crrt_onset_hr"] <= 672)) | (c["persistent_scr_2x"] == 1)
    assert (c["make28_composite"] == mk.astype(float)).all()


def test_baseline_priority_zero_lookahead():
    from src.python.csicu.preprocess import _Counter, recompute_main
    from src.python.csicu.schema import MAIN_REQUIRED
    row = {k: None for k in MAIN_REQUIRED}
    rows = []
    for pre7, s06, s624 in ((80, 100, 120), (None, 100, 120), (None, None, 120)):
        r = dict(row, patient_id="X", icu_intime="2025-01-01 08:00", icu_outtime="2025-01-03 08:00",
                 pre_icu_7d_min_scr_umol=pre7, icu_0_6h_min_scr_umol=s06, icu_6_24h_first_scr_umol=s624)
        rows.append(r)
    out = recompute_main(pd.DataFrame(rows, dtype=object), _Counter())
    assert out["baseline_scr_umol"].tolist() == [80, 100, 120]
    assert out["icu_los_hr"].tolist() == [48.0, 48.0, 48.0]


def test_template_dropdown_strings_and_outcome_fallback():
    from src.python.csicu.preprocess import _Counter, recompute_main
    from src.python.csicu.schema import MAIN_REQUIRED

    base = {k: None for k in MAIN_REQUIRED}
    rows = [
        # 0: ADHF + 0-无(符合纳入) + 临时心室辅助 + 0-存活出院 + missing outcome_datetime + icu_los == 72h exactly
        dict(base, patient_id="P1", icu_intime="2025-01-01 08:00", icu_outtime="2025-01-04 08:00",
             primary_crs_risk_dx="急性失代偿性心衰(ADHF)", cardiogenic_shock=0,
             excl_esrd_transplant="0-无(符合纳入)", mcs_support="临时心室辅助",
             vital_status_28d="0-存活出院/28d在院存活", outcome_datetime=None),
        # 1: 心源性休克(CS) + 1-有(必须排除) + IABP+ECMO + 1-28天内院内死亡 at 50h
        dict(base, patient_id="P2", icu_intime="2025-01-01 08:00", icu_outtime="2025-01-03 10:00",
             primary_crs_risk_dx="心源性休克(CS)", cardiogenic_shock=None,
             excl_esrd_transplant="1-有(必须排除)", mcs_support="IABP+ECMO",
             vital_status_28d="1-28天内院内死亡", outcome_datetime="2025-01-03 10:00"),
        # 2: Post-cardiotomy LCOS/CS + 0 + VA-ECMO + 2-危重自动出院 + missing outcome_datetime + missing icu_outtime -> fallback 672h
        dict(base, patient_id="P3", icu_intime="2025-01-01 08:00", icu_outtime=None,
             primary_crs_risk_dx="心外术后低心排/休克(Post-cardiotomy LCOS/CS)", cardiogenic_shock=0,
             excl_esrd_transplant=0, mcs_support="VA-ECMO",
             vital_status_28d="2-危重自动出院(敏感性分析项)", outcome_datetime=None),
        # 3: ACS合并心衰/休克 + 无 + numeric 2 + exact 48h icu_los
        dict(base, patient_id="P4", icu_intime="2025-01-01 08:00", icu_outtime="2025-01-03 08:00",
             primary_crs_risk_dx="急性冠脉综合征合并心衰/休克", cardiogenic_shock=None,
             excl_esrd_transplant=1, mcs_support="无",
             vital_status_28d=2, outcome_datetime=None),
        # 4: ADHF + cardiogenic_shock=1 + numeric mcs=4
        dict(base, patient_id="P5", icu_intime="2025-01-01 08:00", icu_outtime="2025-01-05 08:00",
             primary_crs_risk_dx="急性失代偿性心衰(ADHF)", cardiogenic_shock=1,
             excl_esrd_transplant=0, mcs_support=4,
             vital_status_28d=0, outcome_datetime="2025-01-10 08:00"),
    ]
    ctr = _Counter()
    out = recompute_main(pd.DataFrame(rows, dtype=object), ctr)
    assert out["excl_esrd_transplant"].tolist() == [0.0, 1.0, 0.0, 1.0, 0.0]
    assert out["mcs_any"].tolist() == [1.0, 1.0, 1.0, 0.0, 1.0]
    assert out["mcs_iabp"].tolist() == [0.0, 1.0, 0.0, 0.0, 0.0]
    assert out["mcs_ecmo"].tolist() == [0.0, 1.0, 1.0, 0.0, 0.0]
    assert out["cardiogenic_shock"].tolist() == [0.0, 1.0, 1.0, 1.0, 1.0]
    assert out["death_28d"].tolist() == [0.0, 1.0, 0.0, 0.0, 0.0]
    assert out["vital_status_ama_critical"].tolist() == [0.0, 0.0, 1.0, 1.0, 0.0]
    # Outcome time fallbacks: P1->72h (icu_outtime), P2->50h, P3->672h, P4->48h (icu_outtime), P5->216h
    assert out["outcome_time_hr"].tolist() == [72.0, 50.0, 672.0, 48.0, 216.0]
    assert ctr["outcome_time_hr__alive_fallback_to_icu_los_hr"] == 2
    assert ctr["outcome_time_hr__alive_fallback_to_672h"] == 1
    # Exact boundary landmark inclusion for surviving patients: P1 (72h) -> both 48h & 72h = 1; P4 (48h) -> 48h = 1, 72h = 0
    assert out["landmark_48h_alive_crrt_free"].tolist() == [1.0, 1.0, 1.0, 1.0, 1.0]
    assert out["landmark_72h_alive_crrt_free"].tolist() == [1.0, 0.0, 1.0, 0.0, 1.0]


def test_two_sheet_workbook_with_header_at_row3(tmp_path):
    """Streamlined 2-sheet workbook (no auxiliary sheets) with English header at row 3 (header=2)."""
    from openpyxl import Workbook
    from src.python.csicu.schema import LONG_REQUIRED, MAIN_REQUIRED, SHEET_LONG, SHEET_MAIN, WINDOW_HOUR_MID, WINDOW_LABELS

    wb = Workbook()
    ws1 = wb.active
    ws1.title = SHEET_MAIN
    ws1.append(["CSICU 精简双表模板 — 主表"])
    ws1.append([f"中文_{c}" for c in MAIN_REQUIRED])
    ws1.append(MAIN_REQUIRED)  # Row 3 (0-based header=2)
    main_rec = {k: None for k in MAIN_REQUIRED}
    main_rec.update({
        "patient_id": "CS-R3-001", "record_status": "真实病例-核验通过",
        "icu_intime": "2025-02-01 08:00", "icu_outtime": "2025-02-05 08:00",
        "age_yr": 65, "sex": "男", "weight_kg": 70,
        "primary_crs_risk_dx": "心源性休克(CS)", "cardiogenic_shock": 0,
        "surgery_type": "CABG", "cpb_time_min": 110,
        "excl_esrd_transplant": "0-无(符合纳入)", "baseline_ckd": 0, "eligibility_status": "符合纳入",
        "pre_icu_7d_min_scr_umol": 88.4, "non_renal_sofa": 6, "baseline_lactate": 2.5,
        "baseline_lvef_pct": 38, "mcs_support": "临时心室辅助",
        "established_aki_0_24h": 0, "kdigo_stage_48h": 1, "kdigo_stage_7d": 1,
        "pure_scr_aki_stage23": 0, "crrt_any": 0,
        "vital_status_28d": "2-危重自动出院(敏感性分析项)", "outcome_datetime": None,
        "final_scr_28d_umol": 100.0,
    })
    ws1.append([main_rec[c] for c in MAIN_REQUIRED])

    ws2 = wb.create_sheet(SHEET_LONG)
    ws2.append(["CSICU 精简双表模板 — 动态纵表"])
    ws2.append([f"中文_{c}" for c in LONG_REQUIRED])
    ws2.append(LONG_REQUIRED)  # Row 3 (0-based header=2)
    for w in range(6):
        lrec = {k: None for k in LONG_REQUIRED}
        lrec.update({
            "patient_id": "CS-R3-001", "window_idx": w, "window_label": WINDOW_LABELS[w],
            "hour_mid": WINDOW_HOUR_MID[w], "scr_umol": 95.0 + 5.0 * w, "urine_ml_12h": 700.0,
            "fluid_in_ml_12h": 1400.0, "other_out_ml_12h": 200.0, "map_direct_mmhg": 74.0,
            "cvp_raw": 13.6, "cvp_unit": "cmH2O", "vis_score": 8.0,
        })
        ws2.append([lrec[c] for c in LONG_REQUIRED])

    xlsx = tmp_path / "streamlined_2sheet_row3.xlsx"
    wb.save(xlsx)
    assert wb.sheetnames == [SHEET_MAIN, SHEET_LONG]

    prep = prepare(xlsx)
    assert prep.qc["workbook_structure"]["main_sheet"]["header_row_1based"] == 3
    assert prep.qc["workbook_structure"]["long_sheet"]["header_row_1based"] == 3
    assert len(prep.cohort) == 1 and len(prep.long) == 6
    row = prep.cohort.iloc[0]
    assert row["cardiogenic_shock"] == 1.0
    assert row["mcs_any"] == 1.0
    assert row["death_28d"] == 0.0
    assert row["outcome_time_hr"] == 96.0  # fallback to icu_los_hr (4 days)
    assert row["landmark_72h_alive_crrt_free"] == 1.0
    assert prep.qc["vital_status_28d_ama_critical_discharge_counts"]["analysis_cohort_n"] == 1
    assert np.allclose(prep.long["cvp_mmhg"], 10.0)


def test_55col_renamed_no_record_status_row3_with_kdigo_backfill(tmp_path):
    """Exact 55-col Sheet 01 (row 3 header, no record_status, 8 renamed aliases) + 31-col Sheet 02."""
    from openpyxl import Workbook
    from src.python.csicu.schema import (
        DEMO_INTIMES, LONG_REQUIRED, MAIN_REQUIRED, SHEET_LONG, SHEET_MAIN,
        WINDOW_HOUR_MID, WINDOW_LABELS,
    )

    exact_aliases = {
        "baseline_np_pgml": "baseline_ntprobnp_pgml",
        "established_aki_0_24h": "aki_adjudicated_24h",
        "kdigo_stage_48h": "kdigo_adjudicated_48h",
        "kdigo_stage_7d": "kdigo_adjudicated_7d",
        "pure_scr_aki_stage23": "scr_2x_proxy_72h",
    }
    # Base required minus record_status (43 cols), with canonical names replaced by exact new aliases
    base_cols = [exact_aliases.get(c, c) for c in MAIN_REQUIRED if c != "record_status"]
    # Add the 3 extra renamed columns (n_scr_windows_72h, scr_w4_mean_mgdl, scr_w6_mean_mgdl) + 9 template extras = 55 cols
    extra_cols = [
        "n_scr_windows_72h", "scr_w4_mean_mgdl", "scr_w6_mean_mgdl",
        "nyha_class", "diabetes", "hypertension", "prior_mi", "egfr_ckdepi_baseline",
        "hb_baseline_gdl", "albumin_baseline_gl", "euroscore_ii", "remarks_free_text",
    ]
    main_cols_55 = base_cols + extra_cols
    long_cols_31 = LONG_REQUIRED + ["data_quality_flag", "window_remark"]
    assert len(main_cols_55) == 55 and "record_status" not in main_cols_55
    assert len(long_cols_31) == 31

    wb = Workbook()
    ws1 = wb.active
    ws1.title = SHEET_MAIN
    ws1.append(["CSICU 55列主表"])
    ws1.append([f"中文_{c}" for c in main_cols_55])
    ws1.append(main_cols_55)  # Row 3 (header=2)

    def make_row(**kw):
        r = {c: None for c in main_cols_55}
        r.update(kw)
        return [r[c] for c in main_cols_55]

    # Row 1: built-in demo row -> must be auto-removed even without record_status
    ws1.append(make_row(
        patient_id="DEMO-01", icu_intime=DEMO_INTIMES[0], icu_outtime="2026-05-14 14:00",
        age_yr=66, sex="男", weight_kg=70, excl_esrd_transplant="0-无(符合纳入)",
        vital_status_28d="0-存活出院/28d在院存活",
    ))
    # Row 2: valid patient with populated clinical adjudicated values (e.g., 7d KDIGO=3 despite 0-72h SCr only stage 1)
    ws1.append(make_row(
        patient_id="CS-55-001", icu_intime="2025-03-01 08:00", icu_outtime="2025-03-06 08:00",
        age_yr=68, sex="男", weight_kg=72, primary_crs_risk_dx="心源性休克(CS)",
        surgery_type="CABG", cpb_time_min=120, excl_esrd_transplant="0-无(符合纳入)",
        baseline_ckd=0, eligibility_status="符合纳入", pre_icu_7d_min_scr_umol=88.4,
        non_renal_sofa=7, baseline_lactate=3.1, baseline_ntprobnp_pgml=4200,
        baseline_lvef_pct=35, mcs_support="IABP",
        aki_adjudicated_24h=0, kdigo_adjudicated_48h=1, kdigo_adjudicated_7d=3,
        scr_2x_proxy_72h=0, crrt_any=0, vital_status_28d="0-存活出院/28d在院存活",
        final_scr_28d_umol=110.0, n_scr_windows_72h=6, scr_w4_mean_mgdl=1.3, scr_w6_mean_mgdl=1.4,
    ))
    # Row 3: valid patient with BLANK KDIGO/AKI columns -> must be backfilled from longitudinal SCr/UO/CRRT
    ws1.append(make_row(
        patient_id="CS-55-002", icu_intime="2025-03-02 08:00", icu_outtime="2025-03-07 08:00",
        age_yr=62, sex="女", weight_kg=60, primary_crs_risk_dx="急性失代偿性心衰(ADHF)",
        surgery_type="AVR", cpb_time_min=95, excl_esrd_transplant="0-无(符合纳入)",
        baseline_ckd=0, eligibility_status="符合纳入", pre_icu_7d_min_scr_umol=88.4,
        non_renal_sofa=5, baseline_lactate=1.8, baseline_ntprobnp_pgml=2800,
        baseline_lvef_pct=45, mcs_support="无",
        aki_adjudicated_24h=None, kdigo_adjudicated_48h=None, kdigo_adjudicated_7d=None,
        scr_2x_proxy_72h=None, crrt_any=0, vital_status_28d="0-存活出院/28d在院存活",
        final_scr_28d_umol=100.0,
    ))
    # Row 4: excluded by ESRD dropdown even without record_status
    ws1.append(make_row(
        patient_id="CS-55-003", icu_intime="2025-03-03 08:00", icu_outtime="2025-03-08 08:00",
        age_yr=70, sex="男", weight_kg=70, excl_esrd_transplant="1-有(必须排除)",
        vital_status_28d="0-存活出院/28d在院存活",
    ))

    ws2 = wb.create_sheet(SHEET_LONG)
    ws2.append(["CSICU 31列纵表"])
    ws2.append([f"中文_{c}" for c in long_cols_31])
    ws2.append(long_cols_31)  # Row 3 (header=2)

    for pid, scr_seq in [
        ("DEMO-01", [90] * 6),
        # CS-55-001: 0-72h SCr stays mild (~1.2x), verifying adjudicated kdigo_adjudicated_7d=3 is NEVER overwritten
        ("CS-55-001", [95, 100, 105, 110, 112, 115]),
        # CS-55-002: baseline 88.4 umol/L (1.0 mg/dL); w0-w1 peak 132.6 (1.5x -> AKI 24h=1), w2-w3 peak 194.5 (2.2x -> KDIGO 48h=2 & pure_scr_23=1)
        ("CS-55-002", [100.0, 132.6, 176.8, 194.5, 160.0, 150.0]),
        ("CS-55-003", [300] * 6),
    ]:
        for w in range(6):
            lr = {c: None for c in long_cols_31}
            lr.update({
                "patient_id": pid, "window_idx": w, "window_label": WINDOW_LABELS[w],
                "hour_mid": WINDOW_HOUR_MID[w], "scr_umol": scr_seq[w], "urine_ml_12h": 800.0,
                "fluid_in_ml_12h": 1400.0, "other_out_ml_12h": 200.0, "map_direct_mmhg": 75.0,
                "cvp_raw": 10.0, "cvp_unit": "mmHg", "vis_score": 5.0,
            })
            ws2.append([lr[c] for c in long_cols_31])

    xlsx = tmp_path / "csicu_55col_row3.xlsx"
    wb.save(xlsx)

    prep = prepare(xlsx)
    assert prep.qc["workbook_structure"]["main_sheet"]["n_template_columns_detected"] == 55
    assert prep.qc["workbook_structure"]["main_sheet"]["header_row_1based"] == 3
    assert prep.qc["workbook_structure"]["long_sheet"]["n_template_columns_detected"] == 31
    assert prep.qc["workbook_structure"]["long_sheet"]["header_row_1based"] == 3
    assert prep.qc["record_status_column_present"] is False
    assert prep.qc["template_demo_rows_detected_and_removed"] == 1
    assert len(prep.qc["renamed_columns_applied"]) == 8
    assert "baseline_ntprobnp_pgml -> baseline_np_pgml" in prep.qc["renamed_columns_applied"]
    assert "aki_adjudicated_24h -> established_aki_0_24h" in prep.qc["renamed_columns_applied"]
    assert "kdigo_adjudicated_48h -> kdigo_stage_48h" in prep.qc["renamed_columns_applied"]
    assert "kdigo_adjudicated_7d -> kdigo_stage_7d" in prep.qc["renamed_columns_applied"]
    assert "scr_2x_proxy_72h -> pure_scr_aki_stage23" in prep.qc["renamed_columns_applied"]
    assert len(prep.cohort) == 2  # DEMO-01 and ESRD CS-55-003 excluded
    # Verify clinical adjudicated values are strictly preserved for CS-55-001
    c1 = prep.cohort[prep.cohort["baseline_np_pgml"] == 4200.0].iloc[0]
    assert c1["established_aki_0_24h"] == 0.0
    assert c1["kdigo_stage_48h"] == 1.0
    assert c1["kdigo_stage_7d"] == 3.0  # preserved full 7-day clinical adjudication
    assert c1["pure_scr_aki_stage23"] == 0.0
    # Verify missing KDIGO/AKI columns are backfilled from long table for CS-55-002
    c2 = prep.cohort[prep.cohort["baseline_np_pgml"] == 2800.0].iloc[0]
    assert c2["established_aki_0_24h"] == 1.0
    assert c2["kdigo_stage_48h"] == 2.0
    assert c2["kdigo_stage_7d"] == 2.0
    assert c2["pure_scr_aki_stage23"] == 1.0
    # Backfill runs across non-demo rows before eligibility filtering (CS-55-002 + ESRD CS-55-003)
    assert prep.qc["recomputation_counters"]["kdigo_stage_48h__backfilled_from_long"] == 2
    assert prep.qc["recomputation_counters"]["established_aki_0_24h__backfilled_from_long"] == 2


def test_unmasked_min_cell_cont_is_5_and_masked_is_10(mock_run, mock_xlsx):
    _, out_masked = mock_run
    s_masked = json.loads((out_masked / "csicu_validation_summary.json").read_text())
    assert s_masked["privacy_guard"]["continuous_summary_cell_floor"] == 10
    t1_masked = {r["variable"]: r for r in csv.DictReader(open(out_masked / "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv", encoding="utf-8"))}
    assert "Suppressed" in t1_masked["Age, years, median [IQR]"]["class_2"]

    out_unmasked = REPO_ROOT / "results" / "csicu_external_validation" / "pytest_mock_unmasked"
    shutil.rmtree(out_unmasked, ignore_errors=True)
    try:
        res = subprocess.run([sys.executable, str(ENTRY), "--mode", "mock", "--outdir", str(out_unmasked),
                              "--bootstrap", "60", "--wald-firth-ci"], cwd=REPO_ROOT, capture_output=True, text=True)
        assert res.returncode == 0, res.stdout[-2000:] + res.stderr[-2000:]
        s_un = json.loads((out_unmasked / "csicu_validation_summary.json").read_text())
        assert s_un["privacy_guard"]["continuous_summary_cell_floor"] == 5
        t1_un = {r["variable"]: r for r in csv.DictReader(open(out_unmasked / "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv", encoding="utf-8"))}
        # Class 2 has n=5 in mock -> unmasked mode must display median [IQR] rather than suppressing
        assert "Suppressed" not in t1_un["Age, years, median [IQR]"]["class_2"]
        assert "Cardiogenic shock, n (%)" not in t1_un
        assert "Cardiogenic shock or LCOS, n (%)" in t1_un
        assert "Baseline NT-proBNP, pg/mL, median [IQR]" in t1_un
        # 72h landmark flow identity: total == excl_dead_disch + excl_early_crrt + landmark_72h
        fl = s_un["module3_landmark72h"]["flow"]
        assert int(fl["n_total_cohort_masked"]) == (
            int(fl["n_excluded_died_or_discharged_le_72h_masked"])
            + int(fl["n_excluded_early_crrt_le_72h_masked"])
            + int(fl["n_landmark_72h_eligible_masked"])
        )
        # Figure source checks: Panel B uses frozen B1, Panel D extends to 600h, Panel F includes KDIGO curves
        fsrc = list(csv.DictReader(open(out_unmasked / "Figure_CSICU_Source_Data.csv", encoding="utf-8")))
        assert {"Primary (frozen)", "Excl. early CRRT (frozen)", "Within-cohort Z"} <= {r["x"] for r in fsrc if r["panel"] == "B"}
        assert "600" in {r["x"] for r in fsrc if r["panel"] == "D"}
        assert {"48h KDIGO stage alone", "KDIGO + P(Class 3, 0-48h)", "48h 9-variable benchmark", "Benchmark + P(Class 3, 0-48h)"} <= {
            r["series"] for r in fsrc if r["panel"] == "F"
        }
        qc_un = json.loads((out_unmasked / "csicu_qc_report.json").read_text())
        assert "vital_status_28d_ama_critical_discharge_counts" in qc_un
    finally:
        shutil.rmtree(out_unmasked, ignore_errors=True)


# ---------------------------------------------------------------------------------------------
# Full pipeline (mock) incl. R statistical layer, figure & privacy audit
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def mock_run(tmp_path_factory, mock_xlsx):
    out = REPO_ROOT / "results" / "csicu_external_validation" / "pytest_mock_masked"
    shutil.rmtree(out, ignore_errors=True)
    res = subprocess.run([sys.executable, str(ENTRY), "--mode", "mock", "--outdir", str(out), "--mask-small-cells",
                          "--bootstrap", "100", "--wald-firth-ci"], cwd=REPO_ROOT, capture_output=True, text=True)
    yield res, out
    shutil.rmtree(out, ignore_errors=True)


def test_pipeline_exit_and_outputs(mock_run):
    res, out = mock_run
    assert res.returncode == 0, res.stdout[-3000:] + res.stderr[-3000:]
    for f in EXPECTED:
        assert (out / f).is_file() and (out / f).stat().st_size > 0, f
    assert sorted(p.name for p in out.iterdir()) == sorted(EXPECTED)


def test_all_modules_succeeded_and_frozen_alignment(mock_run):
    _, out = mock_run
    s = json.loads((out / "csicu_validation_summary.json").read_text())
    assert all(v == "SUCCESS" for v in s["module_status"].values()), s["module_status"]
    m1 = s["module1_trajectory_transfer"]
    assert m1["posterior_engine"].startswith("lcmm::predictClass")
    assert m1["lcmm_predictclass_vs_closed_form_sup_abs_diff"] < 1e-8
    assert m1["frozen_severity_permutation"]["new_to_old"] == [2, 3, 1]
    assert 0 <= m1["primary_frozen"]["entropy"] <= 1
    for key in ("cohen_kappa_unweighted", "cohen_kappa_quadratic_weighted", "overall_agreement_pct"):
        assert key in m1["sensitivity_within_cohort_z"]
    assert s["module3_landmark72h"]["flow"]["python_flag_vs_r_rederivation_mismatch_n"] == 0
    assert s["module4b_landmark48"]["python_flag_vs_r_rederivation_mismatch_n"] == 0
    assert "provenance" in s and len(s["provenance"]["input_workbook_sha256"]) == 64


def test_tables_content(mock_run):
    _, out = mock_run
    t1 = list(csv.DictReader(open(out / "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv", encoding="utf-8")))
    labels = [r["variable"] for r in t1]
    assert any("mg/dL" in v for v in labels) and any("umol/L" in v for v in labels)
    assert any("LVEF" in v for v in labels) and any("bypass" in v for v in labels)
    assert any(v.startswith("Surgery type:") for v in labels)
    assert any("CVP > 12" in v for v in labels) and any("RPP < 60" in v for v in labels)
    t2 = list(csv.DictReader(open(out / "Table_CSICU_Landmark_and_48h_Incremental_Value.csv", encoding="utf-8")))
    models = {r["model"] for r in t2 if r["section"].startswith("3 ")}
    assert {"Unadjusted", "Parsimonious (age + non-renal SOFA)", "Full 6-covariate"} <= models
    assert any(r["estimator"].startswith("Firth") for r in t2 if r["section"].startswith("3 "))
    assert any("Established CRS-1" in (r["cohort"] or "") for r in t2)
    metrics = {r["metric"] for r in t2}
    assert any("Uno" in m for m in metrics) and any("Harrell" in m for m in metrics)
    assert "Continuous NRI" in metrics
    assert {"Net benefit per 1,000 @ 5% threshold", "Net benefit per 1,000 @ 10% threshold", "Net benefit per 1,000 @ 15% threshold"} <= metrics
    t3 = list(csv.DictReader(open(out / "Table_CSICU_Trajectory_Transfer_and_Early_Warning.csv", encoding="utf-8")))
    m3 = {r["metric"] for r in t3}
    for needed in ("AUROC", "AUPRC", "Calibration slope", "Calibration intercept (CITL)", "Brier score", "Class 3 Jaccard overlap, %"):
        assert needed in m3


def test_privacy_audit_pass_and_masking(mock_run, prepared):
    _, out = mock_run
    audit = json.loads((out / "csicu_privacy_audit.json").read_text())
    assert audit["overall_status"] == "PASS", audit["violations"]
    assert audit["mask_small_cells_requested"] is True
    blob = "".join((out / f).read_text(encoding="utf-8") for f in EXPECTED if f.endswith((".csv", ".json")))
    for pid in prepared.patient_ids:
        assert pid not in blob
    for ts in prepared.sensitive_timestamps[:50]:
        assert ts not in blob
    assert "private_hospital_data" not in blob


def test_audit_detects_leaks(tmp_path):
    (tmp_path / "bad.csv").write_text("patient_id,scr_max\nCS-M0001,2.0\n", encoding="utf-8")
    (tmp_path / "bad.json").write_text(json.dumps({"x": "2025-03-04 10:22", "n_events": 3}), encoding="utf-8")
    rep = privacy.audit_output_directory(tmp_path, ["CS-M0001"], ["2025-03-04 10:22"], [], True, True)
    assert rep["overall_status"] == "FAIL"
    joined = " ".join(rep["violations"])
    assert "identifier" in joined and "extrema" in joined and "timestamp" in joined and "1 <= n <= 9" in joined
