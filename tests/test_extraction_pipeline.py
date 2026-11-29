"""End-to-end verification tests for CRS-1 SQL extraction (`01`..`04`), RPP subcohort, & Statin TTE.

Runs strictly in `--mode mock` and controlled synthetic unit fixtures, verifying:
1. MIMIC-IV 6-step CONSORT & eICU-CRD 7-step CONSORT (explicit exclusion of unqualified non-UO
   hospitals + `eicu_high_completeness_hosp` flag + `iv_loop_diuretic_72h_flag`).
2. `cvp_subcohort_72h.parquet` (`RPP = MAP - CVP`) and `lactate_missing_flag` missing-indicator logic.
3. `04_tte_drug_exposure.sql` (`tte_cohort.parquet` & `tte_statin_hourly_48h.parquet`):
   pre-ICU/home statins (`admissionDrug`), 48h hourly Atorvastatin/Simvastatin initiation & dose,
   hepatic/CK/lipid safety baselines, primary endpoints, and 2 negative control outcomes.
4. `outputs/aggregates/qc_summary.json` strict PhysioNet DUA zero-leakage compliance.
"""

from __future__ import annotations

import json
from pathlib import Path
import re

import duckdb
import pandas as pd
import pytest

from src.python.generate_mock_data import generate_all_mock_data
from src.python.run_extraction import _mask_count, run_extraction_pipeline

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def mock_pipeline_result(tmp_path_factory: pytest.TempPathFactory) -> dict[str, object]:
    """Regenerate mock data and execute `run_extraction.py --mode mock` into isolated QC path."""
    tmp_qc_dir = tmp_path_factory.mktemp("mock_qc")
    generate_all_mock_data(
        mock_root=REPO_ROOT / "data" / "mock",
        summary_output=tmp_qc_dir / "mock_cohort_summary.json",
        n_per_db=300,
        seed=20261125,
    )
    proc_root = REPO_ROOT / "data" / "processed"
    qc_path = tmp_qc_dir / "qc_summary.mock.json"
    qc = run_extraction_pipeline(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        processed_root=proc_root,
        qc_output=qc_path,
    )
    return {
        "qc": qc,
        "qc_path": qc_path,
        "mimic_dir": proc_root / "mock" / "mimic",
        "eicu_dir": proc_root / "mock" / "eicu",
    }


def test_consort_hospital_filter_ckd_and_diuretic_flags(mock_pipeline_result: dict[str, object]) -> None:
    """Verify MIMIC 6-step & eICU 7-step CONSORT (excluding unqualified hospitals) and subgroup flags."""
    qc = mock_pipeline_result["qc"]  # type: ignore[assignment]

    m_flow = [s["remaining_n"] for s in qc["consort_flow"]["mimic_iv"]]  # type: ignore[index]
    e_flow = [s["remaining_n"] for s in qc["consort_flow"]["eicu_crd"]]  # type: ignore[index]
    assert m_flow == [300, 288, 276, 264, 252, 240]
    assert e_flow == [300, 288, 276, 264, 252, 240, 228], f"eICU Step 6 hospital filter failed: {e_flow}"

    recon = qc["consort_trajectory_reconciliation"]  # type: ignore[index]
    assert recon["mimic_iv"]["eligible_cohort_wide_n"] == 240
    assert recon["mimic_iv"]["excluded_no_valid_72h_trajectory_window_n"] == 0
    assert recon["mimic_iv"]["trajectory_evaluable_n"] == 240
    assert recon["eicu_crd"]["eligible_cohort_wide_n"] == 228
    assert recon["eicu_crd"]["excluded_no_valid_72h_trajectory_window_n"] == 0
    assert recon["eicu_crd"]["trajectory_evaluable_n"] == 228

    m_sub = qc["subgroup_and_outcome_counts"]["mimic_iv"]  # type: ignore[index]
    e_sub = qc["subgroup_and_outcome_counts"]["eicu_crd"]  # type: ignore[index]

    assert m_sub["eligible_total_n"] == 240
    assert e_sub["eligible_total_n"] == 228
    # Both `eicu_high_completeness_hosp = 1` (10 strict hospitals) and `0` (2 moderate hospitals) populated
    assert e_sub["eicu_high_completeness_hosp"] == {"0": 36, "1": 192}
    # Both `iv_loop_diuretic_72h_flag = 1` (~80%) and `0` (~20%) populated
    assert m_sub["iv_loop_diuretic_72h_flag"]["1"] >= 180 and m_sub["iv_loop_diuretic_72h_flag"]["0"] >= 30
    assert e_sub["iv_loop_diuretic_72h_flag"]["1"] >= 170 and e_sub["iv_loop_diuretic_72h_flag"]["0"] >= 30
    # `lactate_missing_flag` captures 20% missingness
    assert m_sub["lactate_missing_flag"]["1"] >= 30 and m_sub["lactate_missing_flag"]["0"] >= 180
    # Phase 18: Zero `icu_7d_min` look-ahead fallback; full KDIGO 0-3 stages; Acetazolamide + Loop >= 35; Window I/O decomposition CSV
    assert "icu_7d_min" not in m_sub["baseline_scr_source"] and "icu_7d_min" not in e_sub["baseline_scr_source"]
    assert {"0", "1", "2", "3"}.issubset(set(m_sub["kdigo_stage_72h"].keys()))
    assert m_sub["acetazolamide_plus_loop_icu_flag"]["1"] >= 35
    assert e_sub["acetazolamide_plus_loop_icu_flag"]["1"] >= 35
    io_csv = Path(mock_pipeline_result["qc_path"]).parent / "window_12h_fluid_io_decomposition.csv"  # type: ignore[arg-type]
    assert io_csv.is_file()
    io_df = pd.read_csv(io_csv)
    assert len(io_df) == 72
    assert "median_iqr_formatted" in io_df.columns
    assert "uncaptured_infusion_carrier_ml" in set(io_df["variable_code"])


def test_cvp_rpp_subcohort_and_72h_features(mock_pipeline_result: dict[str, object]) -> None:
    """Verify NULL preservation on unrecorded UO/IO windows, RPP subcohort, and Pure-SCr / MAKE28 endpoints."""
    m_dir = Path(mock_pipeline_result["mimic_dir"])  # type: ignore[arg-type]
    e_dir = Path(mock_pipeline_result["eicu_dir"])  # type: ignore[arg-type]

    con = duckdb.connect(":memory:")
    try:
        for db_label, db_dir in (("mimic", m_dir), ("eicu", e_dir)):
            wide_pq = db_dir / "cohort_wide.parquet"
            long_pq = db_dir / "timeseries_72h_long.parquet"
            cvp_pq = db_dir / "cvp_subcohort_72h.parquet"
            assert wide_pq.is_file() and long_pq.is_file() and cvp_pq.is_file()

            # 1. Verify NULL preservation on unrecorded urine / net-fluid-balance windows (NO COALESCE 0!)
            null_io_counts = con.execute(
                f"""
                SELECT
                    COUNT(*) FILTER (WHERE urine_output_ml IS NULL),
                    COUNT(*) FILTER (WHERE urine_rate_ml_kg_h IS NULL),
                    COUNT(*) FILTER (WHERE net_fluid_balance_ml IS NULL)
                FROM read_parquet('{long_pq}')
                """
            ).fetchone()
            min_expected_null = 15 if db_label == "mimic" else 100
            assert null_io_counts[0] >= min_expected_null, f"Expected NULL urine windows in {db_label}, got {null_io_counts}"
            assert null_io_counts[0] == null_io_counts[1]
            assert null_io_counts[2] >= min_expected_null, f"Expected NULL net_fluid_balance windows in {db_label}"

            if db_label == "eicu":
                # Unmonitored eICU stays in moderate hospitals must keep `kdigo_uo_stage IS NULL`
                null_uo_stays = con.execute(
                    f"SELECT COUNT(*) FROM read_parquet('{wide_pq}') WHERE kdigo_uo_stage IS NULL AND min_uo_6h_ml_kg_h IS NULL"
                ).fetchone()[0]
                assert null_uo_stays >= 20

            # 2. Verify `aki_stage23_scr_only_7d` and `make28_in_hosp` exact composite identity
            endp_check = con.execute(
                f"""
                SELECT
                    SUM(aki_stage23_scr_only_7d),
                    SUM(make28_in_hosp),
                    COUNT(*) FILTER (
                        WHERE make28_in_hosp != GREATEST(death_in_hosp_28d, crrt_hosp_flag, last_scr_ge_2x_baseline_flag)
                    ),
                    COUNT(*) FILTER (
                        WHERE aki_stage23_scr_only_7d != CASE WHEN kdigo_scr_stage >= 2 THEN 1 ELSE 0 END
                    )
                FROM read_parquet('{wide_pq}')
                """
            ).fetchone()
            assert endp_check[0] >= 30, f"Expected Pure-SCr AKI Stage 2-3 cases in {db_label}"
            assert endp_check[1] >= 40, f"Expected MAKE28 cases in {db_label}"
            assert endp_check[2] == 0, "make28_in_hosp must equal GREATEST(death_in_hosp_28d, crrt_hosp_flag, last_scr_ge_2x_baseline_flag)"
            assert endp_check[3] == 0, "aki_stage23_scr_only_7d must strictly reflect kdigo_scr_stage >= 2"

            # 3. Zero NULLs in `baseline_lactate_imputed` and exact `lactate_missing_flag` correspondence
            lac_err = con.execute(
                f"""
                SELECT COUNT(*) FROM read_parquet('{wide_pq}')
                WHERE baseline_lactate_imputed IS NULL
                   OR (baseline_lactate_mmol_l IS NULL AND lactate_missing_flag != 1)
                   OR (baseline_lactate_mmol_l IS NOT NULL AND lactate_missing_flag != 0)
                """
            ).fetchone()[0]
            assert lac_err == 0

            # 4. Verify RPP = MAP - CVP in `cvp_subcohort_72h.parquet`
            rpp_stats = con.execute(
                f"""
                SELECT
                    COUNT(*),
                    COUNT(DISTINCT cohort_stay_id),
                    COUNT(*) FILTER (WHERE map_mmhg IS NULL OR cvp_mmhg IS NULL),
                    COUNT(*) FILTER (WHERE ABS(rpp_mmhg - (map_mmhg - cvp_mmhg)) > 0.05)
                FROM read_parquet('{cvp_pq}')
                """
            ).fetchone()
            assert rpp_stats[0] >= 500
            assert rpp_stats[1] >= 100
            assert rpp_stats[2] == 0
            assert rpp_stats[3] == 0
    finally:
        con.close()


def test_tte_atorvastatin_48h_exposure_safety_and_ncos(mock_pipeline_result: dict[str, object]) -> None:
    """Verify `04_tte_drug_exposure.sql` schema parity, 48h hourly panel, safety labs, & 2 NCOs."""
    m_dir = Path(mock_pipeline_result["mimic_dir"])  # type: ignore[arg-type]
    e_dir = Path(mock_pipeline_result["eicu_dir"])  # type: ignore[arg-type]

    m_tte_c = m_dir / "tte_cohort.parquet"
    e_tte_c = e_dir / "tte_cohort.parquet"
    m_tte_h = m_dir / "tte_statin_hourly_48h.parquet"
    e_tte_h = e_dir / "tte_statin_hourly_48h.parquet"

    for p in (m_tte_c, e_tte_c, m_tte_h, e_tte_h):
        assert p.is_file(), f"Missing TTE parquet output: {p}"

    con = duckdb.connect(":memory:")
    try:
        # Exact schema parity across MIMIC-IV and eICU-CRD for both TTE tables
        mc_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{m_tte_c}')").fetchall()]
        ec_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{e_tte_c}')").fetchall()]
        assert mc_cols == ec_cols

        mh_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{m_tte_h}')").fetchall()]
        eh_cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet('{e_tte_h}')").fetchall()]
        assert mh_cols == eh_cols

        for tte_c, tte_h in ((m_tte_c, m_tte_h), (e_tte_c, e_tte_h)):
            agg = con.execute(
                f"""
                SELECT
                    SUM(pre_icu_any_statin_flag),
                    SUM(atorva_48h_flag),
                    SUM(atorva_high_intensity_48h_flag),
                    SUM(new_initiator_atorva_48h_flag),
                    SUM(simva_48h_flag),
                    SUM(statin_safety_contraindication_flag),
                    COUNT(baseline_ldl_mg_dl),
                    SUM(nco_uti_flag),
                    SUM(nco_pressure_ulcer_flag),
                    COUNT(*) FILTER (WHERE atorva_48h_flag = 1 AND (first_atorva_hr_48h < 0 OR first_atorva_hr_48h >= 48))
                FROM read_parquet('{tte_c}')
                """
            ).fetchone()
            assert agg[0] >= 40, "Expected pre-ICU/home statin exposures"
            assert agg[1] >= 120, "Expected 48h Atorvastatin exposures"
            assert agg[2] >= 60, "Expected >=40mg high-intensity Atorvastatin exposures"
            assert agg[3] >= 80, "Expected new-initiator Atorvastatin exposures"
            assert agg[4] >= 25, "Expected Simvastatin class-effect exposures"
            assert agg[5] >= 10, "Expected hepatic/CK safety contraindication cases"
            assert agg[6] >= 200, "Expected baseline LDL lipid measurements"
            assert agg[7] >= 25 and agg[8] >= 20, "Expected both NCOs (UTI & Pressure Ulcer) populated"
            assert agg[9] == 0, "48h Atorvastatin initiation hour must lie in [0, 48)"

            # Verify hourly panel monotonicity (`atorva_cum_initiated` never transitions `1 -> 0`)
            non_mono = con.execute(
                f"""
                WITH lagged AS (
                    SELECT
                        cohort_stay_id,
                        hour_idx,
                        atorva_cum_initiated,
                        LAG(atorva_cum_initiated, 1, 0) OVER (PARTITION BY cohort_stay_id ORDER BY hour_idx) AS prev_cum
                    FROM read_parquet('{tte_h}')
                )
                SELECT COUNT(*) FROM lagged WHERE atorva_cum_initiated < prev_cum
                """
            ).fetchone()[0]
            assert non_mono == 0, "Cumulative hourly TTE treatment indicator must be monotonically non-decreasing"
    finally:
        con.close()


def test_phase8_confounders_time_to_make28_and_statin_intensity(mock_pipeline_result: dict[str, object]) -> None:
    """Phase 8: enteral route (statin-excluded), invasive MV overlap, ACS/Charlson, MAKE-28 timing, intensity."""
    m_dir = Path(mock_pipeline_result["mimic_dir"])  # type: ignore[arg-type]
    e_dir = Path(mock_pipeline_result["eicu_dir"])  # type: ignore[arg-type]
    mock_mimic = REPO_ROOT / "data" / "mock" / "mimic"

    con = duckdb.connect(":memory:")
    try:
        for tte_c in (m_dir / "tte_cohort.parquet", e_dir / "tte_cohort.parquet"):
            agg = con.execute(
                f"""
                SELECT
                    COUNT(*),
                    COUNT(*) FILTER (WHERE enteral_route_48h_flag NOT IN (0, 1)
                                        OR mech_vent_48h_flag NOT IN (0, 1)
                                        OR acs_ami_flag NOT IN (0, 1)
                                        OR first_statin_high_intensity_flag NOT IN (0, 1)),
                    COUNT(*) FILTER (WHERE charlson_proxy < 0 OR charlson_proxy > 15),
                    SUM(enteral_route_48h_flag), SUM(mech_vent_48h_flag), SUM(acs_ami_flag),
                    COUNT(*) FILTER (WHERE make28_event_flag != make28_in_hosp),
                    COUNT(*) FILTER (WHERE time_to_make28_hr IS NULL OR time_to_make28_hr <= 0 OR time_to_make28_hr > 672.0),
                    COUNT(*) FILTER (WHERE enteral_route_48h_flag = 1
                                       AND (first_enteral_hr_48h < 0 OR first_enteral_hr_48h >= 48)),
                    COUNT(*) FILTER (WHERE mech_vent_48h_flag = 1 AND (mech_vent_onset_hr < 0 OR mech_vent_onset_hr >= 48)),
                    COUNT(*) FILTER (WHERE any_statin_48h_flag = 1 AND first_statin_subtype_48h IS NULL),
                    COUNT(*) FILTER (WHERE first_statin_high_intensity_flag = 1
                                       AND NOT ((first_statin_subtype_48h = 'atorvastatin' AND first_statin_dose_mg_48h >= 40)
                                             OR (first_statin_subtype_48h = 'rosuvastatin' AND first_statin_dose_mg_48h >= 20))),
                    SUM(first_statin_high_intensity_flag),
                    COUNT(*) FILTER (WHERE any_statin_48h_flag = 1 AND first_statin_high_intensity_flag = 0)
                FROM read_parquet('{tte_c}')
                """
            ).fetchone()
            n = agg[0]
            assert agg[1] == 0, "Phase 8 binary flags must be strictly 0/1"
            assert agg[2] == 0, "charlson_proxy must lie within [0, 15]"
            assert 0.55 * n <= agg[3] < n, "Enteral-capable flag must vary (most but not all stays)"
            assert agg[4] >= 20 and agg[5] >= 20, "Expected invasive MV and ACS/AMI cases"
            assert agg[6] == 0, "make28_event_flag must equal make28_in_hosp exactly"
            assert agg[7] == 0, "time_to_make28_hr must lie within (0, 672]"
            assert agg[8] == 0 and agg[9] == 0, "Enteral/MV onset hours must lie within [0, 48)"
            assert agg[10] == 0, "Every 48h statin initiator must carry a first-statin molecule"
            assert agg[11] == 0, "High-intensity definition must be atorva >= 40 mg or rosuva >= 20 mg"
            assert agg[12] >= 20 and agg[13] >= 20, "Active comparator arms must both be populated"

        # Exact rule replication on synthetic MIMIC source tables (mock only):
        #   (a) enteral = non-statin enteral-route prescription started in [0, 48h)
        #   (b) invasive MV = procedureevents 225792 interval overlapping [0, 48h)
        exp = con.execute(
            f"""
            WITH icu AS (
                SELECT stay_id, hadm_id, subject_id, CAST(intime AS TIMESTAMP) AS intime
                FROM read_csv_auto('{mock_mimic / "icu" / "icustays.csv.gz"}')
            ),
            rx AS (
                SELECT DISTINCT i.stay_id
                FROM read_csv_auto('{mock_mimic / "hosp" / "prescriptions.csv.gz"}', all_varchar = true) r
                JOIN icu i ON CAST(r.hadm_id AS BIGINT) = i.hadm_id AND CAST(r.subject_id AS BIGINT) = i.subject_id
                WHERE UPPER(TRIM(r.route)) IN ('PO', 'NG', 'OG', 'PO/NG', 'ORAL')
                  AND LOWER(r.drug) NOT LIKE '%statin%'
                  AND CAST(r.starttime AS TIMESTAMP) >= i.intime
                  AND CAST(r.starttime AS TIMESTAMP) < i.intime + INTERVAL 48 HOUR
            ),
            mv AS (
                SELECT DISTINCT i.stay_id
                FROM read_csv_auto('{mock_mimic / "icu" / "procedureevents.csv.gz"}') p
                JOIN icu i ON p.stay_id = i.stay_id
                WHERE p.itemid = 225792
                  AND CAST(p.starttime AS TIMESTAMP) < i.intime + INTERVAL 48 HOUR
                  AND CAST(p.endtime AS TIMESTAMP) > i.intime
            ),
            t AS (SELECT * FROM read_parquet('{m_dir / "tte_cohort.parquet"}'))
            SELECT
                COUNT(*) FILTER (WHERE t.enteral_route_48h_flag != CASE WHEN rx.stay_id IS NULL THEN 0 ELSE 1 END),
                COUNT(*) FILTER (WHERE t.mech_vent_48h_flag != CASE WHEN mv.stay_id IS NULL THEN 0 ELSE 1 END),
                COUNT(*) FILTER (WHERE t.atorva_48h_flag = 1 AND t.enteral_route_48h_flag = 0)
            FROM t
            LEFT JOIN rx ON t.cohort_stay_id = rx.stay_id
            LEFT JOIN mv ON t.cohort_stay_id = mv.stay_id
            """
        ).fetchone()
        assert exp[0] == 0, "MIMIC enteral flag must replicate the statin-excluded enteral-route rule exactly"
        assert exp[1] == 0, "MIMIC invasive MV flag must replicate the 225792 [0, 48h) overlap rule exactly"
        assert exp[2] >= 1, "Statin orders alone must NOT define enteral capability (some PO-statin users lack other enteral meds)"
    finally:
        con.close()


def test_exact_eicu_vis_unit_mixing_and_loop_diuretic_equivalence(tmp_path: Path) -> None:
    """Analytical unit test proving `mcg/kg/min`, `mcg/min`, and `ml/hr` yield identical VIS = 10.0."""
    eicu_dir = tmp_path / "eicu"
    mimic_hosp = tmp_path / "mimic" / "hosp"
    mimic_icu = tmp_path / "mimic" / "icu"
    eicu_dir.mkdir(parents=True)
    mimic_hosp.mkdir(parents=True)
    mimic_icu.mkdir(parents=True)

    for sub, src_sub in ((mimic_hosp, REPO_ROOT / "data/mock/mimic/hosp"), (mimic_icu, REPO_ROOT / "data/mock/mimic/icu")):
        for f in src_sub.iterdir():
            if f.is_file():
                (sub / f.name).symlink_to(f)

    pids = [890000 + i for i in range(12)]
    pd.DataFrame(
        [
            {
                "patientunitstayid": pid, "patienthealthsystemstayid": pid + 1000,
                "gender": "Male", "age": "68", "ethnicity": "Caucasian", "hospitalid": 1, "wardid": 1,
                "apacheadmissiondx": "Congestive heart failure", "admissionheight": 175.0,
                "hospitaladmittime24": "08:00:00", "hospitaladmitoffset": -120, "hospitaladmitsource": "ED",
                "hospitaldischargeyear": 2015, "hospitaldischargetime24": "12:00:00", "hospitaldischargeoffset": 7200,
                "hospitaldischargelocation": "Home", "hospitaldischargestatus": "Alive", "unittype": "CCU",
                "unitadmittime24": "10:00:00", "unitadmitsource": "ED", "unitvisitnumber": 1, "unitstaytype": "admit",
                "admissionweight": 80.0, "dischargeweight": 78.0, "unitdischargetime24": "10:00:00",
                "unitdischargeoffset": 4320, "unitdischargelocation": "Floor", "unitdischargestatus": "Alive",
                "uniquepid": f"TEST-{pid}",
            }
            for pid in pids
        ]
    ).to_csv(eicu_dir / "patient.csv.gz", index=False, compression="gzip")

    pd.DataFrame(
        [
            {
                "diagnosisid": idx + 1, "patientunitstayid": pid, "activeupondischarge": True,
                "diagnosisoffset": 30, "diagnosisstring": "cardiovascular|ventricular dysfunction|congestive heart failure",
                "icd9code": "428.23, I50.23", "diagnosispriority": "Primary",
            }
            for idx, pid in enumerate(pids)
        ]
    ).to_csv(eicu_dir / "diagnosis.csv.gz", index=False, compression="gzip")

    for empty_name, cols in (
        ("admissionDx", ["admissiondxid", "patientunitstayid", "admitdxenteredoffset", "admitdxpath", "admitdxname", "admitdxtext"]),
        ("pastHistory", ["pasthistoryid", "patientunitstayid", "pasthistoryoffset", "pasthistoryenteredoffset", "pasthistorynotetype", "pasthistorypath", "pasthistoryvalue", "pasthistoryvaluetext"]),
        ("vitalAperiodic", ["vitalaperiodicid", "patientunitstayid", "observationoffset", "noninvasivesystolic", "noninvasivediastolic", "noninvasivemean", "paop", "cardiacoutput", "cardiacinput", "svr", "svri", "pvr", "pvri"]),
        ("nurseCharting", ["nursingchartid", "patientunitstayid", "nursingchartoffset", "nursingchartentryoffset", "nursingchartcelltypecat", "nursingchartcelltypevallabel", "nursingchartcelltypevalname", "nursingchartvalue"]),
        ("respiratoryCharting", ["respchartid", "patientunitstayid", "respchartoffset", "respchartentryoffset", "respcharttypecat", "respchartvaluelabel", "respchartvalue"]),
        ("apacheApsVar", ["apacheapsvarid", "patientunitstayid", "intubated", "vent", "dialysis", "eyes", "motor", "verbal", "meds", "urine", "wbc", "temperature", "respiratoryrate", "sodium", "heartrate", "meanbp", "ph", "hematocrit", "creatinine", "albumin", "pao2", "pco2", "bun", "glucose", "bilirubin", "fio2"]),
        ("treatment", ["treatmentid", "patientunitstayid", "treatmentoffset", "treatmentstring", "activeupondischarge"]),
    ):
        pd.DataFrame(columns=cols).to_csv(eicu_dir / f"{empty_name}.csv.gz", index=False, compression="gzip")

    pd.DataFrame(
        [
            {"labid": idx * 3 + 1, "patientunitstayid": pid, "labresultoffset": -60, "labtypeid": 3, "labname": "creatinine", "labresult": 1.0, "labresulttext": "1.0", "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL", "labresultrevisedoffset": -50}
            for idx, pid in enumerate(pids[:10])
        ]
        + [
            {"labid": idx * 3 + 2, "patientunitstayid": pid, "labresultoffset": 360, "labtypeid": 3, "labname": "creatinine", "labresult": 1.4, "labresulttext": "1.4", "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL", "labresultrevisedoffset": 370}
            for idx, pid in enumerate(pids[:10])
        ]
        + [
            # pids[10]: NO pre-ICU or <=6h SCr; first SCr at +480m (+8h, 1.5) and lower SCr at +1080m (+18h, 0.9) -> baseline MUST be 1.5 ('first_icu_24h'), NOT min 0.9!
            {"labid": 901, "patientunitstayid": pids[10], "labresultoffset": 480, "labtypeid": 3, "labname": "creatinine", "labresult": 1.5, "labresulttext": "1.5", "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL", "labresultrevisedoffset": 485},
            {"labid": 902, "patientunitstayid": pids[10], "labresultoffset": 1080, "labtypeid": 3, "labname": "creatinine", "labresult": 0.9, "labresulttext": "0.9", "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL", "labresultrevisedoffset": 1085},
            # pids[11]: ONLY post-24h SCr at +2880m (1.6) -> baseline MUST be NULL ('missing_first_24h'), NEVER future fallback!
            {"labid": 903, "patientunitstayid": pids[11], "labresultoffset": 2880, "labtypeid": 3, "labname": "creatinine", "labresult": 1.6, "labresulttext": "1.6", "labmeasurenamesystem": "mg/dL", "labmeasurenameinterface": "mg/dL", "labresultrevisedoffset": 2885},
        ]
    ).to_csv(eicu_dir / "lab.csv.gz", index=False, compression="gzip")

    pd.DataFrame(
        [
            {"vitalperiodicid": idx + 1, "patientunitstayid": pid, "observationoffset": 120, "temperature": "36.8", "sao2": 98, "heartrate": 80, "respiration": 18, "cvp": 12, "etco2": "", "systemicsystolic": 115, "systemicdiastolic": 65, "systemicmean": 78, "pasystolic": "", "padiastolic": "", "pamean": "", "st1": None, "st2": None, "st3": None, "icp": ""}
            for idx, pid in enumerate(pids)
        ]
    ).to_csv(eicu_dir / "vitalPeriodic.csv.gz", index=False, compression="gzip")

    pd.DataFrame(
        [
            {"intakeoutputid": idx + 1, "patientunitstayid": pid, "intakeoutputoffset": 180, "intaketotal": 500.0, "outputtotal": 900.0, "dialysistotal": 0.0, "nettotal": -400.0, "intakeoutputentryoffset": 185, "cellpath": "flowsheets|Output (ml)|Urine", "celllabel": "Urine", "cellvaluenumeric": 900.0, "cellvaluetext": "900"}
            for idx, pid in enumerate(pids)
        ]
    ).to_csv(eicu_dir / "intakeOutput.csv.gz", index=False, compression="gzip")

    inf_rows = []
    inf_id = 1
    for pid in pids:
        for off, dname, drate, damt, vol in (
            (60, "Norepinephrine (mcg/kg/min)", "0.10", 4.0, 250.0),
            (780, "Norepinephrine (mcg/min)", "8.0", 4.0, 250.0),
            (1500, "Norepinephrine (ml/hr)", "30.0", 4.0, 250.0),
            (1510, "Norepinephrine (ml/hr)", "OFF", 4.0, 250.0),
            # Window 4 (2880-3599m): unconfirmed `ml/hr` & unlabeled `drugrate` MUST evaluate to NULL (never 4500!)
            (2950, "Norepinephrine (ml/hr)", "45.0", None, None),
            (2960, "Vasopressin (ml/hr)", "6.0", None, None),
            (2970, "Norepinephrine", "28.0", None, None),
            # Window 5 (3600-4320m): Phenylephrine 0.50 mcg/kg/min -> VIS = 10 * 0.50 = 5.0
            (3700, "Phenylephrine (mcg/kg/min)", "0.50", 40.0, 250.0),
        ):
            inf_rows.append(
                {
                    "infusiondrugid": inf_id, "patientunitstayid": pid, "infusionoffset": off,
                    "drugname": dname, "drugrate": drate, "infusionrate": 30.0,
                    "drugamount": damt, "volumeoffluid": vol, "patientweight": 80.0,
                }
            )
            inf_id += 1
    pd.DataFrame(inf_rows).to_csv(eicu_dir / "infusionDrug.csv.gz", index=False, compression="gzip")

    med_rows = []
    med_id = 1
    for pid in pids:
        for st_m, dname, dose_s in ((60, "TORSEMIDE 20 MG PO TAB", "20 mg"), (90, "FUROSEMIDE 40 MG PO TAB", "40 mg")):
            med_rows.append(
                {
                    "medicationid": med_id, "patientunitstayid": pid, "drugorderoffset": 30, "drugstartoffset": st_m,
                    "drugivadmixture": False, "drugordercancelled": False, "drugname": dname,
                    "drughiclseqno": 1, "dosage": dose_s, "routeadmin": "PO", "frequency": "DAILY",
                    "loadingdose": "", "prn": False, "drugstopoffset": 150, "gtc": 41,
                }
            )
            med_id += 1
    pd.DataFrame(med_rows).to_csv(eicu_dir / "medication.csv.gz", index=False, compression="gzip")

    env_tmp = tmp_path / ".env.unit"
    env_tmp.write_text(f"DATA_BACKEND=duckdb\nMIMIC_DIR={tmp_path / 'mimic'}\nEICU_DIR={eicu_dir}\n", encoding="utf-8")

    run_extraction_pipeline(
        mode="mock", env_file=env_tmp, processed_root=tmp_path / "proc", qc_output=tmp_path / "qc_unit.json"
    )

    con = duckdb.connect(":memory:")
    try:
        rows = con.execute(
            f"""
            SELECT window_idx, vis_score, furosemide_eq_mg, diuretic_efficiency_ml_per_40mg, scr_slope_12h, net_fluid_balance_ml, urine_output_ml
            FROM read_parquet('{tmp_path / 'proc/mock/eicu/timeseries_72h_long.parquet'}')
            WHERE cohort_stay_id = 890000 ORDER BY window_idx
            """
        ).fetchall()
        bscr_rows = con.execute(
            f"""
            SELECT cohort_stay_id, baseline_scr_mg_dl, baseline_scr_source
            FROM read_parquet('{tmp_path / 'proc/mock/eicu/cohort_wide.parquet'}')
            WHERE cohort_stay_id IN ({pids[0]}, {pids[10]}, {pids[11]})
            ORDER BY cohort_stay_id
            """
        ).fetchall()
    finally:
        con.close()

    bscr_map = {r[0]: (r[1], r[2]) for r in bscr_rows}
    assert bscr_map[pids[0]] == (pytest.approx(1.0), "pre_icu_7d")
    assert bscr_map[pids[10]] == (pytest.approx(1.5), "first_icu_24h")
    assert bscr_map[pids[11]][0] is None and bscr_map[pids[11]][1] == "missing_first_24h"

    by_win = {r[0]: r for r in rows}
    assert by_win[0][1] == pytest.approx(10.0)
    assert by_win[1][1] == pytest.approx(10.0)
    assert by_win[2][1] == pytest.approx(10.0)
    assert by_win[3][1] == pytest.approx(0.0)
    # Window 4 had ONLY unconfirmed mL/hr & unlabeled rows -> vis_score is strictly NULL (NOT 4500!)
    assert by_win[4][1] is None
    # Window 5 had Phenylephrine 0.50 mcg/kg/min -> VIS = 5.0
    assert by_win[5][1] == pytest.approx(5.0)
    assert by_win[0][2] == pytest.approx(60.0)
    assert by_win[0][3] == pytest.approx(600.0)
    assert by_win[0][4] == pytest.approx(0.4)
    assert by_win[0][5] == pytest.approx(-400.0)
    # Window 1 had zero intakeOutput rows -> both net_fluid_balance_ml and urine_output_ml are strictly NULL!
    assert by_win[1][5] is None
    assert by_win[1][6] is None
    assert by_win[3][3] is None


def test_qc_privacy_redlines_and_small_cell_masking(mock_pipeline_result: dict[str, object]) -> None:
    """Ensure `qc_summary.json` omits extrema & raw IDs, masks `1 <= N < 10`, and passes unit checks."""
    qc_path = Path(mock_pipeline_result["qc_path"])  # type: ignore[arg-type]
    raw_text = qc_path.read_text(encoding="utf-8")
    qc_obj = json.loads(raw_text)

    for forbidden in ('"min"', '"max"', '"subject_id"', '"hadm_id"', '"patientunitstayid"', '"uniquepid"', '"hospitalid"'):
        assert forbidden not in raw_text

    assert not re.search(r"\b9[023]00\d{4}\b", raw_text)
    assert not re.search(r"\b8[01]00\d{3}\b", raw_text)

    for check_name, check_payload in qc_obj["unit_plausibility_checks"].items():
        assert check_payload["status"] == "PASS", f"Unit plausibility failed for {check_name}: {check_payload}"

    vis_chk = qc_obj["unit_plausibility_checks"]["win12h_vis_score"]
    assert float(vis_chk["mimic_nonzero_mean"]) < 30.0 and float(vis_chk["mimic_nonzero_p95"]) < 150.0
    assert float(vis_chk["eicu_nonzero_mean"]) < 30.0 and float(vis_chk["eicu_nonzero_p95"]) < 150.0

    assert _mask_count(0) == 0
    assert _mask_count(1) == "<10"
    assert _mask_count(9) == "<10"
    assert _mask_count(10) == 10
