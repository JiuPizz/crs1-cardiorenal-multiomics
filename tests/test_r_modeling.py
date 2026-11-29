"""End-to-end verification suite for CRS-1 3-Tier Trajectory Ladder (`01_trajectory_lcmm.R`),
early-CRRT trajectory sensitivity, and 72-Hour Landmark Analysis (`02_competing_risk.R`)."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import shutil
import subprocess

import duckdb
import pytest

from src.python.generate_mock_data import generate_all_mock_data
from src.python.run_extraction import run_extraction_pipeline

REPO_ROOT = Path(__file__).resolve().parents[1]
_LOCAL_RSCRIPT = REPO_ROOT / ".r-env" / "bin" / "Rscript"
RSCRIPT_BIN = _LOCAL_RSCRIPT if _LOCAL_RSCRIPT.is_file() else Path(shutil.which("Rscript") or "Rscript")


@pytest.fixture(scope="module")
def r_mock_modeling_outputs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, object]:
    """Run mock generation + extraction + `01_trajectory_lcmm.R` + `02_competing_risk.R` in isolated agg dir."""
    assert RSCRIPT_BIN.is_file(), f"Standalone Rscript not found at {RSCRIPT_BIN}"

    agg_dir = tmp_path_factory.mktemp("mock_r_aggregates")
    generate_all_mock_data(
        mock_root=REPO_ROOT / "data" / "mock",
        summary_output=agg_dir / "mock_cohort_summary.json",
        n_per_db=300,
        seed=20261125,
    )
    proc_root = REPO_ROOT / "data" / "processed"
    run_extraction_pipeline(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        processed_root=proc_root,
        qc_output=agg_dir / "qc_summary.mock.json",
    )

    res_lcmm = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode",
            "mock",
            "--processed-root",
            str(proc_root),
            "--aggregates-dir",
            str(agg_dir),
            "--n-starts",
            "2",
            "--gs-maxiter",
            "10",
            "--maxiter",
            "55",
            "--threads",
            "1",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_lcmm.returncode == 0, (
        f"01_trajectory_lcmm.R failed:\nSTDOUT:\n{res_lcmm.stdout}\nSTDERR:\n{res_lcmm.stderr}"
    )

    res_fg = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "02_competing_risk.R"),
            "--mode",
            "mock",
            "--processed-root",
            str(proc_root),
            "--aggregates-dir",
            str(agg_dir),
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_fg.returncode == 0, (
        f"02_competing_risk.R failed:\nSTDOUT:\n{res_fg.stdout}\nSTDERR:\n{res_fg.stderr}"
    )

    return {
        "proc_root": proc_root,
        "agg_dir": agg_dir,
        "stdout_combined": res_lcmm.stdout + "\n" + res_fg.stdout,
    }


def test_lcmm_diagnostics_and_early_crrt_sensitivity(r_mock_modeling_outputs: dict[str, object]) -> None:
    """Verify `lcmm_diagnostics.json`, `cohort_with_traj.parquet`, and 0-72h CRRT exclusion sensitivity."""
    agg_dir = Path(r_mock_modeling_outputs["agg_dir"])  # type: ignore[arg-type]
    proc_root = Path(r_mock_modeling_outputs["proc_root"])  # type: ignore[arg-type]

    diag_json = agg_dir / "lcmm_diagnostics.json"
    lm_sens_json = agg_dir / "landmark_and_sensitivity_summary.json"
    mimic_traj_pq = proc_root / "mock" / "mimic" / "cohort_with_traj.parquet"
    eicu_traj_pq = proc_root / "mock" / "eicu" / "cohort_with_traj.parquet"

    for p in (diag_json, lm_sens_json, mimic_traj_pq, eicu_traj_pq):
        assert p.is_file() and p.stat().st_size > 200, f"Missing expected output: {p}"

    diag_raw = diag_json.read_text(encoding="utf-8")
    diag_obj = json.loads(diag_raw)
    assert diag_obj["final_selection"]["status"] == "SUCCESS"
    assert diag_obj["consort_trajectory_reconciliation"]["mimic_iv"]["trajectory_evaluable_n"] == 240
    assert diag_obj["consort_trajectory_reconciliation"]["eicu_crd"]["trajectory_evaluable_n"] == 228
    for forbidden_key in ('"min":', '"max":', '"subject_id"', '"patientunitstayid"', '"cohort_stay_id"', '"hospitalid"'):
        assert forbidden_key not in diag_raw

    # Verify explicit Discovery-Left / Validation-Right facet ordering in `01_trajectory_lcmm.R` & `02_competing_risk.R`
    r01_src = (REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R").read_text(encoding="utf-8")
    r02_src = (REPO_ROOT / "src" / "r" / "02_competing_risk.R").read_text(encoding="utf-8")
    assert 'factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Qualified Hospitals)"))' in r01_src
    assert 'factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Qualified Hospitals)"))' in r02_src
    assert 'factor(cohort, levels = c("MIMIC-IV (72h Landmark)", "eICU-CRD (72h Landmark, 190 Hospitals)"))' in r02_src

    # Verify 0-72h early-CRRT exclusion & eICU within-cohort Z-standardization sensitivity
    lm_sens_obj = json.loads(lm_sens_json.read_text(encoding="utf-8"))
    sens = lm_sens_obj["no_early_crrt_trajectory_sensitivity"]
    assert sens["status"] == "SUCCESS"
    assert float(sens["mimic_iv_discovery"]["overall_agreement_pct"]) >= 70.0
    assert float(sens["mimic_iv_discovery"]["class3_or_high_risk_stability"]["jaccard_overlap_pct"]) >= 50.0
    assert "cohen_kappa_quadratic_weighted" in sens["mimic_iv_discovery"]
    assert "eicu_crd_external" in sens

    wz_sens = lm_sens_obj["eicu_within_cohort_z_sensitivity"]
    assert wz_sens["status"] == "SUCCESS"
    assert float(wz_sens["all_qualified_hospitals_within_cohort_z"]["overall_agreement_pct"]) >= 60.0
    assert "cohen_kappa_unweighted" in wz_sens["all_qualified_hospitals_within_cohort_z"]
    assert wz_sens["high_fluid_completeness_hospitals_within_cohort_z"] is not None

    con = duckdb.connect(":memory:")
    try:
        m_cnt = con.execute(f"SELECT COUNT(*), COUNT(DISTINCT traj_class) FROM read_parquet('{mimic_traj_pq}')").fetchone()
        e_cnt = con.execute(f"SELECT COUNT(*), COUNT(DISTINCT traj_class) FROM read_parquet('{eicu_traj_pq}')").fetchone()
        assert m_cnt[0] == 240 and m_cnt[1] >= 2
        assert e_cnt[0] == 228 and e_cnt[1] >= 2
    finally:
        con.close()


def test_landmark_72h_crrt_cox_and_make28_models(r_mock_modeling_outputs: dict[str, object]) -> None:
    """Verify 72h Landmark Fine-Gray (post-72h CRRT), Cox (28d death), & Modified Poisson/Logistic (MAKE28)."""
    agg_dir = Path(r_mock_modeling_outputs["agg_dir"])  # type: ignore[arg-type]

    lm_csv = agg_dir / "landmark_72h_outcomes.csv"
    lm_cif_csv = agg_dir / "landmark_72h_cif_grid.csv"
    lm_pdf = agg_dir / "fig3_landmark72h_cif.pdf"
    lm_sens_json = agg_dir / "landmark_and_sensitivity_summary.json"

    for p in (lm_csv, lm_cif_csv, lm_pdf, lm_sens_json):
        assert p.is_file() and p.stat().st_size > 150, f"Missing 72h Landmark artifact: {p}"

    with lm_csv.open(encoding="utf-8") as fh:
        lm_rows = list(csv.DictReader(fh))

    # Verify all 4 multivariable adjusted Landmark model families exist and converged
    for model_type, expected_measure in (
        ("Landmark_Adjusted_FineGray", "sHR"),
        ("Landmark_Adjusted_Cox", "HR"),
        ("Landmark_Adjusted_ModifiedPoisson", "RR"),
        ("Landmark_Adjusted_Logistic", "OR"),
    ):
        sub = [r for r in lm_rows if r["model_type"] == model_type]
        assert len(sub) >= 4, f"Missing rows for {model_type}"
        assert all(r["effect_measure"] == expected_measure for r in sub)
        assert all(r["converged"].upper() == "TRUE" for r in sub), f"Non-convergence in {model_type}: {sub}"

    lm_json = json.loads(lm_sens_json.read_text(encoding="utf-8"))
    assert lm_json["landmark_72h_analysis"]["landmark_time_zero_hr"] == 72.0
    assert "mimic_iv_flow" in lm_json["landmark_72h_analysis"]
    assert "eicu_crd_190hosp_flow" in lm_json["landmark_72h_analysis"]

    # Phase 18: Verify Established AKI (0-24h) subgroup sensitivity & Table 1 baseline SCr source / KDIGO Stage 0-3
    assert any(r["model_type"].startswith("Sens_EstablishedAKI24h_") for r in lm_rows)
    shr_txt = (agg_dir / "competing_risk_shr.csv").read_text(encoding="utf-8")
    assert "Sens_EstablishedAKI24h" in shr_txt
    t1_txt = (agg_dir / "table1_by_trajectory.csv").read_text(encoding="utf-8")
    assert "Baseline SCr source:" in t1_txt
    assert "Baseline SCr missing / unclassified (0-24h), n (%)" in t1_txt
    assert "KDIGO AKI Stage 0 (no 7d AKI)" in t1_txt and "KDIGO AKI Stage 3 (7d)" in t1_txt


def test_tier2_and_tier3_fallback_and_privacy_redlines(
    r_mock_modeling_outputs: dict[str, object], tmp_path: Path
) -> None:
    """Verify Tier 2 (MAP covariate in Landmark & Full-Period), Tier 3 (`gbmt`), and zero ID leakage."""
    agg_dir = Path(r_mock_modeling_outputs["agg_dir"])  # type: ignore[arg-type]
    src_proc = Path(r_mock_modeling_outputs["proc_root"]) / "mock"  # type: ignore[arg-type]
    stdout_text = str(r_mock_modeling_outputs["stdout_combined"])

    # Privacy checks across all generated aggregate files
    for fname in (
        "lcmm_diagnostics.json",
        "lcmm_model_selection.csv",
        "lcmm_trajectory_curves_summary.csv",
        "cvp_rpp_subcohort_validation.csv",
        "lcmm_summary.json",
        "table1_by_trajectory.csv",
        "competing_risk_shr.csv",
        "cif_fixed_grid.csv",
        "competing_risk_summary.json",
        "landmark_72h_outcomes.csv",
        "landmark_72h_cif_grid.csv",
        "landmark_and_sensitivity_summary.json",
    ):
        content = (agg_dir / fname).read_text(encoding="utf-8")
        for forbidden_col in ("cohort_stay_id", "subject_id", "patientunitstayid", "uniquepid", "hospitalid"):
            assert forbidden_col not in content, f"Forbidden ID column '{forbidden_col}' in {fname}"
        assert not re.search(r"\b9[023]00\d{4}\b", content)
        assert not re.search(r"\b8[01]00\d{3}\b", content)

    for json_fname in ("lcmm_diagnostics.json", "landmark_and_sensitivity_summary.json"):
        jtxt = (agg_dir / json_fname).read_text(encoding="utf-8")
        assert '"min":' not in jtxt and '"max":' not in jtxt

    assert not re.search(r"\b9[023]00\d{4}\b", stdout_text)
    assert not re.search(r"\b8[01]00\d{3}\b", stdout_text)

    # Verify Tier 2 (MAP covariate auto-injected into Landmark & Full-Period) & Tier 3 (`gbmt`)
    proc_t2 = tmp_path / "proc_t2"
    agg_t2 = tmp_path / "agg_t2"
    shutil.copytree(src_proc, proc_t2 / "mock")

    r2 = subprocess.run(
        [
            str(RSCRIPT_BIN), str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode", "mock", "--processed-root", str(proc_t2), "--aggregates-dir", str(agg_t2),
            "--force-tier", "2", "--n-starts", "1", "--gs-maxiter", "8", "--maxiter", "45",
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert r2.returncode == 0, f"Tier 2 failed:\n{r2.stdout}\n{r2.stderr}"

    fg2 = subprocess.run(
        [
            str(RSCRIPT_BIN), str(REPO_ROOT / "src" / "r" / "02_competing_risk.R"),
            "--mode", "mock", "--processed-root", str(proc_t2), "--aggregates-dir", str(agg_t2),
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert fg2.returncode == 0, f"Landmark on Tier 2 failed:\n{fg2.stdout}\n{fg2.stderr}"
    lm_t2_txt = (agg_t2 / "landmark_72h_outcomes.csv").read_text(encoding="utf-8")
    assert "map_72h_per_10mmhg" in lm_t2_txt

    proc_t3 = tmp_path / "proc_t3"
    agg_t3 = tmp_path / "agg_t3"
    shutil.copytree(src_proc, proc_t3 / "mock")

    r3 = subprocess.run(
        [
            str(RSCRIPT_BIN), str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode", "mock", "--processed-root", str(proc_t3), "--aggregates-dir", str(agg_t3),
            "--force-tier", "3", "--n-starts", "6", "--gs-maxiter", "20", "--maxiter", "150",
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert r3.returncode == 0, f"Tier 3 GBMT failed:\n{r3.stdout}\n{r3.stderr}"
    sens_t3 = json.loads((agg_t3 / "landmark_and_sensitivity_summary.json").read_text(encoding="utf-8"))
    assert sens_t3["no_early_crrt_trajectory_sensitivity"]["status"] == "SUCCESS"

    # Verify `--refresh-from-assigned` fast refresh & `<10` 6-case reconciliation masking
    shutil.copyfile(agg_dir / "qc_summary.mock.json", agg_t3 / "qc_summary.json")
    con = duckdb.connect(":memory:")
    try:
        e_traj_3 = proc_t3 / "mock" / "eicu" / "cohort_with_traj.parquet"
        con.execute(
            f"""
            COPY (
                SELECT * FROM read_parquet('{e_traj_3}')
                ORDER BY cohort_stay_id
                LIMIT 222
            ) TO '{e_traj_3}' (FORMAT PARQUET, COMPRESSION ZSTD)
            """
        )
    finally:
        con.close()

    r_ref = subprocess.run(
        [
            str(RSCRIPT_BIN), str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode", "mock", "--processed-root", str(proc_t3), "--aggregates-dir", str(agg_t3),
            "--refresh-from-assigned",
        ],
        cwd=REPO_ROOT, capture_output=True, text=True, check=False,
    )
    assert r_ref.returncode == 0, f"--refresh-from-assigned failed:\n{r_ref.stdout}\n{r_ref.stderr}"
    sum_ref = json.loads((agg_t3 / "lcmm_summary.json").read_text(encoding="utf-8"))
    diag_ref = json.loads((agg_t3 / "lcmm_diagnostics.json").read_text(encoding="utf-8"))
    qc_ref = json.loads((agg_t3 / "qc_summary.json").read_text(encoding="utf-8"))
    assert diag_ref["final_selection"]["status"] == "SUCCESS"
    for obj in (sum_ref, diag_ref, qc_ref):
        ec_rec = obj["consort_trajectory_reconciliation"]["eicu_crd"]
        assert ec_rec["eligible_cohort_wide_n"] == 228
        assert ec_rec["excluded_no_valid_72h_trajectory_window_n"] == "<10"
        assert ec_rec["trajectory_evaluable_n"] == 222
