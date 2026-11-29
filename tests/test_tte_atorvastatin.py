"""End-to-end verification suite for `src/r/03_tte_atorvastatin.R` (CCW TTE, HTE, `grf`, & 4 Sensitivities).

Runs strictly in `--mode mock` into isolated temporary directories so real-data
files in `outputs/aggregates/` remain untouched, verifying:
1. Stabilized IPCW (`[P01, P99]` truncated) covariate balance (`|SMD| < 0.10` across all
   baseline and repaired 48h time-varying covariates `MAP`, `SCr`, `VIS`) & Love Plot.
2. Dual-database primary CCW endpoints (`death_in_hosp_28d`, MIMIC `death_28d`/`death_90d`,
   `make28_in_hosp`, competing-risk `crrt_hosp`, `aki_stage23_scr_only_7d`).
3. Trajectory HTE (`P_interaction`), 72h Landmark CRRT-free Class 3 verification,
   and `grf::causal_forest` CATE quantile summaries (strictly zero scatter points).
4. Four reviewer-grade falsification & sensitivity suites (`nco_uti_flag`, `nco_pressure_ulcer_flag`,
   New-Initiators, Simvastatin / Any-Statin / High-Intensity Atorvastatin, and 142 eICU Hospitals).
5. Strict PhysioNet DUA redlines: zero patient/hospital IDs, zero `min`/`max` extrema, `<10` masking.
6. Phase 8: Enteral-Capable co-primary cohort, ACS/Charlson/MV confounders in the Love Plot,
   IPCW pooled-logistic MSM (bootstrap) for binary endpoints, counting-process MAKE-28 Cox,
   48h-landmark NCOs, active comparator (intensity), endpoint-direction consistency, and the
   repaired 2x2 HTE forest / 2-row-legend sensitivity figures.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import re
import shutil
import subprocess

import pytest

from src.python.generate_mock_data import generate_all_mock_data
from src.python.run_extraction import run_extraction_pipeline

REPO_ROOT = Path(__file__).resolve().parents[1]
_LOCAL_RSCRIPT = REPO_ROOT / ".r-env" / "bin" / "Rscript"
RSCRIPT_BIN = _LOCAL_RSCRIPT if _LOCAL_RSCRIPT.is_file() else Path(shutil.which("Rscript") or "Rscript")


@pytest.fixture(scope="module")
def tte_mock_outputs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, object]:
    """Generate mock data -> extract -> assign trajectories (`Tier 3` fast mock or `auto`) -> run `03_tte_atorvastatin.R`."""
    assert RSCRIPT_BIN.is_file(), f"Rscript not found at {RSCRIPT_BIN}"

    work_dir = tmp_path_factory.mktemp("tte_mock_suite")
    proc_root = work_dir / "processed"
    traj_agg_dir = work_dir / "agg_traj"
    tte_agg_dir = work_dir / "agg_tte"

    generate_all_mock_data(
        mock_root=REPO_ROOT / "data" / "mock",
        summary_output=work_dir / "mock_cohort_summary.json",
        n_per_db=300,
        seed=20261125,
    )
    run_extraction_pipeline(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        processed_root=proc_root,
        qc_output=work_dir / "qc_summary.mock.json",
    )

    res_traj = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode",
            "mock",
            "--processed-root",
            str(proc_root),
            "--aggregates-dir",
            str(traj_agg_dir),
            "--force-tier",
            "3",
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
    assert res_traj.returncode == 0, f"01_trajectory_lcmm.R failed:\n{res_traj.stdout}\n{res_traj.stderr}"

    res_tte = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "03_tte_atorvastatin.R"),
            "--mode",
            "mock",
            "--processed-root",
            str(proc_root),
            "--aggregates-dir",
            str(tte_agg_dir),
            "--threads",
            "1",
            "--num-trees",
            "800",
            "--bootstrap",
            "20",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_tte.returncode == 0, (
        f"03_tte_atorvastatin.R failed:\nSTDOUT:\n{res_tte.stdout}\nSTDERR:\n{res_tte.stderr}"
    )

    return {
        "tte_dir": tte_agg_dir,
        "stdout": res_tte.stdout,
    }


def test_ccw_ipcw_balance_and_primary_outcomes(tte_mock_outputs: dict[str, object]) -> None:
    """Verify Love Plot |SMD| < 0.10 across all baseline + 48h covariates and aligned primary endpoints."""
    tte_dir = Path(tte_mock_outputs["tte_dir"])  # type: ignore[arg-type]

    summary_json = json.loads((tte_dir / "tte_summary.json").read_text(encoding="utf-8"))
    m_diag = summary_json["ipcw_weight_and_balance_diagnostics"]["mimic_iv"]
    e_diag = summary_json["ipcw_weight_and_balance_diagnostics"]["eicu_crd"]

    assert m_diag["all_smd_lt_0_10"] is True, f"MIMIC IPCW SMD >= 0.10: {m_diag}"
    assert e_diag["all_smd_lt_0_10"] is True, f"eICU IPCW SMD >= 0.10: {e_diag}"
    assert float(m_diag["max_abs_smd_weighted"]) < 0.10
    assert float(e_diag["max_abs_smd_weighted"]) < 0.10

    with (tte_dir / "tte_love_plot_smd.csv").open(encoding="utf-8") as fh:
        love_rows = list(csv.DictReader(fh))
    cov_codes = {r["variable_code"] for r in love_rows}
    # Confirm repaired 48h time-varying covariates are explicitly balanced
    for req_cov in (
        "map_48h_last", "log_scr_48h_last", "asinh_vis_48h_max", "pre_statin", "lac_imp", "lac_miss",
        "acs_flag", "charlson", "mv_48h",
    ):
        assert req_cov in cov_codes, f"Missing covariate {req_cov} in Love Plot table"
    pops = {r["analysis_population"] for r in love_rows}
    assert pops == {"Full_TTE_Cohort", "Enteral_Capable_Cohort"}
    # Full cohorts: strict |SMD| < 0.10. Enteral-Capable mock strata hold only ~50 adherent controls,
    # so a small-sample tolerance applies in mock (real-data runs report `all_smd_lt_0_10` explicitly).
    for key in ("mimic_iv_enteral_capable", "eicu_crd_enteral_capable"):
        ent = summary_json["ipcw_weight_and_balance_diagnostics"][key]
        assert "all_smd_lt_0_10" in ent
        assert float(ent["max_abs_smd_weighted"]) < 0.20, f"{key} balance degraded: {ent}"

    with (tte_dir / "tte_primary_outcomes.csv").open(encoding="utf-8") as fh:
        prim_rows = list(csv.DictReader(fh))

    m_codes = {r["endpoint_code"] for r in prim_rows if "MIMIC-IV" in r["cohort"]}
    e_codes = {r["endpoint_code"] for r in prim_rows if "eICU-CRD" in r["cohort"]}
    assert {
        "death_in_hosp_28d",
        "death_28d_all_cause",
        "death_90d_all_cause",
        "make28_in_hosp",
        "crrt_hosp_competing",
        "aki_stage23_scr_only_7d",
    }.issubset(m_codes)
    assert {
        "death_in_hosp_28d",
        "make28_in_hosp",
        "crrt_hosp_competing",
        "aki_stage23_scr_only_7d",
    }.issubset(e_codes)
    assert all(r["converged"].upper() == "TRUE" for r in prim_rows)

    # Binary endpoints use the IPCW pooled-logistic MSM (bootstrap CIs) in BOTH co-primary cohorts
    for pop in ("Full_TTE_Cohort", "Enteral_Capable_Cohort"):
        for db in ("MIMIC-IV", "eICU-CRD"):
            msm = {
                r["endpoint_code"]: r for r in prim_rows
                if db in r["cohort"] and r["analysis_population"] == pop and r["model_method"] == "CCW_IPCW_PooledLogistic_MSM"
            }
            assert {"death_in_hosp_28d", "make28_in_hosp", "aki_stage23_scr_only_7d"} == set(msm), (db, pop, set(msm))
            for r in msm.values():
                assert r["effect_measure"] == "RR"
                assert float(r["ci_lower95"]) <= float(r["estimate"]) <= float(r["ci_upper95"])
                assert int(r["n_bootstrap_ok"]) >= 15
                assert abs(float(r["arr_pct"]) - (float(r["risk_arm0_pct"]) - float(r["risk_arm1_pct"]))) < 0.05

            # Phase 9: Alive-discharge competing-risk CIF sensitivity rows (`death_in_hosp_28d_cif` & `make28_in_hosp_cif`)
            cif = {
                r["endpoint_code"]: r for r in prim_rows
                if db in r["cohort"] and r["analysis_population"] == pop and r["model_method"] == "CCW_IPCW_CompetingDischarge_CIF"
            }
            assert {"death_in_hosp_28d_cif", "make28_in_hosp_cif"} == set(cif), (db, pop, set(cif))
            for c_code, m_code in (("death_in_hosp_28d_cif", "death_in_hosp_28d"), ("make28_in_hosp_cif", "make28_in_hosp")):
                rc = cif[c_code]
                rm = msm[m_code]
                assert rc["effect_measure"] == "RR"
                assert float(rc["ci_lower95"]) <= float(rc["estimate"]) <= float(rc["ci_upper95"])
                assert int(rc["n_bootstrap_ok"]) >= 15
                # Competing-discharge CIF can never exceed discharge-censored conditional cumulative risk
                assert float(rc["risk_arm1_pct"]) <= float(rm["risk_arm1_pct"]) + 0.05
                assert float(rc["risk_arm0_pct"]) <= float(rm["risk_arm0_pct"]) + 0.05

    # Verify closed-loop CONSORT funnel fields in `tte_summary.json`
    for db_k, exp_n in (("mimic_iv", "240"), ("eicu_crd", "228")):
        fn = summary_json["eligibility_funnel"][db_k]
        assert fn["pre_step0_cohort_wide_eligible_n_masked"] == exp_n
        assert fn["excluded_no_valid_72h_trajectory_window_n_masked"] == "0"
        assert fn["step0_crs1_with_trajectory_n_masked"] == exp_n
    # MAKE-28 also in the identical counting-process Cox framework as mortality; legacy estimator not in main table
    assert any(r["endpoint_code"] == "make28_in_hosp_cox" and r["effect_measure"] == "HR" for r in prim_rows)
    assert not any("LEGACY" in r["model_method"] for r in prim_rows)
    assert all("LEGACY" in r["model_method"] for r in summary_json["legacy_estimator_diagnostics"])

    cons = summary_json["endpoint_direction_consistency"]
    for key in ("mimic_iv", "eicu_crd"):
        assert set(cons[key]["direction"]) == {
            "death_in_hosp_28d", "make28_in_hosp", "aki_stage23_scr_only_7d", "grf_make28_ate"
        }
        assert isinstance(cons[key]["consistent"], bool)
        assert set(cons[key]["competing_discharge_cif_log_rr"]) == {"death_in_hosp_28d_cif", "make28_in_hosp_cif"}


def test_hte_landmark72h_and_causal_forest_cate(tte_mock_outputs: dict[str, object]) -> None:
    """Verify trajectory HTE (`P_interaction`), 72h Landmark CRRT-free subgroup, & `grf::causal_forest` CATE."""
    tte_dir = Path(tte_mock_outputs["tte_dir"])  # type: ignore[arg-type]

    with (tte_dir / "tte_hte_by_trajectory.csv").open(encoding="utf-8") as fh:
        hte_rows = list(csv.DictReader(fh))
    frames = {r["analysis_frame"] for r in hte_rows}
    assert "Full_CCW_Cohort" in frames
    assert "Landmark_72h_CRRT_Free" in frames
    # Verify P_interaction is populated
    assert any(r["p_interaction"] not in ("", "NA", "null") for r in hte_rows)

    with (tte_dir / "tte_cate_summary_by_trajectory.csv").open(encoding="utf-8") as fh:
        cate_rows = list(csv.DictReader(fh))
    eval_modes = {r["evaluation_mode"] for r in cate_rows}
    assert {
        "Out_of_Bag_Discovery",
        "Frozen_MIMIC_Forest_External",
        "Independent_eICU_Forest_OOB",
    }.issubset(eval_modes)
    for r in cate_rows:
        assert "median_arr_pct" in r and "iqr_arr_pct" in r
        assert "min" not in r and "max" not in r
    summary_json = json.loads((tte_dir / "tte_summary.json").read_text(encoding="utf-8"))
    assert summary_json["causal_forest_cate_diagnostics"]["analysis_population"] == "Landmark72h_Alive_CRRT_Free_In_Hospital"


def test_four_sensitivity_and_nco_suites_and_privacy(tte_mock_outputs: dict[str, object]) -> None:
    """Verify all 4 sensitivity/NCO suites, PDF/PNG plots, and strict zero-ID / zero-extrema privacy."""
    tte_dir = Path(tte_mock_outputs["tte_dir"])  # type: ignore[arg-type]
    stdout_text = str(tte_mock_outputs["stdout"])

    for fig_name in (
        "fig_tte_love_plot.pdf",
        "fig_tte_hte_forest.pdf",
        "fig_tte_cate_by_trajectory.pdf",
        "fig_tte_sensitivity_nco.pdf",
    ):
        p = tte_dir / fig_name
        assert p.is_file() and p.stat().st_size > 1000, f"Missing or empty TTE figure: {fig_name}"

    with (tte_dir / "tte_sensitivity_falsification.csv").open(encoding="utf-8") as fh:
        sens_rows = list(csv.DictReader(fh))

    suites = {r["sensitivity_suite"] for r in sens_rows}
    assert suites == {
        "1_Negative_Control_Outcomes",
        "2_New_Initiator_Stratification",
        "3_Class_Effect_and_Dose_Response",
        "4_eICU_Center_Completeness_Sensitivity",
        "5_Active_Comparator_Intensity",
        "6_Enteral_Window_24h_Sensitivity",
        "7_Time_Zero_24h_Sensitivity",
    }
    contrasts = {r["contrast"] for r in sens_rows}
    assert "New_Initiator_Atorvastatin_vs_No_Statin" in contrasts
    assert "Simvastatin_48h_vs_No_Statin" in contrasts
    assert "Any_Statin_Class_48h_vs_No_Statin" in contrasts
    assert "High_Intensity_Atorvastatin_ge40mg_vs_No_Statin" in contrasts
    assert "Atorvastatin_24_to_48h_CCW_t0_24h" in contrasts
    assert "Atorvastatin_0_to_24h_vs_NoStatin_Landmark24h" in contrasts

    nco_rows = [r for r in sens_rows if r["sensitivity_suite"] == "1_Negative_Control_Outcomes"]
    assert {r["endpoint_code"] for r in nco_rows} == {"nco_uti_flag", "nco_pressure_ulcer_flag"}
    assert {r["analysis_population"] for r in nco_rows} == {"Full_TTE_Cohort", "Enteral_Capable_Cohort"}
    assert all(r["model_method"] == "Landmark48h_IPTW_ModifiedPoisson" for r in nco_rows)
    # Synthetic NCOs are generated as true nulls -> 95% CI must cover 1 after Phase 8 adjustment
    assert all(r["ci_covers_null"].upper() == "TRUE" for r in nco_rows), [
        (r["cohort"], r["analysis_population"], r["endpoint_code"], r["estimate"]) for r in nco_rows
    ]
    nco_sum = json.loads((tte_dir / "tte_summary.json").read_text(encoding="utf-8"))["nco_falsification_summary"]
    assert len(nco_sum) == 4 and all(x["nco_null_recovered"] is True for x in nco_sum)

    ac_rows = [r for r in sens_rows if r["sensitivity_suite"] == "5_Active_Comparator_Intensity"]
    assert {r["contrast"] for r in ac_rows} == {
        "High_Intensity_vs_Moderate_Low_Intensity_Statin", "Atorvastatin_ge40mg_vs_lt40mg_Initiators"
    }
    assert {"death_in_hosp_28d", "make28_in_hosp", "nco_uti_flag", "nco_pressure_ulcer_flag"}.issubset(
        {r["endpoint_code"] for r in ac_rows}
    )
    assert all(r["converged"].upper() == "TRUE" for r in ac_rows if r["endpoint_code"] in ("death_in_hosp_28d", "make28_in_hosp"))

    # Repaired HTE forest source: exactly 2 plotted endpoints x 2 analysis frames
    with (tte_dir / "tte_hte_by_trajectory.csv").open(encoding="utf-8") as fh:
        hte_rows = list(csv.DictReader(fh))
    plotted = {
        (r["analysis_frame"], r["endpoint_code"]) for r in hte_rows
        if r["endpoint_code"] in ("death_in_hosp_28d", "make28_in_hosp", "landmark72h_death_in_hosp_28d", "landmark72h_make28_in_hosp")
    }
    assert plotted == {
        ("Full_CCW_Cohort", "death_in_hosp_28d"), ("Full_CCW_Cohort", "make28_in_hosp"),
        ("Landmark_72h_CRRT_Free", "landmark72h_death_in_hosp_28d"), ("Landmark_72h_CRRT_Free", "landmark72h_make28_in_hosp"),
    }
    assert any(
        r["model_method"] == "CCW_IPCW_PooledLogistic_MSM" and r["p_interaction"] not in ("", "NA") for r in hte_rows
    )
    r_src = (REPO_ROOT / "src" / "r" / "03_tte_atorvastatin.R").read_text(encoding="utf-8")
    assert "geom_errorbarh" not in r_src and 'orientation = "y"' in r_src
    assert "guide_legend(nrow = 2)" in r_src
    assert 'factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Hospitals)"))' in r_src
    assert '"MIMIC-IV (Discovery)\\n[Out_of_Bag_Discovery]"' in r_src

    # Strict DUA privacy verification across every file in `tte_dir`
    for entry in tte_dir.iterdir():
        assert entry.suffix.lower() not in {".parquet", ".rds", ".rda"}, f"Forbidden patient-level file: {entry.name}"

    for fname in (
        "tte_summary.json",
        "tte_love_plot_smd.csv",
        "tte_primary_outcomes.csv",
        "tte_hte_by_trajectory.csv",
        "tte_cate_summary_by_trajectory.csv",
        "tte_sensitivity_falsification.csv",
    ):
        txt = (tte_dir / fname).read_text(encoding="utf-8")
        for forbidden in ("cohort_stay_id", "subject_id", "hadm_id", "patientunitstayid", "uniquepid", "hospitalid"):
            assert forbidden not in txt, f"Forbidden ID token '{forbidden}' in {fname}"
        assert '"min":' not in txt and '"max":' not in txt
        assert not re.search(r"\b9[023]00\d{4}\b", txt)
        assert not re.search(r"\b8[01]00\d{3}\b", txt)

    assert not re.search(r"\b9[023]00\d{4}\b", stdout_text)
    assert not re.search(r"\b8[01]00\d{3}\b", stdout_text)
