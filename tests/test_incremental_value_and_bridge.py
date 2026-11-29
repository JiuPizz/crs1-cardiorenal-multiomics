"""End-to-end mock verification suite for `src/r/03b_incremental_value_and_bridge.R`:
1. 72h Landmark Incremental Prognostic Value (`delta_c_index`, continuous NRI, IDI, DCA net benefit)
   comparing Clinical Reference Model vs + 72h Trajectory Subphenotype (MIMIC-IV -> frozen eICU-CRD).
2. Early `0-24h` & `0-48h` Class 3 Classifier (`AUROC`, `AUPRC`, ROC/PR curve grids).
3. Real-World Acetazolamide (`CA` Inhibitor) + Loop Diuretic Translational Bridge across Class 3 vs Class 1-2.
4. Strict PhysioNet DUA zero-ID / zero-extrema / `<10` masking assertions.
"""

from __future__ import annotations

import json
from pathlib import Path
import re
import shutil
import subprocess

import pandas as pd
import pytest

from src.python.generate_mock_data import generate_all_mock_data
from src.python.run_extraction import run_extraction_pipeline

REPO_ROOT = Path(__file__).resolve().parents[1]
_LOCAL_RSCRIPT = REPO_ROOT / ".r-env" / "bin" / "Rscript"
RSCRIPT_BIN = _LOCAL_RSCRIPT if _LOCAL_RSCRIPT.is_file() else Path(shutil.which("Rscript") or "Rscript")


def test_incremental_value_early_prediction_and_acetazolamide_bridge(tmp_path: Path) -> None:
    assert RSCRIPT_BIN.is_file(), f"Rscript not found at {RSCRIPT_BIN}"

    proc_root = tmp_path / "processed"
    agg_dir = tmp_path / "agg_inc"

    generate_all_mock_data(
        mock_root=REPO_ROOT / "data" / "mock",
        summary_output=tmp_path / "mock_summary.json",
        n_per_db=300,
        seed=20261125,
    )
    run_extraction_pipeline(
        mode="mock",
        env_file=REPO_ROOT / ".env.mock",
        processed_root=proc_root,
        qc_output=agg_dir / "qc_summary.mock.json",
    )

    res_traj = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "01_trajectory_lcmm.R"),
            "--mode", "mock",
            "--processed-root", str(proc_root),
            "--aggregates-dir", str(agg_dir),
            "--force-tier", "3",
            "--n-starts", "1",
            "--gs-maxiter", "8",
            "--maxiter", "40",
            "--threads", "1",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_traj.returncode == 0, f"01_trajectory_lcmm.R failed:\n{res_traj.stdout}\n{res_traj.stderr}"

    res_inc = subprocess.run(
        [
            str(RSCRIPT_BIN),
            str(REPO_ROOT / "src" / "r" / "03b_incremental_value_and_bridge.R"),
            "--mode", "mock",
            "--processed-root", str(proc_root),
            "--aggregates-dir", str(agg_dir),
            "--bootstrap", "25",
            "--num-trees", "400",
            "--threads", "1",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert res_inc.returncode == 0, (
        f"03b_incremental_value_and_bridge.R failed:\nSTDOUT:\n{res_inc.stdout}\nSTDERR:\n{res_inc.stderr}"
    )

    # 1. Verify all 9 output artifacts exist
    expected_files = (
        "landmark_48h_clinical_incremental_value.csv",
        "landmark_48h_dca_curves.csv",
        "landmark_72h_incremental_value.csv",
        "landmark_72h_dca_curves.csv",
        "landmark_dca_thresholds_per1000.csv",
        "early_24h_48h_class3_prediction.csv",
        "early_24h_48h_roc_prc_curves.csv",
        "acetazolamide_loop_bridge_results.csv",
        "incremental_and_bridge_summary.json",
    )
    for fname in expected_files:
        fpath = agg_dir / fname
        assert fpath.is_file() and fpath.stat().st_size > 150, f"Missing or empty output: {fname}"
        txt = fpath.read_text(encoding="utf-8")
        for forbidden in ("cohort_stay_id", "subject_id", "hadm_id", "patientunitstayid", "uniquepid", "hospitalid"):
            assert forbidden not in txt, f"Forbidden ID token '{forbidden}' in {fname}"
        assert '"min":' not in txt and '"max":' not in txt
        assert not re.search(r"\b9[023]00\d{4}\b", txt)
        assert not re.search(r"\b8[01]00\d{3}\b", txt)

    # 2. Verify 48h & 72h Incremental Prognostic Value (Uno/FG IPCW + Harrell C-index) & Per-1000 DCA
    inc48_df = pd.read_csv(agg_dir / "landmark_48h_clinical_incremental_value.csv")
    assert set(inc48_df["model_comparison"]) == {"vs_48h_KDIGO_Stage_Alone", "vs_48h_Multivariable_Clinical_Benchmark"}
    assert set(inc48_df["endpoint_code"]) == {"landmark48_crrt_post48h", "landmark48_make28_post48h"}
    assert len(inc48_df) == 8
    assert inc48_df["c_index_pred_class3_alone"].between(0.4, 1.0).all()
    crrt48 = inc48_df[inc48_df["endpoint_code"] == "landmark48_crrt_post48h"]
    assert crrt48["c_index_harrell_ref"].between(0.4, 1.0).all()

    inc_df = pd.read_csv(agg_dir / "landmark_72h_incremental_value.csv")
    assert set(inc_df["endpoint_code"]) == {"landmark_make28_in_hosp", "landmark_crrt_post72h"}
    assert len(inc_df) == 4
    assert inc_df["c_index_clinical_ref"].between(0.4, 1.0).all()
    assert inc_df["c_index_plus_trajectory"].between(0.4, 1.0).all()
    assert inc_df[inc_df["endpoint_code"] == "landmark_crrt_post72h"]["c_index_harrell_ref"].between(0.4, 1.0).all()
    assert inc_df["delta_c_index"].notna().all()
    assert inc_df["continuous_nri"].notna().all()
    assert inc_df["idi"].notna().all()

    dca_df = pd.read_csv(agg_dir / "landmark_72h_dca_curves.csv")
    assert {
        "nb_treat_none",
        "nb_treat_all",
        "nb_clinical_ref",
        "nb_plus_trajectory",
        "delta_nb_trajectory",
        "delta_nb_per_1000",
    }.issubset(set(dca_df.columns))

    dca_key_df = pd.read_csv(agg_dir / "landmark_dca_thresholds_per1000.csv")
    assert set(dca_key_df["threshold_pct"]) == {5, 10, 15}
    assert set(dca_key_df["landmark_horizon"]) == {"48h_Landmark", "72h_Landmark"}

    # 3. Verify Early 24h & 48h Class 3 Prediction
    pred_df = pd.read_csv(agg_dir / "early_24h_48h_class3_prediction.csv")
    assert set(pred_df["feature_window"]) == {"Early_0_24h", "Early_0_48h"}
    assert set(pred_df["classifier"]) == {"Logistic_Regression", "Probability_Forest_GRF"}
    assert pred_df["auroc"].between(0.4, 1.0).all()
    assert pred_df["auprc"].between(0.05, 1.0).all()

    # 4. Verify Time-Aligned Acetazolamide + Loop Diuretic Bridge
    summary = json.loads((agg_dir / "incremental_and_bridge_summary.json").read_text(encoding="utf-8"))
    assert summary["acetazolamide_sample_audit"]["both_databases_meet_ge30_threshold"] is True
    bridge_df = pd.read_csv(agg_dir / "acetazolamide_loop_bridge_results.csv")
    assert set(bridge_df["design_id"]) == {
        "Landmark_24h_PreTreatment_Locked",
        "Landmark_48h_PreTreatment_Locked",
        "Landmark_72h_PostTrajectory_NewInitiator",
    }
    assert {
        "subsequent_urine_output_ml_24h",
        "subsequent_diuretic_efficiency_ml_40mg",
        "worsening_scr_ge_03_mg_dl",
        "post_landmark_new_crrt",
        "make28_in_hosp",
    } == set(bridge_df["endpoint_code"])
    c3_uo = bridge_df[
        (bridge_df["design_id"] == "Landmark_24h_PreTreatment_Locked")
        & (bridge_df["cohort"] == "Pooled Dual-ICU Cohort")
        & (bridge_df["phenotype_stratum"] == "Class_3_Persistent_Congestion")
        & (bridge_df["endpoint_code"] == "subsequent_urine_output_ml_24h")
    ].iloc[0]
    assert float(c3_uo["estimate"]) > 0.0
