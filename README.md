# Subphenotyping, Statin Target Trial Triangulation, and Multi-Omics Target Discovery in Acute Cardiorenal Syndrome Type 1 (CRS-1)

Clean, self-contained peer-review source code repository accompanying our *Nature Communications* submission.

---

## 1. System Requirements

### Operating Systems & Hardware
- **Tested Platform**: macOS (Apple Silicon `arm64`) and Linux (`x86_64` / `aarch64`); standard laptop/workstation with `>= 16 GB` RAM and `< 7.0 GB` free disk space (peak disk during streaming multi-omics extraction: `5.71 GB`; final steady-state footprint: `2.58 GB`).
- **No specialized GPU hardware is required.**

### Verified Software & Package Versions
- **Python (`3.12.16`)**: `duckdb 2.0.1`, `pandas 3.1.1`, `numpy 2.5.5`, `scipy 1.18.1`, `anndata 0.13.4`, `pyarrow 26.0.1`, `openpyxl 3.1.5`, `httpx 0.28.1`, `pytest 9.2.0`.
- **R (`4.5.3 [2026-03-11]`)**: `lcmm 2.2.2`, `cmprsk 2.2.12`, `survival 3.8.12`, `grf 2.6.1`, `sandwich 3.1.3`, `coloc 5.2.3`, `dplyr 1.2.1`, `tidyr 1.3.2`, `ggplot2 4.0.4`, `patchwork 1.3.2`, `ggrepel 0.9.8`, `jsonlite 2.0.0`, `nanoparquet 0.5.2`.

---

## 2. Installation Guide (~3–5 Minutes)

```bash
micromamba env create -f environment_lock_nc.yml
micromamba activate crs1-nc-repro
pip install -e ".[omics,dev]"
```

---

## 3. Zero-Credential Peer-Review Demo (`--mode mock`, Runtime: ~35–55 Seconds)

Because individual-level MIMIC-IV v3.1 and eICU-CRD v2.0 clinical records are governed by the PhysioNet Credentialed Health Data Use Agreement (DUA), this repository includes a **100% synthetic data generator** (`src/python/generate_mock_data.py`) and a single-command end-to-end reproduction script (`run_mock_reproduction.py`).

Reviewers can verify the entire SQL extraction, longitudinal `multlcmm` clustering, Fine-Gray 72-hour landmark competing-risk modeling, 48-hour atorvastatin clone-censor-weight (CCW) target trial emulation (including alive-discharge CIF, negative controls, and active-comparator falsification), `HMGCR` genetic triangulation, proteome-wide cis-MR, Bayesian colocalization (`coloc.abf`), and single-cell receptor scoring **in under 2 minutes without PhysioNet credentials or internet access**:

```bash
python run_mock_reproduction.py
```

### Expected Demo Outputs (`mock_reproduction_outputs/`)
- `mock_reproduction_report.json` (`"status": "SUCCESS"`, `"within_2_minute_target": true`)
- `outputs/aggregates/qc_summary.json`, `lcmm_summary.json`, `landmark_and_sensitivity_summary.json`
- `outputs/aggregates/tte/tte_summary.json`, `tte_primary_outcomes.csv`, `tte_sensitivity_falsification.csv`, and all publication PDF/PNG plots (`MIMIC-IV` left, `eICU-CRD` right)
- `outputs/omics/final_multiomics_synthesis.json`, `mr/hmgcr_mr_results.csv`, `coloc/stage3_coloc_results.csv`, `scrna/fig11_heart_kidney_scrna_axis.png`

To run the automated unit and integration test suite (`pytest`):

```bash
pytest -v
```

---

## 4. Reproducing Full Real-Data Results (With PhysioNet Credentialed Access)

1. Copy `.env.example` to `.env` and set `MIMIC_DIR` (MIMIC-IV v3.1) and `EICU_DIR` (eICU-CRD v2.0).
2. Execute the full pipeline sequentially:

```bash
# Step 1: DuckDB SQL cohort selection, KDIGO AKI, 72h windows & 48h TTE extraction (~4 min)
python -m src.python.run_extraction --mode real

# Step 2: 72h 4-marker multlcmm discovery (MIMIC-IV) & frozen external validation (eICU-CRD) (~14 min)
Rscript src/r/01_trajectory_lcmm.R --mode real

# Step 3: Full-period & 72h Landmark Fine-Gray competing-risk models + 72h incremental value / early prediction / CA bridge (~5 min)
Rscript src/r/02_competing_risk.R --mode real
Rscript src/r/03b_incremental_value_and_bridge.R --mode real --bootstrap 200

# Step 4: 48h Atorvastatin CCW Target Trial (200x cluster bootstrap, CIF, NCO, Active Comparator, grf CATE) (~28 min)
Rscript src/r/03_tte_atorvastatin.R --mode real --bootstrap 200

# Step 5: Lightweight 4-stage multi-omics streaming fetch, MR, Stage 3 coloc, & Stage 4 scRNA/GTEx (~45 min, <=5.71 GB peak disk)
python src/python/omics/fetch_omics_lightweight.py --stage all --engine aria2c
Rscript src/r/omics/04_hmgcr_and_proteome_mr.R
python src/python/omics/annotate_druggability.py
Rscript src/r/omics/05_stage3_coloc.R
python src/python/omics/06_heart_kidney_scrna_axis.py

# Step 6: One-click Manuscript & Nature Communications Source Data packaging (~35 sec)
python src/python/export_manuscript_package.py
python src/python/build_nc_submission_extras.py
```

---

## 5. Repository Structure
- `sql/mimic/` & `sql/eicu/`: Harmonized 1:1 SQL extraction queries for MIMIC-IV v3.1 and eICU-CRD v2.0.
- `src/python/`: DuckDB extraction engine, synthetic mock generator, lightweight multi-omics fetcher, druggability annotator, single-cell/GTEx receptor pipeline, and manuscript/NC packagers.
- `src/r/`: `lcmm` trajectory modeling (`01`), `cmprsk` competing-risk & 72h landmark analysis (`02`), CCW target trial emulation & `grf` causal forest (`03`), `HMGCR`/proteome cis-MR (`04`), and `coloc.abf` regional colocalization (`05`).
- `tests/`: Offline unit and end-to-end verification tests enforcing statistical reproducibility and PhysioNet DUA privacy redlines.
