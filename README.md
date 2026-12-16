# Cross-Continental Zero-Refit Dynamic Cardiorenal Subphenotyping and 48-Hour Early Warning in Acute Heart Failure and Cardiogenic Shock

> **Target journal**: *eClinicalMedicine* (The Lancet Discovery Science) — Clinical Release (`v2.0-eClinicalMedicine`)  
> **Study scope**: **193 hospitals across two continents** (**18,116** trajectory-assigned admissions):
> - **Discovery**: MIMIC-IV v3.1 (1 US tertiary center, `n = 8,612`)
> - **Multi-center external validation**: eICU-CRD v2.0 (191 US hospitals, `n = 9,216`)
> - **Cross-continental specialty validation**: Renji Hospital Cardiovascular Surgery ICU (CSICU), Shanghai Jiao Tong University School of Medicine (1 China specialty center, `2024.09–2026.06`, `n = 288`, IRB Approval No. `RJ-202612036`)

---

## 1. Study Architecture & Evaluation Framework

```text
  [0-72h Six 12-h Windows]              [Zero-Refit Frozen Transfer]            [28-Day Clinical Endpoints]
  SCr, Urine Output, Net FB, MAP   -->  Frozen MIMIC-IV Winsor/Z-scale     -->  Primary: Definite Acute KRT (<=672h)
  (Pre-KRT censored verified)           + multlcmm (K=3) empirical Bayes         (Death + alive discharge competing)
                                                                                Sensitivity: Strict CRRT (<=672h)
  [0-48h Strictly Truncated]            [Purely Frozen 48-h Evaluation]         Secondary: Pure Renal Composite
  No post-48h UO back-allocation   -->  a: KDIGO | b: 9-var | c: 9-var+C3  -->  (excl. death) & MAKE-28
  Zero local recalibration              d1/d2: 17-feat Direct KRT (LR/GRF)      Fixed alert budget: 100 & 150 / 1,000
```

- **Zero-refit external transfer**: Winsorization `[P01, P99]` bounds, Z-score moments, and `lcmm::multlcmm` (3-class) parameters are locked exclusively in MIMIC-IV (`outputs/aggregates/lcmm_summary.json`) and transferred without refitting to eICU-CRD and Renji CSICU.
- **Authoritative 48-h & 72-h landmarks**:
  - 48-h landmark (`tau = 624.0 h` to Day 28): strictly truncated `0–48 h` features, evaluated with canonical `calc_uno_fg_ipcw_cindex(..., tau = 624.0)` and zero local recalibration.
  - 72-h landmark (`tau = 600.0 h` to Day 28): `definite_acute_krt_28d` with in-hospital death and alive discharge treated as dual competing events (eICU primary `n = 7,616`, Audit 1 strict non-missing discharge timestamp sensitivity `n = 7,604`).

---

## 2. Repository Script Inventory

| Module | Exact Relative Path | Purpose |
| :--- | :--- | :--- |
| **SQL Cohort & Timeseries** | `sql/mimic/` (`01`–`03`), `sql/eicu/` (`01`–`03`) | DuckDB/PostgreSQL cohort selection, KDIGO/KRT extraction, 12-h window panels |
| **Extraction Runner** | `src/python/run_extraction.py` | End-to-end DuckDB extraction (`--mode mock` / `--mode real`) |
| **Discovery Trajectory** | `src/r/01_trajectory_lcmm.R` | MIMIC-IV `multlcmm` fitting & frozen parameter export (`lcmm_summary.json`) |
| **Competing Risk (72-h)** | `src/r/02_competing_risk.R` | 72-h landmark Fine–Gray & cause-specific Cox modeling |
| **48-h Early Warning** | `src/r/03b_incremental_value_and_bridge.R` | 0–24h / 0–48h classifiers, 9-var benchmark, `calc_uno_fg_ipcw_cindex` |
| **Renji Validation Entry** | `run_csicu_validation.py` | End-to-end Renji CSICU pipeline with automated privacy audit |
| **Renji Frozen Exporter** | `src/r/csicu/export_frozen_mimic_early_models.R` | Local export of MIMIC-IV frozen 24h/48h models (`.rds` never committed) |
| **Renji Statistical Core** | `src/r/csicu/csicu_external_validation.R` | Renji zero-refit transfer, LVEF/CVP/RPP anchoring, 72h & 48h validation |
| **Renji Preprocess & Guard** | `src/python/csicu/preprocess.py`, `src/python/csicu/privacy.py` | Formula recomputation, schema alignment, DUA/IRB privacy scanner |
| **Round-1 Audit Suite** | `src/audit/audit_01_krt_and_horizon.py` | Cross-DB KRT modality decomposition, >672h check, dual-competing sHR |
| | `src/audit/audit_02_48h_leakage_and_fair_eval.R` | Strict 48h UO truncation, ICD-free sensitivity, pure-frozen fair comparator |
| | `src/audit/run_csicu_audit_round1.py` | Renji Core Class 3 vs Added-by-Local-Z (n=42) & mean-shift vs SD-compression |
| **Round-2 Audit Suite** | `src/audit/audit_04_class2_and_marker_ablation.R` | Pre-KRT censored trajectories, no-early-KRT refits, 4 vs 3 vs 2 marker ablation, real eICU intake coverage, posterior-weighted sensitivity |
| | `src/audit/audit_05_center_heterogeneity_and_subgroups.R` | eICU 191-hospital heterogeneity, 1,000-rep cluster bootstrap, AHF vs CS subgroups |
| | `src/audit/run_csicu_audit_round2.py` | Renji pre-CRRT trajectories, pure renal composite, CPB/pairwise P, ablation, 48h fair comparator & alert workload |
| **eClinicalMedicine Output** | `src/eclinmed/export_eclinmed_plot_data.R` | Aggregate US cohort plot coordinates (CIF, hemodynamics, 48h DCA/calibration) |
| | `src/eclinmed/run_csicu_eclinmed_coords.py` | Privacy-audited Renji CSICU aggregate plot coordinates |
| | `src/eclinmed/build_eclinmed_master_and_tables.py` | Master numbers JSON, Source Data (4 sheets), Supplementary Tables (S1–S8) |
| | `src/eclinmed/render_eclinmed_figures.py` (+ `.R`) | Publication-grade 4-figure vector PDF + 300 dpi PNG renderer |

---

## 3. Environment, Data Dictionary & Privacy Governance

- **Environment lockfiles**:
  - Python (`>=3.10`): `pyproject.toml`, `requirements.txt` (`duckdb`, `pandas`, `pyarrow`, `openpyxl`, `python-dotenv`, `pytest`).
  - R (`4.5.x`): `lcmm`, `cmprsk`, `survival`, `grf`, `sandwich`, `lmtest`, `mvtnorm`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `jsonlite`, `nanoparquet`.
- **Data dictionary & frozen parameters**:
  - MIMIC-IV & eICU-CRD variable derivations are documented inline in `sql/mimic/` and `sql/eicu/`.
  - Renji CSICU workbook schema and defensive formula recomputation are defined in `src/python/csicu/preprocess.py`.
  - Frozen MIMIC-IV scaling thresholds and `multlcmm` coefficients are stored in `outputs/aggregates/lcmm_summary.json`.
- **Data privacy & PhysioNet DUA compliance**:
  - Raw patient-level files (`mimic-iv-3.1/`, `eicu数据库/`, `data/raw/`, `data/processed/`, `private_hospital_data/`, `*CSICU_300*`), binary model objects (`models/frozen/**/*.rds`, which embed `grf` training matrices), and unmasked small-cell outputs (`real_unmasked/`) are strictly excluded via `.gitignore`.
  - All public MIMIC-IV / eICU-CRD aggregate outputs mask counts `1–9` as `"<10"`, suppress clinical min/max extrema, and contain zero patient identifiers or clinical timestamps.

---

## 4. Zero-Credential One-Click Verification (`--mode mock`)

All pipelines ship with synthetic mock datasets under `data/mock/` and `.env.mock`, allowing full end-to-end verification without PhysioNet credentials or hospital data:

```bash
# 1. Automated unit & privacy-guard test suite
pytest tests/test_csicu_external_validation.py

# 2. Renji CSICU external validation pipeline (mock mode, with small-cell masking)
python run_csicu_validation.py --mode mock --mask-small-cells

# 3. Round-1 & Round-2 read-only audit suites (mock mode)
python src/audit/audit_01_krt_and_horizon.py --mode mock
Rscript src/audit/audit_02_48h_leakage_and_fair_eval.R --mode mock --num-trees 200
python src/audit/run_csicu_audit_round1.py --mode mock --mask-small-cells
Rscript src/audit/audit_04_class2_and_marker_ablation.R --mode mock --maxiter 30 --nproc 1
Rscript src/audit/audit_05_center_heterogeneity_and_subgroups.R --mode mock --n-boot 50 --num-trees 100
python src/audit/run_csicu_audit_round2.py --mode mock --mask-small-cells

# 4. eClinicalMedicine 4-figure & Excel workbook pipeline (mock mode)
Rscript src/eclinmed/export_eclinmed_plot_data.R --mode mock
python src/eclinmed/run_csicu_eclinmed_coords.py --mode mock --mask-small-cells
python src/eclinmed/build_eclinmed_master_and_tables.py --mode mock
python src/eclinmed/render_eclinmed_figures.py
```

---

## 5. Archived Exploratory Modules

The following exploratory modules from earlier investigative drafts are **excluded from the *eClinicalMedicine* clinical manuscript** and retained in the repository strictly for historical traceability:
- Target trial emulation (atorvastatin) & acetazolamide exploratory bridge: `src/r/03_tte_atorvastatin.R`, `sql/*/04_tte_drug_exposure.sql`
- Exploratory genetics / Mendelian randomization / scRNA-seq modules: `src/python/omics/`, `src/r/omics/`
- Legacy multi-panel manuscript assemblers: `src/r/manuscript/`
