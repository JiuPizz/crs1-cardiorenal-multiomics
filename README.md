# Dynamic Kidney Function Trajectories and Subsequent Kidney Replacement Therapy in Cardiac Critical Care Across Three Cohorts

> **Target journal**: *eClinicalMedicine* (The Lancet Discovery Science) — Final Unified Clinical Release (`v2.1-eClinicalMedicine`)  
> **Study scope**: **193 trajectory-included hospitals across two continents** (**18,116** trajectory-assigned adult ICU admissions):
> - **Discovery**: MIMIC-IV v3.1 (1 US tertiary hospital, `n = 8,612`; 48-h landmark `n = 8,163`; 72-h landmark `n = 7,781`)
> - **Multi-centre external validation**: eICU-CRD v2.0 (`208` raw US hospitals -> `191` trajectory-included hospitals, `n = 9,216`; 48-h landmark `189` hospitals, `n = 8,418`; 72-h landmark `n = 7,616`)
> - **Cross-continental specialty validation**: Renji Hospital Cardiovascular Surgery ICU (CSICU), School of Medicine, Shanghai Jiao Tong University (1 China specialty hospital, `Sept 2024–June 2026`, `n = 288` analysed on a `288 x 6` scheduled grid; 48-h landmark `n = 278`; 72-h landmark `n = 266`; IRB Approval No. `RJ-202612036`)

---

## 1. Study Architecture & Unified Single-Source-of-Truth Findings (`v3_unified`)

```text
  [Primary: 0-72 h Dynamic Trajectories]     [Zero-Refit Frozen Transfer]           [Primary 72-h Landmark Endpoints]
  SCr, Urine Output, Net FB, MAP        -->  Locked MIMIC-IV Winsor/Z-scale    -->  28-d Definite Acute KRT (<=672 h)
  (Pre-KRT paired Class 2: 100% decline)     + multlcmm (K=3) empirical Bayes       Dual competing (death + discharge)
  (1-4 marker ablation: SCr >99.2%)          Fixed-Winsor drift audit (Renji)       Within-72-h KDIGO Stage 1-3 ARDs

  [Secondary: Strictly Truncated 0-48 h]     [Zero-Leakage Pure-Frozen Eval]        [Clinical Utility & Calibration]
  Raw t>48 h discarded (diff = 0.0000)  -->  6 strategies (a, b, c, d1, d2,    -->  Paired cluster DCA (5%, 10%, 15%)
  MIMIC OOB Stage-1 -> Stage-2 fitting       d2+C3); zero local recalibration       Tie-broken alerts (100 & 150/1,000)
  Discharge-ICD-free & 3-cohort suites       Uno IPCW C reconciled to survival      Non-circular 189-hospital O:E
```

### Key Reproducible Aggregate Highlights (`results/v3_unified/`)
- **Primary 72-h landmark 28-day definite acute KRT (unified 7-covariate US matrix, dual competing risks)**:
  - MIMIC-IV: Class 3 vs Class 1 `sHR 6.54 (95% CI 4.62–9.25)` (index-ICU-only `4.88`; strict CRRT `7.32`; death-free pure renal composite `RR 4.67`).
  - eICU-CRD: `sHR 6.40 (standard CI 4.15–9.88; 1,000-replicate hospital-cluster CI 4.05–10.26)` (index-ICU-only `5.21`; strict CRRT `5.78`; `>=80%` treatment-coverage hospitals `6.15`; pure renal `RR 7.03`).
  - Renji CSICU: parsimonious dual-competing `sHR 12.28 (3.39–44.55)`; 6-covariate Firth death-competing `sHR 10.98 (2.20–62.34)`; pure renal composite `RR 7.77 (3.15–19.20)`.
- **Within-72-h KDIGO stage stratification (Class 3 vs Class 1 ARD)**:
  - KDIGO Stage 2: MIMIC-IV `+5.94 pp (p=0.001)`; eICU-CRD `+2.95 pp (p=0.022)`.
  - KDIGO Stage 3: MIMIC-IV `+9.51 pp (p=0.001)`; eICU-CRD `+11.14 pp (p=0.001)` (also significantly elevated vs recovering Class 2 in both stages).
- **Haemodynamic anchoring, ablation & transport limits**:
  - Renji CSICU (`99.3%` invasive CVP coverage): lower preoperative LVEF (`35%` vs `48%`), higher CVP (`13.9` vs `10.9 mmHg`), and lower supportive RPP (`58.8` vs `66.5 mmHg`) with no cardiopulmonary bypass difference (`p=0.983`).
  - Common-sample 1–4 marker ablation: creatinine-only 1-marker model preserved `99.22%` (MIMIC), `99.29%` (eICU), and `100.0%` (Renji) concordance.
  - Local refitting in eICU collapsed onto MAP (`ARI 0.030`) due to `44.9%` window SCr missingness vs `1.5–3.3%` MAP missingness; 55 eICU hospitals with `0%` positive fluid intake attenuated to `sHR 1.54 (p=0.471)`.
- **Secondary zero-leakage 48-h pure-frozen evaluation**:
  - Perturbation invariance max difference `0.0000`; Uno IPCW C-index (`tau = 624.0 h`) reconciled to `0.0000` difference vs CRAN `survival::finegray`.
  - eICU-CRD (`n = 8,418`, `189` hospitals): `b vs a` `+0.1208`, `c vs b` `+0.0091 (p=0.001)` with paired cluster ΔDCA CIs spanning zero across `5%`, `10%`, and `15%`; `d2_all vs c` `-0.0250 (p=0.088)`; marked non-circular centre-level calibration heterogeneity (`O:E 0.27–2.95`, between-hospital SD `3.06`).

---

## 2. Repository Script Inventory

| Module | Exact Relative Path | Purpose |
| :--- | :--- | :--- |
| **SQL Cohort & Timeseries** | `sql/mimic/` (`01`–`03`), `sql/eicu/` (`01`–`03`) | DuckDB/PostgreSQL cohort selection, KDIGO/KRT extraction, 12-h window panels |
| **Extraction Runner** | `src/python/run_extraction.py` | End-to-end DuckDB extraction (`--mode mock` / `--mode real`) |
| **Discovery Trajectory** | `src/r/01_trajectory_lcmm.R` | MIMIC-IV `multlcmm` fitting & frozen parameter export (`lcmm_summary.json`) |
| **Competing Risk & 48-h Base** | `src/r/02_competing_risk.R`, `src/r/03b_incremental_value_and_bridge.R` | Core 72-h Fine–Gray and 48-h incremental evaluation baselines |
| **Renji CSICU Core Suite** | `run_csicu_validation.py`, `src/r/csicu/export_frozen_mimic_early_models.R`, `src/r/csicu/csicu_external_validation.R`, `src/python/csicu/preprocess.py`, `src/python/csicu/privacy.py` | End-to-end Renji validation, defensive formula recomputation, and automated IRB/DUA privacy guard |
| **Unified v3 Pipeline (Stage A)** | `src/eclinmed/v3_unified/v3_01_unified_krt_and_landmark.py` (+ `_reg.R`) | Reconciles eICU KRT dictionary (`7,604/110` vs `7,616/109`), ICU vs hospital boundaries, CKD unspecified audit, locked 7-cov regressions & unified MAKE-28 |
| | `src/eclinmed/v3_unified/v3_02_kdigo72_stratified_and_ablation.R` | Within-72-h KDIGO ARD, post-hoc sequential 72-h models, common-sample 1–4 marker ablation, eICU local refit & intake strata, Class 2 paired decline, US CVP bias |
| | `src/eclinmed/v3_unified/v3_03_strict48_prep.py` (+ `v3_03_strict48_unified_eval.R`) | Strict `t<=48 h` physical truncation, perturbation invariance (`0.0000`), CRAN `survival::finegray` C-index check, OOB Stage-1 -> Stage-2, 6 strategies, 200-draw tie-broken workload & non-circular 189-hospital calibration |
| | `src/eclinmed/v3_unified/run_csicu_v3_unified.py` (+ `v3_04_csicu_unified.R`) | Renji fixed-Winsorisation counterfactuals, preprocess trigger audit, 1–4 marker ablation, within-KDIGO crosstabs, and harmonised 48-h evaluation |
| **Unified v3 Pack (Stage B)** | `src/eclinmed/v3_unified/build_v3_master_and_tables.py` | Single-source-of-truth master JSON, Supplementary Tables `S1–S10`, Source Data (Figs 1–4) with zero silent fallbacks |
| | `src/eclinmed/v3_unified/render_v3_figures.py` (+ `.R`) | Publication-grade 4-figure vector PDF (`cairo_pdf`) + 300 dpi PNG renderer + Stage B-1 QA |
| | `src/eclinmed/v3_unified/fetch_v3_verified_references.py` | Live Crossref & NCBI PubMed API verifier for all 37 references |
| | `src/eclinmed/v3_unified/build_v3_manuscript_and_pack.py` | Programmatic generator for v3 Main Manuscript, Cover Letter, TRIPOD+AI Checklist, 14-file `Upload_Ready_Pack/`, and 11-gate QA |
| **Prior Audit & Legacy v2** | `src/audit/` (`audit_01`–`audit_06`), `src/eclinmed/` (`export_*`, `build_*`, `render_*`) | Round-1 & Round-2 read-only audit suites and earlier v2 plot coordinate exporters |

---

## 3. Environment, Public Sanitized Outputs & Privacy Governance

- **Environment lockfiles**:
  - Python (`>=3.10`): `pyproject.toml`, `requirements.txt` (`duckdb`, `pandas`, `pyarrow`, `openpyxl`, `python-docx`, `python-dotenv`, `pytest`).
  - R (`4.5.x`): `lcmm`, `cmprsk`, `survival`, `grf`, `sandwich`, `lmtest`, `mvtnorm`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `jsonlite`, `nanoparquet`.
- **Public sanitized aggregate outputs** (PhysioNet DUA `<10` small-cell masked, zero patient IDs/timestamps/min-max):
  - `results/v3_unified/v3_01_unified_krt_landmark.json`
  - `results/v3_unified/v3_02_kdigo72_and_ablation.json`
  - `results/v3_unified/v3_03_strict48_unified.json`
  - `results/v3_unified/csicu_masked/` (when exported with `--mask-small-cells`)
- **Strict `.gitignore` exclusions**:
  - Raw databases & hospital data (`mimic-iv-3.1/`, `eicu数据库/`, `data/raw/`, `data/processed/`, `private_hospital_data/`, `*CSICU_300*`).
  - Binary model objects (`models/frozen/**/*.rds`, embedding training matrices).
  - Unmasked Renji outputs (`results/v3_unified/v3_04_csicu_unified.json`, `results/**/real_unmasked/`) and local submission packages (`submission_*/`, `submission_eclinicalmedicine_v3/`).

---

## 4. Zero-Credential One-Click Verification (`--mode mock`)

All pipelines run end-to-end on synthetic data under `data/mock/` and `.env.mock` with zero credentials:

```zsh
pytest tests/test_csicu_external_validation.py
python src/eclinmed/v3_unified/v3_01_unified_krt_and_landmark.py --mode mock --n-boot 50
Rscript src/eclinmed/v3_unified/v3_02_kdigo72_stratified_and_ablation.R --mode mock --n-boot 50 --maxiter 30
python src/eclinmed/v3_unified/v3_03_strict48_prep.py --mode mock
Rscript src/eclinmed/v3_unified/v3_03_strict48_unified_eval.R --mode mock --n-boot 50 --num-trees 100
python src/eclinmed/v3_unified/run_csicu_v3_unified.py --mode mock --mask-small-cells --n-boot 50
```

---

## 5. Archived Exploratory Modules

The following exploratory modules from earlier drafts are **excluded from the *eClinicalMedicine* clinical manuscript** and retained strictly for historical traceability:
- Target trial emulation (atorvastatin) & acetazolamide exploratory bridge: `src/r/03_tte_atorvastatin.R`, `sql/*/04_tte_drug_exposure.sql`
- Exploratory genetics / Mendelian randomisation / scRNA-seq modules: `src/python/omics/`, `src/r/omics/`
- Legacy multi-panel manuscript assemblers: `src/r/manuscript/`
