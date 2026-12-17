# Creatinine Trajectories and Subsequent Kidney Replacement Therapy in Critically Ill Adults With Cardiac Disease: A Multicohort Study of Risk Stratification and Incremental Prediction

> **Target journal**: *eClinicalMedicine* (The Lancet Discovery Science) — Final Release (`v2.4-eClinicalMedicine`)  
> **Study scope**: **193 trajectory-included hospitals across two continents** (**18,116** trajectory-assigned critically ill adults with cardiac disease):
> - **Development**: MIMIC-IV v3.1 (1 US tertiary hospital, `2008–2022`, `n = 8,612`; `53.5%` dedicated cardiac/CSICU; 72-h Risk Set A in index ICU `n = 4,252`, AKI stage 3 `n = 925` [`84` KRT]; Risk Set B extended hospital records `n = 7,777`; exact overlap `A ∩ B = 4,238`, `B \ A = 3,539`, `A \ B = 14`; 48-h in-ICU `n = 5,963`, extended `n = 8,162`)
> - **Multicentre external validation**: eICU-CRD v2.0 (`2014–2015`; `208` source US hospitals -> `191` trajectory-included hospitals, `n = 9,216`; `31.4%` dedicated cardiac/CSICU; 72-h Risk Set A `184` hospitals, `n = 4,255`, AKI stage 3 `n = 716` [`53` KRT, `126` hospitals]; Risk Set B `189` hospitals, `n = 7,609`; `A ∩ B = 4,255`, `B \ A = 3,354`, `A \ B = 0`; 48-h in-ICU `188` hospitals, `n = 6,236`; extended `189` hospitals, `n = 8,414`)
> - **Cross-continental specialty-ICU validation**: Renji Hospital Cardiovascular Surgery ICU (CSICU), Shanghai Jiao Tong University School of Medicine (1 China specialty hospital, `Sept 2024–June 2026`, `n = 288` analysed on a `288 x 6` scheduled 12-h grid; 1-marker pre-CRRT physiology `n = 277`; 48-h landmark `n = 259` still in CSICU [`n = 278` full]; 72-h exploratory landmark `n = 266`; IRB Approval No. `RJ-202612036`)

---

## 1. Study Architecture & Final Submission Findings (`v6_final`)

```text
  [0-72 h Creatinine-Anchored Trajectories]           [Observation Boundaries & Eligibility]         [72-h Stage-3 Stratification & Prediction]
  Locked MIMIC-IV Winsor/Z-scale + multlcmm (K=3) --> Risk Set A: Still in index ICU at 72 h     --> Time-truncated t<=72 h KDIGO (no RRT trigger)
  Stable / Recovering / Worsening trajectories        Risk Set B: Extended hospital records          4-weight pathway standardisation & 4-stratum eICU
  1-marker SCr ablation (>99.2% across 3 cohorts)     Full US ICD/text inventory (S1) & timing       7-cov & timely <=72-h 5-cov 72-h prediction & budget

  [Physiological Anchoring: Renji CSICU]              [Secondary: Matched 48-h Boundary Suites]      [Calibration & Governance]
  1-marker SCr excl. <=72 h CRRT, pre-CRRT (n=277)--> Index-ICU (eICU n=6,236; Renji n=259) &    --> Quantile calibration curves & zero-coef counterfactual
  Preop LVEF, invasive CVP, peak VIS, RPP (p<0.001)   Extended hospital (eICU n=8,414; Renji 278)    No-diuretic & SOFA sensitivities (invariance = 0.0)
  Pre-op LVEF missingness audit & day-28 SCr bounds   8-var, +P[worsening], & 17-var forest          Centre-level O:E tertiles & local-Z dispersion audit
```

### Key Reproducible Aggregate Highlights (`results/v6_final/`, `results/v5_final/`, `results/v4_final/`)
- **Eligibility timing, coding audit & timely `<=72-h` 5-covariate prediction (`results/v6_final/v6_01_targeted_checks.json`)**:
  - Full US ICD/text inclusion and exclusion code inventories are catalogued in `Supplementary Table S1`. In eICU-CRD, `11` (`0.12%`; `<10` in Risk Set A) admissions were flagged into coded CKD solely from non-renal `stage 3/4` pressure-ulcer/wound strings; `90.0%` of shock and `96.6%` of CKD diagnoses were recorded `<=72 h`, and `97.7%` (`4,156/4,255`) of Risk Set A had explicit `<=72-h` cardiac clues.
  - Dropping untimed shock and CKD (`timely <=72-h 5-covariate` models) reproduced the locked 7-covariate external eICU-CRD stage 3 (`n = 716`, `53` KRT, `126` hospitals) finding: routine dynamic kidney markers raised Uno C from `0.5486` to `0.7523` (`ΔC +0.2037, p < 0.001`; 7-covariate `0.6604 -> 0.7772, ΔC +0.1168, p < 0.001`), whereas adding trajectory classes gave `ΔC +0.0048 (-0.0047 to +0.0168)` (7-covariate `ΔC +0.0048 [-0.0045 to +0.0160]`).
- **Two-step same-denominator AKI stage 3 pathway standardisation**:
  - Overall Risk Set A stage 3 crude worsening-vs-stable ARDs were `+9.08 pp` (MIMIC-IV) and `+12.50 pp` (eICU-CRD). Restricted to dual-assessable stage 3 patients, own-weight pathway standardisation attenuated ARDs from `+9.29` to **`+4.32 pp (-0.42 to +9.21)`** (paired attenuation `4.97 pp [2.80–7.78]`) in MIMIC-IV (`n = 921`) and from `+9.57` to **`+4.60 pp (+0.23 to +10.11)`** (paired attenuation `4.98 pp [1.96–8.45]`) in eICU-CRD (`n = 650`), rising to **`+5.82 pp (+1.19 to +11.76, p = 0.008)`** in eICU-CRD when retaining the `60` creatinine-stage-3 patients with unassessable urine output (`14/53 = 26.4%` of KRT events). Independent cross-cohort additive interaction (`eICU [Both - UO-only] - MIMIC [Both - UO-only]`) was **`+27.67 pp (+6.24 to +48.61, p = 0.012)`**.
- **Equal-review-budget KRT detection, calibration curves & zero-coefficient missingness counterfactual**:
  - At a top 25% review budget in eICU-CRD AKI stage 3 (`179/716` reviewed), the dynamic kidney model detected **`33/53` (`62.3%`)** KRT cases vs **`30/53` (`56.6%`)** for worsening-trajectory flagging and **`34/53` (`64.2%`)** after adding trajectory labels (all paired CIs computed via 1,000-replicate hospital-cluster bootstrap in `v6_01b_patch_equal_budget_ci.R`); at 32% review (`229/716`), the binary rule *SCr reached stage 3* captured `36/53` vs `37/53` for the dynamic model.
  - External calibration curves confirmed severe overprediction when porting the composite missingness flag across EHR urine-output recording differences (`22.8%` eICU vs `0.5%` MIMIC UO-only missingness; MIMIC locked `sHR 4.15`). Setting the missingness-flag coefficient to zero without refitting shifted overall eICU Risk Set A `O:E` from **`0.53` to `0.81`** (slope `0.69 -> 0.78`; stage 3 `0.71 -> 0.83`), closely matching the refitted flag-free model (`O:E 0.78` overall, `0.82` stage 3).
- **Renji CSICU physiological anchoring, time-aligned renal composite & secondary 48-h prediction**:
  - Under 1-marker SCr classes excluding `<=72-h` CRRT on pre-CRRT windows (`n = 277`), worsening vs stable tracked lower preoperative LVEF (`35%` vs `48%`, `n = 237/277`), higher invasive CVP (`13.8` vs `10.9 mmHg`, `n = 275/277`), lower RPP (`58.8` vs `66.5 mmHg`), higher peak VIS (`42.6` vs `4.0`, `n = 277/277`), and higher NT-proBNP (`n = 187/277`; all Kruskal–Wallis & Wilcoxon `p < 0.001`) despite unchanged CPB duration (`p = 0.983`).
  - Time-aligned Risk Set B renal-only composite RRs remained elevated across complete-case and plausible bounds (`4.13` [plausible `3.84–3.93`] MIMIC-IV; `5.43` [plausible `3.89–4.46`] eICU-CRD). Secondary matched-boundary 48-h models (eICU in-ICU `n = 6,236`, extended `n = 8,414`; Renji still-in-CSICU `n = 259`, `C 0.7982, O:E 2.45`) confirmed robustness to loop-diuretic removal and SOFA replacement alongside marked centre-level calibration heterogeneity.

---

## 2. Repository Script Inventory

| Module | Exact Relative Path | Purpose |
| :--- | :--- | :--- |
| **SQL Cohort & Timeseries** | `sql/mimic/` (`01`–`03`), `sql/eicu/` (`01`–`03`) | DuckDB/PostgreSQL cohort selection, KDIGO/KRT extraction, 12-h window panels |
| **Extraction Runner** | `src/python/run_extraction.py` | End-to-end DuckDB extraction (`--mode mock` / `--mode real`) |
| **Discovery Trajectory** | `src/r/01_trajectory_lcmm.R` | MIMIC-IV `multlcmm` fitting & frozen parameter export (`lcmm_summary.json`) |
| **Competing Risk & 48-h Base** | `src/r/02_competing_risk.R`, `src/r/03b_incremental_value_and_bridge.R` | Core 72-h Fine–Gray and 48-h baseline scripts |
| **Renji CSICU Core Suite** | `run_csicu_validation.py`, `src/r/csicu/export_frozen_mimic_early_models.R`, `src/r/csicu/csicu_external_validation.R`, `src/python/csicu/preprocess.py`, `src/python/csicu/privacy.py` | Renji workbook defensive formula recomputation, frozen validation, and automated IRB/DUA privacy guard |
| **Final v6 Targeted & Patch Suite** | `src/eclinmed/v6_final/v6_01_final_targeted_checks.py` (+ `v6_01_stats.R`) | US ICD/text eligibility audit, timely `<=72-h` 5-cov benchmarks, 4-weight & 4-stratum pathway standardisation, cross-cohort additive interaction, calibration curves, 2×2 missingness & zero-coef counterfactual, time-aligned renal composite, and 48-h no-diuretic / both-missing audits |
| | `src/eclinmed/v6_final/v6_01b_patch_equal_budget_ci.R` | Standalone fast 1,000-replicate hospital-cluster bootstrap patch for Stage 3 A & B equal-review-budget CIs (`n_boot_valid == 1000` assertion) |
| **Final v6 Submission Pack** | `src/eclinmed/v6_final/build_v6_master_and_tables.py` | Single-source-of-truth `v6_master_numbers.json`, Supplementary Tables `S1–S13` (incl. `S1_Eligibility_Codes_and_Timing`), and Source Data (`Fig1–Fig4`) |
| | `src/eclinmed/v6_final/render_v6_figures.py` (+ `render_v6_figures.R`) | Publication-grade 4-figure vector PDF (`cairo_pdf`) + 300 dpi PNG renderer + automated QA |
| | `src/eclinmed/v6_final/fetch_v6_verified_references.py` | Live Crossref & NCBI PubMed API verifier for all 48 references |
| | `src/eclinmed/v6_final/build_v6_manuscript_and_pack.py` | Programmatic builder for v6 Main Manuscript, Cover Letter, TRIPOD+AI Checklist, 14-file `Upload_Ready_Pack/`, and 15-gate global QA |
| **Prior Anchored & Audit Suites** | `src/eclinmed/v5_final/`, `src/eclinmed/v4_final/`, `src/eclinmed/v3_unified/`, `src/audit/` (`audit_01`–`audit_06`) | Prior v5/v4/v3 pipelines and Round-1/Round-2 read-only audit scripts (retained unmodified for full traceability) |

---

## 3. Environment, Public Sanitized Outputs & Privacy Governance

- **Environment lockfiles**:
  - Python (`>=3.10`): `pyproject.toml`, `requirements.txt` (`duckdb`, `pandas`, `pyarrow`, `openpyxl`, `python-docx`, `python-dotenv`, `pytest`).
  - R (`4.5.x`): `lcmm`, `cmprsk`, `survival`, `grf`, `sandwich`, `lmtest`, `mvtnorm`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `jsonlite`, `nanoparquet`.
- **Public sanitized aggregate outputs** (PhysioNet DUA `<10` small-cell masked, zero patient IDs/timestamps/extrema):
  - `results/v6_final/v6_01_targeted_checks.json`
  - `results/v5_final/v5_01_core_revisions.json`, `results/v5_final/v5_02_unified_48h.json`, `results/v5_final/csicu_masked/v5_03_csicu_final.json` & `v5_03_csicu_privacy_audit.json`
  - Prior sanitized outputs under `results/v4_final/`, `results/v3_unified/`, `results/audit_round1/`, and `results/audit_round2/`
- **Strict `.gitignore` exclusions**:
  - Raw databases & private hospital data (`mimic-iv-3.1/`, `eicu数据库/`, `data/raw/`, `data/processed/`, `private_hospital_data/`, `*CSICU_300*`).
  - Binary model objects (`models/frozen/**/*.rds`, embedding training matrices).
  - Unmasked Renji outputs (`results/v5_final/v5_03_csicu_final.json`, `results/v4_final/v4_03_csicu_final.json`, `results/v3_unified/v3_04_csicu_unified.json`, `results/**/real_unmasked/`) and local submission packages (`submission_*/`, `submission_eclinicalmedicine_v6/`).

---

## 4. Zero-Credential One-Click Verification (`--mode mock`)

All pipelines run end-to-end on synthetic data under `data/mock/` and `.env.mock` with zero credentials:

```zsh
pytest tests/test_csicu_external_validation.py
python src/eclinmed/v6_final/v6_01_final_targeted_checks.py --mode mock --n-boot 40
Rscript src/eclinmed/v6_final/v6_01b_patch_equal_budget_ci.R --mode mock --n-boot 40 --target-json results/v6_final/mock_test/v6_01_targeted_checks.json
```

---

## 5. Archived Exploratory Modules

The following exploratory modules from earlier drafts are **excluded from the *eClinicalMedicine* clinical manuscript** and retained strictly for historical traceability:
- Target trial emulation (atorvastatin) & acetazolamide exploratory bridge: `src/r/03_tte_atorvastatin.R`, `sql/*/04_tte_drug_exposure.sql`
- Exploratory genetics / Mendelian randomisation / scRNA-seq modules: `src/python/omics/`, `src/r/omics/`
- Legacy multi-panel manuscript assemblers: `src/r/manuscript/`
