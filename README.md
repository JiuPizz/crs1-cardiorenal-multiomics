# Serum Creatinine Trajectories and Subsequent Kidney Replacement Therapy Within Acute Kidney Injury Stages in Cardiac Critical Care Across Three Cohorts

> **Target journal**: *eClinicalMedicine* (The Lancet Discovery Science) — Final Release (`v2.2-eClinicalMedicine`)  
> **Study scope**: **193 trajectory-included hospitals across two continents** (**18,116** trajectory-assigned adult ICU admissions):
> - **Development**: MIMIC-IV v3.1 (1 US tertiary hospital, `n = 8,612`; 48-h landmark `n = 8,163`; 72-h Risk Set A in index ICU `n = 4,252`; Risk Set B hospital-wide extended capture `n = 7,777`)
> - **Multi-centre external validation**: eICU-CRD v2.0 (`208` raw US hospitals -> `191` trajectory-included hospitals, `n = 9,216`; 48-h landmark `189` hospitals, `n = 8,418`; 72-h Risk Set A `184` hospitals, `n = 4,255`; Risk Set B `189` hospitals, `n = 7,609`)
> - **Cross-continental specialty-ICU validation**: Renji Hospital Cardiovascular Surgery ICU (CSICU), Shanghai Jiao Tong University School of Medicine (1 China specialty hospital, `Sept 2024–June 2026`, `n = 288` analysed on a `288 x 6` scheduled 12-h grid; 48-h landmark `n = 278`; 72-h landmark `n = 266`; IRB Approval No. `RJ-202612036`)

---

## 1. Study Architecture & Final Anchored Findings (`v4_final`)

```text
  [Primary: 0-72 h Creatinine-Anchored Trajectories]    [Dual Observation Boundaries]          [Primary 72-h Stratification & Benchmarking]
  Locked MIMIC-IV Winsor/Z-scale + multlcmm (K=3)  -->  Risk Set A: Still in index ICU    -->  Strict t<=72 h physiological KDIGO (no RRT trigger)
  Pre-KRT paired Class 2 decline (100% of pairs)        Risk Set B: Extended cross-ICU         Within-Stage-3 & persistent Stage-3 ARDs + Howitt pathways
  1-marker SCr ablation (>99.2% across 3 cohorts)                   & hospital ICD KRT         External 72-h benchmark vs m_raw_all (routine markers)

  [Physiological Anchoring: Renji CSICU]                [Secondary: Strictly Truncated 48 h]   [Calibration & Deployment Governance]
  1-marker SCr excl. <=72 h CRRT, pre-CRRT windows -->  t<=48 h predictors (diff = 0.0000)-->  External eICU (n=8,418, 189 hosps) & Renji (n=278)
  Preop LVEF, invasive CVP, peak VIS, RPP (p<0.001)     6 aligned strategies (a, b_8var, c,    Paired cluster ΔDCA (5%, 10%, 15%) & 200-draw alerts
  Fixed-Winsorisation scaling counterfactual audit      d1, d2, d2+pC3); 5-fold MIMIC CV       Non-outcome centre-level O:E calibration heterogeneity
```

### Key Reproducible Aggregate Highlights (`results/v4_final/`)
- **Primary 72-h landmark competing-risk stratification (locked 7-covariate US matrix, dual competing risks)**:
  - **Risk Set A (still in index ICU at 72 h)**: MIMIC-IV (`n = 4,252`, `146` KRT events) Class 3 vs Class 1 `sHR 4.88 (95% bootstrap CI 3.46–7.00)`; eICU-CRD (`n = 4,255`, `184` hospitals, `108` events) `sHR 5.21 (1,000-rep hospital-cluster CI 3.23–7.87)`.
  - **Risk Set B (hospital-wide extended capture)**: MIMIC-IV (`n = 7,777`, `228` events = `146` index + `22` later ICU + `60` hospital ICD) `sHR 4.78 (3.66–6.30)`; eICU-CRD (`n = 7,609`, `189` hospitals, `146` events = `108/109` index + `37` later ICU) `sHR 5.54 (3.68–8.34)`. Strict CRRT on the identical locked Risk Set B denominator: MIMIC `sHR 6.03` (`158` events), eICU `sHR 5.19` (`70` events).
  - **Within strict `t <= 72 h` physiological KDIGO Stage 3 AKI (Class 3 vs Class 1 ARD)**: Risk Set A MIMIC-IV `+9.08 pp (4.98 to 13.64)` (`34.2%` pop -> `57.1%` KRT), eICU-CRD `+12.50 pp (6.32 to 19.74)` (`25.0%` -> `56.6%`); consistent in Risk Set B (`+9.12` / `+12.42 pp`) and persistent Stage 3 AKI at 72 h (`+6.90` / `+14.51 pp`). Howitt pathway decomposition showed UO-only Stage 3 dominance in MIMIC-IV (`+8.67 pp`) vs dual-channel (`+18.81 pp`) and SCr-only without assessable UO (`+22.38 pp`) in eICU-CRD.
- **External 72-h multivariable benchmark (MIMIC-IV fitted, frozen to eICU-CRD)**:
  - Adding routine 72-h dynamic kidney markers (`m_raw_all`: 72-h last SCr, 0–72-h ΔSCr, UO) to `m0` raised Uno IPCW C-index from `0.7724` to `0.8109` (Risk Set A) and `0.7547` to `0.8205` (Risk Set B). Adding 4-marker or 1-marker trajectory classes to `m_raw_all` yielded no external discrimination gain (Set A 4-marker `ΔC +0.0004, p = 0.896`; Set B `+0.0020, p = 0.240`; 1-marker Set A `+0.0016, p = 0.556`).
- **Physiological anchoring & ablation**:
  - Common-sample 1-marker creatinine ablation reproduced `99.22%` (MIMIC-IV, `n = 8,576`), `99.29%` (eICU-CRD, `n = 9,078`), and `100.0%` (Renji, `n = 288`) of 4-marker assignments.
  - In Renji CSICU (CRRT-only registry), restricting to 1-marker SCr classes excluding `<=72 h` CRRT on strictly pre-CRRT windows (`n = 277`) preserved lower preoperative LVEF (`35%` vs `48%`), higher invasive CVP (`13.8` vs `10.9 mmHg`), higher peak VIS (`42.6` vs `4.0`), and lower RPP (`58.9` vs `66.6 mmHg`; all Kruskal–Wallis `p < 0.001`). Exploratory 72-h CRRT (`n = 266`, `9` events: `3/206`, `1/19`, `5/41`): parsimonious `sHR 12.28 (3.39–44.55)`, 6-covariate Firth `sHR 10.98 (2.20–62.34)`.
- **Secondary 48-h landmark evaluation (aligned `b_8var` benchmark, `eICU n = 8,418` across `189` hospitals)**:
  - MIMIC-IV 5-fold nested cross-fitting: `b_8var` `0.8656`, `c` `0.8623`, `d2` `0.8823`.
  - External eICU-CRD primary ICD-free: `b_8var` `0.8115` -> `c` `0.8207` (`ΔC +0.0091`, `p < 0.001`; `d2+pC3 vs d2` `+0.0009`), paired ΔDCA 95% CIs crossing zero across 5–15% thresholds, and systematic underprediction (`O:E 1.77` eICU primary, `2.11` eICU harmonised, `3.03` Renji harmonised) with wide non-outcome centre-level calibration heterogeneity.

---

## 2. Repository Script Inventory

| Module | Exact Relative Path | Purpose |
| :--- | :--- | :--- |
| **SQL Cohort & Timeseries** | `sql/mimic/` (`01`–`03`), `sql/eicu/` (`01`–`03`) | DuckDB/PostgreSQL cohort selection, KDIGO/KRT extraction, 12-h window panels |
| **Extraction Runner** | `src/python/run_extraction.py` | End-to-end DuckDB extraction (`--mode mock` / `--mode real`) |
| **Discovery Trajectory** | `src/r/01_trajectory_lcmm.R` | MIMIC-IV `multlcmm` fitting & frozen parameter export (`lcmm_summary.json`) |
| **Competing Risk & 48-h Base** | `src/r/02_competing_risk.R`, `src/r/03b_incremental_value_and_bridge.R` | Core 72-h Fine–Gray and 48-h baseline scripts |
| **Renji CSICU Core Suite** | `run_csicu_validation.py`, `src/r/csicu/export_frozen_mimic_early_models.R`, `src/r/csicu/csicu_external_validation.R`, `src/python/csicu/preprocess.py`, `src/python/csicu/privacy.py` | Renji workbook defensive formula recomputation, frozen validation, and automated IRB/DUA privacy guard |
| **Final v4 Analysis Suite** | `src/eclinmed/v4_final/v4_01_boundary_kdigo72_and_bench.py` (+ `v4_01_kdigo72_reg.R`) | Dual Risk Sets A & B, cross-ICU/hospital ICD capture, strict `t <= 72 h` KDIGO rebuild, Howitt pathways, persistence, 72-h external benchmarks & renal composite timing |
| | `src/eclinmed/v4_final/v4_02_prep.py` (+ `v4_02_strict48_alignment.R`) | Strict `t <= 48 h` features, 100%-aligned `b_8var` primary/harmonised/CKD-9/de-diuretic/in-ICU suites, MIMIC 5-fold nested CV, `<=48 h` identifiability & 189-hospital non-outcome O:E |
| | `src/eclinmed/v4_final/run_csicu_v4_final.py` (+ `v4_03_csicu_final.R`) | Renji CRRT-only schema & baseline SCr source audit, 1-marker pre-CRRT physiology (`n = 277`), day-28 SCr unassessability bounds, and harmonised `b_8var` 48-h evaluation |
| **Final v4 Submission Pack** | `src/eclinmed/v4_final/build_v4_master_and_tables.py` | Single-source-of-truth `v4_master_numbers.json`, Supplementary Tables `S1–S12`, and Source Data (`Fig1–Fig4`) with zero silent defaults |
| | `src/eclinmed/v4_final/render_v4_figures.py` (+ `render_v4_figures.R`) | Publication-grade 4-figure vector PDF (`cairo_pdf`) + 300 dpi PNG renderer + automated QA |
| | `src/eclinmed/v4_final/fetch_v4_verified_references.py` | Live Crossref & NCBI PubMed API verifier for all 40 references |
| | `src/eclinmed/v4_final/build_v4_manuscript_and_pack.py` (+ `v4_docx_utils.py`) | Programmatic builder for v4 Main Manuscript, Cover Letter, TRIPOD+AI Checklist, 14-file `Upload_Ready_Pack/`, and 11-gate QA |
| **Prior Unified & Audit Suites** | `src/eclinmed/v3_unified/`, `src/audit/` (`audit_01`–`audit_06`), `src/eclinmed/` | Earlier unified v3 pipeline and Round-1/Round-2 read-only audit scripts (retained unmodified for traceability) |

---

## 3. Environment, Public Sanitized Outputs & Privacy Governance

- **Environment lockfiles**:
  - Python (`>=3.10`): `pyproject.toml`, `requirements.txt` (`duckdb`, `pandas`, `pyarrow`, `openpyxl`, `python-docx`, `python-dotenv`, `pytest`).
  - R (`4.5.x`): `lcmm`, `cmprsk`, `survival`, `grf`, `sandwich`, `lmtest`, `mvtnorm`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `jsonlite`, `nanoparquet`.
- **Public sanitized aggregate outputs** (PhysioNet DUA `<10` small-cell masked, zero patient IDs/timestamps/extrema):
  - `results/v4_final/v4_01_boundary_kdigo72_bench.json`
  - `results/v4_final/v4_02_strict48_alignment.json`
  - `results/v4_final/csicu_masked/v4_03_csicu_final.json` & `results/v4_final/csicu_masked/v4_03_csicu_privacy_audit.json`
  - Prior sanitized outputs under `results/v3_unified/`, `results/audit_round1/`, and `results/audit_round2/`
- **Strict `.gitignore` exclusions**:
  - Raw databases & hospital data (`mimic-iv-3.1/`, `eicu数据库/`, `data/raw/`, `data/processed/`, `private_hospital_data/`, `*CSICU_300*`).
  - Binary model objects (`models/frozen/**/*.rds`, embedding training matrices).
  - Unmasked Renji outputs (`results/v4_final/v4_03_csicu_final.json`, `results/v3_unified/v3_04_csicu_unified.json`, `results/**/real_unmasked/`) and local submission packages (`submission_*/`, `submission_eclinicalmedicine_v4/`).

---

## 4. Zero-Credential One-Click Verification (`--mode mock`)

All pipelines run end-to-end on synthetic data under `data/mock/` and `.env.mock` with zero credentials:

```zsh
pytest tests/test_csicu_external_validation.py
python src/eclinmed/v4_final/v4_01_boundary_kdigo72_and_bench.py --mode mock --n-boot 50
python src/eclinmed/v4_final/v4_02_prep.py --mode mock
Rscript src/eclinmed/v4_final/v4_02_strict48_alignment.R --mode mock --n-boot 50 --num-trees 100
python src/eclinmed/v4_final/run_csicu_v4_final.py --mode mock --mask-small-cells --n-boot 50
```

---

## 5. Archived Exploratory Modules

The following exploratory modules from earlier drafts are **excluded from the *eClinicalMedicine* clinical manuscript** and retained strictly for historical traceability:
- Target trial emulation (atorvastatin) & acetazolamide exploratory bridge: `src/r/03_tte_atorvastatin.R`, `sql/*/04_tte_drug_exposure.sql`
- Exploratory genetics / Mendelian randomisation / scRNA-seq modules: `src/python/omics/`, `src/r/omics/`
- Legacy multi-panel manuscript assemblers: `src/r/manuscript/`
