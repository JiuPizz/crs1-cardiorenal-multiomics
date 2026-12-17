# Serum Creatinine Trajectories and Subsequent Kidney Replacement Therapy Among Critically Ill Patients With Cardiac Disease Across Three Cohorts

> **Target journal**: *eClinicalMedicine* (The Lancet Discovery Science) — Final Release (`v2.3-eClinicalMedicine`)  
> **Study scope**: **193 trajectory-included hospitals across two continents** (**18,116** trajectory-assigned critically ill adults with cardiac disease):
> - **Development**: MIMIC-IV v3.1 (1 US tertiary hospital, `2008–2022`, `n = 8,612`; `53.5%` dedicated cardiac/CSICU; 72-h Risk Set A in index ICU `n = 4,252`; Risk Set B hospital-wide extended capture `n = 7,777`; exact overlap `A ∩ B = 4,238`, `B \ A = 3,539`, `A \ B = 14`; 48-h Suite A48 `n = 6,161`, Suite B48_extended `n = 8,162`)
> - **Multi-centre external validation**: eICU-CRD v2.0 (`2014–2015`; `208` raw US hospitals -> `191` trajectory-included hospitals, `n = 9,216`; `31.4%` dedicated cardiac/CSICU; 72-h Risk Set A `184` hospitals, `n = 4,255`; Risk Set B `189` hospitals, `n = 7,609`; `A ∩ B = 4,255`, `B \ A = 3,354`, `A \ B = 0`; 48-h Suite A48 `188` hospitals, `n = 6,236`; Suite B48_extended `189` hospitals, `n = 8,414`)
> - **Cross-continental specialty-ICU validation**: Renji Hospital Cardiovascular Surgery ICU (CSICU), Shanghai Jiao Tong University School of Medicine (1 China specialty hospital, `Sept 2024–June 2026`, `n = 288` analysed on a `288 x 6` scheduled 12-h grid; 1-marker pre-CRRT physiology `n = 277`; 48-h landmark `n = 278` [`n = 259` still in CSICU]; 72-h exploratory landmark `n = 266`; IRB Approval No. `RJ-202612036`)

---

## 1. Study Architecture & Final Anchored Findings (`v5_final`)

```text
  [Primary: 0-72 h Creatinine-Anchored Trajectories]    [Reconciled Observation Boundaries]    [Primary 72-h Stratification & Benchmarking]
  Locked MIMIC-IV Winsor/Z-scale + multlcmm (K=3)  -->  Risk Set A: Still in index ICU    -->  Strict t<=72 h physiological KDIGO (no RRT trigger)
  Stable / Recovering / Worsening trajectories          Risk Set B: Extended cross-ICU         Formal pathway-standardised stage 3 ARDs + 4-state 72-h status
  1-marker SCr ablation (>99.2% across 3 cohorts)                   & hospital ICD KRT         External 72-h benchmark overall & in stage 3 (+ raw_missing audit)

  [Physiological Anchoring: Renji CSICU]                [Secondary: Matched 48-h Suites]       [Calibration & Deployment Governance]
  1-marker SCr excl. <=72 h CRRT, pre-CRRT windows -->  Suite A48 (in index ICU) &        -->  External eICU (n=6,236 / 8,414) & Renji (n=278 / 259)
  Preop LVEF, invasive CVP, peak VIS, RPP (p<0.001)     Suite B48_extended (hospital-wide)     No-SOFA & strict t<=48 h bilirubin/platelet checks (diff = 0.0)
  LVEF missingness bias & v3->v4 KDIGO forensics        6 aligned strategies (a..d2+pWors)     100%-aligned centre-level O:E heterogeneity & local-Z audit
```

### Key Reproducible Aggregate Highlights (`results/v5_final/` & `results/v4_final/`)
- **Exact A/B reconciliation & primary 72-h competing-risk associations (locked 7-covariate US matrix; all eICU CIs via 1,000-rep hospital-cluster bootstrap)**:
  - **Risk Set A (still in index ICU at 72 h)**: MIMIC-IV (`n = 4,252`, `146` KRT events) worsening vs stable `sHR 4.88 (95% CI 3.46–7.00)`; eICU-CRD (`n = 4,255`, `184` hospitals, `108` events) `sHR 5.21 (3.23–7.87)`. Dedicated cardiac/CSICU Risk Set A subsets: MIMIC-IV `sHR 6.24 (4.02–9.52)` (stage 3 ARD `+13.26 pp`); eICU-CRD `sHR 4.58 (2.21–9.03)` (stage 3 ARD `+10.70 pp`).
  - **Risk Set B (hospital-wide extended capture)**: MIMIC-IV (`n = 7,777`, `228` events; ICD `chartdate 00:00/12:00/23:59` sensitivity `227/228/227` events, `sHR 4.78–4.80`) `sHR 4.78 (3.66–6.30)`; eICU-CRD (`n = 7,609`, `189` hospitals, `146` events) `sHR 5.54 (3.68–8.34)`. Same-denominator strict CRRT: MIMIC `sHR 6.03`, eICU `sHR 5.19 (3.00–8.58)`. Positive-intake hospital overlap audit confirmed `0` overlap between the `55` zero-intake and `14` zero-treatment eICU hospitals (`48/55` had `>=80%` treatment coverage; Risk Set A interaction `p = 0.039`).
- **Peak physiological AKI stage 3 pathway standardisation, 4-state 72-h status & simple rule**:
  - **Crude vs pathway-standardised ARDs**: Within Risk Set A AKI stage 3, crude ARDs (`+9.08 pp` MIMIC-IV; `+12.50 pp` eICU-CRD; dual-assessable `+9.29` and `+9.57 pp`) halved after formal direct pathway standardisation to **`+4.32 pp (-0.15 to +8.86, p = 0.064)`** in MIMIC-IV and **`+4.60 pp (-0.09 to +10.21, p = 0.062)`** in eICU-CRD, reaching significance in Risk Set B (**`+4.43 pp [p = 0.040]`** and **`+4.32 pp [p = 0.024]`**; 1,000/1,000 draws estimable).
  - **Rebuilt 4-state 72-h AKI status & simple rule**: Still-at-stage-3 ARD was `+14.29 pp` in eICU-CRD vs `+2.88 pp` in MIMIC-IV, whereas downgraded-to-stage-1–2 ARD was `+9.81 pp` in MIMIC-IV vs `+3.83 pp` in eICU-CRD. Within stage 3, the simple binary rule `'SCr reached stage 3'` achieved higher sensitivity than worsening trajectory in both cohorts, and equal-budget `m_raw_all` outperformed worsening trajectory.
- **External 72-h locked benchmarking (MIMIC-IV fitted, frozen to eICU-CRD) & `raw_missing` calibration audit**:
  - Within Risk Set A AKI stage 3 (`n = 716`, `126` hospitals), `m_raw_all` jumped Uno C from `0.6604` (`m0`) to `0.7772` (`ΔC +0.1168, p = 0.004`), whereas adding 4-marker trajectories yielded no consistent gain overall (`ΔC +0.0004, p = 0.812`) or in stage 3 (`ΔC +0.0048, p = 0.320`); 1-marker common-subset results (`n = 4,230`, `183` hospitals; `m_raw_all_common C 0.8199`) were identical.
  - Dropping `raw_missing` (eICU 72-h UO missingness `23.0%` vs MIMIC `0.5%`, frozen MIMIC `raw_missing sHR 4.15`) lifted overall Risk Set A `O:E` from `0.53` to `0.78` (`C 0.8244`) and stage 3 `O:E` from `0.53` to `0.74`.
- **Renji CSICU physiological anchoring & forensics**:
  - Under 1-marker SCr classes excluding `<=72-h` CRRT on pre-CRRT windows (`n = 277`), worsening vs stable tracked lower preoperative LVEF (`35%` vs `48%`, `n = 237/277`), higher invasive CVP (`13.8` vs `10.9 mmHg`, `n = 275/277`), lower RPP (`58.9` vs `66.6 mmHg`), higher peak VIS (`42.6` vs `4.0`, `n = 277/277`), and higher NT-proBNP (`n = 187/277`; all `p < 0.001`), unaffected by LVEF missingness bias (`245` vs `43` full; post-72-h CRRT Fisher `p = 0.369`). Reclassification forensics (`n = 266`) traced all `63/63` v3->v4 stage 2–3 downgrades exclusively to omitting chart-adjudicated 48-h KDIGO.
- **Secondary unified-boundary 48-h landmark evaluation (`t <= 48.0 h`, perturbation invariance `= 0.0`)**:
  - **Suite A48 (in index ICU; eICU `n = 6,236`, `188` hospitals, `157` KRT)**: `b_8var C 0.7964 (O:E 1.62)` -> `c 0.8058 (O:E 1.58, ΔC +0.0093, p < 0.001)`, `d2 0.7931 (O:E 1.56)`; strict-48-h bilirubin/platelets (`rawphys48`) matched primary `c` (`0.8056, p = 0.902`).
  - **Suite B48_extended (hospital-wide; eICU `n = 8,414`, `189` hospitals, `198` KRT)**: matching boundaries aligned overall `O:E` (`b_8var 0.95`, `c 0.94`, `d2 0.91` with slope `1.01`; `c` Uno C `0.8204`, `ΔC +0.0046`), yet `c vs b_8var` paired `ΔDCA` crossed zero across `5–15%` thresholds and centre-level `O:E` varied widely across cohort-size tertiles (`0.17–1.11` in `B48_extended`; `0.39–1.86` in `A48`).

---

## 2. Repository Script Inventory

| Module | Exact Relative Path | Purpose |
| :--- | :--- | :--- |
| **SQL Cohort & Timeseries** | `sql/mimic/` (`01`–`03`), `sql/eicu/` (`01`–`03`) | DuckDB/PostgreSQL cohort selection, KDIGO/KRT extraction, 12-h window panels |
| **Extraction Runner** | `src/python/run_extraction.py` | End-to-end DuckDB extraction (`--mode mock` / `--mode real`) |
| **Discovery Trajectory** | `src/r/01_trajectory_lcmm.R` | MIMIC-IV `multlcmm` fitting & frozen parameter export (`lcmm_summary.json`) |
| **Competing Risk & 48-h Base** | `src/r/02_competing_risk.R`, `src/r/03b_incremental_value_and_bridge.R` | Core 72-h Fine–Gray and 48-h baseline scripts |
| **Renji CSICU Core Suite** | `run_csicu_validation.py`, `src/r/csicu/export_frozen_mimic_early_models.R`, `src/r/csicu/csicu_external_validation.R`, `src/python/csicu/preprocess.py`, `src/python/csicu/privacy.py` | Renji workbook defensive formula recomputation, frozen validation, and automated IRB/DUA privacy guard |
| **Final v5 Analysis Suite** | `src/eclinmed/v5_final/v5_01_pathway_std_status72_and_stage3_bench.py` (+ `v5_01_stats.R`) | Exact A/B set reconciliation, 228-vs-231 & ICD `chartdate` audit, dedicated cardiac ICU subset, directional pathway-standardised ARD, 4-state 72-h AKI status, simple rule comparison, Stage 3 72-h benchmarks & `raw_missing` ablation, and 1,000-rep eICU cluster CIs |
| | `src/eclinmed/v5_final/v5_02_prep.py` (+ `v5_02_unified_48h_boundary.R`) | Deterministic `t <= 48.0 h` truncation (perturbation invariance `= 0.0`), matched Suites A48 & B48_extended, no-SOFA & `rawphys48` sensitivities, 200-draw tie-broken alerts, and 100%-aligned centre-level calibration |
| | `src/eclinmed/v5_final/run_csicu_v5_final.py` (+ `v5_03_csicu_final.R`) | Renji LVEF missingness bias audit, `n = 266` v3->v4 KDIGO reclassification forensics, and unified-boundary A48/B48_extended harmonised evaluation |
| **Final v5 Submission Pack** | `src/eclinmed/v5_final/build_v5_master_and_tables.py` | Single-source-of-truth `v5_master_numbers.json`, Supplementary Tables `S1–S12`, and Source Data (`Fig1–Fig4`) with zero silent defaults |
| | `src/eclinmed/v5_final/render_v5_figures.py` (+ `render_v5_figures.R`) | Publication-grade 4-figure vector PDF (`cairo_pdf`) + 300 dpi PNG renderer + automated QA |
| | `src/eclinmed/v5_final/fetch_v5_verified_references.py` | Live Crossref & NCBI PubMed API verifier for all 45 references |
| | `src/eclinmed/v5_final/build_v5_manuscript_and_pack.py` | Programmatic builder for v5 Main Manuscript, Cover Letter, TRIPOD+AI Checklist, 14-file `Upload_Ready_Pack/`, and 13-gate global QA |
| **Prior Anchored & Audit Suites** | `src/eclinmed/v4_final/`, `src/eclinmed/v3_unified/`, `src/audit/` (`audit_01`–`audit_06`), `src/eclinmed/` | Prior v4/v3 pipelines and Round-1/Round-2 read-only audit scripts (retained unmodified for full traceability) |

---

## 3. Environment, Public Sanitized Outputs & Privacy Governance

- **Environment lockfiles**:
  - Python (`>=3.10`): `pyproject.toml`, `requirements.txt` (`duckdb`, `pandas`, `pyarrow`, `openpyxl`, `python-docx`, `python-dotenv`, `pytest`).
  - R (`4.5.x`): `lcmm`, `cmprsk`, `survival`, `grf`, `sandwich`, `lmtest`, `mvtnorm`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `jsonlite`, `nanoparquet`.
- **Public sanitized aggregate outputs** (PhysioNet DUA `<10` small-cell masked, zero patient IDs/timestamps/extrema):
  - `results/v5_final/v5_01_core_revisions.json`
  - `results/v5_final/v5_02_unified_48h.json`
  - `results/v5_final/csicu_masked/v5_03_csicu_final.json` & `results/v5_final/csicu_masked/v5_03_csicu_privacy_audit.json`
  - Prior sanitized outputs under `results/v4_final/`, `results/v3_unified/`, `results/audit_round1/`, and `results/audit_round2/`
- **Strict `.gitignore` exclusions**:
  - Raw databases & private hospital data (`mimic-iv-3.1/`, `eicu数据库/`, `data/raw/`, `data/processed/`, `private_hospital_data/`, `*CSICU_300*`).
  - Binary model objects (`models/frozen/**/*.rds`, embedding training matrices).
  - Unmasked Renji outputs (`results/v5_final/v5_03_csicu_final.json`, `results/v4_final/v4_03_csicu_final.json`, `results/v3_unified/v3_04_csicu_unified.json`, `results/**/real_unmasked/`) and local submission packages (`submission_*/`, `submission_eclinicalmedicine_v5/`).

---

## 4. Zero-Credential One-Click Verification (`--mode mock`)

All pipelines run end-to-end on synthetic data under `data/mock/` and `.env.mock` with zero credentials:

```zsh
pytest tests/test_csicu_external_validation.py
python src/eclinmed/v5_final/v5_01_pathway_std_status72_and_stage3_bench.py --mode mock --n-boot 50
Rscript src/eclinmed/v5_final/v5_02_unified_48h_boundary.R --mode mock --n-boot 50 --num-trees 100
python src/eclinmed/v5_final/run_csicu_v5_final.py --mode mock --mask-small-cells --n-boot 50
```

---

## 5. Archived Exploratory Modules

The following exploratory modules from earlier drafts are **excluded from the *eClinicalMedicine* clinical manuscript** and retained strictly for historical traceability:
- Target trial emulation (atorvastatin) & acetazolamide exploratory bridge: `src/r/03_tte_atorvastatin.R`, `sql/*/04_tte_drug_exposure.sql`
- Exploratory genetics / Mendelian randomisation / scRNA-seq modules: `src/python/omics/`, `src/r/omics/`
- Legacy multi-panel manuscript assemblers: `src/r/manuscript/`
