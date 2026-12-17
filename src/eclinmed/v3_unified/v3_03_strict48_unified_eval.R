#!/usr/bin/env Rscript
# ==============================================================================
# v3_03_strict48_unified_eval.R
# Single Source of Truth (Script 3 of 4) for final peer-review re-computation:
#
#   1. End-to-end physical t <= 48.0 h zero-leakage feature rebuild (calls
#      v3_03_strict48_prep.py into a 0700 temp dir destroyed on exit):
#      - Physical t <= 48 h truncation across all labs, UO, I/O, vitals, weight,
#        vasoactives, diuretics; strict <= 48 h eICU weight (no dischargeweight)
#      - Independent bidirectional strict <= 48 h KDIGO
#      - Discharge-billing ICD removal (+ eICU strict <= 48 h pre-admission comparator)
#      - Evaluates ALL eligible 48h cohort_wide stays (no 72h trajectory conditioning!)
#      - Full end-to-end perturbation invariance test on BOTH features AND predicted
#        probabilities across all 6 frozen models (`leakage_invariance_test_pass: true`)
#
#   2. Zero two-stage optimism + truly fair same-input comparators:
#      - Stage-1 MIMIC-IV 0-48h Class 3 classifier uses STRICT OOB (GRF) / 5-fold OOF
#        (Logistic) probabilities for Stage-2 MIMIC training (NEVER `newdata = train`!)
#      - 6 purely frozen (zero local recalibration) strategies exported to
#        `models/frozen/<mode>/v3_strict48_models.rds`:
#          a: strict 48h KDIGO alone
#          b: strict 48h ICD-free clinical benchmark (+ ICD-included 9-var comparator)
#          c: b + frozen P(Class 3, 0-48h)
#          d1_all: ALL shared strict-48h raw features (INCL. strict 48h KDIGO) -> KRT Logistic
#          d2_all: ALL shared strict-48h raw features (INCL. strict 48h KDIGO) -> KRT GRF
#          d2_all_plus_c3: exact same features as d2_all + frozen P(Class 3, 0-48h)
#      - Plus 3-cohort harmonized feature set (unified 4-window SCr slope + baseline SOFA)
#
#   3. Unified evaluation, cross-checked Uno C, paired 1,000-rep hospital-cluster
#      bootstrap, 200-draw tie-broken alert workload (100 & 150 / 1,000), and
#      strictly NON-CIRCULAR eICU center-level calibration heterogeneity (study
#      cohort size tertiles, hospital bed-size/teaching attributes if available,
#      and positive intake completeness strata — ZERO outcome-defined strata!).
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(grf)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
  library(nanoparquet)
})

T0_START <- proc.time()[["elapsed"]]
log_ts <- function(msg) {
  cat(sprintf("[%s] [v3_03] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
  flush.console()
}

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

MODE        <- tolower(get_arg("--mode", "mock"))
if (!(MODE %in% c("mock", "real"))) stop("--mode must be mock or real")
OUTDIR      <- get_arg("--outdir", "results/v3_unified")
N_BOOT      <- as.integer(get_arg("--n-boot", if (MODE == "mock") "40" else "1000"))
CORES       <- max(1L, as.integer(get_arg("--cores", if (MODE == "mock") "2" else "8")))
NUM_TREES   <- as.integer(get_arg("--num-trees", if (MODE == "mock") "300" else "1500"))
TIE_DRAWS   <- as.integer(get_arg("--tie-draws", "200"))
SEED        <- 20261216L
set.seed(SEED)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
MODEL_DIR <- file.path("models", "frozen", MODE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c("calc_auroc", "calc_auprc", "calc_uno_fg_ipcw_cindex", "calc_harrell_cindex", "calc_cnri_idi")
)

SMALL_CELL <- 10L
mask_n <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (n > 0L && n < SMALL_CELL) "<10" else n
}
pct_safe <- function(k, d) {
  k <- as.integer(k); d <- as.integer(d)
  if (is.na(d) || d <= 0L) return(NA_real_)
  if (k > 0L && k < SMALL_CELL) return(NA_real_)
  round(100.0 * k / d, 2)
}
med_iqr_masked <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < SMALL_CELL) return(list(n_masked = mask_n(n), median = NULL, q25 = NULL, q75 = NULL, note = "suppressed (<10)"))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_n(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}

assert_no_forbidden_keys <- function(obj) {
  forbidden <- c("min", "max", "minimum", "maximum", "subject_id", "hadm_id", "stay_id",
                 "cohort_stay_id", "patientunitstayid", "uniquepid", "hospitalid", "patient_id")
  walk <- function(x) {
    if (is.list(x)) {
      nms <- names(x)
      if (!is.null(nms)) {
        bad <- intersect(nms, forbidden)
        if (length(bad) > 0L) stop("PRIVACY GUARD blocked keys: ", paste(bad, collapse = ", "))
      }
      for (el in x) walk(el)
    }
  }
  walk(obj)
}

# --- 1. Run physical t <= 48h DuckDB prep + invariance test into 0700 temp dir ---
tmp_dir <- tempfile("v3_03_prep_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
log_ts(sprintf("Running v3_03_strict48_prep.py (mode=%s, N_BOOT=%d, CORES=%d, NUM_TREES=%d)...", MODE, N_BOOT, CORES, NUM_TREES))
rc <- system2(py_bin, c("src/eclinmed/v3_unified/v3_03_strict48_prep.py", "--mode", MODE, "--out-dir", tmp_dir, "--cores", as.character(CORES)))
if (rc != 0L) stop("v3_03_strict48_prep.py failed with exit code ", rc)

prep_audit <- fromJSON(file.path(tmp_dir, "prep_audit.json"), simplifyVector = FALSE)
m_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_clean.parquet")))
m_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_perturbed.parquet")))
e_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_clean.parquet")))
e_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_perturbed.parquet")))

# Load Script 1 locked tables + cohort_wide (to audit stays without 72h traj!) + 0-48h SOFA from timeseries
LOCK_DIR <- file.path("data/processed", MODE, "v3_unified")
m_lock <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "mimic_v3_locked.parquet")))
e_lock <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "eicu_v3_locked.parquet")))
e_hosp_attrs <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "eicu_hospital_attrs.parquet")))
m_wide <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/cohort_wide.parquet")))
e_wide <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/cohort_wide.parquet")))
m_ts   <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet")))
e_ts   <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet")))

# Extract strictly <= 48h (window_idx 0..3) max non-renal SOFA (already physically < 48h!)
sofa_le48 <- function(ts_df) {
  ts_df %>% filter(as.integer(window_idx) <= 3L) %>%
    group_by(cohort_stay_id) %>%
    summarise(sofa48_max = if (any(is.finite(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_, .groups = "drop")
}
m_sf48 <- sofa_le48(m_ts)
e_sf48 <- sofa_le48(e_ts)

# Join ALL cohort_wide stays with locked outcomes & strict-48h features (no 72h traj conditioning for 48h!)
assemble_cohort <- function(wide_df, lock_df, s48_df, sf48_df, is_eicu = FALSE) {
  lock_cols <- c("cohort_stay_id", "traj_class", "v3_acute_krt_onset_hr", "v3_eff_disch_hr",
                 "v3_lm48_at_risk", "v3_lm48_krt28_ev", "v3_lm48_tm_dual", "v3_lm48_st_dual")
  if (is_eicu) lock_cols <- c(lock_cols, "hospitalid", "cohort_n", "tx_cov", "pos_intake_cov", "numbedscategory", "teachingstatus")
  lock_sub <- lock_df[, intersect(lock_cols, names(lock_df)), drop = FALSE]

  d <- wide_df %>%
    select(cohort_stay_id, age_years, gender, baseline_ckd_flag, has_cardiogenic_shock,
           non_renal_sofa_w0, hosp_disch_hr_from_icu, in_hosp_death_hr_from_icu,
           death_in_hosp, icu_los_hours, crrt_onset_hr) %>%
    left_join(lock_sub, by = "cohort_stay_id") %>%
    left_join(s48_df, by = "cohort_stay_id") %>%
    left_join(sf48_df, by = "cohort_stay_id")

  # For the tiny number of cohort_wide stays without a 72h trajectory, compute 48h eligibility directly
  no_lock <- is.na(d$v3_lm48_at_risk)
  if (any(no_lock)) {
    eff_dis <- ifelse(is.finite(d$hosp_disch_hr_from_icu) & d$hosp_disch_hr_from_icu > 0,
                      d$hosp_disch_hr_from_icu, ifelse(is.finite(d$icu_los_hours), d$icu_los_hours, 672.0))
    t_dth <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), d$in_hosp_death_hr_from_icu, NA_real_)
    t_krt <- as.numeric(d$crrt_onset_hr)
    at48 <- (eff_dis > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_krt) | t_krt > 48.0)
    k1 <- is.finite(t_krt) & t_krt > 48.0 & t_krt <= 672.0
    k2 <- is.finite(t_dth) & t_dth > 48.0 & t_dth <= 672.0
    k3 <- (d$death_in_hosp == 0) & is.finite(eff_dis) & eff_dis > 48.0 & eff_dis <= 672.0
    t1 <- ifelse(k1, t_krt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, eff_dis, Inf)
    tev <- pmin(t1, t2, t3, 672.0)
    st <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672.0, 1L, ifelse((t2 <= t3 & t2 <= 672.0) | (t3 <= 672.0), 2L, 0L))
    d$v3_lm48_at_risk[no_lock] <- as.integer(at48[no_lock])
    d$v3_lm48_krt28_ev[no_lock] <- as.integer((st == 1L)[no_lock])
    d$v3_lm48_tm_dual[no_lock] <- pmax(0.05, tev - 48.0)[no_lock]
    d$v3_lm48_st_dual[no_lock] <- st[no_lock]
    d$v3_acute_krt_onset_hr[no_lock] <- t_krt[no_lock]
  }
  d$lead_hr <- ifelse(d$v3_lm48_krt28_ev == 1L & is.finite(d$v3_acute_krt_onset_hr),
                      pmax(0.0, d$v3_acute_krt_onset_hr - 48.0), NA_real_)
  d
}

m_full <- assemble_cohort(m_wide, m_lock, m_s48_clean, m_sf48, is_eicu = FALSE)
m_pert <- assemble_cohort(m_wide, m_lock, m_s48_pert,  m_sf48, is_eicu = FALSE)
e_full <- assemble_cohort(e_wide, e_lock, e_s48_clean, e_sf48, is_eicu = TRUE)
e_pert <- assemble_cohort(e_wide, e_lock, e_s48_pert,  e_sf48, is_eicu = TRUE)

elig_audit <- list(
  mimic_cohort_wide_n_masked = mask_n(nrow(m_full)),
  mimic_without_72h_traj_n_masked = mask_n(sum(is.na(m_full$traj_class))),
  mimic_lm48_total_n_masked = mask_n(sum(m_full$v3_lm48_at_risk == 1L)),
  mimic_lm48_without_72h_traj_n_masked = mask_n(sum(m_full$v3_lm48_at_risk == 1L & is.na(m_full$traj_class))),
  mimic_exited_or_krt_between_48h_and_72h_n_masked = mask_n(sum(m_full$v3_lm48_at_risk == 1L & !(m_full$cohort_stay_id %in% m_lock$cohort_stay_id[m_lock$v3_lm72_at_risk == 1L]))),
  eicu_cohort_wide_n_masked = mask_n(nrow(e_full)),
  eicu_without_72h_traj_n_masked = mask_n(sum(is.na(e_full$traj_class))),
  eicu_lm48_total_n_masked = mask_n(sum(e_full$v3_lm48_at_risk == 1L)),
  eicu_lm48_without_72h_traj_n_masked = mask_n(sum(e_full$v3_lm48_at_risk == 1L & is.na(e_full$traj_class))),
  eicu_exited_or_krt_between_48h_and_72h_n_masked = mask_n(sum(e_full$v3_lm48_at_risk == 1L & !(e_full$cohort_stay_id %in% e_lock$cohort_stay_id[e_lock$v3_lm72_at_risk == 1L])))
)
log_ts(sprintf("48h Eligibility: MIMIC lm48=%d (no-traj=%d) | eICU lm48=%d (no-traj=%d)",
               sum(m_full$v3_lm48_at_risk == 1L), sum(m_full$v3_lm48_at_risk == 1L & is.na(m_full$traj_class)),
               sum(e_full$v3_lm48_at_risk == 1L), sum(e_full$v3_lm48_at_risk == 1L & is.na(e_full$traj_class))))

# --- 2. Build strict-48h feature matrix (with frozen MIMIC medians) ---
build_strict48_features <- function(df, frozen_meds = NULL) {
  b_scr <- as.numeric(df$baseline_scr_s48)
  f_scr <- as.numeric(df$scr_first_s48)
  l_scr <- as.numeric(df$scr_last_s48)
  uo_ml <- as.numeric(df$uo_48h_s48_ml)
  uo_rt <- as.numeric(df$uo_rate_48h_s48)
  fb_ml <- as.numeric(df$net_fb_48h_s48_ml)
  mp    <- as.numeric(df$map_mean_s48)
  lac   <- as.numeric(df$lac_s48)
  sf48  <- ifelse(is.finite(df$sofa48_max), as.numeric(df$sofa48_max), as.numeric(df$non_renal_sofa_w0))
  sf0   <- as.numeric(df$non_renal_sofa_w0)
  kd48  <- as.numeric(df$kdigo_stage_48h_strict)

  if (is.null(frozen_meds)) {
    safe_med <- function(x, fb) { v <- median(x[is.finite(x)], na.rm = TRUE); if (is.finite(v)) v else fb }
    frozen_meds <- list(
      base_scr = safe_med(b_scr[b_scr > 0], 1.1),
      uo_ml = safe_med(uo_ml[uo_ml >= 0], 2500.0),
      uo_rt = safe_med(uo_rt[uo_rt >= 0], 0.7),
      fb_ml = safe_med(fb_ml, 500.0),
      map = safe_med(mp, 75.0),
      lac = safe_med(lac, 2.0),
      sofa48 = safe_med(sf48, 4.0),
      sofa0 = safe_med(sf0, 4.0)
    )
  }

  bc <- ifelse(is.finite(b_scr) & b_scr > 0, b_scr, frozen_meds$base_scr)
  fc <- ifelse(is.finite(f_scr) & f_scr > 0, f_scr, bc)
  lc <- ifelse(is.finite(l_scr) & l_scr > 0, l_scr, bc)
  kd <- ifelse(is.finite(kd48), pmin(3.0, pmax(0.0, kd48)), 0.0)

  feat <- data.frame(
    cohort_stay_id = df$cohort_stay_id,
    age_10 = ifelse(is.finite(df$age_years), as.numeric(df$age_years) / 10.0, 6.5),
    male = as.numeric(toupper(as.character(df$gender)) == "M"),
    lac_imp = ifelse(is.finite(lac), lac, frozen_meds$lac),
    lac_miss = as.numeric(!is.finite(lac)),
    sofa48 = ifelse(is.finite(sf48), sf48, frozen_meds$sofa48),
    sofa0 = ifelse(is.finite(sf0), sf0, frozen_meds$sofa0),
    kdigo48 = kd,
    log_base_scr = log(pmax(bc, 0.2)),
    log_last_scr = log(pmax(lc, 0.2)),
    delta_scr_vs_base = lc - bc,
    delta_scr_in_win = lc - fc,
    scr_slope_subwin = ifelse(is.finite(df$scr_slope_subwin_s48), as.numeric(df$scr_slope_subwin_s48), 0.0),
    scr_slope_win4 = ifelse(is.finite(df$scr_slope_win4_s48), as.numeric(df$scr_slope_win4_s48), 0.0),
    log1p_uo = log1p(pmax(0.0, ifelse(is.finite(uo_ml), uo_ml, frozen_meds$uo_ml)) / 100.0),
    uo_rate = ifelse(is.finite(uo_rt), pmax(0.0, uo_rt), frozen_meds$uo_rt),
    asinh_fb = asinh(ifelse(is.finite(fb_ml), fb_ml, frozen_meds$fb_ml) / 500.0),
    map_10 = ifelse(is.finite(mp), mp, frozen_meds$map) / 10.0,
    asinh_vis = asinh(pmax(0.0, ifelse(is.finite(df$vis_max_s48), as.numeric(df$vis_max_s48), 0.0)) / 10.0),
    log1p_furo = log1p(pmax(0.0, ifelse(is.finite(df$furo_sum_s48), as.numeric(df$furo_sum_s48), 0.0)) / 40.0),
    # Sensitivity-only ICD / <=48h dx columns (EXCLUDED from primary ICD-free models!)
    ckd_discharge_icd = as.numeric(df$baseline_ckd_flag == 1),
    shock_discharge_icd = as.numeric(df$has_cardiogenic_shock == 1),
    ckd_le48_strict = if ("ckd_le48_strict" %in% names(df)) as.numeric(df$ckd_le48_strict == 1) else NA_real_,
    shock_le48_strict = if ("shock_le48_strict" %in% names(df)) as.numeric(df$shock_le48_strict == 1) else NA_real_,
    stringsAsFactors = FALSE
  )
  feat$male[is.na(feat$male)] <- 0.0
  feat$ckd_discharge_icd[is.na(feat$ckd_discharge_icd)] <- 0.0
  feat$shock_discharge_icd[is.na(feat$shock_discharge_icd)] <- 0.0
  list(feat = feat, frozen_meds = frozen_meds)
}

fm_m <- build_strict48_features(m_full, NULL)
fm_m_p <- build_strict48_features(m_pert, fm_m$frozen_meds)
fm_e <- build_strict48_features(e_full, fm_m$frozen_meds)
fm_e_p <- build_strict48_features(e_pert, fm_m$frozen_meds)

# Feature sets (strictly ICD-free primary!)
FEATS_STAGE1_NO_ICD <- c(
  "age_10", "male", "lac_imp", "lac_miss", "sofa48",
  "log_base_scr", "log_last_scr", "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_subwin",
  "log1p_uo", "uo_rate", "asinh_fb", "map_10", "asinh_vis", "log1p_furo"
)
# Harmonized 3-cohort feature set (uses 4-window SCr slope + baseline SOFA w0 — 100% identical in MIMIC, eICU & Renji!)
FEATS_HARMONIZED_3COH <- c(
  "age_10", "male", "lac_imp", "lac_miss", "sofa0",
  "log_base_scr", "log_last_scr", "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_win4",
  "log1p_uo", "uo_rate", "asinh_fb", "map_10", "asinh_vis", "log1p_furo"
)
FEATS_BENCH_NO_ICD <- c("age_10", "male", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_BENCH_HARM   <- c("age_10", "male", "sofa0",  "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_BENCH_WITH_ICD9 <- c("age_10", "male", "ckd_discharge_icd", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
# ALL shared strict-48h raw features INCLUDING strict 48h KDIGO!
FEATS_DIRECT_ALL <- c(FEATS_STAGE1_NO_ICD, "kdigo48")
FEATS_DIRECT_ALL_HARM <- c(FEATS_HARMONIZED_3COH, "kdigo48")

# --- 3. Stage-1: 0-48h Class 3 Classifiers (STRICT OOB / 5-fold OOF in MIMIC-IV!) ---
log_ts("STAGE 1: Training strict-48h ICD-free Class 3 classifiers (GRF OOB + 5-fold OOF Logistic)...")
m_tr_idx <- which(!is.na(m_full$traj_class))
y_c3_m <- as.integer(m_full$traj_class[m_tr_idx] == 3L)

fit_stage1_suite <- function(feat_cols, lbl) {
  X_tr <- as.matrix(fm_m$feat[m_tr_idx, feat_cols, drop = FALSE])
  pf <- grf::probability_forest(X = X_tr, Y = factor(y_c3_m, levels = c(0L, 1L)),
                                num.trees = NUM_TREES, num.threads = CORES, seed = SEED)
  # STRICT OOB on training rows (NEVER call predict(pf, newdata = X_tr)!)
  p_oob_tr <- pmin(0.995, pmax(0.005, as.numeric(predict(pf)$predictions[, "1"])))
  # For full m_full (including any stay without traj_class), map OOB for training rows & frozen predict ONLY for non-training rows
  p_m_all <- rep(NA_real_, nrow(m_full))
  p_m_all[m_tr_idx] <- p_oob_tr
  non_tr <- which(is.na(m_full$traj_class))
  if (length(non_tr) > 0L) {
    p_m_all[non_tr] <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = as.matrix(fm_m$feat[non_tr, feat_cols, drop = FALSE]))$predictions[, "1"])))
  }

  # 5-fold stratified OOF Logistic
  set.seed(SEED + 7L)
  folds <- integer(length(y_c3_m))
  i1 <- which(y_c3_m == 1L); i0 <- which(y_c3_m == 0L)
  folds[i1] <- sample(rep(1:5, length.out = length(i1)))
  folds[i0] <- sample(rep(1:5, length.out = length(i0)))
  p_oof_lr <- rep(NA_real_, length(y_c3_m))
  df_tr_lr <- as.data.frame(X_tr); df_tr_lr$y <- y_c3_m
  for (k in 1:5) {
    gk <- suppressWarnings(glm(y ~ ., data = df_tr_lr[folds != k, , drop = FALSE], family = binomial()))
    p_oof_lr[folds == k] <- pmin(0.995, pmax(0.005, as.numeric(predict(gk, newdata = df_tr_lr[folds == k, , drop = FALSE], type = "response"))))
  }
  lr_full <- suppressWarnings(glm(y ~ ., data = df_tr_lr, family = binomial()))
  lr_coef <- coef(lr_full)

  # Frozen external prediction on eICU
  X_e <- as.matrix(fm_e$feat[, feat_cols, drop = FALSE])
  p_e_grf <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_e)$predictions[, "1"])))
  p_e_lr  <- pmin(0.995, pmax(0.005, as.numeric(predict(lr_full, newdata = as.data.frame(X_e), type = "response"))))

  # Also score perturbed tables for end-to-end invariance check
  X_mp <- as.matrix(fm_m_p$feat[, feat_cols, drop = FALSE])
  X_ep <- as.matrix(fm_e_p$feat[, feat_cols, drop = FALSE])
  p_e_grf_pert <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_ep)$predictions[, "1"])))

  e_tr_idx <- which(!is.na(e_full$traj_class))
  y_c3_e <- as.integer(e_full$traj_class[e_tr_idx] == 3L)

  list(
    label = lbl,
    feature_cols = feat_cols,
    grf_model = pf,
    lr_coef = lr_coef,
    p_m_oob_all = p_m_all,
    p_e_grf = p_e_grf,
    p_e_grf_pert = p_e_grf_pert,
    summary = list(
      mimic_grf_oob_auroc = round(calc_auroc(y_c3_m, p_oob_tr), 4),
      mimic_grf_oob_auprc = round(calc_auprc(y_c3_m, p_oob_tr), 4),
      mimic_lr_5fold_oof_auroc = round(calc_auroc(y_c3_m, p_oof_lr), 4),
      eicu_grf_frozen_auroc = round(calc_auroc(y_c3_e, p_e_grf[e_tr_idx]), 4),
      eicu_grf_frozen_auprc = round(calc_auprc(y_c3_e, p_e_grf[e_tr_idx]), 4),
      eicu_lr_frozen_auroc = round(calc_auroc(y_c3_e, p_e_lr[e_tr_idx]), 4),
      eicu_grf_pert_max_abs_diff = max(abs(p_e_grf - p_e_grf_pert))
    )
  )
}

s1_primary <- fit_stage1_suite(FEATS_STAGE1_NO_ICD, "strict48_icd_free_primary")
s1_harm    <- fit_stage1_suite(FEATS_HARMONIZED_3COH, "strict48_harmonized_3cohort")
s1_with_icd <- fit_stage1_suite(c(FEATS_STAGE1_NO_ICD, "ckd_discharge_icd", "shock_discharge_icd"), "sensitivity_with_discharge_icd")

# eICU strictly <=48h pre-admission/early diagnosis comparator (fit on MIMIC with ICD -> evaluate on eICU using <=48h dx ONLY!)
X_e_dx48 <- fm_e$feat[, c(FEATS_STAGE1_NO_ICD, "ckd_le48_strict", "shock_le48_strict"), drop = FALSE]
names(X_e_dx48)[(ncol(X_e_dx48)-1):ncol(X_e_dx48)] <- c("ckd_discharge_icd", "shock_discharge_icd")
p_e_dx48 <- pmin(0.995, pmax(0.005, as.numeric(predict(s1_with_icd$grf_model, newdata = as.matrix(X_e_dx48))$predictions[, "1"])))
e_has_t <- which(!is.na(e_full$traj_class))
s1_dx48_auroc <- round(calc_auroc(as.integer(e_full$traj_class[e_has_t] == 3L), p_e_dx48[e_has_t]), 4)

log_ts(sprintf("  Stage-1 AUROC (eICU frozen): ICD-free=%.4f | Harmonized-3coh=%.4f | With-ICD=%.4f | eICU<=48h-dx=%.4f",
               s1_primary$summary$eicu_grf_frozen_auroc, s1_harm$summary$eicu_grf_frozen_auroc,
               s1_with_icd$summary$eicu_grf_frozen_auroc, s1_dx48_auroc))

# --- 4. Stage-2: Fit ALL 6 Purely Frozen 48h Outcome Strategies (Zero Two-Stage Optimism!) ---
log_ts("STAGE 2: Fitting 6 purely frozen 48h landmark strategies (a, b, c, d1_all, d2_all, d2_all_plus_c3) + harmonized...")

fit_fg_frozen_obj <- function(dat_tr, vars) {
  keep <- vapply(vars, function(v) sd(dat_tr[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]
  X <- as.matrix(dat_tr[, uv, drop = FALSE])
  fg <- cmprsk::crr(dat_tr$v3_lm48_tm_dual, dat_tr$v3_lm48_st_dual, X, failcode = 1, cencode = 0, maxiter = 100)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(X)))
  idx_h <- max(1L, which(pr0[, 1] <= 624.0))
  cif0 <- min(max(pr0[idx_h, 2], 1e-5), 0.999)
  bh0 <- -log(1.0 - cif0)
  list(type = "fine_gray_frozen", vars = uv, coef = setNames(as.numeric(fg$coef), uv), bh0_624 = bh0)
}

predict_fg_obj <- function(obj, dat_df) {
  X <- as.matrix(dat_df[, obj$vars, drop = FALSE])
  lp <- as.numeric(X %*% as.numeric(obj$coef))
  prob <- pmin(0.999, pmax(1e-5, 1.0 - exp(-obj$bh0_624 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, prob = prob)
}

predict_lr_obj <- function(cf, dat_df) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(dat_df))
  for (nm in setdiff(names(cf), "(Intercept)")) {
    v <- as.numeric(cf[[nm]])
    if (is.finite(v) && nm %in% names(dat_df)) lp <- lp + v * as.numeric(dat_df[[nm]])
  }
  p <- pmin(0.999, pmax(1e-5, plogis(lp)))
  list(lp = qlogis(p), prob = p)
}

build_stage2_suite <- function(s1_obj, bench_vars, direct_vars, tag) {
  # Assemble 48h landmark data frames (ALL eligible cohort_wide stays!)
  m_f <- fm_m$feat; m_f$logit_p_c3_48h <- qlogis(s1_obj$p_m_oob_all)
  e_f <- fm_e$feat; e_f$logit_p_c3_48h <- qlogis(s1_obj$p_e_grf)
  ep_f <- fm_e_p$feat; ep_f$logit_p_c3_48h <- qlogis(s1_obj$p_e_grf_pert)

  dm <- bind_cols(m_full %>% select(v3_lm48_at_risk, v3_lm48_krt28_ev, v3_lm48_tm_dual, v3_lm48_st_dual, lead_hr), m_f) %>%
    filter(v3_lm48_at_risk == 1L)
  de <- bind_cols(e_full %>% select(v3_lm48_at_risk, v3_lm48_krt28_ev, v3_lm48_tm_dual, v3_lm48_st_dual, lead_hr,
                                    any_of(c("hospitalid", "cohort_n", "tx_cov", "pos_intake_cov", "numbedscategory", "teachingstatus"))), e_f) %>%
    filter(v3_lm48_at_risk == 1L)
  dep <- bind_cols(e_pert %>% select(v3_lm48_at_risk), ep_f) %>% filter(v3_lm48_at_risk == 1L)

  mod_a <- fit_fg_frozen_obj(dm, c("kdigo48"))
  mod_b <- fit_fg_frozen_obj(dm, bench_vars)
  mod_c <- fit_fg_frozen_obj(dm, c(bench_vars, "logit_p_c3_48h"))

  # Direct binary KRT (28d cumulative incidence target: y=1 iff KRT <=672h prior to death/discharge; competing exits coded y=0)
  df_d1 <- dm[, direct_vars, drop = FALSE]; df_d1$y <- dm$v3_lm48_krt28_ev
  fit_d1 <- suppressWarnings(glm(y ~ ., data = df_d1, family = binomial()))
  d1_coef <- coef(fit_d1)

  X_d2_m <- as.matrix(dm[, direct_vars, drop = FALSE])
  fit_d2 <- grf::probability_forest(X = X_d2_m, Y = factor(dm$v3_lm48_krt28_ev, levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = SEED + 11L)

  direct_plus_vars <- c(direct_vars, "logit_p_c3_48h")
  X_d2p_m <- as.matrix(dm[, direct_plus_vars, drop = FALSE])
  fit_d2p <- grf::probability_forest(X = X_d2p_m, Y = factor(dm$v3_lm48_krt28_ev, levels = c(0L, 1L)),
                                     num.trees = NUM_TREES, num.threads = CORES, seed = SEED + 22L)

  # Predictions on eICU (purely frozen, zero local recalibration!)
  pr_e <- list(
    a              = predict_fg_obj(mod_a, de),
    b              = predict_fg_obj(mod_b, de),
    c              = predict_fg_obj(mod_c, de),
    d1_all         = predict_lr_obj(d1_coef, de),
    d2_all         = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2, newdata = as.matrix(de[, direct_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) },
    d2_all_plus_c3 = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2p, newdata = as.matrix(de[, direct_plus_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) }
  )
  # Predictions on perturbed eICU (assert strictly 0.0 difference across ALL 6 models!)
  pr_ep <- list(
    a              = predict_fg_obj(mod_a, dep),
    b              = predict_fg_obj(mod_b, dep),
    c              = predict_fg_obj(mod_c, dep),
    d1_all         = predict_lr_obj(d1_coef, dep),
    d2_all         = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2, newdata = as.matrix(dep[, direct_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) },
    d2_all_plus_c3 = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2p, newdata = as.matrix(dep[, direct_plus_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) }
  )
  max_prob_diff <- max(vapply(names(pr_e), function(nm) max(abs(pr_e[[nm]]$prob - pr_ep[[nm]]$prob)), numeric(1)))

  # MIMIC internal (strictly OOB for GRF models!)
  pr_m <- list(
    a              = predict_fg_obj(mod_a, dm),
    b              = predict_fg_obj(mod_b, dm),
    c              = predict_fg_obj(mod_c, dm),
    d1_all         = predict_lr_obj(d1_coef, dm),
    d2_all         = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2)$predictions[, "1"]))); list(lp = qlogis(p), prob = p) },
    d2_all_plus_c3 = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2p)$predictions[, "1"]))); list(lp = qlogis(p), prob = p) }
  )

  list(
    tag = tag,
    dm = dm, de = de,
    pr_m = pr_m, pr_e = pr_e,
    max_prob_diff_perturbed = max_prob_diff,
    bundle = list(
      stage1_feature_cols = s1_obj$feature_cols,
      stage1_grf = s1_obj$grf_model,
      stage1_lr_coef = s1_obj$lr_coef,
      bench_vars = bench_vars,
      direct_vars = direct_vars,
      direct_plus_vars = direct_plus_vars,
      mod_a = mod_a, mod_b = mod_b, mod_c = mod_c,
      d1_coef = d1_coef, fit_d2 = fit_d2, fit_d2p = fit_d2p
    )
  )
}

s2_primary <- build_stage2_suite(s1_primary, FEATS_BENCH_NO_ICD, FEATS_DIRECT_ALL, "strict48_icd_free_primary")
s2_harm    <- build_stage2_suite(s1_harm,    FEATS_BENCH_HARM,   FEATS_DIRECT_ALL_HARM, "strict48_harmonized_3cohort")
s2_icd9    <- build_stage2_suite(s1_with_icd, FEATS_BENCH_WITH_ICD9, c(FEATS_DIRECT_ALL, "ckd_discharge_icd", "shock_discharge_icd"), "sensitivity_with_discharge_icd")

prob_invariance_pass <- (s2_primary$max_prob_diff_perturbed == 0.0) && (s2_harm$max_prob_diff_perturbed == 0.0)
leakage_invariance_pass <- isTRUE(prep_audit$feature_invariance_test$feature_invariance_pass) && prob_invariance_pass
log_ts(sprintf("End-to-end leakage invariance test: pass=%s (primary prob diff=%.2e, harm prob diff=%.2e)",
               leakage_invariance_pass, s2_primary$max_prob_diff_perturbed, s2_harm$max_prob_diff_perturbed))
if (!leakage_invariance_pass) stop("END-TO-END LEAKAGE INVARIANCE TEST FAILED!")

# Export frozen strict-48h models for Script 4 (Renji CSICU)
strict48_rds_path <- file.path(MODEL_DIR, "v3_strict48_models.rds")
saveRDS(list(
  meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
              leakage_invariance_test_pass = leakage_invariance_pass),
  frozen_meds = fm_m$frozen_meds,
  primary_icd_free = s2_primary$bundle,
  harmonized_3cohort = s2_harm$bundle
), strict48_rds_path)
log_ts(sprintf("Saved frozen strict-48h models RDS -> %s", strict48_rds_path))

# --- 5. Independent Cross-Check of Uno IPCW C-index via survival::finegray + survival::concordance ---
log_ts("Cross-checking calc_uno_fg_ipcw_cindex(tau=624) against independent survival::finegray + survival::concordance...")
crosscheck_cindex <- function(tm, st, lp) {
  c_uno <- calc_uno_fg_ipcw_cindex(tm, st, lp, tau = 624.0)
  d_fg <- data.frame(tm = tm, ev = factor(st, levels = c(0L, 1L, 2L), labels = c("censor", "krt", "comp")), lp = lp)
  fg_df <- survival::finegray(Surv(tm, ev) ~ lp, data = d_fg, etype = "krt")
  cc <- survival::concordance(Surv(fgstart, fgstop, fgstatus) ~ I(-lp), data = fg_df, weights = fgwt)
  cnts <- cc$count
  list(
    uno_ipcw_cindex_tau624 = round(c_uno, 4),
    survival_finegray_concordance = round(as.numeric(cc$concordance), 4),
    abs_diff = round(abs(c_uno - as.numeric(cc$concordance)), 5),
    comparable_pairs_weighted = round(sum(cnts[c("concordant", "discordant", "tied.x")]), 1),
    concordant_weighted = round(as.numeric(cnts["concordant"]), 1),
    discordant_weighted = round(as.numeric(cnts["discordant"]), 1),
    tied_score_weighted = round(as.numeric(cnts["tied.x"]), 1),
    tie_handling_rule = "0.5 credit for tied risk scores (consistent across both implementations)"
  )
}

de_p <- s2_primary$de
cindex_xcheck <- setNames(lapply(names(s2_primary$pr_e), function(nm) {
  crosscheck_cindex(de_p$v3_lm48_tm_dual, de_p$v3_lm48_st_dual, s2_primary$pr_e[[nm]]$lp)
}), names(s2_primary$pr_e))

# --- 6. Paired 1,000-Rep eICU Hospital-Cluster Bootstrap across ALL 6 Models & ALL Paired Deltas ---
log_ts(sprintf("Running single paired %d-rep eICU hospital-cluster bootstrap across all 6 strategies...", N_BOOT))

calc_cal_metrics <- function(y, prob) {
  obs <- sum(y == 1L); exp_n <- sum(prob)
  oe <- if (exp_n > 1e-8) obs / exp_n else NA_real_
  br <- mean((y - prob)^2)
  lp <- qlogis(pmin(0.999, pmax(1e-5, prob)))
  citl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial())))[1]), error = function(e) NA_real_)
  slp  <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2]), error = function(e) NA_real_)
  if (!is.finite(slp) || abs(slp) > 20) slp <- NA_real_
  c(oe = oe, slope = slp, citl = citl, brier = br, mean_pred = mean(prob), obs_rate = mean(y == 1L))
}

calc_dca_nb <- function(y, prob, pt) {
  w <- pt / (1.0 - pt)
  1000.0 * (mean(y == 1L & prob >= pt) - mean(y == 0L & prob >= pt) * w)
}

run_paired_cluster_eval <- function(de_df, pr_list, B = N_BOOT, seed_base = 7000L) {
  strats <- names(pr_list)
  tm <- de_df$v3_lm48_tm_dual; st <- de_df$v3_lm48_st_dual; y <- de_df$v3_lm48_krt28_ev
  cl <- de_df$hospitalid
  uniq_cl <- sort(unique(cl[!is.na(cl)]))
  idx_by_cl <- split(seq_len(nrow(de_df)), cl)
  n_cl <- length(uniq_cl)

  pairs <- list(
    c_vs_a = c("a", "c"),
    c_vs_b = c("b", "c"),
    d2_all_vs_c = c("c", "d2_all"),
    d2_all_plus_c3_vs_d2_all = c("d2_all", "d2_all_plus_c3")
  )
  dca_ths <- c(0.05, 0.10, 0.15)

  eval_on_idx <- function(idx) {
    tm_i <- tm[idx]; st_i <- st[idx]; y_i <- y[idx]
    if (sum(y_i == 1L) < 2L || sum(y_i == 0L) < 2L) return(NULL)
    single <- lapply(strats, function(s) {
      lp_i <- pr_list[[s]]$lp[idx]; p_i <- pr_list[[s]]$prob[idx]
      cu <- calc_uno_fg_ipcw_cindex(tm_i, st_i, lp_i, tau = 624.0)
      ch <- calc_harrell_cindex(tm_i, st_i, lp_i)
      cm <- calc_cal_metrics(y_i, p_i)
      d5  <- calc_dca_nb(y_i, p_i, 0.05)
      d10 <- calc_dca_nb(y_i, p_i, 0.10)
      d15 <- calc_dca_nb(y_i, p_i, 0.15)
      c(uno_c = cu, harrell_c = ch, cm, dca5 = d5, dca10 = d10, dca15 = d15)
    })
    names(single) <- strats
    deltas <- lapply(names(pairs), function(pn) {
      s0 <- pairs[[pn]][1]; s1 <- pairs[[pn]][2]
      ni <- calc_cnri_idi(y_i, pr_list[[s0]]$prob[idx], pr_list[[s1]]$prob[idx])
      c(
        delta_uno_c = unname(single[[s1]]["uno_c"] - single[[s0]]["uno_c"]),
        delta_harrell_c = unname(single[[s1]]["harrell_c"] - single[[s0]]["harrell_c"]),
        cnri = ni$cnri, idi = ni$idi,
        delta_dca5  = unname(single[[s1]]["dca5"]  - single[[s0]]["dca5"]),
        delta_dca10 = unname(single[[s1]]["dca10"] - single[[s0]]["dca10"]),
        delta_dca15 = unname(single[[s1]]["dca15"] - single[[s0]]["dca15"])
      )
    })
    names(deltas) <- names(pairs)
    list(single = single, deltas = deltas)
  }

  pt <- eval_on_idx(seq_len(nrow(de_df)))
  boots <- mclapply(seq_len(B), function(b) {
    set.seed(seed_base + b)
    idx <- unlist(idx_by_cl[as.character(sample(uniq_cl, n_cl, replace = TRUE))], use.names = FALSE)
    eval_on_idx(idx)
  }, mc.cores = CORES)
  boots <- Filter(Negate(is.null), boots)

  summ_metric <- function(pt_v, b_vec, dig = 4L, with_p = FALSE) {
    ok <- b_vec[is.finite(b_vec)]
    if (length(ok) < 10L) return(list(est = round(pt_v, dig), ci_low = NULL, ci_high = NULL))
    qs <- unname(quantile(ok, c(0.025, 0.975)))
    res <- list(est = round(pt_v, dig), ci_low = round(qs[1], dig), ci_high = round(qs[2], dig))
    if (with_p) {
      pe <- 2.0 * min(mean(ok <= 0.0), mean(ok >= 0.0))
      res$empirical_two_sided_p <- signif(max(pe, 1.0 / (length(ok) + 1.0)), 4)
    }
    res
  }

  single_out <- setNames(lapply(strats, function(s) {
    m_names <- names(pt$single[[s]])
    res_s <- setNames(lapply(m_names, function(mn) {
      dig <- if (mn %in% c("dca5", "dca10", "dca15")) 2L else 4L
      b_v <- vapply(boots, function(bt) unname(bt$single[[s]][mn]), numeric(1))
      summ_metric(unname(pt$single[[s]][mn]), b_v, dig = dig, with_p = FALSE)
    }), m_names)
    res_s$expected_events_sum <- round(sum(pr_list[[s]]$prob), 2)
    res_s$observed_events_masked <- mask_n(sum(y == 1L))
    res_s
  }), strats)

  deltas_out <- setNames(lapply(names(pairs), function(pn) {
    d_names <- names(pt$deltas[[pn]])
    setNames(lapply(d_names, function(dn) {
      dig <- if (grepl("^delta_dca", dn)) 2L else 4L
      b_v <- vapply(boots, function(bt) unname(bt$deltas[[pn]][dn]), numeric(1))
      summ_metric(unname(pt$deltas[[pn]][dn]), b_v, dig = dig, with_p = TRUE)
    }), d_names)
  }), names(pairs))

  list(
    n_lm48_masked = mask_n(nrow(de_df)),
    n_hospitals = n_cl,
    n_events_masked = mask_n(sum(y == 1L)),
    n_boot_requested = B,
    n_boot_valid = length(boots),
    single_models = single_out,
    paired_deltas = deltas_out
  )
}

eicu_paired_primary <- run_paired_cluster_eval(s2_primary$de, s2_primary$pr_e, B = N_BOOT, seed_base = 7000L)
eicu_paired_harm    <- run_paired_cluster_eval(s2_harm$de,    s2_harm$pr_e,    B = N_BOOT, seed_base = 8000L)
eicu_paired_icd9    <- run_paired_cluster_eval(s2_icd9$de,    s2_icd9$pr_e,    B = min(N_BOOT, 200L), seed_base = 9000L)

# Also concise MIMIC-IV internal OOB point summary
mimic_internal_oob <- setNames(lapply(names(s2_primary$pr_m), function(s) {
  dm <- s2_primary$dm; pr <- s2_primary$pr_m[[s]]
  cm <- calc_cal_metrics(dm$v3_lm48_krt28_ev, pr$prob)
  list(
    uno_c = round(calc_uno_fg_ipcw_cindex(dm$v3_lm48_tm_dual, dm$v3_lm48_st_dual, pr$lp, tau = 624.0), 4),
    harrell_c = round(calc_harrell_cindex(dm$v3_lm48_tm_dual, dm$v3_lm48_st_dual, pr$lp), 4),
    oe_ratio = round(unname(cm["oe"]), 4),
    brier = round(unname(cm["brier"]), 5),
    dca5 = round(calc_dca_nb(dm$v3_lm48_krt28_ev, pr$prob, 0.05), 2),
    dca10 = round(calc_dca_nb(dm$v3_lm48_krt28_ev, pr$prob, 0.10), 2),
    dca15 = round(calc_dca_nb(dm$v3_lm48_krt28_ev, pr$prob, 0.15), 2)
  )
}), names(s2_primary$pr_m))

# --- 7. Tie-Broken Fixed Alert Budgets (100 & 150 per 1,000, 200 Random Tie-Breaking Draws) ---
log_ts(sprintf("Computing tie-broken fixed alert budgets (100 & 150 / 1,000 across %d random tie draws)...", TIE_DRAWS))
eval_alert_tiebroken <- function(y, prob, lead_hr, budget_per1000, n_draws = TIE_DRAWS, seed_base = 9900L) {
  n <- length(y)
  k_alert <- max(1L, as.integer(round(n * budget_per1000 / 1000.0)))
  ord_s <- sort(prob, decreasing = TRUE)
  cutoff_val <- ord_s[min(k_alert, n)]
  n_tied_at_cutoff <- sum(abs(prob - cutoff_val) <= 1e-12)

  mat <- matrix(NA_real_, nrow = n_draws, ncol = 6L)
  for (r in seq_len(n_draws)) {
    set.seed(seed_base + r)
    # Random tie-breaking completely independent of input row order
    rk <- rank(-prob, ties.method = "random")
    fl <- (rk <= k_alert)
    tp <- sum(fl & y == 1L); fp <- sum(fl & y == 0L); fn <- sum(!fl & y == 1L)
    lds <- lead_hr[fl & y == 1L & is.finite(lead_hr)]
    mat[r, ] <- c(
      1000.0 * tp / n,
      1000.0 * fp / n,
      1000.0 * fn / n,
      if ((tp + fp) > 0) 100.0 * tp / (tp + fp) else NA_real_,
      if ((tp + fn) > 0) 100.0 * tp / (tp + fn) else NA_real_,
      if (length(lds) >= SMALL_CELL) median(lds) else NA_real_
    )
  }
  f_ci <- function(col_i, dig = 1L) {
    v <- mat[, col_i]; v <- v[is.finite(v)]
    if (length(v) == 0L) return(list(mean = NULL, ci_low = NULL, ci_high = NULL))
    qs <- unname(quantile(v, c(0.025, 0.975)))
    list(mean = round(mean(v), dig), ci_low = round(qs[1], dig), ci_high = round(qs[2], dig))
  }
  list(
    alert_budget_per1000 = budget_per1000,
    n_random_tie_draws = n_draws,
    n_tied_at_cutoff_masked = mask_n(n_tied_at_cutoff),
    tp_per1000 = f_ci(1, 2),
    fp_per1000 = f_ci(2, 2),
    fn_per1000 = f_ci(3, 2),
    ppv_pct = f_ci(4, 2),
    sensitivity_pct = f_ci(5, 2),
    median_lead_time_hr = f_ci(6, 1)
  )
}

eicu_workload <- setNames(lapply(names(s2_primary$pr_e), function(s) {
  list(
    budget_100_per1000 = eval_alert_tiebroken(de_p$v3_lm48_krt28_ev, s2_primary$pr_e[[s]]$prob, de_p$lead_hr, 100, TIE_DRAWS, 9100L),
    budget_150_per1000 = eval_alert_tiebroken(de_p$v3_lm48_krt28_ev, s2_primary$pr_e[[s]]$prob, de_p$lead_hr, 150, TIE_DRAWS, 9500L)
  )
}), names(s2_primary$pr_e))

# --- 8. STRICTLY NON-CIRCULAR Center-Level Calibration Heterogeneity (eICU-CRD) ---
log_ts("Computing strictly NON-CIRCULAR eICU center-level calibration heterogeneity...")
eval_cal_stratum <- function(sub_df, p_vec, B_sub = min(N_BOOT, 400L), seed_s = 12000L) {
  y <- sub_df$v3_lm48_krt28_ev; cl <- sub_df$hospitalid
  n_h <- length(unique(cl[!is.na(cl)]))
  cm <- calc_cal_metrics(y, p_vec)
  out <- list(
    n_hospitals_masked = mask_n(n_h),
    n_lm48_masked = mask_n(nrow(sub_df)),
    obs_krt_masked = mask_n(sum(y == 1L)),
    expected_krt = round(sum(p_vec), 2),
    oe_ratio = round(unname(cm["oe"]), 4),
    cal_slope = round(unname(cm["slope"]), 4),
    citl = round(unname(cm["citl"]), 4),
    brier = round(unname(cm["brier"]), 5)
  )
  # Hospital-cluster bootstrap CI for O:E and slope within stratum
  if (n_h >= 5L && sum(y == 1L) >= 3L) {
    uniq_cl <- sort(unique(cl[!is.na(cl)]))
    idx_cl <- split(seq_len(nrow(sub_df)), cl)
    bmat <- do.call(rbind, mclapply(seq_len(B_sub), function(b) {
      set.seed(seed_s + b)
      idx <- unlist(idx_cl[as.character(sample(uniq_cl, length(uniq_cl), replace = TRUE))], use.names = FALSE)
      if (sum(y[idx] == 1L) < 2L) return(c(NA_real_, NA_real_))
      cb <- calc_cal_metrics(y[idx], p_vec[idx])
      c(unname(cb["oe"]), unname(cb["slope"]))
    }, mc.cores = CORES))
    ok_oe <- bmat[, 1][is.finite(bmat[, 1])]
    ok_sl <- bmat[, 2][is.finite(bmat[, 2])]
    if (length(ok_oe) >= 10L) { q <- quantile(ok_oe, c(0.025, 0.975)); out$oe_ci_low <- round(unname(q[1]), 4); out$oe_ci_high <- round(unname(q[2]), 4) }
    if (length(ok_sl) >= 10L) { q <- quantile(ok_sl, c(0.025, 0.975)); out$slope_ci_low <- round(unname(q[1]), 4); out$slope_ci_high <- round(unname(q[2]), 4) }
  }
  out
}

# Pre-known hospital strata ONLY (ZERO outcome-defined >=1 KRT vs 0 KRT!)
hosp_df <- de_p %>% group_by(hospitalid) %>% summarise(lm48_n = n(), cohort_n = first(cohort_n), .groups = "drop")
qs_vol <- quantile(hosp_df$cohort_n, probs = c(1/3, 2/3), na.rm = TRUE)
hosp_df$vol_tertile <- ifelse(hosp_df$cohort_n <= qs_vol[1], "T1_Small_Cohort",
                       ifelse(hosp_df$cohort_n <= qs_vol[2], "T2_Medium_Cohort", "T3_Large_Cohort"))
de_p$vol_tertile <- hosp_df$vol_tertile[match(de_p$hospitalid, hosp_df$hospitalid)]
de_p$pos_in_stratum <- ifelse(is.na(de_p$pos_intake_cov) | de_p$pos_intake_cov <= 0.0, "intake_0pct",
                       ifelse(de_p$pos_intake_cov < 0.50, "intake_gt0_lt50pct", "intake_ge50pct"))

center_het <- list(
  policy_note = "Strictly pre-known hospital characteristics ONLY; outcome-defined >=1 KRT vs 0 KRT stratification permanently removed.",
  evaluated_strategies = c("c", "d2_all"),
  by_study_cohort_size_tertile = setNames(lapply(c("c", "d2_all"), function(s) {
    setNames(lapply(c("T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort"), function(tl) {
      idx <- which(de_p$vol_tertile == tl)
      eval_cal_stratum(de_p[idx, , drop = FALSE], s2_primary$pr_e[[s]]$prob[idx])
    }), c("T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort"))
  }), c("c", "d2_all")),
  by_positive_intake_completeness = setNames(lapply(c("c", "d2_all"), function(s) {
    setNames(lapply(c("intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct"), function(tl) {
      idx <- which(de_p$pos_in_stratum == tl)
      if (length(idx) == 0L) return(list(n_lm48_masked = 0L))
      eval_cal_stratum(de_p[idx, , drop = FALSE], s2_primary$pr_e[[s]]$prob[idx])
    }), c("intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct"))
  }), c("c", "d2_all"))
)

# Optional hospital table attributes (numbedscategory & teachingstatus) if available in eICU dir
has_beds <- ("numbedscategory" %in% names(de_p)) && any(!is.na(de_p$numbedscategory) & nzchar(trimws(as.character(de_p$numbedscategory))))
has_tch  <- ("teachingstatus"  %in% names(de_p)) && any(!is.na(de_p$teachingstatus)  & nzchar(trimws(as.character(de_p$teachingstatus))))
center_het$hospital_table_attributes_available <- list(numbedscategory = has_beds, teachingstatus = has_tch)
if (has_beds) {
  bed_lvls <- sort(unique(as.character(de_p$numbedscategory[!is.na(de_p$numbedscategory) & nzchar(trimws(as.character(de_p$numbedscategory)))])))
  center_het$by_hospital_bed_size <- setNames(lapply(c("c", "d2_all"), function(s) {
    setNames(lapply(bed_lvls, function(bl) {
      idx <- which(as.character(de_p$numbedscategory) == bl)
      eval_cal_stratum(de_p[idx, , drop = FALSE], s2_primary$pr_e[[s]]$prob[idx])
    }), bed_lvls)
  }), c("c", "d2_all"))
}
if (has_tch) {
  tch_lvls <- sort(unique(as.character(de_p$teachingstatus[!is.na(de_p$teachingstatus) & nzchar(trimws(as.character(de_p$teachingstatus)))])))
  center_het$by_hospital_teaching_status <- setNames(lapply(c("c", "d2_all"), function(s) {
    setNames(lapply(tch_lvls, function(tl) {
      idx <- which(as.character(de_p$teachingstatus) == tl)
      eval_cal_stratum(de_p[idx, , drop = FALSE], s2_primary$pr_e[[s]]$prob[idx])
    }), tch_lvls)
  }), c("c", "d2_all"))
}

# Between-hospital O:E dispersion among hospitals with >= 20 lm48 stays
center_het$between_hospital_dispersion_ge20_stays <- setNames(lapply(c("c", "d2_all"), function(s) {
  tmp_h <- data.frame(h = de_p$hospitalid, y = de_p$v3_lm48_krt28_ev, p = s2_primary$pr_e[[s]]$prob) %>%
    group_by(h) %>% summarise(n = n(), obs = sum(y), exp = sum(p), oe = ifelse(sum(p) > 0, sum(y) / sum(p), NA_real_), .groups = "drop") %>%
    filter(n >= 20L)
  list(
    n_hospitals_ge20_stays = nrow(tmp_h),
    hospital_oe_med_iqr = med_iqr_masked(tmp_h$oe, 2),
    hospital_oe_sd = if (nrow(tmp_h) >= SMALL_CELL) round(sd(tmp_h$oe, na.rm = TRUE), 3) else NULL
  )
}), c("c", "d2_all"))

# --- 9. Assemble & Write Output JSON ---
payload <- list(
  audit_id = "v3_03_strict48_unified_eval",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  leakage_invariance_test_pass = leakage_invariance_pass,
  methodology_notes = list(
    physical_truncation = "All raw labs, UO, I/O, vitals, weight, vasoactives, diuretics, and KRT indicators physically truncated at t <= 48.0 h prior to feature construction; crossing-48h infusions never read endtime or post-48h bag amount.",
    two_stage_optimism_elimination = "MIMIC-IV Stage-2 models strictly use Stage-1 GRF OOB probabilities (NEVER predict(pf, newdata = train)); external cohorts use purely frozen predictions with zero local recalibration.",
    binary_direct_models_competing_rule = "Direct models d1_all, d2_all, and d2_all_plus_c3 target the 28-day cumulative-incidence binary indicator (y=1 iff definite acute KRT <= 672 h occurs prior to death/discharge; competing deaths and alive discharges without prior KRT coded y=0), directly matching Fine-Gray CIF(624 h) evaluated with Uno IPCW competing-risk C-index.",
    c_index_crosscheck_method = "calc_uno_fg_ipcw_cindex(tau=624.0) cross-checked against independent CRAN survival::finegray(..., etype='krt') + survival::concordance() (riskRegression/pec unavailable in local R environment).",
    frozen_strict48_rds = strict48_rds_path
  ),
  privacy_guard = list(
    individual_rows_exported = FALSE,
    extrema_excluded = TRUE,
    small_cell_threshold = SMALL_CELL
  ),
  part1_physical_truncation_and_invariance = list(
    prep_audit = prep_audit,
    eligibility_without_72h_traj_conditioning = elig_audit,
    end_to_end_probability_max_abs_diff = list(
      primary_icd_free = s2_primary$max_prob_diff_perturbed,
      harmonized_3cohort = s2_harm$max_prob_diff_perturbed
    )
  ),
  part2_stage1_early_class3_classifiers = list(
    strict48_icd_free_primary = s1_primary$summary,
    strict48_harmonized_3cohort = s1_harm$summary,
    sensitivity_with_discharge_icd = s1_with_icd$summary,
    eicu_strict_le48h_diagnosis_comparator_auroc = s1_dx48_auroc
  ),
  part3_stage2_pure_frozen_evaluation = list(
    uno_cindex_independent_crosscheck_eicu = cindex_xcheck,
    mimic_internal_oob_summary = mimic_internal_oob,
    eicu_paired_hospital_cluster_primary_icd_free = eicu_paired_primary,
    eicu_paired_hospital_cluster_harmonized_3cohort = eicu_paired_harm,
    eicu_paired_hospital_cluster_sensitivity_with_icd9 = eicu_paired_icd9,
    eicu_tie_broken_alert_workload = eicu_workload,
    eicu_non_circular_center_calibration_heterogeneity = center_het
  )
)

assert_no_forbidden_keys(payload)
out_path <- file.path(OUTDIR, "v3_03_strict48_unified.json")
write_json(payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")
log_ts(sprintf("Completed v3_03 in %.1fs -> %s", payload$elapsed_sec, out_path))
