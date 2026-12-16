#!/usr/bin/env Rscript
# ==============================================================================
# audit_02_48h_leakage_and_fair_eval.R
# Audit 2:
#   1. Strict 48h physical UO truncation (no cross-48h back-allocation),
#      discharge-ICD-free (no shock/ckd) 0-48h classifier sensitivity, and
#      baseline-SOFA-only (Renji-aligned) sensitivity.
#   2. Purely frozen (zero local recalibration) external evaluation in eICU-CRD
#      (O:E ratio, calibration slope/intercept, Brier, Uno IPCW C-index, DCA at
#      5%/10%/15% thresholds) side-by-side with the recalibrated version.
#   3. Same-input direct KRT prediction fair comparator (Logistic & GRF trained
#      on the identical 17 early features to predict post-48h 28d KRT) + alert
#      workload at 100 and 150 alerts per 1,000 patients (TP, FP, FN, lead time).
#
# Usage:
#   .r-env/bin/Rscript src/audit/audit_02_48h_leakage_and_fair_eval.R --mode mock
#   .r-env/bin/Rscript src/audit/audit_02_48h_leakage_and_fair_eval.R --mode real
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(grf)
  library(dplyr)
  library(jsonlite)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}
SCRIPT_DIR <- get_script_dir()
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", ".."))
source(file.path(REPO_ROOT, "src", "r", "csicu", "csicu_helpers.R"))
source_functions_only(
  file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"),
  keep = c(
    "mask_small_cell", "calc_auroc", "calc_auprc", "calc_harrell_cindex",
    "calc_uno_fg_ipcw_cindex", "calc_cnri_idi", "extract_early_window_features",
    "prepare_48h_landmark_features"
  )
)
install_r_print_guard()

parse_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    mode = "mock",
    processed_root = file.path(REPO_ROOT, "data", "processed"),
    outdir = file.path(REPO_ROOT, "results", "audit_round1"),
    seed = 20261127L,
    num_trees = 1000L,
    threads = 1L,
    python_bin = file.path(REPO_ROOT, ".venv", "bin", "python")
  )
  i <- 1L
  while (i <= length(a)) {
    k <- a[i]; v <- if (i < length(a)) a[i + 1L] else ""
    if (k == "--mode") cfg$mode <- tolower(trimws(v))
    else if (k == "--processed-root") cfg$processed_root <- v
    else if (k == "--outdir") cfg$outdir <- v
    else if (k == "--seed") cfg$seed <- as.integer(v)
    else if (k == "--num-trees") cfg$num_trees <- max(200L, as.integer(v))
    else if (k == "--threads") cfg$threads <- max(1L, as.integer(v))
    else if (k == "--python-bin") cfg$python_bin <- v
    else stop(sprintf("Unknown argument: %s", k))
    i <- i + 2L
  }
  stopifnot(cfg$mode %in% c("mock", "real"))
  if (!file.exists(cfg$python_bin)) cfg$python_bin <- "python3"
  cfg
}

calc_calib <- function(y, p) {
  ok <- is.finite(y) & is.finite(p)
  y <- as.integer(y[ok]); p <- pmin(1 - 1e-6, pmax(1e-6, as.numeric(p[ok])))
  lp <- qlogis(p)
  obs <- sum(y == 1L); exp_n <- sum(p)
  oe <- if (exp_n > 1e-9) obs / exp_n else NA_real_
  sl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2]), error = function(e) NA_real_)
  citl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial())))[1]), error = function(e) NA_real_)
  list(
    n_masked = mask_small_cell(length(y)),
    observed_events_masked = mask_small_cell(obs),
    expected_events = round(exp_n, 2),
    oe_ratio = round(oe, 4),
    calibration_slope = round(sl, 4),
    calibration_intercept_citl = round(citl, 4),
    brier_score = round(mean((y - p)^2), 5)
  )
}

dca_per1000 <- function(y, p, pts = c(0.05, 0.10, 0.15)) {
  out <- list()
  for (pt in pts) {
    w <- pt / (1.0 - pt)
    nb <- 1000.0 * (mean(y == 1L & p >= pt) - mean(y == 0L & p >= pt) * w)
    out[[paste0("nb_per1000_at_", as.integer(round(pt * 100)), "pct")]] <- round(nb, 2)
  }
  out
}

alert_workload <- function(y, score, lead_hr, rates_per_1000 = c(100, 150)) {
  n <- length(y)
  ord <- order(score, decreasing = TRUE)
  res <- list()
  for (r in rates_per_1000) {
    k <- max(1L, min(n, as.integer(round(n * r / 1000.0))))
    flagged <- rep(FALSE, n)
    flagged[ord[seq_len(k)]] <- TRUE
    tp <- sum(flagged & y == 1L)
    fp <- sum(flagged & y == 0L)
    fn <- sum(!flagged & y == 1L)
    lt <- lead_hr[flagged & y == 1L & is.finite(lead_hr)]
    lt_sum <- if (length(lt) >= 10L) {
      q <- quantile(lt, c(0.25, 0.50, 0.75), names = FALSE)
      list(n_masked = mask_small_cell(length(lt)), median_hr = round(q[2], 1), q25_hr = round(q[1], 1), q75_hr = round(q[3], 1))
    } else {
      list(n_masked = mask_small_cell(length(lt)), median_hr = NA_real_, q25_hr = NA_real_, q75_hr = NA_real_, note = "suppressed (<10)")
    }
    res[[paste0("rate_", r, "_per_1000")]] <- list(
      alerts_per_1000 = round(1000.0 * k / n, 1),
      tp_per_1000 = round(1000.0 * tp / n, 2),
      fp_per_1000 = round(1000.0 * fp / n, 2),
      fn_per_1000 = round(1000.0 * fn / n, 2),
      ppv_pct = round(100.0 * tp / max(1L, k), 2),
      sensitivity_pct = round(100.0 * tp / max(1L, sum(y == 1L)), 2),
      lead_time_hr_among_tp = lt_sum
    )
  }
  res
}

base_h0_48_fn <- function(fg_mod, X_new) {
  lp <- as.numeric(X_new %*% as.numeric(fg_mod$coef))
  pr0 <- predict(fg_mod, cov1 = rep(0.0, ncol(X_new)))
  idx_h <- max(1L, which(pr0[, 1] <= 624.0))
  cif0 <- min(max(pr0[idx_h, 2], 1e-4), 0.999)
  bh0 <- -log(1.0 - cif0)
  pmin(0.999, pmax(1e-4, 1.0 - exp(-bh0 * exp(pmin(pmax(lp, -8.0), 8.0)))))
}

main <- function() {
  cfg <- parse_args()
  dir.create(cfg$outdir, recursive = TRUE, showWarnings = FALSE)
  pm <- file.path(cfg$processed_root, cfg$mode)

  m_traj <- read_pq_any(file.path(pm, "mimic", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_traj <- read_pq_any(file.path(pm, "eicu", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  m_ts   <- read_pq_any(file.path(pm, "mimic", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_ts   <- read_pq_any(file.path(pm, "eicu", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))

  # --------------------------------------------------------------------------
  # Part 1A: Strict 48h physical UO truncation via DuckDB helper
  # --------------------------------------------------------------------------
  tmp_dir <- tempfile("audit02_uo_")
  dir.create(tmp_dir, mode = "0700")
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)
  py_helper <- file.path(REPO_ROOT, "src", "audit", "audit_02_uo_trunc48.py")
  st <- system2(cfg$python_bin, c(py_helper, "--mode", cfg$mode, "--processed-root", cfg$processed_root, "--out-dir", tmp_dir),
                stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(st, "status")) && attr(st, "status") != 0L) {
    stop("audit_02_uo_trunc48.py failed: ", paste(tail(st, 10), collapse = "\n"))
  }
  m_s48 <- read_pq_any(file.path(tmp_dir, "mimic_strict48.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_s48 <- read_pq_any(file.path(tmp_dir, "eicu_strict48.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))

  compare_strict_uo <- function(traj, ts, s48_df, db_lbl) {
    uo_orig <- ts %>% filter(window_idx <= 3L) %>% group_by(cohort_stay_id) %>%
      summarise(uo_48h_orig = if (any(!is.na(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_, .groups = "drop")
    j <- traj %>% select(cohort_stay_id, kdigo_stage_48h, kdigo_scr_stage) %>%
      left_join(uo_orig, by = "cohort_stay_id") %>%
      left_join(s48_df, by = "cohort_stay_id") %>%
      mutate(
        uo_diff = uo_48h_strict_ml - uo_48h_orig,
        uo_changed = is.finite(uo_diff) & abs(uo_diff) > 1.0,
        # Conservative strict 48h KDIGO stage: if original stage exceeded strict UO stage & scr stage
        kd48_strict = pmin(as.numeric(kdigo_stage_48h), pmax(ifelse(is.na(uo_stage_48h_strict), 0, uo_stage_48h_strict),
                                                             ifelse(is.na(kdigo_scr_stage), 0, kdigo_scr_stage))),
        kd_changed = is.finite(kd48_strict) & is.finite(kdigo_stage_48h) & (kd48_strict != kdigo_stage_48h)
      )
    d_ok <- j$uo_diff[is.finite(j$uo_diff)]
    q <- if (length(d_ok) >= 10L) quantile(d_ok, c(0.25, 0.50, 0.75), names = FALSE) else c(NA, NA, NA)
    list(
      database = db_lbl,
      n_masked = mask_small_cell(nrow(j)),
      uo_48h_changed_n_masked = mask_small_cell(sum(j$uo_changed, na.rm = TRUE)),
      uo_48h_changed_pct = round(100.0 * mean(j$uo_changed, na.rm = TRUE), 2),
      uo_48h_delta_ml_median_iqr = list(median = round(q[2], 1), q25 = round(q[1], 1), q75 = round(q[3], 1)),
      kdigo_48h_stage_reclassified_n_masked = mask_small_cell(sum(j$kd_changed, na.rm = TRUE)),
      kdigo_48h_stage_reclassified_pct = round(100.0 * mean(j$kd_changed, na.rm = TRUE), 2),
      uo_strict_df = j %>% select(cohort_stay_id, uo_48h_strict_ml, kd48_strict)
    )
  }
  uo_m <- compare_strict_uo(m_traj, m_ts, m_s48, "MIMIC-IV")
  uo_e <- compare_strict_uo(e_traj, e_ts, e_s48, "eICU-CRD")

  # --------------------------------------------------------------------------
  # Part 1B: 0-48h Class 3 Classifier Sensitivity Ladder
  #   (i) Baseline frozen 0-48h classifier (verbatim 03b)
  #   (ii) Strict 48h UO-truncated feature matrix
  #   (iii) Discharge-ICD-free (drop `shock` and `ckd`)
  #   (iv) Baseline-SOFA-only (replace `sofa_early` with admission `non_renal_sofa_w0`)
  # --------------------------------------------------------------------------
  mp48 <- extract_early_window_features(m_traj, m_ts, 3L, NULL)
  ep48 <- extract_early_window_features(e_traj, e_ts, 3L, mp48$frozen_meds)
  dm0 <- mp48$data; de0 <- ep48$data
  fcols_all <- setdiff(names(dm0), c("cohort_stay_id", "y_class3"))
  fcols_all <- fcols_all[vapply(fcols_all, function(c) sd(dm0[[c]], na.rm = TRUE) > 1e-7, logical(1))]

  train_eval_c3 <- function(dm, de, fcols, seed_off) {
    fml <- as.formula(paste("y_class3 ~", paste(fcols, collapse = " + ")))
    g <- suppressWarnings(glm(fml, family = binomial(), data = dm))
    p_glm_e <- as.numeric(predict(g, newdata = de, type = "response"))
    set.seed(cfg$seed + seed_off)
    pf <- grf::probability_forest(
      X = as.matrix(dm[, fcols, drop = FALSE]),
      Y = factor(dm$y_class3, levels = c(0L, 1L)),
      num.trees = cfg$num_trees, num.threads = cfg$threads, seed = cfg$seed + seed_off
    )
    p_rf_m <- as.numeric(predict(pf)$predictions[, "1"])
    p_rf_e <- as.numeric(predict(pf, newdata = as.matrix(de[, fcols, drop = FALSE]))$predictions[, "1"])
    list(
      mimic_oob_auroc_grf = round(calc_auroc(dm$y_class3, p_rf_m), 4),
      eicu_frozen_auroc_grf = round(calc_auroc(de$y_class3, p_rf_e), 4),
      eicu_frozen_auprc_grf = round(calc_auprc(de$y_class3, p_rf_e), 4),
      eicu_frozen_auroc_glm = round(calc_auroc(de$y_class3, p_glm_e), 4),
      p_rf_m = p_rf_m, p_rf_e = p_rf_e
    )
  }

  # (i) Original 0-48h
  c3_orig <- train_eval_c3(dm0, de0, fcols_all, 205L)

  # (ii) Strict 48h UO-truncated
  dm_uo <- dm0 %>% left_join(uo_m$uo_strict_df, by = "cohort_stay_id") %>%
    mutate(log1p_uo = ifelse(is.finite(uo_48h_strict_ml), log1p(pmax(0.0, uo_48h_strict_ml) / 100.0), log1p_uo))
  de_uo <- de0 %>% left_join(uo_e$uo_strict_df, by = "cohort_stay_id") %>%
    mutate(log1p_uo = ifelse(is.finite(uo_48h_strict_ml), log1p(pmax(0.0, uo_48h_strict_ml) / 100.0), log1p_uo))
  c3_strict_uo <- train_eval_c3(dm_uo, de_uo, fcols_all, 205L)

  # (iii) Discharge-ICD-free (drop shock & ckd)
  fcols_no_icd <- setdiff(fcols_all, c("shock", "ckd"))
  c3_no_icd <- train_eval_c3(dm0, de0, fcols_no_icd, 205L)

  # (iv) Baseline-SOFA-only (aligning with Renji CSICU)
  dm_bsofa <- dm0 %>% left_join(m_traj %>% select(cohort_stay_id, non_renal_sofa_w0), by = "cohort_stay_id") %>%
    mutate(sofa_early = ifelse(is.na(non_renal_sofa_w0), 0.0, as.numeric(non_renal_sofa_w0)))
  de_bsofa <- de0 %>% left_join(e_traj %>% select(cohort_stay_id, non_renal_sofa_w0), by = "cohort_stay_id") %>%
    mutate(sofa_early = ifelse(is.na(non_renal_sofa_w0), 0.0, as.numeric(non_renal_sofa_w0)))
  c3_bsofa <- train_eval_c3(dm_bsofa, de_bsofa, fcols_all, 205L)

  # --------------------------------------------------------------------------
  # Part 2 & 3: 48h Landmark Purely Frozen Calibration + Same-Input Direct KRT Fair Comparator
  # --------------------------------------------------------------------------
  m_pw <- data.frame(cohort_stay_id = dm0$cohort_stay_id, p_class3_48h = c3_orig$p_rf_m)
  e_pw <- data.frame(cohort_stay_id = de0$cohort_stay_id, p_class3_48h = c3_orig$p_rf_e)
  m_p48 <- prepare_48h_landmark_features(m_traj, m_ts, m_pw, NULL)
  e_p48 <- prepare_48h_landmark_features(e_traj, e_ts, e_pw, m_p48$frozen_meds)
  lm_m <- m_p48$data
  lm_e <- e_p48$data

  # Cap post-48h KRT strictly at 28d (<= 672h) for fair direct-KRT target
  lm_m$y_krt_28d <- as.integer(!is.na(lm_m$crrt_onset_hr) & lm_m$crrt_onset_hr > 48.0 & lm_m$crrt_onset_hr <= 672.0)
  lm_e$y_krt_28d <- as.integer(!is.na(lm_e$crrt_onset_hr) & lm_e$crrt_onset_hr > 48.0 & lm_e$crrt_onset_hr <= 672.0)
  lm_e$lead_hr_from_48h <- ifelse(lm_e$y_krt_28d == 1L, lm_e$crrt_onset_hr - 48.0, NA_real_)

  clin48_vars <- c("age_10", "male", "ckd", "sofa48", "kdigo48", "log_scr48_last", "delta_scr48", "log1p_uo48", "asinh_fb48")
  clin48_vars <- clin48_vars[vapply(clin48_vars, function(v) sd(lm_m[[v]], na.rm = TRUE) > 1e-7, logical(1))]
  kdigo_v <- if (sd(lm_m$kdigo48, na.rm = TRUE) > 1e-7) c("kdigo48") else clin48_vars[1L]

  eval_fg_strategy <- function(rv, lbl) {
    Xm <- as.matrix(lm_m[, rv, drop = FALSE]); Xe <- as.matrix(lm_e[, rv, drop = FALSE])
    fg <- tryCatch(cmprsk::crr(lm_m$fg_crrt_time_48, lm_m$fg_crrt_status_48, Xm, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    if (is.null(fg) || !isTRUE(fg$converged)) return(list(strategy = lbl, converged = FALSE))
    lp_e <- as.numeric(Xe %*% as.numeric(fg$coef))
    p_pure <- base_h0_48_fn(fg, Xe)
    # Recalibrated (original 03b behavior) for side-by-side comparison
    obs_r <- mean(lm_e$y_krt_28d)
    p_recal <- if (sum(lm_e$y_krt_28d) >= 5L) pmin(0.999, pmax(1e-4, p_pure * (obs_r / max(1e-4, mean(p_pure))))) else p_pure
    list(
      strategy = lbl,
      converged = TRUE,
      uno_ipcw_cindex_eicu = round(calc_uno_fg_ipcw_cindex(lm_e$fg_crrt_time_48, lm_e$fg_crrt_status_48, lp_e, tau = 624.0), 4),
      harrell_cindex_eicu  = round(calc_harrell_cindex(lm_e$fg_crrt_time_48, lm_e$fg_crrt_status_48, lp_e), 4),
      auroc_krt28d_eicu    = round(calc_auroc(lm_e$y_krt_28d, p_pure), 4),
      pure_frozen_calibration = calc_calib(lm_e$y_krt_28d, p_pure),
      pure_frozen_dca = dca_per1000(lm_e$y_krt_28d, p_pure),
      recalibrated_calibration = calc_calib(lm_e$y_krt_28d, p_recal),
      recalibrated_dca = dca_per1000(lm_e$y_krt_28d, p_recal),
      alert_workload = alert_workload(lm_e$y_krt_28d, p_pure, lm_e$lead_hr_from_48h)
    )
  }

  strat_a_kdigo <- eval_fg_strategy(kdigo_v, "a_48h_KDIGO_stage_alone")
  strat_b_clin9 <- eval_fg_strategy(clin48_vars, "b_48h_9var_clinical_benchmark")
  strat_c_plus  <- eval_fg_strategy(c(clin48_vars, "logit_p_c3_48h"), "c_9var_plus_predicted_Class3_prob")

  # Check Uno C-index of discharge-ICD-free Class 3 score for post-48h KRT
  lm_e_noicd <- lm_e %>% left_join(data.frame(cohort_stay_id = de0$cohort_stay_id, p_c3_noicd = c3_no_icd$p_rf_e), by = "cohort_stay_id")
  uno_c3_orig_solo  <- round(calc_uno_fg_ipcw_cindex(lm_e$fg_crrt_time_48, lm_e$fg_crrt_status_48, qlogis(pmin(0.995, pmax(0.005, lm_e$p_class3_48h))), tau = 624.0), 4)
  uno_c3_noicd_solo <- round(calc_uno_fg_ipcw_cindex(lm_e_noicd$fg_crrt_time_48, lm_e_noicd$fg_crrt_status_48, qlogis(pmin(0.995, pmax(0.005, lm_e_noicd$p_c3_noicd))), tau = 624.0), 4)

  # (d) Same-input direct KRT prediction trained on the IDENTICAL 17 early features in MIMIC-IV 48h landmark
  dm_dir <- dm0 %>% inner_join(lm_m %>% select(cohort_stay_id, y_krt_28d), by = "cohort_stay_id")
  de_dir <- de0 %>% inner_join(lm_e %>% select(cohort_stay_id, y_krt_28d, fg_crrt_time_48, fg_crrt_status_48, lead_hr_from_48h), by = "cohort_stay_id")
  fcols_dir <- fcols_all[vapply(fcols_all, function(c) sd(dm_dir[[c]], na.rm = TRUE) > 1e-7, logical(1))]

  # Direct Logistic
  g_dir <- suppressWarnings(glm(as.formula(paste("y_krt_28d ~", paste(fcols_dir, collapse = " + "))), family = binomial(), data = dm_dir))
  p_dir_glm <- pmin(0.999, pmax(1e-4, as.numeric(predict(g_dir, newdata = de_dir, type = "response"))))
  # Direct GRF
  set.seed(cfg$seed + 905L)
  pf_dir <- grf::probability_forest(
    X = as.matrix(dm_dir[, fcols_dir, drop = FALSE]),
    Y = factor(dm_dir$y_krt_28d, levels = c(0L, 1L)),
    num.trees = cfg$num_trees, num.threads = cfg$threads, seed = cfg$seed + 905L
  )
  p_dir_grf <- pmin(0.999, pmax(1e-4, as.numeric(predict(pf_dir, newdata = as.matrix(de_dir[, fcols_dir, drop = FALSE]))$predictions[, "1"])))

  eval_direct <- function(p_vec, lbl) {
    lp_v <- qlogis(p_vec)
    list(
      strategy = lbl,
      n_features = length(fcols_dir),
      uno_ipcw_cindex_eicu = round(calc_uno_fg_ipcw_cindex(de_dir$fg_crrt_time_48, de_dir$fg_crrt_status_48, lp_v, tau = 624.0), 4),
      harrell_cindex_eicu  = round(calc_harrell_cindex(de_dir$fg_crrt_time_48, de_dir$fg_crrt_status_48, lp_v), 4),
      auroc_krt28d_eicu    = round(calc_auroc(de_dir$y_krt_28d, p_vec), 4),
      auprc_krt28d_eicu    = round(calc_auprc(de_dir$y_krt_28d, p_vec), 4),
      pure_frozen_calibration = calc_calib(de_dir$y_krt_28d, p_vec),
      pure_frozen_dca = dca_per1000(de_dir$y_krt_28d, p_vec),
      alert_workload = alert_workload(de_dir$y_krt_28d, p_vec, de_dir$lead_hr_from_48h)
    )
  }
  strat_d_glm <- eval_direct(p_dir_glm, "d1_same_input_direct_KRT_Logistic")
  strat_d_grf <- eval_direct(p_dir_grf, "d2_same_input_direct_KRT_GRF")

  # Purely frozen MAKE-28 calibration (zero intercept recalibration) vs recalibrated
  g_mk_ref <- suppressWarnings(glm(as.formula(paste("y_make28 ~", paste(clin48_vars, collapse = " + "))), family = binomial(), data = lm_m))
  g_mk_enh <- suppressWarnings(glm(as.formula(paste("y_make28 ~", paste(c(clin48_vars, "logit_p_c3_48h"), collapse = " + "))), family = binomial(), data = lm_m))
  p_mk0_pure <- as.numeric(predict(g_mk_ref, newdata = lm_e, type = "response"))
  p_mk1_pure <- as.numeric(predict(g_mk_enh, newdata = lm_e, type = "response"))

  payload <- list(
    audit_id = "audit_02_48h_leakage_and_fair_eval",
    generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    execution_mode = cfg$mode,
    privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE, small_cell_threshold = 10L),
    part1_strict48_uo_and_feature_sensitivities = list(
      strict_48h_uo_truncation_impact = list(
        mimic_iv = uo_m[setdiff(names(uo_m), "uo_strict_df")],
        eicu_crd = uo_e[setdiff(names(uo_e), "uo_strict_df")]
      ),
      early_0_48h_class3_classifier_comparison = list(
        original_17_features = c3_orig[c("mimic_oob_auroc_grf", "eicu_frozen_auroc_grf", "eicu_frozen_auprc_grf", "eicu_frozen_auroc_glm")],
        strict_48h_uo_truncated = c3_strict_uo[c("mimic_oob_auroc_grf", "eicu_frozen_auroc_grf", "eicu_frozen_auprc_grf", "eicu_frozen_auroc_glm")],
        discharge_icd_free_no_shock_ckd = c(
          c3_no_icd[c("mimic_oob_auroc_grf", "eicu_frozen_auroc_grf", "eicu_frozen_auprc_grf", "eicu_frozen_auroc_glm")],
          list(solo_uno_cindex_post48h_krt_orig = uno_c3_orig_solo, solo_uno_cindex_post48h_krt_no_icd = uno_c3_noicd_solo)
        ),
        baseline_sofa_only_renji_aligned = c3_bsofa[c("mimic_oob_auroc_grf", "eicu_frozen_auroc_grf", "eicu_frozen_auprc_grf", "eicu_frozen_auroc_glm")]
      )
    ),
    part2_and_3_48h_landmark_fair_comparison_eicu = list(
      eicu_48h_landmark_n_masked = mask_small_cell(nrow(lm_e)),
      eicu_post48h_krt_28d_events_masked = mask_small_cell(sum(lm_e$y_krt_28d == 1L)),
      strategies = list(
        a_kdigo_alone = strat_a_kdigo,
        b_9var_clinical_benchmark = strat_b_clin9,
        c_9var_plus_class3_prob = strat_c_plus,
        d1_same_input_direct_krt_logistic = strat_d_glm,
        d2_same_input_direct_krt_grf = strat_d_grf
      ),
      make28_pure_frozen_eicu = list(
        benchmark_9var = c(list(auroc = round(calc_auroc(lm_e$y_make28, p_mk0_pure), 4)), calc_calib(lm_e$y_make28, p_mk0_pure), dca_per1000(lm_e$y_make28, p_mk0_pure)),
        benchmark_plus_class3 = c(list(auroc = round(calc_auroc(lm_e$y_make28, p_mk1_pure), 4)), calc_calib(lm_e$y_make28, p_mk1_pure), dca_per1000(lm_e$y_make28, p_mk1_pure))
      )
    )
  )

  out_path <- file.path(cfg$outdir, "audit_02_48h_fair_eval.json")
  writeLines(toJSON(payload, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"), out_path)
  cat(sprintf("[Audit-02] Completed mode=%s -> %s\n", cfg$mode, out_path))
}

main()
