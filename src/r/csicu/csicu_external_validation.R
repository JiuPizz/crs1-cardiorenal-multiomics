#!/usr/bin/env Rscript
# ==============================================================================
# CSICU (Cardiac-Surgical ICU) Cross-Continental Independent External Validation of the frozen
# MIMIC-IV CRS-1 72h cardiorenal trajectory model, early-warning classifiers & landmark models.
# Script: src/r/csicu/csicu_external_validation.R   (invoked by run_csicu_validation.py)
#
# Zero-refit transfer: frozen MIMIC-IV [P01, P99] Winsorisation + Z-score parameters and the frozen
# 3-class `lcmm::multlcmm` coefficient vector (outputs/aggregates/lcmm_summary.json); frozen
# 0-24h / 0-48h Class 3 GLM + grf probability forests and frozen 48h landmark benchmark models
# (models/frozen/<mode>/mimic_early_class3_models.rds, exported by
# export_frozen_mimic_early_models.R). Feature engineering, entropy / kappa, C-index, cNRI and DCA
# code is sourced verbatim (functions only) from 01_trajectory_lcmm.R, 02_competing_risk.R and
# 03b_incremental_value_and_bridge.R.
#
# Privacy: input = surrogate-ID Parquet hand-off (no names, no hospital IDs, no timestamps) inside a
# secure temp dir created/deleted by the Python entry point. Every output is cohort-level
# aggregate; small cells optionally masked (`--mask-small-cells 1`); no min/max; console prints
# counts only; head()/print() of patient-level frames is disabled.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival); library(cmprsk); library(grf); library(sandwich); library(lcmm)
  library(dplyr); library(tidyr); library(jsonlite); library(ggplot2); library(patchwork)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}
SCRIPT_DIR <- get_script_dir()
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", "..", ".."))
source(file.path(SCRIPT_DIR, "csicu_helpers.R"))
source(file.path(SCRIPT_DIR, "csicu_firth.R"))

source_functions_only(file.path(REPO_ROOT, "src", "r", "01_trajectory_lcmm.R"), keep = c(
  "compute_relative_entropy", "compute_min_avepp", "preprocess_longitudinal_panel", "summarise_sanitized_dist",
  "compute_skewness", "format_posterior_assignments", "compute_cohen_kappas", "summarise_preprocessing_concordance"))
source_functions_only(file.path(REPO_ROOT, "src", "r", "02_competing_risk.R"), keep = c(
  "prepare_covariate_columns", "build_cov_matrix", "prepare_landmark_72h_cohort"))
source_functions_only(file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"), keep = c(
  "calc_auroc", "calc_auprc", "calc_harrell_cindex", "calc_uno_fg_ipcw_cindex", "interp_roc_prc_grid",
  "calc_cnri_idi", "calc_dca_grid", "calc_dca_thresholds_boot_per1000", "boot_inc_metrics_dual",
  "extract_early_window_features", "prepare_48h_landmark_features", "find_youden_threshold"))

# ------------------------------------------------------------------------------
# CLI & privacy configuration
# ------------------------------------------------------------------------------
parse_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  cfg <- list(in_dir = NULL, out_dir = NULL, mode = "mock",
              lcmm_summary = file.path(REPO_ROOT, "outputs", "aggregates", "lcmm_summary.json"),
              early_models = NULL, bootstrap = 1000L, mask = FALSE, seed = 20261211L, profile_ci = TRUE)
  i <- 1L
  while (i <= length(a)) {
    k <- a[i]; v <- if (i < length(a)) a[i + 1L] else ""
    switch(k,
      "--in-dir" = cfg$in_dir <- v, "--out-dir" = cfg$out_dir <- v, "--mode" = cfg$mode <- v,
      "--lcmm-summary" = cfg$lcmm_summary <- v, "--early-models" = cfg$early_models <- v,
      "--bootstrap" = cfg$bootstrap <- max(50L, as.integer(v)), "--mask-small-cells" = cfg$mask <- (v %in% c("1", "true", "TRUE")),
      "--seed" = cfg$seed <- as.integer(v), "--profile-ci" = cfg$profile_ci <- (v %in% c("1", "true", "TRUE")),
      stop(sprintf("Unknown argument: %s", k)))
    i <- i + 2L
  }
  stopifnot(!is.null(cfg$in_dir), !is.null(cfg$out_dir), cfg$mode %in% c("mock", "real"))
  if (is.null(cfg$early_models)) cfg$early_models <- file.path(REPO_ROOT, "models", "frozen", cfg$mode, "mimic_early_class3_models.rds")
  cfg
}
CFG <- parse_args()
MASK <- isTRUE(CFG$mask)
MIN_CELL_CONT <- if (MASK) 10L else 5L   # n >= 10 when --mask-small-cells is set; n >= 5 otherwise (no Min/Max or individual points in either mode)

# Override (in globalenv) so that every sourced frozen-pipeline function honours the CLI masking choice.
mask_small_cell <- function(n, threshold = 10L) {
  n_int <- as.integer(round(n))
  if (MASK) ifelse(!is.na(n_int) & n_int > 0L & n_int < threshold, paste0("<", threshold), as.character(n_int)) else as.character(n_int)
}
fmt_n_pct <- function(n, d) {
  if (is.na(d) || d == 0L) return("0 (0.0%)")
  if (MASK && n > 0L && n < 10L) return("<10 (suppressed)")
  sprintf("%d (%.1f%%)", as.integer(n), 100 * n / d)
}
fmt_med_iqr <- function(x, digits = 1) {
  x <- x[is.finite(x)]
  if (length(x) < MIN_CELL_CONT) return(sprintf("Suppressed (<%d)", MIN_CELL_CONT))
  q <- quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  fmtd <- paste0("%.", digits, "f")
  sprintf(paste0(fmtd, " [", fmtd, ", ", fmtd, "]"), q[2], q[1], q[3])
}
fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
rnd <- function(x, d = 4) ifelse(is.finite(x), round(x, d), NA_real_)
install_r_print_guard()

LOG <- function(...) cat(sprintf("[CSICU-R] %s\n", sprintf(...)))
CLASS_COLS <- c("Class 1" = "#1B7837", "Class 2" = "#D95F02", "Class 3" = "#B2182B")

# ------------------------------------------------------------------------------
# Load surrogate-ID hand-off
# ------------------------------------------------------------------------------
cohort <- read_pq_any(file.path(CFG$in_dir, "cohort.parquet"))
long <- read_pq_any(file.path(CFG$in_dir, "long.parquet"))
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))
N_TOTAL <- nrow(cohort)
LOG("Loaded analysis cohort N=%s (windows=%s)", mask_small_cell(N_TOTAL), mask_small_cell(nrow(long)))

status_log <- list()
safe_module <- function(name, expr) {
  res <- tryCatch(expr, error = function(e) {
    status_log[[name]] <<- paste0("FAILED: ", conditionMessage(e))
    LOG("Module %s failed: %s", name, conditionMessage(e))
    NULL
  })
  if (!is.null(res) && is.null(status_log[[name]])) status_log[[name]] <<- "SUCCESS"
  res
}

# ==============================================================================
# MODULE 1: Frozen 72h trajectory transfer (zero refit) + scaling / early-CRRT sensitivity
# ==============================================================================
frozen <- fromJSON(CFG$lcmm_summary, simplifyVector = FALSE)
stopifnot(identical(frozen$selected_engine, "lcmm::multlcmm"), as.integer(frozen$optimal_k) == 3L)
K <- 3L
OUTCOMES <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN <- as.numeric(unlist(frozen$frozen_model_coefficients))
names(B_FROZEN) <- names(frozen$frozen_model_coefficients)
FROZEN_STD <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
       severity_sign = as.numeric(p$severity_sign))
})

# Closed-form multlcmm posterior (linear link, random intercept var = 1, nwg = FALSE).
# Verified identical to lcmm::predictClass (max |diff| ~ 1e-14) and cross-checked at run time.
closed_form_posterior <- function(dat, b, outcome_cols) {
  pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  se <- b[11:14]
  L1 <- b[c(15, 17, 19, 21)]; L2 <- b[c(16, 18, 20, 22)]
  ids <- sort(unique(dat$subj_int))
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    z <- c(); mk <- c(); tt <- c()
    for (k in seq_along(outcome_cols)) {
      ok <- !is.na(di[[outcome_cols[k]]])
      z <- c(z, (di[[outcome_cols[k]]][ok] - L1[k]) / L2[k]); mk <- c(mk, rep(k, sum(ok))); tt <- c(tt, di$time_12h[ok])
    }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

lcmm_predictclass_frozen <- function(dat, b, outcome_cols) {
  assign(".csicu_dat", dat, envir = globalenv())
  assign(".csicu_fixed", as.formula(paste0(paste(outcome_cols, collapse = " + "), " ~ 1 + time_12h + time_12h_sq")), envir = globalenv())
  assign(".csicu_B", b, envir = globalenv())
  m <- suppressWarnings(eval(quote(multlcmm(fixed = .csicu_fixed, random = ~1, subject = "subj_int", data = .csicu_dat, ng = 3L,
    mixture = ~ 1 + time_12h + time_12h_sq, nwg = FALSE, link = "linear", B = .csicu_B, maxiter = 0L, verbose = FALSE)), envir = globalenv()))
  m$best <- setNames(b, names(m$best)); m$conv <- 1L
  as.data.frame(lcmm::predictClass(model = m, newdata = dat))
}

# Severity permutation derived from the frozen coefficients: classes ordered by the model-implied mean
# latent cardiorenal process over the 6 windows (identical ordering rule to 01::build_severity_permutation,
# whose empirical score is a positive affine function of the class-mean latent process).
derive_frozen_permutation <- function(b) {
  t <- (0:5) / 6
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  new_to_old <- order(sev)
  old_to_new <- integer(3); old_to_new[new_to_old] <- 1:3
  pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  list(new_to_old = new_to_old, old_to_new = old_to_new, severity_latent_mean_raw = round(sev, 4),
       implied_prior_pct_ordered = round(100 * pri[new_to_old], 2))
}
PERM <- derive_frozen_permutation(B_FROZEN)

long_m <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
  scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg)

classify_frozen <- function(long_sub, frozen_params, check_lcmm = TRUE) {
  prep <- preprocess_longitudinal_panel(long_sub, frozen_params = frozen_params)
  dat <- prep$data
  has_o <- rowSums(!is.na(dat[, OUTCOMES, drop = FALSE])) > 0L
  dat <- dat[has_o, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  cf <- closed_form_posterior(dat, B_FROZEN, OUTCOMES)
  diff <- NA_real_; engine <- "closed_form_multlcmm_posterior"
  pp <- cf
  if (check_lcmm) {
    lc <- tryCatch(lcmm_predictclass_frozen(dat, B_FROZEN, OUTCOMES), error = function(e) NULL)
    if (!is.null(lc)) {
      lc <- lc[order(as.integer(as.character(lc$subj_int))), ]
      diff <- max(abs(as.matrix(lc[, c("prob1", "prob2", "prob3")]) - as.matrix(cf[, c("prob1", "prob2", "prob3")])))
      pp <- lc; engine <- "lcmm::predictClass (frozen B, maxiter = 0)"
    }
  }
  list(assign = format_posterior_assignments(pp, id_map, PERM, K), engine = engine, lcmm_vs_closed_form_max_abs_diff = diff)
}

class_metrics <- function(assign_df) {
  pm <- as.matrix(assign_df[, paste0("traj_prob_c", 1:K)])
  n <- nrow(assign_df)
  rows <- lapply(1:K, function(g) {
    idx <- assign_df$traj_class == g
    list(traj_class = g, traj_label = paste0("Class ", g), n_masked = mask_small_cell(sum(idx)),
         pct = round(100 * mean(idx), 2), avepp = if (sum(idx) > 0) round(mean(pm[idx, g]), 4) else NA_real_)
  })
  ave <- vapply(rows, function(r) if (is.na(r$avepp)) 0 else r$avepp, numeric(1))
  list(n_evaluated_masked = mask_small_cell(n), entropy = round(compute_relative_entropy(pm), 4),
       min_avepp = round(min(ave), 4), min_class_pct = round(min(vapply(rows, function(r) r$pct, numeric(1))), 2),
       classes = rows)
}

m1 <- safe_module("module1_trajectory_transfer", {
  prim <- classify_frozen(long_m, FROZEN_STD, check_lcmm = TRUE)
  primary_assign <- prim$assign
  # (A) CSICU within-cohort [P01, P99] Winsorisation + Z-score + frozen multlcmm coefficients
  wz <- classify_frozen(long_m, NULL, check_lcmm = FALSE)
  conc_wz <- summarise_preprocessing_concordance(primary_assign, wz$assign, K)
  # (B) Exclude 0-72h early CRRT (incl. CRRT with unknown onset)
  early_ids <- cohort$cohort_stay_id[cohort$crrt_any == 1 & (is.na(cohort$crrt_onset_hr) | cohort$crrt_onset_hr <= 72)]
  long_ne <- long_m %>% filter(!(cohort_stay_id %in% early_ids))
  ne_frozen <- classify_frozen(long_ne, FROZEN_STD, check_lcmm = FALSE)
  conc_ne_frozen <- summarise_preprocessing_concordance(primary_assign %>% filter(!(cohort_stay_id %in% early_ids)), ne_frozen$assign, K)
  ne_wz <- classify_frozen(long_ne, NULL, check_lcmm = FALSE)
  conc_ne_wz <- summarise_preprocessing_concordance(primary_assign %>% filter(!(cohort_stay_id %in% early_ids)), ne_wz$assign, K)
  list(
    primary_assign = primary_assign, wz_assign = wz$assign, ne_assign = ne_frozen$assign,
    summary = list(
      transfer_rule = "Zero refit: frozen MIMIC-IV [P01,P99] Winsorisation + Z-score and frozen multlcmm B vector; empirical-Bayes posterior class membership",
      posterior_engine = prim$engine,
      lcmm_predictclass_vs_closed_form_sup_abs_diff = signif(prim$lcmm_vs_closed_form_max_abs_diff, 4),
      frozen_severity_permutation = PERM,
      mimic_iv_reference_class_pct = lapply(frozen$class_distribution$mimic_iv_primary, function(r) list(traj_label = r$traj_label, pct = r$pct)),
      mimic_iv_reference_entropy = frozen$discovery_entropy, eicu_reference_entropy = frozen$external_validation_entropy,
      primary_frozen = class_metrics(primary_assign),
      sensitivity_within_cohort_z = c(list(metrics = class_metrics(wz$assign)), conc_wz),
      sensitivity_excluding_early_crrt_frozen_scaling = c(list(
        note = "Under frozen scaling the posterior of each patient is independent of other patients; agreement is 100% by construction (reported for completeness).",
        n_excluded_early_crrt_masked = mask_small_cell(length(early_ids)), metrics = class_metrics(ne_frozen$assign)), conc_ne_frozen),
      sensitivity_excluding_early_crrt_within_cohort_z = c(list(metrics = class_metrics(ne_wz$assign)), conc_ne_wz)
    )
  )
})
if (is.null(m1)) stop("Module 1 (frozen trajectory transfer) failed; downstream modules require class assignments.")
ASSIGN <- m1$primary_assign
cohort <- cohort %>% left_join(ASSIGN %>% select(cohort_stay_id, traj_class, traj_label, traj_prob_c3), by = "cohort_stay_id")
LOG("Module 1 done: entropy=%.3f | min AvePP=%.3f", m1$summary$primary_frozen$entropy, m1$summary$primary_frozen$min_avepp)

# ==============================================================================
# MODULE 2: Invasive haemodynamics (CVP / RPP), echo LVEF, CPB, shock/LCOS, MCS by class
# ==============================================================================
long_c <- long %>% inner_join(cohort %>% select(cohort_stay_id, traj_class, traj_label), by = "cohort_stay_id")
pat_hemo <- long_c %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  map_med = if (any(is.finite(map_mmhg))) median(map_mmhg, na.rm = TRUE) else NA_real_,
  cvp_gt12_frac = if (any(is.finite(cvp_mmhg))) mean(cvp_mmhg[is.finite(cvp_mmhg)] > 12) else NA_real_,
  rpp_lt60_frac = if (any(is.finite(rpp_mmhg))) mean(rpp_mmhg[is.finite(rpp_mmhg)] < 60) else NA_real_,
  vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
  fb_72h = if (any(is.finite(net_fb_ml_12h))) sum(net_fb_ml_12h, na.rm = TRUE) else NA_real_,
  uo_72h = if (any(is.finite(urine_ml_12h))) sum(urine_ml_12h, na.rm = TRUE) else NA_real_,
  furo_72h = sum(iv_furosemide_eq_mg, na.rm = TRUE),
  .groups = "drop")
cohort <- cohort %>% left_join(pat_hemo, by = "cohort_stay_id")

kw_p <- function(x, g) {
  ok <- is.finite(x) & !is.na(g)
  if (length(unique(g[ok])) < 2L || sum(ok) < 6L) return(NA_real_)
  tryCatch(kruskal.test(x[ok], factor(g[ok]))$p.value, error = function(e) NA_real_)
}
fisher_p <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  tb <- table(factor(g[ok]), factor(x[ok]))
  if (nrow(tb) < 2L || ncol(tb) < 2L) return(NA_real_)
  tryCatch(fisher.test(tb, simulate.p.value = (sum(tb) > 200 || ncol(tb) > 2), B = 20000)$p.value, error = function(e) NA_real_)
}

m2 <- safe_module("module2_hemodynamics", {
  win_rows <- lapply(1:K, function(g) {
    w <- long_c[long_c$traj_class == g, , drop = FALSE]
    nc <- sum(is.finite(w$cvp_mmhg)); nr <- sum(is.finite(w$rpp_mmhg))
    list(traj_label = paste0("Class ", g), n_windows_cvp_masked = mask_small_cell(nc),
         windows_cvp_gt12 = fmt_n_pct(sum(w$cvp_mmhg > 12, na.rm = TRUE), nc),
         n_windows_rpp_masked = mask_small_cell(nr), windows_rpp_lt60 = fmt_n_pct(sum(w$rpp_mmhg < 60, na.rm = TRUE), nr))
  })
  tests <- list(
    cvp_patient_median_kruskal_p = rnd(kw_p(cohort$cvp_med, cohort$traj_class), 6),
    rpp_patient_median_kruskal_p = rnd(kw_p(cohort$rpp_med, cohort$traj_class), 6),
    map_patient_median_kruskal_p = rnd(kw_p(cohort$map_med, cohort$traj_class), 6),
    lvef_kruskal_p = rnd(kw_p(cohort$baseline_lvef_pct, cohort$traj_class), 6),
    cpb_kruskal_p = rnd(kw_p(cohort$cpb_minutes, cohort$traj_class), 6),
    cvp_gt12_window_fraction_kruskal_p = rnd(kw_p(cohort$cvp_gt12_frac, cohort$traj_class), 6),
    rpp_lt60_window_fraction_kruskal_p = rnd(kw_p(cohort$rpp_lt60_frac, cohort$traj_class), 6),
    shock_or_lcos_fisher_p = rnd(fisher_p(cohort$shock_or_lcos, cohort$traj_class), 6),
    iabp_fisher_p = rnd(fisher_p(cohort$mcs_iabp, cohort$traj_class), 6),
    ecmo_fisher_p = rnd(fisher_p(cohort$mcs_ecmo, cohort$traj_class), 6)
  )
  list(unit_of_analysis = "patient (0-72h per-patient median of 12h windows); window-level threshold exposure pooled within class",
       window_threshold_exposure = win_rows, tests = tests)
})

# ==============================================================================
# MODULE 3: 72h landmark competing-risk / Cox / modified-Poisson models (+ Firth when sparse)
# ==============================================================================
to_mimic_schema <- function(d) {
  d %>% mutate(
    age_years = age_yr, gender = ifelse(male == 1, "M", "F"), baseline_ckd_flag = baseline_ckd,
    has_cardiogenic_shock = cardiogenic_shock, non_renal_sofa_w0 = non_renal_sofa,
    baseline_lactate_imputed = baseline_lactate, lactate_missing_flag = lactate_missing,
    baseline_scr_mg_dl = baseline_scr_mgdl, map_72h_mean_mmhg = map_med,
    hosp_disch_hr_from_icu = ifelse(death_28d == 0 & is.finite(outcome_time_hr) & (outcome_time_hr == 48 | outcome_time_hr == 72),
                                    outcome_time_hr + 0.05, outcome_time_hr),
    in_hosp_death_hr_from_icu = ifelse(death_28d == 1, outcome_time_hr, NA_real_),
    death_in_hosp = death_28d,
    crrt_onset_hr = ifelse(crrt_any == 1 & !is.na(crrt_onset_hr) & crrt_onset_hr <= 672, crrt_onset_hr, NA_real_),
    make28_in_hosp = make28_composite)
}
cohort_ms <- to_mimic_schema(cohort)

fit_landmark_models <- function(lm_df, cohort_label) {
  rows <- list()
  classes <- sort(unique(lm_df$traj_class))
  if (!(1L %in% classes) || !(3L %in% classes)) {
    return(list(rows = data.frame(cohort = cohort_label, status = "SKIPPED: Class 1 or Class 3 absent in landmark cohort"), n = nrow(lm_df)))
  }
  non_ref <- setdiff(classes, 1L)
  X_traj <- sapply(non_ref, function(c_id) as.numeric(lm_df$traj_class == c_id))
  if (!is.matrix(X_traj)) X_traj <- matrix(X_traj, ncol = length(non_ref))
  colnames(X_traj) <- paste0("Class_", non_ref, "_vs_Class_1")
  X_full_cov <- build_cov_matrix(lm_df, include_map_covariate = FALSE)
  pars_cols <- intersect(c("age_per_10yr", "non_renal_sofa_w0"), colnames(X_full_cov))
  specs <- list(
    list(id = "Unadjusted", X = X_traj),
    list(id = "Parsimonious (age + non-renal SOFA)", X = cbind(X_traj, X_full_cov[, pars_cols, drop = FALSE])),
    list(id = "Full 6-covariate", X = cbind(X_traj, X_full_cov))
  )
  tgt <- "Class_3_vs_Class_1"
  endpoints <- list(
    list(code = "post72h_new_crrt", label = "Post-72h new-onset CRRT", method = "Fine-Gray sHR (death = competing event)",
         ev = lm_df$lm_crrt_status == 1L, time = lm_df$lm_crrt_time_hr, status = lm_df$lm_crrt_status),
    list(code = "post72h_death_28d", label = "Post-72h 28-day death", method = "Cause-specific Cox HR",
         ev = lm_df$lm_death28_event == 1L, time = lm_df$lm_death28_time_hr, status = lm_df$lm_death28_event),
    list(code = "make28", label = "MAKE-28", method = "Modified Poisson RR (HC1 robust variance)",
         ev = lm_df$lm_make28 == 1L, time = NULL, status = lm_df$lm_make28)
  )
  for (ep in endpoints) {
    n_ev <- sum(ep$ev, na.rm = TRUE)
    n_comp <- if (ep$code == "post72h_new_crrt") sum(ep$status == 2L) else NA_integer_
    ev_c1 <- sum(ep$ev & lm_df$traj_class == 1L, na.rm = TRUE); ev_c3 <- sum(ep$ev & lm_df$traj_class == 3L, na.rm = TRUE)
    for (sp in specs) {
      X <- sp$X
      X <- X[, apply(X, 2, function(cl) sd(cl) > 1e-8), drop = FALSE]
      j <- match(tgt, colnames(X))
      base_row <- list(cohort = cohort_label, endpoint_code = ep$code, endpoint = ep$label, method = ep$method,
                       model = sp$id, n_landmark_masked = mask_small_cell(nrow(lm_df)), n_events_masked = mask_small_cell(n_ev),
                       n_competing_death_masked = if (is.na(n_comp)) NA_character_ else mask_small_cell(n_comp),
                       model_parameters_k = ncol(X), epv_ratio = round(n_ev / max(1, ncol(X)), 2))
      est <- list(beta = NA_real_, se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, conv = FALSE)
      if (n_ev >= 2L && !is.na(j)) {
        if (ep$code == "post72h_new_crrt") {
          f <- tryCatch(cmprsk::crr(ep$time, ep$status, X, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
          if (!is.null(f) && isTRUE(f$converged)) {
            b <- f$coef[j]; s <- sqrt(f$var[j, j]); est <- list(beta = b, se = s, lo = b - 1.96 * s, hi = b + 1.96 * s, p = 2 * pnorm(-abs(b / s)), conv = TRUE)
          }
        } else if (ep$code == "post72h_death_28d") {
          f <- tryCatch(suppressWarnings(coxph(Surv(ep$time, ep$status) ~ X, ties = "efron", control = coxph.control(iter.max = 80))), error = function(e) NULL)
          if (!is.null(f) && all(is.finite(coef(f)))) {
            b <- coef(f)[j]; s <- sqrt(vcov(f)[j, j]); est <- list(beta = b, se = s, lo = b - 1.96 * s, hi = b + 1.96 * s, p = 2 * pnorm(-abs(b / s)), conv = TRUE)
          }
        } else {
          dfp <- data.frame(y = as.numeric(ep$status), X)
          f <- tryCatch(suppressWarnings(glm(y ~ ., family = poisson(link = "log"), data = dfp, control = glm.control(maxit = 100))), error = function(e) NULL)
          if (!is.null(f) && isTRUE(f$converged) && all(is.finite(coef(f)))) {
            V <- sandwich::vcovHC(f, type = "HC1"); b <- coef(f)[j + 1L]; s <- sqrt(V[j + 1L, j + 1L])
            est <- list(beta = b, se = s, lo = b - 1.96 * s, hi = b + 1.96 * s, p = 2 * pnorm(-abs(b / s)), conv = TRUE)
          }
        }
      }
      separation <- (ev_c1 == 0L || ev_c3 == 0L)
      if (est$conv && (abs(est$beta) > 10 || !is.finite(est$se) || est$se > 20)) est$conv <- FALSE
      rows[[length(rows) + 1L]] <- c(base_row, list(estimator = "Standard ML", estimate_type = c(post72h_new_crrt = "sHR", post72h_death_28d = "HR", make28 = "RR")[[ep$code]],
        estimate = rnd(exp(est$beta)), ci_lower95 = rnd(exp(est$lo)), ci_upper95 = rnd(exp(est$hi)), p_value = rnd(est$p, 6),
        converged = est$conv, ci_method = "Wald"))
      firth_reason <- c()
      if (sp$id == "Full 6-covariate" && (n_ev / max(1, ncol(X))) < 10) firth_reason <- c(firth_reason, "EPV<10")
      if (!est$conv) firth_reason <- c(firth_reason, "non-convergence")
      if (separation) firth_reason <- c(firth_reason, "zero events in Class 1 or Class 3 (separation)")
      if (length(firth_reason) > 0L && n_ev >= 1L && !is.na(j)) {
        ff <- tryCatch({
          if (ep$code == "post72h_new_crrt") {
            firth_fit(fg_ll_info_factory(ep$time, ep$status, X), rep(0, ncol(X)), j, CFG$profile_ci)
          } else if (ep$code == "post72h_death_28d") {
            firth_fit(cox_ll_info_factory(ep$time, ep$status, X, "efron"), rep(0, ncol(X)), j, CFG$profile_ci)
          } else {
            Xp <- cbind(1, X); init <- c(log(max(1e-3, mean(ep$status))), rep(0, ncol(X)))
            r <- firth_fit(poisson_ll_info_factory(as.numeric(ep$status), Xp), init, j + 1L, CFG$profile_ci)
            r$beta <- r$beta[-1]; r$se <- r$se[-1]; r
          }
        }, error = function(e) NULL)
        if (!is.null(ff)) {
          rows[[length(rows) + 1L]] <- c(base_row, list(estimator = paste0("Firth penalised (", paste(firth_reason, collapse = "; "), ")"),
            estimate_type = c(post72h_new_crrt = "sHR", post72h_death_28d = "HR", make28 = "RR")[[ep$code]],
            estimate = rnd(exp(ff$beta[j])), ci_lower95 = rnd(exp(ff$ci_beta[1])), ci_upper95 = rnd(exp(ff$ci_beta[2])),
            p_value = rnd(ff$p_value, 6), converged = ff$converged, ci_method = ff$ci_method))
        }
      }
    }
  }
  list(rows = bind_rows(lapply(rows, as.data.frame, stringsAsFactors = FALSE)), n = nrow(lm_df))
}

landmark_cif_grid <- function(lm_df) {
  grid <- sort(unique(c(seq(0, 600, by = 48), 600)))
  ci <- tryCatch(cmprsk::cuminc(lm_df$lm_crrt_time_hr, lm_df$lm_crrt_status, group = lm_df$traj_label, cencode = 0), error = function(e) NULL)
  if (is.null(ci)) return(data.frame())
  tp <- cmprsk::timepoints(ci, times = grid)
  out <- list()
  for (g in sort(unique(lm_df$traj_label))) {
    key <- paste0(g, " 1")
    n_g <- sum(lm_df$traj_label == g)
    if (!(key %in% rownames(tp$est)) || n_g < MIN_CELL_CONT) next
    est <- as.numeric(tp$est[key, ])
    # Extend horizontal step curve to full 600h (28-day) follow-up using last finite CIF estimate
    fin <- which(is.finite(est))
    if (length(fin) > 0L) {
      last_idx <- max(fin)
      if (last_idx < length(est)) est[(last_idx + 1L):length(est)] <- est[last_idx]
    }
    out[[g]] <- data.frame(panel = "D", series = g, x = grid, y = est, ylo = NA_real_, yhi = NA_real_)
  }
  gray_p <- if (!is.null(ci$Tests) && "1" %in% rownames(ci$Tests)) ci$Tests["1", "pv"] else NA_real_
  list(grid = bind_rows(out), gray_p = gray_p)
}

m3 <- safe_module("module3_landmark72h", {
  # Compute landmark exclusion flow on the full trajectory-evaluable cohort BEFORE filtering to landmark_72h == 1
  full_traj <- cohort_ms %>% filter(!is.na(traj_class))
  prep <- prepare_landmark_72h_cohort(full_traj)
  lm_df <- prep$data
  n_py_lm72 <- sum(!is.na(full_traj$landmark_72h_alive_crrt_free) & full_traj$landmark_72h_alive_crrt_free == 1)
  n_mismatch <- n_py_lm72 - nrow(lm_df)
  main_res <- fit_landmark_models(lm_df, "72h landmark cohort (alive & CRRT-free at 72h)")
  sub_df <- lm_df %>% filter(!is.na(established_aki_0_24h) & established_aki_0_24h == 1)
  sub_res <- fit_landmark_models(sub_df, "Established CRS-1 subgroup (AKI within 0-24h)")
  cif <- landmark_cif_grid(lm_df)
  by_class <- lapply(1:K, function(g) {
    s <- lm_df[lm_df$traj_class == g, , drop = FALSE]
    list(traj_label = paste0("Class ", g), n_masked = mask_small_cell(nrow(s)),
         post72h_new_crrt = fmt_n_pct(sum(s$lm_crrt_status == 1L), nrow(s)),
         post72h_death_28d = fmt_n_pct(sum(s$lm_death28_event == 1L), nrow(s)),
         make28 = fmt_n_pct(sum(s$lm_make28 == 1L, na.rm = TRUE), nrow(s)))
  })
  list(rows = bind_rows(main_res$rows, sub_res$rows), cif = cif, by_class = by_class,
       flow = c(prep$flow, list(python_flag_vs_r_rederivation_mismatch_n = n_mismatch,
                                early_aki_subgroup_n_masked = mask_small_cell(nrow(sub_df)))))
})

# ==============================================================================
# MODULE 4: Frozen 0-24h / 0-48h early-warning classifiers + 48h landmark incremental value
# ==============================================================================
EARLY <- if (file.exists(CFG$early_models)) readRDS(CFG$early_models) else NULL
if (!is.null(EARLY) && CFG$mode == "real" && !identical(EARLY$meta$execution_mode, "real")) {
  stop("Real-mode CSICU validation refuses mock-trained frozen early classifiers. Run export_frozen_mimic_early_models.R --mode real first.")
}
traj_df <- cohort_ms %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), traj_class, age_years, gender, baseline_ckd_flag,
  has_cardiogenic_shock, baseline_scr_mg_dl, baseline_lactate_imputed, lactate_missing_flag, non_renal_sofa_w0,
  hosp_disch_hr_from_icu, in_hosp_death_hr_from_icu, crrt_onset_hr, death_in_hosp, make28_in_hosp, kdigo_stage_48h)
ts_df <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx), scr_mg_dl = scr_mgdl,
  scr_slope_12h, urine_output_ml = urine_ml_12h, urine_rate_ml_kg_h = uo_ml_kg_h, net_fluid_balance_ml = net_fb_ml_12h,
  map_mmhg, vis_score, furosemide_eq_mg = iv_furosemide_eq_mg, non_renal_sofa = NA_real_)

predict_glm_coef <- function(coefs, d) {
  cf <- unlist(coefs); lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(d))
  for (nm in setdiff(names(cf), "(Intercept)")) lp <- lp + as.numeric(cf[[nm]]) * as.numeric(d[[nm]])
  plogis(lp)
}
calib <- function(y, p) {
  lp <- qlogis(pmin(1 - 1e-6, pmax(1e-6, p)))
  sl <- tryCatch(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2], error = function(e) NA_real_)
  it <- tryCatch(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial())))[1], error = function(e) NA_real_)
  c(slope = as.numeric(sl), citl = as.numeric(it))
}
eval_classifier <- function(y, p, thr, B, seed) {
  pt <- c(auroc = calc_auroc(y, p), auprc = calc_auprc(y, p), calib(y, p), brier = mean((y - p)^2),
          sens = if (sum(y == 1) > 0) mean(p[y == 1] >= thr) else NA_real_, spec = if (sum(y == 0) > 0) mean(p[y == 0] < thr) else NA_real_)
  set.seed(seed)
  bm <- matrix(NA_real_, B, length(pt))
  n <- length(y)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    yb <- y[idx]; pb <- p[idx]
    if (sum(yb == 1) < 2 || sum(yb == 0) < 2) next
    bm[b, ] <- c(calc_auroc(yb, pb), calc_auprc(yb, pb), calib(yb, pb), mean((yb - pb)^2), mean(pb[yb == 1] >= thr), mean(pb[yb == 0] < thr))
  }
  ci <- apply(bm, 2, function(v) { v <- v[is.finite(v)]; if (length(v) >= 20) quantile(v, c(0.025, 0.975), names = FALSE) else c(NA, NA) })
  list(point = pt, lo = ci[1, ], hi = ci[2, ], n_valid_boot = sum(stats::complete.cases(bm)))
}

m4a <- safe_module("module4a_early_warning", {
  if (is.null(EARLY)) stop("Frozen early classifiers not found; run src/r/csicu/export_frozen_mimic_early_models.R")
  rows <- list(); curves <- list(); preds <- list()
  for (sh in c("24h", "48h")) {
    w <- EARLY$windows[[sh]]
    fm <- w$frozen_meds
    fm$top_cls <- 3L  # target = frozen-transfer Class 3 of the K = 3 frozen model
    ep <- extract_early_window_features(traj_df, ts_df, w$max_window_idx, fm)
    de <- ep$data
    p_glm <- predict_glm_coef(w$glm_coefficients, de)
    p_rf <- as.numeric(predict(w$forest, newdata = as.matrix(de[, w$feature_columns, drop = FALSE]))$predictions[, "1"])
    preds[[sh]] <- data.frame(cohort_stay_id = de$cohort_stay_id, p_rf = p_rf, p_glm = p_glm)
    for (clf in list(list(id = "Logistic_Regression", p = p_glm, s = 1L), list(id = "Probability_Forest_GRF", p = p_rf, s = 2L))) {
      r <- eval_classifier(de$y_class3, clf$p, w$youden_threshold_grf, CFG$bootstrap, CFG$seed + (if (sh == "24h") 100L else 200L) + clf$s)
      mets <- c("auroc", "auprc", "slope", "citl", "brier", "sens", "spec")
      lbl <- c(auroc = "AUROC", auprc = "AUPRC", slope = "Calibration slope", citl = "Calibration intercept (CITL)",
               brier = "Brier score", sens = "Sensitivity @ frozen MIMIC Youden threshold", spec = "Specificity @ frozen MIMIC Youden threshold")
      for (m in mets) rows[[length(rows) + 1L]] <- data.frame(section = "4A Early warning (frozen classifier -> 72h Class 3)",
        analysis = w$label, model = clf$id, metric = lbl[[m]], estimate = rnd(r$point[[m]]),
        ci_lower95 = rnd(r$lo[which(mets == m)]), ci_upper95 = rnd(r$hi[which(mets == m)]),
        n_masked = mask_small_cell(nrow(de)), n_events_masked = mask_small_cell(sum(de$y_class3 == 1L)),
        note = sprintf("%d bootstrap resamples (percentile CI)", CFG$bootstrap), stringsAsFactors = FALSE)
      g <- interp_roc_prc_grid(de$y_class3, clf$p, "CSICU", w$label, clf$id)
      if (nrow(g)) curves[[length(curves) + 1L]] <- g
    }
  }
  pw <- preds[["24h"]] %>% rename(p_class3_24h = p_rf, p_class3_24h_glm = p_glm) %>%
    inner_join(preds[["48h"]] %>% rename(p_class3_48h = p_rf, p_class3_48h_glm = p_glm), by = "cohort_stay_id")
  list(rows = bind_rows(rows), curves = bind_rows(curves), pred_wide = pw,
       frozen_thresholds = lapply(EARLY$windows, function(w) round(w$youden_threshold_grf, 4)),
       frozen_model_meta = EARLY$meta[c("execution_mode", "generated_at_utc", "grf_version", "num_trees", "seed")])
})

m4b <- safe_module("module4b_landmark48_incremental", {
  if (is.null(m4a)) stop("requires module 4A predictions")
  L <- EARLY$landmark48
  p48 <- prepare_48h_landmark_features(traj_df, ts_df, m4a$pred_wide, L$frozen_meds)
  dd <- p48$data
  n_py <- sum(cohort$landmark_48h_alive_crrt_free == 1, na.rm = TRUE)
  rows <- list(); dca_key <- list(); dca_grid <- list()
  B <- CFG$bootstrap
  add_row <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
  for (comp in names(L$models)) {
    mdl <- L$models[[comp]]
    rv <- unlist(mdl$reference_vars); ev <- unlist(mdl$enhanced_vars)
    sb <- if (grepl("KDIGO", comp)) 700L else 800L
    # (A) Post-48h new CRRT with frozen Fine-Gray coefficients
    if (isTRUE(mdl$crrt_finegray_converged) && sum(dd$y_crrt_bin) >= 2L) {
      X0 <- as.matrix(dd[, rv, drop = FALSE]); X1 <- as.matrix(dd[, ev, drop = FALSE])
      lp0 <- as.numeric(X0 %*% as.numeric(unlist(mdl$crrt_fg_coef_ref)))
      lp1 <- as.numeric(X1 %*% as.numeric(unlist(mdl$crrt_fg_coef_enh)))
      cif2p <- function(cif0, lp) pmin(0.999, pmax(1e-4, 1 - exp(-(-log(1 - cif0)) * exp(pmin(pmax(lp, -8), 8)))))
      p0 <- cif2p(mdl$crrt_fg_baseline_cif624_ref, lp0); p1 <- cif2p(mdl$crrt_fg_baseline_cif624_enh, lp1)
      recal <- sum(dd$y_crrt_bin) >= 5L
      if (recal) {
        o <- mean(dd$y_crrt_bin)
        p0 <- pmin(0.999, pmax(1e-4, p0 * o / max(1e-4, mean(p0)))); p1 <- pmin(0.999, pmax(1e-4, p1 * o / max(1e-4, mean(p1))))
      }
      t48 <- dd$fg_crrt_time_48; s48 <- dd$fg_crrt_status_48
      cu0 <- calc_uno_fg_ipcw_cindex(t48, s48, lp0, tau = 624); cu1 <- calc_uno_fg_ipcw_cindex(t48, s48, lp1, tau = 624)
      ch0 <- calc_harrell_cindex(t48, s48, lp0); ch1 <- calc_harrell_cindex(t48, s48, lp1)
      a0 <- calc_auroc(dd$y_crrt_bin, p0); a1 <- calc_auroc(dd$y_crrt_bin, p1)
      ni <- calc_cnri_idi(dd$y_crrt_bin, p0, p1)
      bt <- boot_inc_metrics_dual(dd$y_crrt_bin,
        function(i) calc_uno_fg_ipcw_cindex(t48[i], s48[i], lp0[i], tau = 624), function(i) calc_uno_fg_ipcw_cindex(t48[i], s48[i], lp1[i], tau = 624),
        function(i) calc_harrell_cindex(t48[i], s48[i], lp0[i]), function(i) calc_harrell_cindex(t48[i], s48[i], lp1[i]),
        p0, p1, B, CFG$seed + sb + 2L)
      set.seed(CFG$seed + sb + 3L)
      ba <- replicate(B, { i <- sample.int(nrow(dd), nrow(dd), TRUE); calc_auroc(dd$y_crrt_bin[i], p1[i]) - calc_auroc(dd$y_crrt_bin[i], p0[i]) })
      sa <- bt$q_p(ba, a1 - a0)
      su <- bt$q_p(bt$dc_uno_b, cu1 - cu0); sh <- bt$q_p(bt$dc_har_b, ch1 - ch0); sn <- bt$q_p(bt$cnri_b, ni$cnri); si <- bt$q_p(bt$idi_b, ni$idi)
      base <- list(section = "4B 48h landmark incremental value", comparison = comp, endpoint = "Post-48h new-onset CRRT (death competing)",
                   n_masked = mask_small_cell(nrow(dd)), n_events_masked = mask_small_cell(sum(dd$y_crrt_bin)))
      mk <- function(metric, r0, r1, d, s) do.call(add_row, c(base, list(metric = metric, reference = rnd(r0), plus_pred_class3 = rnd(r1),
        delta = rnd(d), delta_ci_lower95 = rnd(s$lo), delta_ci_upper95 = rnd(s$hi), delta_p_value = rnd(s$p, 6),
        note = if (recal) "Frozen MIMIC-IV Fine-Gray coefficients; CSICU mean-risk recalibration (as eICU)" else "Frozen MIMIC-IV Fine-Gray coefficients; no recalibration (<5 events)")))
      mk("Uno IPCW competing-risk C-index (tau = 624h)", cu0, cu1, cu1 - cu0, su)
      mk("Harrell cause-specific C-index", ch0, ch1, ch1 - ch0, sh)
      mk("AUROC (binary post-48h CRRT)", a0, a1, a1 - a0, sa)
      mk("Continuous NRI", NA, NA, ni$cnri, sn)
      mk("IDI", NA, NA, ni$idi, si)
      dk <- calc_dca_thresholds_boot_per1000(dd$y_crrt_bin, p0, p1, c(0.05, 0.10, 0.15), "48h_Landmark", comp, "CSICU",
                                             "landmark48_crrt_post48h", "Post-48h new-onset CRRT", B, CFG$seed + sb + 20L)
      dca_key[[length(dca_key) + 1L]] <- dk
      dca_grid[[length(dca_grid) + 1L]] <- calc_dca_grid(dd$y_crrt_bin, p0, p1, seq(0.01, 0.25, by = 0.01),
                                                         "CSICU", "landmark48_crrt_post48h", "Post-48h new-onset CRRT") %>%
        mutate(model_comparison = comp)
    }
    # (B) Post-48h MAKE-28 with frozen logistic coefficients
    if (sum(dd$y_make28) >= 2L && sum(dd$y_make28 == 0) >= 2L) {
      p0 <- predict_glm_coef(mdl$make28_glm_coef_ref, dd); p1 <- predict_glm_coef(mdl$make28_glm_coef_enh, dd)
      recal <- sum(dd$y_make28) >= 5L
      if (recal) {
        l0 <- qlogis(pmin(0.9999, pmax(1e-4, p0))); l1 <- qlogis(pmin(0.9999, pmax(1e-4, p1)))
        o0 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(l0), family = binomial())))[1]
        o1 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(l1), family = binomial())))[1]
        if (is.finite(o0)) p0 <- plogis(l0 + o0); if (is.finite(o1)) p1 <- plogis(l1 + o1)
      }
      a0 <- calc_auroc(dd$y_make28, p0); a1 <- calc_auroc(dd$y_make28, p1); ni <- calc_cnri_idi(dd$y_make28, p0, p1)
      bt <- boot_inc_metrics_dual(dd$y_make28, function(i) calc_auroc(dd$y_make28[i], p0[i]), function(i) calc_auroc(dd$y_make28[i], p1[i]),
                                  NULL, NULL, p0, p1, B, CFG$seed + sb + 12L)
      sa <- bt$q_p(bt$dc_uno_b, a1 - a0); sn <- bt$q_p(bt$cnri_b, ni$cnri); si <- bt$q_p(bt$idi_b, ni$idi)
      base <- list(section = "4B 48h landmark incremental value", comparison = comp, endpoint = "Post-48h MAKE-28",
                   n_masked = mask_small_cell(nrow(dd)), n_events_masked = mask_small_cell(sum(dd$y_make28)))
      mk <- function(metric, r0, r1, d, s) do.call(add_row, c(base, list(metric = metric, reference = rnd(r0), plus_pred_class3 = rnd(r1),
        delta = rnd(d), delta_ci_lower95 = rnd(s$lo), delta_ci_upper95 = rnd(s$hi), delta_p_value = rnd(s$p, 6),
        note = if (recal) "Frozen MIMIC-IV logistic coefficients; CSICU intercept recalibration (as eICU)" else "Frozen MIMIC-IV logistic coefficients; no recalibration (<5 events)")))
      mk("AUROC", a0, a1, a1 - a0, sa)
      mk("Continuous NRI", NA, NA, ni$cnri, sn)
      mk("IDI", NA, NA, ni$idi, si)
      dca_key[[length(dca_key) + 1L]] <- calc_dca_thresholds_boot_per1000(dd$y_make28, p0, p1, c(0.05, 0.10, 0.15), "48h_Landmark", comp,
                                                                           "CSICU", "landmark48_make28_post48h", "Post-48h MAKE-28", B, CFG$seed + sb + 40L)
    }
  }
  list(rows = bind_rows(rows), dca_key = bind_rows(dca_key), dca_grid = bind_rows(dca_grid),
       landmark48_n_masked = mask_small_cell(nrow(dd)), python_flag_n_masked = mask_small_cell(n_py),
       python_flag_vs_r_rederivation_mismatch_n = n_py - nrow(dd))
})

# ==============================================================================
# MODULE 5: Publication tables, 6-panel vector figure, summary JSON
# ==============================================================================
dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
grp_levels <- c("Overall", paste0("Class ", 1:K))
grp_idx <- function(g) if (g == "Overall") rep(TRUE, nrow(cohort)) else (!is.na(cohort$traj_label) & cohort$traj_label == g)

cont_row <- function(section, label, x, digits = 1) {
  vals <- vapply(grp_levels, function(g) fmt_med_iqr(x[grp_idx(g)], digits), character(1))
  data.frame(section = section, variable = label, t(vals), p_value = fmt_p(kw_p(x, cohort$traj_class)), test = "Kruskal-Wallis",
             check.names = FALSE, stringsAsFactors = FALSE)
}
bin_row <- function(section, label, x) {
  vals <- vapply(grp_levels, function(g) { xi <- x[grp_idx(g)]; fmt_n_pct(sum(xi == 1, na.rm = TRUE), sum(!is.na(xi))) }, character(1))
  data.frame(section = section, variable = label, t(vals), p_value = fmt_p(fisher_p(x, cohort$traj_class)), test = "Fisher exact",
             check.names = FALSE, stringsAsFactors = FALSE)
}
cat_rows <- function(section, label, x) {
  lv <- sort(unique(x[!is.na(x)]))
  p <- fmt_p(fisher_p(x, cohort$traj_class))
  bind_rows(lapply(seq_along(lv), function(i) {
    vals <- vapply(grp_levels, function(g) { xi <- x[grp_idx(g)]; fmt_n_pct(sum(xi == lv[i], na.rm = TRUE), sum(!is.na(xi))) }, character(1))
    data.frame(section = section, variable = paste0(label, ": ", lv[i]), t(vals), p_value = if (i == 1) p else "",
               test = if (i == 1) "Fisher exact (Monte-Carlo)" else "", check.names = FALSE, stringsAsFactors = FALSE)
  }))
}
n_row <- data.frame(section = "Cohort", variable = "Patients, n", t(vapply(grp_levels, function(g) mask_small_cell(sum(grp_idx(g))), character(1))),
                    p_value = "", test = "", check.names = FALSE, stringsAsFactors = FALSE)
pct_row <- data.frame(section = "Cohort", variable = "Frozen-transfer class share, %",
                      t(vapply(grp_levels, function(g) sprintf("%.1f", 100 * mean(grp_idx(g))), character(1))), p_value = "", test = "",
                      check.names = FALSE, stringsAsFactors = FALSE)
table1 <- bind_rows(
  n_row, pct_row,
  cont_row("Demographics & surgery", "Age, years, median [IQR]", cohort$age_yr),
  bin_row("Demographics & surgery", "Male sex, n (%)", cohort$male),
  cont_row("Demographics & surgery", "Weight, kg, median [IQR]", cohort$weight_kg),
  cat_rows("Demographics & surgery", "Surgery type", cohort$surgery_group),
  cont_row("Demographics & surgery", "Cardiopulmonary bypass time, minutes, median [IQR]", cohort$cpb_minutes, 0),
  bin_row("Severity", "Cardiogenic shock or LCOS, n (%)", cohort$shock_or_lcos),
  bin_row("Severity", "Low cardiac output syndrome (LCOS), n (%)", cohort$lcos_flag),
  bin_row("Severity", "Baseline CKD stage 3-4, n (%)", cohort$baseline_ckd),
  cont_row("Severity", "Baseline SCr, mg/dL, median [IQR]", cohort$baseline_scr_mgdl, 2),
  cont_row("Severity", "Baseline SCr, umol/L, median [IQR]", cohort$baseline_scr_umol, 0),
  cat_rows("Severity", "Baseline SCr source (zero look-ahead)", cohort$baseline_scr_source),
  cont_row("Severity", "Non-renal SOFA, median [IQR]", cohort$non_renal_sofa),
  cont_row("Severity", "Baseline lactate, mmol/L, median [IQR]", cohort$baseline_lactate),
  cont_row("Severity", "Baseline NT-proBNP, pg/mL, median [IQR]", cohort$baseline_np_pgml, 0),
  cont_row("Severity", "Baseline echocardiographic LVEF, %, median [IQR]", cohort$baseline_lvef_pct, 0),
  bin_row("Mechanical circulatory support", "IABP, n (%)", cohort$mcs_iabp),
  bin_row("Mechanical circulatory support", "ECMO, n (%)", cohort$mcs_ecmo),
  bin_row("Mechanical circulatory support", "Any MCS, n (%)", cohort$mcs_any),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "CVP, mmHg, median [IQR]", cohort$cvp_med),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Renal perfusion pressure (MAP - CVP), mmHg, median [IQR]", cohort$rpp_med),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "MAP, mmHg, median [IQR]", cohort$map_med),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Share of 12h windows with CVP > 12 mmHg, %, median [IQR]", 100 * cohort$cvp_gt12_frac, 0),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Share of 12h windows with RPP < 60 mmHg, %, median [IQR]", 100 * cohort$rpp_lt60_frac, 0),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Peak VIS 0-72h, median [IQR]", cohort$vis_peak),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Cumulative net fluid balance 0-72h, mL, median [IQR]", cohort$fb_72h, 0),
  cont_row("Invasive haemodynamics (0-72h, per-patient median)", "Cumulative urine output 0-72h, mL, median [IQR]", cohort$uo_72h, 0),
  bin_row("Outcomes", "Established AKI within 0-24h, n (%)", cohort$established_aki_0_24h),
  bin_row("Outcomes", "KDIGO stage >= 1 by 48h, n (%)", as.numeric(cohort$kdigo_stage_48h >= 1)),
  bin_row("Outcomes", "KDIGO stage 2-3 by 7d, n (%)", as.numeric(cohort$kdigo_stage_7d >= 2)),
  bin_row("Outcomes", "SCr-only AKI stage 2-3, n (%)", cohort$pure_scr_aki_stage23),
  bin_row("Outcomes", "Any CRRT within 28d, n (%)", as.numeric(cohort$crrt_any == 1 & (is.na(cohort$crrt_onset_hr) | cohort$crrt_onset_hr <= 672))),
  bin_row("Outcomes", "Post-72h new-onset CRRT, n (%)", cohort$post_72h_new_crrt),
  bin_row("Outcomes", "28-day death, n (%)", cohort$death_28d),
  bin_row("Outcomes", "Persistent SCr >= 2x baseline at day 28, n (%)", cohort$persistent_scr_2x),
  bin_row("Outcomes", "MAKE-28, n (%)", cohort$make28_composite),
  cont_row("Outcomes", "ICU length of stay, h, median [IQR]", cohort$icu_los_hr, 0)
)
colnames(table1) <- c("section", "variable", "overall", "class_1", "class_2", "class_3", "p_value", "test")
write.csv(table1, file.path(CFG$out_dir, "Table_CSICU_Baseline_Hemodynamics_Outcomes.csv"), row.names = FALSE)

# ---- Table 2: landmark & 48h incremental value -------------------------------------------------
t2a <- if (!is.null(m3)) m3$rows %>% mutate(section = "3 72h landmark (Class 3 vs Class 1)") else data.frame()
t2b <- if (!is.null(m4b)) m4b$rows else data.frame()
t2c <- if (!is.null(m4b) && nrow(m4b$dca_key)) m4b$dca_key %>% transmute(section = "4B 48h landmark DCA (net benefit per 1,000 patients)",
  comparison = model_comparison, endpoint = endpoint_label, metric = paste0("Net benefit per 1,000 @ ", threshold_pct, "% threshold"),
  reference = nb_ref_per_1000, plus_pred_class3 = nb_enh_per_1000, delta = delta_nb_per_1000,
  delta_ci_lower95 = delta_nb_per_1000_ci_lower95, delta_ci_upper95 = delta_nb_per_1000_ci_upper95, delta_p_value = delta_nb_p_value,
  note = sprintf("prevalence %.1f%%; %d bootstrap resamples", prevalence_pct, CFG$bootstrap)) else data.frame()
table2 <- bind_rows(t2a, t2b, t2c)
if (nrow(table2)) table2 <- table2 %>% relocate(any_of(c("section", "cohort", "comparison", "endpoint", "model", "metric")))
write.csv(table2, file.path(CFG$out_dir, "Table_CSICU_Landmark_and_48h_Incremental_Value.csv"), row.names = FALSE)

# ---- Table 3: trajectory transfer diagnostics + early warning ---------------------------------
s1 <- m1$summary
traj_row <- function(analysis, met, conc = NULL) {
  base <- data.frame(section = "1 Frozen 72h trajectory transfer", analysis = analysis, model = "Frozen MIMIC-IV multlcmm (K = 3)",
    metric = c("Relative entropy", "Minimum class-specific AvePP", "Minimum class share, %",
               paste0(sapply(met$classes, `[[`, "traj_label"), " share, %"), paste0(sapply(met$classes, `[[`, "traj_label"), " AvePP")),
    estimate = c(met$entropy, met$min_avepp, met$min_class_pct, sapply(met$classes, `[[`, "pct"), sapply(met$classes, `[[`, "avepp")),
    ci_lower95 = NA_real_, ci_upper95 = NA_real_, n_masked = met$n_evaluated_masked, n_events_masked = NA_character_,
    note = "", stringsAsFactors = FALSE)
  if (!is.null(conc)) base <- bind_rows(base, data.frame(section = "1 Frozen 72h trajectory transfer", analysis = analysis,
    model = "Agreement vs primary frozen transfer", metric = c("Overall agreement, %", "Cohen's kappa (unweighted)", "Cohen's kappa (quadratic weighted)", "Class 3 Jaccard overlap, %"),
    estimate = c(conc$overall_agreement_pct, conc$cohen_kappa_unweighted, conc$cohen_kappa_quadratic_weighted, conc$class3_or_high_risk_stability$jaccard_overlap_pct),
    ci_lower95 = NA_real_, ci_upper95 = NA_real_, n_masked = conc$n_evaluated_masked, n_events_masked = NA_character_, note = "", stringsAsFactors = FALSE))
  base
}
table3 <- bind_rows(
  traj_row("Primary: frozen MIMIC-IV scaling + frozen coefficients", s1$primary_frozen),
  traj_row("Sensitivity A: CSICU within-cohort Winsor/Z-score + frozen coefficients", s1$sensitivity_within_cohort_z$metrics, s1$sensitivity_within_cohort_z),
  traj_row("Sensitivity B1: excluding 0-72h early CRRT (frozen scaling)", s1$sensitivity_excluding_early_crrt_frozen_scaling$metrics, s1$sensitivity_excluding_early_crrt_frozen_scaling),
  traj_row("Sensitivity B2: excluding 0-72h early CRRT (within-cohort Z-score)", s1$sensitivity_excluding_early_crrt_within_cohort_z$metrics, s1$sensitivity_excluding_early_crrt_within_cohort_z),
  if (!is.null(m4a)) m4a$rows else data.frame()
)
write.csv(table3, file.path(CFG$out_dir, "Table_CSICU_Trajectory_Transfer_and_Early_Warning.csv"), row.names = FALSE)

# ---- Figure source data (aggregates only) -----------------------------------------------------
fig_rows <- list()
# A: class-specific median [IQR] SCr trajectory (requires >= MIN_CELL_CONT patients per class-window)
fa <- long_c %>% filter(!is.na(traj_label)) %>% group_by(series = traj_label, x = (window_idx * 12 + 6)) %>%
  summarise(n = sum(is.finite(scr_mgdl)),
            y = if (n >= MIN_CELL_CONT) median(scr_mgdl, na.rm = TRUE) else NA_real_,
            ylo = if (n >= MIN_CELL_CONT) quantile(scr_mgdl, 0.25, na.rm = TRUE, names = FALSE) else NA_real_,
            yhi = if (n >= MIN_CELL_CONT) quantile(scr_mgdl, 0.75, na.rm = TRUE, names = FALSE) else NA_real_, .groups = "drop") %>%
  mutate(panel = "A") %>% select(panel, series, x, y, ylo, yhi)
fig_rows$A <- fa
# B: class shares under primary & sensitivity analyses (fixed order: Primary -> Excl. early CRRT (frozen, B1) -> Within-cohort Z (A))
B_LEVELS <- c("Primary (frozen)", "Excl. early CRRT (frozen)", "Within-cohort Z")
fb <- bind_rows(lapply(list(
  list(B_LEVELS[1], s1$primary_frozen),
  list(B_LEVELS[2], s1$sensitivity_excluding_early_crrt_frozen_scaling$metrics),
  list(B_LEVELS[3], s1$sensitivity_within_cohort_z$metrics)
), function(e) {
  data.frame(panel = "B", series = sapply(e[[2]]$classes, `[[`, "traj_label"), x = e[[1]], y = sapply(e[[2]]$classes, `[[`, "pct"),
             ylo = NA_real_, yhi = e[[2]]$entropy, stringsAsFactors = FALSE)
}))
fig_rows$B <- fb %>% mutate(x = as.character(x))
# C: per-patient median CVP / RPP by class (median & IQR across patients)
fc <- bind_rows(lapply(c("cvp_med", "rpp_med"), function(v) {
  bind_rows(lapply(1:K, function(g) {
    x <- cohort[[v]][!is.na(cohort$traj_class) & cohort$traj_class == g]; x <- x[is.finite(x)]
    ok <- length(x) >= MIN_CELL_CONT
    data.frame(panel = "C", series = paste0("Class ", g), x = ifelse(v == "cvp_med", "CVP", "RPP"),
               y = if (ok) median(x) else NA_real_, ylo = if (ok) quantile(x, .25, names = FALSE) else NA_real_,
               yhi = if (ok) quantile(x, .75, names = FALSE) else NA_real_, stringsAsFactors = FALSE)
  }))
}))
fig_rows$C <- fc
fig_rows$D <- if (!is.null(m3) && is.list(m3$cif) && nrow(m3$cif$grid)) m3$cif$grid %>% mutate(x = as.character(x)) else data.frame()
fig_rows$E <- if (!is.null(m4a) && nrow(m4a$curves)) m4a$curves %>% transmute(panel = "E", series = paste(feature_window, classifier, sep = " | "),
  x = as.character(grid_x), y = roc_tpr, ylo = NA_real_, yhi = NA_real_) else data.frame()
fig_rows$F <- if (!is.null(m4b) && nrow(m4b$dca_grid)) {
  dg_kdigo <- m4b$dca_grid %>% filter(grepl("KDIGO", model_comparison))
  dg_bench <- m4b$dca_grid %>% filter(grepl("Benchmark", model_comparison))
  dg_all <- if (nrow(dg_bench)) dg_bench else dg_kdigo
  bind_rows(
    if (nrow(dg_all)) dg_all %>% transmute(panel = "F", series = "Treat all", x = as.character(threshold_prob), y = 1000 * nb_treat_all, ylo = NA_real_, yhi = NA_real_) else NULL,
    if (nrow(dg_kdigo)) dg_kdigo %>% transmute(panel = "F", series = "48h KDIGO stage alone", x = as.character(threshold_prob), y = nb_clinical_ref_per_1000, ylo = NA_real_, yhi = NA_real_) else NULL,
    if (nrow(dg_kdigo)) dg_kdigo %>% transmute(panel = "F", series = "KDIGO + P(Class 3, 0-48h)", x = as.character(threshold_prob), y = nb_plus_trajectory_per_1000, ylo = NA_real_, yhi = NA_real_) else NULL,
    if (nrow(dg_bench)) dg_bench %>% transmute(panel = "F", series = "48h 9-variable benchmark", x = as.character(threshold_prob), y = nb_clinical_ref_per_1000, ylo = NA_real_, yhi = NA_real_) else NULL,
    if (nrow(dg_bench)) dg_bench %>% transmute(panel = "F", series = "Benchmark + P(Class 3, 0-48h)", x = as.character(threshold_prob), y = nb_plus_trajectory_per_1000, ylo = NA_real_, yhi = NA_real_) else NULL
  )
} else data.frame()
fig_src <- bind_rows(lapply(fig_rows, function(d) if (nrow(d)) d %>% mutate(x = as.character(x)) else NULL)) %>%
  mutate(across(c(y, ylo, yhi), ~ round(.x, 4)))
write.csv(fig_src, file.path(CFG$out_dir, "Figure_CSICU_Source_Data.csv"), row.names = FALSE)

# ---- Aggregate-only figure annotations ---------------------------------------------------------
fmt_p_plot <- function(p) ifelse(is.na(p), "P = NA", ifelse(p < 0.001, "P < 0.001", sprintf("P = %.3f", p)))
fig_ann <- list(
  cvp_p = if (!is.null(m2)) paste0("Kruskal-Wallis\n", fmt_p_plot(m2$tests$cvp_patient_median_kruskal_p)) else "",
  rpp_p = if (!is.null(m2)) paste0("Kruskal-Wallis\n", fmt_p_plot(m2$tests$rpp_patient_median_kruskal_p)) else "",
  panelD_txt = {
    gp <- if (!is.null(m3) && is.list(m3$cif)) paste0("Gray's test ", fmt_p_plot(m3$cif$gray_p)) else ""
    shr_txt <- ""
    if (!is.null(m3) && nrow(m3$rows)) {
      r_p <- m3$rows %>% filter(grepl("^72h landmark", cohort), endpoint_code == "post72h_new_crrt",
                                model == "Parsimonious (age + non-renal SOFA)", isTRUE(converged) | is.finite(estimate))
      r_use <- if (any(r_p$estimator == "Standard ML" & is.finite(r_p$estimate))) r_p[r_p$estimator == "Standard ML", , drop = FALSE][1L, ] else if (nrow(r_p)) r_p[1L, ] else NULL
      if (!is.null(r_use) && is.finite(r_use$estimate)) {
        shr_txt <- sprintf("\nParsimonious adj. sHR (C3 vs C1):\n%.2f (95%% CI %.2f-%.2f)",
                           r_use$estimate, r_use$ci_lower95, r_use$ci_upper95)
      }
    }
    paste0(gp, shr_txt)
  },
  roc_labels = {
    lbls <- c()
    if (!is.null(m4a) && nrow(m4a$rows)) {
      au <- m4a$rows %>% filter(metric == "AUROC")
      short_w <- c("Early_0_24h" = "0-24h", "Early_0_48h" = "0-48h")
      short_m <- c("Logistic_Regression" = "Logistic", "Probability_Forest_GRF" = "Prob. Forest")
      for (i in seq_len(nrow(au))) {
        key <- paste(au$analysis[i], au$model[i], sep = " | ")
        sw <- if (au$analysis[i] %in% names(short_w)) short_w[[au$analysis[i]]] else au$analysis[i]
        sm <- if (au$model[i] %in% names(short_m)) short_m[[au$model[i]]] else au$model[i]
        lbls[key] <- sprintf("%s %s (AUROC %.3f [%.3f-%.3f])", sw, sm, au$estimate[i], au$ci_lower95[i], au$ci_upper95[i])
      }
    }
    lbls
  }
)

# ---- Render the 6-panel figure strictly from the aggregate source table ------------------------
render_figure <- function(src, ann) {
  th <- theme_classic(base_size = 9) + theme(legend.position = "bottom", legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 9.5), legend.key.size = unit(0.35, "cm"),
    legend.text = element_text(size = 7.8))
  empty <- function(t) ggplot() + annotate("text", x = 0, y = 0, label = "Insufficient data", size = 3) + theme_void() + ggtitle(t)
  pA <- { d <- src %>% filter(panel == "A", is.finite(y)) %>% mutate(x = as.numeric(x))
    if (nrow(d)) ggplot(d, aes(x, y, colour = series, fill = series)) + geom_ribbon(aes(ymin = ylo, ymax = yhi), alpha = 0.15, colour = NA) +
      geom_line(linewidth = 0.8) + geom_point(size = 1.2) + scale_colour_manual(values = CLASS_COLS) + scale_fill_manual(values = CLASS_COLS) +
      scale_x_continuous(breaks = seq(6, 66, 12)) + labs(x = "Hours since CSICU admission (12h window midpoint)", y = "Serum creatinine, mg/dL") +
      ggtitle("A  Frozen-transfer 72h SCr trajectories (median, IQR)") + th else empty("A") }
  pB <- { d <- src %>% filter(panel == "B") %>% mutate(x = factor(x, levels = B_LEVELS))
    if (nrow(d)) { ent <- d %>% group_by(x) %>% summarise(e = first(yhi), .groups = "drop")
      ggplot(d, aes(x, y, fill = series)) + geom_col(position = position_dodge(0.8), width = 0.75) +
        geom_text(data = ent, aes(x = x, y = 102, label = sprintf("Entropy %.2f", e)), inherit.aes = FALSE, size = 2.6) +
        scale_fill_manual(values = CLASS_COLS) + coord_cartesian(ylim = c(0, 108)) + labs(x = NULL, y = "Class share, %") +
        ggtitle("B  Class distribution: primary vs sensitivity") + th +
        theme(axis.text.x = element_text(size = 7.8)) } else empty("B") }
  pC <- { d <- src %>% filter(panel == "C", is.finite(y))
    if (nrow(d)) {
      kw_df <- data.frame(x = c("CVP", "RPP"), lbl = c(ann$cvp_p, ann$rpp_p), stringsAsFactors = FALSE)
      ggplot(d, aes(series, y, colour = series)) + geom_pointrange(aes(ymin = ylo, ymax = yhi), size = 0.35) +
        geom_hline(data = data.frame(x = c("CVP", "RPP"), h = c(12, 60)), aes(yintercept = h), linetype = 2, colour = "grey45") +
        geom_text(data = kw_df, aes(x = Inf, y = Inf, label = lbl), inherit.aes = FALSE,
                  hjust = 1.05, vjust = 1.15, size = 2.6, colour = "grey20") +
        facet_wrap(~x, scales = "free_y") + scale_colour_manual(values = CLASS_COLS) +
        scale_y_continuous(expand = expansion(mult = c(0.08, 0.20))) +
        labs(x = NULL, y = "mmHg (patient-level 0-72h median)") +
        ggtitle("C  Invasive CVP and RPP (= MAP - CVP)") + th + theme(legend.position = "none")
    } else empty("C") }
  pD <- { d <- src %>% filter(panel == "D", is.finite(y)) %>% mutate(x = as.numeric(x))
    if (nrow(d)) ggplot(d, aes(x, 100 * y, colour = series)) + geom_step(linewidth = 0.85) +
      scale_colour_manual(values = CLASS_COLS) +
      scale_x_continuous(limits = c(0, 600), breaks = seq(0, 600, 120)) +
      scale_y_continuous(expand = expansion(mult = c(0.04, 0.22))) +
      annotate("text", x = 12, y = Inf, label = ann$panelD_txt, hjust = 0, vjust = 1.12, size = 2.65, colour = "grey15") +
      labs(x = "Hours after 72h landmark", y = "Cumulative incidence of new CRRT, %") +
      ggtitle("D  Post-72h CRRT (Fine-Gray CIF, 28d follow-up)") + th else empty("D  Post-72h CRRT") }
  pE <- { d <- src %>% filter(panel == "E", is.finite(y)) %>% mutate(x = as.numeric(x))
    if (nrow(d)) {
      ord_e <- c("Early_0_24h | Logistic_Regression", "Early_0_24h | Probability_Forest_GRF",
                 "Early_0_48h | Logistic_Regression", "Early_0_48h | Probability_Forest_GRF")
      d$series <- factor(d$series, levels = intersect(ord_e, unique(d$series)))
      lab_map <- setNames(ifelse(levels(d$series) %in% names(ann$roc_labels), ann$roc_labels[levels(d$series)], levels(d$series)), levels(d$series))
      col_e <- c("Early_0_24h | Logistic_Regression" = "#4575B4", "Early_0_24h | Probability_Forest_GRF" = "#2166AC",
                 "Early_0_48h | Logistic_Regression" = "#E08214", "Early_0_48h | Probability_Forest_GRF" = "#B2182B")
      lty_e <- c("Early_0_24h | Logistic_Regression" = "dashed", "Early_0_24h | Probability_Forest_GRF" = "solid",
                 "Early_0_48h | Logistic_Regression" = "dashed", "Early_0_48h | Probability_Forest_GRF" = "solid")
      ggplot(d, aes(x, y, colour = series, linetype = series)) + geom_abline(linetype = 3, colour = "grey60") +
        geom_line(linewidth = 0.75) +
        scale_colour_manual(values = col_e, labels = lab_map) +
        scale_linetype_manual(values = lty_e, labels = lab_map) +
        coord_equal() + labs(x = "1 - specificity", y = "Sensitivity") +
        ggtitle("E  Frozen 24h / 48h Class 3 early warning (ROC)") + th +
        theme(legend.text = element_text(size = 6.8)) +
        guides(colour = guide_legend(ncol = 1), linetype = guide_legend(ncol = 1))
    } else empty("E  Early warning ROC") }
  pF <- { d <- src %>% filter(panel == "F", is.finite(y)) %>% mutate(x = 100 * as.numeric(x))
    if (nrow(d)) {
      ord_f <- c("48h KDIGO stage alone", "KDIGO + P(Class 3, 0-48h)", "48h 9-variable benchmark",
                 "Benchmark + P(Class 3, 0-48h)", "Treat all")
      d$series <- factor(d$series, levels = intersect(ord_f, unique(d$series)))
      col_f <- c("48h KDIGO stage alone" = "#E69F00", "KDIGO + P(Class 3, 0-48h)" = "#D95F02",
                 "48h 9-variable benchmark" = "#4575B4", "Benchmark + P(Class 3, 0-48h)" = "#B2182B",
                 "Treat all" = "grey55")
      lty_f <- c("48h KDIGO stage alone" = "dashed", "KDIGO + P(Class 3, 0-48h)" = "solid",
                 "48h 9-variable benchmark" = "dashed", "Benchmark + P(Class 3, 0-48h)" = "solid",
                 "Treat all" = "dotted")
      ggplot(d, aes(x, y, colour = series, linetype = series)) +
        geom_hline(yintercept = 0, colour = "grey65") +
        geom_vline(xintercept = c(10, 15), linetype = 3, colour = "grey78") +
        geom_line(linewidth = 0.8) +
        scale_colour_manual(values = col_f) + scale_linetype_manual(values = lty_f) +
        coord_cartesian(ylim = c(-20, NA)) +
        labs(x = "Threshold probability, %", y = "Net benefit per 1,000 patients") +
        ggtitle("F  48h landmark DCA: post-48h new CRRT") + th +
        theme(legend.text = element_text(size = 7.0)) +
        guides(colour = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
    } else empty("F  48h landmark DCA") }
  (pA | pB | pC) / (pD | pE | pF) + plot_annotation(
    title = "CSICU cross-continental independent external validation of the frozen MIMIC-IV CRS-1 trajectory framework",
    theme = theme(plot.title = element_text(face = "bold", size = 11)))
}
fig <- render_figure(fig_src, fig_ann)
pdf_dev <- if (capabilities("cairo")) cairo_pdf else pdf
ggsave(file.path(CFG$out_dir, "Figure_CSICU_External_Validation.pdf"), fig, width = 15.5, height = 10.2, device = pdf_dev)
ggsave(file.path(CFG$out_dir, "Figure_CSICU_External_Validation.png"), fig, width = 15.5, height = 10.2, dpi = 300,
       device = "png", type = if (capabilities("cairo")) "cairo" else NULL)

# ---- Summary JSON ------------------------------------------------------------------------------
summary_obj <- list(
  report_version = "1.0.0", generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = CFG$mode,
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE, mask_small_cells = MASK,
                       continuous_summary_cell_floor = MIN_CELL_CONT),
  analysis_cohort_n_masked = mask_small_cell(N_TOTAL),
  module_status = status_log,
  module1_trajectory_transfer = m1$summary,
  module2_hemodynamics = m2,
  module3_landmark72h = if (is.null(m3)) NULL else list(flow = m3$flow, events_by_class = m3$by_class,
    gray_test_p_post72h_crrt = if (is.list(m3$cif)) rnd(m3$cif$gray_p, 6) else NA, models = m3$rows),
  module4a_early_warning = if (is.null(m4a)) NULL else list(frozen_youden_thresholds = m4a$frozen_thresholds,
    frozen_model_meta = m4a$frozen_model_meta, metrics = m4a$rows),
  module4b_landmark48 = if (is.null(m4b)) NULL else list(landmark48_n_masked = m4b$landmark48_n_masked,
    python_flag_vs_r_rederivation_mismatch_n = m4b$python_flag_vs_r_rederivation_mismatch_n,
    metrics = m4b$rows, dca_thresholds_per_1000 = m4b$dca_key),
  methods_notes = list(
    sofa_early = "CSICU template records baseline non-renal SOFA only; early-window SOFA features fall back to baseline (03b fallback rule).",
    lcos_definition = "LCOS flagged from primary_crs_risk_dx text (LCOS / low cardiac output / Chinese equivalents).",
    landmark_outcome_time = "outcome_time_hr = death or 28-day follow-up end from ICU admission (capped at 672h); used as hospital-end time in the frozen landmark code.",
    firth = "Firth-type penalised likelihood (Jeffreys prior) with profile penalised-likelihood CI and penalised LRT p-value; triggered by EPV<10 (full model), non-convergence or zero events in Class 1/3."
  )
)
forbidden_keys <- c("min", "max", "minimum", "maximum", "patient_id", "cohort_stay_id", "subject_id", "hadm_id", "stay_id")
walk_keys <- function(x) { if (is.list(x)) { bad <- intersect(names(x), forbidden_keys); if (length(bad)) stop("Privacy guard blocked keys: ", paste(bad, collapse = ", ")); for (el in x) walk_keys(el) } }
walk_keys(summary_obj)
writeLines(toJSON(summary_obj, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null", digits = 8),
           file.path(CFG$out_dir, "csicu_validation_summary.json"))
LOG("Completed | modules: %s", paste(sprintf("%s=%s", names(status_log), substr(unlist(status_log), 1, 7)), collapse = ", "))
