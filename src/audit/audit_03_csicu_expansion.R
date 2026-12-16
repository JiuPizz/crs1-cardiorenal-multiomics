#!/usr/bin/env Rscript
# ==============================================================================
# audit_03_csicu_expansion.R
# Helper for Audit 3 (invoked by run_csicu_audit_round1.py):
#   1. Three-group mutually exclusive clinical profile (Core Class 3 vs
#      Added-by-Local-Z vs Concordant Non-Class 3) with pairwise tests.
#   2. Mean-shift vs variance-compression counterfactual decomposition across
#      the 4 modeling markers (CSICU mean + MIMIC SD vs MIMIC mean + CSICU SD).
#   3. 48h alive & CRRT-free subset classifier AUROC/AUPRC + purely frozen
#      (zero local recalibration) MIMIC 48h CRRT absolute risk (O:E, Brier, DCA).
#   4. Observed (non-missing) window coverage audit among patients who died or
#      were discharged <= 72h.
#
# Strict privacy: surrogate IDs only in input; zero patient IDs/timestamps/extrema
# in output; head()/print() disabled.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(grf)
  library(lcmm)
  library(dplyr)
  library(tidyr)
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
  file.path(REPO_ROOT, "src", "r", "01_trajectory_lcmm.R"),
  keep = c("compute_relative_entropy", "preprocess_longitudinal_panel", "format_posterior_assignments",
           "compute_cohen_kappas", "summarise_sanitized_dist", "compute_skewness")
)
source_functions_only(
  file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"),
  keep = c("calc_auroc", "calc_auprc", "calc_uno_fg_ipcw_cindex", "calc_harrell_cindex",
           "extract_early_window_features", "prepare_48h_landmark_features")
)

parse_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  cfg <- list(in_dir = NULL, out_json = NULL, mode = "mock",
              lcmm_summary = file.path(REPO_ROOT, "outputs", "aggregates", "lcmm_summary.json"),
              early_models = NULL, mask = FALSE)
  i <- 1L
  while (i <= length(a)) {
    k <- a[i]; v <- if (i < length(a)) a[i + 1L] else ""
    if (k == "--in-dir") cfg$in_dir <- v
    else if (k == "--out-json") cfg$out_json <- v
    else if (k == "--mode") cfg$mode <- v
    else if (k == "--lcmm-summary") cfg$lcmm_summary <- v
    else if (k == "--early-models") cfg$early_models <- v
    else if (k == "--mask-small-cells") cfg$mask <- (v %in% c("1", "true", "TRUE"))
    else stop(sprintf("Unknown arg: %s", k))
    i <- i + 2L
  }
  stopifnot(!is.null(cfg$in_dir), !is.null(cfg$out_json))
  if (is.null(cfg$early_models)) cfg$early_models <- file.path(REPO_ROOT, "models", "frozen", cfg$mode, "mimic_early_class3_models.rds")
  cfg
}

CFG <- parse_args()
MASK <- isTRUE(CFG$mask)
MIN_CONT <- if (MASK) 10L else 5L

mask_small_cell <- function(n, threshold = 10L) {
  n_i <- as.integer(round(n))
  if (MASK) ifelse(!is.na(n_i) & n_i > 0L & n_i < threshold, paste0("<", threshold), as.character(n_i)) else as.character(n_i)
}
fmt_med_iqr <- function(x, digits = 1) {
  x <- x[is.finite(x)]
  if (length(x) < MIN_CONT) return(sprintf("Suppressed (<%d)", MIN_CONT))
  q <- quantile(x, c(0.25, 0.50, 0.75), names = FALSE)
  f <- paste0("%.", digits, "f")
  sprintf(paste0(f, " [", f, ", ", f, "]"), q[2], q[1], q[3])
}
fmt_n_pct <- function(n, d) {
  if (is.na(d) || d == 0L) return("0 (0.0%)")
  if (MASK && n > 0L && n < 10L) return("<10 (suppressed)")
  sprintf("%d (%.1f%%)", as.integer(n), 100.0 * n / d)
}
wilcox_p <- function(x1, x2) {
  x1 <- x1[is.finite(x1)]; x2 <- x2[is.finite(x2)]
  if (length(x1) < 3L || length(x2) < 3L) return(NA_real_)
  tryCatch(round(wilcox.test(x1, x2)$p.value, 6), error = function(e) NA_real_)
}
fisher_p2 <- function(b1, b2) {
  b1 <- b1[!is.na(b1)]; b2 <- b2[!is.na(b2)]
  if (length(b1) < 2L || length(b2) < 2L) return(NA_real_)
  m <- matrix(c(sum(b1 == 1), sum(b1 == 0), sum(b2 == 1), sum(b2 == 0)), nrow = 2, byrow = TRUE)
  tryCatch(round(fisher.test(m)$p.value, 6), error = function(e) NA_real_)
}
install_r_print_guard()

# Load surrogate-ID inputs
cohort <- read_pq_any(file.path(CFG$in_dir, "cohort.parquet"))
long   <- read_pq_any(file.path(CFG$in_dir, "long.parquet"))
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

frozen <- fromJSON(CFG$lcmm_summary, simplifyVector = FALSE)
K <- 3L
OUTCOMES <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN <- as.numeric(unlist(frozen$frozen_model_coefficients))
names(B_FROZEN) <- names(frozen$frozen_model_coefficients)
FROZEN_STD <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
       severity_sign = as.numeric(p$severity_sign))
})

derive_perm <- function(b) {
  t <- (0:5) / 6
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  new_to_old <- order(sev); old_to_new <- integer(3); old_to_new[new_to_old] <- 1:3
  list(new_to_old = new_to_old, old_to_new = old_to_new)
}
PERM <- derive_perm(B_FROZEN)

closed_form_posterior <- function(dat, b, outcome_cols) {
  pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  se <- b[11:14]; L1 <- b[c(15, 17, 19, 21)]; L2 <- b[c(16, 18, 20, 22)]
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

classify_with_params <- function(long_m, params) {
  prep <- preprocess_longitudinal_panel(long_m, frozen_params = params)
  dat <- prep$data
  has_o <- rowSums(!is.na(dat[, OUTCOMES, drop = FALSE])) > 0L
  dat <- dat[has_o, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  pp <- closed_form_posterior(dat, B_FROZEN, OUTCOMES)
  list(assign = format_posterior_assignments(pp, id_map, PERM, K), params = prep$frozen_params)
}

long_m <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
  scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg)

# 1. Primary frozen vs CSICU within-cohort Z
res_frozen <- classify_with_params(long_m, FROZEN_STD)
res_local  <- classify_with_params(long_m, NULL)
LOCAL_STD  <- res_local$params

# 2. Counterfactual decomposition: Mean-shift only vs Variance-compression only
params_mean_only <- lapply(names(FROZEN_STD), function(nm) {
  p <- FROZEN_STD[[nm]]
  p$post_winsor_mean <- LOCAL_STD[[nm]]$post_winsor_mean
  p
}); names(params_mean_only) <- names(FROZEN_STD)

params_sd_only <- lapply(names(FROZEN_STD), function(nm) {
  p <- FROZEN_STD[[nm]]
  p$post_winsor_sd <- LOCAL_STD[[nm]]$post_winsor_sd
  p
}); names(params_sd_only) <- names(FROZEN_STD)

res_mean_only <- classify_with_params(long_m, params_mean_only)
res_sd_only   <- classify_with_params(long_m, params_sd_only)

# Build patient-level features & 3 mutually exclusive groups
pat_hemo <- long %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  map_med = if (any(is.finite(map_mmhg))) median(map_mmhg, na.rm = TRUE) else NA_real_,
  cvp_gt12_pct = if (any(is.finite(cvp_mmhg))) 100.0 * mean(cvp_mmhg[is.finite(cvp_mmhg)] > 12) else NA_real_,
  rpp_lt60_pct = if (any(is.finite(rpp_mmhg))) 100.0 * mean(rpp_mmhg[is.finite(rpp_mmhg)] < 60) else NA_real_,
  vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
  fb_72h = if (any(is.finite(net_fb_ml_12h))) sum(net_fb_ml_12h, na.rm = TRUE) else NA_real_,
  .groups = "drop"
)

df <- cohort %>%
  left_join(pat_hemo, by = "cohort_stay_id") %>%
  inner_join(res_frozen$assign %>% select(cohort_stay_id, fz_class = traj_class, fz_post_peak = traj_posterior_max, fz_p3 = traj_prob_c3), by = "cohort_stay_id") %>%
  inner_join(res_local$assign %>% select(cohort_stay_id, lz_class = traj_class, lz_post_peak = traj_posterior_max, lz_p3 = traj_prob_c3), by = "cohort_stay_id") %>%
  mutate(
    expansion_group = case_when(
      fz_class == 3L & lz_class == 3L ~ "Core_Class3",
      fz_class != 3L & lz_class == 3L ~ "Added_by_Local_Z",
      fz_class != 3L & lz_class != 3L ~ "Concordant_Non_Class3",
      TRUE ~ "Dropped_by_Local_Z"
    ),
    crrt_28d = as.integer(crrt_any == 1 & (is.na(crrt_onset_hr) | crrt_onset_hr <= 672.0)),
    post_72h_crrt_lm72 = ifelse(landmark_72h_alive_crrt_free == 1, as.integer(post_72h_new_crrt == 1), NA_integer_),
    pure_renal_composite = as.integer(crrt_28d == 1L | persistent_scr_2x == 1)
  )

grps <- c("Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3")
g_sub <- setNames(lapply(grps, function(g) df[df$expansion_group == g, , drop = FALSE]), grps)

cont_item <- function(label, col, digits = 1) {
  list(
    variable = label,
    Core_Class3 = fmt_med_iqr(g_sub$Core_Class3[[col]], digits),
    Added_by_Local_Z = fmt_med_iqr(g_sub$Added_by_Local_Z[[col]], digits),
    Concordant_Non_Class3 = fmt_med_iqr(g_sub$Concordant_Non_Class3[[col]], digits),
    p_core_vs_added = wilcox_p(g_sub$Core_Class3[[col]], g_sub$Added_by_Local_Z[[col]]),
    p_added_vs_non_c3 = wilcox_p(g_sub$Added_by_Local_Z[[col]], g_sub$Concordant_Non_Class3[[col]])
  )
}
bin_item <- function(label, col) {
  fmt_g <- function(d) fmt_n_pct(sum(d[[col]] == 1, na.rm = TRUE), sum(!is.na(d[[col]])))
  list(
    variable = label,
    Core_Class3 = fmt_g(g_sub$Core_Class3),
    Added_by_Local_Z = fmt_g(g_sub$Added_by_Local_Z),
    Concordant_Non_Class3 = fmt_g(g_sub$Concordant_Non_Class3),
    p_core_vs_added = fisher_p2(g_sub$Core_Class3[[col]], g_sub$Added_by_Local_Z[[col]]),
    p_added_vs_non_c3 = fisher_p2(g_sub$Added_by_Local_Z[[col]], g_sub$Concordant_Non_Class3[[col]])
  )
}

# Pooled window CVP>12 and RPP<60 per group
long_g <- long %>% inner_join(df %>% select(cohort_stay_id, expansion_group), by = "cohort_stay_id")
win_exp <- setNames(lapply(grps, function(g) {
  w <- long_g[long_g$expansion_group == g, , drop = FALSE]
  nc <- sum(is.finite(w$cvp_mmhg)); nr <- sum(is.finite(w$rpp_mmhg))
  list(n_cvp_win_masked = mask_small_cell(nc), cvp_gt12 = fmt_n_pct(sum(w$cvp_mmhg > 12, na.rm = TRUE), nc),
       n_rpp_win_masked = mask_small_cell(nr), rpp_lt60 = fmt_n_pct(sum(w$rpp_mmhg < 60, na.rm = TRUE), nr))
}), grps)

group_counts <- setNames(lapply(c(grps, "Dropped_by_Local_Z"), function(g) mask_small_cell(sum(df$expansion_group == g))), c(grps, "Dropped_by_Local_Z"))

profile_table <- list(
  cont_item("Baseline LVEF (%)", "baseline_lvef_pct", 0),
  cont_item("Baseline NT-proBNP (pg/mL)", "baseline_np_pgml", 0),
  cont_item("Patient-level 0-72h median CVP (mmHg)", "cvp_med", 1),
  cont_item("Share of 12h windows with CVP > 12 mmHg (%)", "cvp_gt12_pct", 1),
  cont_item("Patient-level 0-72h median RPP (mmHg)", "rpp_med", 1),
  cont_item("Share of 12h windows with RPP < 60 mmHg (%)", "rpp_lt60_pct", 1),
  cont_item("Peak VIS 0-72h", "vis_peak", 1),
  cont_item("Cumulative net fluid balance 0-72h (mL)", "fb_72h", 0),
  cont_item("Baseline SCr (mg/dL)", "baseline_scr_mgdl", 2),
  cont_item("Baseline SCr (umol/L)", "baseline_scr_umol", 0),
  cont_item("Frozen-scale top posterior probability", "fz_post_peak", 4),
  cont_item("Local-Z top posterior probability", "lz_post_peak", 4),
  bin_item("Post-72h new-onset CRRT (overall)", "post_72h_new_crrt"),
  bin_item("Post-72h new-onset CRRT (within 72h landmark)", "post_72h_crrt_lm72"),
  bin_item("28-day mortality", "death_28d"),
  bin_item("MAKE-28 composite", "make28_composite"),
  bin_item("Pure renal composite (CRRT <=28d or persistent SCr >=2x, excl. death)", "pure_renal_composite")
)

# Mean-shift vs Variance-compression summary
marker_moments <- lapply(names(FROZEN_STD), function(nm) {
  list(
    marker = nm,
    mimic_post_winsor_mean = round(FROZEN_STD[[nm]]$post_winsor_mean, 4),
    csicu_post_winsor_mean = round(LOCAL_STD[[nm]]$post_winsor_mean, 4),
    delta_mean_csicu_minus_mimic = round(LOCAL_STD[[nm]]$post_winsor_mean - FROZEN_STD[[nm]]$post_winsor_mean, 4),
    mimic_post_winsor_sd = round(FROZEN_STD[[nm]]$post_winsor_sd, 4),
    csicu_post_winsor_sd = round(LOCAL_STD[[nm]]$post_winsor_sd, 4),
    sd_ratio_csicu_over_mimic = round(LOCAL_STD[[nm]]$post_winsor_sd / max(1e-8, FROZEN_STD[[nm]]$post_winsor_sd), 4)
  )
})

summarise_cf <- function(assign_df, lbl) {
  n_c1 <- sum(assign_df$traj_class == 1L)
  n_c2 <- sum(assign_df$traj_class == 2L)
  n_c3 <- sum(assign_df$traj_class == 3L)
  n_fz3 <- sum(res_frozen$assign$traj_class == 3L)
  list(
    scenario = lbl,
    class1_n_masked = mask_small_cell(n_c1),
    class2_n_masked = mask_small_cell(n_c2),
    class3_n_masked = mask_small_cell(n_c3),
    class3_pct = round(100.0 * n_c3 / nrow(assign_df), 2),
    net_class3_expansion_vs_frozen = as.integer(n_c3 - n_fz3)
  )
}

# 3. 48h landmark subset (alive & CRRT-free at 48h): AUROC/AUPRC + purely frozen CRRT absolute risk
EARLY <- if (file.exists(CFG$early_models)) readRDS(CFG$early_models) else NULL
part3_48h <- list(status = "SKIPPED_NO_EARLY_MODELS")
if (!is.null(EARLY)) {
  if (CFG$mode == "real" && !identical(EARLY$meta$execution_mode, "real")) {
    stop("Real-mode Audit 3 refuses mock-trained early classifiers.")
  }
  predict_glm_coef <- function(coefs, d) {
    cf <- unlist(coefs); lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(d))
    for (nm in setdiff(names(cf), "(Intercept)")) lp <- lp + as.numeric(cf[[nm]]) * as.numeric(d[[nm]])
    plogis(lp)
  }
  traj_ms <- df %>% transmute(
    cohort_stay_id = as.numeric(cohort_stay_id), traj_class = fz_class,
    age_years = age_yr, gender = ifelse(male == 1, "M", "F"), baseline_ckd_flag = baseline_ckd,
    has_cardiogenic_shock = cardiogenic_shock, baseline_scr_mg_dl = baseline_scr_mgdl,
    baseline_lactate_imputed = baseline_lactate, lactate_missing_flag = lactate_missing,
    non_renal_sofa_w0 = non_renal_sofa,
    hosp_disch_hr_from_icu = ifelse(death_28d == 0 & is.finite(outcome_time_hr) & (outcome_time_hr == 48 | outcome_time_hr == 72),
                                    outcome_time_hr + 0.05, outcome_time_hr),
    in_hosp_death_hr_from_icu = ifelse(death_28d == 1, outcome_time_hr, NA_real_),
    death_in_hosp = death_28d,
    crrt_onset_hr = ifelse(crrt_any == 1 & !is.na(crrt_onset_hr) & crrt_onset_hr <= 672, crrt_onset_hr, NA_real_),
    make28_in_hosp = make28_composite, kdigo_stage_48h
  )
  ts_ms <- long %>% transmute(
    cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
    scr_mg_dl = scr_mgdl, scr_slope_12h, urine_output_ml = urine_ml_12h, urine_rate_ml_kg_h = uo_ml_kg_h,
    net_fluid_balance_ml = net_fb_ml_12h, map_mmhg, vis_score, furosemide_eq_mg = iv_furosemide_eq_mg, non_renal_sofa = NA_real_
  )
  w48 <- EARLY$windows[["48h"]]
  fm48 <- w48$frozen_meds; fm48$top_cls <- 3L
  ep48 <- extract_early_window_features(traj_ms, ts_ms, w48$max_window_idx, fm48)$data
  ep48$p_glm <- predict_glm_coef(w48$glm_coefficients, ep48)
  ep48$p_rf  <- as.numeric(predict(w48$forest, newdata = as.matrix(ep48[, w48$feature_columns, drop = FALSE]))$predictions[, "1"])

  pw <- ep48 %>% select(cohort_stay_id, p_class3_48h = p_rf, p_class3_48h_glm = p_glm)
  dd <- prepare_48h_landmark_features(traj_ms, ts_ms, pw, EARLY$landmark48$frozen_meds)$data
  ep48_lm <- ep48 %>% filter(cohort_stay_id %in% dd$cohort_stay_id)

  calc_pure_block <- function(y, p, lp, lbl) {
    ok <- is.finite(y) & is.finite(p)
    y <- as.integer(y[ok]); p <- pmin(1 - 1e-6, pmax(1e-6, as.numeric(p[ok])))
    obs <- sum(y == 1L); exp_n <- sum(p)
    lp_p <- qlogis(p)
    sl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ lp_p, family = binomial())))[2]), error = function(e) NA_real_)
    citl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ offset(lp_p), family = binomial())))[1]), error = function(e) NA_real_)
    dca <- list()
    for (pt in c(0.05, 0.10, 0.15)) {
      w <- pt / (1.0 - pt)
      dca[[paste0("nb_per1000_at_", as.integer(pt * 100), "pct")]] <- round(1000.0 * (mean(y == 1L & p >= pt) - mean(y == 0L & p >= pt) * w), 2)
    }
    list(
      model = lbl,
      n_masked = mask_small_cell(length(y)),
      observed_crrt_masked = mask_small_cell(obs),
      expected_crrt_pure_frozen = round(exp_n, 2),
      oe_ratio = round(obs / max(1e-9, exp_n), 4),
      calibration_slope = round(sl, 4),
      calibration_intercept_citl = round(citl, 4),
      brier_score = round(mean((y - p)^2), 5),
      uno_ipcw_cindex = round(calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp, tau = 624.0), 4),
      pure_frozen_dca = dca
    )
  }

  cif2p <- function(cif0, lp) pmin(0.999, pmax(1e-4, 1 - exp(-(-log(1 - cif0)) * exp(pmin(pmax(lp, -8), 8)))))
  pure_crrt <- list()
  for (comp in names(EARLY$landmark48$models)) {
    mdl <- EARLY$landmark48$models[[comp]]
    if (!isTRUE(mdl$crrt_finegray_converged)) next
    rv <- unlist(mdl$reference_vars); ev <- unlist(mdl$enhanced_vars)
    lp0 <- as.numeric(as.matrix(dd[, rv, drop = FALSE]) %*% as.numeric(unlist(mdl$crrt_fg_coef_ref)))
    lp1 <- as.numeric(as.matrix(dd[, ev, drop = FALSE]) %*% as.numeric(unlist(mdl$crrt_fg_coef_enh)))
    p0 <- cif2p(mdl$crrt_fg_baseline_cif624_ref, lp0)
    p1 <- cif2p(mdl$crrt_fg_baseline_cif624_enh, lp1)
    pure_crrt[[paste0(comp, "__ref")]] <- calc_pure_block(dd$y_crrt_bin, p0, lp0, paste0(comp, " (ref, pure frozen)"))
    pure_crrt[[paste0(comp, "__enh")]] <- calc_pure_block(dd$y_crrt_bin, p1, lp1, paste0(comp, " (+Class3, pure frozen)"))
  }

  part3_48h <- list(
    landmark48_n_masked = mask_small_cell(nrow(dd)),
    landmark48_class3_n_masked = mask_small_cell(sum(ep48_lm$y_class3 == 1L)),
    early_0_48h_classifier_in_48h_landmark_subset = list(
      logistic_auroc = round(calc_auroc(ep48_lm$y_class3, ep48_lm$p_glm), 4),
      logistic_auprc = round(calc_auprc(ep48_lm$y_class3, ep48_lm$p_glm), 4),
      grf_auroc = round(calc_auroc(ep48_lm$y_class3, ep48_lm$p_rf), 4),
      grf_auprc = round(calc_auprc(ep48_lm$y_class3, ep48_lm$p_rf), 4)
    ),
    pure_frozen_mimic_48h_crrt_absolute_risk = pure_crrt
  )
}

# 4. Observed 6-window coverage among patients who died or were discharged <= 72h
early_exit_ids <- df$cohort_stay_id[is.finite(df$outcome_time_hr) & df$outcome_time_hr <= 72.0]
win_audit_early <- lapply(0:5, function(w) {
  sub <- long %>% filter(cohort_stay_id %in% early_exit_ids, window_idx == w)
  n_p <- length(early_exit_ids)
  any4 <- is.finite(sub$scr_mgdl) | is.finite(sub$urine_ml_12h) | is.finite(sub$net_fb_ml_12h) | is.finite(sub$map_mmhg)
  list(
    window_idx = w,
    window_label = paste0(w * 12, "-", (w + 1) * 12, "h"),
    n_scheduled_rows_masked = mask_small_cell(nrow(sub)),
    n_observed_any_4marker_masked = mask_small_cell(sum(any4)),
    pct_observed_any_4marker = if (n_p > 0L) round(100.0 * sum(any4) / n_p, 1) else 0.0,
    n_observed_scr_masked = mask_small_cell(sum(is.finite(sub$scr_mgdl))),
    n_observed_uo_masked = mask_small_cell(sum(is.finite(sub$urine_ml_12h))),
    n_observed_fb_masked = mask_small_cell(sum(is.finite(sub$net_fb_ml_12h))),
    n_observed_map_masked = mask_small_cell(sum(is.finite(sub$map_mmhg)))
  )
})

payload <- list(
  audit_id = "audit_03_csicu_expansion",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = CFG$mode,
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE, mask_small_cells = MASK, continuous_cell_floor = MIN_CONT),
  analysis_cohort_n_masked = mask_small_cell(nrow(df)),
  part1_three_group_profile = list(
    group_counts_masked = group_counts,
    clinical_and_outcome_profiles = profile_table,
    pooled_12h_window_hemodynamic_exposure = win_exp
  ),
  part2_mean_shift_vs_variance_compression = list(
    marker_moments_csicu_vs_mimic = marker_moments,
    counterfactual_class_counts = list(
      primary_frozen_mimic_mean_and_sd = summarise_cf(res_frozen$assign, "Primary (MIMIC mean + MIMIC SD)"),
      mean_shift_only_csicu_mean_mimic_sd = summarise_cf(res_mean_only$assign, "Mean-shift only (CSICU mean + MIMIC SD)"),
      variance_compression_only_mimic_mean_csicu_sd = summarise_cf(res_sd_only$assign, "Variance-compression only (MIMIC mean + CSICU SD)"),
      full_local_z_csicu_mean_and_sd = summarise_cf(res_local$assign, "Full local Z (CSICU mean + CSICU SD)")
    )
  ),
  part3_48h_landmark_and_pure_frozen_risk = part3_48h,
  part4_early_exit_le_72h_observed_window_coverage = list(
    n_died_or_discharged_le_72h_masked = mask_small_cell(length(early_exit_ids)),
    by_12h_window = win_audit_early
  )
)

writeLines(toJSON(payload, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"), CFG$out_json)
cat(sprintf("[Audit-03-R] Completed mode=%s | N=%s -> %s\n", CFG$mode, mask_small_cell(nrow(df)), CFG$out_json))
