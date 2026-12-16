#!/usr/bin/env Rscript
# ==============================================================================
# Audit 5: eICU 190-Hospital Center Heterogeneity, 1,000-Rep Hospital-Cluster
#          & Patient Bootstrap, and Etiology Subgroup Stratification (AHF vs CS)
#
# Methodologically unified 1:1 with Audit 2 & Audit 3:
#   - Strictly restricted to trajectory-assigned admissions (!is.na(traj_class))
#     with valid hospitalid (eICU: n=9,216 across 190 hospitals in real mode).
#   - 48h endpoint: definite_acute_krt_28d (<=672h, tau=624.0h from 48h landmark,
#     death + alive discharge dual competing event status==2L).
#   - 48h strategies a (kdigo48), b (9-var clin48_vars), c (clin48_vars +
#     logit_p_c3_48h) fitted via cmprsk::crr on MIMIC-IV using exact
#     prepare_48h_landmark_features() and frozen Breslow H0(624h); strategies
#     d1 (Logistic) & d2 (GRF) fitted on identical 17 early features.
#   - Uno IPCW C-index via canonical calc_uno_fg_ipcw_cindex(..., tau = 624.0)
#     and Harrell C-index via calc_harrell_cindex() from 03b.
#
# Usage:
#   .r-env/bin/Rscript src/audit/audit_05_center_heterogeneity_and_subgroups.R --mode mock --n-boot 50 --num-trees 100
#   .r-env/bin/Rscript src/audit/audit_05_center_heterogeneity_and_subgroups.R --mode real --n-boot 1000 --cores 4
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(grf)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
  library(nanoparquet)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

MODE <- get_arg("--mode", "mock")
if (!(MODE %in% c("mock", "real"))) stop("--mode must be mock or real")
OUTDIR <- get_arg("--outdir", "results/audit_round2")
N_BOOT <- as.integer(get_arg("--n-boot", if (MODE == "mock") "100" else "1000"))
NUM_TREES <- as.integer(get_arg("--num-trees", if (MODE == "mock") "200" else "1000"))
N_CORES <- as.integer(get_arg("--cores", if (MODE == "mock") "2" else "4"))
SEED <- 20261216L
set.seed(SEED)
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
MODEL_DIR <- file.path("models", "frozen", MODE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c(
    "calc_auroc", "calc_harrell_cindex", "calc_uno_fg_ipcw_cindex",
    "calc_cnri_idi", "extract_early_window_features", "prepare_48h_landmark_features"
  )
)

SMALL_CELL <- 10L
mask_n <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (n > 0L && n < SMALL_CELL) "<10" else n
}
med_iqr_masked <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < SMALL_CELL) return(list(n_masked = mask_n(n), median = NULL, q25 = NULL, q75 = NULL, note = "suppressed (<10)"))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_n(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}

# --- 1. Call shared Python DuckDB prep helper into 0700 temp dir ---
tmp_dir <- tempfile("audit05_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
rc <- system2(py_bin, c("src/audit/audit_round2_prep.py", "--mode", MODE, "--tmp-dir", tmp_dir))
if (rc != 0L) stop("audit_round2_prep.py failed with exit code ", rc)

m_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_krt.parquet")))
e_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_krt_hosp.parquet")))

# Strictly restrict to trajectory-assigned admissions (!is.na(traj_class))
m_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>%
  left_join(m_krt, by = "cohort_stay_id")
m_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% m_coh$cohort_stay_id)

e_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>%
  left_join(e_krt, by = "cohort_stay_id") %>%
  filter(!is.na(hospitalid))
e_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% e_coh$cohort_stay_id)

EARLY_PATH <- file.path(MODEL_DIR, "mimic_early_class3_models.rds")
if (!file.exists(EARLY_PATH)) stop("Frozen early models not found: ", EARLY_PATH)
EARLY <- readRDS(EARLY_PATH)
if (MODE == "real" && !identical(EARLY$meta$execution_mode, "real")) {
  stop("Real-mode Audit 5 refuses mock-trained early models.")
}
H48_OBJ <- EARLY$windows[["48h"]]

# --- Metric Helpers ---
calc_cal_metrics <- function(y, p) {
  ok <- !is.na(y) & is.finite(p); y <- as.integer(y[ok]); p <- pmin(pmax(as.numeric(p[ok]), 1e-6), 1 - 1e-6)
  obs <- sum(y == 1L); exp_n <- sum(p)
  oe <- if (exp_n > 0) obs / exp_n else NA_real_
  lp <- qlogis(p)
  slope <- tryCatch({
    g <- suppressWarnings(glm(y ~ lp, family = binomial()))
    as.numeric(coef(g)["lp"])
  }, error = function(e) NA_real_)
  brier <- mean((y - p)^2)
  c(oe = oe, slope = slope, brier = brier)
}

calc_dca_nb <- function(y, p, pt) {
  ok <- !is.na(y) & is.finite(p); y <- y[ok]; p <- p[ok]; n <- length(y)
  if (n == 0L) return(NA_real_)
  tp <- sum(p >= pt & y == 1L); fp <- sum(p >= pt & y == 0L)
  1000.0 * ((tp / n) - (fp / n) * (pt / (1 - pt)))
}

boot_pct_ci <- function(vals, est = NULL, digits = 4L) {
  v <- vals[is.finite(vals)]
  if (length(v) < 10L) return(list(estimate = if (is.null(est)) NULL else round(est, digits), ci_low = NULL, ci_high = NULL, n_valid_boot = length(v)))
  qs <- unname(quantile(v, c(0.025, 0.975)))
  p_emp <- (2 * min(sum(v <= 0), sum(v >= 0)) + 1) / (length(v) + 1)
  list(
    estimate = if (is.null(est)) round(median(v), digits) else round(est, digits),
    ci_low = round(qs[1], digits),
    ci_high = round(qs[2], digits),
    empirical_two_sided_p = signif(min(1.0, p_emp), 4),
    n_valid_boot = length(v)
  )
}

extract_fg_bh0 <- function(fg_mod, p_dim, tau = 624.0) {
  pr0 <- predict(fg_mod, cov1 = rep(0.0, p_dim))
  idx_h <- max(1L, which(pr0[, 1] <= tau))
  cif0 <- min(max(pr0[idx_h, 2], 1e-4), 0.999)
  -log(1.0 - cif0)
}

predict_fg_pure_frozen <- function(coef_vec, bh0, X_mat) {
  lp <- as.numeric(X_mat %*% as.numeric(coef_vec))
  p <- pmin(0.999, pmax(1e-4, 1.0 - exp(-bh0 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, prob = p)
}

# --- Score frozen 0-48h Class 3 classifiers (Logistic & GRF) ---
score_early_c3 <- function(coh_df, lng_df, h_obj) {
  ef <- extract_early_window_features(coh_df, lng_df, max_win_idx = 3L, frozen_meds = h_obj$frozen_meds)$data
  fc <- h_obj$feature_columns
  X <- ef[, fc, drop = FALSE]
  for (cn in fc) {
    v <- as.numeric(X[[cn]])
    v[!is.finite(v)] <- median(v, na.rm = TRUE)
    v[!is.finite(v)] <- 0
    X[[cn]] <- v
  }
  cf <- unlist(h_obj$glm_coefficients)
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(X))
  for (nm in setdiff(names(cf), "(Intercept)")) lp <- lp + as.numeric(cf[[nm]]) * X[[nm]]
  p_glm <- plogis(lp)
  p_grf <- as.numeric(predict(h_obj$forest, newdata = as.matrix(X))$predictions[, "1"])
  list(
    pred_wide = data.frame(cohort_stay_id = ef$cohort_stay_id, p_c3_48h_glm = p_glm, p_class3_48h = p_grf),
    X17 = cbind(cohort_stay_id = ef$cohort_stay_id, X),
    feature_cols = fc
  )
}

# --- Prepare unified definite_acute_krt_28d (<=672h, dual competing) ---
attach_definite_krt_outcomes <- function(coh_df, pred_wide) {
  d <- coh_df %>% inner_join(pred_wide, by = "cohort_stay_id")
  d$t_krt <- as.numeric(d$acute_krt_onset_hr)
  d$t_death <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), as.numeric(d$in_hosp_death_hr_from_icu), NA_real_)
  d$t_disch <- ifelse(is.finite(d$hosp_disch_hr_from_icu) & d$hosp_disch_hr_from_icu > 0, as.numeric(d$hosp_disch_hr_from_icu),
                      ifelse(is.finite(d$icu_los_hours), as.numeric(d$icu_los_hours), 672.0))
  d$t_exit <- pmin(ifelse(is.finite(d$t_death), d$t_death, Inf), d$t_disch)

  d$lm48_eligible <- (is.na(d$t_krt) | d$t_krt > 48.0) & (is.na(d$t_death) | d$t_death > 48.0) & (d$t_exit > 48.0)
  d$lm72_eligible <- (is.na(d$t_krt) | d$t_krt > 72.0) & (is.na(d$t_death) | d$t_death > 72.0) & (d$t_exit > 72.0)

  # 48h landmark: definite acute KRT <= 672h; death OR alive discharge before KRT = status 2
  krt48 <- is.finite(d$t_krt) & d$t_krt > 48.0 & d$t_krt <= 672.0
  dth48 <- is.finite(d$t_death) & d$t_death > 48.0 & d$t_death <= 672.0
  dsc48 <- !dth48 & is.finite(d$t_disch) & d$t_disch > 48.0 & d$t_disch <= 672.0
  t1 <- ifelse(krt48, d$t_krt, Inf); t2 <- ifelse(dth48, d$t_death, Inf); t3 <- ifelse(dsc48, d$t_disch, Inf)
  tev <- pmin(t1, t2, t3, 672.0)
  d$lm48_krt_status <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672.0, 1L,
                       ifelse((t2 < t1 & t2 <= 672.0) | (t3 < t1 & t3 <= 672.0), 2L, 0L))
  d$lm48_krt_time <- pmax(0.05, tev - 48.0)
  d$lm48_krt_bin <- as.integer(d$lm48_krt_status == 1L)

  # 72h landmark: definite acute KRT <= 672h; death OR alive discharge before KRT = status 2
  krt72 <- is.finite(d$t_krt) & d$t_krt > 72.0 & d$t_krt <= 672.0
  dth72 <- is.finite(d$t_death) & d$t_death > 72.0 & d$t_death <= 672.0
  dsc72 <- !dth72 & is.finite(d$t_disch) & d$t_disch > 72.0 & d$t_disch <= 672.0
  u1 <- ifelse(krt72, d$t_krt, Inf); u2 <- ifelse(dth72, d$t_death, Inf); u3 <- ifelse(dsc72, d$t_disch, Inf)
  uev <- pmin(u1, u2, u3, 672.0)
  d$lm72_krt_status <- ifelse(u1 <= u2 & u1 <= u3 & u1 <= 672.0, 1L,
                       ifelse((u2 < u1 & u2 <= 672.0) | (u3 < u1 & u3 <= 672.0), 2L, 0L))
  d$lm72_krt_time <- pmax(0.05, uev - 72.0)

  d$male <- as.integer(toupper(as.character(d$gender)) == "M")
  d$age_10 <- (d$age_years - 65) / 10
  d$lact_imp <- ifelse(is.finite(d$baseline_lactate_imputed), d$baseline_lactate_imputed, median(d$baseline_lactate_imputed, na.rm = TRUE))
  d$sofa0 <- ifelse(is.finite(d$non_renal_sofa_w0), d$non_renal_sofa_w0, median(d$non_renal_sofa_w0, na.rm = TRUE))
  d$ckd <- as.integer(d$baseline_ckd_flag == 1)
  d$shock <- as.integer(d$has_cardiogenic_shock == 1)
  d$make28 <- as.integer(d$make28_in_hosp == 1)
  # Replace crrt_onset_hr with definite acute_krt_onset_hr before calling prepare_48h_landmark_features
  d$crrt_onset_hr <- d$t_krt
  d
}

cat("[Audit-05] Building unified 48h/72h tables (definite_acute_krt_28d, 9-var clin48_vars, cmprsk::crr)...\n")
sc_m <- score_early_c3(m_coh, m_lng, H48_OBJ)
sc_e <- score_early_c3(e_coh, e_lng, H48_OBJ)
m_full <- attach_definite_krt_outcomes(m_coh, sc_m$pred_wide)
e_full <- attach_definite_krt_outcomes(e_coh, sc_e$pred_wide)

# Use exact prepare_48h_landmark_features() from 03b (identical to Audit 2 & Audit 3)
m_p48 <- prepare_48h_landmark_features(m_full %>% select(-p_c3_48h_glm, -p_class3_48h), m_lng, sc_m$pred_wide, frozen_meds = NULL)
e_p48 <- prepare_48h_landmark_features(e_full %>% select(-p_c3_48h_glm, -p_class3_48h), e_lng, sc_e$pred_wide, frozen_meds = m_p48$frozen_meds)
m48 <- m_p48$data
e48 <- e_p48$data

clin48_vars <- c("age_10", "male", "ckd", "sofa48", "kdigo48", "log_scr48_last", "delta_scr48", "log1p_uo48", "asinh_fb48")
clin48_vars <- clin48_vars[vapply(clin48_vars, function(v) sd(m48[[v]], na.rm = TRUE) > 1e-7, logical(1))]
kdigo_v <- if (sd(m48$kdigo48, na.rm = TRUE) > 1e-7) c("kdigo48") else clin48_vars[1L]
plus_vars <- c(clin48_vars, "logit_p_c3_48h")

# Fit Strategies a, b, c via cmprsk::crr on MIMIC-IV 48h landmark (dual competing, tau = 624h)
fit_fg_m48 <- function(vars) {
  Xm <- as.matrix(m48[, vars, drop = FALSE])
  fg <- cmprsk::crr(m48$lm48_krt_time, m48$lm48_krt_status, Xm, failcode = 1, cencode = 0, maxiter = 100)
  bh0 <- extract_fg_bh0(fg, ncol(Xm), tau = 624.0)
  list(vars = vars, coef = setNames(as.numeric(fg$coef), vars), bh0_624 = bh0)
}
mod_a <- fit_fg_m48(kdigo_v)
mod_b <- fit_fg_m48(clin48_vars)
mod_c <- fit_fg_m48(plus_vars)

# Same-input direct KRT (d1 Logistic, d2 GRF) on identical 17 early features
fcols_17 <- H48_OBJ$feature_columns
Xm_17 <- sc_m$X17[match(m48$cohort_stay_id, sc_m$X17$cohort_stay_id), fcols_17, drop = FALSE]
Xe_17 <- sc_e$X17[match(e48$cohort_stay_id, sc_e$X17$cohort_stay_id), fcols_17, drop = FALSE]
dm_17 <- cbind(lm48_krt_bin = m48$lm48_krt_bin, Xm_17)
fit_d1 <- suppressWarnings(glm(as.formula(paste("lm48_krt_bin ~", paste(fcols_17, collapse = " + "))), data = dm_17, family = binomial()))
fit_d2 <- grf::probability_forest(X = as.matrix(Xm_17), Y = factor(m48$lm48_krt_bin, levels = c(0L, 1L)),
                                  num.trees = NUM_TREES, seed = SEED, num.threads = N_CORES)

# Save frozen models (zero patient rows) for Audit 6
saveRDS(
  list(
    meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
                num_trees = NUM_TREES, endpoint = "definite_acute_krt_28d_dual_comp", tau_from_48h = 624.0),
    feature_cols_17 = fcols_17,
    frozen_meds_48h = H48_OBJ$frozen_meds,
    frozen_meds_lm48 = m_p48$frozen_meds,
    clin48_vars = clin48_vars,
    mod_a_fg = mod_a,
    mod_b_fg = mod_b,
    mod_c_fg = mod_c,
    fit_d1_coef = coef(fit_d1),
    fit_d2_grf = fit_d2
  ),
  file = file.path(MODEL_DIR, "audit_05_direct_krt_models.rds")
)

# Purely frozen predictions & linear predictors (zero local recalibration)
pr_ma <- predict_fg_pure_frozen(mod_a$coef, mod_a$bh0_624, as.matrix(m48[, mod_a$vars, drop = FALSE]))
pr_mb <- predict_fg_pure_frozen(mod_b$coef, mod_b$bh0_624, as.matrix(m48[, mod_b$vars, drop = FALSE]))
pr_mc <- predict_fg_pure_frozen(mod_c$coef, mod_c$bh0_624, as.matrix(m48[, mod_c$vars, drop = FALSE]))
m48$lp_a <- pr_ma$lp; m48$p_a <- pr_ma$prob
m48$lp_b <- pr_mb$lp; m48$p_b <- pr_mb$prob
m48$lp_c <- pr_mc$lp; m48$p_c <- pr_mc$prob
m48$p_d1 <- pmin(0.999, pmax(1e-4, as.numeric(predict(fit_d1, newdata = Xm_17, type = "response"))))
m48$lp_d1 <- qlogis(m48$p_d1)
m48$p_d2 <- pmin(0.999, pmax(1e-4, as.numeric(predict(fit_d2)$predictions[, "1"])))
m48$lp_d2 <- qlogis(m48$p_d2)

pr_ea <- predict_fg_pure_frozen(mod_a$coef, mod_a$bh0_624, as.matrix(e48[, mod_a$vars, drop = FALSE]))
pr_eb <- predict_fg_pure_frozen(mod_b$coef, mod_b$bh0_624, as.matrix(e48[, mod_b$vars, drop = FALSE]))
pr_ec <- predict_fg_pure_frozen(mod_c$coef, mod_c$bh0_624, as.matrix(e48[, mod_c$vars, drop = FALSE]))
e48$lp_a <- pr_ea$lp; e48$p_a <- pr_ea$prob
e48$lp_b <- pr_eb$lp; e48$p_b <- pr_eb$prob
e48$lp_c <- pr_ec$lp; e48$p_c <- pr_ec$prob
e48$p_d1 <- pmin(0.999, pmax(1e-4, as.numeric(predict(fit_d1, newdata = Xe_17, type = "response"))))
e48$lp_d1 <- qlogis(e48$p_d1)
e48$p_d2 <- pmin(0.999, pmax(1e-4, as.numeric(predict(fit_d2, newdata = as.matrix(Xe_17))$predictions[, "1"])))
e48$lp_d2 <- qlogis(e48$p_d2)

# ==============================================================================
# PART 1: eICU 190-Hospital Center Heterogeneity & Hospital-Cluster Bootstrap
# ==============================================================================
cat(sprintf("[Audit-05] Part 1: eICU hospital heterogeneity (N=%d, H=%d) & %d-rep cluster bootstrap...\n",
            nrow(e_full), length(unique(e_full$hospitalid)), N_BOOT))
hosp_stats <- e_full %>%
  group_by(hospitalid) %>%
  summarise(
    n_pat = n(),
    n_c3 = sum(traj_class == 3L, na.rm = TRUE),
    n_krt48 = sum(lm48_eligible & lm48_krt_bin == 1L, na.rm = TRUE),
    n_krt72 = sum(lm72_eligible & lm72_krt_status == 1L, na.rm = TRUE),
    .groups = "drop"
  )

hosp_summary <- list(
  n_patients_trajectory_assigned_masked = mask_n(nrow(e_full)),
  n_hospitals_total = nrow(hosp_stats),
  enrolled_per_hospital = med_iqr_masked(hosp_stats$n_pat, 1),
  hospitals_with_ge1_class3_masked = mask_n(sum(hosp_stats$n_c3 >= 1L)),
  hospitals_with_ge1_post48h_krt_masked = mask_n(sum(hosp_stats$n_krt48 >= 1L)),
  hospitals_with_ge1_post72h_krt_masked = mask_n(sum(hosp_stats$n_krt72 >= 1L))
)

# Hospital volume tertiles & event-presence calibration O:E
hosp_stats$vol_tertile <- cut(hosp_stats$n_pat,
                              breaks = unique(quantile(hosp_stats$n_pat, probs = c(0, 1/3, 2/3, 1))),
                              include.lowest = TRUE, labels = FALSE)
e48_h <- e48 %>% left_join(hosp_stats %>% select(hospitalid, vol_tertile, n_krt48), by = "hospitalid")
cal_by_strata <- function(sub_df) {
  list(
    n_masked = mask_n(nrow(sub_df)),
    events_masked = mask_n(sum(sub_df$lm48_krt_bin == 1L)),
    strategy_a_kdigo = as.list(round(calc_cal_metrics(sub_df$lm48_krt_bin, sub_df$p_a), 4)),
    strategy_b_9var  = as.list(round(calc_cal_metrics(sub_df$lm48_krt_bin, sub_df$p_b), 4)),
    strategy_c_9var_c3 = as.list(round(calc_cal_metrics(sub_df$lm48_krt_bin, sub_df$p_c), 4)),
    strategy_d2_direct_grf = as.list(round(calc_cal_metrics(sub_df$lm48_krt_bin, sub_df$p_d2), 4))
  )
}
vol_cal <- setNames(lapply(sort(unique(e48_h$vol_tertile)), function(t) {
  cal_by_strata(e48_h[e48_h$vol_tertile == t, , drop = FALSE])
}), paste0("volume_tertile_", sort(unique(e48_h$vol_tertile))))
event_hosp_cal <- list(
  hospitals_with_ge1_krt48 = cal_by_strata(e48_h[e48_h$n_krt48 >= 1L, , drop = FALSE]),
  hospitals_with_0_krt48 = cal_by_strata(e48_h[e48_h$n_krt48 == 0L, , drop = FALSE])
)

# Point estimates on full eICU
e72 <- e_full[e_full$lm72_eligible, , drop = FALSE]
fit_fg_e72 <- function(d) {
  if (nrow(d) < 30L || sum(d$lm72_krt_status == 1L) < 5L) return(NA_real_)
  X <- cbind(c2 = as.integer(d$traj_class == 2L), c3 = as.integer(d$traj_class == 3L),
             age_10 = d$age_10, male = d$male, ckd = d$ckd, shock = d$shock, lact_imp = d$lact_imp, sofa0 = d$sofa0)
  f <- tryCatch(cmprsk::crr(d$lm72_krt_time, d$lm72_krt_status, X, failcode = 1, cencode = 0), error = function(e) NULL)
  if (is.null(f) || !("c3" %in% names(f$coef)) || !is.finite(f$coef["c3"])) NA_real_ else exp(as.numeric(f$coef["c3"]))
}

pt_e_shr <- fit_fg_e72(e72)
pt_e_auroc_glm <- calc_auroc(as.integer(e_full$traj_class == 3L), e_full$p_c3_48h_glm)
pt_e_auroc_grf <- calc_auroc(as.integer(e_full$traj_class == 3L), e_full$p_class3_48h)

eval_48_strats <- function(d48) {
  c(
    a_c = calc_uno_fg_ipcw_cindex(d48$lm48_krt_time, d48$lm48_krt_status, d48$lp_a, tau = 624.0),
    a_oe = calc_cal_metrics(d48$lm48_krt_bin, d48$p_a)[["oe"]],
    a_sl = calc_cal_metrics(d48$lm48_krt_bin, d48$p_a)[["slope"]],
    b_c = calc_uno_fg_ipcw_cindex(d48$lm48_krt_time, d48$lm48_krt_status, d48$lp_b, tau = 624.0),
    b_oe = calc_cal_metrics(d48$lm48_krt_bin, d48$p_b)[["oe"]],
    b_sl = calc_cal_metrics(d48$lm48_krt_bin, d48$p_b)[["slope"]],
    c_c = calc_uno_fg_ipcw_cindex(d48$lm48_krt_time, d48$lm48_krt_status, d48$lp_c, tau = 624.0),
    c_oe = calc_cal_metrics(d48$lm48_krt_bin, d48$p_c)[["oe"]],
    c_sl = calc_cal_metrics(d48$lm48_krt_bin, d48$p_c)[["slope"]],
    d2_c = calc_uno_fg_ipcw_cindex(d48$lm48_krt_time, d48$lm48_krt_status, d48$lp_d2, tau = 624.0),
    d2_oe = calc_cal_metrics(d48$lm48_krt_bin, d48$p_d2)[["oe"]],
    d2_sl = calc_cal_metrics(d48$lm48_krt_bin, d48$p_d2)[["slope"]]
  )
}
pt_e48 <- eval_48_strats(e48)

# Hospital-cluster bootstrap (parallel across N_CORES)
u_hosps <- sort(unique(e_full$hospitalid))
h_idx_full <- split(seq_len(nrow(e_full)), e_full$hospitalid)
h_idx_48   <- split(seq_len(nrow(e48)), e48$hospitalid)
h_idx_72   <- split(seq_len(nrow(e72)), e72$hospitalid)

set.seed(SEED + 100L)
boot_hosp_draws <- lapply(seq_len(N_BOOT), function(b) sample(as.character(u_hosps), length(u_hosps), replace = TRUE))

cl_res_list <- parallel::mclapply(seq_len(N_BOOT), function(b) {
  hs <- boot_hosp_draws[[b]]
  i_f <- unlist(h_idx_full[hs], use.names = FALSE)
  i_4 <- unlist(h_idx_48[hs], use.names = FALSE)
  i_7 <- unlist(h_idx_72[hs], use.names = FALSE)
  df_f <- e_full[i_f, , drop = FALSE]
  df_4 <- e48[i_4, , drop = FALSE]
  df_7 <- e72[i_7, , drop = FALSE]
  c(
    shr = fit_fg_e72(df_7),
    auroc_glm = calc_auroc(as.integer(df_f$traj_class == 3L), df_f$p_c3_48h_glm),
    auroc_grf = calc_auroc(as.integer(df_f$traj_class == 3L), df_f$p_class3_48h),
    eval_48_strats(df_4)
  )
}, mc.cores = N_CORES)
cl_mat <- do.call(rbind, cl_res_list)

cluster_boot_summary <- list(
  n_boot = N_BOOT,
  n_hospitals_resampled = length(u_hosps),
  lm72_acute_krt_28d_adj_sHR = boot_pct_ci(cl_mat[, "shr"], pt_e_shr, 3),
  early_48h_auroc_logistic = boot_pct_ci(cl_mat[, "auroc_glm"], pt_e_auroc_glm, 4),
  early_48h_auroc_grf = boot_pct_ci(cl_mat[, "auroc_grf"], pt_e_auroc_grf, 4),
  lm48_pure_frozen = list(
    strategy_a_kdigo = list(
      uno_c = boot_pct_ci(cl_mat[, "a_c"], pt_e48[["a_c"]], 4),
      oe_ratio = boot_pct_ci(cl_mat[, "a_oe"], pt_e48[["a_oe"]], 4),
      cal_slope = boot_pct_ci(cl_mat[, "a_sl"], pt_e48[["a_sl"]], 4)
    ),
    strategy_b_9var = list(
      uno_c = boot_pct_ci(cl_mat[, "b_c"], pt_e48[["b_c"]], 4),
      oe_ratio = boot_pct_ci(cl_mat[, "b_oe"], pt_e48[["b_oe"]], 4),
      cal_slope = boot_pct_ci(cl_mat[, "b_sl"], pt_e48[["b_sl"]], 4)
    ),
    strategy_c_9var_plus_class3 = list(
      uno_c = boot_pct_ci(cl_mat[, "c_c"], pt_e48[["c_c"]], 4),
      oe_ratio = boot_pct_ci(cl_mat[, "c_oe"], pt_e48[["c_oe"]], 4),
      cal_slope = boot_pct_ci(cl_mat[, "c_sl"], pt_e48[["c_sl"]], 4)
    ),
    strategy_d2_direct_krt_grf = list(
      uno_c = boot_pct_ci(cl_mat[, "d2_c"], pt_e48[["d2_c"]], 4),
      oe_ratio = boot_pct_ci(cl_mat[, "d2_oe"], pt_e48[["d2_oe"]], 4),
      cal_slope = boot_pct_ci(cl_mat[, "d2_sl"], pt_e48[["d2_sl"]], 4)
    )
  )
)

# ==============================================================================
# PART 2: 1,000-Rep Incremental Evaluation (Delta C, cNRI, DCA diff) in MIMIC & eICU
# ==============================================================================
cat(sprintf("[Audit-05] Part 2: %d-rep incremental bootstrap (Delta C, cNRI, DCA) in MIMIC & eICU...\n", N_BOOT))
run_inc_boot <- function(d48, ref_lp, enh_lp, ref_p, enh_p, n_boot = N_BOOT, seed_off = 0L) {
  y <- d48$lm48_krt_bin; tm <- d48$lm48_krt_time; st <- d48$lm48_krt_status
  lr <- d48[[ref_lp]]; le <- d48[[enh_lp]]
  pr <- d48[[ref_p]]; pe <- d48[[enh_p]]; n <- nrow(d48)
  eval_one <- function(idx) {
    cn <- calc_cnri_idi(y[idx], pr[idx], pe[idx])$cnri
    c(
      delta_c = calc_uno_fg_ipcw_cindex(tm[idx], st[idx], le[idx], tau = 624.0) -
                calc_uno_fg_ipcw_cindex(tm[idx], st[idx], lr[idx], tau = 624.0),
      cnri = cn,
      dca_5pct = calc_dca_nb(y[idx], pe[idx], 0.05) - calc_dca_nb(y[idx], pr[idx], 0.05),
      dca_10pct = calc_dca_nb(y[idx], pe[idx], 0.10) - calc_dca_nb(y[idx], pr[idx], 0.10),
      dca_15pct = calc_dca_nb(y[idx], pe[idx], 0.15) - calc_dca_nb(y[idx], pr[idx], 0.15)
    )
  }
  pt <- eval_one(seq_len(n))
  set.seed(SEED + 200L + seed_off)
  idx_list <- lapply(seq_len(n_boot), function(b) sample.int(n, n, replace = TRUE))
  mat <- do.call(rbind, parallel::mclapply(idx_list, eval_one, mc.cores = N_CORES))
  list(
    n_boot = n_boot,
    delta_uno_c = boot_pct_ci(mat[, "delta_c"], pt[["delta_c"]], 4),
    cnri = boot_pct_ci(mat[, "cnri"], pt[["cnri"]], 4),
    delta_dca_per1000_5pct = boot_pct_ci(mat[, "dca_5pct"], pt[["dca_5pct"]], 2),
    delta_dca_per1000_10pct = boot_pct_ci(mat[, "dca_10pct"], pt[["dca_10pct"]], 2),
    delta_dca_per1000_15pct = boot_pct_ci(mat[, "dca_15pct"], pt[["dca_15pct"]], 2)
  )
}

inc_boot_1000 <- list(
  mimic_48h_landmark = list(
    strategy_c_vs_a_kdigo = run_inc_boot(m48, "lp_a", "lp_c", "p_a", "p_c", N_BOOT, 1L),
    strategy_c_vs_b_9var  = run_inc_boot(m48, "lp_b", "lp_c", "p_b", "p_c", N_BOOT, 2L),
    strategy_d2_vs_c      = run_inc_boot(m48, "lp_c", "lp_d2", "p_c", "p_d2", N_BOOT, 3L)
  ),
  eicu_48h_landmark = list(
    strategy_c_vs_a_kdigo = run_inc_boot(e48, "lp_a", "lp_c", "p_a", "p_c", N_BOOT, 4L),
    strategy_c_vs_b_9var  = run_inc_boot(e48, "lp_b", "lp_c", "p_b", "p_c", N_BOOT, 5L),
    strategy_d2_vs_c      = run_inc_boot(e48, "lp_c", "lp_d2", "p_c", "p_d2", N_BOOT, 6L)
  )
)

# ==============================================================================
# PART 3: Etiology Subgroups (AHF without CS vs Cardiogenic Shock)
# ==============================================================================
cat("[Audit-05] Part 3: Etiology subgroup stratification (AHF vs Cardiogenic Shock)...\n")
eval_etiology_subgroup <- function(df_full, df_48, shock_val) {
  sf <- df_full[df_full$shock == shock_val, , drop = FALSE]
  s72 <- sf[sf$lm72_eligible, , drop = FALSE]
  s48 <- df_48[df_48$shock == shock_val, , drop = FALSE]

  fg_res <- if (nrow(s72) >= 30L && sum(s72$lm72_krt_status == 1L) >= 5L) {
    X <- cbind(c2 = as.integer(s72$traj_class == 2L), c3 = as.integer(s72$traj_class == 3L),
               age_10 = s72$age_10, male = s72$male, ckd = s72$ckd, lact_imp = s72$lact_imp, sofa0 = s72$sofa0)
    f <- tryCatch(cmprsk::crr(s72$lm72_krt_time, s72$lm72_krt_status, X, failcode = 1, cencode = 0), error = function(e) NULL)
    if (!is.null(f) && ("c3" %in% names(f$coef)) && is.finite(f$coef["c3"])) {
      idx_c3 <- match("c3", names(f$coef))
      b <- as.numeric(f$coef[idx_c3]); se <- sqrt(as.numeric(f$var[idx_c3, idx_c3]))
      list(adj_sHR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
           ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
    } else list(note = "crr_failed")
  } else list(note = "insufficient_events")

  m28_res <- tryCatch({
    g <- glm(make28 ~ factor(traj_class) + age_10 + male + ckd + lact_imp + sofa0,
             data = s72, family = poisson(link = "log"))
    vc <- sandwich::vcovHC(g, type = "HC0")
    b <- coef(g)["factor(traj_class)3"]; se <- sqrt(vc["factor(traj_class)3", "factor(traj_class)3"])
    list(adj_RR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = "make28_failed"))

  list(
    n_total_masked = mask_n(nrow(sf)),
    class_n_masked = setNames(lapply(1:3, function(k) mask_n(sum(sf$traj_class == k, na.rm = TRUE))), paste0("Class_", 1:3)),
    class_pct = setNames(as.list(round(100 * vapply(1:3, function(k) mean(sf$traj_class == k, na.rm = TRUE), numeric(1)), 2)), paste0("Class_", 1:3)),
    lm72_n_masked = mask_n(nrow(s72)),
    lm72_acute_krt_28d_events_masked = mask_n(sum(s72$lm72_krt_status == 1L)),
    lm72_krt_crude_pct = list(
      Class_1 = round(100 * mean(s72$lm72_krt_status[s72$traj_class == 1L] == 1L), 2),
      Class_2 = round(100 * mean(s72$lm72_krt_status[s72$traj_class == 2L] == 1L), 2),
      Class_3 = round(100 * mean(s72$lm72_krt_status[s72$traj_class == 3L] == 1L), 2)
    ),
    lm72_acute_krt_28d_c3_vs_c1 = fg_res,
    lm72_make28_c3_vs_c1 = m28_res,
    lm48_n_masked = mask_n(nrow(s48)),
    lm48_pure_frozen_uno_c = list(
      strategy_a_kdigo = round(calc_uno_fg_ipcw_cindex(s48$lm48_krt_time, s48$lm48_krt_status, s48$lp_a, tau = 624.0), 4),
      strategy_b_9var  = round(calc_uno_fg_ipcw_cindex(s48$lm48_krt_time, s48$lm48_krt_status, s48$lp_b, tau = 624.0), 4),
      strategy_c_9var_plus_class3 = round(calc_uno_fg_ipcw_cindex(s48$lm48_krt_time, s48$lm48_krt_status, s48$lp_c, tau = 624.0), 4),
      strategy_d2_direct_krt_grf = round(calc_uno_fg_ipcw_cindex(s48$lm48_krt_time, s48$lm48_krt_status, s48$lp_d2, tau = 624.0), 4)
    )
  )
}

etiology_res <- list(
  mimic = list(
    ahf_without_cs = eval_etiology_subgroup(m_full, m48, 0L),
    cardiogenic_shock = eval_etiology_subgroup(m_full, m48, 1L)
  ),
  eicu = list(
    ahf_without_cs = eval_etiology_subgroup(e_full, e48, 0L),
    cardiogenic_shock = eval_etiology_subgroup(e_full, e48, 1L)
  )
)

# --- Assemble & Write Output JSON ---
out_payload <- list(
  audit_id = "audit_05_centers_and_subgroups",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  methodology_note = list(
    cohort_filter = "Strictly restricted to trajectory-assigned admissions (!is.na(traj_class)) with valid hospitalid (aligned with main manuscript n=9,216 / 190 eICU hospitals).",
    endpoint_48h_and_72h = "definite_acute_krt_28d: strictly truncated at <=672h from ICU admission (tau=624.0h from 48h landmark); death or alive discharge prior to KRT coded as competing event (status=2L).",
    benchmark_9var_features = paste(clin48_vars, collapse = ", "),
    benchmark_feature_builder = "prepare_48h_landmark_features() from src/r/03b_incremental_value_and_bridge.R (strict 0-48h windows, window_idx <= 3)",
    strategies_a_b_c_model = "cmprsk::crr(failcode=1, cencode=0) fitted on MIMIC-IV 48h landmark with frozen Breslow baseline H0(624h); zero local recalibration in eICU.",
    strategies_d1_d2_model = "Same-input 17 early features (H48_OBJ$feature_columns) predicting 28d post-48h definite acute KRT via glm(binomial) and grf::probability_forest.",
    uno_cindex_function = "calc_uno_fg_ipcw_cindex(time, status, lp, tau=624.0) from src/r/03b_incremental_value_and_bridge.R (identical to Audit 2 & Audit 3)."
  ),
  privacy_guard = list(small_cell_threshold = SMALL_CELL, individual_rows_exported = FALSE, extrema_excluded = TRUE),
  part1_eicu_center_heterogeneity = list(
    hospital_summary = hosp_summary,
    hospital_cluster_bootstrap = cluster_boot_summary,
    calibration_by_hospital_volume_tertile = vol_cal,
    calibration_by_event_presence = event_hosp_cal
  ),
  part2_incremental_bootstrap_1000 = inc_boot_1000,
  part3_etiology_subgroups_ahf_vs_cs = etiology_res,
  frozen_direct_krt_models_saved = file.path(MODEL_DIR, "audit_05_direct_krt_models.rds")
)

out_path <- file.path(OUTDIR, "audit_05_centers_and_subgroups.json")
write_json(out_payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[Audit-05] Completed mode=%s -> %s\n", MODE, out_path))
