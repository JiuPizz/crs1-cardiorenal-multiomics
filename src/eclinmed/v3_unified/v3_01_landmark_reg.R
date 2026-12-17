#!/usr/bin/env Rscript
# ==============================================================================
# v3_01_landmark_reg.R
# Helper for Script 1 (v3_01_unified_krt_and_landmark.py):
#   - Locks ONE 7-covariate US primary adjustment matrix:
#       age_per_10yr, gender_male, baseline_ckd_flag, has_cardiogenic_shock,
#       baseline_lactate_imputed, lactate_missing_flag, non_renal_sofa_w0
#   - Computes Fine-Gray sHR (dual-competing primary + death-only-competing) AND
#     1,000-rep bootstrap CIs (MIMIC: patient percentile; eICU: hospital-cluster)
#     using the IDENTICAL 7-covariate matrix.
#   - Computes 6-covariate (no shock) sensitivity matrix separately.
#   - Computes boundary sensitivities:
#       (a) Index-ICU-only first KRT (alive ICU discharge also competing)
#       (b) Still-in-index-ICU at 72h subset
#       (c) Strict CRRT (<=672h)
#       (d) eICU high treatment-table coverage hospitals (>=50% and >=80%)
#   - Computes unified 72h landmark MAKE-28 & Pure-Renal modified Poisson RRs
#     under the SAME locked 7-covariate matrix (+ eICU hospital-cluster SE & boot).
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(parallel)
  library(dplyr)
  library(jsonlite)
  library(nanoparquet)
})

log_ts <- function(msg) {
  cat(sprintf("[%s] [v3_01-R] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
  flush.console()
}

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

MIMIC_PQ <- get_arg("--mimic-pq")
EICU_PQ  <- get_arg("--eicu-pq")
OUT_JSON <- get_arg("--out-json")
N_BOOT   <- as.integer(get_arg("--n-boot", "40"))
CORES    <- max(1L, as.integer(get_arg("--cores", "2")))
SEED     <- 20261216L
set.seed(SEED)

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

COV7_NAMES <- c(
  "age_per_10yr", "gender_male", "baseline_ckd_flag",
  "has_cardiogenic_shock", "baseline_lactate_imputed",
  "lactate_missing_flag", "non_renal_sofa_w0"
)
COV6_NOSHOCK <- setdiff(COV7_NAMES, "has_cardiogenic_shock")

prep_covs <- function(df) {
  d <- df
  d$age_per_10yr <- (as.numeric(d$age_years) - 65.0) / 10.0
  d$age_per_10yr[!is.finite(d$age_per_10yr)] <- 0.0
  d$gender_male <- as.numeric(toupper(as.character(d$gender)) == "M")
  d$gender_male[is.na(d$gender_male)] <- 0.0
  d$baseline_ckd_flag <- as.numeric(d$baseline_ckd_flag == 1)
  d$baseline_ckd_flag[is.na(d$baseline_ckd_flag)] <- 0.0
  d$has_cardiogenic_shock <- as.numeric(d$has_cardiogenic_shock == 1)
  d$has_cardiogenic_shock[is.na(d$has_cardiogenic_shock)] <- 0.0
  lac <- as.numeric(d$baseline_lactate_imputed)
  med_lac <- median(lac[is.finite(lac)], na.rm = TRUE)
  if (!is.finite(med_lac)) med_lac <- 2.0
  d$baseline_lactate_imputed <- ifelse(is.finite(lac), lac, med_lac)
  d$lactate_missing_flag <- as.numeric(d$lactate_missing_flag == 1)
  d$lactate_missing_flag[is.na(d$lactate_missing_flag)] <- 0.0
  sf <- as.numeric(d$non_renal_sofa_w0)
  med_sf <- median(sf[is.finite(sf)], na.rm = TRUE)
  if (!is.finite(med_sf)) med_sf <- 4.0
  d$non_renal_sofa_w0 <- ifelse(is.finite(sf), sf, med_sf)
  d
}

build_design <- function(d, cov_names) {
  # Explicitly record any dropped zero-variance column
  keep <- vapply(cov_names, function(cn) {
    v <- d[[cn]]
    is.numeric(v) && sum(is.finite(v)) > 2L && sd(v, na.rm = TRUE) > 1e-8
  }, logical(1))
  used <- cov_names[keep]
  dropped <- cov_names[!keep]
  X_traj <- cbind(c2 = as.numeric(d$traj_class == 2L), c3 = as.numeric(d$traj_class == 3L))
  X_cov <- as.matrix(d[, used, drop = FALSE])
  list(X = cbind(X_traj, X_cov), used_covs = used, dropped_zero_var_covs = dropped)
}

fit_fg_point <- function(d, tm_col, st_col, cov_names) {
  n_tot <- nrow(d)
  n_ev  <- sum(d[[st_col]] == 1L, na.rm = TRUE)
  n_cmp <- sum(d[[st_col]] == 2L, na.rm = TRUE)

  by_cls <- setNames(lapply(1:3, function(k) {
    dk <- d[d$traj_class == k, , drop = FALSE]
    nk <- nrow(dk); ek <- sum(dk[[st_col]] == 1L, na.rm = TRUE)
    list(n_masked = mask_n(nk), events_masked = mask_n(ek), crude_pct = pct_safe(ek, nk))
  }), paste0("Class_", 1:3))

  des <- build_design(d, cov_names)
  base_out <- list(
    n_at_risk_masked = mask_n(n_tot),
    n_events_masked = mask_n(n_ev),
    n_competing_masked = mask_n(n_cmp),
    covariates_used = as.list(des$used_covs),
    covariates_dropped_zero_var = as.list(des$dropped_zero_var_covs),
    crude_by_class = by_cls
  )
  if (n_tot < 20L || n_ev < 3L || sum(d$traj_class == 3L) < 3L || sum(d$traj_class == 1L) < 3L) {
    return(c(base_out, list(converged = FALSE, c3_vs_c1_sHR = NULL, ci_low = NULL, ci_high = NULL, p_value = NULL)))
  }
  fit <- tryCatch(
    cmprsk::crr(d[[tm_col]], d[[st_col]], des$X, failcode = 1, cencode = 0, maxiter = 100),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$converged) || !("c3" %in% names(fit$coef))) {
    return(c(base_out, list(converged = FALSE, c3_vs_c1_sHR = NULL, ci_low = NULL, ci_high = NULL, p_value = NULL)))
  }
  i3 <- match("c3", names(fit$coef))
  b3 <- as.numeric(fit$coef[i3]); se3 <- sqrt(max(1e-12, as.numeric(fit$var[i3, i3])))
  i2 <- match("c2", names(fit$coef))
  b2 <- as.numeric(fit$coef[i2]); se2 <- sqrt(max(1e-12, as.numeric(fit$var[i2, i2])))
  c(base_out, list(
    converged = TRUE,
    c3_vs_c1_sHR = round(exp(b3), 3),
    ci_low = round(exp(b3 - 1.96 * se3), 3),
    ci_high = round(exp(b3 + 1.96 * se3), 3),
    p_value = signif(2 * pnorm(-abs(b3 / se3)), 4),
    c2_vs_c1_sHR = round(exp(b2), 3),
    c2_ci_low = round(exp(b2 - 1.96 * se2), 3),
    c2_ci_high = round(exp(b2 + 1.96 * se2), 3),
    c2_p_value = signif(2 * pnorm(-abs(b2 / se2)), 4)
  ))
}

boot_fg_ci <- function(d, tm_col, st_col, cov_names, cluster_col = NULL, B = 40L, cores = 2L, seed_base = 101L) {
  des <- build_design(d, cov_names)
  used <- des$used_covs
  full_fit <- fit_fg_point(d, tm_col, st_col, cov_names)
  if (!isTRUE(full_fit$converged)) {
    return(list(n_boot_requested = B, n_boot_converged = 0L, point_sHR = NULL, boot_ci_low = NULL, boot_ci_high = NULL))
  }
  tm_all <- d[[tm_col]]; st_all <- d[[st_col]]
  X_all <- des$X

  if (!is.null(cluster_col)) {
    cl_vals <- d[[cluster_col]]
    uniq_cl <- sort(unique(cl_vals[!is.na(cl_vals)]))
    idx_by_cl <- split(seq_len(nrow(d)), cl_vals)
    n_cl <- length(uniq_cl)
  } else {
    n_rows <- nrow(d)
  }

  run_one <- function(b) {
    set.seed(seed_base + b)
    if (!is.null(cluster_col)) {
      drawn <- sample(uniq_cl, n_cl, replace = TRUE)
      idx <- unlist(idx_by_cl[as.character(drawn)], use.names = FALSE)
    } else {
      idx <- sample.int(n_rows, n_rows, replace = TRUE)
    }
    st_b <- st_all[idx]
    if (sum(st_b == 1L) < 3L) return(NA_real_)
    Xb <- X_all[idx, , drop = FALSE]
    # Keep only positive-variance columns inside this bootstrap draw
    keep_b <- apply(Xb, 2, function(col) sd(col) > 1e-8)
    if (!keep_b["c3"]) return(NA_real_)
    Xb <- Xb[, keep_b, drop = FALSE]
    f <- tryCatch(cmprsk::crr(tm_all[idx], st_b, Xb, failcode = 1, cencode = 0, maxiter = 80), error = function(e) NULL)
    if (is.null(f) || !isTRUE(f$converged) || !("c3" %in% names(f$coef))) return(NA_real_)
    val <- as.numeric(f$coef["c3"])
    if (!is.finite(val) || abs(val) > 8.0) return(NA_real_)
    val
  }

  vals <- unlist(mclapply(seq_len(B), run_one, mc.cores = cores))
  ok <- vals[is.finite(vals)]
  if (length(ok) < 10L) {
    return(list(n_boot_requested = B, n_boot_converged = length(ok), point_sHR = full_fit$c3_vs_c1_sHR,
                boot_ci_low = NULL, boot_ci_high = NULL))
  }
  qs <- unname(quantile(exp(ok), c(0.025, 0.975)))
  p_emp <- 2.0 * min(mean(ok <= 0.0), mean(ok >= 0.0))
  list(
    n_boot_requested = B,
    n_boot_converged = length(ok),
    resampling_unit = if (is.null(cluster_col)) "patient_percentile" else paste0("cluster_", cluster_col),
    covariates_used = as.list(used),
    point_sHR = full_fit$c3_vs_c1_sHR,
    boot_ci_low = round(qs[1], 3),
    boot_ci_high = round(qs[2], 3),
    boot_empirical_p = signif(max(p_emp, 1.0 / (length(ok) + 1.0)), 4)
  )
}

fit_poisson_rr <- function(d, y_col, cov_names, cluster_col = NULL, B = 40L, cores = 2L, seed_base = 500L) {
  des <- build_design(d, cov_names)
  used <- des$used_covs
  dat <- as.data.frame(des$X)
  dat$y <- as.integer(d[[y_col]] == 1)
  if (!is.null(cluster_col)) dat$cl <- d[[cluster_col]]
  if (sum(dat$y) < 5L) return(list(n_at_risk_masked = mask_n(nrow(dat)), events_masked = mask_n(sum(dat$y)), note = "insufficient_events"))

  fml <- as.formula(paste("y ~", paste(colnames(des$X), collapse = " + ")))
  g <- suppressWarnings(glm(fml, data = dat, family = poisson(link = "log")))
  vc <- if (is.null(cluster_col)) sandwich::vcovHC(g, type = "HC0") else sandwich::vcovCL(g, cluster = dat$cl, type = "HC0")
  b3 <- as.numeric(coef(g)["c3"]); se3 <- sqrt(max(1e-12, as.numeric(vc["c3", "c3"])))
  out <- list(
    n_at_risk_masked = mask_n(nrow(dat)),
    events_masked = mask_n(sum(dat$y)),
    covariates_used = as.list(used),
    se_type = if (is.null(cluster_col)) "HC0_robust" else paste0("HC0_cluster_", cluster_col),
    c3_vs_c1_RR = round(exp(b3), 3),
    ci_low = round(exp(b3 - 1.96 * se3), 3),
    ci_high = round(exp(b3 + 1.96 * se3), 3),
    p_value = signif(2 * pnorm(-abs(b3 / se3)), 4)
  )
  if (!is.null(cluster_col) && B >= 20L) {
    uniq_cl <- sort(unique(dat$cl[!is.na(dat$cl)]))
    idx_by_cl <- split(seq_len(nrow(dat)), dat$cl)
    n_cl <- length(uniq_cl)
    bvals <- unlist(mclapply(seq_len(B), function(b) {
      set.seed(seed_base + b)
      idx <- unlist(idx_by_cl[as.character(sample(uniq_cl, n_cl, replace = TRUE))], use.names = FALSE)
      db <- dat[idx, , drop = FALSE]
      if (sum(db$y) < 3L || sd(db$c3) < 1e-8) return(NA_real_)
      gb <- tryCatch(suppressWarnings(glm(fml, data = db, family = poisson(link = "log"))), error = function(e) NULL)
      if (is.null(gb) || !("c3" %in% names(coef(gb)))) return(NA_real_)
      v <- as.numeric(coef(gb)["c3"])
      if (!is.finite(v) || abs(v) > 6.0) NA_real_ else v
    }, mc.cores = cores))
    ok <- bvals[is.finite(bvals)]
    if (length(ok) >= 10L) {
      qs <- unname(quantile(exp(ok), c(0.025, 0.975)))
      out$cluster_boot_n_converged <- length(ok)
      out$cluster_boot_ci_low <- round(qs[1], 3)
      out$cluster_boot_ci_high <- round(qs[2], 3)
    }
  }
  out
}

log_ts(sprintf("Loading locked parquets (N_BOOT=%d, CORES=%d)", N_BOOT, CORES))
m_all <- prep_covs(as.data.frame(nanoparquet::read_parquet(MIMIC_PQ)))
e_all <- prep_covs(as.data.frame(nanoparquet::read_parquet(EICU_PQ)))

m_lm72 <- m_all[m_all$v3_lm72_at_risk == 1L, , drop = FALSE]
e_lm72 <- e_all[e_all$v3_lm72_at_risk == 1L, , drop = FALSE]

log_ts(sprintf("MIMIC lm72 N=%d | eICU lm72 N=%d — running primary 7-cov Fine-Gray & bootstraps...", nrow(m_lm72), nrow(e_lm72)))
m_primary_7cov <- fit_fg_point(m_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES)
m_primary_boot <- boot_fg_ci(m_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES, cluster_col = NULL, B = N_BOOT, cores = CORES, seed_base = 1000L)

e_primary_7cov <- fit_fg_point(e_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES)
log_ts(sprintf("Running eICU %d-rep hospital-cluster bootstrap on IDENTICAL 7-cov matrix...", N_BOOT))
e_primary_cboot <- boot_fg_ci(e_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES, cluster_col = "hospitalid", B = N_BOOT, cores = CORES, seed_base = 2000L)

log_ts("Running sensitivity analyses (6-cov no-shock, death-only comp, index-ICU-only, still-in-ICU, strict CRRT, high-tx-cov)...")
m_sens <- list(
  six_cov_no_shock_dual_comp = fit_fg_point(m_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV6_NOSHOCK),
  seven_cov_death_only_comp = fit_fg_point(m_lm72, "v3_lm72_tm_death_comp", "v3_lm72_st_death_comp", COV7_NAMES),
  index_icu_only_krt_icu_disch_comp = fit_fg_point(
    m_all[m_all$v3_lm72_icu_only_at_risk == 1L, , drop = FALSE],
    "v3_lm72_icu_only_tm_dual", "v3_lm72_icu_only_st_dual", COV7_NAMES
  ),
  still_in_index_icu_at_72h_subset = fit_fg_point(
    m_lm72[m_lm72$v3_in_index_icu_at_72h == 1L, , drop = FALSE],
    "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES
  ),
  strict_crrt_28d_dual_comp = fit_fg_point(
    m_all[m_all$v3_lm72_strict_crrt_at_risk == 1L, , drop = FALSE],
    "v3_lm72_strict_crrt_tm_dual", "v3_lm72_strict_crrt_st_dual", COV7_NAMES
  )
)

e_sens <- list(
  six_cov_no_shock_dual_comp = fit_fg_point(e_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV6_NOSHOCK),
  six_cov_no_shock_cluster_boot = boot_fg_ci(e_lm72, "v3_lm72_tm_dual", "v3_lm72_st_dual", COV6_NOSHOCK, cluster_col = "hospitalid", B = N_BOOT, cores = CORES, seed_base = 3000L),
  seven_cov_death_only_comp = fit_fg_point(e_lm72, "v3_lm72_tm_death_comp", "v3_lm72_st_death_comp", COV7_NAMES),
  index_icu_only_krt_icu_disch_comp = fit_fg_point(
    e_all[e_all$v3_lm72_icu_only_at_risk == 1L, , drop = FALSE],
    "v3_lm72_icu_only_tm_dual", "v3_lm72_icu_only_st_dual", COV7_NAMES
  ),
  still_in_index_icu_at_72h_subset = fit_fg_point(
    e_lm72[e_lm72$v3_in_index_icu_at_72h == 1L, , drop = FALSE],
    "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES
  ),
  strict_crrt_28d_dual_comp = fit_fg_point(
    e_all[e_all$v3_lm72_strict_crrt_at_risk == 1L, , drop = FALSE],
    "v3_lm72_strict_crrt_tm_dual", "v3_lm72_strict_crrt_st_dual", COV7_NAMES
  ),
  high_treatment_coverage_hosp_ge50pct = fit_fg_point(
    e_lm72[!is.na(e_lm72$tx_cov) & e_lm72$tx_cov >= 0.50, , drop = FALSE],
    "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES
  ),
  high_treatment_coverage_hosp_ge80pct = fit_fg_point(
    e_lm72[!is.na(e_lm72$tx_cov) & e_lm72$tx_cov >= 0.80, , drop = FALSE],
    "v3_lm72_tm_dual", "v3_lm72_st_dual", COV7_NAMES
  )
)

log_ts("Running unified MAKE-28 & Pure-Renal adjusted RR models on exact locked 72h at-risk sets...")
m_make28_rr <- list(
  make28_28d_7cov = fit_poisson_rr(m_lm72, "v3_make28_28d", COV7_NAMES, cluster_col = NULL, B = 0L),
  pure_renal_28d_7cov = fit_poisson_rr(m_lm72, "v3_pure_renal_28d", COV7_NAMES, cluster_col = NULL, B = 0L),
  death_28d_7cov = fit_poisson_rr(m_lm72, "v3_death_in_hosp_28d", COV7_NAMES, cluster_col = NULL, B = 0L)
)
e_make28_rr <- list(
  make28_28d_7cov = fit_poisson_rr(e_lm72, "v3_make28_28d", COV7_NAMES, cluster_col = "hospitalid", B = N_BOOT, cores = CORES, seed_base = 4000L),
  pure_renal_28d_7cov = fit_poisson_rr(e_lm72, "v3_pure_renal_28d", COV7_NAMES, cluster_col = "hospitalid", B = N_BOOT, cores = CORES, seed_base = 5000L),
  death_28d_7cov = fit_poisson_rr(e_lm72, "v3_death_in_hosp_28d", COV7_NAMES, cluster_col = "hospitalid", B = N_BOOT, cores = CORES, seed_base = 6000L)
)

res <- list(
  locked_primary_covariates_7var = as.list(COV7_NAMES),
  sensitivity_covariates_6var_no_shock = as.list(COV6_NOSHOCK),
  mimic_iv = list(
    primary_7cov_dual_comp_fine_gray = m_primary_7cov,
    primary_7cov_percentile_bootstrap = m_primary_boot,
    sensitivities = m_sens,
    make28_and_pure_renal_adjusted_rr = m_make28_rr
  ),
  eicu_crd = list(
    primary_7cov_dual_comp_fine_gray = e_primary_7cov,
    primary_7cov_hospital_cluster_bootstrap = e_primary_cboot,
    sensitivities = e_sens,
    make28_and_pure_renal_adjusted_rr = e_make28_rr
  )
)

write_json(res, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")
log_ts(sprintf("Wrote regression results -> %s", OUT_JSON))
