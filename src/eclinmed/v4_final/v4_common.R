# ==============================================================================
# v4_common.R — shared aggregate-safe helpers for the v4_final R modules.
#   * timestamped logging, CLI parsing, small-cell masking (<10), forbidden-key guard
#   * fast Aalen-Johansen CIF, stratified within-stratum CIF/ARD with patient or
#     hospital-cluster percentile bootstrap (parallel, empirical two-sided p capped at 1)
#   * locked 7-covariate Fine-Gray helpers (point + bootstrap), calibration / DCA metrics
# No function in this file prints or returns row-level data.
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(parallel)
  library(dplyr)
  library(jsonlite)
  library(nanoparquet)
  library(splines)
})

V4_TAG <- if (exists("V4_TAG")) V4_TAG else "v4"
log_ts <- function(msg) {
  cat(sprintf("[%s] [%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), V4_TAG, msg))
  flush.console()
}

V4_ARGS <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, V4_ARGS)
  if (!is.na(idx) && idx < length(V4_ARGS)) return(V4_ARGS[[idx + 1L]])
  default
}

SMALL_CELL <- 10L
mask_n <- function(n) {
  n <- suppressWarnings(as.integer(n))
  if (length(n) == 0L || is.na(n)) return(NA)
  if (n > 0L && n < SMALL_CELL) "<10" else n
}
pct_safe <- function(k, d, digits = 2L) {
  k <- as.integer(k); d <- as.integer(d)
  if (is.na(d) || d <= 0L) return(NULL)
  if (k > 0L && k < SMALL_CELL) return(NULL)
  round(100.0 * k / d, digits)
}
med_iqr_masked <- function(x, digits = 1L) {
  x <- as.numeric(x); x <- x[is.finite(x)]; n <- length(x)
  if (n < SMALL_CELL) return(list(n_masked = mask_n(n), median = NULL, q25 = NULL, q75 = NULL, note = "suppressed (<10)"))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_n(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}
r_or_null <- function(x, d = 4L) if (length(x) == 0L || is.null(x) || !is.finite(x)) NULL else round(as.numeric(x), d)

FORBIDDEN_KEYS <- c("min", "max", "minimum", "maximum", "subject_id", "hadm_id", "stay_id",
                    "cohort_stay_id", "patientunitstayid", "patienthealthsystemstayid",
                    "uniquepid", "hospitalid", "patient_id")
assert_no_forbidden_keys <- function(obj) {
  walk <- function(x) {
    if (is.list(x)) {
      nms <- names(x)
      if (!is.null(nms)) {
        bad <- intersect(nms, FORBIDDEN_KEYS)
        if (length(bad) > 0L) stop("PRIVACY GUARD blocked keys: ", paste(bad, collapse = ", "))
      }
      for (el in x) walk(el)
    }
  }
  walk(obj)
  invisible(TRUE)
}

summ_boot <- function(pt_v, b_vec, dig = 4L, with_p = FALSE, min_valid = 10L) {
  ok <- b_vec[is.finite(b_vec)]
  res <- list(est = r_or_null(pt_v, dig), ci_low = NULL, ci_high = NULL, n_boot_valid = length(ok))
  if (length(ok) < min_valid || !is.finite(pt_v)) return(res)
  qs <- unname(quantile(ok, c(0.025, 0.975)))
  res$ci_low <- round(qs[1], dig); res$ci_high <- round(qs[2], dig)
  if (with_p) {
    all_zero <- all(abs(ok) < 1e-12)
    pe <- 2.0 * min(mean(ok <= 0.0), mean(ok >= 0.0))
    res$empirical_two_sided_p <- signif(min(1.0, max(pe, 1.0 / (length(ok) + 1.0))), 4)
    if (all_zero) res$p_note <- "all_draws_zero"
  }
  res
}

# Resampling index generator: patient-level (cluster = NULL) or hospital-cluster.
make_resampler <- function(n, cluster = NULL) {
  if (is.null(cluster)) return(function() sample.int(n, n, replace = TRUE))
  ok <- !is.na(cluster)
  uniq <- sort(unique(cluster[ok]))
  idx_by <- split(which(ok), cluster[ok])
  function() unlist(idx_by[as.character(sample(uniq, length(uniq), replace = TRUE))], use.names = FALSE)
}

# ---- Fast Aalen-Johansen cumulative incidence of cause 1 at t0 -------------
aj_cif <- function(tm, st, t0) {
  ok <- is.finite(tm) & !is.na(st)
  tm <- tm[ok]; st <- st[ok]
  n <- length(tm)
  if (n == 0L) return(NA_real_)
  o <- order(tm); tm <- tm[o]; st <- st[o]
  ut <- unique(tm[tm <= t0])
  if (length(ut) == 0L) return(0.0)
  f <- factor(tm, levels = unique(tm))
  d_all <- tapply(st != 0L, f, sum)
  d_1 <- tapply(st == 1L, f, sum)
  n_tot <- tapply(rep(1L, n), f, sum)
  times <- as.numeric(levels(f))
  at_risk <- n - c(0L, cumsum(n_tot)[-length(n_tot)])
  keep <- times <= t0
  d_all <- d_all[keep]; d_1 <- d_1[keep]; at_risk <- at_risk[keep]
  s_prev <- c(1.0, cumprod(1.0 - d_all / at_risk))[seq_along(d_all)]
  sum(s_prev * d_1 / at_risk)
}

# ---- Locked 7-covariate design -----------------------------------------------
COV7_NAMES <- c("age_per_10yr", "gender_male", "baseline_ckd_flag", "has_cardiogenic_shock",
                "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0")

prep_covs <- function(df) {
  d <- df
  d$age_per_10yr <- (as.numeric(d$age_years) - 65.0) / 10.0
  d$age_per_10yr[!is.finite(d$age_per_10yr)] <- 0.0
  d$gender_male <- as.numeric(toupper(as.character(d$gender)) == "M")
  d$gender_male[is.na(d$gender_male)] <- 0.0
  d$baseline_ckd_flag <- as.numeric(d$baseline_ckd_flag == 1); d$baseline_ckd_flag[is.na(d$baseline_ckd_flag)] <- 0.0
  d$has_cardiogenic_shock <- as.numeric(d$has_cardiogenic_shock == 1); d$has_cardiogenic_shock[is.na(d$has_cardiogenic_shock)] <- 0.0
  lac <- as.numeric(d$baseline_lactate_imputed)
  med_lac <- median(lac[is.finite(lac)]); if (!is.finite(med_lac)) med_lac <- 2.0
  d$baseline_lactate_imputed <- ifelse(is.finite(lac), lac, med_lac)
  d$lactate_missing_flag <- as.numeric(d$lactate_missing_flag == 1); d$lactate_missing_flag[is.na(d$lactate_missing_flag)] <- 0.0
  sf <- as.numeric(d$non_renal_sofa_w0)
  med_sf <- median(sf[is.finite(sf)]); if (!is.finite(med_sf)) med_sf <- 4.0
  d$non_renal_sofa_w0 <- ifelse(is.finite(sf), sf, med_sf)
  d
}

fg_design <- function(d, cov_names = COV7_NAMES) {
  keep <- vapply(cov_names, function(cn) {
    v <- d[[cn]]; is.numeric(v) && sum(is.finite(v)) > 2L && sd(v, na.rm = TRUE) > 1e-8
  }, logical(1))
  X <- cbind(c2 = as.numeric(d$traj_class == 2L), c3 = as.numeric(d$traj_class == 3L),
             as.matrix(d[, cov_names[keep], drop = FALSE]))
  list(X = X, used = cov_names[keep], dropped = cov_names[!keep])
}

crude_by_class <- function(d, st_col) {
  setNames(lapply(1:3, function(k) {
    dk <- d[d$traj_class == k, , drop = FALSE]
    nk <- nrow(dk); ek <- sum(dk[[st_col]] == 1L, na.rm = TRUE)
    list(n_masked = mask_n(nk), events_masked = mask_n(ek), crude_pct = pct_safe(ek, nk))
  }), paste0("Class_", 1:3))
}

fit_fg_c3 <- function(d, tm_col, st_col, cov_names = COV7_NAMES) {
  n_ev <- sum(d[[st_col]] == 1L, na.rm = TRUE)
  des <- fg_design(d, cov_names)
  out <- list(n_at_risk_masked = mask_n(nrow(d)), n_events_masked = mask_n(n_ev),
              n_competing_masked = mask_n(sum(d[[st_col]] == 2L, na.rm = TRUE)),
              covariates_used = as.list(des$used), covariates_dropped_zero_var = as.list(des$dropped),
              crude_by_class = crude_by_class(d, st_col), converged = FALSE)
  if (nrow(d) < 20L || n_ev < 3L || sum(d$traj_class == 3L) < 3L || sum(d$traj_class == 1L) < 3L) return(out)
  X <- des$X[, apply(des$X, 2, function(cc) sd(cc) > 1e-8), drop = FALSE]
  if (!("c3" %in% colnames(X))) return(out)
  fit <- tryCatch(cmprsk::crr(d[[tm_col]], d[[st_col]], X, failcode = 1, cencode = 0, maxiter = 100),
                  error = function(e) NULL)
  if (is.null(fit) || !isTRUE(fit$converged)) return(out)
  i3 <- match("c3", names(fit$coef)); b3 <- fit$coef[i3]; se3 <- sqrt(max(1e-12, fit$var[i3, i3]))
  out$converged <- TRUE
  out$c3_vs_c1_sHR <- round(exp(b3), 3)
  out$ci_low <- round(exp(b3 - 1.96 * se3), 3)
  out$ci_high <- round(exp(b3 + 1.96 * se3), 3)
  out$p_value <- signif(2 * pnorm(-abs(b3 / se3)), 4)
  if ("c2" %in% names(fit$coef)) {
    i2 <- match("c2", names(fit$coef)); b2 <- fit$coef[i2]; se2 <- sqrt(max(1e-12, fit$var[i2, i2]))
    out$c2_vs_c1_sHR <- round(exp(b2), 3)
    out$c2_ci_low <- round(exp(b2 - 1.96 * se2), 3)
    out$c2_ci_high <- round(exp(b2 + 1.96 * se2), 3)
  }
  out
}

boot_fg_c3 <- function(d, tm_col, st_col, cluster = NULL, B = 40L, cores = 2L, seed = 101L, cov_names = COV7_NAMES) {
  pt <- fit_fg_c3(d, tm_col, st_col, cov_names)
  if (!isTRUE(pt$converged) || B <= 0L) return(c(pt, list(n_boot_requested = B, n_boot_valid = 0L)))
  X_all <- fg_design(d, cov_names)$X
  tm <- d[[tm_col]]; st <- d[[st_col]]
  rs <- make_resampler(nrow(d), cluster)
  vals <- unlist(mclapply(seq_len(B), function(b) {
    set.seed(seed + b)
    idx <- rs()
    if (sum(st[idx] == 1L) < 3L) return(NA_real_)
    Xb <- X_all[idx, , drop = FALSE]
    kp <- apply(Xb, 2, function(cc) sd(cc) > 1e-8)
    if (!isTRUE(kp["c3"])) return(NA_real_)
    f <- tryCatch(cmprsk::crr(tm[idx], st[idx], Xb[, kp, drop = FALSE], failcode = 1, cencode = 0, maxiter = 80),
                  error = function(e) NULL)
    if (is.null(f) || !isTRUE(f$converged)) return(NA_real_)
    v <- as.numeric(f$coef["c3"]); if (!is.finite(v) || abs(v) > 8) NA_real_ else v
  }, mc.cores = cores))
  ok <- vals[is.finite(vals)]
  res <- c(pt, list(n_boot_requested = B, n_boot_valid = length(ok),
                    resampling = if (is.null(cluster)) "patient_percentile" else "hospital_cluster_percentile"))
  if (length(ok) >= 10L) {
    q <- quantile(ok, c(0.025, 0.975))
    res$boot_ci_low <- round(exp(unname(q[1])), 3); res$boot_ci_high <- round(exp(unname(q[2])), 3)
  }
  res
}

# ---- Within-stratum CIF + ARD (Class 3 vs 1, Class 3 vs 2) with bootstrap ----
# Computes ALL strata inside each bootstrap draw (single resampling stream).
run_strat_ard <- function(d, strat_col, levels, tm_col, st_col, t0 = 600.0, cluster = NULL,
                          B = 40L, cores = 2L, seed = 5000L) {
  strat <- as.character(d[[strat_col]]); cls <- as.integer(d$traj_class)
  tm <- as.numeric(d[[tm_col]]); st <- as.integer(d[[st_col]])
  cif_block <- function(idx) {
    s_i <- strat[idx]; c_i <- cls[idx]; t_i <- tm[idx]; e_i <- st[idx]
    out <- matrix(NA_real_, nrow = length(levels), ncol = 5L)
    for (j in seq_along(levels)) {
      in_s <- s_i == levels[j]
      cf <- vapply(1:3, function(k) {
        w <- which(in_s & c_i == k)
        if (length(w) < 2L) NA_real_ else aj_cif(t_i[w], e_i[w], t0)
      }, numeric(1))
      out[j, ] <- c(cf, cf[3] - cf[1], cf[3] - cf[2])
    }
    out
  }
  pt <- cif_block(seq_len(nrow(d)))
  rs <- make_resampler(nrow(d), cluster)
  boots <- mclapply(seq_len(B), function(b) { set.seed(seed + b); cif_block(rs()) }, mc.cores = cores)
  boots <- Filter(function(x) is.matrix(x), boots)
  setNames(lapply(seq_along(levels), function(j) {
    in_s <- strat == levels[j]
    cnt <- setNames(lapply(1:3, function(k) {
      w <- in_s & cls == k
      list(n_masked = mask_n(sum(w)), events_masked = mask_n(sum(w & st == 1L)),
           pct_of_stratum = pct_safe(sum(w), sum(in_s)))
    }), paste0("Class_", 1:3))
    n_k <- vapply(1:3, function(k) sum(in_s & cls == k), numeric(1))
    e_k <- vapply(1:3, function(k) sum(in_s & cls == k & st == 1L), numeric(1))
    cif_out <- setNames(lapply(1:3, function(k) {
      if (n_k[k] < SMALL_CELL) return(NULL)
      round(100 * pt[j, k], 2)
    }), paste0("Class_", 1:3, "_cif600_pct"))
    ard_fun <- function(col, a, b) {
      if (n_k[a] < SMALL_CELL || n_k[b] < SMALL_CELL) return(list(est = NULL, note = "suppressed (<10 per class)"))
      bv <- vapply(boots, function(m) m[j, col], numeric(1))
      s <- summ_boot(100 * pt[j, col], 100 * bv, dig = 2L, with_p = TRUE)
      s$unit <- "percentage points"
      s
    }
    list(n_stratum_masked = mask_n(sum(in_s)), events_stratum_masked = mask_n(sum(in_s & st == 1L)),
         by_class = cnt, cif_at_600h_after_landmark = cif_out,
         ard_class3_vs_class1_pp = ard_fun(4L, 3L, 1L),
         ard_class3_vs_class2_pp = ard_fun(5L, 3L, 2L))
  }), levels)
}

# ---- Calibration / DCA on cumulative-incidence binary indicator -------------
calc_cal_metrics <- function(y, prob) {
  obs <- sum(y == 1L); exp_n <- sum(prob)
  lp <- qlogis(pmin(0.999, pmax(1e-5, prob)))
  slp <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2]), error = function(e) NA_real_)
  if (!is.finite(slp) || abs(slp) > 20) slp <- NA_real_
  citl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial())))[1]), error = function(e) NA_real_)
  c(oe = if (exp_n > 1e-8) obs / exp_n else NA_real_, slope = slp, citl = citl,
    brier = mean((y - prob)^2), mean_pred = mean(prob), obs_rate = mean(y == 1L))
}
calc_dca_nb <- function(y, prob, pt) {
  1000.0 * (mean(y == 1L & prob >= pt) - mean(y == 0L & prob >= pt) * pt / (1.0 - pt))
}

# ---- Source shared C-index implementations (functions only) -----------------
source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c("calc_auroc", "calc_auprc", "calc_uno_fg_ipcw_cindex", "calc_harrell_cindex", "calc_cnri_idi")
)
