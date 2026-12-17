#!/usr/bin/env Rscript
# ==============================================================================
# v3_02_kdigo72_stratified_and_ablation.R
# Single Source of Truth (Script 2 of 4) for final peer-review re-computation:
#   Strictly reads Script 1's locked unified 72h at-risk cohort and unified
#   definite acute KRT endpoint (`data/processed/<mode>/v3_unified/`).
#
#   Part 1: Within-72h-KDIGO-Stage Stratification (MIMIC-IV & eICU-CRD)
#     - Full 72h KDIGO (0, 1, 2, 3) x Trajectory Class (1, 2, 3) cross-tables
#     - Dual-competing 28d acute KRT CIF per class + Absolute Risk Differences
#       (Class 3 vs Class 1, Class 3 vs Class 2) with 1,000-rep bootstrap 95% CIs
#       (MIMIC: percentile; eICU: hospital-cluster)
#     - Exploratory post-hoc sequential incremental value over
#       (baseline severity + 72h KDIGO): +72h last SCr, +0-72h SCr delta,
#       +weight-adjusted UO, +72h trajectory class
#
#   Part 2: Common-Evaluable Complete Marker Ablation (1 vs 2 vs 3 vs 4 markers)
#     - Strictly restricted to common patients scoreable by ALL 4 models
#     - Fits new 1-marker (SCr-only, hlme), 2-marker (SCr+UO), 3-marker (no NetFB),
#       and 4-marker frozen models in MIMIC-IV -> frozen transfer to eICU-CRD
#     - Exports all 4 to `models/frozen/<mode>/v3_ablation_models.rds` for Renji
#     - Reports entropy, min AvePP, kappa, per-class Jaccard, locked 7-cov sHR & ARD
#
#   Part 3: Four Peer-Review Mechanism Audits
#     (A) eICU local refit diagnostics (excl. 0-72h KRT, >=15 random starts in real):
#         convergence, class shares, raw trajectories, missingness, best agreement
#         across all 6 label permutations, exact Adjusted Rand Index (ARI)
#     (B) eICU positive fluid-intake (>0 mL) 3-strata hospital analysis (0%, (0,50%), >=50%)
#     (C) Class 2 paired first-to-last pre-KRT SCr change (same paired patients + Wilcoxon)
#     (D) US CVP monitoring selection bias audit (monitored vs unmonitored)
#
# Strict PhysioNet DUA: counts 1-9 masked as "<10"; zero IDs, timestamps, or extrema.
# ==============================================================================

suppressPackageStartupMessages({
  library(lcmm)
  library(cmprsk)
  library(survival)
  library(mvtnorm)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
  library(nanoparquet)
})

T0_START <- proc.time()[["elapsed"]]
log_ts <- function(msg) {
  cat(sprintf("[%s] [v3_02] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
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
MAXITER     <- as.integer(get_arg("--maxiter", if (MODE == "mock") "80" else "200"))
N_STARTS    <- as.integer(get_arg("--n-starts", if (MODE == "mock") "4" else "15"))
SEED        <- 20261216L
set.seed(SEED)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
MODEL_DIR <- file.path("models", "frozen", MODE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/01_trajectory_lcmm.R",
  keep = c("compute_relative_entropy", "preprocess_longitudinal_panel", "format_posterior_assignments",
           "compute_cohen_kappas", "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c("calc_uno_fg_ipcw_cindex", "calc_harrell_cindex", "calc_cnri_idi")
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
med_iqr_masked <- function(x, digits = 2L) {
  x <- x[is.finite(x)]
  n <- length(x)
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

# --- Load Script 1 locked tables ---
LOCK_DIR <- file.path("data/processed", MODE, "v3_unified")
m_lock_pq <- file.path(LOCK_DIR, "mimic_v3_locked.parquet")
e_lock_pq <- file.path(LOCK_DIR, "eicu_v3_locked.parquet")
if (!file.exists(m_lock_pq) || !file.exists(e_lock_pq)) {
  stop("Script 1 locked parquets missing in ", LOCK_DIR, " — run v3_01_unified_krt_and_landmark.py first.")
}

log_ts(sprintf("Loading locked parquets (mode=%s, N_BOOT=%d, CORES=%d, N_STARTS=%d)", MODE, N_BOOT, CORES, N_STARTS))
m_coh <- as.data.frame(nanoparquet::read_parquet(m_lock_pq))
e_coh <- as.data.frame(nanoparquet::read_parquet(e_lock_pq))
m_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% m_coh$cohort_stay_id)
e_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% e_coh$cohort_stay_id)

COV7_NAMES <- c(
  "age_per_10yr", "gender_male", "baseline_ckd_flag",
  "has_cardiogenic_shock", "baseline_lactate_imputed",
  "lactate_missing_flag", "non_renal_sofa_w0"
)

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
  ml <- median(lac[is.finite(lac)], na.rm = TRUE); if (!is.finite(ml)) ml <- 2.0
  d$baseline_lactate_imputed <- ifelse(is.finite(lac), lac, ml)
  d$lactate_missing_flag <- as.numeric(d$lactate_missing_flag == 1)
  d$lactate_missing_flag[is.na(d$lactate_missing_flag)] <- 0.0
  sf <- as.numeric(d$non_renal_sofa_w0)
  ms <- median(sf[is.finite(sf)], na.rm = TRUE); if (!is.finite(ms)) ms <- 4.0
  d$non_renal_sofa_w0 <- ifelse(is.finite(sf), sf, ms)
  kd72 <- as.numeric(d$kdigo_stage_72h)
  kd72[!is.finite(kd72)] <- 0.0
  d$kd72 <- pmin(3L, pmax(0L, as.integer(round(kd72))))
  d
}

m_coh <- prep_covs(m_coh)
e_coh <- prep_covs(e_coh)
m_lm72 <- m_coh[m_coh$v3_lm72_at_risk == 1L, , drop = FALSE]
e_lm72 <- e_coh[e_coh$v3_lm72_at_risk == 1L, , drop = FALSE]

fit_fg_7cov <- function(lm_d, cls_col = "traj_class") {
  n_tot <- nrow(lm_d)
  n_ev  <- sum(lm_d$v3_lm72_st_dual == 1L, na.rm = TRUE)
  if (n_tot < 20L || n_ev < 3L || sum(lm_d[[cls_col]] == 3L) < 3L || sum(lm_d[[cls_col]] == 1L) < 3L) {
    return(list(n_masked = mask_n(n_tot), events_masked = mask_n(n_ev), converged = FALSE, sHR_c3_vs_c1 = NULL, ci_low = NULL, ci_high = NULL, p_value = NULL))
  }
  keep <- vapply(COV7_NAMES, function(cn) sd(lm_d[[cn]], na.rm = TRUE) > 1e-8, logical(1))
  used <- COV7_NAMES[keep]
  X <- cbind(c2 = as.numeric(lm_d[[cls_col]] == 2L), c3 = as.numeric(lm_d[[cls_col]] == 3L),
             as.matrix(lm_d[, used, drop = FALSE]))
  f <- tryCatch(cmprsk::crr(lm_d$v3_lm72_tm_dual, lm_d$v3_lm72_st_dual, X, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  if (is.null(f) || !isTRUE(f$converged) || !("c3" %in% names(f$coef))) {
    return(list(n_masked = mask_n(n_tot), events_masked = mask_n(n_ev), converged = FALSE, sHR_c3_vs_c1 = NULL, ci_low = NULL, ci_high = NULL, p_value = NULL))
  }
  i3 <- match("c3", names(f$coef))
  b <- as.numeric(f$coef[i3]); se <- sqrt(max(1e-12, as.numeric(f$var[i3, i3])))
  list(
    n_masked = mask_n(n_tot),
    events_masked = mask_n(n_ev),
    converged = TRUE,
    sHR_c3_vs_c1 = round(exp(b), 3),
    ci_low = round(exp(b - 1.96 * se), 3),
    ci_high = round(exp(b + 1.96 * se), 3),
    p_value = signif(2 * pnorm(-abs(b / se)), 4)
  )
}

# Exact competing-risk CIF at tau = 600.0 h (28d from 72h landmark).
# When zero administrative censoring occurs strictly before tau=600.0h, Aalen-Johansen
# CIF(tau) equals empirical proportion mean(st == 1L) exactly; verified & fallback to cuminc if needed.
cif_at_600 <- function(tm, st) {
  if (length(st) == 0L) return(NA_real_)
  early_cens <- any(st == 0L & tm < 599.9)
  if (!early_cens) return(mean(st == 1L))
  ci <- tryCatch(cmprsk::cuminc(tm, st, cencode = 0), error = function(e) NULL)
  if (is.null(ci) || !("1 1" %in% names(ci))) return(mean(st == 1L))
  tp <- cmprsk::timepoints(ci, times = 600.0)$est
  val <- as.numeric(tp["1 1", 1])
  if (is.finite(val)) val else mean(st == 1L)
}

# ==============================================================================
# PART 1: Within-72h-KDIGO-Stage Stratification & Exploratory Sequential Increments
# ==============================================================================
log_ts("PART 1: Computing 72h KDIGO-stage stratified cross-tables, CIFs, and ARDs...")

run_kdigo72_strat <- function(lm_d, db_lbl, cluster_col = NULL, B = N_BOOT, seed_base = 100L) {
  # Cross-table: 72h KDIGO (0, 1, 2, 3) x Class (1, 2, 3)
  cross_rows <- list()
  stage_ard <- list()

  if (!is.null(cluster_col)) {
    uniq_cl <- sort(unique(lm_d[[cluster_col]][!is.na(lm_d[[cluster_col]])]))
    idx_by_cl <- split(seq_len(nrow(lm_d)), lm_d[[cluster_col]])
    n_cl <- length(uniq_cl)
  }
  n_all <- nrow(lm_d)

  # Pre-generate bootstrap index lists once so all stages share identical hospital/patient draws
  boot_indices <- lapply(seq_len(B), function(b) {
    set.seed(seed_base + b)
    if (!is.null(cluster_col)) {
      unlist(idx_by_cl[as.character(sample(uniq_cl, n_cl, replace = TRUE))], use.names = FALSE)
    } else {
      sample.int(n_all, n_all, replace = TRUE)
    }
  })

  for (stg in 0:3) {
    ds <- lm_d[lm_d$kd72 == stg, , drop = FALSE]
    cifs <- setNames(numeric(3), paste0("Class_", 1:3))
    cls_cells <- list()
    for (k in 1:3) {
      dsk <- ds[ds$traj_class == k, , drop = FALSE]
      nk <- nrow(dsk); ek <- sum(dsk$v3_lm72_st_dual == 1L)
      cf <- if (nk > 0L) cif_at_600(dsk$v3_lm72_tm_dual, dsk$v3_lm72_st_dual) else NA_real_
      cifs[k] <- cf
      cls_cells[[paste0("Class_", k)]] <- list(
        n_at_risk_masked = mask_n(nk),
        krt28_events_masked = mask_n(ek),
        cif_28d_pct = if (nk >= SMALL_CELL && (ek == 0L || ek >= SMALL_CELL)) round(100.0 * cf, 2) else if (nk >= SMALL_CELL) round(100.0 * cf, 2) else NULL,
        cif_28d_pct_strict_masked = pct_safe(ek, nk)
      )
      cross_rows[[length(cross_rows) + 1L]] <- list(
        kdigo_stage_72h = stg,
        traj_class = k,
        n_at_risk_masked = mask_n(nk),
        krt28_events_masked = mask_n(ek),
        crude_krt28_pct_masked = pct_safe(ek, nk)
      )
    }

    # Bootstrap ARDs within stage `stg`
    n_s_ev <- sum(ds$v3_lm72_st_dual == 1L)
    if (nrow(ds) >= 15L && n_s_ev >= 2L && sum(ds$traj_class == 3L) >= 3L && sum(ds$traj_class == 1L) >= 3L) {
      bmat <- do.call(rbind, mclapply(seq_len(B), function(b) {
        idx <- boot_indices[[b]]
        db <- lm_d[idx, , drop = FALSE]
        dbs <- db[db$kd72 == stg, , drop = FALSE]
        c1 <- dbs[dbs$traj_class == 1L, , drop = FALSE]
        c2 <- dbs[dbs$traj_class == 2L, , drop = FALSE]
        c3 <- dbs[dbs$traj_class == 3L, , drop = FALSE]
        r1 <- if (nrow(c1) >= 2L) cif_at_600(c1$v3_lm72_tm_dual, c1$v3_lm72_st_dual) else NA_real_
        r2 <- if (nrow(c2) >= 2L) cif_at_600(c2$v3_lm72_tm_dual, c2$v3_lm72_st_dual) else NA_real_
        r3 <- if (nrow(c3) >= 2L) cif_at_600(c3$v3_lm72_tm_dual, c3$v3_lm72_st_dual) else NA_real_
        c(r3 - r1, r3 - r2)
      }, mc.cores = CORES))

      fmt_ard <- function(pt_diff, boot_v) {
        ok <- boot_v[is.finite(boot_v)]
        if (!is.finite(pt_diff) || length(ok) < 10L) return(list(ard_pct_pts = NULL, ci_low_pct_pts = NULL, ci_high_pct_pts = NULL, boot_p = NULL))
        qs <- unname(quantile(ok, c(0.025, 0.975)))
        pe <- 2.0 * min(mean(ok <= 0.0), mean(ok >= 0.0))
        list(
          ard_pct_pts = round(100.0 * pt_diff, 2),
          ci_low_pct_pts = round(100.0 * qs[1], 2),
          ci_high_pct_pts = round(100.0 * qs[2], 2),
          boot_empirical_p = signif(max(pe, 1.0 / (length(ok) + 1.0)), 4),
          n_boot_valid = length(ok)
        )
      }

      stage_ard[[paste0("KDIGO_Stage_", stg)]] <- list(
        n_stage_masked = mask_n(nrow(ds)),
        events_stage_masked = mask_n(n_s_ev),
        informative_for_ard = TRUE,
        class_cif_summary = cls_cells,
        ard_class3_vs_class1 = fmt_ard(cifs[3] - cifs[1], bmat[, 1]),
        ard_class3_vs_class2 = fmt_ard(cifs[3] - cifs[2], bmat[, 2])
      )
    } else {
      stage_ard[[paste0("KDIGO_Stage_", stg)]] <- list(
        n_stage_masked = mask_n(nrow(ds)),
        events_stage_masked = mask_n(n_s_ev),
        informative_for_ard = FALSE,
        class_cif_summary = cls_cells,
        note = "insufficient_events_or_class_size_for_ard"
      )
    }
  }

  list(
    cohort = db_lbl,
    n_lm72_masked = mask_n(nrow(lm_d)),
    resampling_unit = if (is.null(cluster_col)) "patient_percentile" else paste0("cluster_", cluster_col),
    n_boot = B,
    crosstab_kdigo72_x_class = cross_rows,
    within_stage_cif_and_ard = stage_ard
  )
}

kdigo72_m <- run_kdigo72_strat(m_lm72, "MIMIC-IV", cluster_col = NULL, B = N_BOOT, seed_base = 1100L)
kdigo72_e <- run_kdigo72_strat(e_lm72, "eICU-CRD", cluster_col = "hospitalid", B = N_BOOT, seed_base = 2200L)

# Exploratory post-hoc sequential increments over (baseline severity + 72h KDIGO)
log_ts("PART 1B: Running exploratory post-hoc sequential 72h incremental value analysis...")
prep_72h_seq <- function(d, frozen_meds = NULL) {
  b_scr <- as.numeric(d$baseline_scr_mg_dl)
  l_scr <- ifelse(is.finite(as.numeric(d$scr_72h_last_mg_dl)), as.numeric(d$scr_72h_last_mg_dl), as.numeric(d$scr_w5_mg_dl))
  uo_r  <- as.numeric(d$urine_rate_72h_ml_kg_h)
  if (is.null(frozen_meds)) {
    frozen_meds <- list(
      b_scr = median(b_scr[is.finite(b_scr) & b_scr > 0], na.rm = TRUE),
      uo_r  = median(uo_r[is.finite(uo_r)], na.rm = TRUE)
    )
    if (!is.finite(frozen_meds$b_scr)) frozen_meds$b_scr <- 1.0
    if (!is.finite(frozen_meds$uo_r)) frozen_meds$uo_r <- 0.8
  }
  b_c <- ifelse(is.finite(b_scr) & b_scr > 0, b_scr, frozen_meds$b_scr)
  l_c <- ifelse(is.finite(l_scr) & l_scr > 0, l_scr, b_c)
  d$kd72_s1 <- as.numeric(d$kd72 == 1L)
  d$kd72_s2 <- as.numeric(d$kd72 == 2L)
  d$kd72_s3 <- as.numeric(d$kd72 == 3L)
  d$log_scr72_last <- log(pmax(l_c, 0.2))
  d$delta_scr72 <- l_c - b_c
  d$uo_rate_72h_imp <- ifelse(is.finite(uo_r), pmax(0.0, uo_r), frozen_meds$uo_r)
  d$traj_c2 <- as.numeric(d$traj_class == 2L)
  d$traj_c3 <- as.numeric(d$traj_class == 3L)
  list(data = d, frozen_meds = frozen_meds)
}

pm72 <- prep_72h_seq(m_lm72, NULL)
pe72 <- prep_72h_seq(e_lm72, pm72$frozen_meds)
dm72 <- pm72$data; de72 <- pe72$data

base_v <- c(COV7_NAMES, "kd72_s1", "kd72_s2", "kd72_s3")
base_v <- base_v[vapply(base_v, function(v) sd(dm72[[v]], na.rm = TRUE) > 1e-8, logical(1))]

seq_specs <- list(
  m0_base_sev_plus_kdigo72 = base_v,
  m1_plus_scr72_last       = c(base_v, "log_scr72_last"),
  m2_plus_delta_scr72      = c(base_v, "delta_scr72"),
  m3_plus_uo_rate_72h      = c(base_v, "uo_rate_72h_imp"),
  m4_plus_traj_class       = c(base_v, "traj_c2", "traj_c3"),
  m5_all_raw_plus_traj     = c(base_v, "log_scr72_last", "delta_scr72", "uo_rate_72h_imp", "traj_c2", "traj_c3")
)

fit_fg_pred <- function(d_tr, d_ev, vars) {
  Xtr <- as.matrix(d_tr[, vars, drop = FALSE])
  Xev <- as.matrix(d_ev[, vars, drop = FALSE])
  fg <- tryCatch(cmprsk::crr(d_tr$v3_lm72_tm_dual, d_tr$v3_lm72_st_dual, Xtr, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  if (is.null(fg) || !isTRUE(fg$converged)) return(NULL)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xtr)))
  idx_h <- max(1L, which(pr0[, 1] <= 600.0))
  cif0 <- min(max(pr0[idx_h, 2], 1e-5), 0.999)
  bh0 <- -log(1.0 - cif0)
  lp <- as.numeric(Xev %*% as.numeric(fg$coef))
  prob <- pmin(0.999, pmax(1e-5, 1.0 - exp(-bh0 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, prob = prob, fg = fg)
}

eval_seq_cohort <- function(d_tr, d_ev, lbl, cluster_col = NULL, B = N_BOOT, seed_base = 3300L) {
  preds <- lapply(seq_specs, function(v) fit_fg_pred(d_tr, d_ev, v))
  p_base <- preds[["m0_base_sev_plus_kdigo72"]]
  y <- as.integer(d_ev$v3_lm72_st_dual == 1L)
  tm <- d_ev$v3_lm72_tm_dual; st <- d_ev$v3_lm72_st_dual
  if (is.null(p_base)) return(list(note = "base_model_failed"))

  if (!is.null(cluster_col)) {
    uniq_cl <- sort(unique(d_ev[[cluster_col]][!is.na(d_ev[[cluster_col]])]))
    idx_by_cl <- split(seq_len(nrow(d_ev)), d_ev[[cluster_col]])
    n_cl <- length(uniq_cl)
  }
  n_all <- nrow(d_ev)
  b_idx <- lapply(seq_len(B), function(b) {
    set.seed(seed_base + b)
    if (!is.null(cluster_col)) unlist(idx_by_cl[as.character(sample(uniq_cl, n_cl, replace = TRUE))], use.names = FALSE)
    else sample.int(n_all, n_all, replace = TRUE)
  })

  c0 <- calc_uno_fg_ipcw_cindex(tm, st, p_base$lp, tau = 600.0)
  out_models <- list()
  for (nm in names(seq_specs)) {
    pr <- preds[[nm]]
    if (is.null(pr)) { out_models[[nm]] <- list(note = "fit_failed"); next }
    cu <- calc_uno_fg_ipcw_cindex(tm, st, pr$lp, tau = 600.0)
    ch <- calc_harrell_cindex(tm, st, pr$lp)
    br <- mean((y - pr$prob)^2)
    entry <- list(
      uno_ipcw_c = round(cu, 4),
      harrell_c = round(ch, 4),
      brier_score = round(br, 5)
    )
    if (nm != "m0_base_sev_plus_kdigo72") {
      dc <- cu - c0
      ni <- calc_cnri_idi(y, p_base$prob, pr$prob)
      bmat <- do.call(rbind, mclapply(seq_len(B), function(b) {
        idx <- b_idx[[b]]
        if (sum(y[idx] == 1L) < 2L || sum(y[idx] == 0L) < 2L) return(c(NA_real_, NA_real_, NA_real_))
        dc_b <- calc_uno_fg_ipcw_cindex(tm[idx], st[idx], pr$lp[idx], tau = 600.0) -
                calc_uno_fg_ipcw_cindex(tm[idx], st[idx], p_base$lp[idx], tau = 600.0)
        ni_b <- calc_cnri_idi(y[idx], p_base$prob[idx], pr$prob[idx])
        c(dc_b, ni_b$cnri, ni_b$idi)
      }, mc.cores = CORES))
      fmt_q <- function(pt, v, dig = 4L) {
        ok <- v[is.finite(v)]
        if (length(ok) < 10L) return(list(est = round(pt, dig), ci_low = NULL, ci_high = NULL, boot_p = NULL))
        qs <- unname(quantile(ok, c(0.025, 0.975)))
        pe <- 2.0 * min(mean(ok <= 0.0), mean(ok >= 0.0))
        list(est = round(pt, dig), ci_low = round(qs[1], dig), ci_high = round(qs[2], dig),
             boot_empirical_p = signif(max(pe, 1.0 / (length(ok) + 1.0)), 4))
      }
      entry$delta_uno_c_vs_base <- fmt_q(dc, bmat[, 1], 4L)
      entry$cnri_vs_base <- fmt_q(ni$cnri, bmat[, 2], 4L)
      entry$idi_vs_base <- fmt_q(ni$idi, bmat[, 3], 5L)
    }
    out_models[[nm]] <- entry
  }
  list(cohort = lbl, exploratory_post_hoc = TRUE, n_lm72_masked = mask_n(nrow(d_ev)), models = out_models)
}

seq_m <- eval_seq_cohort(dm72, dm72, "MIMIC-IV (72h Exploratory Discovery)", cluster_col = NULL, B = N_BOOT, seed_base = 3300L)
seq_e <- eval_seq_cohort(dm72, de72, "eICU-CRD (72h Exploratory Frozen External)", cluster_col = "hospitalid", B = N_BOOT, seed_base = 4400L)

# ==============================================================================
# PART 2: Common-Evaluable Complete Marker Ablation (1 vs 2 vs 3 vs 4 markers)
# ==============================================================================
log_ts("PART 2: Running common-evaluable 1-marker vs 2-marker vs 3-marker vs 4-marker ablation...")

# Exact closed-form posterior for M >= 2 multlcmm (K=3, random=~1, link="linear")
derive_perm_multlcmm <- function(b) {
  t <- (0:5) / 6
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  new_to_old <- order(sev); old_to_new <- integer(3); old_to_new[new_to_old] <- 1:3
  list(new_to_old = new_to_old, old_to_new = old_to_new)
}

closed_form_posterior_m <- function(dat, b, outcome_cols) {
  M <- length(outcome_cols)
  pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  se <- b[11:(10L + M)]
  L1 <- b[seq(11L + M, 10L + 3L * M, by = 2L)]
  L2 <- b[seq(12L + M, 10L + 3L * M, by = 2L)]
  ids <- sort(unique(dat$subj_int))
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    z <- numeric(0); mk <- integer(0); tt <- numeric(0)
    for (k in seq_len(M)) {
      ok <- !is.na(di[[outcome_cols[k]]])
      if (any(ok)) {
        z <- c(z, (di[[outcome_cols[k]]][ok] - L1[k]) / L2[k])
        mk <- c(mk, rep(k, sum(ok))); tt <- c(tt, di$time_12h[ok])
      }
    }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

# Exact closed-form posterior for 1-marker hlme (K=3, random=~1, fixed=y~t+t^2, mixture=~t+t^2)
extract_hlme_params <- function(fit_hlme) {
  b <- fit_hlme$best
  n_mb <- as.integer(fit_hlme$N[1])
  n_fx <- as.integer(fit_hlme$N[2])
  n_vc <- as.integer(fit_hlme$N[3])
  b_mb <- as.numeric(b[seq_len(n_mb)])
  pri <- exp(c(b_mb, 0.0)); pri <- pri / sum(pri)
  b_fx <- b[(n_mb + 1L):(n_mb + n_fx)]
  fx_nm <- names(b_fx)
  b0 <- vapply(1:3, function(g) as.numeric(b_fx[grep(sprintf("intercept class%d$", g), fx_nm)[1]]), numeric(1))
  b1 <- vapply(1:3, function(g) as.numeric(b_fx[grep(sprintf("time_12h class%d$", g), fx_nm)[1]]), numeric(1))
  b2 <- vapply(1:3, function(g) as.numeric(b_fx[grep(sprintf("I\\(time_12h\\^2\\) class%d$", g), fx_nm)[1]]), numeric(1))
  # hlme$best stores random-intercept VARIANCE (varcov 1 = tau^2) and residual SD (stderr = sigma)
  tau2 <- abs(as.numeric(b[n_mb + n_fx + 1L]))
  sig  <- abs(as.numeric(b[n_mb + n_fx + n_vc + 1L]))
  beta <- cbind(b0, b1, b2)
  t <- (0:5) / 6
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  new_to_old <- order(sev); old_to_new <- integer(3); old_to_new[new_to_old] <- 1:3
  list(pri = pri, beta = beta, tau2 = tau2, sigma = sig, perm = list(new_to_old = new_to_old, old_to_new = old_to_new))
}

closed_form_posterior_1m <- function(dat, hp, outcome_col) {
  ids <- sort(unique(dat$subj_int))
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    ok <- !is.na(di[[outcome_col]])
    y <- di[[outcome_col]][ok]; tt <- di$time_12h[ok]
    n_i <- length(y)
    V <- matrix(hp$tau2, n_i, n_i) + diag(hp$sigma^2, nrow = n_i)
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(y, hp$beta[g, 1] + hp$beta[g, 2] * tt + hp$beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(hp$pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

score_panel_generic <- function(long_df, model_obj) {
  prep <- preprocess_longitudinal_panel(long_df, frozen_params = model_obj$frozen_params)
  dat <- prep$data
  oc <- model_obj$outcome_cols
  has_o <- rowSums(!is.na(dat[, oc, drop = FALSE])) > 0L
  dat <- dat[has_o, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id))
  dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  if (identical(model_obj$model_type, "hlme_1marker")) {
    pp <- closed_form_posterior_1m(dat, model_obj$hlme_params, oc[1L])
  } else {
    pp <- closed_form_posterior_m(dat, model_obj$best, oc)
  }
  format_posterior_assignments(pp, id_map, model_obj$perm, 3L)
}

# Restrict strictly to common evaluable subset (must have >=1 observed SCr in 0-72h, which guarantees all 4 models score identical N)
m_common_ids <- sort(unique(m_lng$cohort_stay_id[is.finite(m_lng$scr_mg_dl)]))
e_common_ids <- sort(unique(e_lng$cohort_stay_id[is.finite(e_lng$scr_mg_dl)]))
m_lng_c <- m_lng[m_lng$cohort_stay_id %in% m_common_ids, , drop = FALSE]
e_lng_c <- e_lng[e_lng$cohort_stay_id %in% e_common_ids, , drop = FALSE]
m_coh_c <- m_coh[m_coh$cohort_stay_id %in% m_common_ids, , drop = FALSE]
e_coh_c <- e_coh[e_coh$cohort_stay_id %in% e_common_ids, , drop = FALSE]
log_ts(sprintf("Common-evaluable subset: MIMIC N=%d (of %d) | eICU N=%d (of %d)",
               nrow(m_coh_c), nrow(m_coh), nrow(e_coh_c), nrow(e_coh)))

prep_m_c <- preprocess_longitudinal_panel(m_lng_c, frozen_params = NULL)
m_std_df <- prep_m_c$data
m_ids_ord <- sort(unique(m_std_df$cohort_stay_id))
m_std_df$subj_int <- match(m_std_df$cohort_stay_id, m_ids_ord)

fit_multlcmm_k3 <- function(df_std, outcome_cols, lbl) {
  log_ts(sprintf("Fitting %s (%d markers, maxiter=%d, nproc=1 inside fork)...", lbl, length(outcome_cols), MAXITER))
  keep <- rowSums(!is.na(df_std[, outcome_cols, drop = FALSE])) > 0L
  d <- df_std[keep, , drop = FALSE]
  ids <- sort(unique(d$cohort_stay_id)); d$subj_int <- match(d$cohort_stay_id, ids)
  fml <- as.formula(paste(paste(outcome_cols, collapse = " + "), "~ time_12h + I(time_12h^2)"))
  m1 <- lcmm::multlcmm(fixed = fml, random = ~ 1, subject = "subj_int", ng = 1,
                       link = rep("linear", length(outcome_cols)), data = d, maxiter = MAXITER, verbose = FALSE)
  m3 <- lcmm::multlcmm(fixed = fml, mixture = ~ time_12h + I(time_12h^2), random = ~ 1, subject = "subj_int",
                       ng = 3, link = rep("linear", length(outcome_cols)), B = m1, data = d,
                       maxiter = MAXITER, nproc = 1, verbose = FALSE)
  list(
    model_type = "multlcmm",
    label = lbl,
    outcome_cols = outcome_cols,
    best = as.numeric(m3$best),
    conv = as.integer(m3$conv),
    bic = round(as.numeric(m3$BIC), 2),
    loglik = round(as.numeric(m3$loglik), 2),
    perm = derive_perm_multlcmm(as.numeric(m3$best)),
    frozen_params = prep_m_c$frozen_params
  )
}

fit_hlme_1m_k3 <- function(df_std, outcome_col = "y_scr") {
  log_ts(sprintf("Fitting 1-marker SCr-only hlme (maxiter=%d, nproc=1 inside fork)...", MAXITER))
  d <- df_std[!is.na(df_std[[outcome_col]]), , drop = FALSE]
  ids <- sort(unique(d$cohort_stay_id)); d$subj_int <- match(d$cohort_stay_id, ids)
  m1 <- lcmm::hlme(fixed = y_scr ~ time_12h + I(time_12h^2), random = ~ 1, subject = "subj_int",
                   ng = 1, data = d, maxiter = MAXITER, verbose = FALSE)
  m3 <- lcmm::hlme(fixed = y_scr ~ time_12h + I(time_12h^2), mixture = ~ time_12h + I(time_12h^2),
                   random = ~ 1, subject = "subj_int", ng = 3, B = m1, data = d,
                   maxiter = MAXITER, nproc = 1, verbose = FALSE)
  hp <- extract_hlme_params(m3)
  # Self-verify closed-form posterior matches hlme$pprob to < 1e-6
  pp_cf <- closed_form_posterior_1m(d, hp, outcome_col)
  pp_ref <- m3$pprob[match(pp_cf$subj_int, m3$pprob$subj_int), c("prob1", "prob2", "prob3")]
  max_diff <- max(abs(as.matrix(pp_cf[, c("prob1", "prob2", "prob3")]) - as.matrix(pp_ref)), na.rm = TRUE)
  log_ts(sprintf("  1-marker hlme closed-form verification max|diff| = %.2e (conv=%d)", max_diff, m3$conv))
  if (max_diff > 1e-4) stop("1-marker hlme closed-form posterior mismatch: ", max_diff)
  list(
    model_type = "hlme_1marker",
    label = "1-marker (SCr-only)",
    outcome_cols = outcome_col,
    hlme_params = hp,
    conv = as.integer(m3$conv),
    bic = round(as.numeric(m3$BIC), 2),
    loglik = round(as.numeric(m3$loglik), 2),
    perm = hp$perm,
    frozen_params = prep_m_c$frozen_params,
    closed_form_max_abs_diff = signif(max_diff, 3)
  )
}

# Load canonical frozen 4-marker model in real mode (or matching execution_mode), else fit fresh
lcmm_sum_path <- file.path("outputs/aggregates", "lcmm_summary.json")
use_canon_4m <- FALSE
if (file.exists(lcmm_sum_path)) {
  frz <- fromJSON(lcmm_sum_path, simplifyVector = FALSE)
  if (identical(tolower(as.character(frz$execution_mode)), MODE)) {
    use_canon_4m <- TRUE
  }
}
if (use_canon_4m) {
  b4 <- as.numeric(unlist(frz$frozen_model_coefficients))
  oc4 <- as.character(unlist(frz$primary_trajectory_variables))
  fp4 <- lapply(frz$frozen_standardization, function(p) {
    list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
         post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
         severity_sign = as.numeric(p$severity_sign))
  })
  mod_4m <- list(model_type = "multlcmm", label = "4-marker (Primary Frozen)", outcome_cols = oc4,
                 best = b4, conv = 1L, perm = derive_perm_multlcmm(b4), frozen_params = fp4)
  log_ts(sprintf("Loaded canonical frozen 4-marker model from %s (mode=%s)", lcmm_sum_path, MODE))
} else {
  mod_4m <- fit_multlcmm_k3(m_std_df, c("y_scr", "y_uo", "y_fb", "y_map"), "4-marker (Primary)")
}

# Fit 3-marker, 2-marker, and 1-marker in parallel via POSIX fork (zero PSOCK sockets!)
ab_fits <- mclapply(1:3, function(idx_m) {
  if (idx_m == 1L) fit_multlcmm_k3(m_std_df, c("y_scr", "y_uo", "y_map"), "3-marker (No NetFB)")
  else if (idx_m == 2L) fit_multlcmm_k3(m_std_df, c("y_scr", "y_uo"), "2-marker (SCr + UO)")
  else fit_hlme_1m_k3(m_std_df, "y_scr")
}, mc.cores = min(CORES, 3L))
for (k_check in 1:3) {
  if (inherits(ab_fits[[k_check]], "try-error") || !is.list(ab_fits[[k_check]])) {
    stop(sprintf("Ablation model %d failed inside mclapply: %s", k_check, as.character(ab_fits[[k_check]])))
  }
}
mod_3m <- ab_fits[[1L]]
mod_2m <- ab_fits[[2L]]
mod_1m <- ab_fits[[3L]]

# Save frozen 1/2/3/4-marker ablation bundle for Renji (Script 4)
ablation_rds_path <- file.path(MODEL_DIR, "v3_ablation_models.rds")
saveRDS(list(
  meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
              common_mimic_n = length(m_common_ids), common_eicu_n = length(e_common_ids)),
  model_4marker = mod_4m,
  model_3marker_no_fb = mod_3m,
  model_2marker_scr_uo = mod_2m,
  model_1marker_scr_only = mod_1m
), ablation_rds_path)
log_ts(sprintf("Saved frozen 1/2/3/4-marker ablation RDS -> %s", ablation_rds_path))

# Exact agreement + per-class Jaccard + exact ARI helper
exact_ari <- function(c1, c2) {
  tab <- table(c1, c2)
  n <- sum(tab)
  if (n < 2L) return(NA_real_)
  sum_ij <- sum(choose(tab, 2))
  sum_a <- sum(choose(rowSums(tab), 2))
  sum_b <- sum(choose(colSums(tab), 2))
  tot <- choose(n, 2)
  exp_idx <- (sum_a * sum_b) / tot
  den <- 0.5 * (sum_a + sum_b) - exp_idx
  if (abs(den) < 1e-12) return(1.0)
  (sum_ij - exp_idx) / den
}

eval_agreement_all <- function(ref_cls, alt_cls) {
  ok <- !is.na(ref_cls) & !is.na(alt_cls)
  r <- as.integer(ref_cls[ok]); a <- as.integer(alt_cls[ok]); n <- length(r)
  po <- mean(r == a)
  tab <- table(factor(r, levels = 1:3), factor(a, levels = 1:3))
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  kap <- if (pe < 1) (po - pe) / (1 - pe) else NA_real_
  # Quadratic weighted kappa
  wmat <- outer(1:3, 1:3, function(i, j) ((i - j)^2) / 4.0)
  O <- as.matrix(tab) / n
  E <- outer(rowSums(tab), colSums(tab)) / (n^2)
  qkap <- if (sum(wmat * E) > 1e-12) 1.0 - sum(wmat * O) / sum(wmat * E) else NA_real_

  per_cls <- setNames(lapply(1:3, function(k) {
    tp <- sum(r == k & a == k); fp <- sum(r != k & a == k); fn <- sum(r == k & a != k)
    list(
      recall = round(if ((tp + fn) > 0) tp / (tp + fn) else NA_real_, 4),
      precision = round(if ((tp + fp) > 0) tp / (tp + fp) else NA_real_, 4),
      jaccard = round(if ((tp + fp + fn) > 0) tp / (tp + fp + fn) else NA_real_, 4)
    )
  }), paste0("Class_", 1:3))

  list(
    n_compared_masked = mask_n(n),
    overall_agreement_pct = round(100.0 * po, 2),
    unweighted_kappa = round(kap, 4),
    quadratic_weighted_kappa = round(qkap, 4),
    adjusted_rand_index = round(exact_ari(r, a), 4),
    per_class_metrics = per_cls
  )
}

ent_avepp <- function(a_df) {
  P <- as.matrix(a_df[, c("traj_prob_c1", "traj_prob_c2", "traj_prob_c3")])
  ent <- 1.0 + sum(P * log(pmax(P, 1e-12))) / (nrow(P) * log(3))
  av <- vapply(1:3, function(k) { idx <- which(a_df$traj_class == k); if (length(idx)) mean(P[idx, k]) else NA_real_ }, numeric(1))
  list(
    n_scored_masked = mask_n(nrow(a_df)),
    relative_entropy = round(ent, 4),
    min_avepp = round(min(av, na.rm = TRUE), 4),
    class_pct = setNames(as.list(round(100.0 * vapply(1:3, function(k) mean(a_df$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3))
  )
}

eval_ablation_cohort <- function(coh_c, lng_c, lbl) {
  a4 <- score_panel_generic(lng_c, mod_4m)
  a3 <- score_panel_generic(lng_c, mod_3m)
  a2 <- score_panel_generic(lng_c, mod_2m)
  a1 <- score_panel_generic(lng_c, mod_1m)
  stopifnot(nrow(a4) == nrow(a3), nrow(a4) == nrow(a2), nrow(a4) == nrow(a1))

  mods <- list(m4_full = a4, m3_no_fb = a3, m2_scr_uo = a2, m1_scr_only = a1)
  out_arms <- list()
  for (nm in names(mods)) {
    am <- mods[[nm]]
    jj <- coh_c %>%
      select(-any_of(c("traj_class"))) %>%
      inner_join(am %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
    ref_j <- a4 %>% inner_join(am %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
    lm_j <- jj[jj$v3_lm72_at_risk == 1L, , drop = FALSE]
    c1_cif <- cif_at_600(lm_j$v3_lm72_tm_dual[lm_j$alt_cls == 1L], lm_j$v3_lm72_st_dual[lm_j$alt_cls == 1L])
    c3_cif <- cif_at_600(lm_j$v3_lm72_tm_dual[lm_j$alt_cls == 3L], lm_j$v3_lm72_st_dual[lm_j$alt_cls == 3L])
    out_arms[[nm]] <- list(
      fit_quality = ent_avepp(am),
      agreement_vs_4marker = eval_agreement_all(ref_j$traj_class, ref_j$alt_cls),
      lm72_7cov_fine_gray = fit_fg_7cov(lm_j, cls_col = "alt_cls"),
      lm72_cif_c1_pct = round(100.0 * c1_cif, 2),
      lm72_cif_c3_pct = round(100.0 * c3_cif, 2),
      lm72_ard_c3_vs_c1_pct_pts = round(100.0 * (c3_cif - c1_cif), 2)
    )
  }
  list(cohort = lbl, common_evaluable_n_masked = mask_n(nrow(a4)), arms = out_arms)
}

ablation_m <- eval_ablation_cohort(m_coh_c, m_lng_c, "MIMIC-IV")
ablation_e <- eval_ablation_cohort(e_coh_c, e_lng_c, "eICU-CRD")

# ==============================================================================
# PART 3A: eICU Local Refit Diagnostics (excl. 0-72h KRT, multi-start >=15)
# ==============================================================================
log_ts(sprintf("PART 3A: Running eICU local multlcmm refit diagnostics (excl. <=72h KRT, %d random starts)...", N_STARTS))
e_nokrt_ids <- e_coh$cohort_stay_id[is.na(e_coh$v3_acute_krt_onset_hr) | e_coh$v3_acute_krt_onset_hr > 72.0]
e_lng_nk <- e_lng[e_lng$cohort_stay_id %in% e_nokrt_ids, , drop = FALSE]
e_prep_nk <- preprocess_longitudinal_panel(e_lng_nk, frozen_params = NULL)
e_std_nk <- e_prep_nk$data
oc4_std <- c("y_scr", "y_uo", "y_fb", "y_map")
e_std_nk <- e_std_nk[rowSums(!is.na(e_std_nk[, oc4_std, drop = FALSE])) > 0L, , drop = FALSE]
nk_ids <- sort(unique(e_std_nk$cohort_stay_id))
e_std_nk$subj_int <- match(e_std_nk$cohort_stay_id, nk_ids)

fml4 <- y_scr + y_uo + y_fb + y_map ~ time_12h + I(time_12h^2)
e_m1 <- lcmm::multlcmm(fixed = fml4, random = ~ 1, subject = "subj_int", ng = 1,
                       link = rep("linear", 4), data = e_std_nk, maxiter = MAXITER, nproc = 1, verbose = FALSE)
# Run N_STARTS random initializations in parallel via POSIX fork (zero PSOCK sockets!)
# Note: `B = random(e_m1)` MUST be written without `lcmm::` prefix because multlcmm parses the AST symbol `random`.
starts_list <- mclapply(seq_len(N_STARTS), function(s) {
  set.seed(SEED + 600L + s)
  tryCatch({
    if (s == 1L) {
      multlcmm(fixed = fml4, mixture = ~ time_12h + I(time_12h^2), random = ~ 1,
               subject = "subj_int", ng = 3, link = rep("linear", 4),
               B = e_m1, data = e_std_nk, maxiter = 30, nproc = 1, verbose = FALSE)
    } else {
      multlcmm(fixed = fml4, mixture = ~ time_12h + I(time_12h^2), random = ~ 1,
               subject = "subj_int", ng = 3, link = rep("linear", 4),
               B = random(e_m1), data = e_std_nk, maxiter = 30, nproc = 1, verbose = FALSE)
    }
  }, error = function(e) NULL)
}, mc.cores = CORES)
starts_ok <- Filter(function(x) {
  !is.null(x) && is.list(x) && is.finite(x$loglik) && !is.null(x$pprob) &&
    nrow(x$pprob) > 0L && all(!is.na(x$pprob$class))
}, starts_list)
if (length(starts_ok) == 0L) stop("All eICU local refit random starts failed.")
lls <- vapply(starts_ok, function(x) as.numeric(x$loglik), numeric(1))
convs_s <- vapply(starts_ok, function(x) as.integer(x$conv), integer(1))
best_start <- starts_ok[[which.max(lls)]]
log_ts(sprintf("  eICU multi-start: %d/%d valid, best short loglik=%.2f (conv=%d) — polishing to maxiter=%d...",
               length(starts_ok), N_STARTS, max(lls), best_start$conv, MAXITER))
e_m3_pol <- tryCatch(
  multlcmm(fixed = fml4, mixture = ~ time_12h + I(time_12h^2), random = ~ 1,
           subject = "subj_int", ng = 3, link = rep("linear", 4),
           B = best_start$best, data = e_std_nk, maxiter = MAXITER, nproc = 1, verbose = FALSE),
  error = function(e) NULL
)
e_m3_final <- if (!is.null(e_m3_pol) && is.finite(e_m3_pol$loglik) && !is.null(e_m3_pol$pprob) &&
                  nrow(e_m3_pol$pprob) > 0L && all(!is.na(e_m3_pol$pprob$class)) &&
                  e_m3_pol$loglik >= best_start$loglik - 1e-4) e_m3_pol else best_start

pp_loc <- e_m3_final$pprob
pp_loc$cohort_stay_id <- nk_ids[as.integer(pp_loc$subj_int)]
# Compare local refit against frozen 3-class MIMIC assignment (identical to e_coh$traj_class in real mode; strictly 1..3 in mock too)
e_frz3 <- score_panel_generic(e_lng_nk, mod_4m) %>% select(cohort_stay_id, frozen_c3 = traj_class)
e_loc_join <- e_coh %>%
  filter(cohort_stay_id %in% nk_ids) %>%
  inner_join(e_frz3, by = "cohort_stay_id") %>%
  inner_join(pp_loc %>% select(cohort_stay_id, local_cls = class, prob1, prob2, prob3), by = "cohort_stay_id")
stopifnot(nrow(e_loc_join) > 0L)

# Check all 3! = 6 label permutations for best agreement with frozen MIMIC classes
perms6 <- list(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
perm_agrees <- vapply(perms6, function(p) {
  mapped <- p[as.integer(e_loc_join$local_cls)]
  mean(mapped == e_loc_join$frozen_c3, na.rm = TRUE)
}, numeric(1))
best_pi <- which.max(perm_agrees)
if (length(best_pi) == 0L) best_pi <- 1L
best_perm <- perms6[[best_pi]]
e_loc_join$local_cls_aligned <- best_perm[as.integer(e_loc_join$local_cls)]

# Raw trajectories & missingness by aligned local class
e_lng_loc <- e_lng_nk %>% inner_join(e_loc_join %>% select(cohort_stay_id, local_cls_aligned), by = "cohort_stay_id")
loc_raw_traj <- setNames(lapply(1:3, function(k) {
  dk <- e_lng_loc[e_lng_loc$local_cls_aligned == k, , drop = FALSE]
  list(
    n_patients_masked = mask_n(sum(e_loc_join$local_cls_aligned == k)),
    pct_of_cohort = round(100.0 * mean(e_loc_join$local_cls_aligned == k), 2),
    marker_missingness_pct = list(
      scr = round(100.0 * mean(is.na(dk$scr_mg_dl)), 2),
      urine = round(100.0 * mean(is.na(dk$urine_output_ml)), 2),
      net_fb = round(100.0 * mean(is.na(dk$net_fluid_balance_ml)), 2),
      map = round(100.0 * mean(is.na(dk$map_mmhg)), 2)
    ),
    windows = lapply(0:5, function(w) {
      dw <- dk[dk$window_idx == w, , drop = FALSE]
      list(
        window_idx = w,
        scr_mg_dl = med_iqr_masked(dw$scr_mg_dl, 2),
        urine_ml_12h = med_iqr_masked(dw$urine_output_ml, 0),
        net_fb_ml_12h = med_iqr_masked(dw$net_fluid_balance_ml, 0),
        map_mmhg = med_iqr_masked(dw$map_mmhg, 1)
      )
    })
  )
}), paste0("Local_Aligned_Class_", 1:3))

eicu_local_refit_diag <- list(
  n_eicu_excl_early_krt_masked = mask_n(nrow(e_loc_join)),
  n_random_starts_requested = N_STARTS,
  n_random_starts_valid = length(starts_ok),
  n_random_starts_conv1_at_short_run = sum(convs_s == 1L),
  best_short_run_loglik = round(max(lls), 2),
  final_conv_code = as.integer(e_m3_final$conv),
  converged_strict = identical(as.integer(e_m3_final$conv), 1L),
  n_iter = as.integer(e_m3_final$niter),
  loglik = round(as.numeric(e_m3_final$loglik), 2),
  bic = round(as.numeric(e_m3_final$BIC), 2),
  all_6_permutation_agreements_pct = round(100.0 * perm_agrees, 2),
  best_permutation_mapping = as.list(best_perm),
  best_overall_agreement_pct = round(100.0 * max(perm_agrees), 2),
  adjusted_rand_index_vs_frozen = round(exact_ari(e_loc_join$frozen_c3, e_loc_join$local_cls), 4),
  aligned_agreement_metrics = eval_agreement_all(e_loc_join$frozen_c3, e_loc_join$local_cls_aligned),
  local_classes_raw_trajectories_and_missingness = loc_raw_traj
)

# ==============================================================================
# PART 3B: eICU Positive Fluid-Intake (>0 mL) Hospital 3-Strata Analysis
# ==============================================================================
log_ts("PART 3B: Running eICU positive fluid-intake (>0 mL) 3-strata hospital analysis...")
e_coh$pos_in_stratum <- ifelse(is.na(e_coh$pos_intake_cov) | e_coh$pos_intake_cov <= 0.0, "0pct",
                        ifelse(e_coh$pos_intake_cov < 0.50, "gt0_lt50pct", "ge50pct"))

pos_intake_strata <- setNames(lapply(c("0pct", "gt0_lt50pct", "ge50pct"), function(st_lbl) {
  sub_all <- e_coh[e_coh$pos_in_stratum == st_lbl, , drop = FALSE]
  sub_lm  <- sub_all[sub_all$v3_lm72_at_risk == 1L, , drop = FALSE]
  n_h <- length(unique(sub_all$hospitalid[!is.na(sub_all$hospitalid)]))
  list(
    n_hospitals_masked = mask_n(n_h),
    n_patients_masked = mask_n(nrow(sub_all)),
    class_pct = if (nrow(sub_all) >= SMALL_CELL) setNames(as.list(round(100.0 * vapply(1:3, function(k) mean(sub_all$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)) else NULL,
    lm72_7cov_fine_gray = fit_fg_7cov(sub_lm, cls_col = "traj_class")
  )
}), c("intake_0pct", "intake_gt0_to_lt50pct", "intake_ge50pct"))

# ==============================================================================
# PART 3C: Class 2 Paired First-to-Last Pre-KRT SCr Change
# ==============================================================================
log_ts("PART 3C: Computing Class 2 paired first-to-last pre-KRT SCr change...")
calc_class2_paired <- function(coh_d, lng_d, lbl) {
  c2 <- coh_d[coh_d$traj_class == 2L, c("cohort_stay_id", "v3_acute_krt_onset_hr"), drop = FALSE]
  l2 <- lng_d %>%
    inner_join(c2, by = "cohort_stay_id") %>%
    filter(is.na(v3_acute_krt_onset_hr) | ((window_idx + 1L) * 12.0 <= v3_acute_krt_onset_hr))

  n_c2 <- nrow(c2)
  win_miss <- setNames(lapply(0:5, function(w) {
    obs_ids <- unique(l2$cohort_stay_id[l2$window_idx == w & is.finite(l2$scr_mg_dl)])
    list(n_observed_masked = mask_n(length(obs_ids)), missing_pct = round(100.0 * (1.0 - length(obs_ids) / max(1L, n_c2)), 2))
  }), paste0("w", 0:5))

  # Paired set 1: strict w0 AND w5 observed pre-KRT
  w0_df <- l2 %>% filter(window_idx == 0L & is.finite(scr_mg_dl)) %>% select(cohort_stay_id, scr_w0 = scr_mg_dl)
  w5_df <- l2 %>% filter(window_idx == 5L & is.finite(scr_mg_dl)) %>% select(cohort_stay_id, scr_w5 = scr_mg_dl)
  p_05 <- inner_join(w0_df, w5_df, by = "cohort_stay_id") %>% mutate(diff = scr_w5 - scr_w0)

  # Paired set 2: w0 AND last observed pre-KRT window (w >= 1)
  wlast_df <- l2 %>% filter(window_idx >= 1L & is.finite(scr_mg_dl)) %>%
    arrange(cohort_stay_id, window_idx) %>% group_by(cohort_stay_id) %>%
    summarise(scr_last = last(scr_mg_dl), last_win = last(window_idx), .groups = "drop")
  p_0L <- inner_join(w0_df, wlast_df, by = "cohort_stay_id") %>% mutate(diff = scr_last - scr_w0)

  summ_pair <- function(pdf, c_first, c_last) {
    n_p <- nrow(pdf)
    wp <- if (n_p >= 6L) tryCatch(signif(suppressWarnings(wilcox.test(pdf[[c_last]], pdf[[c_first]], paired = TRUE))$p.value, 4), error = function(e) NULL) else NULL
    list(
      n_paired_masked = mask_n(n_p),
      first_scr_mg_dl = med_iqr_masked(pdf[[c_first]], 2),
      last_scr_mg_dl = med_iqr_masked(pdf[[c_last]], 2),
      paired_diff_last_minus_first = med_iqr_masked(pdf$diff, 2),
      pct_declining = if (n_p >= SMALL_CELL) round(100.0 * mean(pdf$diff < 0.0), 2) else NULL,
      wilcoxon_signed_rank_p = wp
    )
  }

  list(
    cohort = lbl,
    n_class2_total_masked = mask_n(n_c2),
    pre_krt_scr_missingness_by_window = win_miss,
    paired_w0_to_w5_strict = summ_pair(p_05, "scr_w0", "scr_w5"),
    paired_w0_to_last_pre_krt_window = summ_pair(p_0L, "scr_w0", "scr_last")
  )
}

c2_paired_m <- calc_class2_paired(m_coh, m_lng, "MIMIC-IV")
c2_paired_e <- calc_class2_paired(e_coh, e_lng, "eICU-CRD")

# ==============================================================================
# PART 3D: US CVP Monitoring Selection Bias Audit
# ==============================================================================
log_ts("PART 3D: Running US CVP monitoring selection bias audit...")
audit_cvp_bias <- function(coh_d, lbl) {
  d <- coh_d %>% mutate(cvp_mon = as.integer(cvp_monitored_72h_flag == 1))
  m1 <- d[d$cvp_mon == 1L, , drop = FALSE]
  m0 <- d[d$cvp_mon == 0L, , drop = FALSE]
  grp_summ <- function(g) {
    lm <- g[g$v3_lm72_at_risk == 1L, , drop = FALSE]
    list(
      n_masked = mask_n(nrow(g)),
      pct_of_cohort = round(100.0 * nrow(g) / max(1L, nrow(d)), 2),
      age_yr = med_iqr_masked(g$age_years, 1),
      male_pct = pct_safe(sum(g$gender_male == 1), nrow(g)),
      ckd_pct = pct_safe(sum(g$baseline_ckd_flag == 1), nrow(g)),
      cardiogenic_shock_pct = pct_safe(sum(g$has_cardiogenic_shock == 1), nrow(g)),
      baseline_scr_mg_dl = med_iqr_masked(g$baseline_scr_mg_dl, 2),
      non_renal_sofa_w0 = med_iqr_masked(g$non_renal_sofa_w0, 1),
      baseline_lactate_mmol_l = med_iqr_masked(g$baseline_lactate_mmol_l, 2),
      class_pct = if (nrow(g) >= SMALL_CELL) setNames(as.list(round(100.0 * vapply(1:3, function(k) mean(g$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)) else NULL,
      lm72_n_masked = mask_n(nrow(lm)),
      lm72_krt28_events_masked = mask_n(sum(lm$v3_lm72_st_dual == 1L)),
      lm72_krt28_pct = pct_safe(sum(lm$v3_lm72_st_dual == 1L), nrow(lm)),
      death_in_hosp_28d_pct = pct_safe(sum(g$v3_death_in_hosp_28d == 1L), nrow(g))
    )
  }
  w_p <- function(col) {
    x1 <- m1[[col]][is.finite(m1[[col]])]; x0 <- m0[[col]][is.finite(m0[[col]])]
    if (length(x1) < 5L || length(x0) < 5L) return(NULL)
    signif(suppressWarnings(wilcox.test(x1, x0))$p.value, 4)
  }
  c_p <- function(col) {
    tab <- table(d$cvp_mon, d[[col]])
    if (nrow(tab) < 2L || ncol(tab) < 2L) return(NULL)
    signif(suppressWarnings(chisq.test(tab))$p.value, 4)
  }
  list(
    cohort = lbl,
    cvp_monitored = grp_summ(m1),
    cvp_unmonitored = grp_summ(m0),
    comparison_p_values = list(
      age_wilcox_p = w_p("age_years"),
      non_renal_sofa_w0_wilcox_p = w_p("non_renal_sofa_w0"),
      baseline_scr_wilcox_p = w_p("baseline_scr_mg_dl"),
      cardiogenic_shock_chisq_p = c_p("has_cardiogenic_shock"),
      traj_class_chisq_p = c_p("traj_class"),
      death_28d_chisq_p = c_p("v3_death_in_hosp_28d")
    )
  )
}

cvp_bias_m <- audit_cvp_bias(m_coh, "MIMIC-IV")
cvp_bias_e <- audit_cvp_bias(e_coh, "eICU-CRD")

# --- Save Final Aggregate JSON ---
payload <- list(
  audit_id = "v3_02_kdigo72_stratified_and_ablation",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  privacy_guard = list(
    individual_rows_exported = FALSE,
    extrema_excluded = TRUE,
    small_cell_threshold = SMALL_CELL
  ),
  part1_within_kdigo72_stratification = list(
    mimic_iv = kdigo72_m,
    eicu_crd = kdigo72_e,
    exploratory_post_hoc_72h_sequential_increments = list(
      mimic_iv = seq_m,
      eicu_crd = seq_e
    )
  ),
  part2_common_sample_1_to_4_marker_ablation = list(
    frozen_ablation_rds = ablation_rds_path,
    mimic_iv = ablation_m,
    eicu_crd = ablation_e
  ),
  part3_mechanism_audits = list(
    eicu_local_refit_diagnostics = eicu_local_refit_diag,
    eicu_positive_intake_3strata = pos_intake_strata,
    class2_paired_pre_krt_scr_change = list(mimic_iv = c2_paired_m, eicu_crd = c2_paired_e),
    us_cvp_monitoring_selection_bias = list(mimic_iv = cvp_bias_m, eicu_crd = cvp_bias_e)
  )
)

assert_no_forbidden_keys(payload)
out_path <- file.path(OUTDIR, "v3_02_kdigo72_and_ablation.json")
write_json(payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")
log_ts(sprintf("Completed v3_02 in %.1fs -> %s", payload$elapsed_sec, out_path))
