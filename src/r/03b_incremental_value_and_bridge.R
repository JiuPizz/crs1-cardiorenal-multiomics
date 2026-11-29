#!/usr/bin/env Rscript
# ==============================================================================
# CRS-1 Incremental Prognostic Value (48h & 72h Landmarks), Early 24h/48h
# Class 3 Prediction, & Strictly Time-Aligned Acetazolamide + Loop Diuretic Bridge
# Script: src/r/03b_incremental_value_and_bridge.R
#
# Methodological Upgrades (Round-2 Peer Review):
#   1. Explicit distinction between Harrell's cause-specific C-index and
#      Wolbers-2009 / Uno Fine-Gray IPCW competing-risk subdistribution C-index.
#   2. Per-1,000-patient DCA net benefit difference + 95% Bootstrap CI at
#      5%, 10%, and 15% clinical risk thresholds across 48h and 72h Landmarks.
#   3. Direct 48h Landmark clinical outcome validation (Post-48h new-onset CRRT
#      and MAKE-28) comparing 0-48h predicted Class 3 probability against
#      48h KDIGO stage alone and a 9-variable 48h clinical benchmark model.
#   4. Strictly time-aligned ("phenotype locked BEFORE drug initiation")
#      Acetazolamide + Loop Diuretic vs Loop Diuretic Alone bridge across:
#        - Design 1 (Primary): 24h Pre-Treatment Locked Phenotype Landmark
#        - Design 2 (Co-primary): 48h Pre-Treatment Locked Phenotype Landmark
#        - Design 3 (Sensitivity): 72h Completed-Trajectory Post-72h New-Initiators
#      adjusting for pre-treatment serum bicarbonate, pH, cumulative loop dose,
#      prior urine output, last SCr, mechanical ventilation, non-renal SOFA,
#      age, sex, and CKD, with dual renal safety endpoints (SCr rise >= 0.3 mg/dL
#      and post-landmark new-onset CRRT) alongside MAKE-28.
#
# Strict PhysioNet DUA Compliance (GEMINI.md):
#   - Zero individual patient rows, IDs, timestamps, or extrema (min/max) exported.
#   - Small cell counts (1-9) strictly masked as `<10`.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(grf)
  library(sandwich)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
})

read_pq <- function(path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(path))
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(path))
  } else {
    stop("Either `nanoparquet` or `arrow` R package is required.")
  }
}

mask_small_cell <- function(n, threshold = 10L) {
  n_int <- as.integer(round(n))
  ifelse(n_int > 0L & n_int < threshold, paste0("<", threshold), as.character(n_int))
}

fmt_med_iqr <- function(x, threshold = 10L) {
  xc <- x[is.finite(x)]
  if (length(xc) < threshold) return("Suppressed (<10)")
  qs <- quantile(xc, probs = c(0.25, 0.50, 0.75), names = FALSE)
  sprintf("%.1f [%.1f, %.1f]", qs[2], qs[1], qs[3])
}

assert_no_forbidden_keys <- function(obj) {
  forbidden <- c(
    "min", "max", "minimum", "maximum",
    "subject_id", "hadm_id", "stay_id", "cohort_stay_id",
    "patientunitstayid", "uniquepid", "hospitalid"
  )
  walk_node <- function(x) {
    if (is.list(x)) {
      nms <- names(x)
      if (!is.null(nms)) {
        bad <- intersect(nms, forbidden)
        if (length(bad) > 0L) {
          stop(sprintf("Privacy guard blocked forbidden keys: %s", paste(bad, collapse = ", ")))
        }
      }
      for (el in x) walk_node(el)
    }
  }
  walk_node(obj)
}

parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    mode = "mock",
    processed_root = "data/processed",
    aggregates_dir = "outputs/aggregates",
    seed = 20261127L,
    bootstrap = 200L,
    threads = 1L,
    num_trees = 1000L
  )
  i <- 1L
  while (i <= length(args)) {
    k <- args[i]
    v <- if (i < length(args)) args[i + 1L] else ""
    if (k == "--mode") { cfg$mode <- tolower(trimws(v)); i <- i + 2L }
    else if (k == "--processed-root") { cfg$processed_root <- v; i <- i + 2L }
    else if (k == "--aggregates-dir") { cfg$aggregates_dir <- v; i <- i + 2L }
    else if (k == "--seed") { cfg$seed <- as.integer(v); i <- i + 2L }
    else if (k == "--bootstrap") { cfg$bootstrap <- max(20L, as.integer(v)); i <- i + 2L }
    else if (k == "--threads") { cfg$threads <- max(1L, as.integer(v)); i <- i + 2L }
    else if (k == "--num-trees") { cfg$num_trees <- max(200L, as.integer(v)); i <- i + 2L }
    else stop(sprintf("Unknown CLI argument: %s", k))
  }
  cfg
}

# ------------------------------------------------------------------------------
# Statistical Primitives: AUROC, AUPRC, Harrell & Uno/FG IPCW C-index, cNRI, IDI, DCA
# ------------------------------------------------------------------------------
calc_auroc <- function(y, score) {
  ok <- is.finite(y) & is.finite(score)
  y <- as.integer(y[ok]); score <- as.numeric(score[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 1L || n0 < 1L) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[y == 1L]) - n1 * (n1 + 1.0) / 2.0) / (as.numeric(n1) * as.numeric(n0))
}

calc_auprc <- function(y, score) {
  ok <- is.finite(y) & is.finite(score)
  y <- as.integer(y[ok]); score <- as.numeric(score[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 1L || n0 < 1L) return(NA_real_)
  ord <- order(score, decreasing = TRUE)
  yo <- y[ord]
  tp <- cumsum(yo == 1L)
  fp <- cumsum(yo == 0L)
  prec <- tp / (tp + fp)
  sum(prec[yo == 1L]) / n1
}

# Cause-specific Harrell's C-index (competing deaths treated as censored at death time)
calc_harrell_cindex <- function(time_vec, fstatus_vec, lp_vec) {
  ok <- is.finite(time_vec) & is.finite(fstatus_vec) & is.finite(lp_vec)
  tm <- as.numeric(time_vec[ok])
  ev <- as.integer(fstatus_vec[ok] == 1L)
  lp <- as.numeric(lp_vec[ok])
  if (sum(ev) < 2L) return(NA_real_)
  cc <- tryCatch(survival::concordance(survival::Surv(tm, ev) ~ I(-lp)), error = function(e) NULL)
  if (is.null(cc)) calc_auroc(ev, lp) else as.numeric(cc$concordance)
}

# Wolbers et al. (Biostatistics 2009) / Uno IPCW Competing-Risk Subdistribution C-index
calc_uno_fg_ipcw_cindex <- function(time_vec, fstatus_vec, lp_vec, tau = 672.0) {
  ok <- is.finite(time_vec) & is.finite(fstatus_vec) & is.finite(lp_vec)
  tm <- as.numeric(time_vec[ok])
  st <- as.integer(fstatus_vec[ok])
  lp <- as.numeric(lp_vec[ok])
  ev_idx <- which(st == 1L & tm <= tau)
  if (length(ev_idx) < 2L) return(calc_harrell_cindex(tm, st, lp))

  # Kaplan-Meier censoring survival G(t-) where administrative/discharge censoring is `st == 0L`
  cens_ind <- as.integer(st == 0L)
  sf_g <- tryCatch(survival::survfit(survival::Surv(tm, cens_ind) ~ 1), error = function(e) NULL)
  if (is.null(sf_g) || length(sf_g$time) == 0L) {
    g_minus <- rep(1.0, length(tm))
  } else {
    # Left-continuous G(t-): survival strictly prior to t
    g_step <- stats::stepfun(sf_g$time, c(1.0, sf_g$surv), right = TRUE)
    g_minus <- pmax(0.05, as.numeric(g_step(tm - 1e-7)))
  }

  num_sum <- 0.0
  den_sum <- 0.0
  for (i in ev_idx) {
    ti <- tm[i]
    gi <- g_minus[i]
    lpi <- lp[i]
    # Risk-set component 1: event-free past ti (or censored at ti) -> weight 1 / G(ti-)^2
    m1 <- (tm > ti) | (tm == ti & st == 0L)
    # Risk-set component 2: prior competing death (st == 2 & tm <= ti) -> weight 1 / (G(ti-) * G(tj-))
    m2 <- (st == 2L) & (tm <= ti)
    m <- m1 | m2
    m[i] <- FALSE
    if (!any(m)) next
    w <- numeric(length(tm))
    w[m1] <- 1.0 / (gi * gi)
    w[m2] <- 1.0 / (gi * g_minus[m2])
    w[i] <- 0.0
    wm <- w[m]
    lpm <- lp[m]
    den_sum <- den_sum + sum(wm)
    num_sum <- num_sum + sum(wm[lpi > lpm]) + 0.5 * sum(wm[lpi == lpm])
  }
  if (den_sum <= 1e-12) return(calc_harrell_cindex(tm, st, lp))
  num_sum / den_sum
}

interp_roc_prc_grid <- function(y, score, cohort_lbl, horizon_lbl, model_lbl) {
  ok <- is.finite(y) & is.finite(score)
  y <- as.integer(y[ok]); score <- as.numeric(score[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  grid <- seq(0.0, 1.0, by = 0.02)
  if (n1 < 2L || n0 < 2L) return(data.frame())
  ord <- order(score, decreasing = TRUE)
  yo <- y[ord]
  tp <- c(0, cumsum(yo == 1L))
  fp <- c(0, cumsum(yo == 0L))
  tpr <- tp / n1
  fpr <- fp / n0
  prec <- c(1.0, tp[-1L] / pmax(1, tp[-1L] + fp[-1L]))
  rec <- tpr

  roc_tpr <- approx(x = fpr, y = tpr, xout = grid, ties = max, rule = 2)$y
  pr_prec <- approx(x = rec, y = prec, xout = grid, ties = max, rule = 2)$y
  data.frame(
    cohort = cohort_lbl,
    feature_window = horizon_lbl,
    classifier = model_lbl,
    grid_x = round(grid, 3),
    roc_tpr = round(pmin(1.0, pmax(0.0, roc_tpr)), 4),
    pr_precision = round(pmin(1.0, pmax(0.0, pr_prec)), 4),
    class3_prevalence = round(n1 / (n1 + n0), 4),
    stringsAsFactors = FALSE
  )
}

calc_cnri_idi <- function(y, p0, p1) {
  ok <- is.finite(y) & is.finite(p0) & is.finite(p1)
  y <- as.integer(y[ok]); p0 <- p0[ok]; p1 <- p1[ok]
  ev <- (y == 1L); ne <- (y == 0L)
  if (sum(ev) < 2L || sum(ne) < 2L) return(list(cnri = NA_real_, idi = NA_real_))
  diff_p <- p1 - p0
  nri_ev <- mean(diff_p[ev] > 1e-10) - mean(diff_p[ev] < -1e-10)
  nri_ne <- mean(diff_p[ne] < -1e-10) - mean(diff_p[ne] > 1e-10)
  cnri <- nri_ev + nri_ne
  idi <- (mean(p1[ev]) - mean(p1[ne])) - (mean(p0[ev]) - mean(p0[ne]))
  list(cnri = cnri, idi = idi)
}

calc_dca_grid <- function(y, p_ref, p_enh, thresholds, cohort_lbl, endpoint_code, endpoint_lbl) {
  ok <- is.finite(y) & is.finite(p_ref) & is.finite(p_enh)
  y <- as.integer(y[ok]); p_ref <- p_ref[ok]; p_enh <- p_enh[ok]
  prev <- mean(y == 1L)
  rows <- lapply(thresholds, function(pt) {
    w_odds <- pt / max(1e-6, 1.0 - pt)
    nb_all <- prev - (1.0 - prev) * w_odds
    nb_ref <- mean(y == 1L & p_ref >= pt) - mean(y == 0L & p_ref >= pt) * w_odds
    nb_enh <- mean(y == 1L & p_enh >= pt) - mean(y == 0L & p_enh >= pt) * w_odds
    data.frame(
      cohort = cohort_lbl,
      endpoint_code = endpoint_code,
      endpoint_label = endpoint_lbl,
      threshold_prob = round(pt, 4),
      prevalence = round(prev, 4),
      nb_treat_none = 0.0,
      nb_treat_all = round(nb_all, 5),
      nb_clinical_ref = round(nb_ref, 5),
      nb_plus_trajectory = round(nb_enh, 5),
      delta_nb_trajectory = round(nb_enh - nb_ref, 5),
      nb_clinical_ref_per_1000 = round(1000.0 * nb_ref, 2),
      nb_plus_trajectory_per_1000 = round(1000.0 * nb_enh, 2),
      delta_nb_per_1000 = round(1000.0 * (nb_enh - nb_ref), 2),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

calc_dca_thresholds_boot_per1000 <- function(
  y, p_ref, p_enh, key_thresholds, landmark_lbl, model_comparison_lbl,
  cohort_lbl, endpoint_code, endpoint_lbl, B, seed_b
) {
  ok <- is.finite(y) & is.finite(p_ref) & is.finite(p_enh)
  y <- as.integer(y[ok]); p_ref <- p_ref[ok]; p_enh <- p_enh[ok]
  n <- length(y)
  prev <- mean(y == 1L)

  nb_pair <- function(yv, r0, r1, pt) {
    w <- pt / max(1e-6, 1.0 - pt)
    n0 <- 1000.0 * (mean(yv == 1L & r0 >= pt) - mean(yv == 0L & r0 >= pt) * w)
    n1 <- 1000.0 * (mean(yv == 1L & r1 >= pt) - mean(yv == 0L & r1 >= pt) * w)
    c(n0, n1, n1 - n0)
  }

  set.seed(seed_b)
  boot_d <- matrix(NA_real_, nrow = B, ncol = length(key_thresholds))
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    yb <- y[idx]; r0b <- p_ref[idx]; r1b <- p_enh[idx]
    for (j in seq_along(key_thresholds)) {
      boot_d[b, j] <- nb_pair(yb, r0b, r1b, key_thresholds[j])[3]
    }
  }

  rows <- lapply(seq_along(key_thresholds), function(j) {
    pt <- key_thresholds[j]
    est <- nb_pair(y, p_ref, p_enh, pt)
    vb <- boot_d[, j]
    vb <- vb[is.finite(vb)]
    ci <- if (length(vb) >= 10L) quantile(vb, c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
    se <- if (length(vb) >= 10L) sd(vb) else NA_real_
    pv <- if (is.finite(se) && se > 1e-12) 2.0 * pnorm(-abs(est[3] / se)) else 1.0
    data.frame(
      landmark_horizon = landmark_lbl,
      model_comparison = model_comparison_lbl,
      cohort = cohort_lbl,
      endpoint_code = endpoint_code,
      endpoint_label = endpoint_lbl,
      threshold_prob = round(pt, 2),
      threshold_pct = as.integer(round(pt * 100)),
      prevalence_pct = round(100.0 * prev, 2),
      nb_ref_per_1000 = round(est[1], 2),
      nb_enh_per_1000 = round(est[2], 2),
      delta_nb_per_1000 = round(est[3], 2),
      delta_nb_per_1000_ci_lower95 = round(ci[1], 2),
      delta_nb_per_1000_ci_upper95 = round(ci[2], 2),
      delta_nb_p_value = round(pv, 6),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

boot_inc_metrics_dual <- function(y_bin, c_uno_fn0, c_uno_fn1, c_har_fn0, c_har_fn1, p0, p1, B, seed_b) {
  n <- length(y_bin)
  mat <- matrix(NA_real_, nrow = B, ncol = 4L)
  set.seed(seed_b)
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    if (sum(y_bin[idx] == 1L) < 2L || sum(y_bin[idx] == 0L) < 2L) next
    cu0 <- c_uno_fn0(idx); cu1 <- c_uno_fn1(idx)
    ch0 <- if (!is.null(c_har_fn0)) c_har_fn0(idx) else NA_real_
    ch1 <- if (!is.null(c_har_fn1)) c_har_fn1(idx) else NA_real_
    ni_b <- calc_cnri_idi(y_bin[idx], p0[idx], p1[idx])
    mat[b, ] <- c(cu1 - cu0, ch1 - ch0, ni_b$cnri, ni_b$idi)
  }
  q_p <- function(col_v, pt_est) {
    v <- col_v[is.finite(col_v)]
    if (length(v) < 10L || !is.finite(pt_est)) return(list(lo = NA_real_, hi = NA_real_, p = NA_real_))
    se <- sd(v)
    ci <- quantile(v, probs = c(0.025, 0.975), names = FALSE)
    pv <- if (se > 1e-12) 2.0 * pnorm(-abs(pt_est / se)) else 1.0
    list(lo = ci[1], hi = ci[2], p = pv)
  }
  list(dc_uno_b = mat[, 1], dc_har_b = mat[, 2], cnri_b = mat[, 3], idi_b = mat[, 4], q_p = q_p)
}

# ------------------------------------------------------------------------------
# Part 1: 72h Landmark Incremental Prognostic Value (MIMIC Train -> eICU Frozen)
# ------------------------------------------------------------------------------
prepare_72h_landmark_features <- function(df, frozen_meds = NULL) {
  disch_hr <- as.numeric(df$hosp_disch_hr_from_icu)
  ih_death_hr <- as.numeric(df$in_hosp_death_hr_from_icu)
  crrt_hr <- as.numeric(df$crrt_onset_hr)

  keep <- (!is.na(disch_hr) & disch_hr > 72.0) &
    (is.na(ih_death_hr) | ih_death_hr > 72.0) &
    (is.na(crrt_hr) | crrt_hr > 72.0) &
    !is.na(df$traj_class)
  sub <- df[keep, , drop = FALSE]

  scr_last_raw <- if ("scr_72h_last_mg_dl" %in% names(sub)) as.numeric(sub$scr_72h_last_mg_dl) else as.numeric(sub$scr_w5_mg_dl)
  scr_last_raw <- ifelse(is.na(scr_last_raw), as.numeric(sub$scr_w5_mg_dl), scr_last_raw)
  base_scr <- as.numeric(sub$baseline_scr_mg_dl)

  if (is.null(frozen_meds)) {
    frozen_meds <- list(
      base_scr = median(base_scr, na.rm = TRUE),
      scr_last = median(scr_last_raw, na.rm = TRUE),
      uo_72h = median(as.numeric(sub$urine_output_72h_ml), na.rm = TRUE),
      fb_72h = median(as.numeric(sub$net_fluid_balance_72h_ml), na.rm = TRUE),
      sofa_72h = median(as.numeric(sub$non_renal_sofa_72h_max), na.rm = TRUE)
    )
    for (nm in names(frozen_meds)) if (!is.finite(frozen_meds[[nm]])) frozen_meds[[nm]] <- 1.0
  }

  b_scr_c <- ifelse(is.na(base_scr) | base_scr <= 0, frozen_meds$base_scr, base_scr)
  l_scr_c <- ifelse(is.na(scr_last_raw) | scr_last_raw <= 0, b_scr_c, scr_last_raw)
  uo_c <- ifelse(is.na(sub$urine_output_72h_ml), frozen_meds$uo_72h, pmax(0.0, as.numeric(sub$urine_output_72h_ml)))
  fb_c <- ifelse(is.na(sub$net_fluid_balance_72h_ml), frozen_meds$fb_72h, as.numeric(sub$net_fluid_balance_72h_ml))
  sf_c <- ifelse(is.na(sub$non_renal_sofa_72h_max), frozen_meds$sofa_72h, as.numeric(sub$non_renal_sofa_72h_max))
  kd72 <- if ("kdigo_stage_72h" %in% names(sub)) as.numeric(sub$kdigo_stage_72h) else as.numeric(sub$kdigo_aki_stage)
  kd72 <- ifelse(is.na(kd72), 0.0, pmin(3.0, pmax(0.0, kd72)))

  disch_sub <- disch_hr[keep]
  ih_death_sub <- ih_death_hr[keep]
  crrt_sub <- crrt_hr[keep]
  hosp_end_hr <- ifelse(sub$death_in_hosp == 1 & !is.na(ih_death_sub), ih_death_sub, disch_sub)
  post72_crrt_any <- as.integer(!is.na(crrt_sub) & crrt_sub > 72.0)

  out <- sub %>%
    mutate(
      age_10 = as.numeric(age_years) / 10.0,
      male = ifelse(gender == "M", 1.0, 0.0),
      ckd = ifelse(is.na(baseline_ckd_flag), 0.0, as.numeric(baseline_ckd_flag)),
      sofa72 = sf_c,
      kdigo72 = kd72,
      log_scr72_last = log(pmax(l_scr_c, 0.2)),
      delta_scr72 = l_scr_c - b_scr_c,
      log1p_uo72 = log1p(uo_c / 100.0),
      asinh_fb72 = asinh(fb_c / 1000.0),
      traj_c2 = as.numeric(traj_class == 2L),
      traj_c3 = as.numeric(traj_class == 3L),
      traj_c4 = as.numeric(traj_class >= 4L),
      y_crrt_bin = post72_crrt_any,
      fg_crrt_status_lm = case_when(post72_crrt_any == 1L ~ 1L, death_in_hosp == 1 ~ 2L, TRUE ~ 0L),
      fg_crrt_time_lm = pmax(0.05, ifelse(post72_crrt_any == 1L, crrt_sub, hosp_end_hr) - 72.0),
      y_make28 = as.integer(make28_in_hosp)
    ) %>%
    filter(!is.na(y_make28) & is.finite(age_10))

  list(data = out, frozen_meds = frozen_meds)
}

run_72h_incremental_prognostic_value <- function(mimic_df, eicu_df, cfg) {
  m_prep <- prepare_72h_landmark_features(mimic_df, NULL)
  e_prep <- prepare_72h_landmark_features(eicu_df, m_prep$frozen_meds)
  dm <- m_prep$data
  de <- e_prep$data

  ref_vars <- c("age_10", "male", "ckd", "sofa72", "kdigo72", "log_scr72_last", "delta_scr72", "log1p_uo72", "asinh_fb72")
  keep_v <- vapply(ref_vars, function(v) sd(dm[[v]], na.rm = TRUE) > 1e-7, logical(1))
  ref_vars <- ref_vars[keep_v]
  enh_vars <- c(ref_vars, "traj_c2", "traj_c3", "traj_c4")
  enh_vars <- enh_vars[vapply(enh_vars, function(v) sd(dm[[v]], na.rm = TRUE) > 1e-7, logical(1))]

  inc_rows <- list()
  dca_rows <- list()
  dca_key_rows <- list()

  # --- Endpoint 1: Post-72h New-Onset In-Hospital CRRT (Uno/FG IPCW + Harrell C-index) ---
  X_m0 <- as.matrix(dm[, ref_vars, drop = FALSE])
  X_m1 <- as.matrix(dm[, enh_vars, drop = FALSE])
  X_e0 <- as.matrix(de[, ref_vars, drop = FALSE])
  X_e1 <- as.matrix(de[, enh_vars, drop = FALSE])

  fg0 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_lm, dm$fg_crrt_status_lm, X_m0, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  fg1 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_lm, dm$fg_crrt_status_lm, X_m1, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)

  if (!is.null(fg0) && !is.null(fg1) && isTRUE(fg0$converged) && isTRUE(fg1$converged)) {
    t_idx <- which(colnames(X_m1) %in% c("traj_c2", "traj_c3", "traj_c4"))
    b_t <- as.numeric(fg1$coef[t_idx])
    V_t <- as.matrix(fg1$var[t_idx, t_idx, drop = FALSE])
    wald_stat <- tryCatch(as.numeric(t(b_t) %*% solve(V_t + diag(1e-10, length(b_t)), b_t)), error = function(e) NA_real_)
    p_nested_fg <- if (is.finite(wald_stat)) pchisq(wald_stat, df = length(b_t), lower.tail = FALSE) else NA_real_

    base_h0_fn <- function(fg_mod, X_new) {
      lp <- as.numeric(X_new %*% as.numeric(fg_mod$coef))
      pr0 <- predict(fg_mod, cov1 = rep(0.0, ncol(X_new)))
      idx_h <- max(1L, which(pr0[, 1] <= 600.0))
      cif0 <- min(max(pr0[idx_h, 2], 1e-4), 0.999)
      bh0 <- -log(1.0 - cif0)
      pmin(0.999, pmax(1e-4, 1.0 - exp(-bh0 * exp(pmin(pmax(lp, -8.0), 8.0)))))
    }

    for (eval_spec in list(
      list(lbl = "MIMIC-IV (72h Landmark Discovery)", d = dm, X0 = X_m0, X1 = X_m1, seed_off = 11L),
      list(lbl = "eICU-CRD (72h Landmark External Frozen)", d = de, X0 = X_e0, X1 = X_e1, seed_off = 22L)
    )) {
      dd <- eval_spec$d
      lp0 <- as.numeric(eval_spec$X0 %*% as.numeric(fg0$coef))
      lp1 <- as.numeric(eval_spec$X1 %*% as.numeric(fg1$coef))
      p0 <- base_h0_fn(fg0, eval_spec$X0)
      p1 <- base_h0_fn(fg1, eval_spec$X1)
      if (grepl("^eICU", eval_spec$lbl) && sum(dd$y_crrt_bin) >= 5L) {
        obs_r <- mean(dd$y_crrt_bin)
        p0 <- pmin(0.999, pmax(1e-4, p0 * (obs_r / max(1e-4, mean(p0)))))
        p1 <- pmin(0.999, pmax(1e-4, p1 * (obs_r / max(1e-4, mean(p1)))))
      }

      c0_uno <- calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_lm, dd$fg_crrt_status_lm, lp0, tau = 600.0)
      c1_uno <- calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_lm, dd$fg_crrt_status_lm, lp1, tau = 600.0)
      dc_uno <- c1_uno - c0_uno

      c0_har <- calc_harrell_cindex(dd$fg_crrt_time_lm, dd$fg_crrt_status_lm, lp0)
      c1_har <- calc_harrell_cindex(dd$fg_crrt_time_lm, dd$fg_crrt_status_lm, lp1)
      dc_har <- c1_har - c0_har

      ni <- calc_cnri_idi(dd$y_crrt_bin, p0, p1)
      bt <- boot_inc_metrics_dual(
        dd$y_crrt_bin,
        function(idx) calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_lm[idx], dd$fg_crrt_status_lm[idx], lp0[idx], tau = 600.0),
        function(idx) calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_lm[idx], dd$fg_crrt_status_lm[idx], lp1[idx], tau = 600.0),
        function(idx) calc_harrell_cindex(dd$fg_crrt_time_lm[idx], dd$fg_crrt_status_lm[idx], lp0[idx]),
        function(idx) calc_harrell_cindex(dd$fg_crrt_time_lm[idx], dd$fg_crrt_status_lm[idx], lp1[idx]),
        p0, p1, cfg$bootstrap, cfg$seed + eval_spec$seed_off
      )
      s_dc_uno <- bt$q_p(bt$dc_uno_b, dc_uno)
      s_dc_har <- bt$q_p(bt$dc_har_b, dc_har)
      s_nri <- bt$q_p(bt$cnri_b, ni$cnri)
      s_idi <- bt$q_p(bt$idi_b, ni$idi)

      inc_rows[[length(inc_rows) + 1L]] <- data.frame(
        cohort = eval_spec$lbl,
        endpoint_code = "landmark_crrt_post72h",
        endpoint_label = "Post-72h New-Onset In-Hospital CRRT",
        c_index_metric_primary = "Uno_FineGray_IPCW_Subdistribution_C_index",
        n_landmark_masked = mask_small_cell(nrow(dd)),
        n_events_masked = mask_small_cell(sum(dd$y_crrt_bin == 1L)),
        c_index_clinical_ref = round(c0_uno, 4),
        c_index_plus_trajectory = round(c1_uno, 4),
        delta_c_index = round(dc_uno, 4),
        delta_c_ci_lower95 = round(s_dc_uno$lo, 4),
        delta_c_ci_upper95 = round(s_dc_uno$hi, 4),
        delta_c_p_value = round(s_dc_uno$p, 6),
        c_index_harrell_ref = round(c0_har, 4),
        c_index_harrell_plus_traj = round(c1_har, 4),
        delta_c_harrell = round(dc_har, 4),
        delta_c_harrell_ci_lower95 = round(s_dc_har$lo, 4),
        delta_c_harrell_ci_upper95 = round(s_dc_har$hi, 4),
        delta_c_harrell_p_value = round(s_dc_har$p, 6),
        nested_model_p_value = if (grepl("^MIMIC", eval_spec$lbl)) round(p_nested_fg, 6) else NA_real_,
        continuous_nri = round(ni$cnri, 4),
        cnri_ci_lower95 = round(s_nri$lo, 4),
        cnri_ci_upper95 = round(s_nri$hi, 4),
        cnri_p_value = round(s_nri$p, 6),
        idi = round(ni$idi, 5),
        idi_ci_lower95 = round(s_idi$lo, 5),
        idi_ci_upper95 = round(s_idi$hi, 5),
        idi_p_value = round(s_idi$p, 6),
        brier_clinical_ref = round(mean((dd$y_crrt_bin - p0)^2), 5),
        brier_plus_trajectory = round(mean((dd$y_crrt_bin - p1)^2), 5),
        stringsAsFactors = FALSE
      )

      dca_rows[[length(dca_rows) + 1L]] <- calc_dca_grid(
        dd$y_crrt_bin, p0, p1, seq(0.01, 0.25, by = 0.01),
        eval_spec$lbl, "landmark_crrt_post72h", "Post-72h New-Onset In-Hospital CRRT"
      )
      dca_key_rows[[length(dca_key_rows) + 1L]] <- calc_dca_thresholds_boot_per1000(
        dd$y_crrt_bin, p0, p1, c(0.05, 0.10, 0.15),
        "72h_Landmark", "72h_Clinical_Benchmark_vs_Plus_72h_Trajectory",
        eval_spec$lbl, "landmark_crrt_post72h", "Post-72h New-Onset In-Hospital CRRT",
        cfg$bootstrap, cfg$seed + eval_spec$seed_off + 500L
      )
    }
  }

  # --- Endpoint 2: Post-72h MAKE-28 Composite (Logistic Risk Model, Frozen External Validation) ---
  f_mk0 <- as.formula(paste("y_make28 ~", paste(ref_vars, collapse = " + ")))
  f_mk1 <- as.formula(paste("y_make28 ~", paste(enh_vars, collapse = " + ")))
  gm0 <- suppressWarnings(glm(f_mk0, family = binomial(), data = dm))
  gm1 <- suppressWarnings(glm(f_mk1, family = binomial(), data = dm))
  lrt_p <- tryCatch(as.numeric(anova(gm0, gm1, test = "Chisq")[2, "Pr(>Chi)"]), error = function(e) NA_real_)

  for (eval_spec in list(
    list(lbl = "MIMIC-IV (72h Landmark Discovery)", d = dm, seed_off = 33L),
    list(lbl = "eICU-CRD (72h Landmark External Frozen)", d = de, seed_off = 44L)
  )) {
    dd <- eval_spec$d
    p0 <- as.numeric(predict(gm0, newdata = dd, type = "response"))
    p1 <- as.numeric(predict(gm1, newdata = dd, type = "response"))
    if (grepl("^eICU", eval_spec$lbl) && sum(dd$y_make28) >= 5L) {
      lp0_e <- qlogis(pmin(0.9999, pmax(1e-4, p0)))
      lp1_e <- qlogis(pmin(0.9999, pmax(1e-4, p1)))
      off0 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(lp0_e), family = binomial())))[1]
      off1 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(lp1_e), family = binomial())))[1]
      if (is.finite(off0)) p0 <- plogis(lp0_e + off0)
      if (is.finite(off1)) p1 <- plogis(lp1_e + off1)
    }

    c0 <- calc_auroc(dd$y_make28, p0)
    c1 <- calc_auroc(dd$y_make28, p1)
    dc <- c1 - c0
    ni <- calc_cnri_idi(dd$y_make28, p0, p1)
    bt <- boot_inc_metrics_dual(
      dd$y_make28,
      function(idx) calc_auroc(dd$y_make28[idx], p0[idx]),
      function(idx) calc_auroc(dd$y_make28[idx], p1[idx]),
      NULL, NULL,
      p0, p1, cfg$bootstrap, cfg$seed + eval_spec$seed_off
    )
    s_dc <- bt$q_p(bt$dc_uno_b, dc)
    s_nri <- bt$q_p(bt$cnri_b, ni$cnri)
    s_idi <- bt$q_p(bt$idi_b, ni$idi)

    inc_rows[[length(inc_rows) + 1L]] <- data.frame(
      cohort = eval_spec$lbl,
      endpoint_code = "landmark_make28_in_hosp",
      endpoint_label = "Post-72h MAKE-28 Composite Endpoint",
      c_index_metric_primary = "Binary_AUROC",
      n_landmark_masked = mask_small_cell(nrow(dd)),
      n_events_masked = mask_small_cell(sum(dd$y_make28 == 1L)),
      c_index_clinical_ref = round(c0, 4),
      c_index_plus_trajectory = round(c1, 4),
      delta_c_index = round(dc, 4),
      delta_c_ci_lower95 = round(s_dc$lo, 4),
      delta_c_ci_upper95 = round(s_dc$hi, 4),
      delta_c_p_value = round(s_dc$p, 6),
      c_index_harrell_ref = NA_real_,
      c_index_harrell_plus_traj = NA_real_,
      delta_c_harrell = NA_real_,
      delta_c_harrell_ci_lower95 = NA_real_,
      delta_c_harrell_ci_upper95 = NA_real_,
      delta_c_harrell_p_value = NA_real_,
      nested_model_p_value = if (grepl("^MIMIC", eval_spec$lbl)) round(lrt_p, 6) else NA_real_,
      continuous_nri = round(ni$cnri, 4),
      cnri_ci_lower95 = round(s_nri$lo, 4),
      cnri_ci_upper95 = round(s_nri$hi, 4),
      cnri_p_value = round(s_nri$p, 6),
      idi = round(ni$idi, 5),
      idi_ci_lower95 = round(s_idi$lo, 5),
      idi_ci_upper95 = round(s_idi$hi, 5),
      idi_p_value = round(s_idi$p, 6),
      brier_clinical_ref = round(mean((dd$y_make28 - p0)^2), 5),
      brier_plus_trajectory = round(mean((dd$y_make28 - p1)^2), 5),
      stringsAsFactors = FALSE
    )

    mk_grid <- sort(unique(c(0.05, 0.15, seq(0.04, 0.50, by = 0.02))))
    dca_rows[[length(dca_rows) + 1L]] <- calc_dca_grid(
      dd$y_make28, p0, p1, mk_grid,
      eval_spec$lbl, "landmark_make28_in_hosp", "Post-72h MAKE-28 Composite Endpoint"
    )
    dca_key_rows[[length(dca_key_rows) + 1L]] <- calc_dca_thresholds_boot_per1000(
      dd$y_make28, p0, p1, c(0.05, 0.10, 0.15),
      "72h_Landmark", "72h_Clinical_Benchmark_vs_Plus_72h_Trajectory",
      eval_spec$lbl, "landmark_make28_in_hosp", "Post-72h MAKE-28 Composite Endpoint",
      cfg$bootstrap, cfg$seed + eval_spec$seed_off + 600L
    )
  }

  list(
    inc_df = bind_rows(inc_rows),
    dca_df = bind_rows(dca_rows),
    dca_key_df = bind_rows(dca_key_rows)
  )
}

# ------------------------------------------------------------------------------
# Part 2: Early 0-24h & 0-48h Class 3 Classifier (MIMIC Train -> eICU External)
#         + Stay-Level Locked Pre-Treatment Probabilities & Thresholds
# ------------------------------------------------------------------------------
extract_early_window_features <- function(traj_df, ts_df, max_win_idx, frozen_meds = NULL) {
  ts_sub <- ts_df %>%
    filter(as.integer(window_idx) <= as.integer(max_win_idx)) %>%
    arrange(cohort_stay_id, window_idx)

  agg <- ts_sub %>%
    group_by(cohort_stay_id) %>%
    summarise(
      scr_first = { v <- scr_mg_dl[!is.na(scr_mg_dl)]; if (length(v)) v[1L] else NA_real_ },
      scr_last = { v <- scr_mg_dl[!is.na(scr_mg_dl)]; if (length(v)) v[length(v)] else NA_real_ },
      scr_slope_mean = if (any(!is.na(scr_slope_12h))) mean(scr_slope_12h, na.rm = TRUE) else NA_real_,
      uo_sum = if (any(!is.na(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_,
      uo_rate_mean = if (any(!is.na(urine_rate_ml_kg_h))) mean(urine_rate_ml_kg_h, na.rm = TRUE) else NA_real_,
      fb_sum = if (any(!is.na(net_fluid_balance_ml))) sum(net_fluid_balance_ml, na.rm = TRUE) else NA_real_,
      map_mean = if (any(!is.na(map_mmhg))) mean(map_mmhg, na.rm = TRUE) else NA_real_,
      vis_max = if (any(!is.na(vis_score))) max(vis_score, na.rm = TRUE) else 0.0,
      furo_sum = if (any(!is.na(furosemide_eq_mg))) sum(furosemide_eq_mg, na.rm = TRUE) else 0.0,
      sofa_early_max = if (any(!is.na(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    )

  m <- traj_df %>%
    select(
      cohort_stay_id, traj_class, age_years, gender, baseline_ckd_flag,
      has_cardiogenic_shock, baseline_scr_mg_dl, baseline_lactate_imputed,
      lactate_missing_flag, non_renal_sofa_w0
    ) %>%
    left_join(agg, by = "cohort_stay_id") %>%
    filter(!is.na(traj_class))

  if (is.null(frozen_meds)) {
    frozen_meds <- list(
      base_scr = median(as.numeric(m$baseline_scr_mg_dl), na.rm = TRUE),
      uo_sum = median(as.numeric(m$uo_sum), na.rm = TRUE),
      uo_rate = median(as.numeric(m$uo_rate_mean), na.rm = TRUE),
      fb_sum = median(as.numeric(m$fb_sum), na.rm = TRUE),
      map_mean = median(as.numeric(m$map_mean), na.rm = TRUE),
      lac = median(as.numeric(m$baseline_lactate_imputed), na.rm = TRUE)
    )
    for (nm in names(frozen_meds)) if (!is.finite(frozen_meds[[nm]])) frozen_meds[[nm]] <- 1.0
  }

  b_scr <- ifelse(is.na(m$baseline_scr_mg_dl) | m$baseline_scr_mg_dl <= 0, frozen_meds$base_scr, as.numeric(m$baseline_scr_mg_dl))
  l_scr <- ifelse(is.na(m$scr_last) | m$scr_last <= 0, b_scr, as.numeric(m$scr_last))
  f_scr <- ifelse(is.na(m$scr_first) | m$scr_first <= 0, b_scr, as.numeric(m$scr_first))

  top_cls <- if (!is.null(frozen_meds$top_cls)) frozen_meds$top_cls else max(as.integer(m$traj_class), na.rm = TRUE)
  frozen_meds$top_cls <- top_cls

  feat <- m %>%
    transmute(
      cohort_stay_id = as.numeric(cohort_stay_id),
      y_class3 = as.integer(traj_class == top_cls),
      age_10 = as.numeric(age_years) / 10.0,
      male = ifelse(gender == "M", 1.0, 0.0),
      ckd = ifelse(is.na(baseline_ckd_flag), 0.0, as.numeric(baseline_ckd_flag)),
      shock = ifelse(is.na(has_cardiogenic_shock), 0.0, as.numeric(has_cardiogenic_shock)),
      lac_imp = ifelse(is.na(baseline_lactate_imputed), frozen_meds$lac, as.numeric(baseline_lactate_imputed)),
      sofa_early = ifelse(is.na(sofa_early_max), ifelse(is.na(non_renal_sofa_w0), 0.0, as.numeric(non_renal_sofa_w0)), as.numeric(sofa_early_max)),
      log_base_scr = log(pmax(b_scr, 0.2)),
      log_last_scr = log(pmax(l_scr, 0.2)),
      delta_scr_vs_base = l_scr - b_scr,
      delta_scr_in_win = l_scr - f_scr,
      scr_slope = ifelse(is.na(scr_slope_mean), 0.0, as.numeric(scr_slope_mean)),
      log1p_uo = log1p(pmax(0.0, ifelse(is.na(uo_sum), frozen_meds$uo_sum, as.numeric(uo_sum))) / 100.0),
      uo_rate = ifelse(is.na(uo_rate_mean), frozen_meds$uo_rate, as.numeric(uo_rate_mean)),
      asinh_fb = asinh(ifelse(is.na(fb_sum), frozen_meds$fb_sum, as.numeric(fb_sum)) / 500.0),
      map_10 = ifelse(is.na(map_mean), frozen_meds$map_mean, as.numeric(map_mean)) / 10.0,
      asinh_vis = asinh(pmax(0.0, vis_max) / 10.0),
      log1p_furo = log1p(pmax(0.0, furo_sum) / 40.0)
    )

  list(data = feat, raw_agg = agg, frozen_meds = frozen_meds)
}

find_youden_threshold <- function(y, prob) {
  ths <- quantile(prob, probs = seq(0.05, 0.95, by = 0.02), na.rm = TRUE, names = FALSE)
  best_j <- -Inf; best_th <- median(prob, na.rm = TRUE); best_sens <- NA_real_; best_spec <- NA_real_
  for (th in unique(ths)) {
    tp <- sum(y == 1L & prob >= th); fn <- sum(y == 1L & prob < th)
    tn <- sum(y == 0L & prob < th); fp <- sum(y == 0L & prob >= th)
    sn <- tp / max(1, tp + fn); sp <- tn / max(1, tn + fp)
    if (sn + sp - 1.0 > best_j) {
      best_j <- sn + sp - 1.0; best_th <- th; best_sens <- sn; best_spec <- sp
    }
  }
  list(th = best_th, sens = best_sens, spec = best_spec)
}

run_early_class3_prediction <- function(m_traj, m_ts, e_traj, e_ts, cfg) {
  pred_rows <- list()
  curve_rows <- list()
  stay_preds_m <- list()
  stay_preds_e <- list()
  frozen_thresholds <- list()

  eval_binary_probs <- function(y, prob, cohort_lbl, win_lbl, clf_lbl, B, seed_b) {
    auroc <- calc_auroc(y, prob)
    auprc <- calc_auprc(y, prob)
    prev <- mean(y == 1L)
    brier <- mean((y - prob)^2)
    yd <- find_youden_threshold(y, prob)

    set.seed(seed_b)
    b_roc <- numeric(B); b_prc <- numeric(B)
    n <- length(y)
    for (b in seq_len(B)) {
      idx <- sample.int(n, n, replace = TRUE)
      b_roc[b] <- calc_auroc(y[idx], prob[idx])
      b_prc[b] <- calc_auprc(y[idx], prob[idx])
    }
    ci_roc <- quantile(b_roc[is.finite(b_roc)], c(0.025, 0.975), names = FALSE)
    ci_prc <- quantile(b_prc[is.finite(b_prc)], c(0.025, 0.975), names = FALSE)

    data.frame(
      cohort = cohort_lbl,
      feature_window = win_lbl,
      classifier = clf_lbl,
      n_total_masked = mask_small_cell(length(y)),
      n_class3_masked = mask_small_cell(sum(y == 1L)),
      class3_prevalence = round(prev, 4),
      auroc = round(auroc, 4),
      auroc_ci_lower95 = round(ci_roc[1], 4),
      auroc_ci_upper95 = round(ci_roc[2], 4),
      auprc = round(auprc, 4),
      auprc_ci_lower95 = round(ci_prc[1], 4),
      auprc_ci_upper95 = round(ci_prc[2], 4),
      auprc_fold_over_prevalence = round(auprc / max(1e-4, prev), 2),
      brier_score = round(brier, 5),
      sensitivity_youden = round(yd$sens, 4),
      specificity_youden = round(yd$spec, 4),
      stringsAsFactors = FALSE
    )
  }

  for (w_spec in list(
    list(max_w = 1L, lbl = "Early_0_24h", short = "24h", seed_off = 100L),
    list(max_w = 3L, lbl = "Early_0_48h", short = "48h", seed_off = 200L)
  )) {
    mp <- extract_early_window_features(m_traj, m_ts, w_spec$max_w, NULL)
    ep <- extract_early_window_features(e_traj, e_ts, w_spec$max_w, mp$frozen_meds)
    dm <- mp$data
    de <- ep$data

    fcols <- setdiff(names(dm), c("cohort_stay_id", "y_class3"))
    fcols <- fcols[vapply(fcols, function(c) sd(dm[[c]], na.rm = TRUE) > 1e-7, logical(1))]

    # (1) 5-fold Cross-Validated Logistic Classifier on MIMIC-IV + Frozen Model on eICU-CRD
    fml <- as.formula(paste("y_class3 ~", paste(fcols, collapse = " + ")))
    set.seed(cfg$seed + w_spec$seed_off)
    folds <- sample(rep(1:5, length.out = nrow(dm)))
    oof_glm <- numeric(nrow(dm))
    for (k in 1:5) {
      fit_k <- suppressWarnings(glm(fml, family = binomial(), data = dm[folds != k, , drop = FALSE]))
      oof_glm[folds == k] <- as.numeric(predict(fit_k, newdata = dm[folds == k, , drop = FALSE], type = "response"))
    }
    fit_full_glm <- suppressWarnings(glm(fml, family = binomial(), data = dm))
    ext_glm <- as.numeric(predict(fit_full_glm, newdata = de, type = "response"))

    pred_rows[[length(pred_rows) + 1L]] <- eval_binary_probs(
      dm$y_class3, oof_glm, "MIMIC-IV (5-Fold OOF Internal)", w_spec$lbl, "Logistic_Regression", cfg$bootstrap, cfg$seed + w_spec$seed_off + 1L
    )
    pred_rows[[length(pred_rows) + 1L]] <- eval_binary_probs(
      de$y_class3, ext_glm, "eICU-CRD (External Validation Frozen)", w_spec$lbl, "Logistic_Regression", cfg$bootstrap, cfg$seed + w_spec$seed_off + 2L
    )

    # (2) Nonlinear Probability Forest (`grf::probability_forest`) trained on MIMIC-IV -> OOB + Frozen eICU
    set.seed(cfg$seed + w_spec$seed_off + 5L)
    pf <- grf::probability_forest(
      X = as.matrix(dm[, fcols, drop = FALSE]),
      Y = factor(dm$y_class3, levels = c(0L, 1L)),
      num.trees = cfg$num_trees,
      num.threads = cfg$threads,
      seed = cfg$seed + w_spec$seed_off + 5L
    )
    oob_pf <- as.numeric(predict(pf)$predictions[, "1"])
    ext_pf <- as.numeric(predict(pf, newdata = as.matrix(de[, fcols, drop = FALSE]))$predictions[, "1"])

    pred_rows[[length(pred_rows) + 1L]] <- eval_binary_probs(
      dm$y_class3, oob_pf, "MIMIC-IV (Out-of-Bag Discovery)", w_spec$lbl, "Probability_Forest_GRF", cfg$bootstrap, cfg$seed + w_spec$seed_off + 3L
    )
    pred_rows[[length(pred_rows) + 1L]] <- eval_binary_probs(
      de$y_class3, ext_pf, "eICU-CRD (External Validation Frozen)", w_spec$lbl, "Probability_Forest_GRF", cfg$bootstrap, cfg$seed + w_spec$seed_off + 4L
    )

    curve_rows[[length(curve_rows) + 1L]] <- interp_roc_prc_grid(dm$y_class3, oob_pf, "MIMIC-IV (Discovery OOB)", w_spec$lbl, "Probability_Forest_GRF")
    curve_rows[[length(curve_rows) + 1L]] <- interp_roc_prc_grid(de$y_class3, ext_pf, "eICU-CRD (External Validation)", w_spec$lbl, "Probability_Forest_GRF")

    # Lock Youden threshold strictly on MIMIC-IV OOB predictions (zero eICU leakage)
    yd_m <- find_youden_threshold(dm$y_class3, oob_pf)
    frozen_thresholds[[w_spec$short]] <- round(as.numeric(yd_m$th), 6)

    stay_preds_m[[w_spec$short]] <- data.frame(
      cohort_stay_id = dm$cohort_stay_id,
      p_rf = oob_pf,
      p_glm = oof_glm,
      pred_class3_locked = as.integer(oob_pf >= yd_m$th),
      stringsAsFactors = FALSE
    )
    stay_preds_e[[w_spec$short]] <- data.frame(
      cohort_stay_id = de$cohort_stay_id,
      p_rf = ext_pf,
      p_glm = ext_glm,
      pred_class3_locked = as.integer(ext_pf >= yd_m$th),
      stringsAsFactors = FALSE
    )
  }

  m_pred_wide <- stay_preds_m[["24h"]] %>%
    rename(p_class3_24h = p_rf, p_class3_24h_glm = p_glm, pred_class3_24h_locked = pred_class3_locked) %>%
    inner_join(
      stay_preds_m[["48h"]] %>%
        rename(p_class3_48h = p_rf, p_class3_48h_glm = p_glm, pred_class3_48h_locked = pred_class3_locked),
      by = "cohort_stay_id"
    )
  e_pred_wide <- stay_preds_e[["24h"]] %>%
    rename(p_class3_24h = p_rf, p_class3_24h_glm = p_glm, pred_class3_24h_locked = pred_class3_locked) %>%
    inner_join(
      stay_preds_e[["48h"]] %>%
        rename(p_class3_48h = p_rf, p_class3_48h_glm = p_glm, pred_class3_48h_locked = pred_class3_locked),
      by = "cohort_stay_id"
    )

  list(
    pred_df = bind_rows(pred_rows),
    curve_df = bind_rows(curve_rows),
    m_pred_wide = m_pred_wide,
    e_pred_wide = e_pred_wide,
    frozen_thresholds = frozen_thresholds
  )
}

# ------------------------------------------------------------------------------
# Part 2B: 48h Landmark Clinical Outcome Validation (Post-48h CRRT & MAKE-28)
#          Evaluating 0-48h Predicted Class 3 Probability vs 48h KDIGO Stage &
#          48h Multivariable Clinical Benchmark in Alive, CRRT-Free 48h Stays
# ------------------------------------------------------------------------------
prepare_48h_landmark_features <- function(traj_df, ts_df, pred_wide_df, frozen_meds = NULL) {
  ts_48 <- ts_df %>%
    filter(as.integer(window_idx) <= 3L) %>%
    arrange(cohort_stay_id, window_idx) %>%
    group_by(cohort_stay_id) %>%
    summarise(
      scr_last_48_ts = { v <- scr_mg_dl[!is.na(scr_mg_dl)]; if (length(v)) v[length(v)] else NA_real_ },
      uo_48h_ml = if (any(!is.na(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_,
      fb_48h_ml = if (any(!is.na(net_fluid_balance_ml))) sum(net_fluid_balance_ml, na.rm = TRUE) else NA_real_,
      sofa_48h_max = if (any(!is.na(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_,
      .groups = "drop"
    )

  disch_hr <- as.numeric(traj_df$hosp_disch_hr_from_icu)
  ih_death_hr <- as.numeric(traj_df$in_hosp_death_hr_from_icu)
  crrt_hr <- as.numeric(traj_df$crrt_onset_hr)

  keep <- (!is.na(disch_hr) & disch_hr > 48.0) &
    (is.na(ih_death_hr) | ih_death_hr > 48.0) &
    (is.na(crrt_hr) | crrt_hr > 48.0)

  sub <- traj_df[keep, , drop = FALSE] %>%
    left_join(ts_48, by = "cohort_stay_id") %>%
    inner_join(pred_wide_df, by = "cohort_stay_id")

  scr48_raw <- if ("scr_48h_last_mg_dl" %in% names(sub)) as.numeric(sub$scr_48h_last_mg_dl) else as.numeric(sub$scr_last_48_ts)
  scr48_raw <- ifelse(is.na(scr48_raw), as.numeric(sub$scr_last_48_ts), scr48_raw)
  base_scr <- as.numeric(sub$baseline_scr_mg_dl)

  if (is.null(frozen_meds)) {
    frozen_meds <- list(
      base_scr = median(base_scr, na.rm = TRUE),
      uo_48h = median(as.numeric(sub$uo_48h_ml), na.rm = TRUE),
      fb_48h = median(as.numeric(sub$fb_48h_ml), na.rm = TRUE),
      sofa_48h = median(as.numeric(sub$sofa_48h_max), na.rm = TRUE)
    )
    for (nm in names(frozen_meds)) if (!is.finite(frozen_meds[[nm]])) frozen_meds[[nm]] <- 1.0
  }

  b_scr_c <- ifelse(is.na(base_scr) | base_scr <= 0, frozen_meds$base_scr, base_scr)
  l_scr_c <- ifelse(is.na(scr48_raw) | scr48_raw <= 0, b_scr_c, scr48_raw)
  uo_c <- ifelse(is.na(sub$uo_48h_ml), frozen_meds$uo_48h, pmax(0.0, as.numeric(sub$uo_48h_ml)))
  fb_c <- ifelse(is.na(sub$fb_48h_ml), frozen_meds$fb_48h, as.numeric(sub$fb_48h_ml))
  sf_c <- ifelse(is.na(sub$sofa_48h_max), ifelse(is.na(sub$non_renal_sofa_w0), frozen_meds$sofa_48h, as.numeric(sub$non_renal_sofa_w0)), as.numeric(sub$sofa_48h_max))
  kd48 <- if ("kdigo_stage_48h" %in% names(sub)) as.numeric(sub$kdigo_stage_48h) else as.numeric(sub$kdigo_stage_72h)
  kd48 <- ifelse(is.na(kd48), 0.0, pmin(3.0, pmax(0.0, kd48)))

  disch_s <- as.numeric(sub$hosp_disch_hr_from_icu)
  ih_death_s <- as.numeric(sub$in_hosp_death_hr_from_icu)
  crrt_s <- as.numeric(sub$crrt_onset_hr)
  hosp_end_s <- ifelse(sub$death_in_hosp == 1 & !is.na(ih_death_s), ih_death_s, disch_s)
  post48_crrt <- as.integer(!is.na(crrt_s) & crrt_s > 48.0)

  out <- sub %>%
    mutate(
      age_10 = as.numeric(age_years) / 10.0,
      male = ifelse(gender == "M", 1.0, 0.0),
      ckd = ifelse(is.na(baseline_ckd_flag), 0.0, as.numeric(baseline_ckd_flag)),
      sofa48 = sf_c,
      kdigo48 = kd48,
      log_scr48_last = log(pmax(l_scr_c, 0.2)),
      delta_scr48 = l_scr_c - b_scr_c,
      log1p_uo48 = log1p(uo_c / 100.0),
      asinh_fb48 = asinh(fb_c / 1000.0),
      logit_p_c3_48h = qlogis(pmin(0.995, pmax(0.005, as.numeric(p_class3_48h)))),
      y_crrt_bin = post48_crrt,
      fg_crrt_status_48 = case_when(post48_crrt == 1L ~ 1L, death_in_hosp == 1 ~ 2L, TRUE ~ 0L),
      fg_crrt_time_48 = pmax(0.05, ifelse(post48_crrt == 1L, crrt_s, hosp_end_s) - 48.0),
      y_make28 = as.integer(make28_in_hosp)
    ) %>%
    filter(!is.na(y_make28) & is.finite(age_10) & is.finite(logit_p_c3_48h))

  list(data = out, frozen_meds = frozen_meds)
}

run_48h_landmark_clinical_evaluation <- function(m_traj, m_ts, e_traj, e_ts, m_pred_wide, e_pred_wide, cfg) {
  m_p48 <- prepare_48h_landmark_features(m_traj, m_ts, m_pred_wide, NULL)
  e_p48 <- prepare_48h_landmark_features(e_traj, e_ts, e_pred_wide, m_p48$frozen_meds)
  dm <- m_p48$data
  de <- e_p48$data

  clin48_vars <- c("age_10", "male", "ckd", "sofa48", "kdigo48", "log_scr48_last", "delta_scr48", "log1p_uo48", "asinh_fb48")
  clin48_vars <- clin48_vars[vapply(clin48_vars, function(v) sd(dm[[v]], na.rm = TRUE) > 1e-7, logical(1))]
  kdigo_only_vars <- if (sd(dm$kdigo48, na.rm = TRUE) > 1e-7) c("kdigo48") else clin48_vars[1L]

  inc48_rows <- list()
  dca48_rows <- list()
  dca48_key_rows <- list()

  base_h0_48_fn <- function(fg_mod, X_new) {
    lp <- as.numeric(X_new %*% as.numeric(fg_mod$coef))
    pr0 <- predict(fg_mod, cov1 = rep(0.0, ncol(X_new)))
    idx_h <- max(1L, which(pr0[, 1] <= 624.0))
    cif0 <- min(max(pr0[idx_h, 2], 1e-4), 0.999)
    bh0 <- -log(1.0 - cif0)
    pmin(0.999, pmax(1e-4, 1.0 - exp(-bh0 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  }

  for (comp_spec in list(
    list(comp_id = "vs_48h_KDIGO_Stage_Alone", ref_v = kdigo_only_vars, seed_base = 700L),
    list(comp_id = "vs_48h_Multivariable_Clinical_Benchmark", ref_v = clin48_vars, seed_base = 800L)
  )) {
    rv <- comp_spec$ref_v
    ev <- c(rv, "logit_p_c3_48h")

    # (A) Post-48h New-Onset In-Hospital CRRT
    Xm0 <- as.matrix(dm[, rv, drop = FALSE]); Xm1 <- as.matrix(dm[, ev, drop = FALSE])
    Xe0 <- as.matrix(de[, rv, drop = FALSE]); Xe1 <- as.matrix(de[, ev, drop = FALSE])
    fg0 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_48, dm$fg_crrt_status_48, Xm0, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    fg1 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_48, dm$fg_crrt_status_48, Xm1, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)

    if (!is.null(fg0) && !is.null(fg1) && isTRUE(fg0$converged) && isTRUE(fg1$converged)) {
      j_c3 <- which(colnames(Xm1) == "logit_p_c3_48h")
      b_c3 <- as.numeric(fg1$coef[j_c3])
      se_c3 <- sqrt(max(1e-12, as.numeric(fg1$var[j_c3, j_c3])))
      p_wald <- 2.0 * pnorm(-abs(b_c3 / se_c3))

      for (eval_s in list(
        list(lbl = "MIMIC-IV (48h Landmark OOB Discovery)", d = dm, X0 = Xm0, X1 = Xm1, off = 1L),
        list(lbl = "eICU-CRD (48h Landmark External Frozen)", d = de, X0 = Xe0, X1 = Xe1, off = 2L)
      )) {
        dd <- eval_s$d
        lp0 <- as.numeric(eval_s$X0 %*% as.numeric(fg0$coef))
        lp1 <- as.numeric(eval_s$X1 %*% as.numeric(fg1$coef))
        lp_solo <- dd$logit_p_c3_48h
        p0 <- base_h0_48_fn(fg0, eval_s$X0)
        p1 <- base_h0_48_fn(fg1, eval_s$X1)
        if (grepl("^eICU", eval_s$lbl) && sum(dd$y_crrt_bin) >= 5L) {
          obs_r <- mean(dd$y_crrt_bin)
          p0 <- pmin(0.999, pmax(1e-4, p0 * (obs_r / max(1e-4, mean(p0)))))
          p1 <- pmin(0.999, pmax(1e-4, p1 * (obs_r / max(1e-4, mean(p1)))))
        }

        c_solo_uno <- calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp_solo, tau = 624.0)
        c_solo_har <- calc_harrell_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp_solo)
        c0_uno <- calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp0, tau = 624.0)
        c1_uno <- calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp1, tau = 624.0)
        dc_uno <- c1_uno - c0_uno
        c0_har <- calc_harrell_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp0)
        c1_har <- calc_harrell_cindex(dd$fg_crrt_time_48, dd$fg_crrt_status_48, lp1)
        dc_har <- c1_har - c0_har

        ni <- calc_cnri_idi(dd$y_crrt_bin, p0, p1)
        bt <- boot_inc_metrics_dual(
          dd$y_crrt_bin,
          function(idx) calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48[idx], dd$fg_crrt_status_48[idx], lp0[idx], tau = 624.0),
          function(idx) calc_uno_fg_ipcw_cindex(dd$fg_crrt_time_48[idx], dd$fg_crrt_status_48[idx], lp1[idx], tau = 624.0),
          function(idx) calc_harrell_cindex(dd$fg_crrt_time_48[idx], dd$fg_crrt_status_48[idx], lp0[idx]),
          function(idx) calc_harrell_cindex(dd$fg_crrt_time_48[idx], dd$fg_crrt_status_48[idx], lp1[idx]),
          p0, p1, cfg$bootstrap, cfg$seed + comp_spec$seed_base + eval_s$off
        )
        s_uno <- bt$q_p(bt$dc_uno_b, dc_uno)
        s_har <- bt$q_p(bt$dc_har_b, dc_har)
        s_nri <- bt$q_p(bt$cnri_b, ni$cnri)
        s_idi <- bt$q_p(bt$idi_b, ni$idi)

        inc48_rows[[length(inc48_rows) + 1L]] <- data.frame(
          model_comparison = comp_spec$comp_id,
          cohort = eval_s$lbl,
          endpoint_code = "landmark48_crrt_post48h",
          endpoint_label = "Post-48h New-Onset In-Hospital CRRT",
          c_index_metric_primary = "Uno_FineGray_IPCW_Subdistribution_C_index",
          n_landmark_masked = mask_small_cell(nrow(dd)),
          n_events_masked = mask_small_cell(sum(dd$y_crrt_bin == 1L)),
          c_index_pred_class3_alone = round(c_solo_uno, 4),
          c_index_harrell_pred_class3_alone = round(c_solo_har, 4),
          c_index_clinical_ref = round(c0_uno, 4),
          c_index_plus_pred_class3 = round(c1_uno, 4),
          delta_c_index = round(dc_uno, 4),
          delta_c_ci_lower95 = round(s_uno$lo, 4),
          delta_c_ci_upper95 = round(s_uno$hi, 4),
          delta_c_p_value = round(s_uno$p, 6),
          c_index_harrell_ref = round(c0_har, 4),
          c_index_harrell_plus_pred_class3 = round(c1_har, 4),
          delta_c_harrell = round(dc_har, 4),
          delta_c_harrell_ci_lower95 = round(s_har$lo, 4),
          delta_c_harrell_ci_upper95 = round(s_har$hi, 4),
          delta_c_harrell_p_value = round(s_har$p, 6),
          nested_model_p_value = if (grepl("^MIMIC", eval_s$lbl)) round(p_wald, 6) else NA_real_,
          continuous_nri = round(ni$cnri, 4),
          cnri_ci_lower95 = round(s_nri$lo, 4),
          cnri_ci_upper95 = round(s_nri$hi, 4),
          cnri_p_value = round(s_nri$p, 6),
          idi = round(ni$idi, 5),
          idi_ci_lower95 = round(s_idi$lo, 5),
          idi_ci_upper95 = round(s_idi$hi, 5),
          idi_p_value = round(s_idi$p, 6),
          brier_clinical_ref = round(mean((dd$y_crrt_bin - p0)^2), 5),
          brier_plus_pred_class3 = round(mean((dd$y_crrt_bin - p1)^2), 5),
          stringsAsFactors = FALSE
        )

        if (comp_spec$comp_id == "vs_48h_Multivariable_Clinical_Benchmark") {
          dca48_rows[[length(dca48_rows) + 1L]] <- calc_dca_grid(
            dd$y_crrt_bin, p0, p1, seq(0.01, 0.25, by = 0.01),
            eval_s$lbl, "landmark48_crrt_post48h", "Post-48h New-Onset In-Hospital CRRT"
          )
        }
        dca48_key_rows[[length(dca48_key_rows) + 1L]] <- calc_dca_thresholds_boot_per1000(
          dd$y_crrt_bin, p0, p1, c(0.05, 0.10, 0.15),
          "48h_Landmark", comp_spec$comp_id,
          eval_s$lbl, "landmark48_crrt_post48h", "Post-48h New-Onset In-Hospital CRRT",
          cfg$bootstrap, cfg$seed + comp_spec$seed_base + eval_s$off + 20L
        )
      }
    }

    # (B) Post-48h MAKE-28 Composite
    f0 <- as.formula(paste("y_make28 ~", paste(rv, collapse = " + ")))
    f1 <- as.formula(paste("y_make28 ~", paste(ev, collapse = " + ")))
    g0 <- suppressWarnings(glm(f0, family = binomial(), data = dm))
    g1 <- suppressWarnings(glm(f1, family = binomial(), data = dm))
    p_lrt48 <- tryCatch(as.numeric(anova(g0, g1, test = "Chisq")[2, "Pr(>Chi)"]), error = function(e) NA_real_)

    for (eval_s in list(
      list(lbl = "MIMIC-IV (48h Landmark OOB Discovery)", d = dm, off = 11L),
      list(lbl = "eICU-CRD (48h Landmark External Frozen)", d = de, off = 12L)
    )) {
      dd <- eval_s$d
      p0 <- as.numeric(predict(g0, newdata = dd, type = "response"))
      p1 <- as.numeric(predict(g1, newdata = dd, type = "response"))
      if (grepl("^eICU", eval_s$lbl) && sum(dd$y_make28) >= 5L) {
        lp0_e <- qlogis(pmin(0.9999, pmax(1e-4, p0)))
        lp1_e <- qlogis(pmin(0.9999, pmax(1e-4, p1)))
        off0 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(lp0_e), family = binomial())))[1]
        off1 <- coef(suppressWarnings(glm(dd$y_make28 ~ offset(lp1_e), family = binomial())))[1]
        if (is.finite(off0)) p0 <- plogis(lp0_e + off0)
        if (is.finite(off1)) p1 <- plogis(lp1_e + off1)
      }

      c_solo <- calc_auroc(dd$y_make28, dd$p_class3_48h)
      c0 <- calc_auroc(dd$y_make28, p0)
      c1 <- calc_auroc(dd$y_make28, p1)
      dc <- c1 - c0
      ni <- calc_cnri_idi(dd$y_make28, p0, p1)
      bt <- boot_inc_metrics_dual(
        dd$y_make28,
        function(idx) calc_auroc(dd$y_make28[idx], p0[idx]),
        function(idx) calc_auroc(dd$y_make28[idx], p1[idx]),
        NULL, NULL,
        p0, p1, cfg$bootstrap, cfg$seed + comp_spec$seed_base + eval_s$off
      )
      s_dc <- bt$q_p(bt$dc_uno_b, dc)
      s_nri <- bt$q_p(bt$cnri_b, ni$cnri)
      s_idi <- bt$q_p(bt$idi_b, ni$idi)

      inc48_rows[[length(inc48_rows) + 1L]] <- data.frame(
        model_comparison = comp_spec$comp_id,
        cohort = eval_s$lbl,
        endpoint_code = "landmark48_make28_post48h",
        endpoint_label = "Post-48h MAKE-28 Composite Endpoint",
        c_index_metric_primary = "Binary_AUROC",
        n_landmark_masked = mask_small_cell(nrow(dd)),
        n_events_masked = mask_small_cell(sum(dd$y_make28 == 1L)),
        c_index_pred_class3_alone = round(c_solo, 4),
        c_index_harrell_pred_class3_alone = NA_real_,
        c_index_clinical_ref = round(c0, 4),
        c_index_plus_pred_class3 = round(c1, 4),
        delta_c_index = round(dc, 4),
        delta_c_ci_lower95 = round(s_dc$lo, 4),
        delta_c_ci_upper95 = round(s_dc$hi, 4),
        delta_c_p_value = round(s_dc$p, 6),
        c_index_harrell_ref = NA_real_,
        c_index_harrell_plus_pred_class3 = NA_real_,
        delta_c_harrell = NA_real_,
        delta_c_harrell_ci_lower95 = NA_real_,
        delta_c_harrell_ci_upper95 = NA_real_,
        delta_c_harrell_p_value = NA_real_,
        nested_model_p_value = if (grepl("^MIMIC", eval_s$lbl)) round(p_lrt48, 6) else NA_real_,
        continuous_nri = round(ni$cnri, 4),
        cnri_ci_lower95 = round(s_nri$lo, 4),
        cnri_ci_upper95 = round(s_nri$hi, 4),
        cnri_p_value = round(s_nri$p, 6),
        idi = round(ni$idi, 5),
        idi_ci_lower95 = round(s_idi$lo, 5),
        idi_ci_upper95 = round(s_idi$hi, 5),
        idi_p_value = round(s_idi$p, 6),
        brier_clinical_ref = round(mean((dd$y_make28 - p0)^2), 5),
        brier_plus_pred_class3 = round(mean((dd$y_make28 - p1)^2), 5),
        stringsAsFactors = FALSE
      )

      if (comp_spec$comp_id == "vs_48h_Multivariable_Clinical_Benchmark") {
        mk_grid <- sort(unique(c(0.05, 0.15, seq(0.04, 0.50, by = 0.02))))
        dca48_rows[[length(dca48_rows) + 1L]] <- calc_dca_grid(
          dd$y_make28, p0, p1, mk_grid,
          eval_s$lbl, "landmark48_make28_post48h", "Post-48h MAKE-28 Composite Endpoint"
        )
      }
      dca48_key_rows[[length(dca48_key_rows) + 1L]] <- calc_dca_thresholds_boot_per1000(
        dd$y_make28, p0, p1, c(0.05, 0.10, 0.15),
        "48h_Landmark", comp_spec$comp_id,
        eval_s$lbl, "landmark48_make28_post48h", "Post-48h MAKE-28 Composite Endpoint",
        cfg$bootstrap, cfg$seed + comp_spec$seed_base + eval_s$off + 40L
      )
    }
  }

  list(
    inc48_df = bind_rows(inc48_rows),
    dca48_df = bind_rows(dca48_rows),
    dca48_key_df = bind_rows(dca48_key_rows)
  )
}

# ------------------------------------------------------------------------------
# Part 3: Strictly Time-Aligned Acetazolamide (CA Inhibitor) + Loop Diuretic Bridge
#         ("Phenotype Locked Before t0 -> New Acetazolamide Initiated After t0")
# ------------------------------------------------------------------------------
safe_num_col <- function(df, col_nm, default_val = NA_real_) {
  if (col_nm %in% names(df)) as.numeric(df[[col_nm]]) else rep(default_val, nrow(df))
}

safe_int_col <- function(df, col_nm, default_val = 0L) {
  if (col_nm %in% names(df)) {
    v <- as.integer(df[[col_nm]])
    ifelse(is.na(v), default_val, v)
  } else {
    rep(default_val, nrow(df))
  }
}

run_acetazolamide_translational_bridge <- function(m_traj, m_ts, e_traj, e_ts, m_pred_wide, e_pred_wide) {
  summarise_ts_blocks <- function(d_ts) {
    b0_24 <- d_ts %>%
      filter(window_idx %in% c(0L, 1L)) %>%
      group_by(cohort_stay_id) %>%
      summarise(
        uo_0_24h_ml = if (any(!is.na(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_,
        furo_0_24h_mg = sum(furosemide_eq_mg, na.rm = TRUE),
        sofa_0_24h = if (any(!is.na(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_,
        scr_24_ts = { v <- scr_mg_dl[!is.na(scr_mg_dl)]; if (length(v)) v[length(v)] else NA_real_ },
        .groups = "drop"
      )
    b0_48 <- d_ts %>%
      filter(window_idx %in% c(0L, 1L, 2L, 3L)) %>%
      group_by(cohort_stay_id) %>%
      summarise(
        uo_0_48h_ml = if (any(!is.na(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_,
        furo_0_48h_mg = sum(furosemide_eq_mg, na.rm = TRUE),
        sofa_0_48h = if (any(!is.na(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_,
        scr_48_ts = { v <- scr_mg_dl[!is.na(scr_mg_dl)]; if (length(v)) v[length(v)] else NA_real_ },
        .groups = "drop"
      )
    b24_72 <- d_ts %>%
      filter(window_idx %in% c(2L, 3L, 4L, 5L)) %>%
      group_by(cohort_stay_id) %>%
      summarise(
        uo_24_72h_per24h_ml = if (any(!is.na(urine_output_ml))) {
          sum(urine_output_ml, na.rm = TRUE) * (24.0 / max(12.0, sum(observed_window_hours[!is.na(urine_output_ml)], na.rm = TRUE)))
        } else NA_real_,
        deff_24_72h = if (sum(furosemide_eq_mg, na.rm = TRUE) > 0 && any(!is.na(urine_output_ml))) {
          sum(urine_output_ml, na.rm = TRUE) / (sum(furosemide_eq_mg, na.rm = TRUE) / 40.0)
        } else NA_real_,
        furo_24_72h_mg = sum(furosemide_eq_mg, na.rm = TRUE),
        .groups = "drop"
      )
    b48_72 <- d_ts %>%
      filter(window_idx %in% c(4L, 5L)) %>%
      group_by(cohort_stay_id) %>%
      summarise(
        uo_48_72h_per24h_ml = if (any(!is.na(urine_output_ml))) {
          sum(urine_output_ml, na.rm = TRUE) * (24.0 / max(12.0, sum(observed_window_hours[!is.na(urine_output_ml)], na.rm = TRUE)))
        } else NA_real_,
        deff_48_72h = if (sum(furosemide_eq_mg, na.rm = TRUE) > 0 && any(!is.na(urine_output_ml))) {
          sum(urine_output_ml, na.rm = TRUE) / (sum(furosemide_eq_mg, na.rm = TRUE) / 40.0)
        } else NA_real_,
        furo_48_72h_mg = sum(furosemide_eq_mg, na.rm = TRUE),
        .groups = "drop"
      )
    b0_24 %>%
      full_join(b0_48, by = "cohort_stay_id") %>%
      full_join(b24_72, by = "cohort_stay_id") %>%
      full_join(b48_72, by = "cohort_stay_id")
  }

  enrich_base <- function(d_traj, d_ts, d_pred, is_eicu_val) {
    ts_blk <- summarise_ts_blocks(d_ts)
    d_traj %>%
      inner_join(d_pred, by = "cohort_stay_id") %>%
      left_join(ts_blk, by = "cohort_stay_id") %>%
      mutate(is_eicu = as.numeric(is_eicu_val))
  }

  m_base <- enrich_base(m_traj, m_ts, m_pred_wide, 0.0)
  e_base <- enrich_base(e_traj, e_ts, e_pred_wide, 1.0)

  build_design_cohort <- function(df_b, t0_hr, frozen_imp = NULL) {
    disch_hr <- as.numeric(df_b$hosp_disch_hr_from_icu)
    ih_death_hr <- as.numeric(df_b$in_hosp_death_hr_from_icu)
    crrt_hr <- as.numeric(df_b$crrt_onset_hr)
    icu_los_hr <- safe_num_col(df_b, "icu_los_hours", disch_hr)

    alive_no_crrt <- (!is.na(disch_hr) & disch_hr > t0_hr) &
      (!is.na(icu_los_hr) & icu_los_hr > t0_hr) &
      (is.na(ih_death_hr) | ih_death_hr > t0_hr) &
      (is.na(crrt_hr) | crrt_hr > t0_hr)

    if (t0_hr == 24L) {
      acet_naive <- (safe_int_col(df_b, "acet_pre24h_flag", 0L) == 0L)
      post_loop <- (safe_int_col(df_b, "loop_24_72h_flag", 0L) == 1L) | (!is.na(df_b$furo_24_72h_mg) & df_b$furo_24_72h_mg > 0)
      exp_new <- as.integer(safe_int_col(df_b, "acet_new_24_72h_flag", 0L) == 1L & acet_naive)
      is_c3 <- as.integer(df_b$pred_class3_24h_locked == 1L)
      bicarb_raw <- safe_num_col(df_b, "bicarb_pre24h_mmol_l")
      ph_raw <- safe_num_col(df_b, "ph_pre24h")
      furo_pre <- ifelse(is.na(df_b$furo_0_24h_mg), 0.0, as.numeric(df_b$furo_0_24h_mg))
      uo_pre <- as.numeric(df_b$uo_0_24h_ml)
      scr_pre_raw <- coalesce(safe_num_col(df_b, "scr_24h_last_mg_dl"), as.numeric(df_b$scr_24_ts), as.numeric(df_b$baseline_scr_mg_dl))
      mv_pre <- safe_int_col(df_b, "mech_vent_pre24h_flag", safe_int_col(df_b, "mech_vent_flag", 0L))
      sofa_pre <- coalesce(as.numeric(df_b$sofa_0_24h), as.numeric(df_b$non_renal_sofa_w0), 0.0)
      uo_post <- as.numeric(df_b$uo_24_72h_per24h_ml)
      deff_post <- as.numeric(df_b$deff_24_72h)
      wrf_03 <- safe_int_col(df_b, "scr_rise_03_post24h", 0L)
    } else if (t0_hr == 48L) {
      acet_naive <- (safe_int_col(df_b, "acet_pre48h_flag", 0L) == 0L)
      post_loop <- (safe_int_col(df_b, "loop_48_72h_flag", 0L) == 1L) |
        (safe_int_col(df_b, "loop_72_120h_flag", 0L) == 1L) |
        (!is.na(df_b$furo_48_72h_mg) & df_b$furo_48_72h_mg > 0)
      exp_new <- as.integer(safe_int_col(df_b, "acet_new_48_96h_flag", 0L) == 1L & acet_naive)
      is_c3 <- as.integer(df_b$pred_class3_48h_locked == 1L)
      bicarb_raw <- safe_num_col(df_b, "bicarb_pre48h_mmol_l")
      ph_raw <- safe_num_col(df_b, "ph_pre48h")
      furo_pre <- ifelse(is.na(df_b$furo_0_48h_mg), 0.0, as.numeric(df_b$furo_0_48h_mg))
      uo_pre <- as.numeric(df_b$uo_0_48h_ml)
      scr_pre_raw <- coalesce(safe_num_col(df_b, "scr_48h_last_mg_dl"), as.numeric(df_b$scr_48_ts), as.numeric(df_b$baseline_scr_mg_dl))
      mv_pre <- safe_int_col(df_b, "mech_vent_pre48h_flag", safe_int_col(df_b, "mech_vent_flag", 0L))
      sofa_pre <- coalesce(as.numeric(df_b$sofa_0_48h), as.numeric(df_b$non_renal_sofa_w0), 0.0)
      uo_post <- coalesce(safe_num_col(df_b, "uo_48_96h_per24h_ml"), as.numeric(df_b$uo_48_72h_per24h_ml))
      deff_post <- as.numeric(df_b$deff_48_72h)
      wrf_03 <- safe_int_col(df_b, "scr_rise_03_post48h", 0L)
    } else {
      top_cls <- max(as.integer(df_b$traj_class), na.rm = TRUE)
      acet_naive <- (safe_int_col(df_b, "acetazolamide_72h_flag", 0L) == 0L)
      post_loop <- (safe_int_col(df_b, "loop_72_120h_flag", 0L) == 1L)
      exp_new <- as.integer(safe_int_col(df_b, "acet_new_72_120h_flag", 0L) == 1L & acet_naive)
      is_c3 <- as.integer(df_b$traj_class == top_cls)
      bicarb_raw <- safe_num_col(df_b, "bicarb_pre72h_mmol_l")
      ph_raw <- safe_num_col(df_b, "ph_pre72h")
      furo_pre <- ifelse(is.na(df_b$furosemide_eq_72h_mg), 0.0, as.numeric(df_b$furosemide_eq_72h_mg))
      uo_pre <- as.numeric(df_b$urine_output_72h_ml)
      scr_pre_raw <- coalesce(safe_num_col(df_b, "scr_72h_last_mg_dl"), as.numeric(df_b$scr_48_ts), as.numeric(df_b$baseline_scr_mg_dl))
      mv_pre <- safe_int_col(df_b, "mech_vent_flag", 0L)
      sofa_pre <- coalesce(as.numeric(df_b$non_renal_sofa_72h_max), as.numeric(df_b$non_renal_sofa_w0), 0.0)
      uo_post <- safe_num_col(df_b, "uo_72_120h_per24h_ml")
      deff_post <- rep(NA_real_, nrow(df_b))
      wrf_03 <- safe_int_col(df_b, "scr_rise_03_post72h", 0L)
    }

    keep <- alive_no_crrt & acet_naive & post_loop & !is.na(is_c3)
    sub <- df_b[keep, , drop = FALSE]
    bicarb_k <- bicarb_raw[keep]
    ph_k <- ph_raw[keep]
    uo_pre_k <- uo_pre[keep]
    scr_pre_k <- scr_pre_raw[keep]

    if (is.null(frozen_imp)) {
      frozen_imp <- list(
        bicarb = median(bicarb_k, na.rm = TRUE),
        ph = median(ph_k, na.rm = TRUE),
        uo_pre = median(uo_pre_k, na.rm = TRUE),
        scr_pre = median(scr_pre_k, na.rm = TRUE)
      )
      if (!is.finite(frozen_imp$bicarb)) frozen_imp$bicarb <- 25.0
      if (!is.finite(frozen_imp$ph)) frozen_imp$ph <- 7.38
      if (!is.finite(frozen_imp$uo_pre)) frozen_imp$uo_pre <- 1500.0
      if (!is.finite(frozen_imp$scr_pre)) frozen_imp$scr_pre <- 1.2
    }

    crrt_k <- as.numeric(sub$crrt_onset_hr)
    new_crrt_post <- as.integer(!is.na(crrt_k) & crrt_k > t0_hr)

    out <- data.frame(
      is_eicu = as.numeric(sub$is_eicu),
      acet_new = exp_new[keep],
      is_class3 = is_c3[keep],
      stratum = ifelse(is_c3[keep] == 1L, "Class_3_Persistent_Congestion", "Class_1_2_Non_Congestive"),
      bicarb_pre = ifelse(is.na(bicarb_k), frozen_imp$bicarb, bicarb_k),
      bicarb_miss = as.numeric(is.na(bicarb_k)),
      ph_pre_10 = (ifelse(is.na(ph_k), frozen_imp$ph, ph_k) - 7.40) * 10.0,
      ph_miss = as.numeric(is.na(ph_k)),
      log1p_furo_pre = log1p(pmax(0.0, furo_pre[keep]) / 40.0),
      uo_pre_L = ifelse(is.na(uo_pre_k), frozen_imp$uo_pre, pmax(0.0, uo_pre_k)) / 1000.0,
      log_scr_pre = log(pmax(0.2, ifelse(is.na(scr_pre_k) | scr_pre_k <= 0, frozen_imp$scr_pre, scr_pre_k))),
      mech_vent_pre = as.numeric(mv_pre[keep]),
      sofa_pre = sofa_pre[keep],
      age_10 = as.numeric(sub$age_years) / 10.0,
      male = ifelse(sub$gender == "M", 1.0, 0.0),
      ckd = ifelse(is.na(sub$baseline_ckd_flag), 0.0, as.numeric(sub$baseline_ckd_flag)),
      uo_post_24h = uo_post[keep],
      deff_post = deff_post[keep],
      wrf_scr_03 = wrf_03[keep],
      post_crrt = new_crrt_post,
      make28 = as.integer(sub$make28_in_hosp),
      stringsAsFactors = FALSE
    )
    list(data = out, frozen_imp = frozen_imp)
  }

  select_active_covs <- function(d_sub, max_k = 12L) {
    cand <- c(
      "bicarb_pre", "ph_pre_10", "log1p_furo_pre", "uo_pre_L", "log_scr_pre",
      "mech_vent_pre", "sofa_pre", "age_10", "male", "ckd", "bicarb_miss", "ph_miss", "is_eicu"
    )
    cand <- cand[cand %in% names(d_sub)]
    cand <- cand[vapply(cand, function(v) sd(d_sub[[v]], na.rm = TRUE) > 1e-7, logical(1))]
    head(cand, max(3L, min(length(cand), as.integer(max_k))))
  }

  fit_hc1_linear <- function(d_sub, y_col, min_exp = 5L) {
    d_ok <- d_sub[is.finite(d_sub[[y_col]]), , drop = FALSE]
    ne <- sum(d_ok$acet_new == 1L); nc <- sum(d_ok$acet_new == 0L)
    if (ne < min_exp || nc < 10L) return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    covs <- select_active_covs(d_ok, max_k = max(4L, floor(nrow(d_ok) / 12L)))
    fml <- as.formula(paste(y_col, "~ acet_new +", paste(covs, collapse = " + ")))
    fit <- tryCatch(lm(fml, data = d_ok), error = function(e) NULL)
    if (is.null(fit) || !("acet_new" %in% names(coef(fit))) || is.na(coef(fit)["acet_new"])) {
      return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    }
    V <- tryCatch(sandwich::vcovHC(fit, type = "HC1"), error = function(e) vcov(fit))
    b <- as.numeric(coef(fit)["acet_new"])
    se <- sqrt(max(1e-12, as.numeric(V["acet_new", "acet_new"])))
    list(est = round(b, 2), lo = round(b - 1.96 * se, 2), hi = round(b + 1.96 * se, 2), p = round(2.0 * pnorm(-abs(b / se)), 6))
  }

  fit_hc1_poisson_rr <- function(d_sub, y_col, min_exp = 5L) {
    d_ok <- d_sub[!is.na(d_sub[[y_col]]), , drop = FALSE]
    ne <- sum(d_ok$acet_new == 1L); nc <- sum(d_ok$acet_new == 0L)
    tot_ev <- sum(d_ok[[y_col]] == 1L)
    if (ne < min_exp || nc < 10L || tot_ev < 5L) return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    covs <- select_active_covs(d_ok, max_k = max(3L, min(11L, floor(tot_ev / 4L))))
    fml <- as.formula(paste(y_col, "~ acet_new +", paste(covs, collapse = " + ")))
    fit <- tryCatch(suppressWarnings(glm(fml, family = poisson(link = "log"), data = d_ok)), error = function(e) NULL)
    if (is.null(fit) || !isTRUE(fit$converged) || !("acet_new" %in% names(coef(fit))) || is.na(coef(fit)["acet_new"])) {
      return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    }
    V <- tryCatch(sandwich::vcovHC(fit, type = "HC1"), error = function(e) vcov(fit))
    b <- as.numeric(coef(fit)["acet_new"])
    se <- sqrt(max(1e-12, as.numeric(V["acet_new", "acet_new"])))
    if (!is.finite(b) || !is.finite(se) || abs(b) >= log(50.0) || se > 2.5) {
      return(list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    }
    list(est = round(exp(b), 4), lo = round(exp(b - 1.96 * se), 4), hi = round(exp(b + 1.96 * se), 4), p = round(2.0 * pnorm(-abs(b / se)), 6))
  }

  fit_interaction_p <- function(dat, y_col, is_binary = FALSE) {
    d_ok <- dat[is.finite(dat[[y_col]]), , drop = FALSE]
    if (sum(d_ok$acet_new == 1L & d_ok$is_class3 == 1L) < 5L || sum(d_ok$acet_new == 1L & d_ok$is_class3 == 0L) < 5L) {
      return(NA_real_)
    }
    if (is_binary) {
      ev_e1 <- sum(d_ok[[y_col]] == 1L & d_ok$acet_new == 1L & d_ok$is_class3 == 1L)
      ev_e0 <- sum(d_ok[[y_col]] == 1L & d_ok$acet_new == 1L & d_ok$is_class3 == 0L)
      ev_c1 <- sum(d_ok[[y_col]] == 1L & d_ok$acet_new == 0L & d_ok$is_class3 == 1L)
      ev_c0 <- sum(d_ok[[y_col]] == 1L & d_ok$acet_new == 0L & d_ok$is_class3 == 0L)
      if (min(ev_e1, ev_e0, ev_c1, ev_c0) < 1L) return(NA_real_)
    }
    covs <- select_active_covs(d_ok, max_k = 10L)
    fml <- as.formula(paste(y_col, "~ acet_new * is_class3 +", paste(covs, collapse = " + ")))
    fit <- if (is_binary) {
      tryCatch(suppressWarnings(glm(fml, family = poisson(link = "log"), data = d_ok)), error = function(e) NULL)
    } else {
      tryCatch(lm(fml, data = d_ok), error = function(e) NULL)
    }
    term <- "acet_new:is_class3"
    if (is.null(fit) || (is_binary && !isTRUE(fit$converged)) || !(term %in% names(coef(fit))) || is.na(coef(fit)[term])) {
      return(NA_real_)
    }
    V <- tryCatch(sandwich::vcovHC(fit, type = "HC1"), error = function(e) vcov(fit))
    b <- as.numeric(coef(fit)[term])
    se <- sqrt(max(1e-12, as.numeric(V[term, term])))
    if (!is.finite(b) || !is.finite(se) || (is_binary && (abs(b) >= log(50.0) || se > 2.5))) {
      return(NA_real_)
    }
    round(2.0 * pnorm(-abs(b / se)), 6)
  }

  fmt_bin_rate <- function(ev, n_tot) {
    if (n_tot < 10L) return("Suppressed (<10)")
    if (ev > 0L && ev < 10L) return(sprintf("<10 / %d", n_tot))
    sprintf("%s (%.1f%%)", mask_small_cell(ev), 100.0 * ev / n_tot)
  }

  design_specs <- list(
    list(
      t0 = 24L,
      design_id = "Landmark_24h_PreTreatment_Locked",
      design_label = "Primary 24h Landmark (0-24h Pre-Treatment Locked Class 3 -> New 24-72h Acetazolamide + Loop vs Loop Alone)",
      has_deff = TRUE
    ),
    list(
      t0 = 48L,
      design_id = "Landmark_48h_PreTreatment_Locked",
      design_label = "Co-Primary 48h Landmark (0-48h Pre-Treatment Locked Class 3 -> New 48-96h Acetazolamide + Loop vs Loop Alone)",
      has_deff = TRUE
    ),
    list(
      t0 = 72L,
      design_id = "Landmark_72h_PostTrajectory_NewInitiator",
      design_label = "Sensitivity 72h Landmark (Acetazolamide-Naive 0-72h Completed Trajectory -> New 72-120h Acetazolamide + Loop vs Loop Alone)",
      has_deff = FALSE
    )
  )

  all_bridge_rows <- list()
  audit_by_design <- list()

  for (dsp in design_specs) {
    m_d <- build_design_cohort(m_base, dsp$t0, NULL)
    e_d <- build_design_cohort(e_base, dsp$t0, m_d$frozen_imp)
    dm_a <- m_d$data
    de_a <- e_d$data
    dp_a <- bind_rows(dm_a, de_a)

    m_exp_n <- sum(dm_a$acet_new == 1L)
    e_exp_n <- sum(de_a$acet_new == 1L)
    both_ge_30 <- (m_exp_n >= 30L) && (e_exp_n >= 30L)

    audit_by_design[[dsp$design_id]] <- list(
      landmark_t0_hr = dsp$t0,
      mimic_iv_loop_diuretic_n_masked = mask_small_cell(nrow(dm_a)),
      mimic_iv_new_acetazolamide_plus_loop_n_masked = mask_small_cell(m_exp_n),
      mimic_iv_class3_new_acetazolamide_n_masked = mask_small_cell(sum(dm_a$acet_new == 1L & dm_a$is_class3 == 1L)),
      eicu_crd_loop_diuretic_n_masked = mask_small_cell(nrow(de_a)),
      eicu_crd_new_acetazolamide_plus_loop_n_masked = mask_small_cell(e_exp_n),
      eicu_crd_class3_new_acetazolamide_n_masked = mask_small_cell(sum(de_a$acet_new == 1L & de_a$is_class3 == 1L)),
      both_databases_meet_ge30_threshold = both_ge_30
    )

    for (coh_s in list(
      list(lbl = "MIMIC-IV (Discovery)", dat = dm_a),
      list(lbl = "eICU-CRD (190 Hospitals)", dat = de_a),
      list(lbl = "Pooled Dual-ICU Cohort", dat = dp_a)
    )) {
      dat <- coh_s$dat
      suff_30 <- (sum(dat$acet_new == 1L) >= 30L)
      p_int_uo <- if (suff_30) fit_interaction_p(dat, "uo_post_24h", FALSE) else NA_real_
      p_int_wrf <- if (suff_30) fit_interaction_p(dat, "wrf_scr_03", TRUE) else NA_real_
      p_int_crrt <- if (suff_30) fit_interaction_p(dat, "post_crrt", TRUE) else NA_real_
      p_int_mk <- if (suff_30) fit_interaction_p(dat, "make28", TRUE) else NA_real_

      for (st_val in c("All_Loop_Diuretic_CRS1", "Class_3_Persistent_Congestion", "Class_1_2_Non_Congestive")) {
        sub <- if (st_val == "All_Loop_Diuretic_CRS1") dat else dat[dat$stratum == st_val, , drop = FALSE]
        ne <- sum(sub$acet_new == 1L); nc <- sum(sub$acet_new == 0L)

        # (1) Post-Landmark Subsequent Urine Output (mL/24h)
        sub_u <- sub[is.finite(sub$uo_post_24h), , drop = FALSE]
        r_u <- if (suff_30) fit_hc1_linear(sub_u, "uo_post_24h") else list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
        all_bridge_rows[[length(all_bridge_rows) + 1L]] <- data.frame(
          design_id = dsp$design_id,
          design_label = dsp$design_label,
          cohort = coh_s$lbl,
          phenotype_stratum = st_val,
          endpoint_code = "subsequent_urine_output_ml_24h",
          endpoint_label = "Post-Landmark Subsequent Urine Output (mL/24h, Acid-Base & Diuretic Adjusted)",
          effect_scale = "Adjusted_Beta_mL_per_24h",
          sufficient_power_cohort_ge30 = suff_30,
          both_databases_ge30 = both_ge_30,
          n_acetazolamide_loop_masked = mask_small_cell(sum(sub_u$acet_new == 1L)),
          n_loop_alone_masked = mask_small_cell(sum(sub_u$acet_new == 0L)),
          exposed_events_masked = "NA",
          control_events_masked = "NA",
          exposed_summary = fmt_med_iqr(sub_u$uo_post_24h[sub_u$acet_new == 1L]),
          control_summary = fmt_med_iqr(sub_u$uo_post_24h[sub_u$acet_new == 0L]),
          estimate = r_u$est, ci_lower95 = r_u$lo, ci_upper95 = r_u$hi, p_value = r_u$p,
          p_interaction_class3 = if (st_val != "All_Loop_Diuretic_CRS1") p_int_uo else NA_real_,
          stringsAsFactors = FALSE
        )

        # (2) Post-Landmark Diuretic Efficiency (mL per 40 mg Furosemide Eq)
        if (isTRUE(dsp$has_deff)) {
          sub_de <- sub[is.finite(sub$deff_post), , drop = FALSE]
          r_d <- if (suff_30) fit_hc1_linear(sub_de, "deff_post") else list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
          all_bridge_rows[[length(all_bridge_rows) + 1L]] <- data.frame(
            design_id = dsp$design_id,
            design_label = dsp$design_label,
            cohort = coh_s$lbl,
            phenotype_stratum = st_val,
            endpoint_code = "subsequent_diuretic_efficiency_ml_40mg",
            endpoint_label = "Post-Landmark Diuretic Efficiency (mL / 40 mg Furosemide Eq)",
            effect_scale = "Adjusted_Beta_mL_per_40mg",
            sufficient_power_cohort_ge30 = suff_30,
            both_databases_ge30 = both_ge_30,
            n_acetazolamide_loop_masked = mask_small_cell(sum(sub_de$acet_new == 1L)),
            n_loop_alone_masked = mask_small_cell(sum(sub_de$acet_new == 0L)),
            exposed_events_masked = "NA",
            control_events_masked = "NA",
            exposed_summary = fmt_med_iqr(sub_de$deff_post[sub_de$acet_new == 1L]),
            control_summary = fmt_med_iqr(sub_de$deff_post[sub_de$acet_new == 0L]),
            estimate = r_d$est, ci_lower95 = r_d$lo, ci_upper95 = r_d$hi, p_value = r_d$p,
            p_interaction_class3 = NA_real_,
            stringsAsFactors = FALSE
          )
        }

        # (3) Dual Renal Safety Endpoint 1: Short-Term SCr Elevation >= 0.3 mg/dL Post-Landmark
        ev_w_e <- sum(sub$wrf_scr_03[sub$acet_new == 1L] == 1L, na.rm = TRUE)
        ev_w_c <- sum(sub$wrf_scr_03[sub$acet_new == 0L] == 1L, na.rm = TRUE)
        r_w <- if (suff_30) fit_hc1_poisson_rr(sub, "wrf_scr_03") else list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
        all_bridge_rows[[length(all_bridge_rows) + 1L]] <- data.frame(
          design_id = dsp$design_id,
          design_label = dsp$design_label,
          cohort = coh_s$lbl,
          phenotype_stratum = st_val,
          endpoint_code = "worsening_scr_ge_03_mg_dl",
          endpoint_label = "Post-Landmark Short-Term Creatinine Rise >= 0.3 mg/dL (Renal Safety)",
          effect_scale = "Adjusted_RR",
          sufficient_power_cohort_ge30 = suff_30,
          both_databases_ge30 = both_ge_30,
          n_acetazolamide_loop_masked = mask_small_cell(ne),
          n_loop_alone_masked = mask_small_cell(nc),
          exposed_events_masked = mask_small_cell(ev_w_e),
          control_events_masked = mask_small_cell(ev_w_c),
          exposed_summary = fmt_bin_rate(ev_w_e, ne),
          control_summary = fmt_bin_rate(ev_w_c, nc),
          estimate = r_w$est, ci_lower95 = r_w$lo, ci_upper95 = r_w$hi, p_value = r_w$p,
          p_interaction_class3 = if (st_val != "All_Loop_Diuretic_CRS1") p_int_wrf else NA_real_,
          stringsAsFactors = FALSE
        )

        # (4) Dual Renal Safety Endpoint 2: Post-Landmark New-Onset In-Hospital CRRT
        ev_r_e <- sum(sub$post_crrt[sub$acet_new == 1L] == 1L, na.rm = TRUE)
        ev_r_c <- sum(sub$post_crrt[sub$acet_new == 0L] == 1L, na.rm = TRUE)
        r_crrt <- if (suff_30) fit_hc1_poisson_rr(sub, "post_crrt") else list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
        all_bridge_rows[[length(all_bridge_rows) + 1L]] <- data.frame(
          design_id = dsp$design_id,
          design_label = dsp$design_label,
          cohort = coh_s$lbl,
          phenotype_stratum = st_val,
          endpoint_code = "post_landmark_new_crrt",
          endpoint_label = "Post-Landmark New-Onset In-Hospital CRRT (Dialysis Safety)",
          effect_scale = "Adjusted_RR",
          sufficient_power_cohort_ge30 = suff_30,
          both_databases_ge30 = both_ge_30,
          n_acetazolamide_loop_masked = mask_small_cell(ne),
          n_loop_alone_masked = mask_small_cell(nc),
          exposed_events_masked = mask_small_cell(ev_r_e),
          control_events_masked = mask_small_cell(ev_r_c),
          exposed_summary = fmt_bin_rate(ev_r_e, ne),
          control_summary = fmt_bin_rate(ev_r_c, nc),
          estimate = r_crrt$est, ci_lower95 = r_crrt$lo, ci_upper95 = r_crrt$hi, p_value = r_crrt$p,
          p_interaction_class3 = if (st_val != "All_Loop_Diuretic_CRS1") p_int_crrt else NA_real_,
          stringsAsFactors = FALSE
        )

        # (5) Post-Landmark In-Hospital MAKE-28 Composite
        ev_m_e <- sum(sub$make28[sub$acet_new == 1L] == 1L, na.rm = TRUE)
        ev_m_c <- sum(sub$make28[sub$acet_new == 0L] == 1L, na.rm = TRUE)
        r_m <- if (suff_30) fit_hc1_poisson_rr(sub, "make28") else list(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_)
        all_bridge_rows[[length(all_bridge_rows) + 1L]] <- data.frame(
          design_id = dsp$design_id,
          design_label = dsp$design_label,
          cohort = coh_s$lbl,
          phenotype_stratum = st_val,
          endpoint_code = "make28_in_hosp",
          endpoint_label = "Post-Landmark In-Hospital MAKE-28 Composite (Clinical Outcome)",
          effect_scale = "Adjusted_RR",
          sufficient_power_cohort_ge30 = suff_30,
          both_databases_ge30 = both_ge_30,
          n_acetazolamide_loop_masked = mask_small_cell(ne),
          n_loop_alone_masked = mask_small_cell(nc),
          exposed_events_masked = mask_small_cell(ev_m_e),
          control_events_masked = mask_small_cell(ev_m_c),
          exposed_summary = fmt_bin_rate(ev_m_e, ne),
          control_summary = fmt_bin_rate(ev_m_c, nc),
          estimate = r_m$est, ci_lower95 = r_m$lo, ci_upper95 = r_m$hi, p_value = r_m$p,
          p_interaction_class3 = if (st_val != "All_Loop_Diuretic_CRS1") p_int_mk else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  prim_a <- audit_by_design[["Landmark_24h_PreTreatment_Locked"]]
  sample_audit <- list(
    primary_design_id = "Landmark_24h_PreTreatment_Locked",
    mimic_iv_loop_diuretic_n_masked = prim_a$mimic_iv_loop_diuretic_n_masked,
    mimic_iv_acetazolamide_plus_loop_icu_n_masked = prim_a$mimic_iv_new_acetazolamide_plus_loop_n_masked,
    mimic_iv_class3_acetazolamide_n_masked = prim_a$mimic_iv_class3_new_acetazolamide_n_masked,
    eicu_crd_loop_diuretic_n_masked = prim_a$eicu_crd_loop_diuretic_n_masked,
    eicu_crd_acetazolamide_plus_loop_icu_n_masked = prim_a$eicu_crd_new_acetazolamide_plus_loop_n_masked,
    eicu_crd_class3_acetazolamide_n_masked = prim_a$eicu_crd_class3_new_acetazolamide_n_masked,
    both_databases_meet_ge30_threshold = prim_a$both_databases_meet_ge30_threshold,
    by_landmark_design = audit_by_design
  )

  list(bridge_df = bind_rows(all_bridge_rows), sample_audit = sample_audit)
}

# ------------------------------------------------------------------------------
# Main Driver
# ------------------------------------------------------------------------------
main <- function() {
  cfg <- parse_cli_args()
  set.seed(cfg$seed)
  dir.create(cfg$aggregates_dir, recursive = TRUE, showWarnings = FALSE)

  proc_mode <- file.path(cfg$processed_root, cfg$mode)
  m_traj <- read_pq(file.path(proc_mode, "mimic", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_traj <- read_pq(file.path(proc_mode, "eicu", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  m_ts <- read_pq(file.path(proc_mode, "mimic", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_ts <- read_pq(file.path(proc_mode, "eicu", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))

  inc_res <- run_72h_incremental_prognostic_value(m_traj, e_traj, cfg)
  write.csv(inc_res$inc_df, file.path(cfg$aggregates_dir, "landmark_72h_incremental_value.csv"), row.names = FALSE)
  write.csv(inc_res$dca_df, file.path(cfg$aggregates_dir, "landmark_72h_dca_curves.csv"), row.names = FALSE)

  early_res <- run_early_class3_prediction(m_traj, m_ts, e_traj, e_ts, cfg)
  write.csv(early_res$pred_df, file.path(cfg$aggregates_dir, "early_24h_48h_class3_prediction.csv"), row.names = FALSE)
  write.csv(early_res$curve_df, file.path(cfg$aggregates_dir, "early_24h_48h_roc_prc_curves.csv"), row.names = FALSE)

  lm48_res <- run_48h_landmark_clinical_evaluation(
    m_traj, m_ts, e_traj, e_ts, early_res$m_pred_wide, early_res$e_pred_wide, cfg
  )
  write.csv(lm48_res$inc48_df, file.path(cfg$aggregates_dir, "landmark_48h_clinical_incremental_value.csv"), row.names = FALSE)
  write.csv(lm48_res$dca48_df, file.path(cfg$aggregates_dir, "landmark_48h_dca_curves.csv"), row.names = FALSE)

  dca_thresholds_all <- bind_rows(lm48_res$dca48_key_df, inc_res$dca_key_df)
  write.csv(dca_thresholds_all, file.path(cfg$aggregates_dir, "landmark_dca_thresholds_per1000.csv"), row.names = FALSE)

  acet_res <- run_acetazolamide_translational_bridge(
    m_traj, m_ts, e_traj, e_ts, early_res$m_pred_wide, early_res$e_pred_wide
  )
  write.csv(acet_res$bridge_df, file.path(cfg$aggregates_dir, "acetazolamide_loop_bridge_results.csv"), row.names = FALSE)

  payload <- list(
    report_version = "2.0.0",
    generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    execution_mode = cfg$mode,
    privacy_guard = list(
      individual_rows_exported = FALSE,
      extrema_excluded = TRUE,
      small_cell_threshold = 10L
    ),
    frozen_early_class3_thresholds = early_res$frozen_thresholds,
    landmark_48h_clinical_incremental_value = lm48_res$inc48_df,
    landmark_72h_incremental_value = inc_res$inc_df,
    landmark_dca_thresholds_per1000 = dca_thresholds_all,
    early_24h_48h_class3_prediction = early_res$pred_df,
    acetazolamide_sample_audit = acet_res$sample_audit,
    acetazolamide_translational_bridge = acet_res$bridge_df
  )
  assert_no_forbidden_keys(payload)
  writeLines(
    jsonlite::toJSON(payload, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"),
    con = file.path(cfg$aggregates_dir, "incremental_and_bridge_summary.json")
  )

  cat(sprintf(
    "[CRS1-Incremental-Bridge] Completed mode=%s | Inc48=%d | Inc72=%d | EarlyPred=%d | BridgeRows=%d | Acet24h_Both_GE30=%s\n",
    cfg$mode, nrow(lm48_res$inc48_df), nrow(inc_res$inc_df), nrow(early_res$pred_df),
    nrow(acet_res$bridge_df), as.character(acet_res$sample_audit$both_databases_meet_ge30_threshold)
  ))
}

main()
