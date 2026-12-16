#!/usr/bin/env Rscript
# ==============================================================================
# export_eclinmed_plot_data.R
# Read-only aggregate plot-coordinate exporter for eClinicalMedicine (MIMIC-IV & eICU-CRD).
#
# Exports ONLY cohort-level aggregate coordinates (zero patient IDs, zero
# timestamps, zero clinical extrema; counts 1-9 masked as "<10"):
#   1. 48h & 72h landmark flow counts (authoritative audit_01 boundary: !is.na(hosp_disch_hr_from_icu) & >72h)
#   2. Invasive CVP (>12 mmHg) & RPP (<60 mmHg) by subtype (Fig 3a)
#   3. 72h landmark definite_acute_krt_28d (dual competing: death + alive discharge)
#      Fine-Gray CIF step curves (0..600h), risk tables, & authoritative adjusted sHR (Fig 3b/3c)
#   4. 48h landmark pure-frozen calibration bins, DCA curves (1%-25%), & alert workload (100/150 per 1,000)
#      for Strategies a (KDIGO), b (9-var), c (9-var + Class 3), d1 (direct Logistic), d2 (direct GRF) (Fig 4a/4b/4c)
#
# Usage:
#   .r-env/bin/Rscript src/eclinmed/export_eclinmed_plot_data.R --mode mock
#   .r-env/bin/Rscript src/eclinmed/export_eclinmed_plot_data.R --mode real
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(grf)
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
OUTDIR <- get_arg("--outdir", "submission_eclinicalmedicine/plot_data")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
MODEL_DIR <- file.path("models", "frozen", MODE)

source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/02_competing_risk.R",
  keep = c("prepare_covariate_columns", "build_cov_matrix")
)
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c("calc_auroc", "calc_harrell_cindex", "calc_uno_fg_ipcw_cindex",
           "extract_early_window_features", "prepare_48h_landmark_features")
)

SMALL_CELL <- 10L
mask_n <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (n > 0L && n < SMALL_CELL) "<10" else n
}
med_iqr_masked <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < SMALL_CELL) return(list(n_masked = mask_n(n), median = NULL, q25 = NULL, q75 = NULL))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_n(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}

# --- 1. Call shared Round-2 DuckDB prep helper into 0700 temp dir ---
tmp_dir <- tempfile("eclinmed_us_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
rc <- system2(py_bin, c("src/audit/audit_round2_prep.py", "--mode", MODE, "--tmp-dir", tmp_dir))
if (rc != 0L) stop("audit_round2_prep.py failed with exit code ", rc)

m_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_krt.parquet")))
e_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_krt_hosp.parquet")))

m_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>% left_join(m_krt, by = "cohort_stay_id")
m_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% m_coh$cohort_stay_id)
e_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>% left_join(e_krt, by = "cohort_stay_id") %>% filter(!is.na(hospitalid))
e_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% e_coh$cohort_stay_id)

# --- Helper: Invasive CVP & RPP summary by subtype (Fig 3a) ---
summarise_hemo <- function(coh_df, lng_df) {
  j <- lng_df %>% inner_join(coh_df %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id") %>%
    mutate(rpp_mmhg = ifelse(is.finite(map_mmhg) & is.finite(cvp_mmhg), map_mmhg - cvp_mmhg, NA_real_))
  pat <- j %>% group_by(cohort_stay_id, traj_class) %>% summarise(
    cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
    rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )
  by_cls <- setNames(lapply(1:3, function(k) {
    pk <- pat[pat$traj_class == k, , drop = FALSE]
    wk <- j[j$traj_class == k, , drop = FALSE]
    nc <- sum(is.finite(wk$cvp_mmhg)); nr <- sum(is.finite(wk$rpp_mmhg))
    list(
      cvp_patient_median = med_iqr_masked(pk$cvp_med, 1),
      rpp_patient_median = med_iqr_masked(pk$rpp_med, 1),
      cvp_windows_gt12_pct = if (nc >= SMALL_CELL) round(100 * mean(wk$cvp_mmhg[is.finite(wk$cvp_mmhg)] > 12), 1) else NULL,
      rpp_windows_lt60_pct = if (nr >= SMALL_CELL) round(100 * mean(wk$rpp_mmhg[is.finite(wk$rpp_mmhg)] < 60), 1) else NULL
    )
  }), paste0("Class_", 1:3))
  kw_cvp <- tryCatch(signif(kruskal.test(cvp_med ~ factor(traj_class), data = pat)$p.value, 4), error = function(e) NA_real_)
  kw_rpp <- tryCatch(signif(kruskal.test(rpp_med ~ factor(traj_class), data = pat)$p.value, 4), error = function(e) NA_real_)
  list(by_class = by_cls, kw_p_cvp = kw_cvp, kw_p_rpp = kw_rpp)
}

# --- Helper: Authoritative 72h Landmark Flow, CIF Curves (0..600h), Risk Table & Adjusted sHR ---
build_lm72_cif <- function(coh_df, db_lbl) {
  disch_hr <- as.numeric(coh_df$hosp_disch_hr_from_icu)
  death_hr <- as.numeric(coh_df$in_hosp_death_hr_from_icu)
  krt_hr   <- as.numeric(coh_df$acute_krt_onset_hr)

  early_krt48 <- !is.na(krt_hr) & krt_hr <= 48.0
  early_exit48 <- !early_krt48 & (is.na(disch_hr) | disch_hr <= 48.0 | (!is.na(death_hr) & death_hr <= 48.0))
  n_lm48 <- sum(!early_krt48 & !early_exit48)

  early_krt72 <- !is.na(krt_hr) & krt_hr <= 72.0
  early_exit72 <- !early_krt72 & (is.na(disch_hr) | disch_hr <= 72.0 | (!is.na(death_hr) & death_hr <= 72.0))
  keep72 <- !early_krt72 & !early_exit72

  lm <- coh_df[keep72, , drop = FALSE] %>%
    prepare_covariate_columns() %>%
    mutate(
      krt_v = as.numeric(acute_krt_onset_hr),
      hosp_end = ifelse(death_in_hosp == 1 & !is.na(in_hosp_death_hr_from_icu),
                        as.numeric(in_hosp_death_hr_from_icu), as.numeric(hosp_disch_hr_from_icu)),
      ev_28d = as.integer(!is.na(krt_v) & krt_v > 72.0 & krt_v <= 672.0),
      death_comp = as.integer(ev_28d == 0L & death_in_hosp == 1 & !is.na(hosp_end) & hosp_end <= 672.0),
      disch_comp = as.integer(ev_28d == 0L & death_in_hosp == 0 & !is.na(hosp_end) & hosp_end < 672.0),
      ftime = pmax(0.05, pmin(672.0, ifelse(ev_28d == 1L, krt_v, hosp_end)) - 72.0),
      fstat_dual = case_when(ev_28d == 1L ~ 1L, death_comp == 1L | disch_comp == 1L ~ 2L, TRUE ~ 0L)
    ) %>%
    filter(!is.na(traj_class) & !is.na(age_per_10yr) & is.finite(ftime))

  # Evaluate CIF on uniform 24h grid from 0 to 600h (representing 72h..672h)
  ci_obj <- cmprsk::cuminc(ftime = lm$ftime, fstatus = lm$fstat_dual, group = lm$traj_class, cencode = 0)
  grid_t <- seq(0, 600, by = 24)
  cif_curves <- setNames(lapply(1:3, function(k) {
    nm <- paste0(k, " 1")
    if (!(nm %in% names(ci_obj))) return(data.frame(time_hr = grid_t, cif_pct = rep(0.0, length(grid_t))))
    ct <- ci_obj[[nm]]$time; ce <- ci_obj[[nm]]$est
    vals <- vapply(grid_t, function(tg) {
      idx <- which(ct <= tg)
      if (length(idx) == 0L) 0.0 else round(100.0 * ce[max(idx)], 2)
    }, numeric(1))
    data.frame(time_hr = grid_t, cif_pct = vals)
  }), paste0("Class_", 1:3))

  gray_p <- tryCatch(signif(as.numeric(ci_obj$Tests[1, "pv"]), 4), error = function(e) NA_real_)

  # Risk table at 0, 120, 240, 360, 480, 600h
  rt_grid <- c(0, 120, 240, 360, 480, 600)
  risk_table <- setNames(lapply(1:3, function(k) {
    dk <- lm[lm$traj_class == k, , drop = FALSE]
    setNames(lapply(rt_grid, function(tg) mask_n(sum(dk$ftime >= tg))), paste0("h", rt_grid))
  }), paste0("Class_", 1:3))

  # Authoritative 6-covariate Fine-Gray sHR (build_cov_matrix, identical to audit_01)
  X_traj <- cbind(c2 = as.numeric(lm$traj_class == 2L), c3 = as.numeric(lm$traj_class == 3L))
  X_cov <- build_cov_matrix(lm, include_map_covariate = FALSE)
  X_adj <- cbind(X_traj, X_cov)
  fg <- tryCatch(cmprsk::crr(lm$ftime, lm$fstat_dual, X_adj, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  shr_res <- if (!is.null(fg) && isTRUE(fg$converged) && "c3" %in% names(fg$coef)) {
    j <- match("c3", names(fg$coef)); b <- as.numeric(fg$coef[j]); se <- sqrt(as.numeric(fg$var[j, j]))
    list(adj_sHR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  } else list(note = "crr_failed")

  list(
    database = db_lbl,
    flow = list(
      n_trajectory_assigned_masked = mask_n(nrow(coh_df)),
      n_excluded_early_krt_le48h_masked = mask_n(sum(early_krt48)),
      n_excluded_early_exit_le48h_masked = mask_n(sum(early_exit48)),
      n_landmark_48h_masked = mask_n(n_lm48),
      n_excluded_early_krt_le72h_masked = mask_n(sum(early_krt72)),
      n_excluded_early_exit_le72h_masked = mask_n(sum(early_exit72)),
      n_landmark_72h_masked = mask_n(nrow(lm)),
      n_events_post72h_28d_masked = mask_n(sum(lm$ev_28d == 1L))
    ),
    grays_test_p = gray_p,
    cif_curves_0_to_600h = cif_curves,
    risk_table_at_risk_masked = risk_table,
    authoritative_adj_sHR_c3_vs_c1 = shr_res
  )
}

# --- Helper: 48h Pure-Frozen Calibration Bins, DCA (1%-25%), & Alert Workload in eICU ---
build_eicu_48h_coords <- function() {
  early_rds <- file.path(MODEL_DIR, "mimic_early_class3_models.rds")
  dirm_rds  <- file.path(MODEL_DIR, "audit_05_direct_krt_models.rds")
  if (!file.exists(early_rds) || !file.exists(dirm_rds)) {
    stop("Missing frozen models for 48h coordinates: run Audit 5 first.")
  }
  EARLY <- readRDS(early_rds); DIRM <- readRDS(dirm_rds)
  H48 <- EARLY$windows[["48h"]]

  ef <- extract_early_window_features(e_coh, e_lng, max_win_idx = 3L, frozen_meds = H48$frozen_meds)$data
  fcols17 <- DIRM$feature_cols_17
  X17 <- ef[, fcols17, drop = FALSE]
  for (cn in fcols17) { v <- as.numeric(X17[[cn]]); v[!is.finite(v)] <- median(v, na.rm = TRUE); v[!is.finite(v)] <- 0; X17[[cn]] <- v }
  p_c3 <- as.numeric(predict(H48$forest, newdata = as.matrix(X17))$predictions[, "1"])
  pw <- data.frame(cohort_stay_id = ef$cohort_stay_id, p_class3_48h = p_c3)

  e_use <- e_coh; e_use$crrt_onset_hr <- e_use$acute_krt_onset_hr
  lm48 <- prepare_48h_landmark_features(e_use, e_lng, pw, frozen_meds = DIRM$frozen_meds_lm48)$data
  X17_48 <- X17[match(lm48$cohort_stay_id, ef$cohort_stay_id), fcols17, drop = FALSE]

  t_krt <- as.numeric(lm48$crrt_onset_hr)
  t_dth <- ifelse(lm48$death_in_hosp == 1 & is.finite(lm48$in_hosp_death_hr_from_icu), as.numeric(lm48$in_hosp_death_hr_from_icu), NA_real_)
  t_dsc <- ifelse(is.finite(lm48$hosp_disch_hr_from_icu), as.numeric(lm48$hosp_disch_hr_from_icu), 672.0)
  k1 <- is.finite(t_krt) & t_krt > 48 & t_krt <= 672
  k2 <- is.finite(t_dth) & t_dth > 48 & t_dth <= 672
  k3 <- !k2 & is.finite(t_dsc) & t_dsc > 48 & t_dsc <= 672
  t1 <- ifelse(k1, t_krt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_dsc, Inf)
  tev <- pmin(t1, t2, t3, 672.0)
  st48 <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
  tm48 <- pmax(0.05, tev - 48.0)
  y48  <- as.integer(st48 == 1L)
  lead_hr <- ifelse(y48 == 1L, pmax(0.0, t_krt - 48.0), NA_real_)

  pred_fg <- function(m_obj) {
    Xm <- as.matrix(lm48[, m_obj$vars, drop = FALSE])
    lp <- as.numeric(Xm %*% as.numeric(m_obj$coef))
    p  <- pmin(0.999, pmax(1e-4, 1.0 - exp(-m_obj$bh0_624 * exp(pmin(pmax(lp, -8.0), 8.0)))))
    list(lp = lp, p = p)
  }
  pred_glm <- function(cf, df_x) {
    lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(df_x))
    for (nm in setdiff(names(cf), "(Intercept)")) {
      v <- as.numeric(cf[[nm]]); if (is.finite(v) && nm %in% names(df_x)) lp <- lp + v * as.numeric(df_x[[nm]])
    }
    p <- pmin(0.999, pmax(1e-4, plogis(lp)))
    list(lp = qlogis(p), p = p)
  }
  p_d2_v <- pmin(0.999, pmax(1e-4, as.numeric(predict(DIRM$fit_d2_grf, newdata = as.matrix(X17_48))$predictions[, "1"])))

  strats <- list(
    strategy_a_kdigo = pred_fg(DIRM$mod_a_fg),
    strategy_b_9var  = pred_fg(DIRM$mod_b_fg),
    strategy_c_9var_plus_c3 = pred_fg(DIRM$mod_c_fg),
    strategy_d1_direct_logistic = pred_glm(DIRM$fit_d1_coef, X17_48),
    strategy_d2_direct_grf = list(lp = qlogis(p_d2_v), p = p_d2_v)
  )

  dca_pts <- seq(0.01, 0.25, by = 0.01)
  n <- length(y48)
  treat_all_nb <- vapply(dca_pts, function(pt) round(1000.0 * (mean(y48) - (1 - mean(y48)) * (pt / (1 - pt))), 2), numeric(1))

  out_strats <- lapply(names(strats), function(sn) {
    pr <- strats[[sn]]$p; lp <- strats[[sn]]$lp
    # Calibration quintile bins (min 10 obs per bin)
    brks <- unique(quantile(pr, probs = seq(0, 1, by = 0.2)))
    if (length(brks) < 3L) {
      cal_bins <- data.frame(bin = 1L, n_masked = mask_n(n), mean_pred_pct = round(100 * mean(pr), 2), obs_rate_pct = round(100 * mean(y48), 2))
    } else {
      grp <- cut(pr, breaks = brks, include.lowest = TRUE, labels = FALSE)
      cal_bins <- bind_rows(lapply(sort(unique(grp)), function(g) {
        idx <- which(grp == g)
        if (length(idx) < SMALL_CELL) return(NULL)
        data.frame(bin = as.integer(g), n_masked = mask_n(length(idx)),
                   mean_pred_pct = round(100 * mean(pr[idx]), 2), obs_rate_pct = round(100 * mean(y48[idx]), 2))
      }))
    }
    dca_nb <- vapply(dca_pts, function(pt) {
      tp <- sum(pr >= pt & y48 == 1L); fp <- sum(pr >= pt & y48 == 0L)
      round(1000.0 * ((tp / n) - (fp / n) * (pt / (1 - pt))), 2)
    }, numeric(1))

    wl_fn <- function(rate) {
      k_a <- max(1L, as.integer(round(n * rate / 1000.0)))
      ord <- order(pr, decreasing = TRUE)
      fl <- rep(FALSE, n); fl[ord[seq_len(min(k_a, n))]] <- TRUE
      tp <- sum(fl & y48 == 1L); fp <- sum(fl & y48 == 0L); fn <- sum(!fl & y48 == 1L)
      list(
        alert_budget_per1000 = rate,
        tp_per1000 = round(1000 * tp / n, 1), fp_per1000 = round(1000 * fp / n, 1), fn_per1000 = round(1000 * fn / n, 1),
        ppv_pct = round(if ((tp + fp) > 0) 100 * tp / (tp + fp) else NA_real_, 2),
        sensitivity_pct = round(if ((tp + fn) > 0) 100 * tp / (tp + fn) else NA_real_, 2),
        lead_time_hr = med_iqr_masked(lead_hr[fl & y48 == 1L], 1)
      )
    }

    list(
      uno_ipcw_cindex = round(calc_uno_fg_ipcw_cindex(tm48, st48, lp, tau = 624.0), 4),
      harrell_cindex = round(calc_harrell_cindex(tm48, st48, lp), 4),
      oe_ratio = round(sum(y48) / max(1e-6, sum(pr)), 4),
      brier_score = round(mean((y48 - pr)^2), 4),
      calibration_bins = cal_bins,
      dca_net_benefit_per1000 = data.frame(threshold_pct = round(100 * dca_pts, 0), net_benefit_per1000 = dca_nb),
      workload_100 = wl_fn(100),
      workload_150 = wl_fn(150)
    )
  })
  names(out_strats) <- names(strats)

  list(
    n_lm48_masked = mask_n(n),
    events_28d_masked = mask_n(sum(y48 == 1L)),
    treat_all_dca = data.frame(threshold_pct = round(100 * dca_pts, 0), net_benefit_per1000 = treat_all_nb),
    strategies = out_strats
  )
}

cat("[eClinMed-US] Computing hemodynamic anchoring, 72h CIF curves, and 48h pure-frozen plot coordinates...\n")
payload <- list(
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  privacy_guard = list(small_cell_threshold = SMALL_CELL, individual_rows_exported = FALSE, extrema_excluded = TRUE),
  hemodynamics = list(mimic = summarise_hemo(m_coh, m_lng), eicu = summarise_hemo(e_coh, e_lng)),
  landmark72_cif = list(mimic = build_lm72_cif(m_coh, "MIMIC-IV"), eicu = build_lm72_cif(e_coh, "eICU-CRD")),
  eicu_48h_pure_frozen_coords = build_eicu_48h_coords()
)

out_path <- file.path(OUTDIR, "us_cohorts_plot_coords.json")
write_json(payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[eClinMed-US] Completed mode=%s -> %s\n", MODE, out_path))
