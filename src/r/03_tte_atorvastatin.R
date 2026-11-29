#!/usr/bin/env Rscript
# ==============================================================================
# CRS-1 Dual-ICU Target Trial Emulation (CCW), Trajectory HTE, & Causal Forest
# Script: src/r/03_tte_atorvastatin.R
#
# Clinical & Methodological Architecture (Strict PhysioNet DUA Compliance):
#   1. Unified Dual-Database CCW Target Trial Emulation (MIMIC-IV Discovery +
#      eICU-CRD 190 Qualified Hospitals External Validation):
#      - Eligibility at Time Zero (`t = 0` ICU admission): Adult CRS-1 cohort
#        with assigned 72h trajectory, `statin_safety_contraindication_flag == 0`
#        (baseline ALT <= 200, AST <= 200, CK <= 1000), and no CRRT at `t <= 0`.
#      - Strategies: Initiate/continue Atorvastatin within 48h grace period
#        (`arm = 1`) vs No statin exposure within 48h (`arm = 0`), using
#        Clone-Censor-Weight (CCW) to eliminate immortal-time bias.
#      - Stabilized IPCW weights (`[P01, P99]` truncated) incorporating baseline
#        covariates (`age`, `sex`, `baseline_ckd_flag`, `has_cardiogenic_shock`,
#        `non_renal_sofa_w0`, `baseline_lactate` + missing flag, `pre_icu_any_statin`,
#        `log_baseline_scr`) and repaired 48h time-varying covariates (`MAP`, `SCr`,
#        unit-harmonized `VIS`), emitting Love Plot (`|SMD| < 0.10`).
#   2. Trajectory HTE (`P_interaction`), 72h Landmark CRRT-Free Class 3 Net Benefit,
#      & `grf::causal_forest` Individualized Treatment Effects (CATE):
#      - Evaluates `arm * factor(traj_class)` interaction + 72h Landmark Class 3
#        `HR`, `aRR`, `sHR`, and `ARR (%)`.
#      - Trains `grf::causal_forest` on MIMIC-IV (with both frozen external prediction
#        on eICU-CRD and independent eICU replication), exporting ONLY aggregated
#        median/IQR/P10-P90 boxplot summaries (`stat = "identity"`, ZERO scatter!).
#   3. Four Reviewer-Grade Falsification & Sensitivity Suites:
#      (a) Negative Control Outcomes: `nco_uti_flag` (primary) & `nco_pressure_ulcer_flag`
#      (b) New-Initiators (`pre_icu_any_statin_flag == 0`)
#      (c) Statin Class Effect (`simvastatin`, `any_statin`) & High-Intensity (`>=40mg`)
#      (d) eICU 142 High-Completeness Hospitals (`eicu_high_completeness_hosp == 1`).
#
# Phase 8 Methodological Hardening:
#   A. Oral/Enteral Route Bias: parallel co-primary `Enteral_Capable_Cohort`
#      (`enteral_route_48h_flag == 1`, non-statin enteral route documented 0-48h) plus a
#      24h-window sensitivity; new IPCW confounders `acs_ami_flag`, `charlson_proxy`
#      (baseline) and invasive MV (lagged 12h time-varying + 48h grace boundary).
#   B. Binary-Endpoint Weighting Bias Fix: the former uncensored-clone weighted proportion
#      over-represented Arm-1 clones dying <48h before any statin (weight 1) while the
#      artificially censored 48h survivors were never re-represented. Binary endpoints are
#      now estimated with a saturated IPCW Pooled-Logistic discrete-time MSM (12h slices
#      0-48h, 24h slices thereafter; cumulative time-sliced IPCW), with Aalen-Johansen-type
#      CIF for death-competing endpoints and patient-level cluster bootstrap CIs, plus
#      counting-process Cox for `time_to_make28_hr` (same framework as mortality).
#      Grace-boundary propensity weights are fit ONLY among clones alive in hospital at 48h.
#   C. NCOs (no event timestamps) and `grf` CATE are evaluated in the 48h landmark
#      population (alive & in hospital at 48h) to remove early-death immortal-time artefacts.
#   D. Active Comparator: High-Intensity (atorva >=40 / rosuva >=20 mg) vs Moderate/Low-
#      Intensity statin initiators (time zero = first statin order), plus atorva >=40 vs <40.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(grf)
  library(sandwich)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(jsonlite)
})

# ------------------------------------------------------------------------------
# 1. Parquet I/O & Privacy Redline Guards (`N < 10` Masking, Zero Extrema/IDs)
# ------------------------------------------------------------------------------
read_pq <- function(path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(path))
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(path))
  } else {
    stop("Either `nanoparquet` or `arrow` R package is required for Parquet I/O.")
  }
}

mask_small_cell <- function(n, threshold = 10L) {
  n_int <- as.integer(round(n))
  ifelse(n_int > 0L & n_int < threshold, paste0("<", threshold), as.character(n_int))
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
          stop(sprintf("Privacy guard blocked forbidden keys in JSON output: %s", paste(bad, collapse = ", ")))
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
    aggregates_dir = "outputs/aggregates/tte",
    seed = 20261125L,
    threads = 4L,
    num_trees = 2000L,
    bootstrap = 200L,
    plots_only = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[i]
    val <- if (i < length(args)) args[i + 1L] else ""
    if (key == "--plots-only") {
      cfg$plots_only <- TRUE
      i <- i + 1L
    } else if (key == "--mode") {
      cfg$mode <- tolower(trimws(val))
      i <- i + 2L
    } else if (key == "--processed-root") {
      cfg$processed_root <- val
      i <- i + 2L
    } else if (key == "--aggregates-dir") {
      cfg$aggregates_dir <- val
      i <- i + 2L
    } else if (key == "--seed") {
      cfg$seed <- as.integer(val)
      i <- i + 2L
    } else if (key == "--threads") {
      cfg$threads <- max(1L, as.integer(val))
      i <- i + 2L
    } else if (key == "--num-trees") {
      cfg$num_trees <- max(200L, as.integer(val))
      i <- i + 2L
    } else if (key == "--bootstrap") {
      cfg$bootstrap <- max(10L, as.integer(val))
      i <- i + 2L
    } else {
      stop(sprintf("Unknown CLI argument: %s", key))
    }
  }
  if (!(cfg$mode %in% c("mock", "real"))) stop("`--mode` must be 'mock' or 'real'.")
  cfg
}

# ------------------------------------------------------------------------------
# 2. Load & Merge Cohort, Trajectory, & 48h Time-Varying Covariates (`MAP/SCr/VIS`)
# ------------------------------------------------------------------------------
load_and_prepare_tte_data <- function(db_dir, cohort_name) {
  tte_df <- read_pq(file.path(db_dir, "tte_cohort.parquet")) %>%
    mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  traj_df <- read_pq(file.path(db_dir, "cohort_with_traj.parquet")) %>%
    mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  ts_df <- read_pq(file.path(db_dir, "timeseries_72h_long.parquet")) %>%
    mutate(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx))

  prob_cols <- grep("^traj_prob_c[0-9]+$", names(traj_df), value = TRUE)
  traj_keep <- unique(c(
    "cohort_stay_id", "traj_class", "traj_label", "traj_posterior_max", prob_cols,
    "icu_los_hours", "baseline_scr_mg_dl", "crrt_onset_hr",
    "in_hosp_death_hr_from_icu", "hosp_disch_hr_from_icu",
    "last_scr_ge_2x_baseline_flag"
  ))
  traj_keep <- intersect(traj_keep, names(traj_df))

  # Extract 48h time-varying covariates (`window_idx = 0..3`: 0-12h, 12-24h, 24-36h, 36-48h)
  ts_48 <- ts_df %>%
    filter(window_idx %in% 0:3) %>%
    mutate(
      scr_eff = ifelse(!is.na(scr_locf_mg_dl), as.numeric(scr_locf_mg_dl), as.numeric(scr_mg_dl)),
      map_eff = as.numeric(map_mmhg),
      vis_eff = as.numeric(vis_score)
    ) %>%
    select(cohort_stay_id, window_idx, map_eff, scr_eff, vis_eff)

  wide_tv <- ts_48 %>%
    pivot_wider(
      id_cols = cohort_stay_id,
      names_from = window_idx,
      values_from = c(map_eff, scr_eff, vis_eff),
      names_sep = "_w"
    )

  for (w in 0:3) {
    for (pref in c("map_eff_w", "scr_eff_w", "vis_eff_w")) {
      cname <- paste0(pref, w)
      if (!(cname %in% names(wide_tv))) wide_tv[[cname]] <- NA_real_
    }
  }

  n_pre0 <- nrow(tte_df)
  merged_all <- tte_df %>%
    inner_join(traj_df[, traj_keep, drop = FALSE], by = "cohort_stay_id", suffix = c("", "_traj")) %>%
    left_join(wide_tv, by = "cohort_stay_id")

  n_step0 <- nrow(merged_all)
  no_contra <- merged_all %>% filter(as.integer(statin_safety_contraindication_flag) == 0L)
  n_step1 <- nrow(no_contra)
  elig <- no_contra %>% filter(is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 0.0)
  n_step2 <- nrow(elig)

  # Strict forward-only LOCF imputation across `w0 -> w1 -> w2 -> w3` (never looking into the future!)
  med_map0 <- median(elig$map_eff_w0, na.rm = TRUE)
  if (!is.finite(med_map0)) med_map0 <- 75.0
  med_scr0 <- median(elig$baseline_scr_mg_dl, na.rm = TRUE)
  if (!is.finite(med_scr0)) med_scr0 <- 1.15
  med_lac <- median(elig$baseline_lactate_imputed, na.rm = TRUE)
  if (!is.finite(med_lac)) med_lac <- 1.8

  elig <- elig %>%
    mutate(
      base_scr_clean = ifelse(is.na(baseline_scr_mg_dl) | baseline_scr_mg_dl <= 0, med_scr0, as.numeric(baseline_scr_mg_dl)),
      map_w0 = ifelse(is.na(map_eff_w0), med_map0, map_eff_w0),
      map_w1 = ifelse(is.na(map_eff_w1), map_w0, map_eff_w1),
      map_w2 = ifelse(is.na(map_eff_w2), map_w1, map_eff_w2),
      map_w3 = ifelse(is.na(map_eff_w3), map_w2, map_eff_w3),
      scr_w0 = ifelse(is.na(scr_eff_w0), base_scr_clean, scr_eff_w0),
      scr_w1 = ifelse(is.na(scr_eff_w1), scr_w0, scr_eff_w1),
      scr_w2 = ifelse(is.na(scr_eff_w2), scr_w1, scr_eff_w2),
      scr_w3 = ifelse(is.na(scr_eff_w3), scr_w2, scr_eff_w3),
      vis_w0 = ifelse(is.na(vis_eff_w0), 0.0, pmax(0.0, vis_eff_w0)),
      vis_w1 = ifelse(is.na(vis_eff_w1), vis_w0, pmax(0.0, vis_eff_w1)),
      vis_w2 = ifelse(is.na(vis_eff_w2), vis_w1, pmax(0.0, vis_eff_w2)),
      vis_w3 = ifelse(is.na(vis_eff_w3), vis_w2, pmax(0.0, vis_eff_w3)),
      # Standardized modeling covariates
      age_per_10yr = as.numeric(age_years) / 10.0,
      gender_male = ifelse(gender == "M", 1.0, 0.0),
      ckd_flag = as.numeric(baseline_ckd_flag),
      shock_flag = as.numeric(has_cardiogenic_shock),
      nr_sofa_w0 = ifelse(is.na(non_renal_sofa_w0), 0.0, as.numeric(non_renal_sofa_w0)),
      lac_imp = ifelse(is.na(baseline_lactate_imputed), med_lac, as.numeric(baseline_lactate_imputed)),
      lac_miss = ifelse(is.na(lactate_missing_flag), 0.0, as.numeric(lactate_missing_flag)),
      pre_statin = ifelse(is.na(pre_icu_any_statin_flag), 0.0, as.numeric(pre_icu_any_statin_flag)),
      log_base_scr = log(pmax(base_scr_clean, 0.2)),
      map_48h_last = map_w3,
      log_scr_48h_last = log(pmax(scr_w3, 0.2)),
      vis_48h_max = pmax(vis_w0, vis_w1, vis_w2, vis_w3),
      asinh_vis_48h_max = asinh(pmax(vis_w0, vis_w1, vis_w2, vis_w3) / 10.0),
      hosp_end_hr = pmax(
        0.5,
        ifelse(
          death_in_hosp == 1 & !is.na(in_hosp_death_hr_from_icu),
          as.numeric(in_hosp_death_hr_from_icu),
          as.numeric(hosp_disch_hr_from_icu)
        )
      ),
      # High-intensity & moderate-intensity Atorvastatin initiation times
      atorva_mod_48h_flag = ifelse(atorva_48h_flag == 1 & atorva_high_intensity_48h_flag == 0, 1L, 0L),
      first_atorva_hi_hr_48h = ifelse(atorva_high_intensity_48h_flag == 1, as.numeric(first_atorva_hr_48h), NA_real_),
      first_atorva_mod_hr_48h = ifelse(atorva_48h_flag == 1 & atorva_high_intensity_48h_flag == 0, as.numeric(first_atorva_hr_48h), NA_real_)
    )

  # Phase 8 confounders, enteral capability, time-to-MAKE-28, and first-statin intensity
  req_p8 <- c(
    "enteral_route_48h_flag", "first_enteral_hr_48h", "acs_ami_flag", "mech_vent_48h_flag",
    "mech_vent_onset_hr", "charlson_proxy", "time_to_make28_hr", "make28_event_flag",
    "first_statin_subtype_48h", "first_statin_dose_mg_48h", "first_statin_high_intensity_flag"
  )
  miss_p8 <- setdiff(req_p8, names(elig))
  if (length(miss_p8) > 0L) {
    stop(sprintf(
      "tte_cohort.parquet lacks Phase 8 columns (re-run `run_extraction.py`): %s",
      paste(miss_p8, collapse = ", ")
    ))
  }
  elig <- elig %>%
    mutate(
      acs_flag = ifelse(is.na(acs_ami_flag), 0.0, as.numeric(acs_ami_flag)),
      charlson = pmin(15.0, pmax(0.0, ifelse(is.na(charlson_proxy), 0.0, as.numeric(charlson_proxy)))),
      mv_48h = ifelse(is.na(mech_vent_48h_flag), 0.0, as.numeric(mech_vent_48h_flag)),
      mv_onset = ifelse(
        mv_48h == 1.0,
        ifelse(is.na(mech_vent_onset_hr), 0.0, as.numeric(mech_vent_onset_hr)),
        Inf
      ),
      enteral_48h = ifelse(is.na(enteral_route_48h_flag), 0.0, as.numeric(enteral_route_48h_flag)),
      enteral_onset = ifelse(
        enteral_48h == 1.0 & !is.na(first_enteral_hr_48h),
        as.numeric(first_enteral_hr_48h),
        Inf
      ),
      enteral_12h = ifelse(enteral_onset < 12.0, 1.0, 0.0),
      enteral_24h = ifelse(enteral_onset < 24.0, 1.0, 0.0),
      t_make28 = pmax(0.1, ifelse(is.na(time_to_make28_hr), pmin(672.0, hosp_end_hr), as.numeric(time_to_make28_hr))),
      ev_make28 = ifelse(is.na(make28_event_flag), 0L, as.integer(make28_event_flag)),
      first_statin_hi = ifelse(is.na(first_statin_high_intensity_flag), 0L, as.integer(first_statin_high_intensity_flag)),
      first_statin_dose = as.numeric(first_statin_dose_mg_48h),
      first_statin_mol = as.character(first_statin_subtype_48h)
    )

  funnel <- list(
    cohort = cohort_name,
    pre_step0_cohort_wide_eligible_n_masked = mask_small_cell(n_pre0),
    excluded_no_valid_72h_trajectory_window_n_masked = mask_small_cell(max(0L, n_pre0 - n_step0)),
    enteral_capable_12h_n_masked = mask_small_cell(sum(elig$enteral_12h == 1.0)),
    atorvastatin_48h_enteral_12h_n_masked = mask_small_cell(sum(elig$atorva_48h_flag == 1 & elig$enteral_12h == 1.0)),
    no_statin_48h_enteral_12h_n_masked = mask_small_cell(sum(elig$any_statin_48h_flag == 0 & elig$enteral_12h == 1.0)),
    enteral_capable_48h_n_masked = mask_small_cell(sum(elig$enteral_48h == 1.0)),
    enteral_capable_24h_n_masked = mask_small_cell(sum(elig$enteral_24h == 1.0)),
    atorvastatin_48h_enteral_capable_n_masked = mask_small_cell(sum(elig$atorva_48h_flag == 1 & elig$enteral_48h == 1.0)),
    no_statin_48h_enteral_capable_n_masked = mask_small_cell(sum(elig$any_statin_48h_flag == 0 & elig$enteral_48h == 1.0)),
    step0_crs1_with_trajectory_n_masked = mask_small_cell(n_step0),
    excluded_statin_contraindication_n_masked = mask_small_cell(n_step0 - n_step1),
    step1_no_statin_contraindication_n_masked = mask_small_cell(n_step1),
    excluded_baseline_crrt_t0_n_masked = mask_small_cell(n_step1 - n_step2),
    step2_tte_eligible_n_masked = mask_small_cell(n_step2),
    atorvastatin_48h_n_masked = mask_small_cell(sum(elig$atorva_48h_flag == 1)),
    no_statin_48h_n_masked = mask_small_cell(sum(elig$any_statin_48h_flag == 0))
  )

  list(data = elig, funnel = funnel)
}

# ------------------------------------------------------------------------------
# 3. Clone-Censor-Weight (CCW) Engine with Stabilized IPCW (`[P01, P99]` Truncated)
# ------------------------------------------------------------------------------
select_nonconstant_cols <- function(df, cols) {
  keep <- vapply(cols, function(c) {
    if (!(c %in% names(df))) return(FALSE)
    v <- as.numeric(df[[c]])
    s <- sd(v, na.rm = TRUE)
    is.finite(s) && s > 1e-7
  }, logical(1))
  cols[keep]
}

weighted_abs_smd <- function(x, treat, w) {
  x1 <- x[treat == 1L]; w1 <- w[treat == 1L]
  x0 <- x[treat == 0L]; w0 <- w[treat == 0L]
  if (length(x1) < 2L || length(x0) < 2L) return(0.0)
  m1 <- sum(w1 * x1) / sum(w1)
  m0 <- sum(w0 * x0) / sum(w0)
  w_var <- function(xv, wv, mv) {
    sw <- sum(wv)
    sw2 <- sum(wv^2)
    denom <- sw - (sw2 / sw)
    if (denom <= 1e-9) return(var(xv))
    sum(wv * ((xv - mv)^2)) / denom
  }
  v1 <- w_var(x1, w1, m1)
  v0 <- w_var(x0, w0, m0)
  s_pool <- sqrt(max(1e-10, 0.5 * (v1 + v0)))
  abs(m1 - m0) / s_pool
}

# Baseline confounder set (Phase 8+18: ACS/AMI, Charlson, + 0-12h baseline enteral capability)
is_valid_glm_fit <- function(fit) {
  !is.null(fit) &&
    any(is.finite(coef(fit))) &&
    all(is.finite(coef(fit)[!is.na(coef(fit))])) &&
    all(is.finite(fitted(fit)))
}

BASE_COVS <- c(
  "age_per_10yr", "gender_male", "ckd_flag", "shock_flag",
  "nr_sofa_w0", "lac_imp", "lac_miss", "pre_statin", "log_base_scr",
  "acs_flag", "charlson"
)
GRACE_TV_COVS <- c("map_48h_last", "log_scr_48h_last", "asinh_vis_48h_max", "mv_48h")

build_ccw_clones_and_ipcw <- function(
  df,
  target_flag_col = "atorva_48h_flag",
  target_hr_col = "first_atorva_hr_48h",
  grace_hr = 48.0,
  light = FALSE
) {
  n <- nrow(df)
  target_flag <- as.integer(ifelse(is.na(df[[target_flag_col]]), 0L, df[[target_flag_col]]))
  target_hr <- as.numeric(df[[target_hr_col]])
  any_flag <- as.integer(ifelse(is.na(df$any_statin_48h_flag), 0L, df$any_statin_48h_flag))
  any_hr <- as.numeric(df$first_any_statin_hr_48h)

  # Ensure consistency if a sub-exposure (e.g. high-intensity atorva) is evaluated:
  # initiating another statin (or non-target dose) before target_hr counts as non-target deviation
  other_before_target <- (any_flag == 1L) & (target_flag == 0L | (!is.na(any_hr) & !is.na(target_hr) & any_hr < target_hr - 1e-4))
  other_hr <- ifelse(other_before_target, any_hr, NA_real_)

  base_covs <- select_nonconstant_cols(df, BASE_COVS)
  n_grace_win <- max(1L, min(4L, as.integer(round(grace_hr / 12.0))))

  # Step A: Discrete-time 12h hazard models (`w = 0 .. n_grace_win - 1`) for pre-grace time-varying IPCW
  pw_list <- vector("list", n_grace_win)
  for (w in seq(0L, n_grace_win - 1L)) {
    t_lo <- w * 12.0
    t_hi <- (w + 1L) * 12.0
    at_risk <- (df$hosp_end_hr > t_lo) & (is.na(any_hr) | any_hr >= t_lo)
    idx <- which(at_risk)
    if (length(idx) > 0L) {
      # Strictly lagged time-varying covariates (`w=0` uses w0; `w>=1` uses w-1) to avoid post-treatment bias
      lag_w <- max(0L, w - 1L)
      sub <- df[idx, base_covs, drop = FALSE]
      sub$subj_row <- idx
      sub$win_idx <- w
      sub$tv_map10 <- df[[paste0("map_w", lag_w)]][idx] / 10.0
      sub$tv_log_scr <- log(pmax(df[[paste0("scr_w", lag_w)]][idx], 0.2))
      sub$tv_asinh_vis <- asinh(pmax(0.0, df[[paste0("vis_w", lag_w)]][idx]) / 10.0)
      # Lagged invasive MV & lagged enteral route indicators (documented within lag window or earlier)
      sub$tv_mv <- as.numeric(df$mv_onset[idx] < 12.0 * (lag_w + 1L))
      sub$tv_enteral <- as.numeric(df$enteral_onset[idx] < 12.0 * (lag_w + 1L))
      sub$init_any <- as.integer(!is.na(any_hr[idx]) & any_hr[idx] >= t_lo & any_hr[idx] < t_hi)
      sub$init_target <- as.integer(!is.na(target_hr[idx]) & target_hr[idx] >= t_lo & target_hr[idx] < t_hi & !other_before_target[idx])
      pw_list[[w + 1L]] <- sub
    }
  }
  pw_df <- bind_rows(pw_list)
  tv_covs <- select_nonconstant_cols(pw_df, c(base_covs, "tv_map10", "tv_log_scr", "tv_asinh_vis", "tv_mv", "tv_enteral"))

  fit_hazard_prob <- function(y_col) {
    y_vec <- pw_df[[y_col]]
    p_marg <- ave(y_vec, pw_df$win_idx, FUN = mean)
    p_marg <- pmin(pmax(p_marg, 0.005), 0.995)
    if (sum(y_vec == 1L) < 8L || length(tv_covs) == 0L) {
      return(list(num = p_marg, den = p_marg))
    }
    rhs <- c(tv_covs, if (length(unique(pw_df$win_idx)) > 1L) "factor(win_idx)" else NULL)
    fml <- as.formula(paste(y_col, "~", paste(rhs, collapse = " + ")))
    fit <- tryCatch(
      suppressWarnings(glm(fml, family = binomial(), data = pw_df, control = glm.control(maxit = 50))),
      error = function(e) NULL
    )
    if (!is_valid_glm_fit(fit)) {
      return(list(num = p_marg, den = p_marg))
    }
    p_den <- pmin(pmax(as.numeric(fitted(fit)), 0.01), 0.99)
    list(num = p_marg, den = p_den)
  }

  hz_any <- fit_hazard_prob("init_any")
  pw_df$sw_stay_uninit <- (1.0 - hz_any$num) / (1.0 - hz_any$den)

  # Cumulative pre-grace non-initiation stabilized weight matrix (`n x n_grace_win`) for Control Clone (`arm = 0`)
  sw0_mat <- matrix(1.0, nrow = n, ncol = n_grace_win)
  for (w in seq(0L, n_grace_win - 1L)) {
    sub_w <- pw_df[pw_df$win_idx == w, , drop = FALSE]
    if (w > 0L) sw0_mat[, w + 1L] <- sw0_mat[, w]
    if (nrow(sub_w) > 0L) {
      sw0_mat[sub_w$subj_row, w + 1L] <- sw0_mat[sub_w$subj_row, w + 1L] * sub_w$sw_stay_uninit
    }
  }

  # Step B: Exact Grace-Boundary Propensity Stabilization across all baseline & grace-end covariates
  # Among protocol-adherent post-grace candidates (target initiators vs grace-end statin-free controls),
  # direct propensity balancing guarantees `|SMD| < 0.10` simultaneously on V_0 and grace-end MAP/SCr/VIS!
  # Phase 8: the grace-boundary propensity is fit ONLY among protocol-adherent clones still alive
  # and in hospital at grace_hr (the risk set that actually carries the post-grace weights). Clones that
  # died/discharged <grace_hr contribute only to the pre-grace slices, never to this propensity model.
  adherent_1 <- (target_flag == 1L) & !other_before_target
  adherent_0 <- (any_flag == 0L)
  alive48 <- as.numeric(df$hosp_end_hr) > grace_hr
  adh_idx <- which((adherent_1 | adherent_0) & alive48)
  adh_df <- df[adh_idx, , drop = FALSE]
  adh_df$z_treat <- as.integer(adherent_1[adh_idx])

  bal_covs <- select_nonconstant_cols(adh_df, c(base_covs, GRACE_TV_COVS))
  p_treat_marg <- mean(adh_df$z_treat)
  ps_hat <- rep(p_treat_marg, nrow(adh_df))
  if (length(bal_covs) > 0L && sum(adh_df$z_treat == 1L) >= 8L && sum(adh_df$z_treat == 0L) >= 8L) {
    ps_fml <- as.formula(paste("z_treat ~", paste(bal_covs, collapse = " + ")))
    ps_fit <- tryCatch(
      suppressWarnings(glm(ps_fml, family = binomial(), data = adh_df, control = glm.control(maxit = 80))),
      error = function(e) NULL
    )
    if (is_valid_glm_fit(ps_fit)) {
      ps_hat <- pmin(pmax(as.numeric(fitted(ps_fit)), 0.015), 0.985)
    }
  }

  sw_post48_1 <- rep(1.0, n)
  sw_post48_0 <- sw0_mat[, n_grace_win]
  sw_post48_1[adh_idx[adh_df$z_treat == 1L]] <- p_treat_marg / ps_hat[adh_df$z_treat == 1L]
  sw_post48_0[adh_idx[adh_df$z_treat == 0L]] <- (1.0 - p_treat_marg) / (1.0 - ps_hat[adh_df$z_treat == 0L])

  # Step C: Artificial Censoring Times per Clone
  # - Clone 1 (`arm = 1`, Initiate Target Statin within grace_hr):
  #     * Adherent (`target_flag == 1 & !other_before_target`): uncensored (`Inf`)
  #     * Switched to non-target statin at `other_hr < grace_hr`: censored at `max(0.1, other_hr)`
  #     * Still in hospital >grace_hr without initiating target statin: censored at `grace_hr`
  #     * Died or discharged `<= grace_hr` before any statin: NOT artificially censored (`Inf`),
  #       experiencing their natural `<grace_hr` outcome in both clones!
  t_cens_1 <- ifelse(
    adherent_1,
    Inf,
    ifelse(
      other_before_target & !is.na(other_hr),
      pmax(0.1, other_hr),
      ifelse(df$hosp_end_hr > grace_hr, grace_hr, Inf)
    )
  )

  # - Clone 0 (`arm = 0`, No Statin within grace_hr):
  #     * Never received any statin in grace_hr (`any_flag == 0`): uncensored (`Inf`)
  #     * Initiated any statin at `any_hr < grace_hr`: artificially censored at `max(0.1, any_hr)`
  t_cens_0 <- ifelse(any_flag == 0L, Inf, pmax(0.1, any_hr))

  # Truncate stabilized weights at `[P01, P99]`, separately for (i) the post-grace propensity weights of
  # the adherent clones alive in hospital at grace_hr (the weights actually carried after grace_hr) and (ii) the
  # cumulative pre-grace non-initiation weights of the control clone; pooling them with the many
  # unit weights of early-event clones would artificially compress the truncation bounds.
  uncens_1 <- is.infinite(t_cens_1)
  uncens_0 <- is.infinite(t_cens_0)
  post_pool <- c(sw_post48_1[adherent_1 & alive48], sw_post48_0[adherent_0 & alive48])
  if (length(post_pool) < 4L) post_pool <- c(sw_post48_1[uncens_1], sw_post48_0[uncens_0])
  qs_w <- quantile(post_pool, probs = c(0.01, 0.05, 0.50, 0.95, 0.99), na.rm = TRUE, names = FALSE)
  q01_w <- as.numeric(qs_w[1])
  q99_w <- as.numeric(qs_w[5])
  trunc_fn <- function(w) pmin(pmax(w, q01_w), q99_w)
  w_end_1 <- trunc_fn(sw_post48_1)
  w_end_0 <- trunc_fn(sw_post48_0)

  pre_vals <- as.numeric(sw0_mat[sw0_mat != 1.0])
  q_pre <- if (length(pre_vals) >= 4L) quantile(pre_vals, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE) else c(-Inf, Inf)
  sw0_mat_trunc <- apply(sw0_mat, 2L, function(w) pmin(pmax(w, min(q_pre[1], 1.0)), max(q_pre[2], 1.0)))
  if (!is.matrix(sw0_mat_trunc)) sw0_mat_trunc <- matrix(sw0_mat_trunc, nrow = n, ncol = n_grace_win)
  # Grace-boundary weights of adherent controls alive at grace_hr are the PS weights; others keep the
  # truncated cumulative pre-grace weight at the end of the final grace window.
  w_end_0 <- ifelse(adherent_0 & alive48, w_end_0, sw0_mat_trunc[, n_grace_win])

  if (isTRUE(light)) {
    # Lightweight object for bootstrap replicates (no clone table / balance diagnostics)
    return(list(
      df = df, sw0_mat_trunc = sw0_mat_trunc, w_end_1 = w_end_1, w_end_0 = w_end_0,
      t_cens_1 = t_cens_1, t_cens_0 = t_cens_0, base_covs = base_covs,
      grace_hr = grace_hr, n_grace_win = n_grace_win
    ))
  }

  # Build Clone-Level Analytic Table (uncensored clones for binary/competing-risk endpoints,
  # plus full censoring metadata for person-interval counting-process survival models)
  clone_1 <- df %>%
    mutate(
      arm = 1L,
      clone_id = seq_len(n),
      t_censor = t_cens_1,
      is_uncensored = uncens_1,
      ipcw_raw = sw_post48_1,
      ipcw_trunc = w_end_1
    )
  clone_0 <- df %>%
    mutate(
      arm = 0L,
      clone_id = n + seq_len(n),
      t_censor = t_cens_0,
      is_uncensored = uncens_0,
      ipcw_raw = sw_post48_0,
      ipcw_trunc = w_end_0
    )
  clones_df <- bind_rows(clone_1, clone_0)

  # Love Plot Covariate Balance Table (Uncensored `arm = 1` vs `arm = 0` at Grace Completion)
  sel_1 <- adherent_1 & alive48
  sel_0 <- adherent_0 & alive48
  adh_clones <- bind_rows(
    df[sel_1, , drop = FALSE] %>% mutate(arm = 1L, w_ipcw = w_end_1[sel_1]),
    df[sel_0, , drop = FALSE] %>% mutate(arm = 0L, w_ipcw = w_end_0[sel_0])
  )
  smd_specs <- list(
    c("age_years", "Age (years)"),
    c("gender_male", "Male sex"),
    c("ckd_flag", "Baseline CKD Stage 3-4"),
    c("shock_flag", "Cardiogenic shock"),
    c("nr_sofa_w0", "Admission Non-Renal SOFA"),
    c("lac_imp", "Baseline blood lactate (mmol/L)"),
    c("lac_miss", "Baseline lactate missing indicator"),
    c("pre_statin", "Pre-ICU / Home statin use"),
    c("log_base_scr", "Baseline log serum creatinine"),
    c("acs_flag", "ACS / acute MI indication"),
    c("charlson", "Charlson comorbidity proxy"),
    c("map_48h_last", "48h Time-varying MAP (mmHg)"),
    c("log_scr_48h_last", "48h Time-varying log SCr"),
    c("asinh_vis_48h_max", "48h Time-varying VIS (asinh)"),
    c("mv_48h", "Invasive mechanical ventilation (0-48h)")
  )
  smd_specs <- Filter(function(sp) sp[1] %in% names(adh_clones), smd_specs)
  smd_rows <- lapply(smd_specs, function(sp) {
    col <- sp[1]; lbl <- sp[2]
    xv <- as.numeric(adh_clones[[col]])
    tr <- adh_clones$arm
    wv <- adh_clones$w_ipcw
    data.frame(
      variable_code = col,
      variable_label = lbl,
      smd_unweighted = round(weighted_abs_smd(xv, tr, rep(1.0, length(tr))), 4),
      smd_ipcw_weighted = round(weighted_abs_smd(xv, tr, wv), 4),
      stringsAsFactors = FALSE
    )
  })
  smd_df <- bind_rows(smd_rows)

  w_used <- c(w_end_1[sel_1], w_end_0[sel_0])
  ess_total <- (sum(w_used)^2) / max(1e-9, sum(w_used^2))
  weight_diag <- list(
    n_eligible_stays_masked = mask_small_cell(n),
    n_uncensored_arm1_masked = mask_small_cell(sum(uncens_1)),
    n_uncensored_arm0_masked = mask_small_cell(sum(uncens_0)),
    effective_sample_size_clones = round(ess_total, 1),
    truncation_p01 = round(q01_w, 4),
    truncation_p99 = round(q99_w, 4),
    mean_weight = round(mean(w_used), 4),
    sd_weight = round(sd(w_used), 4),
    p05_weight = round(as.numeric(qs_w[2]), 4),
    median_weight = round(as.numeric(qs_w[3]), 4),
    p95_weight = round(as.numeric(qs_w[4]), 4),
    max_abs_smd_unweighted = round(max(smd_df$smd_unweighted, na.rm = TRUE), 4),
    max_abs_smd_weighted = round(max(smd_df$smd_ipcw_weighted, na.rm = TRUE), 4),
    all_smd_lt_0_10 = all(smd_df$smd_ipcw_weighted < 0.10, na.rm = TRUE)
  )

  list(
    df = df,
    clones_df = clones_df,
    sw0_mat_trunc = sw0_mat_trunc,
    w_end_1 = w_end_1,
    w_end_0 = w_end_0,
    t_cens_1 = t_cens_1,
    t_cens_0 = t_cens_0,
    smd_df = smd_df,
    weight_diag = weight_diag,
    base_covs = base_covs,
    grace_hr = grace_hr,
    n_grace_win = n_grace_win
  )
}

# ------------------------------------------------------------------------------
# 4. Counting-Process Survival, Competing-Risk Fine-Gray, & Modified Poisson Estimators
# ------------------------------------------------------------------------------
build_counting_process_df <- function(ccw_obj, raw_time_vec, raw_event_vec, horizon_hr) {
  df <- ccw_obj$df
  n <- nrow(df)
  n_gw <- if (!is.null(ccw_obj$n_grace_win)) ccw_obj$n_grace_win else 4L
  g_hr <- if (!is.null(ccw_obj$grace_hr)) ccw_obj$grace_hr else 48.0
  cuts <- unique(c(seq(0.0, g_hr, by = 12.0), horizon_hr))
  rows_out <- vector("list", 2L * length(cuts))
  ptr <- 1L

  for (arm_val in c(1L, 0L)) {
    t_cens <- if (arm_val == 1L) ccw_obj$t_cens_1 else ccw_obj$t_cens_0
    t_follow <- pmin(horizon_hr, pmax(0.1, raw_time_vec), t_cens)
    ev_obs <- as.integer(raw_event_vec == 1L & (raw_time_vec <= horizon_hr) & (raw_time_vec <= t_cens))

    for (s_idx in seq_len(length(cuts) - 1L)) {
      a <- cuts[s_idx]
      b <- cuts[s_idx + 1L]
      if (b <= a) next
      active <- which(t_follow > a)
      if (length(active) == 0L) next
      tstop_v <- pmin(b, t_follow[active])
      valid <- (tstop_v > a + 1e-5)
      active <- active[valid]
      tstop_v <- tstop_v[valid]
      if (length(active) == 0L) next

      ev_seg <- as.integer(ev_obs[active] == 1L & abs(t_follow[active] - tstop_v) < 1e-5 & (t_follow[active] <= b + 1e-5))
      w_seg <- if (arm_val == 1L) {
        if (s_idx <= n_gw) rep(1.0, length(active)) else ccw_obj$w_end_1[active]
      } else {
        if (s_idx <= n_gw) ccw_obj$sw0_mat_trunc[active, s_idx] else ccw_obj$w_end_0[active]
      }

      rows_out[[ptr]] <- data.frame(
        cohort_stay_id = df$cohort_stay_id[active],
        traj_class = df$traj_class[active],
        arm = arm_val,
        tstart = a,
        tstop = tstop_v,
        event = ev_seg,
        w_ipcw = w_seg,
        stringsAsFactors = FALSE
      )
      ptr <- ptr + 1L
    }
  }
  bind_rows(rows_out)
}

fit_ccw_cox_endpoint <- function(
  ccw_obj, cohort_label, endpoint_code, endpoint_label, raw_time_vec, raw_event_vec, horizon_hr
) {
  cp_df <- build_counting_process_df(ccw_obj, raw_time_vec, raw_event_vec, horizon_hr)
  n_elig <- nrow(ccw_obj$df)
  n_ev_arm1 <- sum(cp_df$event[cp_df$arm == 1L])
  n_ev_arm0 <- sum(cp_df$event[cp_df$arm == 0L])

  fit <- tryCatch(
    suppressWarnings(
      survival::coxph(
        survival::Surv(tstart, tstop, event) ~ arm,
        data = cp_df,
        weights = w_ipcw,
        cluster = cohort_stay_id,
        control = survival::coxph.control(iter.max = 60)
      )
    ),
    error = function(e) NULL
  )

  # Standardized 28d/90d risk & ARR (%) from weighted Kaplan-Meier on counting-process intervals
  sf <- tryCatch(
    suppressWarnings(
      survival::survfit(survival::Surv(tstart, tstop, event) ~ arm, data = cp_df, weights = w_ipcw)
    ),
    error = function(e) NULL
  )
  risk_0 <- NA_real_; risk_1 <- NA_real_; arr_pct <- NA_real_
  if (!is.null(sf)) {
    sm <- summary(sf, times = horizon_hr, extend = TRUE)
    if (length(sm$surv) == 2L) {
      risk_0 <- round(100.0 * (1.0 - sm$surv[1]), 2)
      risk_1 <- round(100.0 * (1.0 - sm$surv[2]), 2)
      arr_pct <- round(risk_0 - risk_1, 2)
    }
  }

  # Zero events in either arm or quasi-separation (|log HR| > log 100) -> not estimable
  if (is.null(fit) || any(!is.finite(coef(fit))) || n_ev_arm1 == 0L || n_ev_arm0 == 0L || abs(as.numeric(coef(fit)[1])) > log(100.0)) {
    return(data.frame(
      cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
      model_method = "CCW_IPCW_CountingProcess_Cox", effect_measure = "HR", converged = FALSE,
      n_eligible_masked = mask_small_cell(n_elig),
      events_arm1_masked = mask_small_cell(n_ev_arm1),
      events_arm0_masked = mask_small_cell(n_ev_arm0),
      risk_arm1_pct = risk_1, risk_arm0_pct = risk_0, arr_pct = arr_pct,
      estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  b <- as.numeric(coef(fit)[1])
  se <- sqrt(max(1e-12, as.numeric(vcov(fit)[1, 1])))
  z <- b / se
  pval <- 2.0 * pnorm(-abs(z))

  data.frame(
    cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
    model_method = "CCW_IPCW_CountingProcess_Cox", effect_measure = "HR", converged = TRUE,
    n_eligible_masked = mask_small_cell(n_elig),
    events_arm1_masked = mask_small_cell(n_ev_arm1),
    events_arm0_masked = mask_small_cell(n_ev_arm0),
    risk_arm1_pct = risk_1, risk_arm0_pct = risk_0, arr_pct = arr_pct,
    estimate = round(exp(b), 4),
    ci_lower95 = round(exp(b - 1.96 * se), 4),
    ci_upper95 = round(exp(b + 1.96 * se), 4),
    p_value = round(pval, 6),
    stringsAsFactors = FALSE
  )
}

fit_ccw_modified_poisson <- function(
  ccw_obj, cohort_label, endpoint_code, endpoint_label, outcome_col
) {
  # Evaluate protocol-adherent uncensored clones (including pre-48h clinical events naturally uncensored in both clones)
  sub <- ccw_obj$clones_df %>%
    filter(is_uncensored & !is.na(.data[[outcome_col]])) %>%
    mutate(y_bin = as.numeric(.data[[outcome_col]]))

  n_elig <- nrow(ccw_obj$df)
  ev_1 <- sum(sub$y_bin[sub$arm == 1L] == 1)
  ev_0 <- sum(sub$y_bin[sub$arm == 0L] == 1)

  w1 <- sub$ipcw_trunc[sub$arm == 1L]; y1 <- sub$y_bin[sub$arm == 1L]
  w0 <- sub$ipcw_trunc[sub$arm == 0L]; y0 <- sub$y_bin[sub$arm == 0L]
  r1 <- if (sum(w1) > 0) round(100.0 * sum(w1 * y1) / sum(w1), 2) else NA_real_
  r0 <- if (sum(w0) > 0) round(100.0 * sum(w0 * y0) / sum(w0), 2) else NA_real_
  arr_pct <- if (is.finite(r0) && is.finite(r1)) round(r0 - r1, 2) else NA_real_

  adj_covs <- select_nonconstant_cols(sub, ccw_obj$base_covs)
  rhs <- c("arm", adj_covs)
  fml <- as.formula(paste("y_bin ~", paste(rhs, collapse = " + ")))

  fit <- tryCatch(
    suppressWarnings(glm(fml, family = poisson(link = "log"), data = sub, weights = ipcw_trunc, control = glm.control(maxit = 80))),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$converged) || !("arm" %in% names(coef(fit)))) {
    return(data.frame(
      cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
      model_method = "CCW_IPCW_DoublyRobust_ModifiedPoisson", effect_measure = "aRR", converged = FALSE,
      n_eligible_masked = mask_small_cell(n_elig),
      events_arm1_masked = mask_small_cell(ev_1),
      events_arm0_masked = mask_small_cell(ev_0),
      risk_arm1_pct = r1, risk_arm0_pct = r0, arr_pct = arr_pct,
      estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  V_cl <- sandwich::vcovCL(fit, cluster = sub$cohort_stay_id, type = "HC1")
  b <- as.numeric(coef(fit)["arm"])
  se <- sqrt(max(1e-12, as.numeric(V_cl["arm", "arm"])))
  z <- b / se
  pval <- 2.0 * pnorm(-abs(z))

  data.frame(
    cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
    model_method = "CCW_IPCW_DoublyRobust_ModifiedPoisson", effect_measure = "aRR", converged = TRUE,
    n_eligible_masked = mask_small_cell(n_elig),
    events_arm1_masked = mask_small_cell(ev_1),
    events_arm0_masked = mask_small_cell(ev_0),
    risk_arm1_pct = r1, risk_arm0_pct = r0, arr_pct = arr_pct,
    estimate = round(exp(b), 4),
    ci_lower95 = round(exp(b - 1.96 * se), 4),
    ci_upper95 = round(exp(b + 1.96 * se), 4),
    p_value = round(pval, 6),
    stringsAsFactors = FALSE
  )
}

fit_ccw_finegray_competing <- function(
  ccw_obj, cohort_label, endpoint_code, endpoint_label, fg_time_col, fg_status_col
) {
  cl <- ccw_obj$clones_df %>%
    mutate(
      raw_t = pmax(0.1, as.numeric(.data[[fg_time_col]])),
      raw_s = as.integer(.data[[fg_status_col]]),
      # Apply CCW artificial censoring at `t_censor`
      fg_t_ccw = pmin(raw_t, t_censor),
      fg_s_ccw = ifelse(raw_t <= t_censor, raw_s, 0L),
      fg_fac = factor(fg_s_ccw, levels = 0:2, labels = c("censor", "primary", "death"))
    ) %>%
    filter(!is.na(fg_t_ccw) & !is.na(fg_s_ccw))

  n_elig <- nrow(ccw_obj$df)
  ev_1 <- sum(cl$fg_s_ccw[cl$arm == 1L] == 1L)
  ev_0 <- sum(cl$fg_s_ccw[cl$arm == 0L] == 1L)

  w1 <- cl$ipcw_trunc[cl$arm == 1L & cl$is_uncensored]
  s1 <- cl$fg_s_ccw[cl$arm == 1L & cl$is_uncensored] == 1L
  w0 <- cl$ipcw_trunc[cl$arm == 0L & cl$is_uncensored]
  s0 <- cl$fg_s_ccw[cl$arm == 0L & cl$is_uncensored] == 1L
  r1 <- if (sum(w1) > 0) round(100.0 * sum(w1 * s1) / sum(w1), 2) else NA_real_
  r0 <- if (sum(w0) > 0) round(100.0 * sum(w0 * s0) / sum(w0), 2) else NA_real_
  arr_pct <- if (is.finite(r0) && is.finite(r1)) round(r0 - r1, 2) else NA_real_

  fg_fit <- tryCatch({
    fg_dat <- survival::finegray(
      survival::Surv(fg_t_ccw, fg_fac) ~ arm + cohort_stay_id,
      data = cl,
      weights = ipcw_trunc,
      etype = "primary"
    )
    suppressWarnings(
      survival::coxph(
        survival::Surv(fgstart, fgstop, fgstatus) ~ arm,
        data = fg_dat,
        weights = fgwt,
        cluster = cohort_stay_id,
        control = survival::coxph.control(iter.max = 60)
      )
    )
  }, error = function(e) NULL)

  if (is.null(fg_fit) || any(!is.finite(coef(fg_fit)))) {
    return(data.frame(
      cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
      model_method = "CCW_IPCW_FineGray_CompetingRisk", effect_measure = "sHR", converged = FALSE,
      n_eligible_masked = mask_small_cell(n_elig),
      events_arm1_masked = mask_small_cell(ev_1),
      events_arm0_masked = mask_small_cell(ev_0),
      risk_arm1_pct = r1, risk_arm0_pct = r0, arr_pct = arr_pct,
      estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  b <- as.numeric(coef(fg_fit)[1])
  se <- sqrt(max(1e-12, as.numeric(vcov(fg_fit)[1, 1])))
  z <- b / se
  pval <- 2.0 * pnorm(-abs(z))

  data.frame(
    cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
    model_method = "CCW_IPCW_FineGray_CompetingRisk", effect_measure = "sHR", converged = TRUE,
    n_eligible_masked = mask_small_cell(n_elig),
    events_arm1_masked = mask_small_cell(ev_1),
    events_arm0_masked = mask_small_cell(ev_0),
    risk_arm1_pct = r1, risk_arm0_pct = r0, arr_pct = arr_pct,
    estimate = round(exp(b), 4),
    ci_lower95 = round(exp(b - 1.96 * se), 4),
    ci_upper95 = round(exp(b + 1.96 * se), 4),
    p_value = round(pval, 6),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 4b. Phase 8: Saturated IPCW Pooled-Logistic Discrete-Time MSM (Binary Endpoints)
# ------------------------------------------------------------------------------
# Time slices: 12h over the grace period (aligned with `sw0_mat` windows 0-3) and 24h afterwards.
# Within slice k, clone-level hazards are estimated by the saturated (arm x slice) pooled-logistic
# MLE, i.e. the IPCW-weighted event proportion among clones at risk in slice k, using the
# time-sliced cumulative weights (Arm 0: `sw0_mat_trunc[, k]` pre-48h, `w_end_0` post-48h;
# Arm 1: 1 pre-48h, `w_end_1` post-48h). Death-competing endpoints use a discrete
# Aalen-Johansen cumulative incidence: CIF = sum_k h1_k * prod_{j<k} (1 - h1_j - h2_j).
msm_cuts <- function(horizon) {
  cuts <- c(0.0, 12.0, 24.0, 36.0, 48.0)
  if (horizon > 48.0) cuts <- c(cuts, seq(72.0, horizon, by = 24.0))
  if (tail(cuts, 1L) < horizon - 1e-9) cuts <- c(cuts, horizon)
  unique(cuts)
}

msm_weight_matrix <- function(ccw_obj, arm_val, cuts) {
  n <- nrow(ccw_obj$df)
  K <- length(cuts) - 1L
  W <- matrix(1.0, nrow = n, ncol = K)
  for (k in seq_len(K)) {
    if (cuts[k + 1L] <= 48.0 + 1e-9) {
      W[, k] <- if (arm_val == 1L) 1.0 else ccw_obj$sw0_mat_trunc[, k]
    } else {
      W[, k] <- if (arm_val == 1L) ccw_obj$w_end_1 else ccw_obj$w_end_0
    }
  }
  W
}

msm_cif_by_arm <- function(ccw_obj, time_vec, status_vec, horizon, idx = NULL) {
  cuts <- msm_cuts(horizon)
  K <- length(cuts) - 1L
  n <- nrow(ccw_obj$df)
  if (is.null(idx)) idx <- seq_len(n)
  a <- cuts[-length(cuts)]
  b <- cuts[-1L]
  mid <- a + 0.5 * (b - a)
  tt_all <- pmax(0.05, as.numeric(time_vec))
  st_all <- as.integer(status_vec)
  st_all[is.na(st_all)] <- 0L
  tt_all[!is.finite(tt_all)] <- horizon
  out <- list()
  for (arm_val in c(1L, 0L)) {
    t_cens <- if (arm_val == 1L) ccw_obj$t_cens_1 else ccw_obj$t_cens_0
    obs_end <- pmin(horizon, tt_all, t_cens)
    st_obs <- ifelse(tt_all <= horizon & tt_all <= t_cens, st_all, 0L)
    W <- msm_weight_matrix(ccw_obj, arm_val, cuts)[idx, , drop = FALSE]
    oe <- obs_end[idx]
    so <- st_obs[idx]
    at_start <- outer(oe, a, ">")
    in_k <- at_start & outer(oe, b, "<=")
    e1 <- in_k & (so == 1L)
    e2 <- in_k & (so == 2L)
    # Actuarial half-slice rule: clones censored in the first half of a slice are not at risk in it
    half_drop <- in_k & (so == 0L) & outer(oe, mid, "<")
    at_risk <- at_start & !half_drop
    den <- colSums(W * at_risk)
    h1 <- ifelse(den > 0, colSums(W * e1) / den, 0.0)
    h2 <- ifelse(den > 0, colSums(W * e2) / den, 0.0)
    s_prev <- cumprod(c(1.0, pmax(0.0, 1.0 - h1 - h2)))[seq_len(K)]
    out[[as.character(arm_val)]] <- list(risk = sum(h1 * s_prev), events = sum(e1))
  }
  out
}

msm_endpoint_specs <- function(df) {
  list(
    list(
      code = "death_in_hosp_28d",
      label = "28-Day In-Hospital All-Cause Mortality (Discharge Censored)",
      method = "CCW_IPCW_PooledLogistic_MSM",
      horizon = 672.0,
      time = df$hosp_end_hr,
      status = ifelse(df$death_in_hosp == 1 & df$hosp_end_hr <= 672.0, 1L, 0L)
    ),
    list(
      code = "death_in_hosp_28d_cif",
      label = "28-Day In-Hospital Mortality (Alive Discharge Competing CIF)",
      method = "CCW_IPCW_CompetingDischarge_CIF",
      horizon = 672.0,
      time = pmin(672.0, df$hosp_end_hr),
      status = ifelse(
        df$death_in_hosp == 1 & df$hosp_end_hr <= 672.0, 1L,
        ifelse(df$death_in_hosp == 0 & df$hosp_end_hr <= 672.0, 2L, 0L)
      )
    ),
    list(
      code = "make28_in_hosp",
      label = "MAKE-28 Composite Renal Endpoint",
      method = "CCW_IPCW_PooledLogistic_MSM",
      horizon = 672.0,
      time = df$t_make28,
      status = as.integer(df$ev_make28)
    ),
    list(
      code = "make28_in_hosp_cif",
      label = "MAKE-28 In-Hospital Composite (Alive Discharge Competing CIF)",
      method = "CCW_IPCW_CompetingDischarge_CIF",
      horizon = 672.0,
      time = ifelse(df$ev_make28 == 1L, df$t_make28, pmin(672.0, df$hosp_end_hr)),
      status = ifelse(
        df$ev_make28 == 1L, 1L,
        ifelse(df$death_in_hosp == 0 & df$hosp_end_hr <= 672.0, 2L, 0L)
      )
    ),
    list(
      code = "aki_stage23_scr_only_7d",
      label = "Pure-SCr KDIGO AKI Stage 2-3 (7d, Death Competing)",
      method = "CCW_IPCW_PooledLogistic_MSM",
      horizon = 168.0,
      time = as.numeric(df$fg_aki23_scr_time_hr),
      status = as.integer(df$fg_aki23_scr_status)
    )
  )
}

compute_msm_point <- function(ccw_obj, classes, class_codes = c("make28_in_hosp")) {
  df <- ccw_obj$df
  res <- list()
  for (sp in msm_endpoint_specs(df)) {
    ov <- msm_cif_by_arm(ccw_obj, sp$time, sp$status, sp$horizon)
    by_cls <- list()
    if (sp$code %in% class_codes) {
      for (g in classes) {
        idx_g <- which(df$traj_class == g)
        by_cls[[as.character(g)]] <- if (length(idx_g) >= 10L) {
          msm_cif_by_arm(ccw_obj, sp$time, sp$status, sp$horizon, idx_g)
        } else {
          NULL
        }
      }
    }
    res[[sp$code]] <- list(
      code = sp$code, label = sp$label, method = sp$method,
      overall = ov, by_class = by_cls, n_by_class = table(df$traj_class)
    )
  }
  res
}

boot_ratio_stats <- function(r1, r0, b1, b0) {
  rr <- if (is.finite(r0) && r0 > 0) r1 / r0 else NA_real_
  ok_r <- is.finite(b1) & is.finite(b0) & b1 > 0 & b0 > 0
  lrr_b <- log(b1[ok_r] / b0[ok_r])
  ok_a <- is.finite(b1) & is.finite(b0)
  arr_b <- 100.0 * (b0[ok_a] - b1[ok_a])
  se <- if (length(lrr_b) >= 5L) sd(lrr_b) else NA_real_
  ci <- if (length(lrr_b) >= 5L) exp(quantile(lrr_b, c(0.025, 0.975), names = FALSE)) else c(NA_real_, NA_real_)
  arr_ci <- if (length(arr_b) >= 5L) quantile(arr_b, c(0.025, 0.975), names = FALSE) else c(NA_real_, NA_real_)
  pval <- if (is.finite(se) && se > 0 && is.finite(rr) && rr > 0) 2.0 * pnorm(-abs(log(rr) / se)) else NA_real_
  list(
    rr = rr, lo = ci[1], hi = ci[2], p = pval, se_log = se,
    arr = 100.0 * (r0 - r1), arr_lo = arr_ci[1], arr_hi = arr_ci[2], n_ok = length(lrr_b)
  )
}

msm_row <- function(cohort_label, code, label, n_elig, ev1, ev0, r1, r0, st, model_method = "CCW_IPCW_PooledLogistic_MSM") {
  conv <- is.finite(st$rr) && st$rr > 0 && is.finite(st$lo) && is.finite(st$hi)
  data.frame(
    cohort = cohort_label, endpoint_code = code, endpoint_label = label,
    model_method = model_method, effect_measure = "RR", converged = conv,
    n_eligible_masked = mask_small_cell(n_elig),
    events_arm1_masked = mask_small_cell(ev1),
    events_arm0_masked = mask_small_cell(ev0),
    risk_arm1_pct = round(100.0 * r1, 2), risk_arm0_pct = round(100.0 * r0, 2),
    arr_pct = round(st$arr, 2),
    arr_ci_lower95 = round(st$arr_lo, 2), arr_ci_upper95 = round(st$arr_hi, 2),
    estimate = round(st$rr, 4), ci_lower95 = round(st$lo, 4), ci_upper95 = round(st$hi, 4),
    p_value = round(st$p, 6), n_bootstrap_ok = st$n_ok,
    stringsAsFactors = FALSE
  )
}

run_msm_bootstrap_suite <- function(
  df, ccw_point, cohort_label, B, seed,
  target_flag_col = "atorva_48h_flag", target_hr_col = "first_atorva_hr_48h"
) {
  classes <- sort(unique(df$traj_class))
  pt <- compute_msm_point(ccw_point, classes)
  codes <- names(pt)
  n <- nrow(df)
  n_col <- 2L + 2L * length(classes)
  boot <- lapply(codes, function(cd) matrix(NA_real_, nrow = B, ncol = n_col))
  names(boot) <- codes

  set.seed(seed)
  for (bi in seq_len(B)) {
    ids <- sample.int(n, n, replace = TRUE)
    ccw_b <- tryCatch(
      suppressWarnings(build_ccw_clones_and_ipcw(df[ids, , drop = FALSE], target_flag_col, target_hr_col, light = TRUE)),
      error = function(e) NULL
    )
    if (is.null(ccw_b)) next
    pb <- tryCatch(compute_msm_point(ccw_b, classes), error = function(e) NULL)
    if (is.null(pb)) next
    for (cd in codes) {
      v <- c(pb[[cd]]$overall[["1"]]$risk, pb[[cd]]$overall[["0"]]$risk)
      for (g in classes) {
        x <- pb[[cd]]$by_class[[as.character(g)]]
        v <- c(v, if (is.null(x)) c(NA_real_, NA_real_) else c(x[["1"]]$risk, x[["0"]]$risk))
      }
      boot[[cd]][bi, ] <- v
    }
  }

  overall_rows <- list()
  class_rows <- list()
  logrr <- c()
  for (cd in codes) {
    o <- pt[[cd]]$overall
    st <- boot_ratio_stats(o[["1"]]$risk, o[["0"]]$risk, boot[[cd]][, 1L], boot[[cd]][, 2L])
    logrr[cd] <- if (is.finite(st$rr) && st$rr > 0) log(st$rr) else NA_real_
    overall_rows[[cd]] <- msm_row(
      cohort_label, cd, pt[[cd]]$label, n, o[["1"]]$events, o[["0"]]$events,
      o[["1"]]$risk, o[["0"]]$risk, st, model_method = pt[[cd]]$method
    )

    if (length(pt[[cd]]$by_class) > 0L) {
      # Wald interaction test on bootstrap covariance of class-specific log(RR) contrasts vs Class 1
      lrr_mat <- sapply(seq_along(classes), function(j) {
        b1 <- boot[[cd]][, 1L + 2L * j]
        b0 <- boot[[cd]][, 2L + 2L * j]
        ifelse(is.finite(b1) & is.finite(b0) & b1 > 0 & b0 > 0, log(b1 / b0), NA_real_)
      })
      if (!is.matrix(lrr_mat)) lrr_mat <- matrix(lrr_mat, ncol = length(classes))
      pt_lrr <- sapply(classes, function(g) {
        x <- pt[[cd]]$by_class[[as.character(g)]]
        if (is.null(x) || x[["1"]]$risk <= 0 || x[["0"]]$risk <= 0) NA_real_ else log(x[["1"]]$risk / x[["0"]]$risk)
      })
      p_int <- NA_real_
      if (length(classes) >= 2L && all(is.finite(pt_lrr))) {
        d_pt <- pt_lrr[-1L] - pt_lrr[1L]
        d_b <- lrr_mat[, -1L, drop = FALSE] - lrr_mat[, 1L]
        d_b <- d_b[stats::complete.cases(d_b), , drop = FALSE]
        if (nrow(d_b) >= 10L) {
          V <- stats::cov(d_b)
          stat <- tryCatch(as.numeric(t(d_pt) %*% solve(V + diag(1e-10, length(d_pt)), d_pt)), error = function(e) NA_real_)
          if (is.finite(stat) && stat >= 0) p_int <- round(pchisq(stat, df = length(d_pt), lower.tail = FALSE), 6)
        }
      }
      for (j in seq_along(classes)) {
        g <- classes[j]
        x <- pt[[cd]]$by_class[[as.character(g)]]
        if (is.null(x)) next
        st_g <- boot_ratio_stats(x[["1"]]$risk, x[["0"]]$risk, boot[[cd]][, 1L + 2L * j], boot[[cd]][, 2L + 2L * j])
        class_rows[[length(class_rows) + 1L]] <- msm_row(
          cohort_label, cd, "MAKE-28 Composite", sum(df$traj_class == g),
          x[["1"]]$events, x[["0"]]$events, x[["1"]]$risk, x[["0"]]$risk, st_g
        ) %>%
          mutate(analysis_frame = "Full_CCW_Cohort", traj_class = g, traj_label = paste0("Class ", g), p_interaction = p_int)
      }
    }
  }
  list(overall_rows = bind_rows(overall_rows), class_rows = bind_rows(class_rows), logrr = logrr, n_boot = B)
}

run_primary_outcomes_suite <- function(ccw_obj, cohort_label, is_mimic = FALSE, msm_res = NULL) {
  df <- ccw_obj$df
  # 1A. 28d In-Hospital Mortality: Counting-Process Cox HR (MSM RR/ARR row added from `msm_res`)
  ih_mort_ev <- ifelse(df$death_in_hosp == 1 & df$hosp_end_hr <= 672.0, 1L, 0L)
  r_mort_ih <- fit_ccw_cox_endpoint(
    ccw_obj, cohort_label, "death_in_hosp_28d_cox",
    "28-Day In-Hospital All-Cause Mortality (Counting-Process Cox)",
    df$hosp_end_hr, ih_mort_ev, 672.0
  )

  extra_mimic <- list()
  if (isTRUE(is_mimic)) {
    reg_t28 <- ifelse(df$death_28d == 1, pmin(672.0, pmax(0.5, as.numeric(df$followup_days) * 24.0)), 672.0)
    reg_t90 <- ifelse(df$death_90d == 1, pmin(2160.0, pmax(0.5, as.numeric(df$followup_days) * 24.0)), 2160.0)
    extra_mimic[[1L]] <- fit_ccw_cox_endpoint(
      ccw_obj, cohort_label, "death_28d_all_cause",
      "28-Day All-Cause Mortality (MIMIC Registry-Linked)",
      reg_t28, as.integer(df$death_28d), 672.0
    )
    extra_mimic[[2L]] <- fit_ccw_cox_endpoint(
      ccw_obj, cohort_label, "death_90d_all_cause",
      "90-Day All-Cause Mortality (MIMIC Registry-Linked)",
      reg_t90, as.integer(df$death_90d), 2160.0
    )
  }

  # 1B. MAKE-28 time-to-event Cox in the identical counting-process framework as mortality
  r_make_cox <- fit_ccw_cox_endpoint(
    ccw_obj, cohort_label, "make28_in_hosp_cox",
    "MAKE-28 Time-to-Event (Counting-Process Cox)",
    df$t_make28, df$ev_make28, 672.0
  )
  r_crrt_fg <- fit_ccw_finegray_competing(
    ccw_obj, cohort_label, "crrt_hosp_competing", "Hospital CRRT Initiation (Death Competing)",
    "fg_crrt_time_hr", "fg_crrt_status"
  )
  r_aki_scr_fg <- fit_ccw_finegray_competing(
    ccw_obj, cohort_label, "aki_stage23_scr_competing", "Pure-SCr KDIGO Stage 2-3 (Death Competing)",
    "fg_aki23_scr_time_hr", "fg_aki23_scr_status"
  )

  bind_rows(
    if (!is.null(msm_res)) msm_res$overall_rows else NULL,
    r_mort_ih, bind_rows(extra_mimic), r_make_cox, r_crrt_fg, r_aki_scr_fg
  )
}

# ------------------------------------------------------------------------------
# 4c. Phase 8: 48h-Landmark IPTW (NCOs) & Active-Comparator (Intensity) Estimators
# ------------------------------------------------------------------------------
iptw_stabilized <- function(sub, treat_col, covs, smd_cols = covs) {
  z <- as.integer(sub[[treat_col]])
  p_m <- mean(z)
  ps <- rep(p_m, nrow(sub))
  covs <- select_nonconstant_cols(sub, covs)
  if (length(covs) > 0L && sum(z == 1L) >= 5L && sum(z == 0L) >= 5L) {
    fml <- as.formula(paste(treat_col, "~", paste(covs, collapse = " + ")))
    fit <- tryCatch(suppressWarnings(glm(fml, family = binomial(), data = sub, control = glm.control(maxit = 80))), error = function(e) NULL)
    if (is_valid_glm_fit(fit)) ps <- pmin(pmax(as.numeric(fitted(fit)), 0.02), 0.98)
  }
  sw <- ifelse(z == 1L, p_m / ps, (1.0 - p_m) / (1.0 - ps))
  qs <- quantile(sw, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
  w <- pmin(pmax(sw, qs[1]), qs[2])
  smd_cols <- intersect(smd_cols, names(sub))
  smd_w <- vapply(smd_cols, function(cc) weighted_abs_smd(as.numeric(sub[[cc]]), z, w), numeric(1))
  smd_u <- vapply(smd_cols, function(cc) weighted_abs_smd(as.numeric(sub[[cc]]), z, rep(1.0, length(z))), numeric(1))
  list(
    w = w, covs = covs,
    max_smd_weighted = if (length(smd_w)) round(max(smd_w, na.rm = TRUE), 4) else NA_real_,
    max_smd_unweighted = if (length(smd_u)) round(max(smd_u, na.rm = TRUE), 4) else NA_real_
  )
}

fit_weighted_binary_row <- function(sub, w, adj_covs, cohort_label, code, label, method, outcome_col, max_smd = NA_real_) {
  y <- as.numeric(sub[[outcome_col]])
  z <- as.integer(sub$treat)
  w1 <- w[z == 1L]; w0 <- w[z == 0L]
  r1 <- if (sum(w1) > 0) 100.0 * sum(w1 * y[z == 1L]) / sum(w1) else NA_real_
  r0 <- if (sum(w0) > 0) 100.0 * sum(w0 * y[z == 0L]) / sum(w0) else NA_real_
  base <- data.frame(
    cohort = cohort_label, endpoint_code = code, endpoint_label = label,
    model_method = method, effect_measure = "aRR", converged = FALSE,
    n_eligible_masked = mask_small_cell(nrow(sub)),
    events_arm1_masked = mask_small_cell(sum(y[z == 1L] == 1)),
    events_arm0_masked = mask_small_cell(sum(y[z == 0L] == 1)),
    risk_arm1_pct = round(r1, 2), risk_arm0_pct = round(r0, 2), arr_pct = round(r0 - r1, 2),
    estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_,
    max_abs_smd_weighted = max_smd,
    stringsAsFactors = FALSE
  )
  if (sum(y == 1) < 3L || sum(z == 1L) < 3L || sum(z == 0L) < 3L) return(base)
  dat <- sub
  dat$y_bin <- y
  dat$w_fit <- w
  adj <- select_nonconstant_cols(dat, adj_covs)
  fml <- as.formula(paste("y_bin ~", paste(c("treat", adj), collapse = " + ")))
  fit <- tryCatch(
    suppressWarnings(glm(fml, family = poisson(link = "log"), data = dat, weights = w_fit, control = glm.control(maxit = 80))),
    error = function(e) NULL
  )
  if (is.null(fit) || !isTRUE(fit$converged) || !is.finite(coef(fit)["treat"])) {
    fit <- tryCatch(
      suppressWarnings(glm(y_bin ~ treat, family = poisson(link = "log"), data = dat, weights = w_fit)),
      error = function(e) NULL
    )
  }
  if (is.null(fit) || !isTRUE(fit$converged) || !is.finite(coef(fit)["treat"])) return(base)
  V <- sandwich::vcovHC(fit, type = "HC1")
  bt <- as.numeric(coef(fit)["treat"])
  se <- sqrt(max(1e-12, as.numeric(V["treat", "treat"])))
  if (!is.finite(bt) || !is.finite(se) || abs(bt) > log(100.0)) return(base)  # quasi-separation guard
  base$converged <- TRUE
  base$estimate <- round(exp(bt), 4)
  base$ci_lower95 <- round(exp(bt - 1.96 * se), 4)
  base$ci_upper95 <- round(exp(bt + 1.96 * se), 4)
  base$p_value <- round(2.0 * pnorm(-abs(bt / se)), 6)
  base
}

fit_weighted_cox_row <- function(time_v, ev_v, z, w, cohort_label, code, label, method, max_smd = NA_real_) {
  dat <- data.frame(tt = pmax(0.05, time_v), ev = as.integer(ev_v), treat = as.integer(z), w_fit = w)
  w1 <- w[z == 1L]; w0 <- w[z == 0L]
  r1 <- 100.0 * sum(w1 * dat$ev[z == 1L]) / max(1e-9, sum(w1))
  r0 <- 100.0 * sum(w0 * dat$ev[z == 0L]) / max(1e-9, sum(w0))
  base <- data.frame(
    cohort = cohort_label, endpoint_code = code, endpoint_label = label,
    model_method = method, effect_measure = "HR", converged = FALSE,
    n_eligible_masked = mask_small_cell(nrow(dat)),
    events_arm1_masked = mask_small_cell(sum(dat$ev[z == 1L])),
    events_arm0_masked = mask_small_cell(sum(dat$ev[z == 0L])),
    risk_arm1_pct = round(r1, 2), risk_arm0_pct = round(r0, 2), arr_pct = round(r0 - r1, 2),
    estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_,
    max_abs_smd_weighted = max_smd,
    stringsAsFactors = FALSE
  )
  if (sum(dat$ev) < 3L) return(base)
  fit <- tryCatch(
    suppressWarnings(survival::coxph(survival::Surv(tt, ev) ~ treat, data = dat, weights = w_fit, robust = TRUE)),
    error = function(e) NULL
  )
  if (is.null(fit) || !is.finite(coef(fit)[1])) return(base)
  bt <- as.numeric(coef(fit)[1])
  se <- sqrt(max(1e-12, as.numeric(vcov(fit)[1, 1])))
  base$converged <- TRUE
  base$estimate <- round(exp(bt), 4)
  base$ci_lower95 <- round(exp(bt - 1.96 * se), 4)
  base$ci_upper95 <- round(exp(bt + 1.96 * se), 4)
  base$p_value <- round(2.0 * pnorm(-abs(bt / se)), 6)
  base
}

# NCOs carry only hospitalization-level codes (no timestamps), so they are contrasted in the 48h
# landmark population: clones alive & in hospital at 48h who either initiated the target statin
# (without a prior non-target statin) or received no statin within 48h.
run_landmark48_nco <- function(df, cohort_label,
                               target_flag_col = "atorva_48h_flag", target_hr_col = "first_atorva_hr_48h") {
  tf <- as.integer(ifelse(is.na(df[[target_flag_col]]), 0L, df[[target_flag_col]]))
  th <- as.numeric(df[[target_hr_col]])
  ah <- as.numeric(df$first_any_statin_hr_48h)
  anyf <- as.integer(ifelse(is.na(df$any_statin_48h_flag), 0L, df$any_statin_48h_flag))
  other_first <- anyf == 1L & (tf == 0L | (!is.na(ah) & !is.na(th) & ah < th - 1e-4))
  keep <- as.numeric(df$hosp_end_hr) > 48.0 & ((tf == 1L & !other_first) | anyf == 0L)
  sub <- df[keep, , drop = FALSE]
  sub$treat <- as.integer(tf[keep] == 1L)
  if (nrow(sub) < 30L || sum(sub$treat == 1L) < 8L || sum(sub$treat == 0L) < 8L) return(NULL)
  covs <- c(BASE_COVS, GRACE_TV_COVS)
  ipw <- iptw_stabilized(sub, "treat", covs)
  bind_rows(
    fit_weighted_binary_row(
      sub, ipw$w, ipw$covs, cohort_label, "nco_uti_flag",
      "Negative Control 1: Urinary Tract Infection (Primary NCO)",
      "Landmark48h_IPTW_ModifiedPoisson", "nco_uti_flag", ipw$max_smd_weighted
    ),
    fit_weighted_binary_row(
      sub, ipw$w, ipw$covs, cohort_label, "nco_pressure_ulcer_flag",
      "Negative Control 2: Pressure Ulcer (Secondary NCO)",
      "Landmark48h_IPTW_ModifiedPoisson", "nco_pressure_ulcer_flag", ipw$max_smd_weighted
    )
  )
}

# Active comparator (new-user, initiator-only): time zero = first in-ICU statin order within 48h.
run_active_comparator <- function(df, cohort_label, atorva_only = FALSE) {
  sub <- df %>%
    filter(
      any_statin_48h_flag == 1,
      !is.na(first_any_statin_hr_48h),
      !is.na(first_statin_mol)
    )
  if (isTRUE(atorva_only)) {
    sub <- sub %>% filter(first_statin_mol == "atorvastatin") %>%
      mutate(treat = as.integer(!is.na(first_statin_dose) & first_statin_dose >= 40.0))
    contrast <- "Atorvastatin_ge40mg_vs_lt40mg_Initiators"
  } else {
    sub <- sub %>% mutate(treat = as.integer(first_statin_hi == 1L))
    contrast <- "High_Intensity_vs_Moderate_Low_Intensity_Statin"
  }
  sub <- sub %>%
    mutate(t0 = as.numeric(first_any_statin_hr_48h)) %>%
    filter(hosp_end_hr > t0, is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > t0)
  if (nrow(sub) < 30L || sum(sub$treat == 1L) < 8L || sum(sub$treat == 0L) < 8L) return(NULL)

  # Covariates from the last COMPLETE 12h window before initiation (w0 if initiated in 0-12h)
  k_pre <- pmax(0L, as.integer(floor(sub$t0 / 12.0)) - 1L)
  pick <- function(pref) {
    m <- as.matrix(sub[, paste0(pref, 0:3), drop = FALSE])
    m[cbind(seq_len(nrow(sub)), k_pre + 1L)]
  }
  sub$map_pre <- pick("map_w")
  sub$log_scr_pre <- log(pmax(pick("scr_w"), 0.2))
  sub$asinh_vis_pre <- asinh(pmax(0.0, pick("vis_w")) / 10.0)
  sub$mv_pre <- as.numeric(sub$mv_onset <= sub$t0)
  covs <- c(BASE_COVS, "map_pre", "log_scr_pre", "asinh_vis_pre", "mv_pre")
  ipw <- iptw_stabilized(sub, "treat", covs)
  w <- ipw$w

  death_t <- pmin(672.0, sub$hosp_end_hr) - sub$t0
  death_e <- ifelse(sub$death_in_hosp == 1 & sub$hosp_end_hr <= 672.0, 1L, 0L)
  rows <- list(
    fit_weighted_cox_row(death_t, death_e, sub$treat, w, cohort_label, "death_in_hosp_28d",
                         "28-Day In-Hospital Mortality (from Initiation)", "ActiveComparator_IPTW_Cox", ipw$max_smd_weighted),
    fit_weighted_cox_row(sub$t_make28 - sub$t0, sub$ev_make28, sub$treat, w, cohort_label, "make28_in_hosp",
                         "MAKE-28 Time-to-Event (from Initiation)", "ActiveComparator_IPTW_Cox", ipw$max_smd_weighted),
    fit_weighted_binary_row(sub, w, ipw$covs, cohort_label, "make28_in_hosp_binary", "MAKE-28 Composite (Risk Ratio)",
                            "ActiveComparator_IPTW_ModifiedPoisson", "make28_in_hosp", ipw$max_smd_weighted)
  )
  aki_free <- !(as.integer(sub$fg_aki23_scr_status) == 1L & as.numeric(sub$fg_aki23_scr_time_hr) <= sub$t0)
  sub_aki <- sub[aki_free, , drop = FALSE]
  if (nrow(sub_aki) >= 30L) {
    rows[[length(rows) + 1L]] <- fit_weighted_binary_row(
      sub_aki, w[aki_free], ipw$covs, cohort_label, "aki_stage23_scr_only_7d",
      "Pure-SCr KDIGO AKI Stage 2-3 (7d, AKI-free at Initiation)",
      "ActiveComparator_IPTW_ModifiedPoisson", "aki_stage23_scr_only_7d", ipw$max_smd_weighted
    )
  }
  for (nco in list(c("nco_uti_flag", "Negative Control 1: Urinary Tract Infection"),
                   c("nco_pressure_ulcer_flag", "Negative Control 2: Pressure Ulcer"))) {
    rows[[length(rows) + 1L]] <- fit_weighted_binary_row(
      sub, w, ipw$covs, cohort_label, nco[1], nco[2],
      "ActiveComparator_IPTW_ModifiedPoisson", nco[1], ipw$max_smd_weighted
    )
  }
  list(
    rows = bind_rows(rows) %>% mutate(sensitivity_suite = "5_Active_Comparator_Intensity", contrast = contrast),
    balance = list(
      cohort = cohort_label, contrast = contrast,
      n_high_masked = mask_small_cell(sum(sub$treat == 1L)),
      n_comparator_masked = mask_small_cell(sum(sub$treat == 0L)),
      max_abs_smd_unweighted = ipw$max_smd_unweighted,
      max_abs_smd_weighted = ipw$max_smd_weighted,
      all_smd_lt_0_10 = isTRUE(ipw$max_smd_weighted < 0.10)
    )
  )
}

# ------------------------------------------------------------------------------
# 5. Trajectory HTE (`P_interaction`) & 72h Landmark CRRT-Free Class 3 Verification
# ------------------------------------------------------------------------------
compute_wald_interaction_p <- function(betas_all, vcov_mat, int_terms) {
  present <- intersect(int_terms, names(betas_all))
  present <- intersect(present, rownames(vcov_mat))
  if (length(present) == 0L) return(NA_real_)
  b_sub <- as.numeric(betas_all[present])
  V_sub <- as.matrix(vcov_mat[present, present, drop = FALSE])
  if (any(!is.finite(b_sub)) || any(!is.finite(V_sub))) return(NA_real_)
  stat <- tryCatch(
    as.numeric(t(b_sub) %*% solve(V_sub + diag(1e-10, length(b_sub)), b_sub)),
    error = function(e) NA_real_
  )
  if (!is.finite(stat) || stat < 0.0) return(NA_real_)
  round(pchisq(stat, df = length(b_sub), lower.tail = FALSE), 6)
}

run_trajectory_hte_suite <- function(ccw_obj, cohort_label, msm_res = NULL) {
  df <- ccw_obj$df
  classes <- sort(unique(df$traj_class))
  out_rows <- list()

  # --- Part A: Full-CCW Interaction & Stratum Effects (28d In-Hospital Death & MAKE-28) ---
  ih_mort_ev <- ifelse(df$death_in_hosp == 1 & df$hosp_end_hr <= 672.0, 1L, 0L)
  cp_df <- build_counting_process_df(ccw_obj, df$hosp_end_hr, ih_mort_ev, 672.0) %>%
    mutate(traj_fac = factor(traj_class, levels = classes))

  cox_int_fit <- tryCatch(
    suppressWarnings(
      survival::coxph(
        survival::Surv(tstart, tstop, event) ~ arm * traj_fac,
        data = cp_df, weights = w_ipcw, cluster = cohort_stay_id
      )
    ),
    error = function(e) NULL
  )
  p_int_mort_ccw <- if (!is.null(cox_int_fit)) {
    int_nms <- grep("^arm:traj_fac", names(coef(cox_int_fit)), value = TRUE)
    compute_wald_interaction_p(coef(cox_int_fit), vcov(cox_int_fit), int_nms)
  } else {
    NA_real_
  }

  for (g in classes) {
    df_g <- df %>% filter(traj_class == g)
    if (nrow(df_g) >= 15L && sum(df_g$atorva_48h_flag == 1) >= 3L && sum(df_g$any_statin_48h_flag == 0) >= 3L) {
      # Slice pre-computed CCW objects to Class g (preserving global IPCW balance weights)
      idx_g <- which(df$traj_class == g)
      ccw_g <- list(
        df = df[idx_g, , drop = FALSE],
        clones_df = ccw_obj$clones_df %>% filter(traj_class == g),
        sw0_mat_trunc = ccw_obj$sw0_mat_trunc[idx_g, , drop = FALSE],
        w_end_1 = ccw_obj$w_end_1[idx_g],
        w_end_0 = ccw_obj$w_end_0[idx_g],
        t_cens_1 = ccw_obj$t_cens_1[idx_g],
        t_cens_0 = ccw_obj$t_cens_0[idx_g],
        base_covs = ccw_obj$base_covs
      )
      ev_g <- ifelse(ccw_g$df$death_in_hosp == 1 & ccw_g$df$hosp_end_hr <= 672.0, 1L, 0L)
      r_m <- fit_ccw_cox_endpoint(
        ccw_g, cohort_label, "death_in_hosp_28d", "28-Day In-Hospital Mortality",
        ccw_g$df$hosp_end_hr, ev_g, 672.0
      ) %>%
        mutate(analysis_frame = "Full_CCW_Cohort", traj_class = g, traj_label = paste0("Class ", g), p_interaction = p_int_mort_ccw)

      out_rows[[length(out_rows) + 1L]] <- r_m
    }
  }
  # MAKE-28 by class: IPCW pooled-logistic MSM risks/RR with bootstrap CIs & bootstrap-Wald P_interaction
  if (!is.null(msm_res) && nrow(msm_res$class_rows) > 0L) {
    out_rows[[length(out_rows) + 1L]] <- msm_res$class_rows
  }

  # --- Part B: Core 72h Landmark CRRT-Free Cohort Verification (Zero Immortal Time / Zero Early CRRT!) ---
  # At `t = 72h`, the entire `0-48h` grace period has already finished 24h prior.
  # Compare Atorvastatin (`atorva_48h_flag == 1` without prior other statin) vs No Statin (`any_statin_48h_flag == 0`)
  lm_df <- df %>%
    filter(
      hosp_end_hr > 72.0,
      is.na(in_hosp_death_hr_from_icu) | as.numeric(in_hosp_death_hr_from_icu) > 72.0,
      is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 72.0,
      (atorva_48h_flag == 1 | any_statin_48h_flag == 0)
    ) %>%
    mutate(
      treat = as.integer(atorva_48h_flag == 1),
      traj_fac = factor(traj_class, levels = classes),
      post72_crrt = ifelse(!is.na(crrt_onset_hr) & as.numeric(crrt_onset_hr) > 72.0, 1L, 0L),
      lm_mort_ev = ifelse(death_in_hosp == 1 & hosp_end_hr <= 672.0, 1L, 0L),
      lm_mort_t = pmax(0.05, pmin(672.0, hosp_end_hr) - 72.0),
      lm_crrt_s = case_when(post72_crrt == 1L ~ 1L, death_in_hosp == 1 ~ 2L, TRUE ~ 0L),
      lm_crrt_t = pmax(0.05, ifelse(post72_crrt == 1L, as.numeric(crrt_onset_hr), hosp_end_hr) - 72.0)
    )

  if (nrow(lm_df) >= 30L && sum(lm_df$treat == 1L) >= 8L && sum(lm_df$treat == 0L) >= 8L) {
    lm_covs <- select_nonconstant_cols(
      lm_df,
      c(ccw_obj$base_covs, GRACE_TV_COVS)
    )
    p_m <- mean(lm_df$treat)
    ps_lm <- rep(p_m, nrow(lm_df))
    if (length(lm_covs) > 0L) {
      f_ps <- as.formula(paste("treat ~", paste(lm_covs, collapse = " + ")))
      m_ps <- tryCatch(suppressWarnings(glm(f_ps, family = binomial(), data = lm_df)), error = function(e) NULL)
      if (is_valid_glm_fit(m_ps)) {
        ps_lm <- pmin(pmax(as.numeric(fitted(m_ps)), 0.02), 0.98)
      }
    }
    sw_lm <- ifelse(lm_df$treat == 1L, p_m / ps_lm, (1.0 - p_m) / (1.0 - ps_lm))
    qs_lm <- quantile(sw_lm, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    lm_df$w_lm <- pmin(pmax(sw_lm, qs_lm[1]), qs_lm[2])

    # Interaction P-values in 72h Landmark Cohort
    lm_cox_int <- tryCatch(
      suppressWarnings(survival::coxph(survival::Surv(lm_mort_t, lm_mort_ev) ~ treat * traj_fac, data = lm_df, weights = w_lm, robust = TRUE)),
      error = function(e) NULL
    )
    p_int_lm_mort <- if (!is.null(lm_cox_int)) {
      compute_wald_interaction_p(coef(lm_cox_int), vcov(lm_cox_int), grep("^treat:traj_fac", names(coef(lm_cox_int)), value = TRUE))
    } else NA_real_

    lm_pois_int <- tryCatch(
      suppressWarnings(glm(make28_in_hosp ~ treat * traj_fac, family = poisson(link = "log"), data = lm_df, weights = w_lm)),
      error = function(e) NULL
    )
    p_int_lm_make <- if (!is.null(lm_pois_int) && isTRUE(lm_pois_int$converged)) {
      V_lm <- sandwich::vcovHC(lm_pois_int, type = "HC1")
      compute_wald_interaction_p(coef(lm_pois_int), V_lm, grep("^treat:traj_fac", names(coef(lm_pois_int)), value = TRUE))
    } else NA_real_

    for (g in classes) {
      sub_g <- lm_df %>% filter(traj_class == g)
      if (nrow(sub_g) >= 12L && sum(sub_g$treat == 1L) >= 3L && sum(sub_g$treat == 0L) >= 3L) {
        w1 <- sub_g$w_lm[sub_g$treat == 1L]; w0 <- sub_g$w_lm[sub_g$treat == 0L]

        # (1) Landmark Post-72h 28d Mortality (`HR` & `ARR`)
        r1_m <- round(100.0 * sum(w1 * sub_g$lm_mort_ev[sub_g$treat == 1L]) / sum(w1), 2)
        r0_m <- round(100.0 * sum(w0 * sub_g$lm_mort_ev[sub_g$treat == 0L]) / sum(w0), 2)
        cx_g <- tryCatch(
          suppressWarnings(survival::coxph(survival::Surv(lm_mort_t, lm_mort_ev) ~ treat, data = sub_g, weights = w_lm, robust = TRUE)),
          error = function(e) NULL
        )
        if (!is.null(cx_g) && is.finite(coef(cx_g)[1])) {
          bm <- as.numeric(coef(cx_g)[1]); sem <- sqrt(max(1e-12, as.numeric(vcov(cx_g)[1, 1])))
          out_rows[[length(out_rows) + 1L]] <- data.frame(
            cohort = cohort_label, analysis_frame = "Landmark_72h_CRRT_Free",
            traj_class = g, traj_label = paste0("Class ", g),
            endpoint_code = "landmark72h_death_in_hosp_28d", endpoint_label = "Post-72h 28d In-Hospital Mortality",
            model_method = "Landmark72h_IPTW_Cox", effect_measure = "HR", converged = TRUE,
            n_eligible_masked = mask_small_cell(nrow(sub_g)),
            events_arm1_masked = mask_small_cell(sum(sub_g$lm_mort_ev[sub_g$treat == 1L])),
            events_arm0_masked = mask_small_cell(sum(sub_g$lm_mort_ev[sub_g$treat == 0L])),
            risk_arm1_pct = r1_m, risk_arm0_pct = r0_m, arr_pct = round(r0_m - r1_m, 2),
            estimate = round(exp(bm), 4), ci_lower95 = round(exp(bm - 1.96 * sem), 4), ci_upper95 = round(exp(bm + 1.96 * sem), 4),
            p_value = round(2.0 * pnorm(-abs(bm / sem)), 6), p_interaction = p_int_lm_mort,
            stringsAsFactors = FALSE
          )
        }

        # (2) Landmark Post-72h MAKE-28 (`aRR` & `ARR`)
        r1_mk <- round(100.0 * sum(w1 * sub_g$make28_in_hosp[sub_g$treat == 1L]) / sum(w1), 2)
        r0_mk <- round(100.0 * sum(w0 * sub_g$make28_in_hosp[sub_g$treat == 0L]) / sum(w0), 2)
        ps_g <- tryCatch(
          suppressWarnings(glm(make28_in_hosp ~ treat, family = poisson(link = "log"), data = sub_g, weights = w_lm)),
          error = function(e) NULL
        )
        if (!is.null(ps_g) && isTRUE(ps_g$converged)) {
          Vg <- sandwich::vcovHC(ps_g, type = "HC1")
          bk <- as.numeric(coef(ps_g)["treat"]); sek <- sqrt(max(1e-12, as.numeric(Vg["treat", "treat"])))
          out_rows[[length(out_rows) + 1L]] <- data.frame(
            cohort = cohort_label, analysis_frame = "Landmark_72h_CRRT_Free",
            traj_class = g, traj_label = paste0("Class ", g),
            endpoint_code = "landmark72h_make28_in_hosp", endpoint_label = "Post-72h MAKE-28 Composite",
            model_method = "Landmark72h_IPTW_ModifiedPoisson", effect_measure = "aRR", converged = TRUE,
            n_eligible_masked = mask_small_cell(nrow(sub_g)),
            events_arm1_masked = mask_small_cell(sum(sub_g$make28_in_hosp[sub_g$treat == 1L])),
            events_arm0_masked = mask_small_cell(sum(sub_g$make28_in_hosp[sub_g$treat == 0L])),
            risk_arm1_pct = r1_mk, risk_arm0_pct = r0_mk, arr_pct = round(r0_mk - r1_mk, 2),
            estimate = round(exp(bk), 4), ci_lower95 = round(exp(bk - 1.96 * sek), 4), ci_upper95 = round(exp(bk + 1.96 * sek), 4),
            p_value = round(2.0 * pnorm(-abs(bk / sek)), 6), p_interaction = p_int_lm_make,
            stringsAsFactors = FALSE
          )
        }

        # (3) Landmark Post-72h New-Onset CRRT (`sHR` & `ARR`, Death Competing)
        r1_c <- round(100.0 * sum(w1 * sub_g$post72_crrt[sub_g$treat == 1L]) / sum(w1), 2)
        r0_c <- round(100.0 * sum(w0 * sub_g$post72_crrt[sub_g$treat == 0L]) / sum(w0), 2)
        if (sum(sub_g$post72_crrt) >= 4L) {
          fg_g <- tryCatch({
            sub_g$fg_f <- factor(sub_g$lm_crrt_s, levels = 0:2, labels = c("censor", "crrt", "death"))
            fgd <- survival::finegray(survival::Surv(lm_crrt_t, fg_f) ~ treat + cohort_stay_id, data = sub_g, weights = w_lm, etype = "crrt")
            suppressWarnings(survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ treat, data = fgd, weights = fgwt, robust = TRUE))
          }, error = function(e) NULL)
          if (!is.null(fg_g) && is.finite(coef(fg_g)[1])) {
            bc <- as.numeric(coef(fg_g)[1]); sec <- sqrt(max(1e-12, as.numeric(vcov(fg_g)[1, 1])))
            out_rows[[length(out_rows) + 1L]] <- data.frame(
              cohort = cohort_label, analysis_frame = "Landmark_72h_CRRT_Free",
              traj_class = g, traj_label = paste0("Class ", g),
              endpoint_code = "landmark72h_crrt_post72h", endpoint_label = "Post-72h New-Onset CRRT (Competing Death)",
              model_method = "Landmark72h_IPTW_FineGray", effect_measure = "sHR", converged = TRUE,
              n_eligible_masked = mask_small_cell(nrow(sub_g)),
              events_arm1_masked = mask_small_cell(sum(sub_g$post72_crrt[sub_g$treat == 1L])),
              events_arm0_masked = mask_small_cell(sum(sub_g$post72_crrt[sub_g$treat == 0L])),
              risk_arm1_pct = r1_c, risk_arm0_pct = r0_c, arr_pct = round(r0_c - r1_c, 2),
              estimate = round(exp(bc), 4), ci_lower95 = round(exp(bc - 1.96 * sec), 4), ci_upper95 = round(exp(bc + 1.96 * sec), 4),
              p_value = round(2.0 * pnorm(-abs(bc / sec)), 6), p_interaction = NA_real_,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  bind_rows(out_rows) %>%
    select(
      cohort, analysis_frame, traj_class, traj_label, endpoint_code, endpoint_label,
      model_method, effect_measure, converged, n_eligible_masked,
      events_arm1_masked, events_arm0_masked, risk_arm1_pct, risk_arm0_pct, arr_pct,
      estimate, ci_lower95, ci_upper95, p_value, p_interaction
    )
}

# ------------------------------------------------------------------------------
# 6. `grf::causal_forest` CATE Estimation (Strictly Sanitized Quantiles Only!)
# ------------------------------------------------------------------------------
# ATE on the full 48h-landmark sample; falls back to the overlap-weighted estimand when estimated
# propensities approach 0/1 (reported via `ate_target_sample`).
safe_grf_ate <- function(cf) {
  est <- tryCatch(suppressWarnings(as.numeric(grf::average_treatment_effect(cf, target.sample = "all"))), error = function(e) c(NA_real_, NA_real_))
  tgt <- "all"
  if (!all(is.finite(est))) {
    est <- tryCatch(suppressWarnings(as.numeric(grf::average_treatment_effect(cf, target.sample = "overlap"))), error = function(e) c(NA_real_, NA_real_))
    tgt <- "overlap"
  }
  attr(est, "target") <- tgt
  est
}

run_causal_forest_cate <- function(mimic_df, eicu_df, cfg) {
  # Phase 18 Methodological Upgrade: Evaluate `grf::causal_forest` (which includes 0-72h trajectory
  # posterior probabilities `traj_prob_c1..3`) strictly in the 72h Landmark Alive & CRRT-Free population,
  # ensuring 100% of trajectory probabilities and covariates are historical baseline features at Landmark t0 = 72h!
  prep_cf_df <- function(d) {
    d %>%
      filter(
        as.numeric(hosp_end_hr) > 72.0,
        is.na(in_hosp_death_hr_from_icu) | as.numeric(in_hosp_death_hr_from_icu) > 72.0,
        is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 72.0
      ) %>%
      filter(atorva_48h_flag == 1 | any_statin_48h_flag == 0) %>%
      filter(!is.na(make28_in_hosp) & !is.na(traj_class))
  }
  m_sub <- prep_cf_df(mimic_df)
  e_sub <- prep_cf_df(eicu_df)

  prob_cols_common <- intersect(
    grep("^traj_prob_c[0-9]+$", names(m_sub), value = TRUE),
    grep("^traj_prob_c[0-9]+$", names(e_sub), value = TRUE)
  )
  feat_cols <- c(
    "age_per_10yr", "gender_male", "ckd_flag", "shock_flag",
    "nr_sofa_w0", "lac_imp", "lac_miss", "pre_statin",
    "log_base_scr", "map_48h_last", "log_scr_48h_last", "asinh_vis_48h_max",
    "acs_flag", "charlson", "mv_48h", "enteral_48h",
    prob_cols_common
  )
  feat_cols <- intersect(feat_cols, intersect(names(m_sub), names(e_sub)))

  X_m <- as.matrix(m_sub[, feat_cols, drop = FALSE])
  W_m <- as.numeric(m_sub$atorva_48h_flag == 1)
  Y_m <- as.numeric(m_sub$make28_in_hosp)

  X_e <- as.matrix(e_sub[, feat_cols, drop = FALSE])
  W_e <- as.numeric(e_sub$atorva_48h_flag == 1)
  Y_e <- as.numeric(e_sub$make28_in_hosp)

  set.seed(cfg$seed)
  cf_mimic <- grf::causal_forest(
    X = X_m, Y = Y_m, W = W_m,
    num.trees = cfg$num_trees,
    num.threads = cfg$threads,
    honesty = TRUE,
    seed = cfg$seed
  )

  # Calibration & heterogeneity diagnostics on MIMIC-IV discovery forest
  cal_test <- tryCatch(grf::test_calibration(cf_mimic), error = function(e) NULL)
  ate_m <- safe_grf_ate(cf_mimic)

  # Out-of-bag CATE on MIMIC-IV; `tau = E[Y(1) - Y(0) | X]`, so `ARR_pct = -100 * tau` (positive = benefit!)
  tau_m_oob <- as.numeric(predict(cf_mimic)$predictions)
  arr_m_pct <- -100.0 * tau_m_oob

  # External Validation Mode 1: Frozen MIMIC-IV Causal Forest applied directly to eICU-CRD
  tau_e_frozen <- as.numeric(predict(cf_mimic, newdata = X_e)$predictions)
  arr_e_frozen_pct <- -100.0 * tau_e_frozen

  # External Validation Mode 2: Independent Replication Causal Forest fit on eICU-CRD
  set.seed(cfg$seed + 17L)
  cf_eicu <- grf::causal_forest(
    X = X_e, Y = Y_e, W = W_e,
    num.trees = cfg$num_trees,
    num.threads = cfg$threads,
    honesty = TRUE,
    seed = cfg$seed + 17L
  )
  ate_e <- safe_grf_ate(cf_eicu)
  tau_e_oob <- as.numeric(predict(cf_eicu)$predictions)
  arr_e_indep_pct <- -100.0 * tau_e_oob

  # Aggregate strictly by trajectory class (`N >= 10` enforced; ZERO individual values or min/max!)
  summarise_cate_by_traj <- function(d_meta, arr_vec, cohort_lbl, eval_mode) {
    tmp <- data.frame(
      traj_class = as.integer(d_meta$traj_class),
      traj_label = as.character(d_meta$traj_label),
      arr_pct = arr_vec,
      stringsAsFactors = FALSE
    )
    kw_p <- tryCatch(kruskal.test(arr_pct ~ factor(traj_class), data = tmp)$p.value, error = function(e) NA_real_)
    tmp %>%
      group_by(traj_class, traj_label) %>%
      summarise(
        n_raw = n(),
        mean_arr_pct = if (n() >= 10L) round(mean(arr_pct), 3) else NA_real_,
        se_arr_pct = if (n() >= 10L) round(sd(arr_pct) / sqrt(n()), 3) else NA_real_,
        p10_arr_pct = if (n() >= 10L) round(quantile(arr_pct, 0.10, names = FALSE), 3) else NA_real_,
        q25_arr_pct = if (n() >= 10L) round(quantile(arr_pct, 0.25, names = FALSE), 3) else NA_real_,
        median_arr_pct = if (n() >= 10L) round(quantile(arr_pct, 0.50, names = FALSE), 3) else NA_real_,
        q75_arr_pct = if (n() >= 10L) round(quantile(arr_pct, 0.75, names = FALSE), 3) else NA_real_,
        p90_arr_pct = if (n() >= 10L) round(quantile(arr_pct, 0.90, names = FALSE), 3) else NA_real_,
        .groups = "drop"
      ) %>%
      mutate(
        cohort = cohort_lbl,
        evaluation_mode = eval_mode,
        n_stays_masked = mask_small_cell(n_raw),
        iqr_arr_pct = round(q75_arr_pct - q25_arr_pct, 3),
        kruskal_p_across_classes = round(kw_p, 6)
      ) %>%
      select(
        cohort, evaluation_mode, traj_class, traj_label, n_stays_masked,
        median_arr_pct, q25_arr_pct, q75_arr_pct, iqr_arr_pct,
        p10_arr_pct, p90_arr_pct, mean_arr_pct, se_arr_pct, kruskal_p_across_classes
      )
  }

  cate_df <- bind_rows(
    summarise_cate_by_traj(m_sub, arr_m_pct, "MIMIC-IV (Discovery)", "Out_of_Bag_Discovery"),
    summarise_cate_by_traj(e_sub, arr_e_frozen_pct, "eICU-CRD (190 Hospitals)", "Frozen_MIMIC_Forest_External"),
    summarise_cate_by_traj(e_sub, arr_e_indep_pct, "eICU-CRD (190 Hospitals)", "Independent_eICU_Forest_OOB")
  )

  # Variable importance (aggregated feature weights only)
  vi <- as.numeric(grf::variable_importance(cf_mimic))
  vi_df <- data.frame(feature = feat_cols, importance = round(vi, 4), stringsAsFactors = FALSE) %>%
    arrange(desc(importance))

  diag_cf <- list(
    outcome_modeled = "post72h_make28_in_hosp (ARR_pct = -100 * [Y(1) - Y(0)], zero 0-72h trajectory leakage)",
    analysis_population = "Landmark72h_Alive_CRRT_Free_In_Hospital",
    mimic_ate_target_sample = attr(ate_m, "target"),
    eicu_ate_target_sample = attr(ate_e, "target"),
    mimic_ate_tau_risk_difference = round(ate_m[1], 5),
    eicu_ate_tau_risk_difference = round(ate_e[1], 5),
    num_trees = cfg$num_trees,
    features_used = feat_cols,
    mimic_ate_arr_pct = round(-100.0 * ate_m[1], 3),
    mimic_ate_se_pct = round(100.0 * ate_m[2], 3),
    eicu_ate_arr_pct = round(-100.0 * ate_e[1], 3),
    eicu_ate_se_pct = round(100.0 * ate_e[2], 3),
    calibration_mean_forest_p = if (!is.null(cal_test)) round(as.numeric(cal_test[1, "Pr(>t)"]), 6) else NA_real_,
    calibration_differential_hte_p = if (!is.null(cal_test)) round(as.numeric(cal_test[2, "Pr(>t)"]), 6) else NA_real_,
    top_features_mimic = head(vi_df, 8L)
  )

  list(cate_df = cate_df, diagnostics = diag_cf)
}

# ------------------------------------------------------------------------------
# 7. Reviewer-Grade Sensitivity & Falsification Suites (Phase 8: 6 Suites)
# ------------------------------------------------------------------------------
run_sensitivity_falsification_suite <- function(pop_list) {
  rows <- list()
  ac_balance <- list()

  add_pair_outcomes <- function(ccw_obj, cohort_lbl, suite_name, contrast_label, pop = "Full_TTE_Cohort") {
    df <- ccw_obj$df
    ih_ev <- ifelse(df$death_in_hosp == 1 & df$hosp_end_hr <= 672.0, 1L, 0L)
    r1 <- fit_ccw_cox_endpoint(
      ccw_obj, cohort_lbl, "death_in_hosp_28d", "28-Day In-Hospital Mortality",
      df$hosp_end_hr, ih_ev, 672.0
    )
    # MAKE-28 in the identical counting-process CCW framework (time_to_make28_hr), never the
    # uncensored-clone proportion that over-weighted early deaths in Arm 1.
    r2 <- fit_ccw_cox_endpoint(
      ccw_obj, cohort_lbl, "make28_in_hosp", "MAKE-28 Time-to-Event",
      df$t_make28, df$ev_make28, 672.0
    )
    rows[[length(rows) + 1L]] <<- bind_rows(r1, r2) %>%
      mutate(sensitivity_suite = suite_name, contrast = contrast_label, analysis_population = pop)
  }

  # --- Suite 1: NCOs in the 48h landmark population (Full & Enteral-Capable co-primary cohorts) ---
  for (pk in c("mimic_full", "mimic_enteral", "eicu_full", "eicu_enteral")) {
    pp <- pop_list[[pk]]
    r <- run_landmark48_nco(pp$df, pp$db)
    if (!is.null(r)) {
      rows[[length(rows) + 1L]] <- r %>%
        mutate(sensitivity_suite = "1_Negative_Control_Outcomes", contrast = "Atorvastatin_48h_vs_No_Statin", analysis_population = pp$pop)
    }
  }

  full_pairs <- list(pop_list$mimic_full, pop_list$eicu_full)

  # --- Suite 2: New-Initiators Only (`pre_icu_any_statin_flag == 0`) ---
  for (pp in full_pairs) {
    sub_ni <- pp$df %>% filter(pre_icu_any_statin_flag == 0)
    if (nrow(sub_ni) >= 30L && sum(sub_ni$atorva_48h_flag == 1) >= 8L) {
      ccw_ni <- build_ccw_clones_and_ipcw(sub_ni, "atorva_48h_flag", "first_atorva_hr_48h")
      lbl <- sub(" \\(.*\\)$", " (Statin-Naive New-Initiators)", pp$db)
      add_pair_outcomes(ccw_ni, lbl, "2_New_Initiator_Stratification", "New_Initiator_Atorvastatin_vs_No_Statin")
    }
  }

  # --- Suite 3: Class Effect & Dose-Response vs No Statin ---
  for (pp in full_pairs) {
    d <- pp$df
    if (sum(d$any_statin_48h_flag == 1) >= 10L) {
      add_pair_outcomes(build_ccw_clones_and_ipcw(d, "any_statin_48h_flag", "first_any_statin_hr_48h"),
                        pp$db, "3_Class_Effect_and_Dose_Response", "Any_Statin_Class_48h_vs_No_Statin")
    }
    if (sum(d$simva_48h_flag == 1) >= 10L) {
      add_pair_outcomes(build_ccw_clones_and_ipcw(d, "simva_48h_flag", "first_simva_hr_48h"),
                        pp$db, "3_Class_Effect_and_Dose_Response", "Simvastatin_48h_vs_No_Statin")
    }
    if (sum(d$atorva_high_intensity_48h_flag == 1) >= 10L) {
      add_pair_outcomes(build_ccw_clones_and_ipcw(d, "atorva_high_intensity_48h_flag", "first_atorva_hi_hr_48h"),
                        pp$db, "3_Class_Effect_and_Dose_Response", "High_Intensity_Atorvastatin_ge40mg_vs_No_Statin")
    }
    if (sum(d$atorva_mod_48h_flag == 1) >= 10L) {
      add_pair_outcomes(build_ccw_clones_and_ipcw(d, "atorva_mod_48h_flag", "first_atorva_mod_hr_48h"),
                        pp$db, "3_Class_Effect_and_Dose_Response", "Moderate_Intensity_Atorvastatin_lt40mg_vs_No_Statin")
    }
  }

  # --- Suite 4: eICU 142 High-Completeness Hospitals ---
  sub_142 <- pop_list$eicu_full$df %>% filter(eicu_high_completeness_hosp == 1)
  if (nrow(sub_142) >= 30L && sum(sub_142$atorva_48h_flag == 1) >= 8L) {
    add_pair_outcomes(build_ccw_clones_and_ipcw(sub_142, "atorva_48h_flag", "first_atorva_hr_48h"),
                      "eICU-CRD (142 High-Completeness Hospitals)", "4_eICU_Center_Completeness_Sensitivity",
                      "Atorvastatin_48h_vs_No_Statin")
  }

  # --- Suite 5: Active Comparator (both arms initiate a statin -> controls healthy-user & oral bias) ---
  for (pp in full_pairs) {
    for (ao in c(FALSE, TRUE)) {
      ac <- run_active_comparator(pp$df, pp$db, atorva_only = ao)
      if (!is.null(ac)) {
        rows[[length(rows) + 1L]] <- ac$rows %>% mutate(analysis_population = "Statin_Initiators")
        ac_balance[[length(ac_balance) + 1L]] <- ac$balance
      }
    }
  }

  # --- Suite 6: Enteral-capability window restricted to 0-24h (post-baseline conditioning check) ---
  for (pp in full_pairs) {
    sub24 <- pp$df %>% filter(enteral_24h == 1)
    if (nrow(sub24) >= 30L && sum(sub24$atorva_48h_flag == 1) >= 8L && sum(sub24$any_statin_48h_flag == 0) >= 8L) {
      add_pair_outcomes(build_ccw_clones_and_ipcw(sub24, "atorva_48h_flag", "first_atorva_hr_48h"),
                        pp$db, "6_Enteral_Window_24h_Sensitivity", "Atorvastatin_48h_vs_No_Statin", "Enteral_Capable_24h")
      r <- run_landmark48_nco(sub24, pp$db)
      if (!is.null(r)) {
        rows[[length(rows) + 1L]] <- r %>%
          mutate(sensitivity_suite = "6_Enteral_Window_24h_Sensitivity", contrast = "Atorvastatin_48h_vs_No_Statin",
                 analysis_population = "Enteral_Capable_24h")
      }
    }
  }

  # --- Suite 7: Time Zero = 24h Sensitivity TTE (Anchored at Exact >=24h ICU Inclusion Threshold) ---
  for (pp in full_pairs) {
    d <- pp$df
    # (7a) Strict t0 = 24h CCW Trial: uninitiated & CRRT-free at 24h, [24h, 48h) grace initiation vs [24h, 48h) no statin
    sub_t24_ccw <- d %>%
      filter(
        hosp_end_hr > 24.0,
        is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 24.0,
        is.na(first_any_statin_hr_48h) | as.numeric(first_any_statin_hr_48h) >= 24.0
      ) %>%
      mutate(
        atorva_24_48_flag = ifelse(atorva_48h_flag == 1 & !is.na(first_atorva_hr_48h) & first_atorva_hr_48h >= 24.0, 1L, 0L),
        first_atorva_shift_hr = ifelse(atorva_24_48_flag == 1L, pmax(0.05, first_atorva_hr_48h - 24.0), NA_real_),
        first_any_statin_hr_48h = ifelse(!is.na(first_any_statin_hr_48h), pmax(0.05, first_any_statin_hr_48h - 24.0), NA_real_),
        hosp_end_hr = pmax(0.5, hosp_end_hr - 24.0),
        t_make28 = pmax(0.1, t_make28 - 24.0),
        map_w0 = map_w1, map_w1 = map_w2, map_w2 = map_w3,
        scr_w0 = scr_w1, scr_w1 = scr_w2, scr_w2 = scr_w3,
        vis_w0 = vis_w1, vis_w1 = vis_w2, vis_w2 = vis_w3,
        enteral_12h = enteral_24h,
        mv_onset = ifelse(is.finite(mv_onset), pmax(0.0, mv_onset - 24.0), Inf),
        enteral_onset = ifelse(is.finite(enteral_onset), pmax(0.0, enteral_onset - 24.0), Inf)
      )
    if (nrow(sub_t24_ccw) >= 30L && sum(sub_t24_ccw$atorva_24_48_flag == 1L) >= 5L && sum(sub_t24_ccw$any_statin_48h_flag == 0L) >= 8L) {
      ccw_24 <- build_ccw_clones_and_ipcw(sub_t24_ccw, "atorva_24_48_flag", "first_atorva_shift_hr", grace_hr = 24.0)
      ih_ev24 <- ifelse(sub_t24_ccw$death_in_hosp == 1 & (sub_t24_ccw$hosp_end_hr <= 648.0), 1L, 0L)
      r24_d <- fit_ccw_cox_endpoint(ccw_24, pp$db, "death_in_hosp_28d", "28-Day In-Hospital Mortality (from t0=24h)", sub_t24_ccw$hosp_end_hr, ih_ev24, 648.0)
      r24_m <- fit_ccw_cox_endpoint(ccw_24, pp$db, "make28_in_hosp", "MAKE-28 Time-to-Event (from t0=24h)", sub_t24_ccw$t_make28, sub_t24_ccw$ev_make28, 648.0)
      rows[[length(rows) + 1L]] <- bind_rows(r24_d, r24_m) %>%
        mutate(sensitivity_suite = "7_Time_Zero_24h_Sensitivity", contrast = "Atorvastatin_24_to_48h_CCW_t0_24h", analysis_population = "TimeZero_24h_Statin_Uninitiated")
    }

    # (7b) t0 = 24h Landmark IPTW Trial: alive & CRRT-free at 24h, early [0, 24h) Atorvastatin vs [0, 24h) No Statin
    sub_lm24 <- d %>%
      filter(
        hosp_end_hr > 24.0,
        is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 24.0,
        (!is.na(first_atorva_hr_48h) & first_atorva_hr_48h < 24.0) | (is.na(first_any_statin_hr_48h) | first_any_statin_hr_48h >= 24.0)
      ) %>%
      mutate(
        treat = as.integer(!is.na(first_atorva_hr_48h) & first_atorva_hr_48h < 24.0),
        map_24h = map_w1,
        log_scr_24h = log(pmax(scr_w1, 0.2)),
        asinh_vis_24h = asinh(pmax(vis_w0, vis_w1) / 10.0),
        mv_24h = as.numeric(mv_onset < 24.0)
      )
    if (nrow(sub_lm24) >= 30L && sum(sub_lm24$treat == 1L) >= 8L && sum(sub_lm24$treat == 0L) >= 8L) {
      ipw24 <- iptw_stabilized(sub_lm24, "treat", c(BASE_COVS, "map_24h", "log_scr_24h", "asinh_vis_24h", "mv_24h", "enteral_24h"))
      t_d24 <- pmin(672.0, sub_lm24$hosp_end_hr) - 24.0
      e_d24 <- ifelse(sub_lm24$death_in_hosp == 1 & sub_lm24$hosp_end_hr <= 672.0, 1L, 0L)
      t_m24 <- pmax(0.05, sub_lm24$t_make28 - 24.0)
      e_m24 <- ifelse(sub_lm24$ev_make28 == 1L & sub_lm24$t_make28 > 24.0, 1L, 0L)
      rows[[length(rows) + 1L]] <- bind_rows(
        fit_weighted_cox_row(t_d24, e_d24, sub_lm24$treat, ipw24$w, pp$db, "death_in_hosp_28d",
                             "28-Day In-Hospital Mortality (t0=24h Landmark)", "Landmark24h_IPTW_Cox", ipw24$max_smd_weighted),
        fit_weighted_cox_row(t_m24, e_m24, sub_lm24$treat, ipw24$w, pp$db, "make28_in_hosp",
                             "Post-24h MAKE-28 Time-to-Event (t0=24h Landmark)", "Landmark24h_IPTW_Cox", ipw24$max_smd_weighted)
      ) %>%
        mutate(sensitivity_suite = "7_Time_Zero_24h_Sensitivity", contrast = "Atorvastatin_0_to_24h_vs_NoStatin_Landmark24h", analysis_population = "TimeZero_24h_Landmark")
    }
  }

  sens_df <- bind_rows(rows) %>%
    mutate(
      ci_covers_null = converged & is.finite(ci_lower95) & is.finite(ci_upper95) & ci_lower95 <= 1.0 & ci_upper95 >= 1.0
    ) %>%
    select(any_of(c(
      "sensitivity_suite", "contrast", "cohort", "analysis_population", "endpoint_code", "endpoint_label",
      "model_method", "effect_measure", "converged", "n_eligible_masked",
      "events_arm1_masked", "events_arm0_masked", "risk_arm1_pct", "risk_arm0_pct", "arr_pct",
      "estimate", "ci_lower95", "ci_upper95", "p_value", "ci_covers_null", "max_abs_smd_weighted"
    )))
  list(sens_df = sens_df, active_comparator_balance = ac_balance)
}

# ------------------------------------------------------------------------------
# 8. Publication-Grade Plotting Helpers (100% Aggregated Data Only)
# ------------------------------------------------------------------------------
wrap_label <- function(x, width = 44L) {
  vapply(gsub("_", " ", x), function(z) paste(strwrap(z, width = width), collapse = "\n"), character(1), USE.NAMES = FALSE)
}

render_tte_plots <- function(love_df, hte_df, cate_df, sens_df, out_dir) {
  db_palette <- c("MIMIC-IV (Discovery)" = "#2166AC", "eICU-CRD (190 Hospitals)" = "#B2182B")

  # Figure 1: Love Plot (`|SMD| < 0.10`), Full vs Enteral-Capable co-primary cohorts (Discovery Left, Validation Right)
  love_long <- love_df %>%
    pivot_longer(cols = c(smd_unweighted, smd_ipcw_weighted), names_to = "sample_state", values_to = "abs_smd") %>%
    mutate(
      cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Hospitals)")),
      sample_label = ifelse(sample_state == "smd_unweighted", "Unweighted Clones", "Stabilized IPCW (1%-99% Truncated)"),
      variable_label = factor(variable_label, levels = rev(unique(love_df$variable_label))),
      pop_label = factor(gsub("_", " ", analysis_population), levels = c("Full TTE Cohort", "Enteral Capable Cohort"))
    )
  p_love <- ggplot(love_long, aes(x = abs_smd, y = variable_label, color = sample_label, shape = sample_label)) +
    geom_vline(xintercept = 0.10, linetype = "dashed", color = "#B2182B", linewidth = 0.6) +
    geom_vline(xintercept = 0.0, color = "#666666", linewidth = 0.3) +
    geom_point(size = 2.5) +
    scale_color_manual(values = c("Unweighted Clones" = "#D95F02", "Stabilized IPCW (1%-99% Truncated)" = "#1B7837"), name = "Sample Weighting") +
    scale_shape_manual(values = c("Unweighted Clones" = 17, "Stabilized IPCW (1%-99% Truncated)" = 16), name = "Sample Weighting") +
    facet_grid(pop_label ~ cohort) +
    labs(
      title = "Covariate Balance Before and After Stabilized IPCW Weighting (48h Grace Period)",
      subtitle = "Baseline confounders (incl. ACS/AMI, Charlson) and 48h time-varying MAP, SCr, VIS, invasive MV",
      x = "Absolute Standardized Mean Difference (|SMD|)", y = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank())
  ggsave(file.path(out_dir, "fig_tte_love_plot.pdf"), plot = p_love, width = 11.0, height = 9.0)
  ggsave(file.path(out_dir, "fig_tte_love_plot.png"), plot = p_love, width = 11.0, height = 9.0, dpi = 300)

  # Figure 2: Trajectory HTE Forest Plot -> 2 rows (endpoints) x 2 columns (Discovery Left, Validation Right)
  hte_plot_df <- hte_df %>%
    filter(converged & is.finite(estimate) & is.finite(ci_lower95) & is.finite(ci_upper95)) %>%
    filter(estimate >= 0.05 & estimate <= 20.0) %>%  # sparse-stratum estimates (not estimable) are tabulated only
    mutate(
      plot_endpoint = case_when(
        endpoint_code %in% c("death_in_hosp_28d", "landmark72h_death_in_hosp_28d") ~ "28-Day In-Hospital Mortality",
        endpoint_code %in% c("make28_in_hosp", "landmark72h_make28_in_hosp") ~ "MAKE-28 Composite",
        TRUE ~ NA_character_
      ),
      frame_label = case_when(
        analysis_frame == "Full_CCW_Cohort" ~ "Full CCW Cohort",
        analysis_frame == "Landmark_72h_CRRT_Free" ~ "72h Landmark CRRT-Free",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(plot_endpoint) & !is.na(frame_label)) %>%
    mutate(
      cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Hospitals)")),
      plot_endpoint = factor(plot_endpoint, levels = c("28-Day In-Hospital Mortality", "MAKE-28 Composite")),
      frame_label = factor(frame_label, levels = c("Full CCW Cohort", "72h Landmark CRRT-Free")),
      pop_label = factor(
        ifelse(analysis_population == "Enteral_Capable_Cohort", "Enteral-Capable", "Full TTE Cohort"),
        levels = c("Full TTE Cohort", "Enteral-Capable")
      ),
      series = factor(
        paste(frame_label, pop_label, sep = " | "),
        levels = rev(c(
          "Full CCW Cohort | Full TTE Cohort",
          "Full CCW Cohort | Enteral-Capable",
          "72h Landmark CRRT-Free | Full TTE Cohort",
          "72h Landmark CRRT-Free | Enteral-Capable"
        ))
      ),
      ci_lower_cap = pmax(ci_lower95, 0.10),
      ci_upper_cap = pmin(ci_upper95, 10.0),
      estimate = pmin(pmax(estimate, 0.10), 10.0)
    )
  if (nrow(hte_plot_df) > 0L) {
    dodge <- position_dodge(width = 0.72)
    frame_palette <- c("Full CCW Cohort" = "#1F618D", "72h Landmark CRRT-Free" = "#B03A2E")
    p_hte <- ggplot(
      hte_plot_df,
      aes(x = estimate, y = factor(traj_label, levels = rev(sort(unique(traj_label)))),
          color = frame_label, shape = pop_label, group = series)
    ) +
      geom_vline(xintercept = 1.0, linetype = "dashed", color = "#444444", linewidth = 0.5) +
      geom_errorbar(aes(xmin = ci_lower_cap, xmax = ci_upper_cap), orientation = "y", width = 0.28, position = dodge, linewidth = 0.7) +
      geom_point(size = 2.5, position = dodge) +
      scale_x_log10(breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "10")) +
      coord_cartesian(xlim = c(0.1, 10.0)) +
      scale_color_manual(values = frame_palette, name = "Analytic Frame") +
      scale_shape_manual(values = c("Full TTE Cohort" = 16, "Enteral-Capable" = 17), name = "Population") +
      facet_grid(plot_endpoint ~ cohort) +
      guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
      labs(
        title = "Heterogeneous Effect of 48h Atorvastatin Across CRS-1 Trajectory Phenotypes",
        subtitle = "MIMIC-IV Discovery (Left) vs eICU-CRD External Validation (Right); log scale, 95% CI",
        x = "Effect ratio (< 1.0 favors atorvastatin)",
        y = "72-Hour Trajectory Phenotype"
      ) +
      theme_bw(base_size = 10) +
      theme(
        legend.position = "bottom", legend.box = "vertical",
        strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank(),
        plot.margin = margin(8, 22, 8, 8)
      )
    ggsave(file.path(out_dir, "fig_tte_hte_forest.pdf"), plot = p_hte, width = 11.0, height = 7.2)
    ggsave(file.path(out_dir, "fig_tte_hte_forest.png"), plot = p_hte, width = 11.0, height = 7.2, dpi = 300)
  }

  # Figure 3: `grf::causal_forest` CATE Quantile Summary Boxplot (`stat = "identity"` - ZERO Scatter Points!)
  cate_panel_order <- c(
    "MIMIC-IV (Discovery)\n[Out_of_Bag_Discovery]",
    "eICU-CRD (190 Hospitals)\n[Frozen_MIMIC_Forest_External]",
    "eICU-CRD (190 Hospitals)\n[Independent_eICU_Forest_OOB]"
  )
  cate_clean <- cate_df %>%
    filter(!is.na(median_arr_pct)) %>%
    mutate(
      raw_panel = paste0(cohort, "\n[", evaluation_mode, "]"),
      panel_title = factor(raw_panel, levels = unique(c(cate_panel_order, raw_panel)))
    )
  if (nrow(cate_clean) > 0L) {
    palette_cls <- c("Class 1" = "#1B7837", "Class 2" = "#D95F02", "Class 3" = "#B2182B", "Class 4" = "#762A83", "Class 5" = "#666666")
    p_cate <- ggplot(cate_clean, aes(x = traj_label, fill = traj_label, color = traj_label)) +
      geom_hline(yintercept = 0.0, linetype = "dashed", color = "#555555", linewidth = 0.5) +
      geom_boxplot(
        aes(ymin = p10_arr_pct, lower = q25_arr_pct, middle = median_arr_pct, upper = q75_arr_pct, ymax = p90_arr_pct),
        stat = "identity", width = 0.52, alpha = 0.28, linewidth = 0.8
      ) +
      scale_fill_manual(values = palette_cls, name = "Trajectory Phenotype") +
      scale_color_manual(values = palette_cls, name = "Trajectory Phenotype") +
      facet_wrap(~ panel_title) +
      labs(
        title = "Individualized Treatment Effect (CATE) of Atorvastatin on Post-72h MAKE-28 by Trajectory Class",
        subtitle = "72h landmark CRRT-free population; causal forest (`grf`) median, IQR and P10-P90 whiskers (zero patient scatter)",
        x = "72-Hour Cardiorenal Trajectory Phenotype",
        y = "Predicted Absolute Risk Reduction in MAKE-28 (%)"
      ) +
      theme_bw(base_size = 10.5) +
      theme(legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank())
    ggsave(file.path(out_dir, "fig_tte_cate_by_trajectory.pdf"), plot = p_cate, width = 10.8, height = 5.5)
    ggsave(file.path(out_dir, "fig_tte_cate_by_trajectory.png"), plot = p_cate, width = 10.8, height = 5.5, dpi = 300)
  }

  # Figure 4: Falsification (NCO) & Sensitivity Forest Plot (Discovery Left, Validation Right)
  sens_cohort_order <- c(
    "MIMIC-IV (Discovery)",
    "MIMIC-IV (Statin-Naive New-Initiators)",
    "eICU-CRD (190 Hospitals)",
    "eICU-CRD (Statin-Naive New-Initiators)",
    "eICU-CRD (142 High-Completeness Hospitals)"
  )
  sens_clean <- sens_df %>%
    filter(converged & is.finite(estimate) & is.finite(ci_lower95) & is.finite(ci_upper95)) %>%
    filter(estimate >= 0.05 & estimate <= 20.0) %>%
    mutate(
      db_panel = factor(
        ifelse(grepl("^MIMIC-IV", cohort), "MIMIC-IV (Discovery)", "eICU-CRD (External Validation)"),
        levels = c("MIMIC-IV (Discovery)", "eICU-CRD (External Validation)")
      ),
      cohort = factor(cohort, levels = unique(c(sens_cohort_order, cohort))),
      cohort_dodge = factor(cohort, levels = rev(levels(factor(cohort, levels = unique(c(sens_cohort_order, cohort)))))),
      pop_tag = ifelse(analysis_population %in% c("Full_TTE_Cohort", "Statin_Initiators"), "", paste0(" [", gsub("_", " ", analysis_population), "]")),
      row_lbl = wrap_label(paste0(contrast, " | ", endpoint_code, pop_tag), 46L),
      suite_lbl = wrap_label(sensitivity_suite, 18L),
      ci_lo = pmax(0.15, ci_lower95),
      ci_hi = pmin(5.0, ci_upper95)
    )
  if (nrow(sens_clean) > 0L) {
    n_rows <- dplyr::n_distinct(paste(sens_clean$suite_lbl, sens_clean$row_lbl))
    fig_h <- min(40.0, max(9.0, 0.42 * n_rows + 3.0))
    dodge_s <- position_dodge(width = 0.6)
    sens_pal <- c(
      "MIMIC-IV (Discovery)" = "#2166AC",
      "MIMIC-IV (Statin-Naive New-Initiators)" = "#4393C3",
      "eICU-CRD (190 Hospitals)" = "#B2182B",
      "eICU-CRD (Statin-Naive New-Initiators)" = "#D6604D",
      "eICU-CRD (142 High-Completeness Hospitals)" = "#762A83"
    )
    p_sens <- ggplot(sens_clean, aes(x = estimate, y = row_lbl, color = cohort, group = cohort_dodge)) +
      geom_vline(xintercept = 1.0, linetype = "dashed", color = "#333333", linewidth = 0.5) +
      geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), orientation = "y", width = 0.3, position = dodge_s, linewidth = 0.7) +
      geom_point(size = 2.2, position = dodge_s) +
      scale_x_log10() +
      scale_color_manual(values = sens_pal, name = "Cohort / Subgroup") +
      facet_grid(suite_lbl ~ db_panel, scales = "free_y", space = "free_y") +
      guides(color = guide_legend(nrow = 2)) +
      labs(
        title = "Sensitivity & Negative Control Outcome (NCO) Falsification Suite",
        subtitle = "MIMIC-IV Discovery (Left) vs eICU-CRD External Validation (Right); log scale, 95% robust CI",
        x = "Effect Ratio", y = NULL
      ) +
      theme_bw(base_size = 9.5) +
      theme(
        legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"),
        strip.text.y = element_text(angle = 0), panel.grid.minor = element_blank(),
        plot.margin = margin(8, 16, 8, 8)
      )
    ggsave(file.path(out_dir, "fig_tte_sensitivity_nco.pdf"), plot = p_sens, width = 12.8, height = fig_h, limitsize = FALSE)
    ggsave(file.path(out_dir, "fig_tte_sensitivity_nco.png"), plot = p_sens, width = 12.8, height = fig_h, dpi = 300, limitsize = FALSE)
  }
}

# ------------------------------------------------------------------------------
# 9. Main Execution Driver
# ------------------------------------------------------------------------------
main <- function() {
  cfg <- parse_cli_args()
  set.seed(cfg$seed)
  dir.create(cfg$aggregates_dir, recursive = TRUE, showWarnings = FALSE)

  if (isTRUE(cfg$plots_only)) {
    love_df <- utils::read.csv(file.path(cfg$aggregates_dir, "tte_love_plot_smd.csv"), stringsAsFactors = FALSE)
    hte_df  <- utils::read.csv(file.path(cfg$aggregates_dir, "tte_hte_by_trajectory.csv"), stringsAsFactors = FALSE)
    cate_df <- utils::read.csv(file.path(cfg$aggregates_dir, "tte_cate_summary_by_trajectory.csv"), stringsAsFactors = FALSE)
    sens_df <- utils::read.csv(file.path(cfg$aggregates_dir, "tte_sensitivity_falsification.csv"), stringsAsFactors = FALSE)
    render_tte_plots(love_df, hte_df, cate_df, sens_df, cfg$aggregates_dir)
    cat(sprintf("[CRS1-TTE-Atorvastatin] Re-rendered all 4 TTE plots from saved CSVs in %s\n", cfg$aggregates_dir))
    return(invisible(NULL))
  }

  proc_mode_dir <- file.path(cfg$processed_root, cfg$mode)
  mimic_loaded <- load_and_prepare_tte_data(file.path(proc_mode_dir, "mimic"), "MIMIC-IV (Discovery)")
  eicu_loaded <- load_and_prepare_tte_data(file.path(proc_mode_dir, "eicu"), "eICU-CRD (190 Hospitals)")

  pop_list <- list(
    mimic_full = list(db = "MIMIC-IV (Discovery)", pop = "Full_TTE_Cohort", df = mimic_loaded$data, is_mimic = TRUE),
    mimic_enteral = list(db = "MIMIC-IV (Discovery)", pop = "Enteral_Capable_Cohort",
                         df = mimic_loaded$data %>% filter(enteral_12h == 1), is_mimic = TRUE),
    eicu_full = list(db = "eICU-CRD (190 Hospitals)", pop = "Full_TTE_Cohort", df = eicu_loaded$data, is_mimic = FALSE),
    eicu_enteral = list(db = "eICU-CRD (190 Hospitals)", pop = "Enteral_Capable_Cohort",
                        df = eicu_loaded$data %>% filter(enteral_12h == 1), is_mimic = FALSE)
  )

  love_list <- list(); prim_list <- list(); hte_list <- list(); diag_list <- list(); legacy_list <- list()
  seed_off <- 0L
  for (pk in names(pop_list)) {
    pp <- pop_list[[pk]]
    seed_off <- seed_off + 101L
    # 1. CCW clone-censor-weighting (Phase 8 confounders) & Love Plot balance
    ccw <- build_ccw_clones_and_ipcw(pp$df, "atorva_48h_flag", "first_atorva_hr_48h")
    # 2. Saturated IPCW pooled-logistic MSM with patient-level cluster bootstrap
    msm <- run_msm_bootstrap_suite(pp$df, ccw, pp$db, cfg$bootstrap, cfg$seed + seed_off)
    pop_list[[pk]]$msm_logrr <- msm$logrr

    love_list[[pk]] <- ccw$smd_df %>% mutate(cohort = pp$db, analysis_population = pp$pop)
    prim_list[[pk]] <- run_primary_outcomes_suite(ccw, pp$db, pp$is_mimic, msm) %>% mutate(analysis_population = pp$pop)
    hte_list[[pk]] <- run_trajectory_hte_suite(ccw, pp$db, msm) %>% mutate(analysis_population = pp$pop)
    diag_list[[pk]] <- ccw$weight_diag

    if (pp$pop == "Full_TTE_Cohort") {
      # Legacy estimator kept ONLY as a diagnostic of the corrected Arm-1 early-death over-weighting bias
      legacy_list[[pk]] <- bind_rows(
        fit_ccw_modified_poisson(ccw, pp$db, "make28_in_hosp", "MAKE-28 (legacy uncensored-clone proportion)", "make28_in_hosp"),
        fit_ccw_modified_poisson(ccw, pp$db, "aki_stage23_scr_only_7d", "Pure-SCr AKI 2-3 (legacy uncensored-clone proportion)", "aki_stage23_scr_only_7d")
      ) %>% mutate(model_method = "LEGACY_UncensoredClone_ModifiedPoisson_NOT_FOR_INFERENCE")
    }
    cat(sprintf("[CRS1-TTE-Atorvastatin] Finished %s | %s | max_SMD=%.4f | bootstrap=%d\n",
                pp$db, pp$pop, ccw$weight_diag$max_abs_smd_weighted, cfg$bootstrap))
  }

  love_df <- bind_rows(love_list) %>%
    select(cohort, analysis_population, variable_code, variable_label, smd_unweighted, smd_ipcw_weighted)
  write.csv(love_df, file = file.path(cfg$aggregates_dir, "tte_love_plot_smd.csv"), row.names = FALSE)

  prim_df <- bind_rows(prim_list) %>% relocate(analysis_population, .after = cohort)
  write.csv(prim_df, file = file.path(cfg$aggregates_dir, "tte_primary_outcomes.csv"), row.names = FALSE)

  hte_df <- bind_rows(hte_list) %>% relocate(analysis_population, .after = cohort)
  write.csv(hte_df, file = file.path(cfg$aggregates_dir, "tte_hte_by_trajectory.csv"), row.names = FALSE)

  # 3. `grf::causal_forest` CATE (48h landmark population)
  cf_res <- run_causal_forest_cate(mimic_loaded$data, eicu_loaded$data, cfg)
  write.csv(cf_res$cate_df, file = file.path(cfg$aggregates_dir, "tte_cate_summary_by_trajectory.csv"), row.names = FALSE)

  # 4. Six sensitivity & falsification suites
  sens_res <- run_sensitivity_falsification_suite(pop_list)
  sens_df <- sens_res$sens_df
  write.csv(sens_df, file = file.path(cfg$aggregates_dir, "tte_sensitivity_falsification.csv"), row.names = FALSE)

  # 5. Endpoint-direction consistency (MSM death / MAKE-28 / AKI RR vs `grf` ATE sign)
  dir_label <- function(x) ifelse(is.na(x), "not_estimable", ifelse(x < 0, "benefit", ifelse(x > 0, "harm", "null")))
  consistency <- lapply(c("mimic", "eicu"), function(dbk) {
    pp <- pop_list[[paste0(dbk, "_full")]]
    lr <- pp$msm_logrr
    tau <- if (dbk == "mimic") cf_res$diagnostics$mimic_ate_tau_risk_difference else cf_res$diagnostics$eicu_ate_tau_risk_difference
    sg <- c(
      death_in_hosp_28d = sign(lr[["death_in_hosp_28d"]]),
      make28_in_hosp = sign(lr[["make28_in_hosp"]]),
      aki_stage23_scr_only_7d = sign(lr[["aki_stage23_scr_only_7d"]]),
      grf_make28_ate = sign(tau)
    )
    sg_nz <- sg[is.finite(sg) & sg != 0]
    sg_cif <- c(
      death_in_hosp_28d_cif = sign(lr[["death_in_hosp_28d_cif"]]),
      make28_in_hosp_cif = sign(lr[["make28_in_hosp_cif"]])
    )
    sg_cif_nz <- sg_cif[is.finite(sg_cif) & sg_cif != 0]
    list(
      cohort = pp$db,
      msm_log_rr = as.list(round(lr[c("death_in_hosp_28d", "make28_in_hosp", "aki_stage23_scr_only_7d")], 4)),
      competing_discharge_cif_log_rr = as.list(round(lr[c("death_in_hosp_28d_cif", "make28_in_hosp_cif")], 4)),
      grf_make28_ate_risk_difference = tau,
      direction = as.list(dir_label(sg)),
      direction_competing_discharge_cif = as.list(dir_label(sg_cif)),
      consistent = length(unique(sg_nz)) <= 1L,
      consistent_competing_discharge_cif = length(unique(sg_cif_nz)) <= 1L
    )
  })
  names(consistency) <- c("mimic_iv", "eicu_crd")

  nco_rows <- sens_df %>% filter(sensitivity_suite == "1_Negative_Control_Outcomes")
  nco_summary <- lapply(split(nco_rows, paste(nco_rows$cohort, nco_rows$analysis_population, sep = " | ")), function(d) {
    list(
      cohort = d$cohort[1], analysis_population = d$analysis_population[1],
      uti_arr = d$estimate[d$endpoint_code == "nco_uti_flag"],
      pressure_ulcer_arr = d$estimate[d$endpoint_code == "nco_pressure_ulcer_flag"],
      nco_null_recovered = all(d$ci_covers_null %in% TRUE)
    )
  })
  names(nco_summary) <- NULL

  # 6. Render sanitized figures
  render_tte_plots(love_df, hte_df, cf_res$cate_df, sens_df, cfg$aggregates_dir)

  # 7. Master sanitized summary JSON
  summary_payload <- list(
    report_version = "2.0.0",
    generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    execution_mode = cfg$mode,
    privacy_guard = list(
      individual_rows_exported = FALSE,
      individual_cate_scatter_exported = FALSE,
      extrema_min_max_excluded = TRUE,
      small_cell_threshold = 10L
    ),
    msm_settings = list(
      estimator = "Saturated IPCW pooled-logistic discrete-time MSM (arm x slice); discrete Aalen-Johansen CIF for death-competing endpoints",
      slices = "12h over 0-48h grace period; 24h over 48-672h",
      discharge_handling = "co-reported: primary censored (`CCW_IPCW_PooledLogistic_MSM`) + sensitivity alive-discharge competing event (`CCW_IPCW_CompetingDischarge_CIF`)",
      bootstrap_replicates = cfg$bootstrap,
      bootstrap_unit = "patient (full CCW re-weighting per replicate)"
    ),
    eligibility_funnel = list(mimic_iv = mimic_loaded$funnel, eicu_crd = eicu_loaded$funnel),
    ipcw_weight_and_balance_diagnostics = list(
      mimic_iv = diag_list$mimic_full,
      eicu_crd = diag_list$eicu_full,
      mimic_iv_enteral_capable = diag_list$mimic_enteral,
      eicu_crd_enteral_capable = diag_list$eicu_enteral
    ),
    primary_ccw_outcomes = prim_df,
    endpoint_direction_consistency = consistency,
    nco_falsification_summary = nco_summary,
    active_comparator_balance = sens_res$active_comparator_balance,
    legacy_estimator_diagnostics = bind_rows(legacy_list),
    trajectory_hte_and_landmark72h = hte_df,
    causal_forest_cate_diagnostics = cf_res$diagnostics,
    causal_forest_cate_by_trajectory = cf_res$cate_df,
    sensitivity_and_falsification_suites = sens_df
  )
  assert_no_forbidden_keys(summary_payload)
  writeLines(
    jsonlite::toJSON(summary_payload, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"),
    con = file.path(cfg$aggregates_dir, "tte_summary.json")
  )

  cat(sprintf(
    paste0(
      "[CRS1-TTE-Atorvastatin] Completed mode=%s | MIMIC max_SMD=%.4f | eICU max_SMD=%.4f | ",
      "Enteral MIMIC max_SMD=%.4f | Enteral eICU max_SMD=%.4f | Consistent MIMIC=%s eICU=%s | ",
      "Primary_Rows=%d | HTE_Rows=%d | Sensitivity_Rows=%d\n"
    ),
    cfg$mode,
    diag_list$mimic_full$max_abs_smd_weighted, diag_list$eicu_full$max_abs_smd_weighted,
    diag_list$mimic_enteral$max_abs_smd_weighted, diag_list$eicu_enteral$max_abs_smd_weighted,
    as.character(consistency$mimic_iv$consistent), as.character(consistency$eicu_crd$consistent),
    nrow(prim_df), nrow(hte_df), nrow(sens_df)
  ))
}

main()
