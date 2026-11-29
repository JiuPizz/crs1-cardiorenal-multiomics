#!/usr/bin/env Rscript
# ==============================================================================
# CRS-1 Full-Period Characterization & 72-Hour Landmark Analysis
# Script: src/r/02_competing_risk.R
#
# Methodological Architecture:
#   1. Full-Period (`t = 0`) Phenotype Characterization:
#      - Stratified Table 1 (`table1_by_trajectory.csv`) including descriptive
#        CVP, RPP (`MAP - CVP`), BNP, early `0-72h` CRRT vs post-72h CRRT,
#        `aki_stage23_scr_only_7d`, and `make28_in_hosp` (+ 3 subcomponents).
#      - Full-period Fine-Gray (`competing_risk_shr.csv` & `fig2_competing_risk_cif.pdf`)
#        for combined KDIGO 2-3, pure-SCr KDIGO 2-3, and hospital CRRT.
#   2. Core 72-Hour Landmark Cohort (`t_0 = 72h`, Eliminating Early-CRRT Reverse Causation):
#      - Restricts strictly to patients alive in-hospital at 72h AND free of CRRT
#        during `0-72h` (`hosp_disch_hr > 72`, `in_hosp_death_hr > 72`, `crrt_onset_hr > 72`).
#      - Evaluates trajectory phenotypes (Class 2 / Class 3 vs Class 1) on:
#          (a) Post-72h new-onset in-hospital CRRT: Multivariable Fine-Gray (`sHR`)
#          (b) Post-72h 28-day in-hospital all-cause mortality: Multivariable Cox (`HR`)
#          (c) In-hospital `make28_in_hosp`: Modified Poisson with HC1 robust sandwich
#              variance (`aRR`, Zou 2004) + Multivariable Logistic (`aOR`).
#      - Exports `landmark_72h_outcomes.csv`, `landmark_72h_cif_grid.csv`,
#        `fig3_landmark72h_cif.pdf/.png`, and merges sanitized summary into
#        `outputs/aggregates/landmark_and_sensitivity_summary.json`.
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(jsonlite)
})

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
  n_int <- as.integer(n)
  ifelse(n_int > 0L & n_int < threshold, paste0("<", threshold), as.character(n_int))
}

fmt_count_pct <- function(n, denom, threshold = 10L) {
  if (denom <= 0L) return("0 (0.0%)")
  if (n > 0L && n < threshold) {
    return(sprintf("<%d (<%.1f%%)", threshold, 100.0 * threshold / max(threshold, denom)))
  }
  sprintf("%d (%.1f%%)", as.integer(n), 100.0 * n / denom)
}

fmt_med_iqr <- function(x, threshold = 10L) {
  x_clean <- x[!is.na(x)]
  if (length(x_clean) < threshold) return("Suppressed (<10)")
  qs <- quantile(x_clean, probs = c(0.25, 0.50, 0.75), names = FALSE)
  sprintf("%.2f [%.2f, %.2f]", qs[2], qs[1], qs[3])
}

parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    mode = "mock",
    processed_root = "data/processed",
    aggregates_dir = "outputs/aggregates"
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[i]
    val <- if (i < length(args)) args[i + 1L] else ""
    if (key == "--mode") {
      cfg$mode <- tolower(trimws(val))
      i <- i + 2L
    } else if (key == "--processed-root") {
      cfg$processed_root <- val
      i <- i + 2L
    } else if (key == "--aggregates-dir") {
      cfg$aggregates_dir <- val
      i <- i + 2L
    } else {
      stop(sprintf("Unknown CLI argument: %s", key))
    }
  }
  if (!(cfg$mode %in% c("mock", "real"))) stop("`--mode` must be 'mock' or 'real'.")
  cfg
}

# ------------------------------------------------------------------------------
# 1. Stratified Table 1 (Full-Cohort Phenotype Characterization)
# ------------------------------------------------------------------------------
build_table1_cohort <- function(df, cohort_label) {
  classes <- sort(unique(df$traj_class))
  rows <- list()

  n_row <- list(cohort = cohort_label, variable = "Sample size, N", overall = mask_small_cell(nrow(df)))
  for (c_id in classes) {
    n_row[[paste0("Class_", c_id)]] <- mask_small_cell(sum(df$traj_class == c_id))
  }
  n_row$p_value <- ""
  rows[[length(rows) + 1L]] <- as.data.frame(n_row, stringsAsFactors = FALSE)

  cont_specs <- list(
    c("age_years", "Age, years (median [IQR])"),
    c("weight_kg", "Admission weight, kg (median [IQR])"),
    c("baseline_scr_mg_dl", "Baseline SCr, mg/dL (median [IQR])"),
    c("non_renal_sofa_w0", "Admission Non-Renal SOFA (median [IQR])"),
    c("baseline_lactate_mmol_l", "Baseline Lactate, mmol/L (median [IQR])"),
    c("baseline_bnp_pg_ml", "Descriptive Baseline BNP/NT-proBNP, pg/mL (median [IQR])"),
    c("cvp_72h_mean_mmhg", "Descriptive 72h Mean CVP, mmHg (median [IQR])"),
    c("rpp_72h_mean_mmhg", "Descriptive 72h Mean RPP (MAP - CVP), mmHg (median [IQR])"),
    c("map_72h_mean_mmhg", "72h Mean MAP, mmHg (median [IQR])"),
    c("net_fluid_balance_72h_ml", "72h Cumulative net fluid balance, mL (median [IQR])")
  )
  for (sp in cont_specs) {
    col <- sp[1]
    lbl <- sp[2]
    r <- list(cohort = cohort_label, variable = lbl, overall = fmt_med_iqr(df[[col]]))
    for (c_id in classes) {
      r[[paste0("Class_", c_id)]] <- fmt_med_iqr(df[[col]][df$traj_class == c_id])
    }
    pval <- tryCatch(
      kruskal.test(df[[col]] ~ factor(df$traj_class))$p.value,
      error = function(e) NA_real_
    )
    r$p_value <- ifelse(is.na(pval), "NA", ifelse(pval < 0.0001, "<0.0001", sprintf("%.4f", pval)))
    rows[[length(rows) + 1L]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }

  early_crrt_vec <- !is.na(df$crrt_onset_hr) & as.numeric(df$crrt_onset_hr) <= 72.0
  post72_crrt_vec <- !is.na(df$crrt_onset_hr) & as.numeric(df$crrt_onset_hr) > 72.0

  bin_specs <- list(
    list(expr = df$gender == "M", label = "Male sex, n (%)"),
    list(expr = df$baseline_ckd_flag == 1, label = "Baseline CKD Stage 3-4, n (%)"),
    list(expr = df$has_cardiogenic_shock == 1, label = "Cardiogenic shock, n (%)"),
    list(expr = df$lactate_missing_flag == 1, label = "Baseline lactate missing flag, n (%)"),
    list(expr = df$iv_loop_diuretic_72h_flag == 1, label = "72h IV loop diuretic exposure, n (%)"),
    list(expr = df$baseline_scr_source == "pre_icu_7d", label = "Baseline SCr source: pre-ICU (-7d to 0h), n (%)"),
    list(expr = df$baseline_scr_source == "early_icu_6h", label = "Baseline SCr source: early ICU (0-6h), n (%)"),
    list(expr = df$baseline_scr_source == "first_icu_24h", label = "Baseline SCr source: first measured (0-24h), n (%)"),
    list(expr = df$baseline_scr_source == "missing_first_24h", label = "Baseline SCr missing / unclassified (0-24h), n (%)"),
    list(expr = df$kdigo_aki_stage == 0, label = "KDIGO AKI Stage 0 (no 7d AKI), n (%)"),
    list(expr = df$kdigo_aki_stage == 1, label = "KDIGO AKI Stage 1 (7d), n (%)"),
    list(expr = df$kdigo_aki_stage == 2, label = "KDIGO AKI Stage 2 (7d), n (%)"),
    list(expr = df$kdigo_aki_stage == 3, label = "KDIGO AKI Stage 3 (7d), n (%)"),
    list(expr = if ("aki_24h_established_flag" %in% names(df)) df$aki_24h_established_flag == 1 else (!is.na(df$aki_onset_hr) & as.numeric(df$aki_onset_hr) <= 24.0), label = "Established AKI within 0-24h of ICU admission, n (%)"),
    list(expr = df$aki_stage23_scr_only_7d == 1, label = "Pure-SCr KDIGO AKI Stage 2-3 (7d), n (%)"),
    list(expr = df$aki_stage23_flag == 1, label = "Combined KDIGO AKI Stage 2-3 (7d), n (%)"),
    list(expr = early_crrt_vec, label = "Early CRRT initiation (0-72h), n (%)"),
    list(expr = post72_crrt_vec, label = "Post-72h new-onset CRRT (>72h), n (%)"),
    list(expr = df$crrt_hosp_flag == 1, label = "Total hospital CRRT initiation, n (%)"),
    list(expr = df$last_scr_ge_2x_baseline_flag == 1, label = "Persistent SCr >= 2x baseline at discharge/28d, n (%)"),
    list(expr = df$death_in_hosp_28d == 1, label = "28-day in-hospital mortality, n (%)"),
    list(expr = df$make28_in_hosp == 1, label = "MAKE28 in-hospital composite, n (%)"),
    list(expr = df$death_in_hosp == 1, label = "Total in-hospital mortality, n (%)")
  )
  for (sp in bin_specs) {
    flag_vec <- as.integer(ifelse(is.na(sp$expr), FALSE, sp$expr))
    r <- list(
      cohort = cohort_label,
      variable = sp$label,
      overall = fmt_count_pct(sum(flag_vec == 1L), length(flag_vec))
    )
    for (c_id in classes) {
      sub_vec <- flag_vec[df$traj_class == c_id]
      r[[paste0("Class_", c_id)]] <- fmt_count_pct(sum(sub_vec == 1L), length(sub_vec))
    }
    pval <- tryCatch(
      suppressWarnings(chisq.test(table(factor(df$traj_class), factor(flag_vec, levels = c(0, 1))))$p.value),
      error = function(e) NA_real_
    )
    r$p_value <- ifelse(is.na(pval), "NA", ifelse(pval < 0.0001, "<0.0001", sprintf("%.4f", pval)))
    rows[[length(rows) + 1L]] <- as.data.frame(r, stringsAsFactors = FALSE)
  }

  bind_rows(rows)
}

# ------------------------------------------------------------------------------
# 2. Shared Covariate Preparation & Fine-Gray Competing-Risk Engine
# ------------------------------------------------------------------------------
prepare_covariate_columns <- function(df) {
  med_map <- median(as.numeric(df$map_72h_mean_mmhg), na.rm = TRUE)
  if (!is.finite(med_map)) med_map <- 75.0
  med_lac <- median(as.numeric(df$baseline_lactate_imputed), na.rm = TRUE)
  if (!is.finite(med_lac)) med_lac <- 1.8

  df %>%
    mutate(
      age_per_10yr = as.numeric(age_years) / 10.0,
      gender_male = ifelse(gender == "M", 1.0, 0.0),
      ckd_flag = as.numeric(baseline_ckd_flag),
      nr_sofa = ifelse(is.na(non_renal_sofa_w0), 0.0, as.numeric(non_renal_sofa_w0)),
      lac_imp = ifelse(is.na(baseline_lactate_imputed), med_lac, as.numeric(baseline_lactate_imputed)),
      lac_miss = ifelse(is.na(lactate_missing_flag), 0.0, as.numeric(lactate_missing_flag)),
      map_per_10mmhg = ifelse(is.na(map_72h_mean_mmhg), med_map, as.numeric(map_72h_mean_mmhg)) / 10.0
    )
}

build_cov_matrix <- function(sub_df, include_map_covariate = FALSE) {
  X_cov <- cbind(
    age_per_10yr = sub_df$age_per_10yr,
    gender_male = sub_df$gender_male,
    baseline_ckd_flag = sub_df$ckd_flag,
    non_renal_sofa_w0 = sub_df$nr_sofa,
    baseline_lactate_imputed = sub_df$lac_imp,
    lactate_missing_flag = sub_df$lac_miss
  )
  if (isTRUE(include_map_covariate)) {
    X_cov <- cbind(X_cov, map_72h_per_10mmhg = sub_df$map_per_10mmhg)
  }
  keep_cov <- apply(X_cov, 2L, function(col) {
    s <- sd(col, na.rm = TRUE)
    is.finite(s) && s > 1e-8
  })
  X_cov[, keep_cov, drop = FALSE]
}

fit_fine_gray_endpoint <- function(
  df, cohort_label, endpoint_code, endpoint_label, time_col, status_col,
  grid_hrs = NULL, model_prefix = "", include_map_covariate = FALSE
) {
  sub_df <- prepare_covariate_columns(df) %>%
    mutate(
      ftime_hr = pmax(0.05, as.numeric(.data[[time_col]])),
      fstatus = as.integer(.data[[status_col]])
    ) %>%
    filter(!is.na(ftime_hr) & !is.na(fstatus) & !is.na(traj_class) & !is.na(age_per_10yr))

  classes <- sort(unique(sub_df$traj_class))
  ref_class <- classes[1L]
  non_ref_classes <- classes[-1L]

  ci_obj <- tryCatch(
    cmprsk::cuminc(ftime = sub_df$ftime_hr, fstatus = sub_df$fstatus, group = sub_df$traj_label, cencode = 0),
    error = function(e) NULL
  )

  gray_p_primary <- NA_real_
  if (!is.null(ci_obj) && !is.null(ci_obj$Tests) && ("1" %in% rownames(ci_obj$Tests))) {
    gray_p_primary <- as.numeric(ci_obj$Tests["1", "pv"])
  }

  cif_grid_df <- data.frame()
  if (!is.null(grid_hrs) && !is.null(ci_obj)) {
    tp <- cmprsk::timepoints(ci_obj, times = grid_hrs)
    cif_rows <- list()
    for (c_id in classes) {
      grp_label <- paste0("Class ", c_id)
      row_key <- paste0(grp_label, " 1")
      n_grp <- sum(sub_df$traj_class == c_id)
      if ((row_key %in% rownames(tp$est)) && (n_grp >= 10L)) {
        ests <- as.numeric(tp$est[row_key, ])
        vars <- as.numeric(tp$var[row_key, ])
        max_grp_hr <- max(sub_df$ftime_hr[sub_df$traj_class == c_id], na.rm = TRUE)
        valid_idx <- which(grid_hrs <= max_grp_hr & !is.na(ests))
        if (length(valid_idx) > 0L) {
          ses <- sqrt(pmax(0.0, vars[valid_idx]))
          cif_rows[[length(cif_rows) + 1L]] <- data.frame(
            cohort = cohort_label,
            endpoint_code = endpoint_code,
            endpoint_label = endpoint_label,
            traj_class = c_id,
            traj_label = grp_label,
            time_hr = grid_hrs[valid_idx],
            cif_est = round(ests[valid_idx], 4),
            cif_se = round(ses, 4),
            cif_lower95 = round(pmax(0.0, ests[valid_idx] - 1.96 * ses), 4),
            cif_upper95 = round(pmin(1.0, ests[valid_idx] + 1.96 * ses), 4),
            gray_test_p = round(gray_p_primary, 6),
            stringsAsFactors = FALSE
          )
        }
      }
    }
    cif_grid_df <- bind_rows(cif_rows)
  }

  extract_crr_rows <- function(crr_fit, model_type_label, col_names) {
    full_model_label <- ifelse(nchar(model_prefix) > 0L, paste0(model_prefix, "_", model_type_label), model_type_label)
    if (is.null(crr_fit) || !isTRUE(crr_fit$converged)) {
      return(data.frame(
        cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
        model_type = full_model_label, term = col_names, converged = FALSE,
        beta = NA_real_, se = NA_real_, sHR = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_,
        p_value = NA_real_, n_total_masked = mask_small_cell(nrow(sub_df)),
        n_primary_event_masked = mask_small_cell(sum(sub_df$fstatus == 1L)),
        n_competing_death_masked = mask_small_cell(sum(sub_df$fstatus == 2L)),
        gray_test_p = round(gray_p_primary, 6), stringsAsFactors = FALSE
      ))
    }
    betas <- as.numeric(crr_fit$coef)
    ses <- sqrt(pmax(1e-12, diag(as.matrix(crr_fit$var))))
    zs <- betas / ses
    pvals <- 2.0 * pnorm(-abs(zs))

    data.frame(
      cohort = cohort_label, endpoint_code = endpoint_code, endpoint_label = endpoint_label,
      model_type = full_model_label, term = col_names, converged = TRUE,
      beta = round(betas, 4), se = round(ses, 4), sHR = round(exp(betas), 4),
      ci_lower95 = round(exp(betas - 1.96 * ses), 4), ci_upper95 = round(exp(betas + 1.96 * ses), 4),
      p_value = round(pvals, 6), n_total_masked = mask_small_cell(nrow(sub_df)),
      n_primary_event_masked = mask_small_cell(sum(sub_df$fstatus == 1L)),
      n_competing_death_masked = mask_small_cell(sum(sub_df$fstatus == 2L)),
      gray_test_p = round(gray_p_primary, 6), stringsAsFactors = FALSE
    )
  }

  X_traj <- sapply(non_ref_classes, function(c_id) as.numeric(sub_df$traj_class == c_id))
  if (!is.matrix(X_traj)) X_traj <- matrix(X_traj, ncol = length(non_ref_classes))
  traj_terms <- paste0("Class_", non_ref_classes, "_vs_Class_", ref_class)
  colnames(X_traj) <- traj_terms

  unadj_df <- data.frame()
  if (nchar(model_prefix) == 0L) {
    unadj_fit <- tryCatch(
      cmprsk::crr(
        ftime = sub_df$ftime_hr, fstatus = sub_df$fstatus, cov1 = X_traj,
        failcode = 1, cencode = 0, maxiter = 100
      ),
      error = function(e) NULL
    )
    unadj_df <- extract_crr_rows(unadj_fit, "Unadjusted_FineGray", traj_terms)
  }

  X_cov_clean <- build_cov_matrix(sub_df, include_map_covariate = include_map_covariate)
  X_adj <- cbind(X_traj, X_cov_clean)
  adj_terms <- colnames(X_adj)

  adj_fit <- tryCatch(
    cmprsk::crr(
      ftime = sub_df$ftime_hr, fstatus = sub_df$fstatus, cov1 = X_adj,
      failcode = 1, cencode = 0, maxiter = 100
    ),
    error = function(e) NULL
  )
  adj_df <- extract_crr_rows(adj_fit, "Adjusted_FineGray", adj_terms)

  list(shr_df = bind_rows(unadj_df, adj_df), cif_df = cif_grid_df)
}

# ------------------------------------------------------------------------------
# 3. Core 72-Hour Landmark Cohort Module (`t_0 = 72h`)
#    (a) Post-72h New-Onset CRRT: Fine-Gray `sHR`
#    (b) Post-72h 28d In-Hospital Death: Multivariable Cox `HR`
#    (c) In-Hospital `make28_in_hosp`: Modified Poisson `aRR` (Zou 2004 HC1) & Logistic `aOR`
# ------------------------------------------------------------------------------
prepare_landmark_72h_cohort <- function(df) {
  n_total <- nrow(df)
  disch_hr <- as.numeric(df$hosp_disch_hr_from_icu)
  ih_death_hr <- as.numeric(df$in_hosp_death_hr_from_icu)
  crrt_hr <- as.numeric(df$crrt_onset_hr)

  alive_in_hosp_at_72h <- (!is.na(disch_hr) & disch_hr > 72.0) & (is.na(ih_death_hr) | ih_death_hr > 72.0)
  early_crrt_le_72h <- (!is.na(crrt_hr) & crrt_hr <= 72.0)

  n_excl_dead_disch <- sum(!alive_in_hosp_at_72h)
  n_excl_early_crrt <- sum(alive_in_hosp_at_72h & early_crrt_le_72h)

  lm_df <- df[alive_in_hosp_at_72h & !early_crrt_le_72h, , drop = FALSE] %>%
    prepare_covariate_columns() %>%
    mutate(
      post72_crrt_flag = ifelse(!is.na(crrt_onset_hr) & as.numeric(crrt_onset_hr) > 72.0, 1L, 0L),
      hosp_end_hr = ifelse(death_in_hosp == 1 & !is.na(in_hosp_death_hr_from_icu), as.numeric(in_hosp_death_hr_from_icu), as.numeric(hosp_disch_hr_from_icu)),
      # (a) Post-72h CRRT Fine-Gray (`t_0 = 72h`)
      lm_crrt_status = case_when(
        post72_crrt_flag == 1L ~ 1L,
        death_in_hosp == 1 ~ 2L,
        TRUE ~ 0L
      ),
      lm_crrt_time_hr = pmax(0.05, ifelse(post72_crrt_flag == 1L, as.numeric(crrt_onset_hr), hosp_end_hr) - 72.0),
      # (b) Post-72h 28d In-Hospital Mortality Cox (`t_0 = 72h`, censored at discharge or 672h = Day 28)
      lm_death28_event = ifelse(death_in_hosp == 1 & hosp_end_hr <= 672.0, 1L, 0L),
      lm_death28_time_hr = pmax(0.05, pmin(672.0, hosp_end_hr) - 72.0),
      # (c) In-Hospital MAKE28 binary outcome (in Landmark cohort: post-72h 28d death, post-72h CRRT, or persistent SCr >= 2x baseline)
      lm_make28 = as.integer(make28_in_hosp)
    )

  flow <- list(
    n_total_cohort_masked = mask_small_cell(n_total),
    n_excluded_died_or_discharged_le_72h_masked = mask_small_cell(n_excl_dead_disch),
    n_excluded_early_crrt_le_72h_masked = mask_small_cell(n_excl_early_crrt),
    n_landmark_72h_eligible_masked = mask_small_cell(nrow(lm_df)),
    post72_crrt_events_masked = mask_small_cell(sum(lm_df$post72_crrt_flag == 1L)),
    post72_death28d_events_masked = mask_small_cell(sum(lm_df$lm_death28_event == 1L)),
    make28_events_masked = mask_small_cell(sum(lm_df$lm_make28 == 1L, na.rm = TRUE))
  )

  list(data = lm_df, flow = flow)
}

fit_cox_landmark <- function(lm_df, cohort_label, include_map_covariate = FALSE, model_prefix = "") {
  classes <- sort(unique(lm_df$traj_class))
  ref_class <- classes[1L]
  non_ref_classes <- classes[-1L]
  X_traj <- sapply(non_ref_classes, function(c_id) as.numeric(lm_df$traj_class == c_id))
  if (!is.matrix(X_traj)) X_traj <- matrix(X_traj, ncol = length(non_ref_classes))
  traj_terms <- paste0("Class_", non_ref_classes, "_vs_Class_", ref_class)
  colnames(X_traj) <- traj_terms

  X_cov_clean <- build_cov_matrix(lm_df, include_map_covariate = include_map_covariate)

  run_one_cox <- function(X_mat, model_label) {
    full_label <- ifelse(nchar(model_prefix) > 0L, paste0(model_prefix, "_", model_label), model_label)
    cnames <- colnames(X_mat)
    dat_c <- as.data.frame(X_mat)
    dat_c$t_hr <- lm_df$lm_death28_time_hr
    dat_c$ev <- lm_df$lm_death28_event
    fml <- as.formula(paste("survival::Surv(t_hr, ev) ~", paste(cnames, collapse = " + ")))

    fit <- tryCatch(
      suppressWarnings(survival::coxph(fml, data = dat_c, ties = "efron", control = survival::coxph.control(iter.max = 80))),
      error = function(e) NULL
    )
    if (is.null(fit) || any(!is.finite(coef(fit)))) {
      return(data.frame(
        cohort = cohort_label, endpoint_code = "landmark_death28d_in_hosp",
        endpoint_label = "Post-72h 28-Day In-Hospital Mortality",
        model_type = full_label, effect_measure = "HR", term = cnames, converged = FALSE,
        beta = NA_real_, se = NA_real_, estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_,
        p_value = NA_real_, n_landmark_masked = mask_small_cell(nrow(lm_df)),
        n_events_masked = mask_small_cell(sum(lm_df$lm_death28_event == 1L)),
        n_competing_masked = "0", stringsAsFactors = FALSE
      ))
    }
    betas <- as.numeric(coef(fit))
    ses <- sqrt(pmax(1e-12, diag(as.matrix(vcov(fit)))))
    zs <- betas / ses
    pvals <- 2.0 * pnorm(-abs(zs))
    data.frame(
      cohort = cohort_label, endpoint_code = "landmark_death28d_in_hosp",
      endpoint_label = "Post-72h 28-Day In-Hospital Mortality",
      model_type = full_label, effect_measure = "HR", term = cnames, converged = TRUE,
      beta = round(betas, 4), se = round(ses, 4), estimate = round(exp(betas), 4),
      ci_lower95 = round(exp(betas - 1.96 * ses), 4), ci_upper95 = round(exp(betas + 1.96 * ses), 4),
      p_value = round(pvals, 6), n_landmark_masked = mask_small_cell(nrow(lm_df)),
      n_events_masked = mask_small_cell(sum(lm_df$lm_death28_event == 1L)),
      n_competing_masked = "0", stringsAsFactors = FALSE
    )
  }

  out_unadj <- if (nchar(model_prefix) == 0L) run_one_cox(X_traj, "Landmark_Unadjusted_Cox") else data.frame()
  out_adj <- run_one_cox(cbind(X_traj, X_cov_clean), "Landmark_Adjusted_Cox")
  bind_rows(out_unadj, out_adj)
}

fit_make28_landmark <- function(lm_df, cohort_label, include_map_covariate = FALSE, model_prefix = "") {
  sub_df <- lm_df %>% filter(!is.na(lm_make28))
  classes <- sort(unique(sub_df$traj_class))
  ref_class <- classes[1L]
  non_ref_classes <- classes[-1L]
  X_traj <- sapply(non_ref_classes, function(c_id) as.numeric(sub_df$traj_class == c_id))
  if (!is.matrix(X_traj)) X_traj <- matrix(X_traj, ncol = length(non_ref_classes))
  traj_terms <- paste0("Class_", non_ref_classes, "_vs_Class_", ref_class)
  colnames(X_traj) <- traj_terms

  X_cov_clean <- build_cov_matrix(sub_df, include_map_covariate = include_map_covariate)
  X_adj <- cbind(X_traj, X_cov_clean)

  # (1) Modified Poisson Regression with HC1 Robust Sandwich Variance (Zou 2004, Am J Epidemiol) -> `aRR`
  fit_mod_poisson <- function(X_mat, model_label) {
    full_label <- ifelse(nchar(model_prefix) > 0L, paste0(model_prefix, "_", model_label), model_label)
    cnames <- colnames(X_mat)
    dat_p <- as.data.frame(X_mat)
    dat_p$y <- as.numeric(sub_df$lm_make28)
    fml <- as.formula(paste("y ~", paste(cnames, collapse = " + ")))

    fit <- tryCatch(
      suppressWarnings(glm(fml, family = poisson(link = "log"), data = dat_p, control = glm.control(maxit = 100))),
      error = function(e) NULL
    )
    if (is.null(fit) || !isTRUE(fit$converged)) {
      return(data.frame(
        cohort = cohort_label, endpoint_code = "landmark_make28_in_hosp",
        endpoint_label = "MAKE28 In-Hospital Composite",
        model_type = full_label, effect_measure = "RR", term = cnames, converged = FALSE,
        beta = NA_real_, se = NA_real_, estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_,
        p_value = NA_real_, n_landmark_masked = mask_small_cell(nrow(sub_df)),
        n_events_masked = mask_small_cell(sum(sub_df$lm_make28 == 1L)),
        n_competing_masked = "0", stringsAsFactors = FALSE
      ))
    }

    X_des <- model.matrix(fit)
    n_obs <- nrow(X_des)
    p_dim <- ncol(X_des)
    bread <- summary(fit)$cov.unscaled
    resid_raw <- dat_p$y - as.numeric(fitted(fit))
    meat <- crossprod(X_des * resid_raw) * (n_obs / max(1.0, n_obs - p_dim))
    vcov_rob <- bread %*% meat %*% bread

    # Drop `(Intercept)` row 1 to report covariate & trajectory relative risks cleanly
    keep_idx <- seq(2L, p_dim)
    betas <- as.numeric(coef(fit)[keep_idx])
    ses <- sqrt(pmax(1e-12, diag(vcov_rob)[keep_idx]))
    zs <- betas / ses
    pvals <- 2.0 * pnorm(-abs(zs))

    data.frame(
      cohort = cohort_label, endpoint_code = "landmark_make28_in_hosp",
      endpoint_label = "MAKE28 In-Hospital Composite",
      model_type = full_label, effect_measure = "RR", term = cnames, converged = TRUE,
      beta = round(betas, 4), se = round(ses, 4), estimate = round(exp(betas), 4),
      ci_lower95 = round(exp(betas - 1.96 * ses), 4), ci_upper95 = round(exp(betas + 1.96 * ses), 4),
      p_value = round(pvals, 6), n_landmark_masked = mask_small_cell(nrow(sub_df)),
      n_events_masked = mask_small_cell(sum(sub_df$lm_make28 == 1L)),
      n_competing_masked = "0", stringsAsFactors = FALSE
    )
  }

  # (2) Multivariable Logistic Regression -> `aOR`
  fit_logistic <- function(X_mat, model_label) {
    full_label <- ifelse(nchar(model_prefix) > 0L, paste0(model_prefix, "_", model_label), model_label)
    cnames <- colnames(X_mat)
    dat_b <- as.data.frame(X_mat)
    dat_b$y <- as.integer(sub_df$lm_make28)
    fml <- as.formula(paste("y ~", paste(cnames, collapse = " + ")))

    fit <- tryCatch(
      suppressWarnings(glm(fml, family = binomial(link = "logit"), data = dat_b, control = glm.control(maxit = 100))),
      error = function(e) NULL
    )
    if (is.null(fit) || !isTRUE(fit$converged)) {
      return(data.frame(
        cohort = cohort_label, endpoint_code = "landmark_make28_in_hosp",
        endpoint_label = "MAKE28 In-Hospital Composite",
        model_type = full_label, effect_measure = "OR", term = cnames, converged = FALSE,
        beta = NA_real_, se = NA_real_, estimate = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_,
        p_value = NA_real_, n_landmark_masked = mask_small_cell(nrow(sub_df)),
        n_events_masked = mask_small_cell(sum(sub_df$lm_make28 == 1L)),
        n_competing_masked = "0", stringsAsFactors = FALSE
      ))
    }

    keep_idx <- seq(2L, length(coef(fit)))
    betas <- as.numeric(coef(fit)[keep_idx])
    ses <- sqrt(pmax(1e-12, diag(vcov(fit))[keep_idx]))
    zs <- betas / ses
    pvals <- 2.0 * pnorm(-abs(zs))

    data.frame(
      cohort = cohort_label, endpoint_code = "landmark_make28_in_hosp",
      endpoint_label = "MAKE28 In-Hospital Composite",
      model_type = full_label, effect_measure = "OR", term = cnames, converged = TRUE,
      beta = round(betas, 4), se = round(ses, 4), estimate = round(exp(betas), 4),
      ci_lower95 = round(exp(betas - 1.96 * ses), 4), ci_upper95 = round(exp(betas + 1.96 * ses), 4),
      p_value = round(pvals, 6), n_landmark_masked = mask_small_cell(nrow(sub_df)),
      n_events_masked = mask_small_cell(sum(sub_df$lm_make28 == 1L)),
      n_competing_masked = "0", stringsAsFactors = FALSE
    )
  }

  rr_unadj <- if (nchar(model_prefix) == 0L) fit_mod_poisson(X_traj, "Landmark_Unadjusted_ModifiedPoisson") else data.frame()
  rr_adj <- fit_mod_poisson(X_adj, "Landmark_Adjusted_ModifiedPoisson")
  or_adj <- fit_logistic(X_adj, "Landmark_Adjusted_Logistic")
  bind_rows(rr_unadj, rr_adj, or_adj)
}

run_landmark_suite_for_cohort <- function(df, cohort_label, include_map_cov = FALSE, post72_grid = NULL, model_prefix = "") {
  prep <- prepare_landmark_72h_cohort(df)
  lm_df <- prep$data

  fg_res <- fit_fine_gray_endpoint(
    lm_df, cohort_label, "landmark_crrt_post72h",
    "Post-72h New-Onset In-Hospital CRRT", "lm_crrt_time_hr", "lm_crrt_status",
    grid_hrs = post72_grid,
    model_prefix = ifelse(nchar(model_prefix) > 0L, paste0(model_prefix, "_Landmark"), "Landmark"),
    include_map_covariate = include_map_cov
  )

  fg_std <- fg_res$shr_df %>%
    transmute(
      cohort = cohort,
      endpoint_code = endpoint_code,
      endpoint_label = endpoint_label,
      model_type = model_type,
      effect_measure = "sHR",
      term = term,
      converged = converged,
      beta = beta,
      se = se,
      estimate = sHR,
      ci_lower95 = ci_lower95,
      ci_upper95 = ci_upper95,
      p_value = p_value,
      n_landmark_masked = n_total_masked,
      n_events_masked = n_primary_event_masked,
      n_competing_masked = n_competing_death_masked
    )

  cox_std <- fit_cox_landmark(lm_df, cohort_label, include_map_covariate = include_map_cov, model_prefix = model_prefix)
  make_std <- fit_make28_landmark(lm_df, cohort_label, include_map_covariate = include_map_cov, model_prefix = model_prefix)

  class_rates <- lm_df %>%
    group_by(traj_class, traj_label) %>%
    summarise(
      n_raw = n(),
      post72_crrt_n = sum(post72_crrt_flag == 1L),
      post72_death28_n = sum(lm_death28_event == 1L),
      make28_n = sum(lm_make28 == 1L, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      n_masked = mask_small_cell(n_raw),
      post72_crrt_fmt = mapply(fmt_count_pct, post72_crrt_n, n_raw),
      post72_death28_fmt = mapply(fmt_count_pct, post72_death28_n, n_raw),
      make28_fmt = mapply(fmt_count_pct, make28_n, n_raw)
    ) %>%
    select(traj_class, traj_label, n_masked, post72_crrt_fmt, post72_death28_fmt, make28_fmt)

  list(
    flow = prep$flow,
    class_event_rates = class_rates,
    models_df = bind_rows(fg_std, cox_std, make_std),
    cif_df = fg_res$cif_df
  )
}

# ------------------------------------------------------------------------------
# 4. Main Execution
# ------------------------------------------------------------------------------
main <- function() {
  cfg <- parse_cli_args()
  proc_mode_dir <- file.path(cfg$processed_root, cfg$mode)

  mimic_df <- read_pq(file.path(proc_mode_dir, "mimic", "cohort_with_traj.parquet"))
  eicu_df <- read_pq(file.path(proc_mode_dir, "eicu", "cohort_with_traj.parquet"))
  dir.create(cfg$aggregates_dir, recursive = TRUE, showWarnings = FALSE)

  lcmm_sum_path <- file.path(cfg$aggregates_dir, "lcmm_summary.json")
  include_map_cov <- FALSE
  selected_tier_label <- "Tier_1_multlcmm_4marker"
  if (file.exists(lcmm_sum_path)) {
    lcmm_meta <- tryCatch(jsonlite::fromJSON(lcmm_sum_path), error = function(e) list())
    if (!is.null(lcmm_meta$selected_tier)) selected_tier_label <- as.character(lcmm_meta$selected_tier)
    if (identical(lcmm_meta$map_role, "covariate_in_competing_risk")) include_map_cov <- TRUE
  }

  # 1. Stratified Table 1 (Full-Period Phenotype Characterization)
  table1_df <- bind_rows(
    build_table1_cohort(mimic_df, "MIMIC-IV (Discovery)"),
    build_table1_cohort(eicu_df, "eICU-CRD (190 Qualified Hospitals)")
  )
  write.csv(table1_df, file = file.path(cfg$aggregates_dir, "table1_by_trajectory.csv"), row.names = FALSE)

  # 2. Full-Period (`t = 0`) Descriptive Competing-Risk Models & Fixed-Grid CIFs
  aki_grid <- seq(0, 168, by = 6)
  crrt_grid <- seq(0, 336, by = 12)

  m_aki <- fit_fine_gray_endpoint(
    mimic_df, "MIMIC-IV (Discovery)", "aki_stage23_7d",
    "Combined KDIGO AKI Stage 2-3 (7d)", "fg_aki23_time_hr", "fg_aki23_status", aki_grid, "", include_map_cov
  )
  m_aki_scr <- fit_fine_gray_endpoint(
    mimic_df, "MIMIC-IV (Discovery)", "aki_stage23_scr_only_7d",
    "Pure-SCr KDIGO AKI Stage 2-3 (7d)", "fg_aki23_scr_time_hr", "fg_aki23_scr_status", aki_grid, "", include_map_cov
  )
  m_crrt <- fit_fine_gray_endpoint(
    mimic_df, "MIMIC-IV (Discovery)", "crrt_hosp",
    "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", crrt_grid, "", include_map_cov
  )
  e_aki <- fit_fine_gray_endpoint(
    eicu_df, "eICU-CRD (190 Qualified Hospitals)", "aki_stage23_7d",
    "Combined KDIGO AKI Stage 2-3 (7d)", "fg_aki23_time_hr", "fg_aki23_status", aki_grid, "", include_map_cov
  )
  e_aki_scr <- fit_fine_gray_endpoint(
    eicu_df, "eICU-CRD (190 Qualified Hospitals)", "aki_stage23_scr_only_7d",
    "Pure-SCr KDIGO AKI Stage 2-3 (7d)", "fg_aki23_scr_time_hr", "fg_aki23_scr_status", aki_grid, "", include_map_cov
  )
  e_crrt <- fit_fine_gray_endpoint(
    eicu_df, "eICU-CRD (190 Qualified Hospitals)", "crrt_hosp",
    "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", crrt_grid, "", include_map_cov
  )

  # Prespecified Sensitivity Models on Full Period (`142 High-Completeness Hospitals` & `72h IV Loop Diuretic`)
  sens_rows <- list()
  eicu_hc <- eicu_df %>% filter(eicu_high_completeness_hosp == 1)
  if (nrow(eicu_hc) >= 30L) {
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      eicu_hc, "eICU-CRD (142 High-Completeness Hospitals)", "aki_stage23_7d",
      "Combined KDIGO AKI Stage 2-3 (7d)", "fg_aki23_time_hr", "fg_aki23_status", NULL, "Sens_142Hosp", include_map_cov
    )$shr_df
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      eicu_hc, "eICU-CRD (142 High-Completeness Hospitals)", "crrt_hosp",
      "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", NULL, "Sens_142Hosp", include_map_cov
    )$shr_df
  }
  mimic_ivd <- mimic_df %>% filter(iv_loop_diuretic_72h_flag == 1)
  if (nrow(mimic_ivd) >= 30L) {
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      mimic_ivd, "MIMIC-IV (72h IV Loop Diuretic Subgroup)", "crrt_hosp",
      "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", NULL, "Sens_IVDiur", include_map_cov
    )$shr_df
  }
  eicu_ivd <- eicu_df %>% filter(iv_loop_diuretic_72h_flag == 1)
  if (nrow(eicu_ivd) >= 30L) {
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      eicu_ivd, "eICU-CRD (72h IV Loop Diuretic Subgroup)", "crrt_hosp",
      "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", NULL, "Sens_IVDiur", include_map_cov
    )$shr_df
  }
  mimic_aki24 <- mimic_df %>% filter(if ("aki_24h_established_flag" %in% names(.)) aki_24h_established_flag == 1 else (!is.na(aki_onset_hr) & as.numeric(aki_onset_hr) <= 24.0))
  if (nrow(mimic_aki24) >= 30L) {
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      mimic_aki24, "MIMIC-IV (Established 0-24h AKI Subgroup)", "crrt_hosp",
      "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", NULL, "Sens_EstablishedAKI24h", include_map_cov
    )$shr_df
  }
  eicu_aki24 <- eicu_df %>% filter(if ("aki_24h_established_flag" %in% names(.)) aki_24h_established_flag == 1 else (!is.na(aki_onset_hr) & as.numeric(aki_onset_hr) <= 24.0))
  if (nrow(eicu_aki24) >= 30L) {
    sens_rows[[length(sens_rows) + 1L]] <- fit_fine_gray_endpoint(
      eicu_aki24, "eICU-CRD (Established 0-24h AKI Subgroup)", "crrt_hosp",
      "Hospital CRRT Initiation (Full Period)", "fg_crrt_time_hr", "fg_crrt_status", NULL, "Sens_EstablishedAKI24h", include_map_cov
    )$shr_df
  }

  all_shr_df <- bind_rows(
    m_aki$shr_df, m_aki_scr$shr_df, m_crrt$shr_df,
    e_aki$shr_df, e_aki_scr$shr_df, e_crrt$shr_df,
    bind_rows(sens_rows)
  )
  all_cif_df <- bind_rows(m_aki_scr$cif_df, m_crrt$cif_df, e_aki_scr$cif_df, e_crrt$cif_df)

  write.csv(all_shr_df, file = file.path(cfg$aggregates_dir, "competing_risk_shr.csv"), row.names = FALSE)
  write.csv(all_cif_df, file = file.path(cfg$aggregates_dir, "cif_fixed_grid.csv"), row.names = FALSE)

  cov_list <- c(
    "age_per_10yr", "gender_male", "baseline_ckd_flag",
    "non_renal_sofa_w0", "baseline_lactate_imputed", "lactate_missing_flag"
  )
  if (isTRUE(include_map_cov)) cov_list <- c(cov_list, "map_72h_per_10mmhg")

  cmprsk_json <- list(
    execution_mode = cfg$mode,
    trajectory_source_tier = selected_tier_label,
    map_adjusted_as_covariate = include_map_cov,
    covariates_adjusted = cov_list,
    privacy_guard = list(
      individual_event_times_exported = FALSE,
      fixed_grid_interpolation_only = TRUE,
      small_cell_threshold = 10L
    ),
    adjusted_trajectory_sHR = all_shr_df %>%
      filter(grepl("Adjusted_FineGray$", model_type) & grepl("^Class_", term))
  )
  writeLines(
    jsonlite::toJSON(cmprsk_json, pretty = TRUE, auto_unbox = TRUE),
    con = file.path(cfg$aggregates_dir, "competing_risk_summary.json")
  )

  palette_vals <- c(
    "Class 1" = "#1B7837", "Class 2" = "#D95F02", "Class 3" = "#B2182B",
    "Class 4" = "#762A83", "Class 5" = "#2166AC"
  )
  all_cif_plot <- all_cif_df %>%
    mutate(
      cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Qualified Hospitals)")),
      endpoint_label = factor(
        endpoint_label,
        levels = c("Pure-SCr KDIGO AKI Stage 2-3 (7d)", "Hospital CRRT Initiation (Full Period)")
      )
    )
  p_cif <- ggplot(
    all_cif_plot,
    aes(x = time_hr, y = cif_est * 100.0, color = traj_label, fill = traj_label, group = traj_label)
  ) +
    geom_ribbon(aes(ymin = cif_lower95 * 100.0, ymax = cif_upper95 * 100.0), alpha = 0.15, color = NA) +
    geom_step(linewidth = 1.0, direction = "hv") +
    scale_color_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
    scale_fill_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
    facet_grid(endpoint_label ~ cohort, scales = "free") +
    labs(
      title = "Full-Period Cumulative Incidence of Pure-SCr Severe AKI & Hospital CRRT",
      subtitle = "Fine-Gray Competing-Risk CIF Evaluated on Sanitized Fixed Time Grid (with 95% CI)",
      x = "Hours Since ICU Admission",
      y = "Cumulative Incidence (%)"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank())

  ggsave(file.path(cfg$aggregates_dir, "fig2_competing_risk_cif.pdf"), plot = p_cif, width = 10.5, height = 7.0)
  ggsave(file.path(cfg$aggregates_dir, "fig2_competing_risk_cif.png"), plot = p_cif, width = 10.5, height = 7.0, dpi = 300)

  # 3. Core 72-Hour Landmark Analysis (`t_0 = 72h`)
  post72_grid <- seq(0, 264, by = 12)
  lm_mimic <- run_landmark_suite_for_cohort(mimic_df, "MIMIC-IV (72h Landmark)", include_map_cov, post72_grid)
  lm_eicu <- run_landmark_suite_for_cohort(eicu_df, "eICU-CRD (72h Landmark, 190 Hospitals)", include_map_cov, post72_grid)

  lm_sens_142 <- NULL
  if (nrow(eicu_hc) >= 30L) {
    lm_sens_142 <- run_landmark_suite_for_cohort(
      eicu_hc, "eICU-CRD (72h Landmark, 142 High-Completeness Hospitals)",
      include_map_cov, NULL, "Sens_142Hosp"
    )
  }
  lm_sens_m_aki24 <- NULL
  if (nrow(mimic_aki24) >= 30L) {
    lm_sens_m_aki24 <- run_landmark_suite_for_cohort(
      mimic_aki24, "MIMIC-IV (72h Landmark, Established 0-24h AKI Subgroup)",
      include_map_cov, NULL, "Sens_EstablishedAKI24h"
    )
  }
  lm_sens_e_aki24 <- NULL
  if (nrow(eicu_aki24) >= 30L) {
    lm_sens_e_aki24 <- run_landmark_suite_for_cohort(
      eicu_aki24, "eICU-CRD (72h Landmark, Established 0-24h AKI Subgroup)",
      include_map_cov, NULL, "Sens_EstablishedAKI24h"
    )
  }

  lm_all_models_df <- bind_rows(
    lm_mimic$models_df,
    lm_eicu$models_df,
    if (!is.null(lm_sens_142)) lm_sens_142$models_df else data.frame(),
    if (!is.null(lm_sens_m_aki24)) lm_sens_m_aki24$models_df else data.frame(),
    if (!is.null(lm_sens_e_aki24)) lm_sens_e_aki24$models_df else data.frame()
  )
  lm_cif_df <- bind_rows(lm_mimic$cif_df, lm_eicu$cif_df)

  write.csv(lm_all_models_df, file = file.path(cfg$aggregates_dir, "landmark_72h_outcomes.csv"), row.names = FALSE)
  write.csv(lm_cif_df, file = file.path(cfg$aggregates_dir, "landmark_72h_cif_grid.csv"), row.names = FALSE)

  if (nrow(lm_cif_df) > 0L) {
    lm_cif_plot <- lm_cif_df %>%
      mutate(
        cohort = factor(cohort, levels = c("MIMIC-IV (72h Landmark)", "eICU-CRD (72h Landmark, 190 Hospitals)"))
      )
    p_lm <- ggplot(
      lm_cif_plot,
      aes(x = time_hr + 72.0, y = cif_est * 100.0, color = traj_label, fill = traj_label, group = traj_label)
    ) +
      geom_ribbon(aes(ymin = cif_lower95 * 100.0, ymax = cif_upper95 * 100.0), alpha = 0.16, color = NA) +
      geom_step(linewidth = 1.0, direction = "hv") +
      geom_vline(xintercept = 72.0, linetype = "dashed", color = "#444444", linewidth = 0.5) +
      scale_color_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
      scale_fill_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
      facet_wrap(~ cohort, scales = "free_y") +
      labs(
        title = "72-Hour Landmark Cumulative Incidence of New-Onset In-Hospital CRRT (>72h)",
        subtitle = "Restricted to Patients Alive & CRRT-Free at 72h (Eliminating Early-CRRT Reverse Causation)",
        x = "Hours Since ICU Admission (Landmark Zero at t = 72h)",
        y = "Post-72h Cumulative Incidence (%)"
      ) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank())

    ggsave(file.path(cfg$aggregates_dir, "fig3_landmark72h_cif.pdf"), plot = p_lm, width = 10.2, height = 5.2)
    ggsave(file.path(cfg$aggregates_dir, "fig3_landmark72h_cif.png"), plot = p_lm, width = 10.2, height = 5.2, dpi = 300)
  }

  # Merge Landmark summary into `outputs/aggregates/landmark_and_sensitivity_summary.json`
  lm_sens_path <- file.path(cfg$aggregates_dir, "landmark_and_sensitivity_summary.json")
  lm_sens_payload <- if (file.exists(lm_sens_path)) {
    tryCatch(jsonlite::fromJSON(lm_sens_path, simplifyVector = FALSE), error = function(e) list())
  } else {
    list()
  }
  lm_sens_payload$report_version <- "2.2.0"
  lm_sens_payload$execution_mode <- cfg$mode
  lm_sens_payload$updated_at_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  lm_sens_payload$privacy_guard <- list(
    individual_rows_exported = FALSE,
    extrema_min_max_excluded = TRUE,
    small_cell_threshold = 10L
  )
  lm_sens_payload$landmark_72h_analysis <- list(
    landmark_time_zero_hr = 72.0,
    eligibility_definition = "Alive in-hospital at t=72h AND zero CRRT initiation during (0, 72h]",
    covariates_adjusted = cov_list,
    mimic_iv_flow = lm_mimic$flow,
    mimic_iv_class_event_rates = lm_mimic$class_event_rates,
    eicu_crd_190hosp_flow = lm_eicu$flow,
    eicu_crd_190hosp_class_event_rates = lm_eicu$class_event_rates,
    adjusted_trajectory_effects = lm_all_models_df %>%
      filter(grepl("Adjusted", model_type) & grepl("^Class_", term))
  )
  writeLines(
    jsonlite::toJSON(lm_sens_payload, pretty = TRUE, auto_unbox = TRUE, null = "null"),
    con = lm_sens_path
  )

  prim_adj <- all_shr_df %>% filter(model_type == "Adjusted_FineGray")
  lm_adj <- lm_all_models_df %>% filter(grepl("^Landmark_Adjusted", model_type) & grepl("^Class_", term))
  cat(sprintf(
    "[CompetingRisk+Landmark72h] Completed mode=%s | FullPeriod_Converged=%d/%d | Landmark72h_Adjusted_Terms=%d (Converged=%d)\n",
    cfg$mode, sum(prim_adj$converged), nrow(prim_adj), nrow(lm_adj), sum(lm_adj$converged)
  ))
}

main()
