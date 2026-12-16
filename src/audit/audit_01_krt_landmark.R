#!/usr/bin/env Rscript
# ==============================================================================
# audit_01_krt_landmark.R
# Helper for Audit 1: Recalculates 72-hour landmark Fine-Gray competing-risk
# gradients (Class 3 vs Class 1, 6-covariate adjusted) under:
#   (1) Purified Strict CRRT (capped <= 672h / 28 days)
#   (2) Harmonized Definite Acute KRT (CRRT + IHD + PD, capped <= 672h)
# and compares two competing-risk specifications:
#   (a) Original: in-hospital death = competing (2), alive discharge = censored (0)
#   (b) Alive-discharge competing: death OR alive discharge before 672h = competing (2)
#
# Strict PhysioNet DUA compliance: masks 1-9 counts as "<10", zero IDs/extrema.
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
  library(dplyr)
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
  file.path(REPO_ROOT, "src", "r", "02_competing_risk.R"),
  keep = c("mask_small_cell", "prepare_covariate_columns", "build_cov_matrix")
)
install_r_print_guard()

parse_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  cfg <- list(in_dir = NULL, out_json = NULL)
  i <- 1L
  while (i <= length(a)) {
    k <- a[i]; v <- if (i < length(a)) a[i + 1L] else ""
    if (k == "--in-dir") cfg$in_dir <- v
    else if (k == "--out-json") cfg$out_json <- v
    else stop(sprintf("Unknown arg: %s", k))
    i <- i + 2L
  }
  stopifnot(!is.null(cfg$in_dir), !is.null(cfg$out_json))
  cfg
}

run_one_endpoint <- function(df, db_label, onset_col, ep_label) {
  disch_hr <- as.numeric(df$hosp_disch_hr_from_icu)
  death_hr <- as.numeric(df$in_hosp_death_hr_from_icu)
  krt_hr   <- as.numeric(df[[onset_col]])

  alive_at_72 <- (!is.na(disch_hr) & disch_hr > 72.0) & (is.na(death_hr) | death_hr > 72.0)
  early_krt   <- (!is.na(krt_hr) & krt_hr <= 72.0)

  lm <- df[alive_at_72 & !early_krt, , drop = FALSE] %>%
    prepare_covariate_columns() %>%
    mutate(
      krt_hr_v = as.numeric(.data[[onset_col]]),
      hosp_end = ifelse(death_in_hosp == 1 & !is.na(in_hosp_death_hr_from_icu),
                        as.numeric(in_hosp_death_hr_from_icu), as.numeric(hosp_disch_hr_from_icu)),
      # Event strictly within 28d (<= 672h) and post-72h
      ev_28d = as.integer(!is.na(krt_hr_v) & krt_hr_v > 72.0 & krt_hr_v <= 672.0),
      death_28d_comp = as.integer(ev_28d == 0L & death_in_hosp == 1 & !is.na(hosp_end) & hosp_end <= 672.0),
      alive_disch_28d = as.integer(ev_28d == 0L & death_in_hosp == 0 & !is.na(hosp_end) & hosp_end < 672.0),
      ftime_orig = pmax(0.05, pmin(672.0, ifelse(ev_28d == 1L, krt_hr_v, hosp_end)) - 72.0),
      fstat_orig = case_when(
        ev_28d == 1L ~ 1L,
        death_28d_comp == 1L ~ 2L,
        TRUE ~ 0L
      ),
      # Alive-discharge-as-competing: both death <=672h and alive discharge <672h prevent inpatient KRT
      fstat_disch_comp = case_when(
        ev_28d == 1L ~ 1L,
        death_28d_comp == 1L | alive_disch_28d == 1L ~ 2L,
        TRUE ~ 0L
      )
    ) %>%
    filter(!is.na(traj_class) & !is.na(age_per_10yr) & is.finite(ftime_orig))

  classes <- sort(unique(lm$traj_class))
  ref_c <- classes[1L]
  top_c <- if (3L %in% classes) 3L else max(classes)
  non_ref <- setdiff(classes, ref_c)

  crude_by_cls <- lapply(c(ref_c, top_c), function(g) {
    sub <- lm[lm$traj_class == g, , drop = FALSE]
    n_g <- nrow(sub)
    e_g <- sum(sub$ev_28d == 1L)
    list(
      traj_class = as.integer(g),
      n_masked = mask_small_cell(n_g),
      events_28d_masked = mask_small_cell(e_g),
      crude_incidence_pct = if (n_g >= 10L) round(100.0 * e_g / n_g, 2) else NA_real_
    )
  })

  fit_fg <- function(stat_col, spec_name) {
    n_ev <- sum(lm[[stat_col]] == 1L)
    n_comp <- sum(lm[[stat_col]] == 2L)
    out_base <- list(
      censoring_spec = spec_name,
      n_landmark_72h_masked = mask_small_cell(nrow(lm)),
      n_events_28d_masked = mask_small_cell(n_ev),
      n_competing_masked = mask_small_cell(n_comp),
      target_contrast = sprintf("Class_%d_vs_Class_%d", top_c, ref_c)
    )
    if (n_ev < 2L || length(non_ref) == 0L) {
      return(c(out_base, list(converged = FALSE, adjusted_sHR = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_)))
    }
    X_traj <- sapply(non_ref, function(c_id) as.numeric(lm$traj_class == c_id))
    if (!is.matrix(X_traj)) X_traj <- matrix(X_traj, ncol = length(non_ref))
    colnames(X_traj) <- paste0("Class_", non_ref, "_vs_Class_", ref_c)
    X_cov <- build_cov_matrix(lm, include_map_covariate = FALSE)
    X_adj <- cbind(X_traj, X_cov)
    tgt <- sprintf("Class_%d_vs_Class_%d", top_c, ref_c)
    j <- match(tgt, colnames(X_adj))
    f <- tryCatch(cmprsk::crr(lm$ftime_orig, lm[[stat_col]], X_adj, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    if (is.null(f) || !isTRUE(f$converged) || is.na(j)) {
      return(c(out_base, list(converged = FALSE, adjusted_sHR = NA_real_, ci_lower95 = NA_real_, ci_upper95 = NA_real_, p_value = NA_real_)))
    }
    b <- as.numeric(f$coef[j])
    s <- sqrt(max(1e-12, as.numeric(f$var[j, j])))
    c(out_base, list(
      converged = TRUE,
      adjusted_sHR = round(exp(b), 4),
      ci_lower95 = round(exp(b - 1.96 * s), 4),
      ci_upper95 = round(exp(b + 1.96 * s), 4),
      p_value = round(2.0 * pnorm(-abs(b / s)), 6)
    ))
  }

  list(
    database = db_label,
    endpoint = ep_label,
    n_excluded_died_or_disch_le_72h_masked = mask_small_cell(sum(!alive_at_72)),
    n_excluded_early_krt_le_72h_masked = mask_small_cell(sum(alive_at_72 & early_krt)),
    n_landmark_72h_masked = mask_small_cell(nrow(lm)),
    crude_incidence_by_class = crude_by_cls,
    fine_gray_death_competing_only = fit_fg("fstat_orig", "death_competing_alive_discharge_censored"),
    fine_gray_death_and_alive_discharge_competing = fit_fg("fstat_disch_comp", "death_and_alive_discharge_both_competing")
  )
}

main <- function() {
  cfg <- parse_args()
  res <- list()
  for (db in c("mimic", "eicu")) {
    pq_path <- file.path(cfg$in_dir, paste0(db, "_audit01.parquet"))
    if (!file.exists(pq_path)) next
    df <- read_pq_any(pq_path)
    res[[db]] <- list(
      original_crrt_28d = run_one_endpoint(df, db, "crrt_onset_hr", "original_crrt_definition_capped_28d"),
      strict_crrt_28d   = run_one_endpoint(df, db, "strict_crrt_onset_hr", "strict_crrt_capped_28d"),
      definite_acute_krt_28d = run_one_endpoint(df, db, "acute_krt_onset_hr", "definite_acute_krt_capped_28d")
    )
  }
  writeLines(toJSON(res, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"), cfg$out_json)
}

main()
