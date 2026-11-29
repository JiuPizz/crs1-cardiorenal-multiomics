#!/usr/bin/env Rscript
# ==============================================================================
# CRS-1 Dual-ICU 72-Hour Multi-Trajectory Modeling & 3-Tier Model Ladder
# Script: src/r/01_trajectory_lcmm.R
#
# Methodological & Privacy Guardrails (GEMINI.md):
#   1. Forced-Flush Sanitized Diagnostics (`outputs/aggregates/lcmm_diagnostics.json`):
#      - Guaranteed disk write via `on.exit()` regardless of success or error.
#      - Reports MIMIC-IV (& frozen eICU-CRD) 4-marker distributions before & after
#        transformation/Winsorization/Z-scoring: missing_pct, P01, P05, P50, P95,
#        P99, mean, sd, skewness (STRICTLY EXCLUDES min/max extrema & patient IDs).
#      - Logs every candidate K = 2..5 across attempted tiers: conv_code, n_iter,
#        loglik, AIC, BIC, Entropy, class_proportions_pct, min_class_pct, & notes.
#   2. Frozen MIMIC-IV Numerical Stabilization Preprocessing:
#      - Creatinine:       `log(pmax(scr_mg_dl, 0.05))`
#      - Urine output:     `log1p(pmax(urine_output_ml, 0))`
#      - Net fluid balance:`asinh(net_fluid_balance_ml / 500)`
#      - MAP:              linear `map_mmhg`
#      - Winsorized to MIMIC-IV `[P01, P99]` and Z-scored `(w - mu_mimic) / sd_mimic`;
#        exact frozen cutpoints & moments applied to eICU-CRD without refitting.
#      - Time scaled to `[0, 1]` via `time_12h = window_idx / 6.0` (+ `time_12h^2`).
#   3. Hardened 3-Tier Automatic Model Ladder (K = 2..5):
#      - Tier 1 (Primary): 4-marker `lcmm::multlcmm` (`link = "linear"`, `nwg = FALSE`,
#        `random = ~ 1`, quadratic fixed & mixture `1 + time_12h + time_12h_sq`,
#        `rep = 15, gs_maxiter = 30 -> maxiter = 250`, macOS-safe PSOCK `--threads`).
#      - Tier 2 (Decongestion Core): Triggered if no K in Tier 1 meets `conv == 1`
#        AND `min_class_pct >= 5%`. Fits 3-marker renal decongestion axis
#        (`log_scr + log1p_uo + asinh_fb`); transitions MAP to Fine-Gray covariate.
#      - Tier 3 (Fallback): FIML Group-Based Multi-Trajectory Modeling (`gbmt` /
#        Nagin 2018 *Stat Methods Med Res* formulation) across all 4 stabilized
#        markers with `rep = 15, maxiter = 250` & exact Bayes frozen eICU assignment.
# ==============================================================================

suppressPackageStartupMessages({
  library(lcmm)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(jsonlite)
  library(parallel)
})

# ------------------------------------------------------------------------------
# 1. Parquet I/O & Privacy Sanitization Helpers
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

write_pq <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    nanoparquet::write_parquet(as.data.frame(df), path)
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    arrow::write_parquet(as.data.frame(df), path)
  } else {
    stop("Either `nanoparquet` or `arrow` R package is required for Parquet I/O.")
  }
}

mask_small_cell <- function(n, threshold = 10L) {
  n_int <- as.integer(n)
  ifelse(n_int > 0L & n_int < threshold, paste0("<", threshold), as.character(n_int))
}

mask_int_or_str <- function(n, threshold = 10L) {
  n_int <- as.integer(round(n))
  if (n_int > 0L && n_int < threshold) paste0("<", threshold) else n_int
}

build_consort_trajectory_reconciliation <- function(mimic_wide_n, mimic_assign_n, eicu_wide_n, eicu_assign_n) {
  reason_txt <- paste0(
    "Zero non-missing observations across all 4 primary longitudinal trajectory markers ",
    "(SCr, urine output, net fluid balance, MAP) within 0-72h"
  )
  m_excl <- max(0L, as.integer(mimic_wide_n) - as.integer(mimic_assign_n))
  e_excl <- max(0L, as.integer(eicu_wide_n) - as.integer(eicu_assign_n))
  list(
    mimic_iv = list(
      eligible_cohort_wide_n = mask_int_or_str(mimic_wide_n),
      excluded_no_valid_72h_trajectory_window_n = mask_int_or_str(m_excl),
      trajectory_evaluable_n = mask_int_or_str(mimic_assign_n),
      exclusion_reason = reason_txt
    ),
    eicu_crd = list(
      eligible_cohort_wide_n = mask_int_or_str(eicu_wide_n),
      excluded_no_valid_72h_trajectory_window_n = mask_int_or_str(e_excl),
      trajectory_evaluable_n = mask_int_or_str(eicu_assign_n),
      exclusion_reason = reason_txt
    )
  )
}

backfill_qc_summary_reconciliation <- function(aggregates_dir, recon_obj) {
  qc_path <- file.path(aggregates_dir, "qc_summary.json")
  if (!file.exists(qc_path)) return(invisible(FALSE))
  tryCatch({
    qc_obj <- jsonlite::fromJSON(qc_path, simplifyVector = FALSE)
    qc_obj$consort_trajectory_reconciliation <- recon_obj
    writeLines(jsonlite::toJSON(qc_obj, pretty = TRUE, auto_unbox = TRUE, null = "null"), con = qc_path)
    invisible(TRUE)
  }, error = function(e) invisible(FALSE))
}

render_fig1_trajectories <- function(traj_curve_df, tier_id_label, optimal_k, aggregates_dir) {
  palette_vals <- c(
    "Class 1" = "#1B7837", "Class 2" = "#D95F02", "Class 3" = "#B2182B",
    "Class 4" = "#762A83", "Class 5" = "#2166AC"
  )
  plot_df <- traj_curve_df %>%
    mutate(
      cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (190 Qualified Hospitals)")),
      biomarker = factor(
        biomarker,
        levels = c(
          "Serum Creatinine (mg/dL)",
          "Urine Output (mL/12h)",
          "Net Fluid Balance (mL/12h)",
          "MAP (mmHg)"
        )
      )
    )
  p_traj <- ggplot(
    plot_df,
    aes(x = hour_mid, y = mean_val, color = traj_label, fill = traj_label, group = traj_label)
  ) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.18, color = NA) +
    geom_line(linewidth = 1.0) +
    scale_color_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
    scale_fill_manual(values = palette_vals, name = "72h Trajectory Phenotype") +
    scale_x_continuous(breaks = c(6, 18, 30, 42, 54, 66), labels = c("0-12h", "12-24h", "24-36h", "36-48h", "48-60h", "60-72h")) +
    facet_grid(biomarker ~ cohort, scales = "free_y") +
    labs(
      title = sprintf("CRS-1 72-Hour Cardiorenal Trajectories (%s | Optimal K = %d)", tier_id_label, as.integer(optimal_k)),
      subtitle = "Aggregated Group Mean & 95% CI (Serum Creatinine, Urine Output, Net Fluid Balance, MAP)",
      x = "Post-ICU Admission 12-Hour Time Window",
      y = "Biomarker Value (Original Clinical Scale)"
    ) +
    theme_bw(base_size = 10.5) +
    theme(legend.position = "bottom", strip.background = element_rect(fill = "#F3F5F7"), panel.grid.minor = element_blank())

  ggsave(file.path(aggregates_dir, "fig1_72h_trajectories.pdf"), plot = p_traj, width = 10.8, height = 9.2)
  ggsave(file.path(aggregates_dir, "fig1_72h_trajectories.png"), plot = p_traj, width = 10.8, height = 9.2, dpi = 300)
}

fmt_med_iqr_num <- function(x, threshold = 10L) {
  x_c <- x[!is.na(x)]
  if (length(x_c) < threshold) return("suppressed")
  qs <- quantile(x_c, probs = c(0.25, 0.50, 0.75), names = FALSE)
  sprintf("%.2f [%.2f, %.2f]", qs[2], qs[1], qs[3])
}

compute_skewness <- function(x) {
  x_c <- x[is.finite(x)]
  n <- length(x_c)
  if (n < 10L) return(NA_real_)
  s <- sd(x_c)
  if (is.na(s) || s < 1e-12) return(0.0)
  m <- mean(x_c)
  round(mean(((x_c - m) / s)^3), 4)
}

summarise_sanitized_dist <- function(x, threshold = 10L) {
  n_tot <- length(x)
  x_c <- x[is.finite(x)]
  n_obs <- length(x_c)
  miss_pct <- if (n_tot > 0L) round(100.0 * (n_tot - n_obs) / n_tot, 2) else 0.0
  if (n_obs < threshold) {
    return(list(
      n_total_windows_masked = mask_small_cell(n_tot, threshold),
      n_observed_masked = mask_small_cell(n_obs, threshold),
      missing_pct = miss_pct,
      p01 = NA_real_, p05 = NA_real_, p50 = NA_real_, p95 = NA_real_, p99 = NA_real_,
      mean = NA_real_, sd = NA_real_, skewness = NA_real_
    ))
  }
  qs <- quantile(x_c, probs = c(0.01, 0.05, 0.50, 0.95, 0.99), names = FALSE)
  list(
    n_total_windows_masked = mask_small_cell(n_tot, threshold),
    n_observed_masked = mask_small_cell(n_obs, threshold),
    missing_pct = miss_pct,
    p01 = round(qs[1], 4),
    p05 = round(qs[2], 4),
    p50 = round(qs[3], 4),
    p95 = round(qs[4], 4),
    p99 = round(qs[5], 4),
    mean = round(mean(x_c), 4),
    sd = round(sd(x_c), 4),
    skewness = compute_skewness(x_c)
  )
}

flush_diagnostics_json <- function(diag_env, out_path) {
  tryCatch({
    dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
    payload <- as.list(diag_env$payload)
    payload$flushed_at_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    writeLines(jsonlite::toJSON(payload, pretty = TRUE, auto_unbox = TRUE, null = "null"), con = out_path)
  }, error = function(e) {
    message(sprintf("[LCMM-Diagnostics] Warning while flushing JSON: %s", conditionMessage(e)))
  })
}

# ------------------------------------------------------------------------------
# 2. CLI Argument Parser
# ------------------------------------------------------------------------------
parse_cli_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    mode = "mock",
    processed_root = "data/processed",
    aggregates_dir = "outputs/aggregates",
    seed = 20261125L,
    n_starts = 15L,
    gs_maxiter = 30L,
    maxiter = 250L,
    threads = 1L,
    force_tier = "auto",
    refresh_from_assigned = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[i]
    val <- if (i < length(args)) args[i + 1L] else ""
    if (key == "--refresh-from-assigned") {
      if (i < length(args) && !startsWith(val, "--")) {
        cfg$refresh_from_assigned <- tolower(trimws(val)) %in% c("true", "1", "yes")
        i <- i + 2L
      } else {
        cfg$refresh_from_assigned <- TRUE
        i <- i + 1L
      }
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
    } else if (key == "--n-starts") {
      cfg$n_starts <- max(1L, as.integer(val))
      i <- i + 2L
    } else if (key == "--gs-maxiter") {
      cfg$gs_maxiter <- max(5L, as.integer(val))
      i <- i + 2L
    } else if (key == "--maxiter") {
      cfg$maxiter <- max(20L, as.integer(val))
      i <- i + 2L
    } else if (key == "--threads") {
      cfg$threads <- max(1L, as.integer(val))
      i <- i + 2L
    } else if (key == "--force-tier") {
      cfg$force_tier <- tolower(trimws(val))
      i <- i + 2L
    } else {
      stop(sprintf("Unknown CLI argument: %s", key))
    }
  }
  if (!(cfg$mode %in% c("mock", "real"))) stop("`--mode` must be 'mock' or 'real'.")
  if (!(cfg$force_tier %in% c("auto", "1", "2", "3"))) {
    stop("`--force-tier` must be one of: auto, 1, 2, 3.")
  }
  cfg
}

# ------------------------------------------------------------------------------
# 3. Entropy & Classification Metrics
# ------------------------------------------------------------------------------
compute_relative_entropy <- function(prob_mat) {
  k <- ncol(prob_mat)
  if (k <= 1L) return(1.0)
  n <- nrow(prob_mat)
  p_clipped <- pmax(as.matrix(prob_mat), 1e-12)
  raw_ent <- -sum(p_clipped * log(p_clipped))
  val <- 1.0 - (raw_ent / (n * log(k)))
  max(0.0, min(1.0, as.numeric(val)))
}

compute_min_avepp <- function(classes, prob_mat) {
  k <- ncol(prob_mat)
  avepps <- numeric(k)
  for (g in seq_len(k)) {
    idx <- which(classes == g)
    avepps[g] <- if (length(idx) == 0L) 0.0 else mean(prob_mat[idx, g])
  }
  min(avepps)
}

# ------------------------------------------------------------------------------
# 4. Frozen MIMIC-IV Stabilization Preprocessing (`[P01, P99]` Winsor + Z-Score)
# ------------------------------------------------------------------------------
preprocess_longitudinal_panel <- function(df, frozen_params = NULL) {
  out <- df %>%
    mutate(
      cohort_stay_id = as.numeric(cohort_stay_id),
      window_idx = as.integer(window_idx),
      # Time axis strictly scaled to [0, 1] (`window_idx / 6.0`) to prevent quadratic Hessian blow-up
      time_12h = as.numeric(window_idx) / 6.0,
      time_12h_sq = (as.numeric(window_idx) / 6.0)^2,
      raw_scr = as.numeric(scr_mg_dl),
      raw_uo = as.numeric(urine_output_ml),
      raw_fb = as.numeric(net_fluid_balance_ml),
      raw_map = as.numeric(map_mmhg),
      # Domain-specific nonlinear stabilization transforms
      t_scr = ifelse(is.na(raw_scr), NA_real_, log(pmax(raw_scr, 0.05))),
      t_uo = ifelse(is.na(raw_uo), NA_real_, log1p(pmax(raw_uo, 0.0))),
      t_fb = ifelse(is.na(raw_fb), NA_real_, asinh(raw_fb / 500.0)),
      t_map = raw_map
    ) %>%
    filter(!is.na(t_scr) | !is.na(t_uo) | !is.na(t_fb) | !is.na(t_map))

  fit_one_param <- function(v, formula_label, sign_dir) {
    qs <- quantile(v, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    p01 <- as.numeric(qs[1])
    p99 <- as.numeric(qs[2])
    w <- ifelse(is.na(v), NA_real_, pmin(pmax(v, p01), p99))
    mu <- mean(w, na.rm = TRUE)
    s <- sd(w, na.rm = TRUE)
    if (is.na(s) || s < 1e-8) s <- 1.0
    list(
      transform_formula = formula_label,
      winsor_p01 = p01,
      winsor_p99 = p99,
      post_winsor_mean = mu,
      post_winsor_sd = s,
      severity_sign = sign_dir
    )
  }

  if (is.null(frozen_params)) {
    frozen_params <- list(
      creatinine = fit_one_param(out$t_scr, "log(pmax(scr_mg_dl, 0.05))", +1.0),
      urine_output = fit_one_param(out$t_uo, "log1p(pmax(urine_output_ml, 0))", -1.0),
      net_fluid_balance = fit_one_param(out$t_fb, "asinh(net_fluid_balance_ml / 500)", +1.0),
      map = fit_one_param(out$t_map, "linear(map_mmhg)", -1.0)
    )
  }

  apply_frozen <- function(v, p) {
    w <- ifelse(is.na(v), NA_real_, pmin(pmax(v, p$winsor_p01), p$winsor_p99))
    (w - p$post_winsor_mean) / p$post_winsor_sd
  }

  out <- out %>%
    mutate(
      z_scr = apply_frozen(t_scr, frozen_params$creatinine),
      z_uo = apply_frozen(t_uo, frozen_params$urine_output),
      z_fb = apply_frozen(t_fb, frozen_params$net_fluid_balance),
      z_map = apply_frozen(t_map, frozen_params$map),
      # Polarity-aligned outcomes (`+` = worsening cardiorenal congestion/hypoperfusion for `eta_1m > 0`)
      y_scr = +1.0 * z_scr,
      y_uo = -1.0 * z_uo,
      y_fb = +1.0 * z_fb,
      y_map = -1.0 * z_map
    ) %>%
    arrange(cohort_stay_id, window_idx)

  id_levels <- sort(unique(out$cohort_stay_id))
  out$subj_int <- match(out$cohort_stay_id, id_levels)

  dist_summary <- list(
    before_transform_raw = list(
      creatinine_mg_dl = summarise_sanitized_dist(out$raw_scr),
      urine_output_ml = summarise_sanitized_dist(out$raw_uo),
      net_fluid_balance_ml = summarise_sanitized_dist(out$raw_fb),
      map_mmhg = summarise_sanitized_dist(out$raw_map)
    ),
    after_nonlinear_transform_unwinsorized = list(
      log_creatinine = summarise_sanitized_dist(out$t_scr),
      log1p_urine_output = summarise_sanitized_dist(out$t_uo),
      asinh_net_balance_500 = summarise_sanitized_dist(out$t_fb),
      linear_map = summarise_sanitized_dist(out$t_map)
    ),
    after_frozen_winsor_and_zscore = list(
      z_creatinine = summarise_sanitized_dist(out$z_scr),
      z_urine_output = summarise_sanitized_dist(out$z_uo),
      z_net_fluid_balance = summarise_sanitized_dist(out$z_fb),
      z_map = summarise_sanitized_dist(out$z_map)
    )
  )

  list(
    data = out,
    id_map = data.frame(subj_int = seq_along(id_levels), cohort_stay_id = id_levels),
    frozen_params = frozen_params,
    dist_summary = dist_summary
  )
}

# ------------------------------------------------------------------------------
# 5. Hardened `lcmm::multlcmm` Engine (Tier 1: 4-Marker & Tier 2: 3-Marker)
# ------------------------------------------------------------------------------
run_multlcmm_tier <- function(
  prep_df, tier_id, outcome_cols, cfg, psock_cl = NULL, effective_threads = 1L
) {
  # Filter rows with at least 1 observed value among this tier's active outcomes
  has_obs <- rowSums(!is.na(prep_df[, outcome_cols, drop = FALSE])) > 0L
  fit_df <- prep_df[has_obs, , drop = FALSE]
  id_levels <- sort(unique(fit_df$cohort_stay_id))
  fit_df$subj_int <- match(fit_df$cohort_stay_id, id_levels)
  tier_id_map <- data.frame(subj_int = seq_along(id_levels), cohort_stay_id = id_levels)

  lhs_str <- paste(outcome_cols, collapse = " + ")
  fixed_fml <- as.formula(paste0(lhs_str, " ~ 1 + time_12h + time_12h_sq"))
  mix_fml <- ~ 1 + time_12h + time_12h_sq

  assign(".tier_fit_df", fit_df, envir = globalenv())
  assign(".tier_fixed_fml", fixed_fml, envir = globalenv())
  assign(".tier_mix_fml", mix_fml, envir = globalenv())

  # Step A: Fit ng = 1 reference model `m1`
  t0_m1 <- proc.time()[3]
  m1_warn <- character(0)
  m1_err <- NULL
  ctype <- if (effective_threads > 1L) "PSOCK" else NULL

  fit_m1_call <- function(init_B = NULL) {
    if (is.null(init_B)) {
      multlcmm(
        fixed = .tier_fixed_fml,
        random = ~ 1,
        subject = "subj_int",
        data = .tier_fit_df,
        ng = 1,
        link = "linear",
        maxiter = cfg$maxiter,
        convB = 1e-3,
        convL = 1e-4,
        convG = 1e-3,
        nproc = effective_threads,
        clustertype = ctype,
        verbose = FALSE
      )
    } else {
      multlcmm(
        fixed = .tier_fixed_fml,
        random = ~ 1,
        subject = "subj_int",
        data = .tier_fit_df,
        ng = 1,
        link = "linear",
        B = init_B,
        maxiter = cfg$maxiter,
        convB = 1e-3,
        convL = 1e-4,
        convG = 1e-3,
        nproc = effective_threads,
        clustertype = ctype,
        verbose = FALSE
      )
    }
  }

  m1 <- tryCatch(
    withCallingHandlers(
      fit_m1_call(NULL),
      warning = function(w) {
        m1_warn <<- unique(c(m1_warn, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      m1_err <<- conditionMessage(e)
      NULL
    }
  )

  # Continuation polish if m1 paused at maxiter (`conv == 2` or `3`)
  if (!is.null(m1) && !(m1$conv == 1L) && (m1$conv %in% c(2L, 3L))) {
    m1_cont <- tryCatch(fit_m1_call(m1$best), error = function(e) NULL)
    if (!is.null(m1_cont) && is.finite(m1_cont$loglik) && (m1_cont$conv == 1L || m1_cont$loglik >= m1$loglik)) {
      m1 <- m1_cont
    }
  }
  elapsed_m1 <- round(as.numeric(proc.time()[3] - t0_m1), 2)

  baseline_k1_diag <- if (is.null(m1)) {
    list(
      conv_code = NA_integer_, n_iter = NA_integer_, loglik = NA_real_,
      AIC = NA_real_, BIC = NA_real_, elapsed_sec = elapsed_m1,
      status_note = paste0("m1_error: ", ifelse(is.null(m1_err), "unknown", m1_err))
    )
  } else {
    list(
      conv_code = as.integer(m1$conv),
      n_iter = as.integer(m1$niter),
      loglik = round(as.numeric(m1$loglik), 3),
      AIC = round(as.numeric(m1$AIC), 3),
      BIC = round(as.numeric(m1$BIC), 3),
      elapsed_sec = elapsed_m1,
      status_note = if (length(m1_warn) > 0L) paste(m1_warn, collapse = " | ") else "ok"
    )
  }

  if (is.null(m1)) {
    return(list(
      tier_id = tier_id,
      engine = "lcmm::multlcmm",
      outcomes_used = outcome_cols,
      baseline_k1 = baseline_k1_diag,
      candidates_diag = list(),
      models = list(),
      id_map = tier_id_map,
      fit_df = fit_df,
      tier_passed = FALSE,
      selected_k = NA_integer_,
      selection_rule = NA_character_,
      escalation_reason = baseline_k1_diag$status_note
    ))
  }

  # Allow `lcmm::random(m1_seed)` even if `m1$conv` was 2/3, without mutating `m1` diagnostic code.
  # For large cohorts (N > 2000, e.g. real MIMIC-IV N=8,612), evaluate the `rep = 15, maxiter = 30`
  # multi-start basin search on a reproducible 2,000-subject subsample, then run the exact full-cohort
  # `maxiter = 250` MLE optimization across 100% of subjects from the winning start `best_init_B`.
  n_subj_tier <- length(id_levels)
  if (n_subj_tier > 2000L) {
    set.seed(cfg$seed + 77L)
    sub_ids <- sort(sample(seq_len(n_subj_tier), size = 2000L, replace = FALSE))
    search_df <- fit_df[fit_df$subj_int %in% sub_ids, , drop = FALSE]
    search_df$subj_int <- match(search_df$subj_int, sub_ids)
    assign(".tier_search_df", search_df, envir = globalenv())
    m1_search <- tryCatch(
      multlcmm(
        fixed = .tier_fixed_fml, random = ~ 1, subject = "subj_int",
        data = .tier_search_df, ng = 1, link = "linear",
        B = m1$best, maxiter = 60L, convB = 1e-3, convL = 1e-4, convG = 1e-3,
        nproc = effective_threads, clustertype = ctype, verbose = FALSE
      ),
      error = function(e) m1
    )
    m1_seed <- m1_search
  } else {
    assign(".tier_search_df", fit_df, envir = globalenv())
    m1_seed <- m1
  }
  m1_seed$conv <- 1L
  assign(".tier_m1_seed", m1_seed, envir = globalenv())

  if (!is.null(psock_cl)) {
    parallel::clusterExport(
      psock_cl,
      varlist = c(".tier_search_df", ".tier_fixed_fml", ".tier_mix_fml", ".tier_m1_seed"),
      envir = globalenv()
    )
  }

  models <- list()
  candidates_diag <- list()

  # Step B: Fit K = 2..5 via fault-tolerant 15-start `random(m1)` search (`gs_maxiter`) + full-cohort `maxiter` polish
  for (k in 2:5) {
    t0_k <- proc.time()[3]
    set.seed(cfg$seed + k * 1009L)
    k_notes <- character(0)

    run_single_start <- function(rep_idx, k_val, gs_iter, base_seed) {
      set.seed(base_seed + rep_idx * 97L)
      tryCatch({
        expr_s <- bquote(
          multlcmm(
            fixed = .tier_fixed_fml,
            random = ~ 1,
            subject = "subj_int",
            data = .tier_search_df,
            ng = .(as.integer(k_val)),
            mixture = .tier_mix_fml,
            nwg = FALSE,
            link = "linear",
            B = random(.tier_m1_seed),
            maxiter = .(as.integer(gs_iter)),
            convB = 1e-3,
            convL = 1e-4,
            convG = 1e-3,
            nproc = 1L,
            verbose = FALSE
          )
        )
        mod_s <- eval(expr_s, envir = globalenv())
        list(ok = is.finite(mod_s$loglik), loglik = as.numeric(mod_s$loglik), best = mod_s$best, mod = mod_s, err = NULL)
      }, error = function(e) {
        list(ok = FALSE, loglik = -Inf, best = NULL, mod = NULL, err = conditionMessage(e))
      })
    }

    start_results <- if (!is.null(psock_cl) && cfg$n_starts > 1L) {
      parallel::parLapply(
        psock_cl,
        seq_len(cfg$n_starts),
        run_single_start,
        k_val = k,
        gs_iter = cfg$gs_maxiter,
        base_seed = cfg$seed + k * 1009L
      )
    } else {
      lapply(
        seq_len(cfg$n_starts),
        run_single_start,
        k_val = k,
        gs_iter = cfg$gs_maxiter,
        base_seed = cfg$seed + k * 1009L
      )
    }

    valid_starts <- Filter(function(x) isTRUE(x$ok) && !is.null(x$best), start_results)
    failed_starts_n <- cfg$n_starts - length(valid_starts)
    if (failed_starts_n > 0L) {
      errs <- unique(unlist(lapply(start_results, function(x) x$err)))
      k_notes <- c(k_notes, sprintf("%d/%d warm-starts failed (%s)", failed_starts_n, cfg$n_starts, paste(head(errs, 2L), collapse = "; ")))
    }

    mod_final <- NULL
    if (length(valid_starts) > 0L) {
      lls <- vapply(valid_starts, function(x) x$loglik, numeric(1))
      best_idx <- which.max(lls)
      assign(".tier_best_init_B", valid_starts[[best_idx]]$best, envir = globalenv())

      mod_final <- tryCatch({
        expr_f <- bquote(
          multlcmm(
            fixed = .tier_fixed_fml,
            random = ~ 1,
            subject = "subj_int",
            data = .tier_fit_df,
            ng = .(as.integer(k)),
            mixture = .tier_mix_fml,
            nwg = FALSE,
            link = "linear",
            B = .tier_best_init_B,
            maxiter = .(as.integer(cfg$maxiter)),
            convB = 1e-3,
            convL = 1e-4,
            convG = 1e-3,
            nproc = .(as.integer(effective_threads)),
            clustertype = .(ctype),
            verbose = FALSE
          )
        )
        eval(expr_f, envir = globalenv())
      }, error = function(e) {
        k_notes <<- c(k_notes, paste0("final_polish_error: ", conditionMessage(e)))
        if (n_subj_tier <= 2000L) valid_starts[[best_idx]]$mod else NULL
      })
    }

    elapsed_k <- round(as.numeric(proc.time()[3] - t0_k), 2)
    models[[as.character(k)]] <- mod_final
    candidates_diag[[length(candidates_diag) + 1L]] <- summarise_lcmm_candidate(
      mod = mod_final, k = k, elapsed_sec = elapsed_k, extra_notes = k_notes
    )
  }

  sel <- select_optimal_from_candidates(candidates_diag)
  list(
    tier_id = tier_id,
    engine = "lcmm::multlcmm",
    outcomes_used = outcome_cols,
    baseline_k1 = baseline_k1_diag,
    candidates_diag = candidates_diag,
    models = models,
    id_map = tier_id_map,
    fit_df = fit_df,
    tier_passed = sel$passed,
    selected_k = sel$optimal_k,
    selection_rule = sel$rule,
    escalation_reason = sel$escalation_reason
  )
}

summarise_lcmm_candidate <- function(mod, k, elapsed_sec, extra_notes = character(0)) {
  if (is.null(mod) || is.null(mod$pprob)) {
    return(list(
      k = as.integer(k),
      conv_code = NA_integer_,
      converged_strict = FALSE,
      n_iter = NA_integer_,
      loglik = NA_real_,
      n_params = NA_integer_,
      AIC = NA_real_,
      BIC = NA_real_,
      entropy = NA_real_,
      min_avepp = NA_real_,
      class_proportions_pct = numeric(0),
      class_counts_masked = character(0),
      min_class_pct = 0.0,
      min_class_n_raw = 0L,
      meets_tier_gate = FALSE,
      elapsed_sec = elapsed_sec,
      status_note = if (length(extra_notes) > 0L) paste(extra_notes, collapse = " | ") else "model_returned_null"
    ))
  }

  pprob <- mod$pprob
  prob_cols <- paste0("prob", seq_len(k))
  prob_mat <- as.matrix(pprob[, prob_cols, drop = FALSE])
  classes <- as.integer(as.character(pprob$class))
  n_total <- max(1L, nrow(pprob))

  counts <- tabulate(classes, nbins = k)
  pcts <- round(100.0 * counts / n_total, 2)
  min_n <- min(counts)
  min_pct <- min(pcts)
  ent <- round(compute_relative_entropy(prob_mat), 4)
  min_avepp <- round(compute_min_avepp(classes, prob_mat), 4)
  conv_code <- as.integer(mod$conv)
  conv_strict <- isTRUE(conv_code == 1L)
  meets_gate <- conv_strict && is.finite(ent) && (min_pct >= 5.0) && (min_n >= 10L)

  reason <- if (meets_gate) {
    "strict_converged_admissible"
  } else if (!conv_strict) {
    sprintf("rejected_conv_code_%d", conv_code)
  } else {
    sprintf("rejected_min_class_%.2fpct", min_pct)
  }
  if (length(extra_notes) > 0L) reason <- paste(c(reason, extra_notes), collapse = " | ")

  list(
    k = as.integer(k),
    conv_code = conv_code,
    converged_strict = conv_strict,
    n_iter = as.integer(mod$niter),
    loglik = round(as.numeric(mod$loglik), 3),
    n_params = as.integer(length(mod$best)),
    AIC = round(as.numeric(mod$AIC), 3),
    BIC = round(as.numeric(mod$BIC), 3),
    entropy = ent,
    min_avepp = min_avepp,
    class_proportions_pct = as.numeric(pcts),
    class_counts_masked = as.character(mask_small_cell(counts)),
    min_class_pct = round(min_pct, 2),
    min_class_n_raw = as.integer(min_n),
    meets_tier_gate = meets_gate,
    elapsed_sec = elapsed_sec,
    status_note = reason
  )
}

select_optimal_from_candidates <- function(candidates_diag) {
  admissible <- Filter(function(d) isTRUE(d$meets_tier_gate), candidates_diag)
  if (length(admissible) == 0L) {
    notes <- vapply(
      candidates_diag,
      function(d) sprintf("K=%d(conv=%s,min_pct=%.2f%%)", d$k, as.character(d$conv_code), d$min_class_pct),
      character(1)
    )
    return(list(
      passed = FALSE,
      optimal_k = NA_integer_,
      rule = NA_character_,
      escalation_reason = paste0("No K in 2..5 met conv==1 & min_class>=5%: ", paste(notes, collapse = ", "))
    ))
  }

  high_ent <- Filter(function(d) is.finite(d$entropy) && d$entropy >= 0.80, admissible)
  if (length(high_ent) > 0L) {
    bics <- vapply(high_ent, function(d) d$BIC, numeric(1))
    best <- high_ent[[which.min(bics)]]
    return(list(
      passed = TRUE,
      optimal_k = as.integer(best$k),
      rule = "min_BIC_among_conv1_entropy_ge_0.80_and_min_class_ge_5pct",
      escalation_reason = NA_character_
    ))
  }

  bics <- vapply(admissible, function(d) d$BIC, numeric(1))
  best <- admissible[[which.min(bics)]]
  list(
    passed = TRUE,
    optimal_k = as.integer(best$k),
    rule = "min_BIC_among_conv1_and_min_class_ge_5pct",
    escalation_reason = NA_character_
  )
}

# ------------------------------------------------------------------------------
# 6. Tier 3 Fallback Engine: FIML Group-Based Multi-Trajectory Model (`gbmt`)
#    (Nagin et al., Stat Methods Med Res 2018; exact MAR FIML EM + Bayes Frozen
#     External Assignment for eICU-CRD)
# ------------------------------------------------------------------------------
fit_gbmt_single_k <- function(fit_df, outcome_cols, k, seed, n_starts = 15L, gs_maxiter = 30L, maxiter = 250L) {
  n_subj <- max(fit_df$subj_int)
  m_cnt <- length(outcome_cols)
  X_all <- cbind(1.0, fit_df$time_12h, fit_df$time_12h_sq)

  # Pre-index observed rows per biomarker for O(N) vectorized E/M steps
  obs_idx <- lapply(outcome_cols, function(col) which(!is.na(fit_df[[col]])))
  obs_subj <- lapply(obs_idx, function(idx) fit_df$subj_int[idx])
  obs_X <- lapply(obs_idx, function(idx) X_all[idx, , drop = FALSE])
  obs_y <- lapply(seq_along(outcome_cols), function(m) fit_df[[outcome_cols[m]]][obs_idx[[m]]])

  # Subject-level summary matrix (mean & linear change) strictly for initial seed diversity
  subj_feat <- matrix(0.0, nrow = n_subj, ncol = 2L * m_cnt)
  for (m in seq_len(m_cnt)) {
    col_vals <- fit_df[[outcome_cols[m]]]
    med_v <- median(col_vals, na.rm = TRUE)
    if (!is.finite(med_v)) med_v <- 0.0
    v_imp <- ifelse(is.na(col_vals), med_v, col_vals)
    t_c <- fit_df$time_12h - mean(fit_df$time_12h)
    subj_feat[, 2L * m - 1L] <- as.numeric(rowsum(v_imp, fit_df$subj_int, reorder = TRUE)) / as.numeric(tabulate(fit_df$subj_int, nbins = n_subj))
    subj_feat[, 2L * m] <- as.numeric(rowsum(v_imp * t_c, fit_df$subj_int, reorder = TRUE))
  }

  run_em <- function(tau_init, max_steps, tol_rel = 1e-7, tol_param = 1e-4) {
    tau <- pmax(tau_init, 1e-8)
    tau <- tau / rowSums(tau)
    betas <- array(0.0, dim = c(3L, k, m_cnt))
    sigmas2 <- matrix(1.0, nrow = k, ncol = m_cnt)
    pis <- colMeans(tau)

    prev_ll <- -Inf
    prev_theta <- rep(0.0, (k - 1L) + 4L * k * m_cnt)
    conv_code <- 2L
    iter_used <- 0L
    ridge_I <- diag(1e-6, 3L)

    for (it in seq_len(max_steps)) {
      iter_used <- it
      # M-step: Mixing proportions & weighted quadratic OLS per (group g, biomarker m)
      pis <- pmax(1e-6, colMeans(tau))
      pis <- pis / sum(pis)

      for (m in seq_len(m_cnt)) {
        Xm <- obs_X[[m]]
        ym <- obs_y[[m]]
        sm <- obs_subj[[m]]
        for (g in seq_len(k)) {
          wg <- tau[sm, g]
          w_sum <- sum(wg)
          if (w_sum < 1e-6) {
            betas[, g, m] <- c(0.0, 0.0, 0.0)
            sigmas2[g, m] <- 1.0
          } else {
            XtWX <- crossprod(Xm, wg * Xm) + ridge_I
            XtWy <- crossprod(Xm, wg * ym)
            b_gm <- as.numeric(solve(XtWX, XtWy))
            betas[, g, m] <- b_gm
            resid <- ym - as.numeric(Xm %*% b_gm)
            sigmas2[g, m] <- max(0.02, sum(wg * resid * resid) / w_sum)
          }
        }
      }

      # E-step: Exact FIML log-likelihood per subject & group
      log_L <- matrix(rep(log(pis), each = n_subj), nrow = n_subj, ncol = k)
      for (m in seq_len(m_cnt)) {
        Xm <- obs_X[[m]]
        ym <- obs_y[[m]]
        sm <- obs_subj[[m]]
        pred_mat <- Xm %*% betas[, , m]
        for (g in seq_len(k)) {
          s2 <- sigmas2[g, m]
          ll_obs <- -0.5 * (log(2.0 * pi * s2) + ((ym - pred_mat[, g])^2) / s2)
          log_L[, g] <- log_L[, g] + as.numeric(rowsum(ll_obs, sm, reorder = TRUE))
        }
      }

      row_max <- apply(log_L, 1L, max)
      exp_shifted <- exp(log_L - row_max)
      row_sum <- rowSums(exp_shifted)
      ll <- sum(row_max + log(row_sum))
      tau <- exp_shifted / row_sum

      cur_theta <- c(if (k > 1L) pis[seq_len(k - 1L)] else numeric(0), as.numeric(betas), as.numeric(sigmas2))
      rel_ll <- abs(ll - prev_ll) / (1.0 + abs(prev_ll))
      max_dp <- max(abs(cur_theta - prev_theta))

      if (it >= 5L && is.finite(ll) && rel_ll < tol_rel && max_dp < tol_param) {
        conv_code <- 1L
        prev_ll <- ll
        break
      }
      prev_ll <- ll
      prev_theta <- cur_theta
    }

    n_params <- as.integer((k - 1L) + 4L * k * m_cnt)
    aic_val <- -2.0 * prev_ll + 2.0 * n_params
    bic_val <- -2.0 * prev_ll + n_params * log(n_subj)
    classes <- apply(tau, 1L, which.max)

    pprob_df <- data.frame(subj_int = seq_len(n_subj), class = as.integer(classes))
    for (g in seq_len(k)) pprob_df[[paste0("prob", g)]] <- tau[, g]

    list(
      k = as.integer(k),
      conv = as.integer(conv_code),
      niter = as.integer(iter_used),
      loglik = prev_ll,
      AIC = aic_val,
      BIC = bic_val,
      best = setNames(
        c(pis, as.numeric(betas), as.numeric(sigmas2)),
        c(
          paste0("pi_g", seq_len(k)),
          as.vector(outer(c("b0", "b1", "b2"), outer(seq_len(k), outcome_cols, paste, sep = "_"), paste, sep = "_g")),
          as.vector(outer(paste0("sigma2_g", seq_len(k)), outcome_cols, paste, sep = "_"))
        )
      ),
      n_params_free = n_params,
      pis = pis,
      betas = betas,
      sigmas2 = sigmas2,
      outcome_cols = outcome_cols,
      pprob = pprob_df
    )
  }

  if (k == 1L) {
    return(run_em(matrix(1.0, nrow = n_subj, ncol = 1L), max_steps = maxiter))
  }

  # Multi-start warm-up (`n_starts`, `gs_maxiter`)
  warm_fits <- vector("list", n_starts)
  for (s in seq_len(n_starts)) {
    set.seed(seed + k * 2027L + s * 131L)
    tau0 <- tryCatch({
      if (s == 1L) {
        km <- kmeans(subj_feat, centers = k, nstart = 5L, iter.max = 30L)
        m0 <- matrix(0.05 / (k - 1L), nrow = n_subj, ncol = k)
        m0[cbind(seq_len(n_subj), km$cluster)] <- 0.95
        m0
      } else if (s <= ceiling(n_starts * 0.7)) {
        centers_idx <- sample(seq_len(n_subj), size = k, replace = FALSE)
        dmat <- as.matrix(dist(rbind(subj_feat[centers_idx, , drop = FALSE], subj_feat)))[seq_len(k), -seq_len(k), drop = FALSE]
        cl_id <- apply(dmat, 2L, which.min)
        m0 <- matrix(0.10 / (k - 1L), nrow = n_subj, ncol = k)
        m0[cbind(seq_len(n_subj), cl_id)] <- 0.90
        m0 * matrix(runif(n_subj * k, 0.8, 1.2), nrow = n_subj, ncol = k)
      } else {
        matrix(rexp(n_subj * k, rate = 1.0), nrow = n_subj, ncol = k)
      }
    }, error = function(e) matrix(rexp(n_subj * k, rate = 1.0), nrow = n_subj, ncol = k))

    warm_fits[[s]] <- run_em(tau0, max_steps = gs_maxiter, tol_rel = 1e-6, tol_param = 1e-4)
  }

  lls <- vapply(warm_fits, function(f) if (is.finite(f$loglik)) f$loglik else -Inf, numeric(1))
  best_warm <- warm_fits[[which.max(lls)]]
  prob_cols <- paste0("prob", seq_len(k))
  tau_best <- as.matrix(best_warm$pprob[, prob_cols, drop = FALSE])

  # Final full polish (`maxiter`)
  final_fit <- run_em(tau_best, max_steps = maxiter, tol_rel = 1e-7, tol_param = 1e-4)
  # Preserve exact free parameter count `(k - 1) + 4 * k * M`
  final_fit$best_named <- final_fit$best
  final_fit$best <- final_fit$best[seq_len(final_fit$n_params_free)]
  final_fit
}

predict_gbmt_fiml <- function(gbmt_mod, newdata) {
  k <- gbmt_mod$k
  outcome_cols <- gbmt_mod$outcome_cols
  m_cnt <- length(outcome_cols)
  n_subj <- max(newdata$subj_int)
  X_all <- cbind(1.0, newdata$time_12h, newdata$time_12h_sq)

  log_L <- matrix(rep(log(gbmt_mod$pis), each = n_subj), nrow = n_subj, ncol = k)
  for (m in seq_len(m_cnt)) {
    idx <- which(!is.na(newdata[[outcome_cols[m]]]))
    if (length(idx) > 0L) {
      Xm <- X_all[idx, , drop = FALSE]
      ym <- newdata[[outcome_cols[m]]][idx]
      sm <- newdata$subj_int[idx]
      pred_mat <- Xm %*% gbmt_mod$betas[, , m]
      for (g in seq_len(k)) {
        s2 <- gbmt_mod$sigmas2[g, m]
        ll_obs <- -0.5 * (log(2.0 * pi * s2) + ((ym - pred_mat[, g])^2) / s2)
        agg <- rowsum(ll_obs, sm, reorder = TRUE)
        subj_present <- as.integer(rownames(agg))
        log_L[subj_present, g] <- log_L[subj_present, g] + as.numeric(agg)
      }
    }
  }

  row_max <- apply(log_L, 1L, max)
  exp_shifted <- exp(log_L - row_max)
  tau <- exp_shifted / rowSums(exp_shifted)
  classes <- apply(tau, 1L, which.max)

  out <- data.frame(subj_int = seq_len(n_subj), class = as.integer(classes))
  for (g in seq_len(k)) out[[paste0("prob", g)]] <- tau[, g]
  out
}

run_gbmt_tier3 <- function(prep_df, outcome_cols, cfg) {
  has_obs <- rowSums(!is.na(prep_df[, outcome_cols, drop = FALSE])) > 0L
  fit_df <- prep_df[has_obs, , drop = FALSE]
  id_levels <- sort(unique(fit_df$cohort_stay_id))
  fit_df$subj_int <- match(fit_df$cohort_stay_id, id_levels)
  tier_id_map <- data.frame(subj_int = seq_along(id_levels), cohort_stay_id = id_levels)

  t0_m1 <- proc.time()[3]
  m1 <- fit_gbmt_single_k(fit_df, outcome_cols, k = 1L, seed = cfg$seed, n_starts = 1L, gs_maxiter = cfg$gs_maxiter, maxiter = cfg$maxiter)
  elapsed_m1 <- round(as.numeric(proc.time()[3] - t0_m1), 2)

  baseline_k1_diag <- list(
    conv_code = as.integer(m1$conv),
    n_iter = as.integer(m1$niter),
    loglik = round(as.numeric(m1$loglik), 3),
    AIC = round(as.numeric(m1$AIC), 3),
    BIC = round(as.numeric(m1$BIC), 3),
    elapsed_sec = elapsed_m1,
    status_note = "ok_gbmt_fiml_k1"
  )

  models <- list()
  candidates_diag <- list()
  for (k in 2:5) {
    t0_k <- proc.time()[3]
    mod_k <- fit_gbmt_single_k(
      fit_df = fit_df, outcome_cols = outcome_cols, k = k,
      seed = cfg$seed, n_starts = cfg$n_starts, gs_maxiter = cfg$gs_maxiter, maxiter = cfg$maxiter
    )
    elapsed_k <- round(as.numeric(proc.time()[3] - t0_k), 2)
    models[[as.character(k)]] <- mod_k
    candidates_diag[[length(candidates_diag) + 1L]] <- summarise_lcmm_candidate(
      mod = mod_k, k = k, elapsed_sec = elapsed_k
    )
  }

  sel <- select_optimal_from_candidates(candidates_diag)
  list(
    tier_id = "Tier_3_gbmt_4marker",
    engine = "gbmt_fiml_multitrajectory",
    outcomes_used = outcome_cols,
    baseline_k1 = baseline_k1_diag,
    candidates_diag = candidates_diag,
    models = models,
    id_map = tier_id_map,
    fit_df = fit_df,
    tier_passed = sel$passed,
    selected_k = sel$optimal_k,
    selection_rule = sel$rule,
    escalation_reason = sel$escalation_reason
  )
}

# ------------------------------------------------------------------------------
# 7. Severity Permutation, Posterior Formatting, & Aggregate Curve/RPP Builders
# ------------------------------------------------------------------------------
build_severity_permutation <- function(fit_df, id_map, pprob, k, outcome_cols) {
  cls_df <- data.frame(
    subj_int = as.integer(as.character(pprob$subj_int)),
    raw_class = as.integer(as.character(pprob$class))
  ) %>%
    inner_join(id_map, by = "subj_int")

  merged <- fit_df %>%
    inner_join(cls_df, by = c("subj_int", "cohort_stay_id"))

  obs_cls <- sort(unique(merged$raw_class))
  sev_scores <- vapply(obs_cls, function(g) {
    sub_g <- merged[merged$raw_class == g, outcome_cols, drop = FALSE]
    sum(vapply(outcome_cols, function(col) mean(sub_g[[col]], na.rm = TRUE), numeric(1)), na.rm = TRUE)
  }, numeric(1))
  severity_tbl <- data.frame(raw_class = obs_cls, severity_score = sev_scores)

  all_cls <- data.frame(raw_class = seq_len(k)) %>%
    left_join(severity_tbl, by = "raw_class") %>%
    mutate(severity_score = ifelse(is.na(severity_score), Inf, severity_score)) %>%
    arrange(severity_score, raw_class)

  old_to_new <- integer(k)
  for (new_idx in seq_len(k)) {
    old_to_new[all_cls$raw_class[new_idx]] <- new_idx
  }
  list(old_to_new = old_to_new, new_to_old = all_cls$raw_class)
}

format_posterior_assignments <- function(pprob_df, id_map, perm, k) {
  prob_cols_old <- paste0("prob", perm$new_to_old)
  prob_mat_ordered <- as.matrix(pprob_df[, prob_cols_old, drop = FALSE])
  colnames(prob_mat_ordered) <- paste0("traj_prob_c", seq_len(k))

  modal_ordered <- apply(prob_mat_ordered, 1L, which.max)
  max_prob <- apply(prob_mat_ordered, 1L, max)

  res <- data.frame(
    subj_int = as.integer(as.character(pprob_df$subj_int)),
    traj_class = as.integer(modal_ordered),
    traj_label = paste0("Class ", modal_ordered),
    traj_posterior_max = round(as.numeric(max_prob), 4),
    stringsAsFactors = FALSE
  )
  res <- cbind(res, round(as.data.frame(prob_mat_ordered), 4))
  res %>%
    inner_join(id_map, by = "subj_int") %>%
    select(-subj_int)
}

summarise_clinical_curves <- function(long_df, assign_df, cohort_label) {
  merged <- long_df %>%
    inner_join(assign_df %>% select(cohort_stay_id, traj_class, traj_label), by = "cohort_stay_id")

  specs <- list(
    list(col = "raw_scr", label = "Serum Creatinine (mg/dL)"),
    list(col = "raw_uo", label = "Urine Output (mL/12h)"),
    list(col = "raw_fb", label = "Net Fluid Balance (mL/12h)"),
    list(col = "raw_map", label = "MAP (mmHg)")
  )

  out_list <- list()
  for (sp in specs) {
    col_sym <- sp$col
    sub <- merged %>%
      filter(!is.na(.data[[col_sym]])) %>%
      group_by(traj_class, traj_label, window_idx) %>%
      summarise(
        n_obs = n(),
        mean_val = mean(.data[[col_sym]]),
        se_val = sd(.data[[col_sym]]) / sqrt(pmax(1, n())),
        q25_val = quantile(.data[[col_sym]], 0.25, names = FALSE),
        median_val = median(.data[[col_sym]]),
        q75_val = quantile(.data[[col_sym]], 0.75, names = FALSE),
        .groups = "drop"
      ) %>%
      filter(n_obs >= 10L) %>%
      mutate(
        cohort = cohort_label,
        biomarker = sp$label,
        hour_mid = window_idx * 12.0 + 6.0,
        window_label = sprintf("%d-%dh", window_idx * 12L, (window_idx + 1L) * 12L),
        ci_lower = mean_val - 1.96 * se_val,
        ci_upper = mean_val + 1.96 * se_val,
        n_obs_masked = mask_small_cell(n_obs)
      ) %>%
      select(
        cohort, biomarker, traj_class, traj_label, window_idx, window_label, hour_mid,
        n_obs_masked, mean_val, se_val, ci_lower, ci_upper, median_val, q25_val, q75_val
      )
    out_list[[length(out_list) + 1L]] <- sub
  }
  bind_rows(out_list)
}

build_cvp_rpp_validation <- function(cvp_df, assign_df, cohort_label) {
  if (nrow(cvp_df) == 0L) return(data.frame())
  merged <- cvp_df %>%
    mutate(cohort_stay_id = as.numeric(cohort_stay_id)) %>%
    inner_join(assign_df %>% select(cohort_stay_id, traj_class, traj_label), by = "cohort_stay_id")
  if (nrow(merged) == 0L) return(data.frame())

  p_rpp <- tryCatch(
    kruskal.test(rpp_mmhg ~ factor(traj_class), data = merged)$p.value,
    error = function(e) NA_real_
  )
  p_str <- ifelse(is.na(p_rpp), "NA", ifelse(p_rpp < 0.0001, "<0.0001", sprintf("%.4f", p_rpp)))

  merged %>%
    group_by(traj_class, traj_label) %>%
    summarise(
      n_stays = n_distinct(cohort_stay_id),
      n_windows = n(),
      map_median_iqr = fmt_med_iqr_num(map_mmhg),
      cvp_median_iqr = fmt_med_iqr_num(cvp_mmhg),
      rpp_median_iqr = fmt_med_iqr_num(rpp_mmhg),
      rpp_lt_60_n = sum(rpp_lt_60_flag == 1, na.rm = TRUE),
      cvp_gt_12_n = sum(cvp_gt_12_flag == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      cohort = cohort_label,
      n_stays_masked = mask_small_cell(n_stays),
      n_windows_masked = mask_small_cell(n_windows),
      rpp_lt_60_pct = ifelse(rpp_lt_60_n > 0L & rpp_lt_60_n < 10L, "<10", sprintf("%.1f%%", 100.0 * rpp_lt_60_n / pmax(1L, n_windows))),
      cvp_gt_12_pct = ifelse(cvp_gt_12_n > 0L & cvp_gt_12_n < 10L, "<10", sprintf("%.1f%%", 100.0 * cvp_gt_12_n / pmax(1L, n_windows))),
      rpp_kruskal_p = p_str
    ) %>%
    select(
      cohort, traj_class, traj_label, n_stays_masked, n_windows_masked,
      map_median_iqr, cvp_median_iqr, rpp_median_iqr,
      rpp_lt_60_pct, cvp_gt_12_pct, rpp_kruskal_p
    )
}

candidates_to_selection_df <- function(tier_res, optimal_k) {
  rows <- lapply(tier_res$candidates_diag, function(d) {
    data.frame(
      tier_id = tier_res$tier_id,
      engine = tier_res$engine,
      n_classes = d$k,
      converged = d$converged_strict,
      conv_code = d$conv_code,
      n_iter = d$n_iter,
      loglik = d$loglik,
      n_params = d$n_params,
      AIC = d$AIC,
      BIC = d$BIC,
      entropy = d$entropy,
      min_class_n_masked = mask_small_cell(d$min_class_n_raw),
      min_class_pct = d$min_class_pct,
      class_proportions_pct = paste(sprintf("%.2f", d$class_proportions_pct), collapse = "/"),
      min_avepp = d$min_avepp,
      meets_criteria = d$meets_tier_gate,
      is_selected_optimal = (!is.na(optimal_k) && d$k == optimal_k),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

# ------------------------------------------------------------------------------
# 7B. Sensitivity Check: Exclude 0-72h Early CRRT & Re-evaluate Class Stability
# ------------------------------------------------------------------------------
compute_cohen_kappas <- function(c1, c2, k) {
  tab <- matrix(0.0, nrow = k, ncol = k)
  for (idx in seq_along(c1)) {
    tab[c1[idx], c2[idx]] <- tab[c1[idx], c2[idx]] + 1.0
  }
  n <- sum(tab)
  if (n <= 0.0) return(list(unweighted = NA_real_, quadratic_weighted = NA_real_))
  p_obs <- sum(diag(tab)) / n
  r_marg <- rowSums(tab) / n
  c_marg <- colSums(tab) / n
  p_exp <- sum(r_marg * c_marg)
  kap_unw <- if ((1.0 - p_exp) > 1e-12) (p_obs - p_exp) / (1.0 - p_exp) else 1.0

  if (k <= 1L) return(list(unweighted = round(kap_unw, 4), quadratic_weighted = 1.0))
  W <- outer(seq_len(k), seq_len(k), function(i, j) ((i - j)^2) / ((k - 1.0)^2))
  E_mat <- outer(r_marg, c_marg) * n
  num_w <- sum(W * tab)
  den_w <- sum(W * E_mat)
  kap_qw <- if (den_w > 1e-12) 1.0 - (num_w / den_w) else 1.0
  list(unweighted = round(kap_unw, 4), quadratic_weighted = round(kap_qw, 4))
}

summarise_concordance_metrics <- function(primary_assign, refit_assign, k, total_cohort_n) {
  comp <- primary_assign %>%
    select(cohort_stay_id, prim_class = traj_class) %>%
    inner_join(refit_assign %>% select(cohort_stay_id, refit_class = traj_class, refit_post = traj_posterior_max), by = "cohort_stay_id")

  n_ret <- nrow(comp)
  n_excl <- max(0L, as.integer(total_cohort_n) - n_ret)
  agree_pct <- if (n_ret > 0L) round(100.0 * mean(comp$prim_class == comp$refit_class), 2) else NA_real_
  kappas <- compute_cohen_kappas(comp$prim_class, comp$refit_class, k)

  # Specifically evaluate Class 3 stability (or top severity Class K when K == 2)
  target_cls <- if (k >= 3L) 3L else k
  in_prim <- (comp$prim_class == target_cls)
  in_refit <- (comp$refit_class == target_cls)
  inter_n <- sum(in_prim & in_refit)
  union_n <- sum(in_prim | in_refit)

  high_risk_stats <- list(
    target_class = as.integer(target_cls),
    target_label = paste0("Class ", target_cls),
    primary_n_in_subcohort_masked = mask_small_cell(sum(in_prim)),
    refit_n_in_subcohort_masked = mask_small_cell(sum(in_refit)),
    primary_pct_in_subcohort = round(100.0 * mean(in_prim), 2),
    refit_pct_in_subcohort = round(100.0 * mean(in_refit), 2),
    jaccard_overlap_pct = if (union_n > 0L) round(100.0 * inter_n / union_n, 2) else 100.0,
    sensitivity_recall_pct = if (sum(in_prim) > 0L) round(100.0 * inter_n / sum(in_prim), 2) else 100.0,
    positive_predictive_value_pct = if (sum(in_refit) > 0L) round(100.0 * inter_n / sum(in_refit), 2) else 100.0
  )

  # Also report highest-class `Class K` if `K > 3`
  top_k_stats <- NULL
  if (k > 3L) {
    in_pk <- (comp$prim_class == k)
    in_rk <- (comp$refit_class == k)
    ik <- sum(in_pk & in_rk)
    uk <- sum(in_pk | in_rk)
    top_k_stats <- list(
      target_class = as.integer(k),
      target_label = paste0("Class ", k),
      primary_n_in_subcohort_masked = mask_small_cell(sum(in_pk)),
      refit_n_in_subcohort_masked = mask_small_cell(sum(in_rk)),
      jaccard_overlap_pct = if (uk > 0L) round(100.0 * ik / uk, 2) else 100.0
    )
  }

  dist_rows <- lapply(seq_len(k), function(g) {
    n_p <- sum(comp$prim_class == g)
    n_r <- sum(comp$refit_class == g)
    list(
      traj_class = as.integer(g),
      traj_label = paste0("Class ", g),
      primary_n_masked = mask_small_cell(n_p),
      primary_pct = round(100.0 * n_p / max(1L, n_ret), 2),
      refit_n_masked = mask_small_cell(n_r),
      refit_pct = round(100.0 * n_r / max(1L, n_ret), 2)
    )
  })

  res_out <- list(
    n_total_cohort_masked = mask_small_cell(total_cohort_n),
    n_excluded_early_crrt_0_72h_masked = mask_small_cell(n_excl),
    n_retained_crrt_free_72h_masked = mask_small_cell(n_ret),
    overall_agreement_pct = agree_pct,
    cohen_kappa_unweighted = kappas$unweighted,
    cohen_kappa_quadratic_weighted = kappas$quadratic_weighted,
    class3_or_high_risk_stability = high_risk_stats,
    class_distribution_before_vs_after = dist_rows
  )
  if (!is.null(top_k_stats)) res_out$top_severity_class_k_stability <- top_k_stats
  res_out
}

run_no_early_crrt_sensitivity <- function(
  winning_tier, best_mod, optimal_k, mimic_wide, mimic_prep, mimic_assign,
  eicu_wide, eicu_prep, eicu_assign, cfg, effective_threads = 1L
) {
  t0_sens <- proc.time()[3]
  outcome_cols <- winning_tier$outcomes_used
  ctype <- if (effective_threads > 1L) "PSOCK" else NULL

  m_keep_ids <- mimic_wide %>%
    filter(is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 72.0) %>%
    pull(cohort_stay_id)
  e_keep_ids <- eicu_wide %>%
    filter(is.na(crrt_onset_hr) | as.numeric(crrt_onset_hr) > 72.0) %>%
    pull(cohort_stay_id)

  m_sub_df <- mimic_prep$data %>% filter(cohort_stay_id %in% m_keep_ids)
  m_sub_df <- m_sub_df[rowSums(!is.na(m_sub_df[, outcome_cols, drop = FALSE])) > 0L, , drop = FALSE]
  m_ids <- sort(unique(m_sub_df$cohort_stay_id))
  m_sub_df$subj_int <- match(m_sub_df$cohort_stay_id, m_ids)
  m_sub_map <- data.frame(subj_int = seq_along(m_ids), cohort_stay_id = m_ids)

  e_sub_df <- eicu_prep$data %>% filter(cohort_stay_id %in% e_keep_ids)
  e_sub_df <- e_sub_df[rowSums(!is.na(e_sub_df[, outcome_cols, drop = FALSE])) > 0L, , drop = FALSE]
  e_ids <- sort(unique(e_sub_df$cohort_stay_id))
  e_sub_df$subj_int <- match(e_sub_df$cohort_stay_id, e_ids)
  e_sub_map <- data.frame(subj_int = seq_along(e_ids), cohort_stay_id = e_ids)

  refit_mod <- NULL
  if (winning_tier$engine == "lcmm::multlcmm") {
    lhs_str <- paste(outcome_cols, collapse = " + ")
    assign(".sens_fit_df", m_sub_df, envir = globalenv())
    assign(".sens_fixed_fml", as.formula(paste0(lhs_str, " ~ 1 + time_12h + time_12h_sq")), envir = globalenv())
    assign(".sens_mix_fml", ~ 1 + time_12h + time_12h_sq, envir = globalenv())
    assign(".sens_init_B", best_mod$best, envir = globalenv())

    refit_mod <- tryCatch({
      expr_sens <- bquote(
        multlcmm(
          fixed = .sens_fixed_fml,
          random = ~ 1,
          subject = "subj_int",
          data = .sens_fit_df,
          ng = .(as.integer(optimal_k)),
          mixture = .sens_mix_fml,
          nwg = FALSE,
          link = "linear",
          B = .sens_init_B,
          maxiter = .(as.integer(cfg$maxiter)),
          convB = 1e-3,
          convL = 1e-4,
          convG = 1e-3,
          nproc = .(as.integer(effective_threads)),
          clustertype = .(ctype),
          verbose = FALSE
        )
      )
      eval(expr_sens, envir = globalenv())
    }, error = function(e) NULL)
  } else {
    refit_mod <- tryCatch(
      fit_gbmt_single_k(
        fit_df = m_sub_df, outcome_cols = outcome_cols, k = optimal_k,
        seed = cfg$seed + 303L, n_starts = max(3L, cfg$n_starts),
        gs_maxiter = cfg$gs_maxiter, maxiter = cfg$maxiter
      ),
      error = function(e) NULL
    )
  }

  elapsed_s <- round(as.numeric(proc.time()[3] - t0_sens), 2)
  if (is.null(refit_mod) || is.null(refit_mod$pprob)) {
    return(list(
      status = "REFIT_FAILED",
      elapsed_sec = elapsed_s
    ))
  }

  perm_sens <- build_severity_permutation(m_sub_df, m_sub_map, refit_mod$pprob, optimal_k, outcome_cols)
  m_sens_assign <- format_posterior_assignments(refit_mod$pprob, m_sub_map, perm_sens, optimal_k)

  e_sens_pred <- if (winning_tier$engine == "lcmm::multlcmm") {
    as.data.frame(lcmm::predictClass(model = refit_mod, newdata = e_sub_df))
  } else {
    predict_gbmt_fiml(gbmt_mod = refit_mod, newdata = e_sub_df)
  }
  e_sens_assign <- format_posterior_assignments(e_sens_pred, e_sub_map, perm_sens, optimal_k)

  prob_cols_ord <- paste0("traj_prob_c", seq_len(optimal_k))
  m_sens_ent <- round(compute_relative_entropy(as.matrix(m_sens_assign[, prob_cols_ord, drop = FALSE])), 4)
  e_sens_ent <- round(compute_relative_entropy(as.matrix(e_sens_assign[, prob_cols_ord, drop = FALSE])), 4)
  param_cor <- tryCatch(
    round(as.numeric(cor(as.numeric(best_mod$best), as.numeric(refit_mod$best))), 4),
    error = function(e) NA_real_
  )

  list(
    status = "SUCCESS",
    sensitivity_description = "Refit optimal trajectory specification after excluding patients who initiated CRRT within 0-72h of ICU admission",
    selected_tier = winning_tier$tier_id,
    optimal_k = as.integer(optimal_k),
    refit_conv_code = as.integer(refit_mod$conv),
    refit_n_iter = as.integer(refit_mod$niter),
    refit_mimic_entropy = m_sens_ent,
    refit_eicu_frozen_entropy = e_sens_ent,
    parameter_vector_pearson_r = param_cor,
    elapsed_sec = elapsed_s,
    mimic_iv_discovery = summarise_concordance_metrics(mimic_assign, m_sens_assign, optimal_k, nrow(mimic_wide)),
    eicu_crd_external = summarise_concordance_metrics(eicu_assign, e_sens_assign, optimal_k, nrow(eicu_wide))
  )
}

# ------------------------------------------------------------------------------
# 7C. Sensitivity Check: eICU-CRD Within-Cohort Z-Standardization & 142 High-Completeness Hospitals
# ------------------------------------------------------------------------------
summarise_preprocessing_concordance <- function(primary_assign, alt_assign, k) {
  comp <- primary_assign %>%
    select(cohort_stay_id, prim_class = traj_class) %>%
    inner_join(alt_assign %>% select(cohort_stay_id, alt_class = traj_class), by = "cohort_stay_id")
  n_eval <- nrow(comp)
  agree_pct <- if (n_eval > 0L) round(100.0 * mean(comp$prim_class == comp$alt_class), 2) else NA_real_
  kappas <- compute_cohen_kappas(comp$prim_class, comp$alt_class, k)

  target_cls <- if (k >= 3L) 3L else k
  in_p <- (comp$prim_class == target_cls)
  in_a <- (comp$alt_class == target_cls)
  inter_n <- sum(in_p & in_a)
  union_n <- sum(in_p | in_a)

  prob_cols_ord <- paste0("traj_prob_c", seq_len(k))
  alt_ent <- if (all(prob_cols_ord %in% names(alt_assign))) {
    round(compute_relative_entropy(as.matrix(alt_assign[, prob_cols_ord, drop = FALSE])), 4)
  } else {
    NA_real_
  }

  dist_rows <- lapply(seq_len(k), function(g) {
    n_p <- sum(comp$prim_class == g)
    n_a <- sum(comp$alt_class == g)
    list(
      traj_class = as.integer(g),
      traj_label = paste0("Class ", g),
      frozen_primary_n_masked = mask_small_cell(n_p),
      frozen_primary_pct = round(100.0 * n_p / max(1L, n_eval), 2),
      within_cohort_z_n_masked = mask_small_cell(n_a),
      within_cohort_z_pct = round(100.0 * n_a / max(1L, n_eval), 2)
    )
  })

  list(
    n_evaluated_masked = mask_small_cell(n_eval),
    entropy_within_cohort_z = alt_ent,
    overall_agreement_pct = agree_pct,
    cohen_kappa_unweighted = kappas$unweighted,
    cohen_kappa_quadratic_weighted = kappas$quadratic_weighted,
    class3_or_high_risk_stability = list(
      target_class = as.integer(target_cls),
      target_label = paste0("Class ", target_cls),
      frozen_primary_n_masked = mask_small_cell(sum(in_p)),
      within_cohort_z_n_masked = mask_small_cell(sum(in_a)),
      frozen_primary_pct = round(100.0 * mean(in_p), 2),
      within_cohort_z_pct = round(100.0 * mean(in_a), 2),
      jaccard_overlap_pct = if (union_n > 0L) round(100.0 * inter_n / union_n, 2) else 100.0,
      sensitivity_recall_pct = if (sum(in_p) > 0L) round(100.0 * inter_n / sum(in_p), 2) else 100.0,
      positive_predictive_value_pct = if (sum(in_a) > 0L) round(100.0 * inter_n / sum(in_a), 2) else 100.0
    ),
    class_distribution_frozen_vs_within_z = dist_rows
  )
}

run_eicu_within_cohort_z_sensitivity <- function(
  engine, outcome_cols, optimal_k, best_mod = NULL, frozen_coefs = NULL, frozen_gbmt_state = NULL,
  mimic_prep_df, eicu_wide, eicu_long_raw, eicu_primary_assign, cfg = NULL
) {
  t0_wz <- proc.time()[3]
  m_has <- rowSums(!is.na(mimic_prep_df[, outcome_cols, drop = FALSE])) > 0L
  m_fit_df <- mimic_prep_df[m_has, , drop = FALSE]
  m_ids <- sort(unique(m_fit_df$cohort_stay_id))
  m_fit_df$subj_int <- match(m_fit_df$cohort_stay_id, m_ids)
  m_map <- data.frame(subj_int = seq_along(m_ids), cohort_stay_id = m_ids)

  pred_fn <- NULL
  m_pprob <- NULL

  if (engine == "lcmm::multlcmm") {
    mod_use <- best_mod
    if (is.null(mod_use) && !is.null(frozen_coefs)) {
      b_vec <- as.numeric(unlist(frozen_coefs))
      lhs_str <- paste(outcome_cols, collapse = " + ")
      assign(".wz_fit_df", m_fit_df, envir = globalenv())
      assign(".wz_fixed_fml", as.formula(paste0(lhs_str, " ~ 1 + time_12h + time_12h_sq")), envir = globalenv())
      assign(".wz_mix_fml", ~ 1 + time_12h + time_12h_sq, envir = globalenv())
      assign(".wz_init_B", b_vec, envir = globalenv())
      mod_use <- tryCatch({
        expr_0 <- bquote(
          multlcmm(
            fixed = .wz_fixed_fml, random = ~ 1, subject = "subj_int",
            data = .wz_fit_df, ng = .(as.integer(optimal_k)), mixture = .wz_mix_fml,
            nwg = FALSE, link = "linear", B = .wz_init_B, maxiter = 0L,
            nproc = 1L, verbose = FALSE
          )
        )
        eval(expr_0, envir = globalenv())
      }, error = function(e) {
        tryCatch({
          expr_1 <- bquote(
            multlcmm(
              fixed = .wz_fixed_fml, random = ~ 1, subject = "subj_int",
              data = .wz_fit_df, ng = .(as.integer(optimal_k)), mixture = .wz_mix_fml,
              nwg = FALSE, link = "linear", B = .wz_init_B, maxiter = 1L,
              convB = 10.0, convL = 10.0, convG = 10.0, nproc = 1L, verbose = FALSE
            )
          )
          eval(expr_1, envir = globalenv())
        }, error = function(e2) NULL)
      })
      if (!is.null(mod_use)) {
        mod_use$best <- setNames(b_vec, names(mod_use$best))
        mod_use$conv <- 1L
      }
    }
    if (!is.null(mod_use)) {
      mod_use$conv <- 1L
      m_pprob <- if (!is.null(best_mod) && !is.null(best_mod$pprob)) {
        best_mod$pprob
      } else {
        as.data.frame(lcmm::predictClass(model = mod_use, newdata = m_fit_df))
      }
      pred_fn <- function(nd) as.data.frame(lcmm::predictClass(model = mod_use, newdata = nd))
    }
  } else {
    gb_mod <- best_mod
    if (is.null(gb_mod) && !is.null(frozen_gbmt_state)) {
      m_cnt <- length(outcome_cols)
      gb_mod <- list(
        k = as.integer(optimal_k),
        outcome_cols = outcome_cols,
        pis = as.numeric(unlist(frozen_gbmt_state$pis)),
        betas = array(as.numeric(unlist(frozen_gbmt_state$betas_flat)), dim = c(3L, as.integer(optimal_k), m_cnt)),
        sigmas2 = matrix(as.numeric(unlist(frozen_gbmt_state$sigmas2_flat)), nrow = as.integer(optimal_k), ncol = m_cnt)
      )
    } else if (is.null(gb_mod) && !is.null(cfg)) {
      gb_mod <- tryCatch(
        fit_gbmt_single_k(m_fit_df, outcome_cols, optimal_k, seed = cfg$seed, n_starts = 2L, gs_maxiter = 10L, maxiter = 60L),
        error = function(e) NULL
      )
    }
    if (!is.null(gb_mod)) {
      m_pprob <- if (!is.null(gb_mod$pprob)) gb_mod$pprob else predict_gbmt_fiml(gb_mod, m_fit_df)
      pred_fn <- function(nd) predict_gbmt_fiml(gbmt_mod = gb_mod, newdata = nd)
    }
  }

  if (is.null(pred_fn) || is.null(m_pprob)) {
    return(list(status = "SKIPPED_MODEL_UNAVAILABLE"))
  }

  perm_wz <- build_severity_permutation(m_fit_df, m_map, m_pprob, optimal_k, outcome_cols)

  classify_within_z <- function(long_sub) {
    prep_wz <- preprocess_longitudinal_panel(long_sub, frozen_params = NULL)
    has_o <- rowSums(!is.na(prep_wz$data[, outcome_cols, drop = FALSE])) > 0L
    ev_df <- prep_wz$data[has_o, , drop = FALSE]
    ids_u <- sort(unique(ev_df$cohort_stay_id))
    ev_df$subj_int <- match(ev_df$cohort_stay_id, ids_u)
    ev_map <- data.frame(subj_int = seq_along(ids_u), cohort_stay_id = ids_u)
    pp <- pred_fn(ev_df)
    format_posterior_assignments(pp, ev_map, perm_wz, optimal_k)
  }

  assign_all_wz <- classify_within_z(eicu_long_raw)
  conc_all <- summarise_preprocessing_concordance(eicu_primary_assign, assign_all_wz, optimal_k)

  hc_ids <- eicu_wide %>%
    filter(!is.na(eicu_high_completeness_hosp) & as.integer(eicu_high_completeness_hosp) == 1L) %>%
    pull(cohort_stay_id)
  conc_hc <- NULL
  if (length(hc_ids) >= 20L) {
    long_hc <- eicu_long_raw %>% filter(as.numeric(cohort_stay_id) %in% as.numeric(hc_ids))
    assign_hc_wz <- classify_within_z(long_hc)
    conc_hc <- summarise_preprocessing_concordance(
      eicu_primary_assign %>% filter(cohort_stay_id %in% hc_ids),
      assign_hc_wz,
      optimal_k
    )
  }

  list(
    status = "SUCCESS",
    primary_preprocessing_verified = "Frozen MIMIC-IV [P01, P99] Winsorization cutpoints and post-Winsorization mean/SD applied verbatim to eICU-CRD without refitting",
    sensitivity_description = "Sensitivity comparison replacing frozen MIMIC-IV scaling with eICU-CRD within-cohort [P01, P99] Winsorization and Z-standardization across all qualified hospitals and restricted to high-fluid-completeness hospitals",
    selected_engine = engine,
    optimal_k = as.integer(optimal_k),
    elapsed_sec = round(as.numeric(proc.time()[3] - t0_wz), 2),
    all_qualified_hospitals_within_cohort_z = conc_all,
    high_fluid_completeness_hospitals_within_cohort_z = conc_hc
  )
}

# ------------------------------------------------------------------------------
# 8. Main Pipeline with Guaranteed Diagnostics Flush (`on.exit`)
# ------------------------------------------------------------------------------
main <- function() {
  cfg <- parse_cli_args()
  set.seed(cfg$seed)
  dir.create(cfg$aggregates_dir, recursive = TRUE, showWarnings = FALSE)
  diag_path <- file.path(cfg$aggregates_dir, "lcmm_diagnostics.json")

  # Fast plot & CONSORT reconciliation refresh from already-assigned `cohort_with_traj.parquet`
  # (preserves 100% of converged model parameters, posterior assignments, & diagnostics JSON)
  if (isTRUE(cfg$refresh_from_assigned)) {
    proc_mode_dir <- file.path(cfg$processed_root, cfg$mode)
    m_traj_pq <- file.path(proc_mode_dir, "mimic", "cohort_with_traj.parquet")
    e_traj_pq <- file.path(proc_mode_dir, "eicu", "cohort_with_traj.parquet")
    lcmm_sum_path <- file.path(cfg$aggregates_dir, "lcmm_summary.json")
    if (!file.exists(m_traj_pq) || !file.exists(e_traj_pq) || !file.exists(lcmm_sum_path)) {
      stop("`--refresh-from-assigned` requires existing `cohort_with_traj.parquet` and `lcmm_summary.json`.")
    }
    mimic_wide <- read_pq(file.path(proc_mode_dir, "mimic", "cohort_wide.parquet")) %>%
      mutate(cohort_stay_id = as.numeric(cohort_stay_id))
    eicu_wide <- read_pq(file.path(proc_mode_dir, "eicu", "cohort_wide.parquet")) %>%
      mutate(cohort_stay_id = as.numeric(cohort_stay_id))
    mimic_traj_old <- read_pq(m_traj_pq) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
    eicu_traj_old <- read_pq(e_traj_pq) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))

    # Re-attach frozen trajectory assignments onto newly refreshed `cohort_wide.parquet` columns
    m_tcols <- c("cohort_stay_id", "traj_class", "traj_label", "traj_posterior_max", grep("^traj_prob_c[0-9]+$", names(mimic_traj_old), value = TRUE))
    e_tcols <- c("cohort_stay_id", "traj_class", "traj_label", "traj_posterior_max", grep("^traj_prob_c[0-9]+$", names(eicu_traj_old), value = TRUE))
    mimic_traj <- mimic_wide %>% inner_join(mimic_traj_old[, intersect(m_tcols, names(mimic_traj_old)), drop = FALSE], by = "cohort_stay_id")
    eicu_traj <- eicu_wide %>% inner_join(eicu_traj_old[, intersect(e_tcols, names(eicu_traj_old)), drop = FALSE], by = "cohort_stay_id")
    write_pq(mimic_traj, m_traj_pq)
    write_pq(eicu_traj, e_traj_pq)

    mimic_long_raw <- read_pq(file.path(proc_mode_dir, "mimic", "timeseries_72h_long.parquet"))
    eicu_long_raw <- read_pq(file.path(proc_mode_dir, "eicu", "timeseries_72h_long.parquet"))

    mimic_prep <- preprocess_longitudinal_panel(mimic_long_raw, frozen_params = NULL)
    eicu_prep <- preprocess_longitudinal_panel(eicu_long_raw, frozen_params = mimic_prep$frozen_params)

    traj_curve_df <- bind_rows(
      summarise_clinical_curves(mimic_prep$data, mimic_traj, "MIMIC-IV (Discovery)"),
      summarise_clinical_curves(eicu_prep$data, eicu_traj, "eICU-CRD (190 Qualified Hospitals)")
    ) %>%
      mutate(across(where(is.numeric), ~ round(.x, 4)))
    write.csv(traj_curve_df, file = file.path(cfg$aggregates_dir, "lcmm_trajectory_curves_summary.csv"), row.names = FALSE)

    recon_obj <- build_consort_trajectory_reconciliation(
      nrow(mimic_wide), nrow(mimic_traj), nrow(eicu_wide), nrow(eicu_traj)
    )
    sum_obj <- jsonlite::fromJSON(lcmm_sum_path, simplifyVector = FALSE)
    tier_lbl <- if (!is.null(sum_obj$selected_tier)) as.character(sum_obj$selected_tier) else "Tier_1_multlcmm_4marker"
    eng_lbl <- if (!is.null(sum_obj$selected_engine)) as.character(sum_obj$selected_engine) else "lcmm::multlcmm"
    out_cols_s <- if (!is.null(sum_obj$primary_trajectory_variables)) as.character(unlist(sum_obj$primary_trajectory_variables)) else c("y_scr", "y_uo", "y_fb", "y_map")
    opt_k <- if (!is.null(sum_obj$optimal_k)) as.integer(sum_obj$optimal_k) else length(unique(mimic_traj$traj_class))

    wz_sens <- run_eicu_within_cohort_z_sensitivity(
      engine = eng_lbl,
      outcome_cols = out_cols_s,
      optimal_k = opt_k,
      best_mod = NULL,
      frozen_coefs = sum_obj$frozen_model_coefficients,
      frozen_gbmt_state = sum_obj$frozen_gbmt_state,
      mimic_prep_df = mimic_prep$data,
      eicu_wide = eicu_wide,
      eicu_long_raw = eicu_long_raw,
      eicu_primary_assign = eicu_traj[, e_tcols, drop = FALSE],
      cfg = cfg
    )

    sum_obj$consort_trajectory_reconciliation <- recon_obj
    sum_obj$eicu_within_cohort_z_sensitivity <- wz_sens
    writeLines(jsonlite::toJSON(sum_obj, pretty = TRUE, auto_unbox = TRUE, null = "null"), con = lcmm_sum_path)

    lm_sens_path <- file.path(cfg$aggregates_dir, "landmark_and_sensitivity_summary.json")
    if (file.exists(lm_sens_path)) {
      lm_sens_obj <- tryCatch(jsonlite::fromJSON(lm_sens_path, simplifyVector = FALSE), error = function(e) list())
      lm_sens_obj$eicu_within_cohort_z_sensitivity <- wz_sens
      lm_sens_obj$updated_at_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
      writeLines(jsonlite::toJSON(lm_sens_obj, pretty = TRUE, auto_unbox = TRUE, null = "null"), con = lm_sens_path)
    }

    if (file.exists(diag_path)) {
      diag_obj <- jsonlite::fromJSON(diag_path, simplifyVector = FALSE)
      diag_obj$consort_trajectory_reconciliation <- recon_obj
      diag_obj$flushed_at_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
      writeLines(jsonlite::toJSON(diag_obj, pretty = TRUE, auto_unbox = TRUE, null = "null"), con = diag_path)
    }
    backfill_qc_summary_reconciliation(cfg$aggregates_dir, recon_obj)

    render_fig1_trajectories(traj_curve_df, tier_lbl, opt_k, cfg$aggregates_dir)
    cat(sprintf(
      "[Trajectory-Ladder] Refreshed plots & CONSORT reconciliation (mode=%s | MIMIC=%s->%s | eICU=%s->%s)\n",
      cfg$mode,
      as.character(recon_obj$mimic_iv$eligible_cohort_wide_n),
      as.character(recon_obj$mimic_iv$trajectory_evaluable_n),
      as.character(recon_obj$eicu_crd$eligible_cohort_wide_n),
      as.character(recon_obj$eicu_crd$trajectory_evaluable_n)
    ))
    return(invisible(NULL))
  }

  diag_env <- new.env(parent = emptyenv())
  diag_env$payload <- list(
    report_version = "2.1.0",
    generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    metadata = list(
      execution_mode = cfg$mode,
      seed = cfg$seed,
      n_starts = cfg$n_starts,
      gs_maxiter = cfg$gs_maxiter,
      maxiter = cfg$maxiter,
      requested_threads = cfg$threads,
      effective_threads = 1L,
      parallel_backend = "sequential",
      force_tier = cfg$force_tier
    ),
    privacy_guard = list(
      individual_rows_exported = FALSE,
      extrema_min_max_excluded = TRUE,
      small_cell_threshold = 10L
    ),
    variable_distributions = list(),
    frozen_preprocessing_parameters = list(),
    model_ladder_attempts = list(),
    final_selection = list(status = "IN_PROGRESS")
  )
  on.exit(flush_diagnostics_json(diag_env, diag_path), add = TRUE)

  # Initialize macOS-safe PSOCK cluster if `threads > 1` (graceful fallback if restricted)
  psock_cl <- NULL
  effective_threads <- 1L
  if (cfg$threads > 1L) {
    psock_cl <- tryCatch({
      cl_tmp <- parallel::makePSOCKcluster(cfg$threads)
      parallel::clusterEvalQ(cl_tmp, suppressPackageStartupMessages(library(lcmm)))
      cl_tmp
    }, error = function(e) {
      diag_env$payload$metadata$parallel_fallback_note <- conditionMessage(e)
      NULL
    })
    if (!is.null(psock_cl)) {
      effective_threads <- cfg$threads
      diag_env$payload$metadata$effective_threads <- effective_threads
      diag_env$payload$metadata$parallel_backend <- "PSOCK"
      on.exit(try(parallel::stopCluster(psock_cl), silent = TRUE), add = TRUE)
    } else {
      diag_env$payload$metadata$parallel_backend <- "sequential_fallback"
    }
  }

  tryCatch({
    proc_mode_dir <- file.path(cfg$processed_root, cfg$mode)
    mimic_wide <- read_pq(file.path(proc_mode_dir, "mimic", "cohort_wide.parquet")) %>%
      mutate(cohort_stay_id = as.numeric(cohort_stay_id))
    mimic_long_raw <- read_pq(file.path(proc_mode_dir, "mimic", "timeseries_72h_long.parquet"))
    mimic_cvp_raw <- read_pq(file.path(proc_mode_dir, "mimic", "cvp_subcohort_72h.parquet"))

    eicu_wide <- read_pq(file.path(proc_mode_dir, "eicu", "cohort_wide.parquet")) %>%
      mutate(cohort_stay_id = as.numeric(cohort_stay_id))
    eicu_long_raw <- read_pq(file.path(proc_mode_dir, "eicu", "timeseries_72h_long.parquet"))
    eicu_cvp_raw <- read_pq(file.path(proc_mode_dir, "eicu", "cvp_subcohort_72h.parquet"))

    # 1. Frozen MIMIC-IV stabilization preprocessing -> applied verbatim to eICU-CRD
    mimic_prep <- preprocess_longitudinal_panel(mimic_long_raw, frozen_params = NULL)
    frozen_params <- mimic_prep$frozen_params
    eicu_prep <- preprocess_longitudinal_panel(eicu_long_raw, frozen_params = frozen_params)

    diag_env$payload$cohort_window_counts <- list(
      mimic_iv = list(
        n_stays_masked = mask_small_cell(nrow(mimic_prep$id_map)),
        n_active_windows_masked = mask_small_cell(nrow(mimic_prep$data))
      ),
      eicu_crd = list(
        n_stays_masked = mask_small_cell(nrow(eicu_prep$id_map)),
        n_active_windows_masked = mask_small_cell(nrow(eicu_prep$data))
      )
    )
    diag_env$payload$variable_distributions <- list(
      mimic_iv_discovery = mimic_prep$dist_summary,
      eicu_crd_external_frozen = eicu_prep$dist_summary
    )
    diag_env$payload$frozen_preprocessing_parameters <- lapply(frozen_params, function(p) {
      list(
        transform_formula = p$transform_formula,
        winsor_p01 = round(p$winsor_p01, 6),
        winsor_p99 = round(p$winsor_p99, 6),
        post_winsor_mean = round(p$post_winsor_mean, 6),
        post_winsor_sd = round(p$post_winsor_sd, 6),
        severity_sign = p$severity_sign
      )
    })

    # 2. Execute 3-Tier Automatic Model Ladder
    attempts_log <- list()
    winning_tier <- NULL

    append_attempt_diag <- function(res) {
      attempts_log[[length(attempts_log) + 1L]] <<- list(
        tier_id = res$tier_id,
        engine = res$engine,
        outcomes_used = res$outcomes_used,
        baseline_k1 = res$baseline_k1,
        candidates = res$candidates_diag,
        tier_passed = res$tier_passed,
        selected_k_in_tier = res$selected_k,
        selection_rule = res$selection_rule,
        escalation_reason = res$escalation_reason
      )
      diag_env$payload$model_ladder_attempts <- attempts_log
    }

    # --- Tier 1: 4-Marker `lcmm::multlcmm` ---
    if (cfg$force_tier %in% c("auto", "1")) {
      res_t1 <- run_multlcmm_tier(
        prep_df = mimic_prep$data,
        tier_id = "Tier_1_multlcmm_4marker",
        outcome_cols = c("y_scr", "y_uo", "y_fb", "y_map"),
        cfg = cfg,
        psock_cl = psock_cl,
        effective_threads = effective_threads
      )
      append_attempt_diag(res_t1)
      if (isTRUE(res_t1$tier_passed)) winning_tier <- res_t1
    }

    # --- Tier 2: 3-Marker Renal Decongestion Core `lcmm::multlcmm` ---
    if (is.null(winning_tier) && (cfg$force_tier %in% c("auto", "2"))) {
      res_t2 <- run_multlcmm_tier(
        prep_df = mimic_prep$data,
        tier_id = "Tier_2_multlcmm_3marker_decongestion",
        outcome_cols = c("y_scr", "y_uo", "y_fb"),
        cfg = cfg,
        psock_cl = psock_cl,
        effective_threads = effective_threads
      )
      append_attempt_diag(res_t2)
      if (isTRUE(res_t2$tier_passed)) winning_tier <- res_t2
    }

    # --- Tier 3: 4-Marker FIML Group-Based Multi-Trajectory Model (`gbmt`) ---
    if (is.null(winning_tier) && (cfg$force_tier %in% c("auto", "3"))) {
      res_t3 <- run_gbmt_tier3(
        prep_df = mimic_prep$data,
        outcome_cols = c("y_scr", "y_uo", "y_fb", "y_map"),
        cfg = cfg
      )
      append_attempt_diag(res_t3)
      if (isTRUE(res_t3$tier_passed)) winning_tier <- res_t3
    }

    if (is.null(winning_tier)) {
      stop(sprintf(
        "Model Ladder exhausted (force_tier=%s) without an admissible trajectory model (conv==1 & min_class>=5%%). See %s.",
        cfg$force_tier, diag_path
      ))
    }

    optimal_k <- winning_tier$selected_k
    best_mod <- winning_tier$models[[as.character(optimal_k)]]
    map_role <- if (winning_tier$tier_id == "Tier_2_multlcmm_3marker_decongestion") {
      "covariate_in_competing_risk"
    } else {
      "trajectory_component"
    }

    # 3. Order Classes by Cardiorenal Severity & Assign Frozen External eICU-CRD Classes
    perm <- build_severity_permutation(
      fit_df = winning_tier$fit_df,
      id_map = winning_tier$id_map,
      pprob = best_mod$pprob,
      k = optimal_k,
      outcome_cols = winning_tier$outcomes_used
    )
    mimic_assign <- format_posterior_assignments(best_mod$pprob, winning_tier$id_map, perm, optimal_k)

    # Filter eICU rows to active outcomes of the winning tier & re-index continuously for prediction
    eicu_has_obs <- rowSums(!is.na(eicu_prep$data[, winning_tier$outcomes_used, drop = FALSE])) > 0L
    eicu_eval_df <- eicu_prep$data[eicu_has_obs, , drop = FALSE]
    eicu_ids <- sort(unique(eicu_eval_df$cohort_stay_id))
    eicu_eval_df$subj_int <- match(eicu_eval_df$cohort_stay_id, eicu_ids)
    eicu_eval_map <- data.frame(subj_int = seq_along(eicu_ids), cohort_stay_id = eicu_ids)

    eicu_pred_pprob <- if (winning_tier$engine == "lcmm::multlcmm") {
      as.data.frame(lcmm::predictClass(model = best_mod, newdata = eicu_eval_df))
    } else {
      predict_gbmt_fiml(gbmt_mod = best_mod, newdata = eicu_eval_df)
    }
    eicu_assign <- format_posterior_assignments(eicu_pred_pprob, eicu_eval_map, perm, optimal_k)

    prob_cols_ordered <- paste0("traj_prob_c", seq_len(optimal_k))
    eicu_entropy <- round(compute_relative_entropy(as.matrix(eicu_assign[, prob_cols_ordered, drop = FALSE])), 4)

    mimic_wide_out <- mimic_wide %>% inner_join(mimic_assign, by = "cohort_stay_id")
    eicu_wide_out <- eicu_wide %>% inner_join(eicu_assign, by = "cohort_stay_id")

    write_pq(mimic_wide_out, file.path(proc_mode_dir, "mimic", "cohort_with_traj.parquet"))
    write_pq(eicu_wide_out, file.path(proc_mode_dir, "eicu", "cohort_with_traj.parquet"))

    # 4. Export Sanitized Aggregate Tables & Plots
    fit_table <- candidates_to_selection_df(winning_tier, optimal_k)
    write.csv(fit_table, file = file.path(cfg$aggregates_dir, "lcmm_model_selection.csv"), row.names = FALSE)

    traj_curve_df <- bind_rows(
      summarise_clinical_curves(mimic_prep$data, mimic_assign, "MIMIC-IV (Discovery)"),
      summarise_clinical_curves(eicu_prep$data, eicu_assign, "eICU-CRD (190 Qualified Hospitals)")
    ) %>%
      mutate(across(where(is.numeric), ~ round(.x, 4)))
    write.csv(traj_curve_df, file = file.path(cfg$aggregates_dir, "lcmm_trajectory_curves_summary.csv"), row.names = FALSE)

    rpp_val_df <- bind_rows(
      build_cvp_rpp_validation(mimic_cvp_raw, mimic_assign, "MIMIC-IV (CVP Subcohort)"),
      build_cvp_rpp_validation(eicu_cvp_raw, eicu_assign, "eICU-CRD (CVP Subcohort)")
    )
    write.csv(rpp_val_df, file = file.path(cfg$aggregates_dir, "cvp_rpp_subcohort_validation.csv"), row.names = FALSE)

    summarise_dist <- function(df_sub) {
      tot <- nrow(df_sub)
      df_sub %>%
        group_by(traj_class, traj_label) %>%
        summarise(
          n_raw = n(),
          pct = round(100.0 * n() / max(1L, tot), 2),
          mean_posterior_prob = round(mean(traj_posterior_max), 4),
          .groups = "drop"
        ) %>%
        mutate(n_masked = mask_small_cell(n_raw)) %>%
        select(traj_class, traj_label, n_masked, pct, mean_posterior_prob)
    }

    disc_ent <- fit_table$entropy[fit_table$n_classes == optimal_k]
    disc_bic <- fit_table$BIC[fit_table$n_classes == optimal_k]

    recon_obj <- build_consort_trajectory_reconciliation(
      nrow(mimic_wide), nrow(mimic_wide_out), nrow(eicu_wide), nrow(eicu_wide_out)
    )
    diag_env$payload$consort_trajectory_reconciliation <- recon_obj
    backfill_qc_summary_reconciliation(cfg$aggregates_dir, recon_obj)

    wz_sens_main <- run_eicu_within_cohort_z_sensitivity(
      engine = winning_tier$engine,
      outcome_cols = winning_tier$outcomes_used,
      optimal_k = optimal_k,
      best_mod = best_mod,
      frozen_coefs = NULL,
      frozen_gbmt_state = NULL,
      mimic_prep_df = mimic_prep$data,
      eicu_wide = eicu_wide,
      eicu_long_raw = eicu_long_raw,
      eicu_primary_assign = eicu_assign,
      cfg = cfg
    )

    gbmt_state_payload <- if (winning_tier$engine == "gbmt_fiml_multitrajectory") {
      list(
        pis = round(as.numeric(best_mod$pis), 6),
        betas_flat = round(as.numeric(best_mod$betas), 6),
        sigmas2_flat = round(as.numeric(best_mod$sigmas2), 6)
      )
    } else {
      NULL
    }

    frozen_payload <- list(
      execution_mode = cfg$mode,
      seed = cfg$seed,
      selected_tier = winning_tier$tier_id,
      selected_engine = winning_tier$engine,
      primary_trajectory_variables = winning_tier$outcomes_used,
      map_role = map_role,
      optimal_k = optimal_k,
      selection_rule = winning_tier$selection_rule,
      discovery_bic = disc_bic,
      discovery_entropy = disc_ent,
      external_validation_entropy = eicu_entropy,
      consort_trajectory_reconciliation = recon_obj,
      frozen_standardization = diag_env$payload$frozen_preprocessing_parameters,
      frozen_model_coefficients = as.list(round(best_mod$best, 6)),
      frozen_gbmt_state = gbmt_state_payload,
      eicu_within_cohort_z_sensitivity = wz_sens_main,
      class_distribution = list(
        mimic_iv_primary = summarise_dist(mimic_wide_out),
        mimic_iv_iv_diuretic_subgroup = summarise_dist(mimic_wide_out %>% filter(iv_loop_diuretic_72h_flag == 1)),
        eicu_crd_190hosp_primary = summarise_dist(eicu_wide_out),
        eicu_crd_142hosp_high_completeness = summarise_dist(eicu_wide_out %>% filter(eicu_high_completeness_hosp == 1)),
        eicu_crd_iv_diuretic_subgroup = summarise_dist(eicu_wide_out %>% filter(iv_loop_diuretic_72h_flag == 1))
      )
    )
    writeLines(
      jsonlite::toJSON(frozen_payload, pretty = TRUE, auto_unbox = TRUE, null = "null"),
      con = file.path(cfg$aggregates_dir, "lcmm_summary.json")
    )

    # 5. Sensitivity Analysis: Exclude 0-72h Early CRRT & Re-verify Trajectory / Class 3 Stability
    no_early_crrt_sens <- run_no_early_crrt_sensitivity(
      winning_tier = winning_tier,
      best_mod = best_mod,
      optimal_k = optimal_k,
      mimic_wide = mimic_wide,
      mimic_prep = mimic_prep,
      mimic_assign = mimic_assign,
      eicu_wide = eicu_wide,
      eicu_prep = eicu_prep,
      eicu_assign = eicu_assign,
      cfg = cfg,
      effective_threads = effective_threads
    )

    lm_sens_path <- file.path(cfg$aggregates_dir, "landmark_and_sensitivity_summary.json")
    lm_sens_payload <- if (file.exists(lm_sens_path)) {
      tryCatch(jsonlite::fromJSON(lm_sens_path, simplifyVector = FALSE), error = function(e) list())
    } else {
      list()
    }
    lm_sens_payload$report_version <- "2.3.0"
    lm_sens_payload$execution_mode <- cfg$mode
    lm_sens_payload$updated_at_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    lm_sens_payload$privacy_guard <- list(
      individual_rows_exported = FALSE,
      extrema_min_max_excluded = TRUE,
      small_cell_threshold = 10L
    )
    lm_sens_payload$no_early_crrt_trajectory_sensitivity <- no_early_crrt_sens
    lm_sens_payload$eicu_within_cohort_z_sensitivity <- wz_sens_main
    writeLines(
      jsonlite::toJSON(lm_sens_payload, pretty = TRUE, auto_unbox = TRUE, null = "null"),
      con = lm_sens_path
    )

    diag_env$payload$final_selection <- list(
      status = "SUCCESS",
      selected_tier = winning_tier$tier_id,
      selected_engine = winning_tier$engine,
      optimal_k = optimal_k,
      selection_rule = winning_tier$selection_rule,
      map_role = map_role,
      discovery_bic = disc_bic,
      discovery_entropy = disc_ent,
      external_validation_entropy = eicu_entropy
    )

    render_fig1_trajectories(traj_curve_df, winning_tier$tier_id, optimal_k, cfg$aggregates_dir)

    cat(sprintf(
      "[Trajectory-Ladder] Completed mode=%s | Tier=%s | Optimal_K=%d | MIMIC_BIC=%.2f | MIMIC_Entropy=%.4f | eICU_Entropy=%.4f\n",
      cfg$mode, winning_tier$tier_id, optimal_k, disc_bic, disc_ent, eicu_entropy
    ))
  }, error = function(e) {
    diag_env$payload$final_selection <- list(
      status = "FAILED",
      error_message = conditionMessage(e)
    )
    flush_diagnostics_json(diag_env, diag_path)
    stop(e)
  })
}

main()
