#!/usr/bin/env Rscript
# ==============================================================================
# Export (persist) the frozen MIMIC-IV early 0-24h / 0-48h Class 3 classifiers and the frozen
# 48h-landmark benchmark models for zero-refit CSICU external transfer.
# Script: src/r/csicu/export_frozen_mimic_early_models.R
#
# WHY: `03b_incremental_value_and_bridge.R` trained these models in-session and persisted only the
# Youden thresholds (`frozen_early_class3_thresholds`). This script re-executes the *identical*
# deterministic training code path (same functions sourced verbatim from 03b, same seeds, same
# fold assignment, same `grf::probability_forest` seed) on the MIMIC-IV discovery cohort and
# persists:
#   * models/frozen/<mode>/mimic_early_class3_models.rds          (PRIVATE: grf forests embed the
#       MIMIC-IV training matrix -> PhysioNet DUA protected, git-ignored, never share)
#   * models/frozen/<mode>/mimic_early_class3_models_manifest.json (aggregate-only: GLM / Fine-Gray
#       coefficients, imputation medians, thresholds, reproducibility check vs published eICU AUROC)
#
# RUN (real data, by the investigator only, after reviewing the diff):
#   .r-env/bin/Rscript src/r/csicu/export_frozen_mimic_early_models.R --mode real
# Use the same --seed/--threads/--num-trees as the original 03b run (defaults = 03b defaults).
# ==============================================================================

suppressPackageStartupMessages({
  library(survival); library(cmprsk); library(grf); library(dplyr); library(jsonlite)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f[1])) else getwd()
}
SCRIPT_DIR <- get_script_dir()
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, "..", "..", ".."))
source(file.path(SCRIPT_DIR, "csicu_helpers.R"))

source_functions_only(
  file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"),
  keep = c("mask_small_cell", "calc_auroc", "calc_auprc", "extract_early_window_features",
           "find_youden_threshold", "prepare_48h_landmark_features")
)
install_r_print_guard()

parse_args <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  cfg <- list(mode = "mock", processed_root = file.path(REPO_ROOT, "data", "processed"),
              reference_dir = file.path(REPO_ROOT, "outputs", "aggregates"), out_dir = NULL,
              seed = 20261127L, threads = 1L, num_trees = 1000L)
  i <- 1L
  while (i <= length(a)) {
    k <- a[i]; v <- if (i < length(a)) a[i + 1L] else ""
    if (k == "--mode") cfg$mode <- v
    else if (k == "--processed-root") cfg$processed_root <- v
    else if (k == "--reference-dir") cfg$reference_dir <- v
    else if (k == "--out-dir") cfg$out_dir <- v
    else if (k == "--seed") cfg$seed <- as.integer(v)
    else if (k == "--threads") cfg$threads <- max(1L, as.integer(v))
    else if (k == "--num-trees") cfg$num_trees <- max(200L, as.integer(v))
    else stop(sprintf("Unknown argument: %s", k))
    i <- i + 2L
  }
  if (!(cfg$mode %in% c("mock", "real"))) stop("--mode must be mock or real")
  if (is.null(cfg$out_dir)) cfg$out_dir <- file.path(REPO_ROOT, "models", "frozen", cfg$mode)
  cfg
}

main <- function() {
  cfg <- parse_args()
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  pm <- file.path(cfg$processed_root, cfg$mode)
  m_traj <- read_pq_any(file.path(pm, "mimic", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  m_ts <- read_pq_any(file.path(pm, "mimic", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_traj <- read_pq_any(file.path(pm, "eicu", "cohort_with_traj.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))
  e_ts <- read_pq_any(file.path(pm, "eicu", "timeseries_72h_long.parquet")) %>% mutate(cohort_stay_id = as.numeric(cohort_stay_id))

  windows <- list(); manifest_windows <- list(); repro <- list()
  stay_m <- list()
  # ---- Identical code path to 03b::run_early_class3_prediction (training part) -----------------
  for (w_spec in list(
    list(max_w = 1L, lbl = "Early_0_24h", short = "24h", seed_off = 100L),
    list(max_w = 3L, lbl = "Early_0_48h", short = "48h", seed_off = 200L)
  )) {
    mp <- extract_early_window_features(m_traj, m_ts, w_spec$max_w, NULL)
    ep <- extract_early_window_features(e_traj, e_ts, w_spec$max_w, mp$frozen_meds)
    dm <- mp$data; de <- ep$data
    fcols <- setdiff(names(dm), c("cohort_stay_id", "y_class3"))
    fcols <- fcols[vapply(fcols, function(c) sd(dm[[c]], na.rm = TRUE) > 1e-7, logical(1))]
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
    set.seed(cfg$seed + w_spec$seed_off + 5L)
    pf <- grf::probability_forest(
      X = as.matrix(dm[, fcols, drop = FALSE]), Y = factor(dm$y_class3, levels = c(0L, 1L)),
      num.trees = cfg$num_trees, num.threads = cfg$threads, seed = cfg$seed + w_spec$seed_off + 5L
    )
    oob_pf <- as.numeric(predict(pf)$predictions[, "1"])
    ext_pf <- as.numeric(predict(pf, newdata = as.matrix(de[, fcols, drop = FALSE]))$predictions[, "1"])
    yd_m <- find_youden_threshold(dm$y_class3, oob_pf)

    glm_coef <- coef(fit_full_glm)
    glm_coef[!is.finite(glm_coef)] <- 0.0
    windows[[w_spec$short]] <- list(
      label = w_spec$lbl, max_window_idx = w_spec$max_w, feature_columns = fcols,
      glm_coefficients = as.list(glm_coef), frozen_meds = mp$frozen_meds,
      youden_threshold_grf = as.numeric(yd_m$th), forest = pf
    )
    manifest_windows[[w_spec$short]] <- list(
      label = w_spec$lbl, max_window_idx = w_spec$max_w, feature_columns = fcols,
      glm_coefficients = as.list(round(glm_coef, 8)), frozen_imputation_medians = mp$frozen_meds,
      youden_threshold_grf = round(as.numeric(yd_m$th), 6),
      grf_num_trees = cfg$num_trees, grf_seed = cfg$seed + w_spec$seed_off + 5L,
      mimic_training_n_masked = mask_small_cell(nrow(dm)),
      mimic_oob_auroc_grf = round(calc_auroc(dm$y_class3, oob_pf), 4),
      mimic_oof_auroc_glm = round(calc_auroc(dm$y_class3, oof_glm), 4)
    )
    repro[[w_spec$short]] <- list(
      eicu_auroc_glm_recomputed = round(calc_auroc(de$y_class3, ext_glm), 4),
      eicu_auroc_grf_recomputed = round(calc_auroc(de$y_class3, ext_pf), 4)
    )
    stay_m[[w_spec$short]] <- data.frame(cohort_stay_id = dm$cohort_stay_id, p_rf = oob_pf)
  }

  # ---- Frozen 48h-landmark benchmark models (identical to 03b::run_48h_landmark_clinical_evaluation)
  m_pred_wide <- stay_m[["24h"]] %>% rename(p_class3_24h = p_rf) %>%
    inner_join(stay_m[["48h"]] %>% rename(p_class3_48h = p_rf), by = "cohort_stay_id")
  m_p48 <- prepare_48h_landmark_features(m_traj, m_ts, m_pred_wide, NULL)
  dm <- m_p48$data
  clin48_vars <- c("age_10", "male", "ckd", "sofa48", "kdigo48", "log_scr48_last", "delta_scr48", "log1p_uo48", "asinh_fb48")
  clin48_vars <- clin48_vars[vapply(clin48_vars, function(v) sd(dm[[v]], na.rm = TRUE) > 1e-7, logical(1))]
  kdigo_only_vars <- if (sd(dm$kdigo48, na.rm = TRUE) > 1e-7) c("kdigo48") else clin48_vars[1L]

  cif0_at <- function(fg_mod, p, tau = 624.0) {
    pr0 <- predict(fg_mod, cov1 = rep(0.0, p))
    idx_h <- max(1L, which(pr0[, 1] <= tau))
    min(max(pr0[idx_h, 2], 1e-4), 0.999)
  }
  lm48 <- list()
  for (comp in list(list(id = "vs_48h_KDIGO_Stage_Alone", rv = kdigo_only_vars),
                    list(id = "vs_48h_Multivariable_Clinical_Benchmark", rv = clin48_vars))) {
    ev <- c(comp$rv, "logit_p_c3_48h")
    Xm0 <- as.matrix(dm[, comp$rv, drop = FALSE]); Xm1 <- as.matrix(dm[, ev, drop = FALSE])
    fg0 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_48, dm$fg_crrt_status_48, Xm0, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    fg1 <- tryCatch(cmprsk::crr(dm$fg_crrt_time_48, dm$fg_crrt_status_48, Xm1, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    g0 <- suppressWarnings(glm(as.formula(paste("y_make28 ~", paste(comp$rv, collapse = " + "))), family = binomial(), data = dm))
    g1 <- suppressWarnings(glm(as.formula(paste("y_make28 ~", paste(ev, collapse = " + "))), family = binomial(), data = dm))
    ok_fg <- !is.null(fg0) && !is.null(fg1) && isTRUE(fg0$converged) && isTRUE(fg1$converged)
    cg0 <- coef(g0); cg0[!is.finite(cg0)] <- 0.0
    cg1 <- coef(g1); cg1[!is.finite(cg1)] <- 0.0
    lm48[[comp$id]] <- list(
      reference_vars = comp$rv, enhanced_vars = ev,
      crrt_finegray_converged = ok_fg,
      crrt_fg_coef_ref = if (ok_fg) setNames(as.list(as.numeric(fg0$coef)), comp$rv) else NULL,
      crrt_fg_coef_enh = if (ok_fg) setNames(as.list(as.numeric(fg1$coef)), ev) else NULL,
      crrt_fg_baseline_cif624_ref = if (ok_fg) cif0_at(fg0, ncol(Xm0)) else NULL,
      crrt_fg_baseline_cif624_enh = if (ok_fg) cif0_at(fg1, ncol(Xm1)) else NULL,
      make28_glm_coef_ref = as.list(cg0), make28_glm_coef_enh = as.list(cg1)
    )
  }

  # ---- Reproducibility check against the published (aggregate) eICU frozen-transfer AUROC -------
  ref_csv <- file.path(cfg$reference_dir, "early_24h_48h_class3_prediction.csv")
  repro_status <- "NOT_CHECKED_MOCK_MODE"
  if (cfg$mode == "real" && file.exists(ref_csv)) {
    ref <- read.csv(ref_csv, stringsAsFactors = FALSE)
    diffs <- c()
    for (sh in names(repro)) {
      lbl <- windows[[sh]]$label
      for (clf in c("Logistic_Regression", "Probability_Forest_GRF")) {
        r <- ref[ref$feature_window == lbl & ref$classifier == clf & grepl("^eICU", ref$cohort), , drop = FALSE]
        if (nrow(r) == 1L) {
          rec <- if (clf == "Logistic_Regression") repro[[sh]]$eicu_auroc_glm_recomputed else repro[[sh]]$eicu_auroc_grf_recomputed
          repro[[sh]][[paste0("eicu_auroc_", clf, "_published")]] <- r$auroc
          diffs <- c(diffs, abs(rec - r$auroc))
        }
      }
    }
    repro_status <- if (length(diffs) && max(diffs) <= 0.002) "REPRODUCED_WITHIN_0.002_AUROC" else "REPRODUCIBILITY_MISMATCH_CHECK_SEED_THREADS_NUMTREES"
  }

  rds_path <- file.path(cfg$out_dir, "mimic_early_class3_models.rds")
  meta <- list(
    execution_mode = cfg$mode, generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    seed = cfg$seed, threads = cfg$threads, num_trees = cfg$num_trees,
    grf_version = as.character(utils::packageVersion("grf")), r_version = R.version.string,
    top_class_frozen = as.integer(windows[["24h"]]$frozen_meds$top_cls)
  )
  saveRDS(list(meta = meta, windows = windows, landmark48 = list(frozen_meds = m_p48$frozen_meds,
    clin48_vars = clin48_vars, kdigo_only_vars = kdigo_only_vars, models = lm48)), rds_path)

  manifest <- list(
    meta = meta,
    privacy_note = paste0("The .rds embeds grf forests that store the MIMIC-IV training matrix (PhysioNet DUA protected): ",
                          "keep local, git-ignored, never share. This manifest contains aggregate coefficients only."),
    rds_sha256 = sha256_of_file(rds_path),
    early_classifiers = manifest_windows,
    landmark48_frozen_imputation_medians = m_p48$frozen_meds,
    landmark48_models = lm48,
    reproducibility_vs_published_eicu = list(status = repro_status, detail = repro)
  )
  writeLines(toJSON(manifest, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null", digits = 10),
             file.path(cfg$out_dir, "mimic_early_class3_models_manifest.json"))
  cat(sprintf("[CSICU-FrozenExport] mode=%s | top_class=%d | reproducibility=%s | out=%s\n",
              cfg$mode, meta$top_class_frozen, repro_status, cfg$out_dir))
}

main()
