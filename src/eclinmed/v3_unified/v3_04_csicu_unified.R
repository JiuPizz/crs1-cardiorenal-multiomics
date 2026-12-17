#!/usr/bin/env Rscript
# ==============================================================================
# v3_04_csicu_unified.R
# Helper for Script 4 (run_csicu_v3_unified.py) — Renji CSICU Unified Final Audit:
#   1. Embeds preprocessing branch trigger audit & 12-case exclusion breakdown.
#   2. 72h within-KDIGO-stage (0/1/2/3) x Trajectory Class (1/2/3) descriptive
#      cross-table (both strictly 0-72h derived KDIGO and 7d adjudicated KDIGO).
#   3. Fixed-Winsorization (MIMIC [P01, P99] locked) scaling-drift counterfactual
#      (Frozen vs Renji-mean-only vs Renji-SD-only vs Renji-mean+SD) + exact
#      Added-by-Local-Z 72h landmark CRRT numerator/denominator vs full-group death.
#   4. Common-sample 1/2/3/4-marker ablation (strict mode-matched load of v3_02 RDS).
#   5. Class 2 paired first-to-last pre-CRRT SCr change (same paired patients + Wilcoxon).
#   6. Aligned Renji 0-48h SCr slope (computed identically from 4 observed 0-48h
#      windows + baseline_scr_mgdl) & 6-strategy strict-zero-leakage 48h landmark
#      validation (strict mode-matched load of v3_03 RDS: harmonized_3cohort &
#      primary_icd_free) + 1,000-rep percentile boot + 200-draw tie-broken 100/150
#      alert workload + full 3-class baseline & outcome summary table.
#
# Strict privacy: surrogate IDs only; zero IDs, timestamps, or extrema in output.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(sandwich)
  library(grf)
  library(mvtnorm)
  library(parallel)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
  library(nanoparquet)
})

T0_START <- proc.time()[["elapsed"]]
log_ts <- function(msg) {
  cat(sprintf("[%s] [v3_04-R] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg))
  flush.console()
}

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

CFG <- list(
  in_dir       = get_arg("--in-dir"),
  out_json     = get_arg("--out-json"),
  mode         = tolower(get_arg("--mode", "mock")),
  lcmm_summary = get_arg("--lcmm-summary"),
  ablation_rds = get_arg("--ablation-rds"),
  strict48_rds = get_arg("--strict48-rds"),
  n_boot       = as.integer(get_arg("--n-boot", "40")),
  cores        = max(1L, as.integer(get_arg("--cores", "2"))),
  mask_small   = identical(tolower(get_arg("--mask-small-cells", "false")), "true")
)
SEED <- 20261216L
set.seed(SEED)
CONT_FLOOR <- if (CFG$mask_small) 10L else 5L
SMALL_THR  <- 10L
TIE_DRAWS  <- 200L

source("src/r/csicu/csicu_helpers.R")
source_functions_only(
  "src/r/01_trajectory_lcmm.R",
  keep = c("compute_relative_entropy", "preprocess_longitudinal_panel", "format_posterior_assignments",
           "compute_cohen_kappas", "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)
source_functions_only(
  "src/r/03b_incremental_value_and_bridge.R",
  keep = c("calc_auroc", "calc_auprc", "calc_uno_fg_ipcw_cindex", "calc_harrell_cindex", "calc_cnri_idi")
)
install_r_print_guard()

mask_cell <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (CFG$mask_small && n > 0L && n < SMALL_THR) "<10" else n
}
pct_fmt <- function(k, d) {
  k <- as.integer(k); d <- as.integer(d)
  if (is.na(d) || d <= 0L) return(NULL)
  if (CFG$mask_small && k > 0L && k < SMALL_THR) return(NULL)
  round(100.0 * k / d, 2)
}
fmt_n_pct <- function(k, d) {
  k <- as.integer(k); d <- as.integer(d)
  if (is.na(d) || d <= 0L) return("0 (0.0%)")
  if (CFG$mask_small && k > 0L && k < SMALL_THR) return("<10 (masked)")
  sprintf("%d (%.1f%%)", k, 100.0 * k / d)
}
med_iqr_obj <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < CONT_FLOOR) return(list(n_masked = mask_cell(n), median = NULL, q25 = NULL, q75 = NULL, formatted = sprintf("Suppressed (<%d)", CONT_FLOOR)))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  fmt <- paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]")
  list(n_masked = mask_cell(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits),
       formatted = sprintf(fmt, qs[2], qs[1], qs[3]))
}
kw_p <- function(val, grp) {
  ok <- is.finite(val) & !is.na(grp)
  if (sum(ok) < 6L || length(unique(grp[ok])) < 2L) return(NULL)
  tryCatch(signif(kruskal.test(val[ok] ~ factor(grp[ok]))$p.value, 4), error = function(e) NULL)
}
wilcox_p <- function(x1, x2) {
  x1 <- x1[is.finite(x1)]; x2 <- x2[is.finite(x2)]
  if (length(x1) < 3L || length(x2) < 3L) return(NULL)
  tryCatch(signif(suppressWarnings(wilcox.test(x1, x2))$p.value, 4), error = function(e) NULL)
}
fisher_p_all <- function(bin, grp) {
  ok <- !is.na(bin) & !is.na(grp)
  if (sum(ok) < 6L) return(NULL)
  tab <- table(factor(grp[ok]), factor(bin[ok], levels = c(0, 1)))
  if (nrow(tab) < 2L || ncol(tab) < 2L) return(NULL)
  tryCatch(signif(fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value, 4), error = function(e) NULL)
}
fisher_p2 <- function(b1, b2) {
  b1 <- b1[!is.na(b1)]; b2 <- b2[!is.na(b2)]
  if (length(b1) < 2L || length(b2) < 2L) return(NULL)
  m <- matrix(c(sum(b1 == 1), sum(b1 == 0), sum(b2 == 1), sum(b2 == 0)), nrow = 2, byrow = TRUE)
  tryCatch(signif(fisher.test(m)$p.value, 4), error = function(e) NULL)
}

# --- Load surrogate-ID inputs & strictly mode-matched frozen RDS bundles ---
cohort <- as.data.frame(nanoparquet::read_parquet(file.path(CFG$in_dir, "cohort.parquet")))
long   <- as.data.frame(nanoparquet::read_parquet(file.path(CFG$in_dir, "long.parquet")))
prep_audit <- fromJSON(file.path(CFG$in_dir, "preprocess_audit.json"), simplifyVector = FALSE)
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

AB <- readRDS(CFG$ablation_rds)
S48 <- readRDS(CFG$strict48_rds)
if (!identical(AB$meta$execution_mode, CFG$mode)) stop("Mode mismatch in v3_ablation_models.rds; refusing silent fallback.")
if (!identical(S48$meta$execution_mode, CFG$mode)) stop("Mode mismatch in v3_strict48_models.rds; refusing silent fallback.")

frozen <- fromJSON(CFG$lcmm_summary, simplifyVector = FALSE)
OUTCOMES4 <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN4 <- as.numeric(unlist(frozen$frozen_model_coefficients))
FROZEN_STD4 <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
       severity_sign = as.numeric(p$severity_sign))
})

# --- Generic posterior scorers (M>=2 multlcmm and 1-marker hlme) ---
derive_perm_k3 <- function(b) {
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

closed_form_posterior_1m <- function(dat, hp, outcome_col) {
  ids <- sort(unique(dat$subj_int))
  tau2 <- if (!is.null(hp$tau2)) hp$tau2 else hp$tau^2
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    ok <- !is.na(di[[outcome_col]])
    y <- di[[outcome_col]][ok]; tt <- di$time_12h[ok]
    n_i <- length(y)
    V <- matrix(tau2, n_i, n_i) + diag(hp$sigma^2, nrow = n_i)
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(y, hp$beta[g, 1] + hp$beta[g, 2] * tt + hp$beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(hp$pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

score_panel_with_params <- function(long_m, b, outcome_cols, params, perm, model_type = "multlcmm", hlme_params = NULL) {
  prep <- preprocess_longitudinal_panel(long_m, frozen_params = params)
  dat <- prep$data
  has_o <- rowSums(!is.na(dat[, outcome_cols, drop = FALSE])) > 0L
  dat <- dat[has_o, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  if (identical(model_type, "hlme_1marker")) {
    pp <- closed_form_posterior_1m(dat, hlme_params, outcome_cols[1L])
  } else {
    pp <- closed_form_posterior_m(dat, b, outcome_cols)
  }
  format_posterior_assignments(pp, id_map, perm, 3L)
}

long_m <- long %>% transmute(
  cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
  scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg
)
PERM4 <- derive_perm_k3(B_FROZEN4)
assign4 <- score_panel_with_params(long_m, B_FROZEN4, OUTCOMES4, FROZEN_STD4, PERM4)

pat_hemo <- long %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  map_med = if (any(is.finite(map_mmhg))) median(map_mmhg, na.rm = TRUE) else NA_real_,
  vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
  fb_72h = if (any(is.finite(net_fb_ml_12h))) sum(net_fb_ml_12h, na.rm = TRUE) else NA_real_,
  uo_72h = if (any(is.finite(urine_ml_12h))) sum(urine_ml_12h, na.rm = TRUE) else NA_real_,
  cvp_gt12_pct = if (any(is.finite(cvp_mmhg))) 100.0 * mean(cvp_mmhg > 12.0, na.rm = TRUE) else NA_real_,
  rpp_lt60_pct = if (any(is.finite(rpp_mmhg))) 100.0 * mean(rpp_mmhg < 60.0, na.rm = TRUE) else NA_real_,
  .groups = "drop"
)

# Derive strictly 0-72h KDIGO stage from 6 observed 12h windows + baseline SCr + CRRT <=72h
kdigo72_calc <- long %>%
  inner_join(cohort %>% select(cohort_stay_id, baseline_scr_mgdl, crrt_any, crrt_onset_hr, kdigo_stage_48h), by = "cohort_stay_id") %>%
  arrange(cohort_stay_id, window_idx) %>%
  group_by(cohort_stay_id) %>%
  summarise(
    scr_stg72 = {
      b <- first(baseline_scr_mgdl)
      s <- scr_mgdl
      if (!is.finite(b) || b <= 0 || !any(is.finite(s))) 0L else {
        pk <- max(s, na.rm = TRUE)
        # 48h rise >= 0.3 across any window pair separated by <= 4 windows (48h)
        rise48 <- FALSE
        for (i in seq_along(s)) {
          if (!is.finite(s[i])) next
          prev_vals <- c(b, s[seq_len(i - 1L)][which((window_idx[i] - window_idx[seq_len(i - 1L)]) <= 4L)])
          prev_vals <- prev_vals[is.finite(prev_vals)]
          if (length(prev_vals) && (s[i] - min(prev_vals)) >= 0.3) rise48 <- TRUE
        }
        if (pk / b >= 3.0 || (pk >= 4.0 && (rise48 || pk / b >= 1.5))) 3L
        else if (pk / b >= 2.0) 2L
        else if (pk / b >= 1.5 || rise48) 1L else 0L
      }
    },
    uo_stg72 = {
      u <- uo_ml_kg_h
      if (!any(is.finite(u))) 0L else {
        # 12h window UO rate: <0.05 (anuria 12h) or 2 consecutive windows <0.3 (24h) -> Stage 3; <0.5 for 12h -> Stage 2
        s3_anuria <- any(is.finite(u) & u < 0.05)
        s3_24h <- FALSE
        if (length(u) >= 2L) {
          for (i in 2:length(u)) if (is.finite(u[i - 1L]) && is.finite(u[i]) && ((u[i - 1L] + u[i]) / 2.0) < 0.3) s3_24h <- TRUE
        }
        s2_12h <- any(is.finite(u) & u < 0.5)
        if (s3_anuria || s3_24h) 3L else if (s2_12h) 2L else 0L
      }
    },
    crrt_stg72 = if (first(crrt_any) == 1 && is.finite(first(crrt_onset_hr)) && first(crrt_onset_hr) <= 72.0) 3L else 0L,
    kd48_adj = ifelse(is.finite(first(kdigo_stage_48h)), as.integer(first(kdigo_stage_48h)), 0L),
    .groups = "drop"
  ) %>%
  mutate(kdigo_stage_72h_derived = pmax(scr_stg72, uo_stg72, crrt_stg72, kd48_adj))

df <- cohort %>%
  left_join(pat_hemo, by = "cohort_stay_id") %>%
  left_join(kdigo72_calc %>% select(cohort_stay_id, kdigo_stage_72h_derived), by = "cohort_stay_id") %>%
  inner_join(assign4 %>% select(cohort_stay_id, traj_class, traj_prob_c1, traj_prob_c2, traj_prob_c3), by = "cohort_stay_id")

# Helper: build 72h landmark dual-competing table
build_lm72_fg <- function(d_in, cls_vec) {
  d <- d_in; d$cls_use <- as.integer(cls_vec)
  d <- d[d$landmark_72h_alive_crrt_free == 1 & !is.na(d$cls_use), , drop = FALSE]
  t_crrt <- ifelse(d$post_72h_new_crrt == 1 & is.finite(d$crrt_onset_hr), as.numeric(d$crrt_onset_hr), NA_real_)
  t_dth  <- ifelse(d$death_28d == 1 & is.finite(d$outcome_time_hr), as.numeric(d$outcome_time_hr), NA_real_)
  t_out  <- ifelse(is.finite(d$outcome_time_hr) & d$outcome_time_hr > 72, as.numeric(d$outcome_time_hr), 672.0)
  k1 <- is.finite(t_crrt) & t_crrt > 72 & t_crrt <= 672
  k2 <- is.finite(t_dth) & t_dth > 72 & t_dth <= 672
  k3 <- !k2 & is.finite(t_out) & t_out > 72 & t_out <= 672
  t1 <- ifelse(k1, t_crrt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_out, Inf)
  tev_dual <- pmin(t1, t2, t3, 672.0)
  d$st_dual <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
  d$tm_dual <- pmax(0.05, tev_dual - 72.0)
  d$age_10 <- (d$age_yr - 65) / 10
  d$sofa0 <- ifelse(is.finite(d$non_renal_sofa), d$non_renal_sofa, median(d$non_renal_sofa, na.rm = TRUE))
  d
}

fit_fg_pars <- function(lm_d) {
  if (nrow(lm_d) < 20L || sum(lm_d$st_dual == 1L) < 3L) return(list(n_masked = mask_cell(nrow(lm_d)), events_masked = mask_cell(sum(lm_d$st_dual == 1L)), note = "insufficient_events"))
  X <- cbind(c2 = as.numeric(lm_d$cls_use == 2L), c3 = as.numeric(lm_d$cls_use == 3L), age_10 = lm_d$age_10, sofa0 = lm_d$sofa0)
  f <- tryCatch(cmprsk::crr(lm_d$tm_dual, lm_d$st_dual, X, failcode = 1, cencode = 0), error = function(e) NULL)
  if (is.null(f) || !("c3" %in% names(f$coef)) || !is.finite(f$coef["c3"])) return(list(note = "crr_failed"))
  idx <- match("c3", names(f$coef)); b <- as.numeric(f$coef[idx]); se <- sqrt(as.numeric(f$var[idx, idx]))
  list(n_masked = mask_cell(nrow(lm_d)), events_masked = mask_cell(sum(lm_d$st_dual == 1L)),
       pars_adj_sHR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
       ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
}

# ==============================================================================
# PART 2: 72h Within-KDIGO-Stage Descriptive Cross-Tables
# ==============================================================================
log_ts("PART 2: Computing 72h within-KDIGO-stage descriptive cross-tables...")
lm72_main <- build_lm72_fg(df, df$traj_class)

build_kd_crosstab <- function(lm_d, kd_col) {
  rows <- list()
  for (stg in 0:3) {
    for (k in 1:3) {
      sub <- lm_d[lm_d[[kd_col]] == stg & lm_d$traj_class == k, , drop = FALSE]
      nk <- nrow(sub); ek <- sum(sub$st_dual == 1L)
      rows[[length(rows) + 1L]] <- list(
        kdigo_stage = stg, traj_class = k,
        n_at_risk_masked = mask_cell(nk),
        post72h_crrt_events_masked = mask_cell(ek),
        crude_cif_28d_pct = pct_fmt(ek, nk)
      )
    }
  }
  rows
}

kdigo72_csicu <- list(
  n_lm72_masked = mask_cell(nrow(lm72_main)),
  derived_0_72h_kdigo_x_class = build_kd_crosstab(lm72_main, "kdigo_stage_72h_derived"),
  adjudicated_7d_kdigo_x_class = build_kd_crosstab(lm72_main, "kdigo_stage_7d")
)

# ==============================================================================
# PART 3: Fixed-Winsorization Scaling-Drift Counterfactual & Exact Denominators
# ==============================================================================
log_ts("PART 3: Running FIXED-Winsorization (MIMIC [P01,P99]) scaling-drift counterfactual...")

# Transform raw Renji markers with exact MIMIC transforms & FIXED MIMIC [P01, P99] Winsorization
STD_KEYS <- names(FROZEN_STD4)
raw_trans <- list(
  creatinine        = log(pmax(long_m$scr_mg_dl, 0.05)),
  urine_output      = log1p(pmax(long_m$urine_output_ml, 0.0)),
  net_fluid_balance = asinh(long_m$net_fluid_balance_ml / 500.0),
  map               = long_m$map_mmhg
)
wins_fixed <- setNames(lapply(STD_KEYS, function(nm) {
  x <- raw_trans[[nm]]
  p <- FROZEN_STD4[[nm]]
  pmin(pmax(x, p$winsor_p01), p$winsor_p99)
}), STD_KEYS)

renji_mean_fixed_w <- vapply(STD_KEYS, function(nm) mean(wins_fixed[[nm]], na.rm = TRUE), numeric(1))
renji_sd_fixed_w   <- vapply(STD_KEYS, function(nm) sd(wins_fixed[[nm]], na.rm = TRUE), numeric(1))
mimic_mean_w       <- vapply(STD_KEYS, function(nm) FROZEN_STD4[[nm]]$post_winsor_mean, numeric(1))
mimic_sd_w         <- vapply(STD_KEYS, function(nm) FROZEN_STD4[[nm]]$post_winsor_sd, numeric(1))

make_cf_params <- function(use_renji_mean, use_renji_sd) {
  setNames(lapply(STD_KEYS, function(nm) {
    p <- FROZEN_STD4[[nm]]
    p$post_winsor_mean <- if (use_renji_mean) unname(renji_mean_fixed_w[nm]) else p$post_winsor_mean
    p$post_winsor_sd   <- if (use_renji_sd)   unname(renji_sd_fixed_w[nm])   else p$post_winsor_sd
    p
  }), STD_KEYS)
}

a_frz   <- assign4
a_rmean <- score_panel_with_params(long_m, B_FROZEN4, OUTCOMES4, make_cf_params(TRUE, FALSE), PERM4)
a_rsd   <- score_panel_with_params(long_m, B_FROZEN4, OUTCOMES4, make_cf_params(FALSE, TRUE), PERM4)
a_rboth <- score_panel_with_params(long_m, B_FROZEN4, OUTCOMES4, make_cf_params(TRUE, TRUE),  PERM4)
# Also full local Winsorization + local Z (exact Audit 3 reference)
loc_prep <- preprocess_longitudinal_panel(long_m, frozen_params = NULL)
a_full_loc <- score_panel_with_params(long_m, B_FROZEN4, OUTCOMES4, loc_prep$frozen_params, PERM4)

summ_cf <- function(a_df, lbl) {
  n3 <- sum(a_df$traj_class == 3L)
  n3_frz <- sum(a_frz$traj_class == 3L)
  list(
    arm = lbl,
    n_class1_masked = mask_cell(sum(a_df$traj_class == 1L)),
    n_class2_masked = mask_cell(sum(a_df$traj_class == 2L)),
    n_class3_masked = mask_cell(n3),
    class3_pct = round(100.0 * n3 / nrow(a_df), 2),
    delta_class3_vs_frozen = as.integer(n3 - n3_frz)
  )
}

# Exact 3-group breakdown (Core Class 3 vs Added-by-Local-Z vs Concordant Non-Class 3) with EXPLICIT denominators
df_grp <- df %>%
  inner_join(a_rboth %>% select(cohort_stay_id, cls_loc_fixed_w = traj_class, loc_pmax = traj_posterior_max), by = "cohort_stay_id") %>%
  inner_join(a_full_loc %>% select(cohort_stay_id, cls_full_loc = traj_class), by = "cohort_stay_id") %>%
  mutate(
    grp_fixed_w = case_when(
      traj_class == 3L & cls_loc_fixed_w == 3L ~ "Core_Class3",
      traj_class != 3L & cls_loc_fixed_w == 3L ~ "Added_by_Local_Z",
      TRUE ~ "Concordant_Non_Class3"
    ),
    grp_full_loc = case_when(
      traj_class == 3L & cls_full_loc == 3L ~ "Core_Class3",
      traj_class != 3L & cls_full_loc == 3L ~ "Added_by_Local_Z",
      TRUE ~ "Concordant_Non_Class3"
    )
  )

summ_3grp <- function(d_in, gcol) {
  grps <- c("Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3")
  setNames(lapply(grps, function(gl) {
    g <- d_in[d_in[[gcol]] == gl, , drop = FALSE]
    g_lm72 <- g[g$landmark_72h_alive_crrt_free == 1, , drop = FALSE]
    pure_r_lm72 <- as.integer(g_lm72$post_72h_new_crrt == 1 | g_lm72$persistent_scr_2x == 1)
    list(
      full_group_n_masked = mask_cell(nrow(g)),
      lm72_at_risk_n_masked = mask_cell(nrow(g_lm72)),
      lm72_post72h_crrt_events_masked = mask_cell(sum(g_lm72$post_72h_new_crrt == 1, na.rm = TRUE)),
      lm72_post72h_crrt_n_pct = fmt_n_pct(sum(g_lm72$post_72h_new_crrt == 1, na.rm = TRUE), nrow(g_lm72)),
      lm72_pure_renal_events_masked = mask_cell(sum(pure_r_lm72 == 1, na.rm = TRUE)),
      lm72_pure_renal_n_pct = fmt_n_pct(sum(pure_r_lm72 == 1, na.rm = TRUE), nrow(g_lm72)),
      full_group_death_28d_events_masked = mask_cell(sum(g$death_28d == 1, na.rm = TRUE)),
      full_group_death_28d_n_pct = fmt_n_pct(sum(g$death_28d == 1, na.rm = TRUE), nrow(g)),
      full_group_make28_n_pct = fmt_n_pct(sum(g$make28_composite == 1, na.rm = TRUE), nrow(g)),
      lvef_pct = med_iqr_obj(g$baseline_lvef_pct, 0),
      cvp_med_mmhg = med_iqr_obj(g$cvp_med, 1),
      rpp_med_mmhg = med_iqr_obj(g$rpp_med, 1),
      peak_vis = med_iqr_obj(g$vis_peak, 1),
      baseline_scr_mgdl = med_iqr_obj(g$baseline_scr_mgdl, 2),
      net_fb_72h_ml = med_iqr_obj(g$fb_72h, 0)
    )
  }), grps)
}

scaling_drift_cf <- list(
  fixed_mimic_winsor_marker_stats = setNames(lapply(STD_KEYS, function(nm) {
    list(
      mimic_mean = round(unname(mimic_mean_w[nm]), 4),
      renji_mean_fixed_winsor = round(unname(renji_mean_fixed_w[nm]), 4),
      mean_shift_renji_minus_mimic = round(unname(renji_mean_fixed_w[nm] - mimic_mean_w[nm]), 4),
      mimic_sd = round(unname(mimic_sd_w[nm]), 4),
      renji_sd_fixed_winsor = round(unname(renji_sd_fixed_w[nm]), 4),
      sd_compression_ratio_renji_over_mimic = round(unname(renji_sd_fixed_w[nm] / mimic_sd_w[nm]), 4)
    )
  }), OUTCOMES4),
  counterfactual_arms_fixed_mimic_winsor = list(
    frozen_mimic_mean_and_sd = summ_cf(a_frz, "Frozen MIMIC mean + Frozen MIMIC SD (Fixed Winsor)"),
    renji_mean_only_fixed_sd = summ_cf(a_rmean, "Renji mean + Frozen MIMIC SD (Fixed Winsor)"),
    fixed_mean_renji_sd_only = summ_cf(a_rsd, "Frozen MIMIC mean + Renji SD (Fixed Winsor)"),
    renji_mean_and_sd_fixed_winsor = summ_cf(a_rboth, "Renji mean + Renji SD (Fixed MIMIC Winsor)"),
    renji_full_local_winsor_and_z = summ_cf(a_full_loc, "Renji local Winsor + Renji local Z (Ref)")
  ),
  three_group_profile_fixed_winsor_local_z = summ_3grp(df_grp, "grp_fixed_w"),
  three_group_profile_full_local_z = summ_3grp(df_grp, "grp_full_loc")
)

# ==============================================================================
# PART 4A: Common-Sample 1/2/3/4-Marker Ablation (from Script 2 Frozen RDS)
# ==============================================================================
log_ts("PART 4A: Evaluating frozen 1/2/3/4-marker ablation in common-evaluable Renji patients...")
common_ids <- sort(unique(long_m$cohort_stay_id[is.finite(long_m$scr_mg_dl)]))
long_mc <- long_m[long_m$cohort_stay_id %in% common_ids, , drop = FALSE]
df_c <- df[df$cohort_stay_id %in% common_ids, , drop = FALSE]

exact_ari <- function(c1, c2) {
  tab <- table(c1, c2); n <- sum(tab); if (n < 2L) return(NA_real_)
  s_ij <- sum(choose(tab, 2)); s_a <- sum(choose(rowSums(tab), 2)); s_b <- sum(choose(colSums(tab), 2))
  tot <- choose(n, 2); ex <- (s_a * s_b) / tot; den <- 0.5 * (s_a + s_b) - ex
  if (abs(den) < 1e-12) 1.0 else (s_ij - ex) / den
}

agree_all <- function(r, a) {
  ok <- !is.na(r) & !is.na(a); r <- as.integer(r[ok]); a <- as.integer(a[ok]); n <- length(r)
  po <- mean(r == a); tab <- table(factor(r, levels = 1:3), factor(a, levels = 1:3))
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2); kap <- if (pe < 1) (po - pe) / (1 - pe) else NA_real_
  wmat <- outer(1:3, 1:3, function(i, j) ((i - j)^2) / 4.0)
  O <- as.matrix(tab) / n; E <- outer(rowSums(tab), colSums(tab)) / (n^2)
  qkap <- if (sum(wmat * E) > 1e-12) 1.0 - sum(wmat * O) / sum(wmat * E) else NA_real_
  per_c <- setNames(lapply(1:3, function(k) {
    tp <- sum(r == k & a == k); fp <- sum(r != k & a == k); fn <- sum(r == k & a != k)
    list(recall = round(if ((tp + fn) > 0) tp / (tp + fn) else NA_real_, 4),
         precision = round(if ((tp + fp) > 0) tp / (tp + fp) else NA_real_, 4),
         jaccard = round(if ((tp + fp + fn) > 0) tp / (tp + fp + fn) else NA_real_, 4))
  }), paste0("Class_", 1:3))
  list(overall_agreement_pct = round(100.0 * po, 2), unweighted_kappa = round(kap, 4),
       quadratic_weighted_kappa = round(qkap, 4), adjusted_rand_index = round(exact_ari(r, a), 4),
       per_class_metrics = per_c)
}

ent_avepp <- function(a_df) {
  P <- as.matrix(a_df[, c("traj_prob_c1", "traj_prob_c2", "traj_prob_c3")])
  ent <- 1.0 + sum(P * log(pmax(P, 1e-12))) / (nrow(P) * log(3))
  av <- vapply(1:3, function(k) { idx <- which(a_df$traj_class == k); if (length(idx)) mean(P[idx, k]) else NA_real_ }, numeric(1))
  list(n_scored_masked = mask_cell(nrow(a_df)), relative_entropy = round(ent, 4), min_avepp = round(min(av, na.rm = TRUE), 4),
       class_pct = setNames(as.list(round(100.0 * vapply(1:3, function(k) mean(a_df$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)))
}

score_ab_mod <- function(m_obj) {
  score_panel_with_params(long_mc, m_obj$best, m_obj$outcome_cols, m_obj$frozen_params, m_obj$perm,
                          model_type = if (!is.null(m_obj$model_type)) m_obj$model_type else "multlcmm",
                          hlme_params = m_obj$hlme_params)
}

ab4 <- score_ab_mod(AB$model_4marker)
ab3 <- score_ab_mod(AB$model_3marker_no_fb)
ab2 <- score_ab_mod(AB$model_2marker_scr_uo)
ab1 <- score_ab_mod(AB$model_1marker_scr_only)
stopifnot(nrow(ab4) == nrow(ab3), nrow(ab4) == nrow(ab2), nrow(ab4) == nrow(ab1))

ab_arms <- setNames(lapply(list(ab4, ab3, ab2, ab1), function(am) {
  jj <- df_c %>% select(-any_of("traj_class")) %>% inner_join(am %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
  rj <- ab4 %>% inner_join(am %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
  lm_j <- build_lm72_fg(jj, jj$alt_cls)
  c1_r <- mean(lm_j$st_dual[lm_j$cls_use == 1L] == 1L); c3_r <- mean(lm_j$st_dual[lm_j$cls_use == 3L] == 1L)
  list(
    fit_quality = ent_avepp(am),
    agreement_vs_4marker = agree_all(rj$traj_class, rj$alt_cls),
    lm72_parsimonious_fine_gray = fit_fg_pars(lm_j),
    lm72_crude_crrt_c1_pct = round(100.0 * c1_r, 2),
    lm72_crude_crrt_c3_pct = round(100.0 * c3_r, 2),
    lm72_ard_c3_vs_c1_pct_pts = round(100.0 * (c3_r - c1_r), 2)
  )
}), c("m4_full", "m3_no_fb", "m2_scr_uo", "m1_scr_only"))

# ==============================================================================
# PART 4B: Class 2 Paired First-to-Last Pre-CRRT SCr Change
# ==============================================================================
log_ts("PART 4B: Computing Class 2 paired first-to-last pre-CRRT SCr change...")
c2_ids <- df %>% filter(traj_class == 2L) %>% select(cohort_stay_id, crrt_onset_hr)
l2_pre <- long %>% inner_join(c2_ids, by = "cohort_stay_id") %>%
  filter(is.na(crrt_onset_hr) | ((window_idx + 1L) * 12.0 <= crrt_onset_hr))
n_c2 <- nrow(c2_ids)
c2_win_miss <- setNames(lapply(0:5, function(w) {
  obs_n <- length(unique(l2_pre$cohort_stay_id[l2_pre$window_idx == w & is.finite(l2_pre$scr_mgdl)]))
  list(n_observed_masked = mask_cell(obs_n), missing_pct = round(100.0 * (1.0 - obs_n / max(1L, n_c2)), 2))
}), paste0("w", 0:5))

w0_c2 <- l2_pre %>% filter(window_idx == 0L & is.finite(scr_mgdl)) %>% select(cohort_stay_id, scr_w0 = scr_mgdl)
w5_c2 <- l2_pre %>% filter(window_idx == 5L & is.finite(scr_mgdl)) %>% select(cohort_stay_id, scr_w5 = scr_mgdl)
p_05 <- inner_join(w0_c2, w5_c2, by = "cohort_stay_id") %>% mutate(diff = scr_w5 - scr_w0)
wL_c2 <- l2_pre %>% filter(window_idx >= 1L & is.finite(scr_mgdl)) %>% arrange(cohort_stay_id, window_idx) %>%
  group_by(cohort_stay_id) %>% summarise(scr_last = last(scr_mgdl), .groups = "drop")
p_0L <- inner_join(w0_c2, wL_c2, by = "cohort_stay_id") %>% mutate(diff = scr_last - scr_w0)

summ_c2p <- function(pdf, cf, cl) {
  np <- nrow(pdf)
  wp <- if (np >= 5L) tryCatch(signif(suppressWarnings(wilcox.test(pdf[[cl]], pdf[[cf]], paired = TRUE))$p.value, 4), error = function(e) NULL) else NULL
  list(n_paired_masked = mask_cell(np), first_scr_mgdl = med_iqr_obj(pdf[[cf]], 2), last_scr_mgdl = med_iqr_obj(pdf[[cl]], 2),
       paired_diff_last_minus_first = med_iqr_obj(pdf$diff, 2),
       pct_declining = if (np >= CONT_FLOOR) round(100.0 * mean(pdf$diff < 0.0), 2) else NULL,
       wilcoxon_signed_rank_p = wp)
}
class2_paired_csicu <- list(
  n_class2_total_masked = mask_cell(n_c2),
  pre_crrt_scr_missingness_by_window = c2_win_miss,
  paired_w0_to_w5_strict = summ_c2p(p_05, "scr_w0", "scr_w5"),
  paired_w0_to_last_pre_crrt_window = summ_c2p(p_0L, "scr_w0", "scr_last")
)

# ==============================================================================
# PART 4C: Renji 0-48h SCr Slope Alignment & 6-Strategy Strict-Zero-Leakage Validation
# ==============================================================================
log_ts("PART 4C: Computing aligned Renji 0-48h SCr slope & evaluating strict-48h frozen models...")

# Compute 4-window SCr slope identically to Script 3 `scr_slope_win4_s48`:
# mean of (scr_w - prev_locf_scr) across observed windows in 0..3 starting from baseline_scr_mgdl
w03 <- long %>% filter(window_idx %in% 0:3) %>%
  inner_join(df %>% select(cohort_stay_id, baseline_scr_mgdl), by = "cohort_stay_id") %>%
  arrange(cohort_stay_id, window_idx)

scr48_agg <- w03 %>% group_by(cohort_stay_id) %>% summarise(
  scr_first_s48 = { v <- scr_mgdl[is.finite(scr_mgdl)]; if (length(v)) v[1L] else NA_real_ },
  scr_last_s48  = { v <- scr_mgdl[is.finite(scr_mgdl)]; if (length(v)) v[length(v)] else NA_real_ },
  scr_slope_win4_s48 = {
    b <- first(baseline_scr_mgdl)
    s <- scr_mgdl
    locf <- b
    diffs <- numeric(0)
    for (val in s) {
      if (is.finite(val)) {
        if (is.finite(locf)) diffs <- c(diffs, val - locf)
        locf <- val
      }
    }
    if (length(diffs)) mean(diffs) else NA_real_
  },
  uo_48h_s48_ml = if (any(is.finite(urine_ml_12h))) sum(urine_ml_12h, na.rm = TRUE) else NA_real_,
  uo_rate_48h_s48 = if (any(is.finite(uo_ml_kg_h))) mean(uo_ml_kg_h, na.rm = TRUE) else NA_real_,
  net_fb_48h_s48_ml = if (any(is.finite(net_fb_ml_12h))) sum(net_fb_ml_12h, na.rm = TRUE) else NA_real_,
  map_mean_s48 = if (any(is.finite(map_mmhg))) mean(map_mmhg, na.rm = TRUE) else NA_real_,
  vis_max_s48 = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else 0.0,
  furo_sum_s48 = if (any(is.finite(iv_furosemide_eq_mg))) sum(iv_furosemide_eq_mg, na.rm = TRUE) else 0.0,
  .groups = "drop"
)

slope_computable_n <- sum(is.finite(scr48_agg$scr_slope_win4_s48))
log_ts(sprintf("  Renji 0-48h 4-window SCr slope computable in %d / %d patients (%.1f%%)",
               slope_computable_n, nrow(df), 100.0 * slope_computable_n / nrow(df)))

fm <- S48$frozen_meds
d_f48 <- df %>% left_join(scr48_agg, by = "cohort_stay_id")
bc <- ifelse(is.finite(d_f48$baseline_scr_mgdl) & d_f48$baseline_scr_mgdl > 0, d_f48$baseline_scr_mgdl, fm$base_scr)
fc <- ifelse(is.finite(d_f48$scr_first_s48) & d_f48$scr_first_s48 > 0, d_f48$scr_first_s48, bc)
lc <- ifelse(is.finite(d_f48$scr_last_s48) & d_f48$scr_last_s48 > 0, d_f48$scr_last_s48, bc)

feat_r <- data.frame(
  cohort_stay_id = d_f48$cohort_stay_id,
  age_10 = ifelse(is.finite(d_f48$age_yr), d_f48$age_yr / 10.0, 6.5),
  male = as.numeric(d_f48$male == 1),
  lac_imp = ifelse(is.finite(d_f48$baseline_lactate), d_f48$baseline_lactate, fm$lac),
  lac_miss = as.numeric(!is.finite(d_f48$baseline_lactate)),
  sofa48 = ifelse(is.finite(d_f48$non_renal_sofa), d_f48$non_renal_sofa, fm$sofa48),
  sofa0  = ifelse(is.finite(d_f48$non_renal_sofa), d_f48$non_renal_sofa, fm$sofa0),
  kdigo48 = ifelse(is.finite(d_f48$kdigo_stage_48h), pmin(3.0, pmax(0.0, d_f48$kdigo_stage_48h)), 0.0),
  log_base_scr = log(pmax(bc, 0.2)),
  log_last_scr = log(pmax(lc, 0.2)),
  delta_scr_vs_base = lc - bc,
  delta_scr_in_win = lc - fc,
  scr_slope_subwin = ifelse(is.finite(d_f48$scr_slope_win4_s48), d_f48$scr_slope_win4_s48, 0.0),
  scr_slope_win4   = ifelse(is.finite(d_f48$scr_slope_win4_s48), d_f48$scr_slope_win4_s48, 0.0),
  log1p_uo = log1p(pmax(0.0, ifelse(is.finite(d_f48$uo_48h_s48_ml), d_f48$uo_48h_s48_ml, fm$uo_ml)) / 100.0),
  uo_rate  = ifelse(is.finite(d_f48$uo_rate_48h_s48), pmax(0.0, d_f48$uo_rate_48h_s48), fm$uo_rt),
  asinh_fb = asinh(ifelse(is.finite(d_f48$net_fb_48h_s48_ml), d_f48$net_fb_48h_s48_ml, fm$fb_ml) / 500.0),
  map_10   = ifelse(is.finite(d_f48$map_mean_s48), d_f48$map_mean_s48, fm$map) / 10.0,
  asinh_vis = asinh(pmax(0.0, ifelse(is.finite(d_f48$vis_max_s48), d_f48$vis_max_s48, 0.0)) / 10.0),
  log1p_furo = log1p(pmax(0.0, ifelse(is.finite(d_f48$furo_sum_s48), d_f48$furo_sum_s48, 0.0)) / 40.0),
  stringsAsFactors = FALSE
)

predict_fg_obj <- function(obj, dat_df) {
  X <- as.matrix(dat_df[, obj$vars, drop = FALSE])
  lp <- as.numeric(X %*% as.numeric(obj$coef))
  prob <- pmin(0.999, pmax(1e-5, 1.0 - exp(-obj$bh0_624 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, prob = prob)
}
predict_lr_obj <- function(cf, dat_df) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(dat_df))
  for (nm in setdiff(names(cf), "(Intercept)")) {
    v <- as.numeric(cf[[nm]])
    if (is.finite(v) && nm %in% names(dat_df)) lp <- lp + v * as.numeric(dat_df[[nm]])
  }
  p <- pmin(0.999, pmax(1e-5, plogis(lp)))
  list(lp = qlogis(p), prob = p)
}
calc_cal <- function(y, prob) {
  obs <- sum(y == 1L); exp_n <- sum(prob)
  oe <- if (exp_n > 1e-8) obs / exp_n else NA_real_
  br <- mean((y - prob)^2)
  lp <- qlogis(pmin(0.999, pmax(1e-5, prob)))
  citl <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ offset(lp), family = binomial())))[1]), error = function(e) NA_real_)
  slp  <- tryCatch(as.numeric(coef(suppressWarnings(glm(y ~ lp, family = binomial())))[2]), error = function(e) NA_real_)
  if (!is.finite(slp) || abs(slp) > 20) slp <- NA_real_
  c(oe = oe, slope = slp, citl = citl, brier = br)
}
calc_dca <- function(y, prob, pt) {
  w <- pt / (1.0 - pt)
  1000.0 * (mean(y == 1L & prob >= pt) - mean(y == 0L & prob >= pt) * w)
}

eval_tiebroken_csicu <- function(y, prob, lead_hr, budget_per1000, n_draws = TIE_DRAWS, seed_base = 8800L) {
  n <- length(y); k_alert <- max(1L, as.integer(round(n * budget_per1000 / 1000.0)))
  cutoff_val <- sort(prob, decreasing = TRUE)[min(k_alert, n)]
  n_tied <- sum(abs(prob - cutoff_val) <= 1e-12)
  mat <- matrix(NA_real_, nrow = n_draws, ncol = 6L)
  for (r in seq_len(n_draws)) {
    set.seed(seed_base + r)
    fl <- (rank(-prob, ties.method = "random") <= k_alert)
    tp <- sum(fl & y == 1L); fp <- sum(fl & y == 0L); fn <- sum(!fl & y == 1L)
    lds <- lead_hr[fl & y == 1L & is.finite(lead_hr)]
    mat[r, ] <- c(1000 * tp / n, 1000 * fp / n, 1000 * fn / n,
                  if ((tp + fp) > 0) 100 * tp / (tp + fp) else NA_real_,
                  if ((tp + fn) > 0) 100 * tp / (tp + fn) else NA_real_,
                  if (length(lds) >= CONT_FLOOR) median(lds) else NA_real_)
  }
  f_ci <- function(ci, dig = 1L) {
    v <- mat[, ci]; v <- v[is.finite(v)]
    if (!length(v)) return(list(mean = NULL, ci_low = NULL, ci_high = NULL))
    qs <- unname(quantile(v, c(0.025, 0.975)))
    list(mean = round(mean(v), dig), ci_low = round(qs[1], dig), ci_high = round(qs[2], dig))
  }
  list(alert_budget_per1000 = budget_per1000, n_random_tie_draws = n_draws, n_tied_at_cutoff_masked = mask_cell(n_tied),
       tp_per1000 = f_ci(1, 2), fp_per1000 = f_ci(2, 2), fn_per1000 = f_ci(3, 2),
       ppv_pct = f_ci(4, 2), sensitivity_pct = f_ci(5, 2), median_lead_time_hr = f_ci(6, 1))
}

eval_suite_csicu <- function(bundle, suite_name, B = CFG$n_boot, seed_base = 5000L) {
  # Stage-1 0-48h Class 3
  X_s1 <- as.matrix(feat_r[, bundle$stage1_feature_cols, drop = FALSE])
  p_c3_grf <- pmin(0.995, pmax(0.005, as.numeric(predict(bundle$stage1_grf, newdata = X_s1)$predictions[, "1"])))
  p_c3_lr  <- predict_lr_obj(bundle$stage1_lr_coef, feat_r)$prob
  y_c3 <- as.integer(d_f48$traj_class == 3L)

  fr <- feat_r; fr$logit_p_c3_48h <- qlogis(p_c3_grf)
  lm48_idx <- which(d_f48$landmark_48h_alive_crrt_free == 1)
  dm <- d_f48[lm48_idx, , drop = FALSE]; fm48 <- fr[lm48_idx, , drop = FALSE]

  t_crrt <- ifelse(dm$post_48h_new_crrt == 1 & is.finite(dm$crrt_onset_hr), as.numeric(dm$crrt_onset_hr), NA_real_)
  t_dth  <- ifelse(dm$death_28d == 1 & is.finite(dm$outcome_time_hr), as.numeric(dm$outcome_time_hr), NA_real_)
  t_out  <- ifelse(is.finite(dm$outcome_time_hr) & dm$outcome_time_hr > 48, as.numeric(dm$outcome_time_hr), 672.0)
  k1 <- is.finite(t_crrt) & t_crrt > 48 & t_crrt <= 672
  k2 <- is.finite(t_dth) & t_dth > 48 & t_dth <= 672
  k3 <- !k2 & is.finite(t_out) & t_out > 48 & t_out <= 672
  t1 <- ifelse(k1, t_crrt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_out, Inf)
  tev <- pmin(t1, t2, t3, 672.0)
  st48 <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
  tm48 <- pmax(0.05, tev - 48.0)
  y48  <- as.integer(st48 == 1L)
  lead_hr <- ifelse(y48 == 1L, pmax(0.0, t_crrt - 48.0), NA_real_)

  pr <- list(
    a              = predict_fg_obj(bundle$mod_a, fm48),
    b              = predict_fg_obj(bundle$mod_b, fm48),
    c              = predict_fg_obj(bundle$mod_c, fm48),
    d1_all         = predict_lr_obj(bundle$d1_coef, fm48),
    d2_all         = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(bundle$fit_d2, newdata = as.matrix(fm48[, bundle$direct_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) },
    d2_all_plus_c3 = { p <- pmin(0.999, pmax(1e-5, as.numeric(predict(bundle$fit_d2p, newdata = as.matrix(fm48[, bundle$direct_plus_vars, drop = FALSE]))$predictions[, "1"]))); list(lp = qlogis(p), prob = p) }
  )

  strats <- names(pr)
  pairs <- list(c_vs_a = c("a", "c"), c_vs_b = c("b", "c"), d2_all_vs_c = c("c", "d2_all"), d2_all_plus_c3_vs_d2_all = c("d2_all", "d2_all_plus_c3"))
  n48 <- nrow(dm)

  eval_idx <- function(idx) {
    yi <- y48[idx]; tmi <- tm48[idx]; sti <- st48[idx]
    if (sum(yi == 1L) < 2L || sum(yi == 0L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) {
      lpi <- pr[[s]]$lp[idx]; pi <- pr[[s]]$prob[idx]
      c(uno_c = calc_uno_fg_ipcw_cindex(tmi, sti, lpi, tau = 624.0),
        harrell_c = calc_harrell_cindex(tmi, sti, lpi),
        calc_cal(yi, pi),
        dca5 = calc_dca(yi, pi, 0.05), dca10 = calc_dca(yi, pi, 0.10), dca15 = calc_dca(yi, pi, 0.15))
    })
    names(sg) <- strats
    dl <- lapply(names(pairs), function(pn) {
      s0 <- pairs[[pn]][1]; s1 <- pairs[[pn]][2]
      ni <- calc_cnri_idi(yi, pr[[s0]]$prob[idx], pr[[s1]]$prob[idx])
      c(delta_uno_c = unname(sg[[s1]]["uno_c"] - sg[[s0]]["uno_c"]), cnri = ni$cnri, idi = ni$idi,
        delta_dca5 = unname(sg[[s1]]["dca5"] - sg[[s0]]["dca5"]),
        delta_dca10 = unname(sg[[s1]]["dca10"] - sg[[s0]]["dca10"]),
        delta_dca15 = unname(sg[[s1]]["dca15"] - sg[[s0]]["dca15"]))
    })
    names(dl) <- names(pairs)
    list(sg = sg, dl = dl)
  }

  pt <- eval_idx(seq_len(n48))
  boots <- mclapply(seq_len(B), function(b) { set.seed(seed_base + b); eval_idx(sample.int(n48, n48, replace = TRUE)) }, mc.cores = CFG$cores)
  boots <- Filter(Negate(is.null), boots)

  sm <- function(pv, bv, dig = 4L, with_p = FALSE) {
    ok <- bv[is.finite(bv)]
    if (length(ok) < 10L) return(list(est = round(pv, dig), ci_low = NULL, ci_high = NULL))
    qs <- unname(quantile(ok, c(0.025, 0.975)))
    r <- list(est = round(pv, dig), ci_low = round(qs[1], dig), ci_high = round(qs[2], dig))
    if (with_p) { pe <- 2.0 * min(mean(ok <= 0), mean(ok >= 0)); r$empirical_two_sided_p <- signif(max(pe, 1 / (length(ok) + 1)), 4) }
    r
  }

  sg_out <- setNames(lapply(strats, function(s) {
    mns <- names(pt$sg[[s]])
    ro <- setNames(lapply(mns, function(mn) {
      dig <- if (mn %in% c("dca5", "dca10", "dca15")) 2L else 4L
      sm(unname(pt$sg[[s]][mn]), vapply(boots, function(bt) unname(bt$sg[[s]][mn]), numeric(1)), dig, FALSE)
    }), mns)
    ro$expected_crrt_sum <- round(sum(pr[[s]]$prob), 2)
    ro$observed_crrt_masked <- mask_cell(sum(y48 == 1L))
    ro$workload_100_per1000 <- eval_tiebroken_csicu(y48, pr[[s]]$prob, lead_hr, 100, TIE_DRAWS, seed_base + 200L)
    ro$workload_150_per1000 <- eval_tiebroken_csicu(y48, pr[[s]]$prob, lead_hr, 150, TIE_DRAWS, seed_base + 500L)
    ro
  }), strats)

  dl_out <- setNames(lapply(names(pairs), function(pn) {
    dns <- names(pt$dl[[pn]])
    setNames(lapply(dns, function(dn) {
      dig <- if (grepl("^delta_dca", dn)) 2L else 4L
      sm(unname(pt$dl[[pn]][dn]), vapply(boots, function(bt) unname(bt$dl[[pn]][dn]), numeric(1)), dig, TRUE)
    }), dns)
  }), names(pairs))

  list(
    suite = suite_name,
    n_lm48_masked = mask_cell(n48),
    observed_crrt_post48h_masked = mask_cell(sum(y48 == 1L)),
    stage1_0_48h_class3 = list(
      grf_auroc = round(calc_auroc(y_c3, p_c3_grf), 4),
      grf_auprc = round(calc_auprc(y_c3, p_c3_grf), 4),
      grf_brier = round(mean((y_c3 - p_c3_grf)^2), 4),
      lr_auroc  = round(calc_auroc(y_c3, p_c3_lr), 4),
      lr_auprc  = round(calc_auprc(y_c3, p_c3_lr), 4)
    ),
    single_models = sg_out,
    paired_deltas = dl_out
  )
}

renji_48h_harm <- eval_suite_csicu(S48$harmonized_3cohort, "harmonized_3cohort_aligned_slope_and_sofa0", B = CFG$n_boot, seed_base = 5000L)
renji_48h_prim <- eval_suite_csicu(S48$primary_icd_free,   "primary_icd_free_with_renji_win4_slope",    B = CFG$n_boot, seed_base = 6000L)

# ==============================================================================
# PART 5: Full 3-Class Baseline & Outcome Summary Table (for Revised Table 1 / Supp)
# ==============================================================================
log_ts("PART 5: Building full 3-class Renji baseline & outcome table...")
c1 <- df[df$traj_class == 1L, , drop = FALSE]; c2 <- df[df$traj_class == 2L, , drop = FALSE]; c3 <- df[df$traj_class == 3L, , drop = FALSE]

row_cont <- function(lbl, col, dig = 1L) {
  list(variable = lbl, overall = med_iqr_obj(df[[col]], dig),
       Class_1 = med_iqr_obj(c1[[col]], dig), Class_2 = med_iqr_obj(c2[[col]], dig), Class_3 = med_iqr_obj(c3[[col]], dig),
       overall_kw_p = kw_p(df[[col]], df$traj_class), c3_vs_c1_wilcox_p = wilcox_p(c3[[col]], c1[[col]]))
}
row_bin <- function(lbl, col) {
  list(variable = lbl,
       overall = fmt_n_pct(sum(df[[col]] == 1, na.rm = TRUE), sum(!is.na(df[[col]]))),
       Class_1 = fmt_n_pct(sum(c1[[col]] == 1, na.rm = TRUE), sum(!is.na(c1[[col]]))),
       Class_2 = fmt_n_pct(sum(c2[[col]] == 1, na.rm = TRUE), sum(!is.na(c2[[col]]))),
       Class_3 = fmt_n_pct(sum(c3[[col]] == 1, na.rm = TRUE), sum(!is.na(c3[[col]]))),
       overall_fisher_p = fisher_p_all(df[[col]], df$traj_class), c3_vs_c1_fisher_p = fisher_p2(c3[[col]], c1[[col]]))
}

baseline_3class <- list(
  class_counts_masked = list(overall = mask_cell(nrow(df)), Class_1 = mask_cell(nrow(c1)), Class_2 = mask_cell(nrow(c2)), Class_3 = mask_cell(nrow(c3))),
  rows = list(
    row_cont("Age (years)", "age_yr", 0),
    row_bin("Male sex", "male"),
    row_cont("Weight (kg)", "weight_kg", 1),
    row_bin("Baseline CKD stage 3-4", "baseline_ckd"),
    row_bin("Cardiogenic shock or postoperative LCOS", "cardiogenic_shock"),
    row_cont("CPB duration (min)", "cpb_minutes", 0),
    row_cont("Baseline SCr (mg/dL)", "baseline_scr_mgdl", 2),
    row_cont("Preoperative LVEF (%)", "baseline_lvef_pct", 0),
    row_cont("Baseline NT-proBNP (pg/mL)", "baseline_np_pgml", 0),
    row_cont("Admission non-renal SOFA", "non_renal_sofa", 0),
    row_cont("Baseline lactate (mmol/L)", "baseline_lactate", 1),
    row_cont("0-72h median CVP (mmHg)", "cvp_med", 1),
    row_cont("0-72h median RPP (mmHg)", "rpp_med", 1),
    row_cont("0-72h median MAP (mmHg)", "map_med", 1),
    row_cont("Peak VIS 0-72h", "vis_peak", 1),
    row_cont("0-72h net fluid balance (mL)", "fb_72h", 0),
    row_cont("0-72h cumulative urine output (mL)", "uo_72h", 0),
    row_bin("IABP support", "mcs_iabp"),
    row_bin("VA-ECMO support", "mcs_ecmo"),
    row_bin("Any CRRT within 28d", "crrt_any"),
    row_bin("Post-72h new CRRT (28d)", "post_72h_new_crrt"),
    row_bin("28-day in-hospital mortality", "death_28d"),
    row_bin("MAKE-28 composite", "make28_composite")
  )
)

# --- Save Aggregate JSON ---
payload <- list(
  audit_id = "v3_04_csicu_unified",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = CFG$mode,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  privacy_guard = list(
    individual_rows_exported = FALSE,
    extrema_excluded = TRUE,
    mask_small_cells = CFG$mask_small,
    continuous_cell_floor = CONT_FLOOR
  ),
  part1_preprocess_triggers_and_exclusions = prep_audit,
  part2_within_kdigo72_crosstab = kdigo72_csicu,
  part3_fixed_winsor_scaling_drift_and_denominators = scaling_drift_cf,
  part4_common_sample_1_to_4_marker_ablation = list(
    common_evaluable_n_masked = mask_cell(nrow(ab4)),
    arms = ab_arms
  ),
  part5_class2_paired_pre_crrt_scr = class2_paired_csicu,
  part6_aligned_48h_strict_zero_leakage_validation = list(
    renji_scr_slope_win4_computable_n_masked = mask_cell(slope_computable_n),
    renji_scr_slope_win4_computable_pct = round(100.0 * slope_computable_n / nrow(df), 2),
    harmonized_3cohort_suite = renji_48h_harm,
    primary_icd_free_suite = renji_48h_prim
  ),
  part7_full_3class_baseline_and_outcomes = baseline_3class
)

write_json(payload, CFG$out_json, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null")
log_ts(sprintf("Completed v3_04 in %.1fs -> %s", payload$elapsed_sec, CFG$out_json))
