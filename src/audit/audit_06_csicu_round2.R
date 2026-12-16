#!/usr/bin/env Rscript
# ==============================================================================
# audit_06_csicu_round2.R
# Helper for Audit 6 (invoked by run_csicu_audit_round2.py):
#   1. Pre-CRRT censored 0-72h trajectories, 72h landmark pure renal composite
#      (excl. death) parsimonious adjusted RR, CPB non-missing n & KW/pairwise P,
#      and full baseline overall + Class 3 vs Class 1 pairwise P-values.
#   2. Frozen MIMIC 3-marker (no NetFB) & 2-marker (SCr+UO) ablation transfer,
#      posterior-weighted 72h landmark parsimonious Fine-Gray sHR, and
#      CS/LCOS vs non-shock AHF descriptive stratification.
#   3. Purely frozen MIMIC 48h fair comparator (Strategies a, b, c, d1, d2) in
#      Renji 48h landmark cohort: Uno IPCW C, Harrell C, O:E, Brier, and alert
#      workload at 100 and 150 alerts per 1,000 (TP, FP, FN, median lead time).
#
# Strict privacy: surrogate IDs only; zero IDs/timestamps/extrema in output.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(cmprsk)
  library(sandwich)
  library(grf)
  library(mvtnorm)
  library(dplyr)
  library(tidyr)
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
  file.path(REPO_ROOT, "src", "r", "01_trajectory_lcmm.R"),
  keep = c("compute_relative_entropy", "preprocess_longitudinal_panel", "format_posterior_assignments",
           "compute_cohen_kappas", "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)
source_functions_only(
  file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"),
  keep = c("calc_harrell_cindex", "calc_uno_fg_ipcw_cindex", "extract_early_window_features", "prepare_48h_landmark_features")
)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

CFG <- list(
  in_dir = get_arg("--in-dir"),
  out_json = get_arg("--out-json"),
  mode = get_arg("--mode", "mock"),
  lcmm_summary = get_arg("--lcmm-summary"),
  early_models = get_arg("--early-models"),
  ablation_models = get_arg("--ablation-models"),
  direct_krt_models = get_arg("--direct-krt-models"),
  mask_small_cells = identical(tolower(get_arg("--mask-small-cells", "false")), "true")
)
CONT_FLOOR <- if (CFG$mask_small_cells) 10L else 5L
SMALL_THR <- 10L

mask_cell <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (CFG$mask_small_cells && n > 0L && n < SMALL_THR) "<10" else as.character(n)
}
fmt_n_pct <- function(k, denom) {
  k <- as.integer(k); denom <- as.integer(denom)
  if (is.na(denom) || denom <= 0L) return("0 (0.0%)")
  if (CFG$mask_small_cells && k > 0L && k < SMALL_THR) return("<10 (masked)")
  sprintf("%d (%.1f%%)", k, 100.0 * k / denom)
}
fmt_med_iqr <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < CONT_FLOOR) return(sprintf("Suppressed (<%d)", CONT_FLOOR))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  fmt <- paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]")
  sprintf(fmt, qs[2], qs[1], qs[3])
}
kw_p <- function(val, grp) {
  ok <- is.finite(val) & !is.na(grp)
  if (sum(ok) < 6L || length(unique(grp[ok])) < 2L) return(NA_real_)
  tryCatch(signif(kruskal.test(val[ok] ~ factor(grp[ok]))$p.value, 4), error = function(e) NA_real_)
}
wilcox_p <- function(x1, x2) {
  x1 <- x1[is.finite(x1)]; x2 <- x2[is.finite(x2)]
  if (length(x1) < 3L || length(x2) < 3L) return(NA_real_)
  tryCatch(signif(suppressWarnings(wilcox.test(x1, x2))$p.value, 4), error = function(e) NA_real_)
}
fisher_p_all <- function(bin, grp) {
  ok <- !is.na(bin) & !is.na(grp)
  if (sum(ok) < 6L) return(NA_real_)
  tab <- table(factor(grp[ok]), factor(bin[ok], levels = c(0, 1)))
  if (nrow(tab) < 2L || ncol(tab) < 2L) return(NA_real_)
  tryCatch(signif(fisher.test(tab, simulate.p.value = TRUE, B = 2000)$p.value, 4), error = function(e) NA_real_)
}
fisher_p2 <- function(b1, b2) {
  b1 <- b1[!is.na(b1)]; b2 <- b2[!is.na(b2)]
  if (length(b1) < 2L || length(b2) < 2L) return(NA_real_)
  m <- matrix(c(sum(b1 == 1), sum(b1 == 0), sum(b2 == 1), sum(b2 == 0)), nrow = 2, byrow = TRUE)
  tryCatch(signif(fisher.test(m)$p.value, 4), error = function(e) NA_real_)
}

install_r_print_guard()

cohort <- read_pq_any(file.path(CFG$in_dir, "cohort.parquet"))
long   <- read_pq_any(file.path(CFG$in_dir, "long.parquet"))
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

# --- Frozen 4-marker scoring ---
frozen <- fromJSON(CFG$lcmm_summary, simplifyVector = FALSE)
OUTCOMES4 <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN4 <- as.numeric(unlist(frozen$frozen_model_coefficients))
FROZEN_STD4 <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
       severity_sign = as.numeric(p$severity_sign))
})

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

score_frozen_panel <- function(long_m, b, outcome_cols, params, perm) {
  prep <- preprocess_longitudinal_panel(long_m, frozen_params = params)
  dat <- prep$data
  has_o <- rowSums(!is.na(dat[, outcome_cols, drop = FALSE])) > 0L
  dat <- dat[has_o, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  pp <- closed_form_posterior_m(dat, b, outcome_cols)
  format_posterior_assignments(pp, id_map, perm, 3L)
}

long_m <- long %>% transmute(
  cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
  scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg
)
PERM4 <- derive_perm_k3(B_FROZEN4)
assign4 <- score_frozen_panel(long_m, B_FROZEN4, OUTCOMES4, FROZEN_STD4, PERM4)

# Patient-level hemodynamic summary
pat_hemo <- long %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  map_med = if (any(is.finite(map_mmhg))) median(map_mmhg, na.rm = TRUE) else NA_real_,
  vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
  fb_72h = if (any(is.finite(net_fb_ml_12h))) sum(net_fb_ml_12h, na.rm = TRUE) else NA_real_,
  .groups = "drop"
)

df <- cohort %>%
  left_join(pat_hemo, by = "cohort_stay_id") %>%
  inner_join(assign4 %>% select(cohort_stay_id, traj_class, traj_prob_c1, traj_prob_c2, traj_prob_c3), by = "cohort_stay_id")

# ==============================================================================
# PART 1: Pre-CRRT Censored Trajectories, Pure Renal Composite, CPB & Pairwise P
# ==============================================================================
long_pre <- long %>%
  inner_join(df %>% select(cohort_stay_id, traj_class, crrt_onset_hr), by = "cohort_stay_id") %>%
  filter(is.na(crrt_onset_hr) | ((window_idx + 1L) * 12.0 <= crrt_onset_hr))

pre_crrt_traj <- setNames(lapply(1:3, function(k) {
  dk <- long_pre[long_pre$traj_class == k, , drop = FALSE]
  lapply(0:5, function(w) {
    dw <- dk[dk$window_idx == w, , drop = FALSE]
    list(
      window_idx = w,
      window_label = sprintf("%d-%dh", w * 12L, (w + 1L) * 12L),
      n_obs_rows_masked = mask_cell(nrow(dw)),
      scr_mg_dl = fmt_med_iqr(dw$scr_mgdl, 2),
      urine_ml_12h = fmt_med_iqr(dw$urine_ml_12h, 0),
      net_fb_ml_12h = fmt_med_iqr(dw$net_fb_ml_12h, 0),
      map_mmhg = fmt_med_iqr(dw$map_mmhg, 1)
    )
  })
}), paste0("Class_", 1:3))

# 72h Landmark Pure Renal Composite (post_72h_new_crrt == 1 | persistent_scr_2x == 1, excl. death)
lm72 <- df %>% filter(landmark_72h_alive_crrt_free == 1) %>%
  mutate(
    pure_renal_lm72 = as.integer(post_72h_new_crrt == 1 | persistent_scr_2x == 1),
    age_10 = (age_yr - 65) / 10,
    sofa0 = ifelse(is.finite(non_renal_sofa), non_renal_sofa, median(non_renal_sofa, na.rm = TRUE)),
    cls_fac = factor(traj_class, levels = c(1L, 2L, 3L))
  )

fit_poisson_rr <- function(fml, dat) {
  tryCatch({
    g <- suppressWarnings(glm(fml, data = dat, family = poisson(link = "log")))
    vc <- sandwich::vcovHC(g, type = "HC0")
    b <- coef(g)["cls_fac3"]; se <- sqrt(vc["cls_fac3", "cls_fac3"])
    list(RR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = "failed"))
}

pure_renal_lm72_res <- list(
  lm72_n_masked = mask_cell(nrow(lm72)),
  by_class = setNames(lapply(1:3, function(k) {
    dk <- lm72[lm72$traj_class == k, , drop = FALSE]
    fmt_n_pct(sum(dk$pure_renal_lm72 == 1, na.rm = TRUE), sum(!is.na(dk$pure_renal_lm72)))
  }), paste0("Class_", 1:3)),
  unadjusted_c3_vs_c1 = fit_poisson_rr(pure_renal_lm72 ~ cls_fac, lm72),
  parsimonious_adj_age_sofa_c3_vs_c1 = fit_poisson_rr(pure_renal_lm72 ~ cls_fac + age_10 + sofa0, lm72)
)

# CPB & All Primary Baseline Variables: Overall KW/Fisher P + Class 3 vs Class 1 Pairwise P
c1_df <- df[df$traj_class == 1L, , drop = FALSE]
c3_df <- df[df$traj_class == 3L, , drop = FALSE]
base_cont <- function(lbl, col, digits = 1L) {
  list(
    variable = lbl,
    n_nonmissing_by_class_masked = setNames(lapply(1:3, function(k) mask_cell(sum(is.finite(df[[col]][df$traj_class == k])))), paste0("Class_", 1:3)),
    Class_1 = fmt_med_iqr(c1_df[[col]], digits),
    Class_2 = fmt_med_iqr(df[[col]][df$traj_class == 2L], digits),
    Class_3 = fmt_med_iqr(c3_df[[col]], digits),
    overall_kw_p = kw_p(df[[col]], df$traj_class),
    pairwise_c3_vs_c1_wilcox_p = wilcox_p(c3_df[[col]], c1_df[[col]])
  )
}
base_bin <- function(lbl, col) {
  list(
    variable = lbl,
    Class_1 = fmt_n_pct(sum(c1_df[[col]] == 1, na.rm = TRUE), sum(!is.na(c1_df[[col]]))),
    Class_2 = fmt_n_pct(sum(df[[col]][df$traj_class == 2L] == 1, na.rm = TRUE), sum(!is.na(df[[col]][df$traj_class == 2L]))),
    Class_3 = fmt_n_pct(sum(c3_df[[col]] == 1, na.rm = TRUE), sum(!is.na(c3_df[[col]]))),
    overall_fisher_p = fisher_p_all(df[[col]], df$traj_class),
    pairwise_c3_vs_c1_fisher_p = fisher_p2(c3_df[[col]], c1_df[[col]])
  )
}

baseline_overall_and_pairwise <- list(
  base_cont("CPB duration (min)", "cpb_minutes", 0),
  base_cont("Age (years)", "age_yr", 0),
  base_bin("Male sex", "male"),
  base_bin("Baseline CKD stage 3-4", "baseline_ckd"),
  base_bin("Cardiogenic shock or LCOS", "cardiogenic_shock"),
  base_cont("Baseline SCr (mg/dL)", "baseline_scr_mgdl", 2),
  base_cont("Baseline LVEF (%)", "baseline_lvef_pct", 0),
  base_cont("Baseline NT-proBNP (pg/mL)", "baseline_np_pgml", 0),
  base_cont("Non-renal SOFA", "non_renal_sofa", 0),
  base_cont("Baseline lactate (mmol/L)", "baseline_lactate", 1),
  base_cont("0-72h median CVP (mmHg)", "cvp_med", 1),
  base_cont("0-72h median RPP (mmHg)", "rpp_med", 1),
  base_cont("Peak VIS 0-72h", "vis_peak", 1),
  base_cont("0-72h net fluid balance (mL)", "fb_72h", 0),
  base_bin("IABP support", "mcs_iabp"),
  base_bin("VA-ECMO support", "mcs_ecmo")
)

# ==============================================================================
# PART 2: Marker Ablation (3-marker & 2-marker), Posterior-Weighted sHR, & Etiology
# ==============================================================================
build_csicu_lm72_fg <- function(d_in, cls_vec) {
  d <- d_in; d$cls_use <- as.integer(cls_vec)
  d <- d[d$landmark_72h_alive_crrt_free == 1 & !is.na(d$cls_use), , drop = FALSE]
  t_crrt <- ifelse(d$post_72h_new_crrt == 1 & is.finite(d$crrt_onset_hr), as.numeric(d$crrt_onset_hr), NA_real_)
  t_dth  <- ifelse(d$death_28d == 1 & is.finite(d$outcome_time_hr), as.numeric(d$outcome_time_hr), NA_real_)
  t_out  <- ifelse(is.finite(d$outcome_time_hr) & d$outcome_time_hr > 72, as.numeric(d$outcome_time_hr), 672.0)
  k1 <- is.finite(t_crrt) & t_crrt > 72 & t_crrt <= 672
  k2 <- is.finite(t_dth) & t_dth > 72 & t_dth <= 672
  k3 <- !k2 & is.finite(t_out) & t_out > 72 & t_out <= 672
  t1 <- ifelse(k1, t_crrt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_out, Inf)
  tev_d <- pmin(t1, t2, 672.0); tev_dual <- pmin(t1, t2, t3, 672.0)
  d$st_death_only <- ifelse(t1 <= t2 & t1 <= 672, 1L, ifelse(t2 < t1 & t2 <= 672, 2L, 0L))
  d$tm_death_only <- pmax(0.05, tev_d - 72.0)
  d$st_dual <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
  d$tm_dual <- pmax(0.05, tev_dual - 72.0)
  d$age_10 <- (d$age_yr - 65) / 10
  d$sofa0 <- ifelse(is.finite(d$non_renal_sofa), d$non_renal_sofa, median(d$non_renal_sofa, na.rm = TRUE))
  d
}

fit_csicu_fg_pars <- function(lm_d, time_col, status_col) {
  if (nrow(lm_d) < 20L || sum(lm_d[[status_col]] == 1L) < 3L) return(list(note = "insufficient_events"))
  X <- cbind(c2 = as.integer(lm_d$cls_use == 2L), c3 = as.integer(lm_d$cls_use == 3L),
             age_10 = lm_d$age_10, sofa0 = lm_d$sofa0)
  f <- tryCatch(cmprsk::crr(lm_d[[time_col]], lm_d[[status_col]], X, failcode = 1, cencode = 0), error = function(e) NULL)
  if (is.null(f) || !("c3" %in% names(f$coef)) || !is.finite(f$coef["c3"])) return(list(note = "crr_failed"))
  idx <- match("c3", names(f$coef))
  b <- as.numeric(f$coef[idx]); se <- sqrt(as.numeric(f$var[idx, idx]))
  list(pars_adj_sHR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
       ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
}

agree_c3_metrics <- function(ref_cls, alt_cls) {
  ok <- !is.na(ref_cls) & !is.na(alt_cls); r <- ref_cls[ok]; a <- alt_cls[ok]; n <- length(r)
  po <- mean(r == a)
  tab <- table(factor(r, levels = 1:3), factor(a, levels = 1:3))
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  kap <- if (pe < 1) (po - pe) / (1 - pe) else NA_real_
  tp <- sum(r == 3L & a == 3L); fp <- sum(r != 3L & a == 3L); fn <- sum(r == 3L & a != 3L)
  list(
    overall_agreement_pct = round(100 * po, 2),
    unweighted_kappa = round(kap, 4),
    class3_recall = round(if ((tp + fn) > 0) tp / (tp + fn) else NA_real_, 4),
    class3_precision = round(if ((tp + fp) > 0) tp / (tp + fp) else NA_real_, 4),
    class3_jaccard = round(if ((tp + fp + fn) > 0) tp / (tp + fp + fn) else NA_real_, 4)
  )
}

ent_avepp <- function(a_df) {
  P <- as.matrix(a_df[, c("traj_prob_c1", "traj_prob_c2", "traj_prob_c3")])
  ent <- 1 + sum(P * log(pmax(P, 1e-12))) / (nrow(P) * log(3))
  av <- vapply(1:3, function(k) { idx <- which(a_df$traj_class == k); if (length(idx)) mean(P[idx, k]) else NA_real_ }, numeric(1))
  list(relative_entropy = round(ent, 4), min_avepp = round(min(av, na.rm = TRUE), 4),
       class_pct = setNames(as.list(round(100 * vapply(1:3, function(k) mean(a_df$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)))
}

if (is.null(CFG$ablation_models) || !file.exists(CFG$ablation_models)) {
  stop("Audit 4 frozen ablation models not found: ", CFG$ablation_models, " (silent fallback is forbidden).")
}
AB <- readRDS(CFG$ablation_models)
if (!identical(AB$meta$execution_mode, CFG$mode)) {
  stop(sprintf("Mode mismatch in ablation models: expected '%s', got '%s'.", CFG$mode, as.character(AB$meta$execution_mode)))
}
a3 <- score_frozen_panel(long_m, AB$model_3marker_no_fb$best, AB$model_3marker_no_fb$outcome_cols, AB$model_3marker_no_fb$frozen_params, AB$model_3marker_no_fb$perm)
a2 <- score_frozen_panel(long_m, AB$model_2marker_scr_uo$best, AB$model_2marker_scr_uo$outcome_cols, AB$model_2marker_scr_uo$frozen_params, AB$model_2marker_scr_uo$perm)
j3 <- df %>% inner_join(a3 %>% select(cohort_stay_id, cls3m = traj_class), by = "cohort_stay_id")
j2 <- df %>% inner_join(a2 %>% select(cohort_stay_id, cls2m = traj_class), by = "cohort_stay_id")
lm4 <- build_csicu_lm72_fg(df, df$traj_class)
lm3 <- build_csicu_lm72_fg(j3, j3$cls3m)
lm2 <- build_csicu_lm72_fg(j2, j2$cls2m)
ablation_csicu <- list(
  primary_4marker = list(fit_quality = ent_avepp(assign4),
                         lm72_crrt_death_comp = fit_csicu_fg_pars(lm4, "tm_death_only", "st_death_only"),
                         lm72_crrt_dual_comp  = fit_csicu_fg_pars(lm4, "tm_dual", "st_dual")),
  frozen_3marker_no_fb = list(fit_quality = ent_avepp(a3),
                              agreement_vs_4marker = agree_c3_metrics(j3$traj_class, j3$cls3m),
                              lm72_crrt_death_comp = fit_csicu_fg_pars(lm3, "tm_death_only", "st_death_only"),
                              lm72_crrt_dual_comp  = fit_csicu_fg_pars(lm3, "tm_dual", "st_dual")),
  frozen_2marker_scr_uo = list(fit_quality = ent_avepp(a2),
                               agreement_vs_4marker = agree_c3_metrics(j2$traj_class, j2$cls2m),
                               lm72_crrt_death_comp = fit_csicu_fg_pars(lm2, "tm_death_only", "st_death_only"),
                               lm72_crrt_dual_comp  = fit_csicu_fg_pars(lm2, "tm_dual", "st_dual"))
)

# Posterior-weighted (soft-assignment) 72h Landmark parsimonious Fine-Gray sHR
lm4_pw <- build_csicu_lm72_fg(df, df$traj_class)
pw_soft_fn <- function(lm_d, time_col, status_col) {
  exp_d <- bind_rows(
    lm_d %>% mutate(soft_cls = 1L, post_w = pmax(as.numeric(traj_prob_c1), 1e-6)),
    lm_d %>% mutate(soft_cls = 2L, post_w = pmax(as.numeric(traj_prob_c2), 1e-6)),
    lm_d %>% mutate(soft_cls = 3L, post_w = pmax(as.numeric(traj_prob_c3), 1e-6))
  )
  exp_d$soft_cls <- factor(exp_d$soft_cls, levels = c(1L, 2L, 3L))
  exp_d$ev_fac <- factor(exp_d[[status_col]], levels = c(0L, 1L, 2L), labels = c("censor", "crrt", "comp"))
  exp_d$t_use <- exp_d[[time_col]]
  tryCatch({
    fg_d <- survival::finegray(Surv(t_use, ev_fac) ~ soft_cls + age_10 + sofa0 + cohort_stay_id,
                               data = exp_d, weights = post_w, etype = "crrt")
    cf <- survival::coxph(Surv(fgstart, fgstop, fgstatus) ~ soft_cls + age_10 + sofa0,
                          data = fg_d, weights = fgwt, cluster = cohort_stay_id, robust = TRUE)
    sm <- summary(cf)$coefficients
    b <- sm["soft_cls3", "coef"]; se <- sm["soft_cls3", "robust se"]
    list(pars_adj_sHR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = paste("failed:", conditionMessage(e))))
}
posterior_weighted_csicu <- list(
  hard_assignment_death_comp = fit_csicu_fg_pars(lm4_pw, "tm_death_only", "st_death_only"),
  soft_assignment_death_comp = pw_soft_fn(lm4_pw, "tm_death_only", "st_death_only"),
  hard_assignment_dual_comp  = fit_csicu_fg_pars(lm4_pw, "tm_dual", "st_dual"),
  soft_assignment_dual_comp  = pw_soft_fn(lm4_pw, "tm_dual", "st_dual")
)

# Etiology descriptive stratification: CS/LCOS vs Non-shock AHF
desc_etiology <- function(sub_d) {
  list(
    n_masked = mask_cell(nrow(sub_d)),
    class_n_pct = setNames(lapply(1:3, function(k) fmt_n_pct(sum(sub_d$traj_class == k), nrow(sub_d))), paste0("Class_", 1:3)),
    post72h_crrt_overall = fmt_n_pct(sum(sub_d$post_72h_new_crrt == 1, na.rm = TRUE), nrow(sub_d)),
    death_28d = fmt_n_pct(sum(sub_d$death_28d == 1, na.rm = TRUE), nrow(sub_d)),
    make28 = fmt_n_pct(sum(sub_d$make28_composite == 1, na.rm = TRUE), nrow(sub_d))
  )
}
etiology_csicu <- list(
  cardiogenic_shock_or_lcos = desc_etiology(df[df$cardiogenic_shock == 1, , drop = FALSE]),
  non_shock_ahf = desc_etiology(df[df$cardiogenic_shock == 0, , drop = FALSE])
)

# ==============================================================================
# PART 3: Renji 48h Purely Frozen Fair Comparator & Alert Workload (100 / 150 per 1,000)
# Unified 1:1 with Audit 2, Audit 3 & Audit 5:
#   - prepare_48h_landmark_features() -> exact 9-var clin48_vars + logit_p_c3_48h
#   - Frozen MIMIC cmprsk::crr coefficients + Breslow H0(624h) for a, b, c
#   - Same-input 17 early features for d1 (Logistic) & d2 (GRF)
#   - Canonical calc_uno_fg_ipcw_cindex(tau=624.0) & calc_harrell_cindex() from 03b
# ==============================================================================
if (is.null(CFG$early_models) || !file.exists(CFG$early_models) ||
    is.null(CFG$direct_krt_models) || !file.exists(CFG$direct_krt_models)) {
  stop("Required frozen early / direct-KRT models missing; refusing silent fallback.")
}
EARLY <- readRDS(CFG$early_models)
DIRM  <- readRDS(CFG$direct_krt_models)
if (!identical(EARLY$meta$execution_mode, CFG$mode) || !identical(DIRM$meta$execution_mode, CFG$mode)) {
  stop("Mode mismatch in frozen early / direct-KRT models.")
}

traj_ms <- df %>% transmute(
  cohort_stay_id = as.numeric(cohort_stay_id), traj_class = traj_class,
  age_years = age_yr, gender = ifelse(male == 1, "M", "F"), baseline_ckd_flag = baseline_ckd,
  has_cardiogenic_shock = cardiogenic_shock, baseline_scr_mg_dl = baseline_scr_mgdl,
  baseline_lactate_imputed = baseline_lactate, lactate_missing_flag = lactate_missing,
  non_renal_sofa_w0 = non_renal_sofa,
  kdigo_stage_48h = kdigo_stage_48h,
  crrt_onset_hr = ifelse(crrt_any == 1 & is.finite(crrt_onset_hr), as.numeric(crrt_onset_hr), NA_real_),
  death_in_hosp = as.integer(death_28d == 1),
  in_hosp_death_hr_from_icu = ifelse(death_28d == 1 & is.finite(outcome_time_hr), as.numeric(outcome_time_hr), NA_real_),
  hosp_disch_hr_from_icu = ifelse(death_28d == 0 & is.finite(outcome_time_hr) & outcome_time_hr == 48, 48.05,
                                  ifelse(is.finite(outcome_time_hr), as.numeric(outcome_time_hr), 672.0)),
  make28_in_hosp = as.integer(make28_composite == 1)
)
ts_ms <- long %>% left_join(df %>% select(cohort_stay_id, non_renal_sofa), by = "cohort_stay_id") %>%
  transmute(
    cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
    scr_mg_dl = scr_mgdl, scr_slope_12h = NA_real_, urine_output_ml = urine_ml_12h,
    urine_rate_ml_kg_h = uo_ml_kg_h, net_fluid_balance_ml = net_fb_ml_12h,
    map_mmhg = map_mmhg, vis_score = vis_score, furosemide_eq_mg = iv_furosemide_eq_mg,
    non_renal_sofa = non_renal_sofa
  )

ef48 <- extract_early_window_features(traj_ms, ts_ms, max_win_idx = 3L, frozen_meds = EARLY$windows[["48h"]]$frozen_meds)$data
fcols17 <- DIRM$feature_cols_17
X17_all <- ef48[, fcols17, drop = FALSE]
for (cn in fcols17) {
  v <- as.numeric(X17_all[[cn]])
  v[!is.finite(v)] <- median(v, na.rm = TRUE); v[!is.finite(v)] <- 0
  X17_all[[cn]] <- v
}
p_c3_48_grf <- as.numeric(predict(EARLY$windows[["48h"]]$forest, newdata = as.matrix(X17_all))$predictions[, "1"])
pred_wide_48 <- data.frame(cohort_stay_id = ef48$cohort_stay_id, p_class3_48h = p_c3_48_grf)

# Use exact prepare_48h_landmark_features() with MIMIC frozen medians
lm48_prep <- prepare_48h_landmark_features(traj_ms, ts_ms, pred_wide_48, frozen_meds = DIRM$frozen_meds_lm48)$data
# Align to explicit landmark_48h_alive_crrt_free == 1 cohort
d48_meta <- df %>% filter(landmark_48h_alive_crrt_free == 1)
lm48_d <- d48_meta %>%
  select(cohort_stay_id, post_48h_new_crrt, crrt_onset_hr, death_28d, outcome_time_hr) %>%
  inner_join(lm48_prep %>% select(-any_of(c("crrt_onset_hr"))), by = "cohort_stay_id")
X17_48 <- X17_all[match(lm48_d$cohort_stay_id, ef48$cohort_stay_id), fcols17, drop = FALSE]

# Outcomes on 48h landmark (28d truncated <=672h, tau=624h, dual competing: death or alive discharge)
t_crrt <- ifelse(lm48_d$post_48h_new_crrt == 1 & is.finite(lm48_d$crrt_onset_hr), as.numeric(lm48_d$crrt_onset_hr), NA_real_)
t_dth  <- ifelse(lm48_d$death_28d == 1 & is.finite(lm48_d$outcome_time_hr), as.numeric(lm48_d$outcome_time_hr), NA_real_)
t_out  <- ifelse(is.finite(lm48_d$outcome_time_hr) & lm48_d$outcome_time_hr > 48, as.numeric(lm48_d$outcome_time_hr), 672.0)
k1 <- is.finite(t_crrt) & t_crrt > 48 & t_crrt <= 672
k2 <- is.finite(t_dth) & t_dth > 48 & t_dth <= 672
k3 <- !k2 & is.finite(t_out) & t_out > 48 & t_out <= 672
t1 <- ifelse(k1, t_crrt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_out, Inf)
tev <- pmin(t1, t2, t3, 672.0)
lm48_d$st48 <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
lm48_d$tm48 <- pmax(0.05, tev - 48.0)
lm48_d$y48  <- as.integer(lm48_d$st48 == 1L)
lm48_d$lead_hr <- ifelse(lm48_d$y48 == 1L, pmax(0.0, t_crrt - 48.0), NA_real_)

predict_fg_frozen <- function(mod_obj, dat_df) {
  Xm <- as.matrix(dat_df[, mod_obj$vars, drop = FALSE])
  lp <- as.numeric(Xm %*% as.numeric(mod_obj$coef))
  prob <- pmin(0.999, pmax(1e-4, 1.0 - exp(-mod_obj$bh0_624 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, prob = prob)
}

pred_glm_coef <- function(cf, dat_df) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(dat_df))
  for (nm in setdiff(names(cf), "(Intercept)")) {
    val <- as.numeric(cf[[nm]])
    if (is.finite(val) && nm %in% names(dat_df)) lp <- lp + val * as.numeric(dat_df[[nm]])
  }
  p <- pmin(0.999, pmax(1e-4, plogis(lp)))
  list(lp = qlogis(p), prob = p)
}

pr_a  <- predict_fg_frozen(DIRM$mod_a_fg, lm48_d)
pr_b  <- predict_fg_frozen(DIRM$mod_b_fg, lm48_d)
pr_c  <- predict_fg_frozen(DIRM$mod_c_fg, lm48_d)
pr_d1 <- pred_glm_coef(DIRM$fit_d1_coef, X17_48)
p_d2_raw <- pmin(0.999, pmax(1e-4, as.numeric(predict(DIRM$fit_d2_grf, newdata = as.matrix(X17_48))$predictions[, "1"])))
pr_d2 <- list(lp = qlogis(p_d2_raw), prob = p_d2_raw)

eval_strat <- function(lbl, pr_obj) {
  prob <- pr_obj$prob; lp <- pr_obj$lp
  n <- length(prob); y <- lm48_d$y48; obs <- sum(y == 1L); exp_n <- sum(prob)
  alert_eval <- function(rate_per1000) {
    k_alert <- max(1L, as.integer(round(n * rate_per1000 / 1000.0)))
    ord <- order(prob, decreasing = TRUE)
    flagged <- rep(FALSE, n); flagged[ord[seq_len(min(k_alert, n))]] <- TRUE
    tp <- sum(flagged & y == 1L); fp <- sum(flagged & y == 0L); fn <- sum(!flagged & y == 1L)
    leads <- lm48_d$lead_hr[flagged & y == 1L]
    list(
      alert_budget_per1000 = rate_per1000,
      tp_per1000 = round(1000.0 * tp / n, 1),
      fp_per1000 = round(1000.0 * fp / n, 1),
      fn_per1000 = round(1000.0 * fn / n, 1),
      ppv_pct = round(if ((tp + fp) > 0) 100.0 * tp / (tp + fp) else NA_real_, 2),
      sensitivity_pct = round(if ((tp + fn) > 0) 100.0 * tp / (tp + fn) else NA_real_, 2),
      lead_time_hr_detected = fmt_med_iqr(leads, 1)
    )
  }
  list(
    strategy = lbl,
    n_lm48_masked = mask_cell(n),
    observed_crrt_masked = mask_cell(obs),
    expected_crrt_pure_frozen = round(exp_n, 2),
    oe_ratio = round(if (exp_n > 0) obs / exp_n else NA_real_, 4),
    brier_score = round(mean((y - prob)^2), 4),
    uno_ipcw_cindex = round(calc_uno_fg_ipcw_cindex(lm48_d$tm48, lm48_d$st48, lp, tau = 624.0), 4),
    harrell_cindex = round(calc_harrell_cindex(lm48_d$tm48, lm48_d$st48, lp), 4),
    workload_100_per1000 = alert_eval(100),
    workload_150_per1000 = alert_eval(150)
  )
}

part3_48h_fair <- list(
  n_lm48_masked = mask_cell(nrow(lm48_d)),
  strategy_a_kdigo_alone = eval_strat("a: 48h KDIGO stage alone (pure frozen Fine-Gray)", pr_a),
  strategy_b_9var_bench  = eval_strat("b: 48h 9-variable benchmark (pure frozen Fine-Gray)", pr_b),
  strategy_c_9var_plus_c3 = eval_strat("c: 9-variable + P(Class 3, 0-48h) (pure frozen Fine-Gray)", pr_c),
  strategy_d1_direct_krt_logistic = eval_strat("d1: Same-input direct KRT Logistic (pure frozen)", pr_d1),
  strategy_d2_direct_krt_grf = eval_strat("d2: Same-input direct KRT GRF (pure frozen)", pr_d2)
)

# --- Write Output JSON (zero forbidden extrema/ID keys) ---
out_payload <- list(
  audit_id = "audit_06_csicu_round2",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = CFG$mode,
  methodology_note = list(
    cpb_source_column = "cpb_minutes (from preprocess.py standardized cohort table)",
    ablation_models_policy = "Strict mode-matched load of Audit 4 frozen 3-marker & 2-marker RDS; silent fallback forbidden.",
    endpoint_48h = "post_48h_new_crrt truncated at 28d (<=672h; tau=624.0h from 48h landmark); death or alive discharge prior to CRRT coded as competing event (status=2L).",
    benchmark_9var_features = paste(DIRM$clin48_vars, collapse = ", "),
    strategies_a_b_c_model = "Frozen MIMIC cmprsk::crr coefficients + Breslow H0(624h) via prepare_48h_landmark_features() (identical to Audit 2, Audit 3 & Audit 5).",
    uno_cindex_function = "calc_uno_fg_ipcw_cindex(time, status, lp, tau=624.0) from src/r/03b_incremental_value_and_bridge.R",
    harrell_cindex_function = "calc_harrell_cindex(time, status, lp) from src/r/03b_incremental_value_and_bridge.R (higher risk = higher C-index, aligned with Uno C)"
  ),
  privacy_guard = list(
    individual_rows_exported = FALSE,
    extrema_excluded = TRUE,
    mask_small_cells = CFG$mask_small_cells,
    continuous_cell_floor = CONT_FLOOR
  ),
  analysis_cohort_n_masked = mask_cell(nrow(df)),
  part1_pre_crrt_pure_renal_and_cpb = list(
    pre_crrt_censored_0_72h_trajectories = pre_crrt_traj,
    lm72_pure_renal_composite_excl_death = pure_renal_lm72_res,
    baseline_overall_and_c3_vs_c1_pairwise = baseline_overall_and_pairwise
  ),
  part2_ablation_posterior_weight_and_etiology = list(
    marker_ablation_frozen_transfer = ablation_csicu,
    lm72_posterior_weighted_parsimonious_sHR = posterior_weighted_csicu,
    etiology_stratification_cs_lcos_vs_ahf = etiology_csicu
  ),
  part3_48h_fair_comparator_and_alert_workload = part3_48h_fair
)

write_json(out_payload, CFG$out_json, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[Audit-06-R] Completed mode=%s | N=%d -> %s\n", CFG$mode, nrow(df), CFG$out_json))
