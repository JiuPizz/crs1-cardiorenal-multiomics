#!/usr/bin/env Rscript
# ==============================================================================
# Audit 4: Class 2 Pre-KRT Censoring, Marker Ablation (3-marker & 2-marker),
#          Real eICU Intake Coverage, and Posterior-Weighted Sensitivity
#
# Read-only audit script. Never modifies existing pipeline outputs or accesses
# /Users/z/Desktop/private_hospital_data/. All counts 1-9 masked as "<10".
#
# Usage:
#   .r-env/bin/Rscript src/audit/audit_04_class2_and_marker_ablation.R --mode mock
#   .r-env/bin/Rscript src/audit/audit_04_class2_and_marker_ablation.R --mode real
# ==============================================================================

suppressPackageStartupMessages({
  library(lcmm)
  library(cmprsk)
  library(survival)
  library(sandwich)
  library(lmtest)
  library(mvtnorm)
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
OUTDIR <- get_arg("--outdir", "results/audit_round2")
MAXITER <- as.integer(get_arg("--maxiter", if (MODE == "mock") "80" else "200"))
NPROC <- as.integer(get_arg("--nproc", if (MODE == "mock") "1" else "4"))
INJECT_MOCK_MISSING <- ("--inject-mock-missing-scruo" %in% args) && (MODE == "mock")
SEED <- 20261216L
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

SMALL_CELL <- 10L
mask_n <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (n > 0L && n < SMALL_CELL) "<10" else n
}

med_iqr_masked <- function(x, digits = 2L) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < SMALL_CELL) return(list(n_masked = mask_n(n), median = NULL, q25 = NULL, q75 = NULL, note = "suppressed (<10)"))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_n(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}

# --- 1. Call shared Python DuckDB prep helper into 0700 temp dir ---
tmp_dir <- tempfile("audit04_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
rc <- system2(py_bin, c("src/audit/audit_round2_prep.py", "--mode", MODE, "--tmp-dir", tmp_dir))
if (rc != 0L) stop("audit_round2_prep.py failed with exit code ", rc)

m_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_krt.parquet")))
e_krt <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_krt_hosp.parquet")))

m_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>%
  left_join(m_krt, by = "cohort_stay_id")
m_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% m_coh$cohort_stay_id)
e_coh <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/cohort_with_traj.parquet"))) %>%
  filter(!is.na(traj_class)) %>%
  left_join(e_krt, by = "cohort_stay_id")
e_lng <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet"))) %>%
  filter(cohort_stay_id %in% e_coh$cohort_stay_id)

if (INJECT_MOCK_MISSING) {
  drop_ids <- head(sort(unique(e_coh$cohort_stay_id)), 2L)
  e_lng$scr_mg_dl[e_lng$cohort_stay_id %in% drop_ids] <- NA_real_
  e_lng$urine_output_ml[e_lng$cohort_stay_id %in% drop_ids] <- NA_real_
  cat("[Audit-04] Mock boundary test: blanked SCr+UO (kept MAP) for 2 mock eICU patients.\n")
}

# --- Helper: Generic closed-form multlcmm posterior for M markers (K=3, random=~1, link="linear") ---
derive_perm_k3 <- function(b) {
  t <- (0:5) / 6
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  new_to_old <- order(sev)
  old_to_new <- integer(3); old_to_new[new_to_old] <- 1:3
  list(new_to_old = new_to_old, old_to_new = old_to_new)
}

closed_form_posterior_m <- function(dat, b, outcome_cols) {
  M <- length(outcome_cols)
  if (length(b) != 10L + 3L * M) stop("Unexpected multlcmm parameter vector length: ", length(b))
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
        mk <- c(mk, rep(k, sum(ok)))
        tt <- c(tt, di$time_12h[ok])
      }
    }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

fit_multlcmm_k3 <- function(long_df, outcome_cols, frozen_params = NULL, maxiter = MAXITER, nproc = NPROC, seed = SEED) {
  prep <- preprocess_longitudinal_panel(long_df, frozen_params = frozen_params)
  dat <- prep$data
  has_obs <- rowSums(!is.na(dat[, outcome_cols, drop = FALSE])) > 0L
  fit_df <- dat[has_obs, , drop = FALSE]
  ids <- sort(unique(fit_df$cohort_stay_id))
  fit_df$subj_int <- match(fit_df$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)

  fixed_fml <- as.formula(paste0(paste(outcome_cols, collapse = " + "), " ~ 1 + time_12h + time_12h_sq"))
  mix_fml <- ~ 1 + time_12h + time_12h_sq
  assign(".a4_fit_df", fit_df, envir = globalenv())
  assign(".a4_fixed_fml", fixed_fml, envir = globalenv())
  assign(".a4_mix_fml", mix_fml, envir = globalenv())
  ctype <- if (nproc > 1L) "PSOCK" else NULL

  m1 <- multlcmm(
    fixed = .a4_fixed_fml, random = ~ 1, subject = "subj_int",
    data = .a4_fit_df, ng = 1, link = "linear",
    maxiter = maxiter, convB = 1e-3, convL = 1e-4, convG = 1e-3,
    nproc = nproc, clustertype = ctype, verbose = FALSE
  )

  run_multistart_k3 <- function(df_use, m1_ref, n_rep = 6L, maxit_init = 25L) {
    assign(".a4_ms_df", df_use, envir = globalenv())
    assign(".a4_m1_ref", m1_ref, envir = globalenv())
    best_m <- tryCatch(
      multlcmm(
        fixed = .a4_fixed_fml, mixture = .a4_mix_fml, random = ~ 1,
        subject = "subj_int", data = .a4_ms_df, ng = 3, link = "linear",
        B = .a4_m1_ref, maxiter = maxit_init, convB = 1e-3, convL = 1e-4, convG = 1e-3, verbose = FALSE
      ),
      error = function(e) NULL
    )
    best_ll <- if (!is.null(best_m) && is.finite(best_m$loglik)) best_m$loglik else -Inf
    for (r in seq_len(n_rep)) {
      cand <- tryCatch(
        multlcmm(
          fixed = .a4_fixed_fml, mixture = .a4_mix_fml, random = ~ 1,
          subject = "subj_int", data = .a4_ms_df, ng = 3, link = "linear",
          B = random(.a4_m1_ref), maxiter = maxit_init, convB = 1e-3, convL = 1e-4, convG = 1e-3, verbose = FALSE
        ),
        error = function(e) NULL
      )
      if (!is.null(cand) && is.finite(cand$loglik) && cand$loglik > best_ll) {
        best_m <- cand; best_ll <- cand$loglik
      }
    }
    if (is.null(best_m)) stop("All multlcmm ng=3 initializations failed.")
    best_m
  }

  n_subj <- length(ids)
  set.seed(seed)
  if (n_subj > 2000L) {
    sub_ids <- sort(sample(seq_len(n_subj), 2000L, replace = FALSE))
    s_df <- fit_df[fit_df$subj_int %in% sub_ids, , drop = FALSE]
    s_df$subj_int <- match(s_df$subj_int, sub_ids)
    assign(".a4_search_df", s_df, envir = globalenv())
    m1_s <- multlcmm(
      fixed = .a4_fixed_fml, random = ~ 1, subject = "subj_int",
      data = .a4_search_df, ng = 1, link = "linear",
      B = m1$best, maxiter = 60L, convB = 1e-3, convL = 1e-4, convG = 1e-3,
      nproc = nproc, clustertype = ctype, verbose = FALSE
    )
    m3_s <- run_multistart_k3(s_df, m1_s, n_rep = 8L, maxit_init = 25L)
    m3 <- multlcmm(
      fixed = .a4_fixed_fml, mixture = .a4_mix_fml, random = ~ 1,
      subject = "subj_int", data = .a4_fit_df, ng = 3, link = "linear",
      B = m3_s$best, maxiter = maxiter, convB = 1e-3, convL = 1e-4, convG = 1e-3,
      nproc = nproc, clustertype = ctype, verbose = FALSE
    )
  } else {
    m3_s <- run_multistart_k3(fit_df, m1, n_rep = if (MODE == "mock") 2L else 5L, maxit_init = 20L)
    m3 <- multlcmm(
      fixed = .a4_fixed_fml, mixture = .a4_mix_fml, random = ~ 1,
      subject = "subj_int", data = .a4_fit_df, ng = 3, link = "linear",
      B = m3_s$best, maxiter = maxiter, convB = 1e-3, convL = 1e-4, convG = 1e-3,
      nproc = nproc, clustertype = ctype, verbose = FALSE
    )
  }

  perm <- derive_perm_k3(m3$best)
  assign_df <- format_posterior_assignments(m3$pprob, id_map, perm, 3L)
  # Verify closed-form posterior agrees with m3$pprob
  cf_pp <- closed_form_posterior_m(fit_df[fit_df$subj_int <= min(25L, n_subj), , drop = FALSE], m3$best, outcome_cols)
  cf_diff <- max(abs(as.matrix(cf_pp[, c("prob1", "prob2", "prob3")]) -
                       as.matrix(m3$pprob[match(cf_pp$subj_int, m3$pprob$subj_int), c("prob1", "prob2", "prob3")])))
  if (!is.finite(cf_diff) || cf_diff > 1e-2) {
    warning(sprintf("Closed-form posterior max abs diff = %.4f", cf_diff))
  }
  list(
    best = m3$best,
    conv = as.integer(m3$conv),
    outcome_cols = outcome_cols,
    perm = perm,
    frozen_params = prep$frozen_params,
    assign = assign_df
  )
}

score_frozen_m <- function(long_df, model_obj) {
  prep <- preprocess_longitudinal_panel(long_df, frozen_params = model_obj$frozen_params)
  dat <- prep$data
  oc <- model_obj$outcome_cols
  has_obs <- rowSums(!is.na(dat[, oc, drop = FALSE])) > 0L
  dat <- dat[has_obs, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id))
  dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  pp <- closed_form_posterior_m(dat, model_obj$best, oc)
  format_posterior_assignments(pp, id_map, model_obj$perm, 3L)
}

# --- Helper: 3x3 Agreement Metrics (Masked) ---
compute_agreement_3x3 <- function(ref_cls, alt_cls) {
  ok <- !is.na(ref_cls) & !is.na(alt_cls)
  r <- as.integer(ref_cls[ok]); a <- as.integer(alt_cls[ok]); n <- length(r)
  tab <- matrix(0L, 3L, 3L, dimnames = list(paste0("Ref_C", 1:3), paste0("Alt_C", 1:3)))
  for (i in 1:3) for (j in 1:3) tab[i, j] <- sum(r == i & a == j)
  po <- sum(diag(tab)) / n
  pe <- sum(rowSums(tab) * colSums(tab)) / (n^2)
  kappa_unw <- if (pe < 1) (po - pe) / (1 - pe) else NA_real_
  w <- outer(1:3, 1:3, function(i, j) 1 - ((i - j) / 2)^2)
  exp_m <- outer(rowSums(tab), colSums(tab)) / n
  kappa_qw <- if (sum(w * exp_m) < n) (sum(w * tab) - sum(w * exp_m)) / (n - sum(w * exp_m)) else NA_real_

  per_class <- setNames(lapply(1:3, function(k) {
    tp <- tab[k, k]; fn <- sum(tab[k, ]) - tp; fp <- sum(tab[, k]) - tp
    rec <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
    prc <- if ((tp + fp) > 0) tp / (tp + fp) else NA_real_
    jac <- if ((tp + fp + fn) > 0) tp / (tp + fp + fn) else NA_real_
    list(recall = round(rec, 4), precision = round(prc, 4), jaccard = round(jac, 4))
  }), paste0("Class_", 1:3))

  mat_masked <- lapply(1:3, function(i) {
    setNames(lapply(1:3, function(j) mask_n(tab[i, j])), paste0("Alt_C", 1:3))
  })
  names(mat_masked) <- paste0("Ref_C", 1:3)

  list(
    n_compared_masked = mask_n(n),
    overall_agreement_pct = round(100 * po, 2),
    unweighted_kappa = round(kappa_unw, 4),
    quadratic_weighted_kappa = round(kappa_qw, 4),
    per_class = per_class,
    transition_matrix_3x3_masked = mat_masked
  )
}

compute_entropy_avepp <- function(assign_df) {
  P <- as.matrix(assign_df[, c("traj_prob_c1", "traj_prob_c2", "traj_prob_c3")])
  P_clip <- pmax(P, 1e-12)
  ent <- 1 + sum(P * log(P_clip)) / (nrow(P) * log(3))
  avepp <- vapply(1:3, function(k) {
    idx <- which(assign_df$traj_class == k)
    if (length(idx) == 0L) NA_real_ else mean(P[idx, k])
  }, numeric(1))
  list(
    n_masked = mask_n(nrow(assign_df)),
    relative_entropy = round(ent, 4),
    min_avepp = round(min(avepp, na.rm = TRUE), 4),
    class_pct = setNames(as.list(round(100 * vapply(1:3, function(k) mean(assign_df$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3))
  )
}

# --- Helper: 72h Landmark Definite Acute KRT (28d, death+discharge competing) ---
build_lm72_krt <- function(coh_df, cls_vec) {
  d <- coh_df
  d$cls_use <- as.integer(cls_vec)
  d$t_krt <- as.numeric(d$acute_krt_onset_hr)
  d$t_death <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), as.numeric(d$in_hosp_death_hr_from_icu), NA_real_)
  d$t_disch <- ifelse(is.finite(d$hosp_disch_hr_from_icu) & d$hosp_disch_hr_from_icu > 0, as.numeric(d$hosp_disch_hr_from_icu),
                      ifelse(is.finite(d$icu_los_hours), as.numeric(d$icu_los_hours), 672.0))
  d$t_exit <- pmin(ifelse(is.finite(d$t_death), d$t_death, Inf), d$t_disch)

  keep <- !is.na(d$cls_use) &
    (is.na(d$t_krt) | d$t_krt > 72.0) &
    (is.na(d$t_death) | d$t_death > 72.0) &
    (d$t_exit > 72.0)
  lm <- d[keep, , drop = FALSE]

  # Truncate strictly at 28d (672h); competing events = death OR alive discharge before KRT
  krt_28 <- is.finite(lm$t_krt) & lm$t_krt > 72.0 & lm$t_krt <= 672.0
  death_28 <- is.finite(lm$t_death) & lm$t_death > 72.0 & lm$t_death <= 672.0
  disch_28 <- is.finite(lm$t_disch) & lm$t_disch > 72.0 & lm$t_disch <= 672.0

  t1 <- ifelse(krt_28, lm$t_krt, Inf)
  t2 <- ifelse(death_28, lm$t_death, Inf)
  t3 <- ifelse(!death_28 & disch_28, lm$t_disch, Inf)
  t_ev <- pmin(t1, t2, t3, 672.0)

  lm$status_dual <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672.0, 1L,
                    ifelse(t2 < t1 & t2 <= t3 & t2 <= 672.0, 2L,
                    ifelse(t3 < t1 & t3 < t2 & t3 <= 672.0, 3L, 0L)))
  lm$time_from_72 <- pmax(0.05, t_ev - 72.0)
  lm$crr_status_dual <- ifelse(lm$status_dual == 1L, 1L, ifelse(lm$status_dual %in% c(2L, 3L), 2L, 0L))
  lm$male <- as.integer(toupper(as.character(lm$gender)) == "M")
  lm$age_10 <- (lm$age_years - 65) / 10
  lm$lact_imp <- ifelse(is.finite(lm$baseline_lactate_imputed), lm$baseline_lactate_imputed,
                        median(lm$baseline_lactate_imputed, na.rm = TRUE))
  lm$sofa0 <- ifelse(is.finite(lm$non_renal_sofa_w0), lm$non_renal_sofa_w0,
                     median(lm$non_renal_sofa_w0, na.rm = TRUE))
  lm$ckd <- as.integer(lm$baseline_ckd_flag == 1)
  lm$shock <- as.integer(lm$has_cardiogenic_shock == 1)
  lm$make28 <- as.integer(lm$make28_in_hosp == 1)
  lm
}

fit_fg_c3_vs_c1 <- function(lm_df) {
  if (nrow(lm_df) < 30L || sum(lm_df$crr_status_dual == 1L) < 5L) {
    return(list(n_masked = mask_n(nrow(lm_df)), events_masked = mask_n(sum(lm_df$crr_status_dual == 1L)), note = "insufficient_events"))
  }
  X <- cbind(
    c2 = as.integer(lm_df$cls_use == 2L),
    c3 = as.integer(lm_df$cls_use == 3L),
    age_10 = lm_df$age_10, male = lm_df$male, ckd = lm_df$ckd,
    shock = lm_df$shock, lact_imp = lm_df$lact_imp, sofa0 = lm_df$sofa0
  )
  fit <- tryCatch(cmprsk::crr(lm_df$time_from_72, lm_df$crr_status_dual, X, failcode = 1, cencode = 0), error = function(e) NULL)
  if (is.null(fit) || !("c3" %in% names(fit$coef)) || !is.finite(fit$coef["c3"])) return(list(n_masked = mask_n(nrow(lm_df)), note = "crr_failed"))
  idx_c3 <- match("c3", names(fit$coef))
  b <- as.numeric(fit$coef[idx_c3]); se <- sqrt(as.numeric(fit$var[idx_c3, idx_c3]))
  list(
    n_masked = mask_n(nrow(lm_df)),
    events_masked = mask_n(sum(lm_df$crr_status_dual == 1L)),
    c3_crude_pct = round(100 * mean(lm_df$crr_status_dual[lm_df$cls_use == 3L] == 1L), 2),
    c1_crude_pct = round(100 * mean(lm_df$crr_status_dual[lm_df$cls_use == 1L] == 1L), 2),
    adj_sHR_c3_vs_c1 = round(exp(b), 3),
    ci_low = round(exp(b - 1.96 * se), 3),
    ci_high = round(exp(b + 1.96 * se), 3),
    p_value = signif(2 * pnorm(-abs(b / se)), 4)
  )
}

# Posterior-weighted (soft-assignment) Fine-Gray (via survival::finegray + coxph) & MAKE-28
fit_posterior_weighted_lm72 <- function(coh_df) {
  lm <- build_lm72_krt(coh_df, coh_df$traj_class)
  hard_fg <- fit_fg_c3_vs_c1(lm)

  # Hard MAKE-28 modified Poisson
  hard_m28 <- tryCatch({
    g <- glm(make28 ~ factor(cls_use) + age_10 + male + ckd + shock + lact_imp + sofa0,
             data = lm, family = poisson(link = "log"))
    vc <- sandwich::vcovHC(g, type = "HC0")
    b <- coef(g)["factor(cls_use)3"]; se <- sqrt(vc["factor(cls_use)3", "factor(cls_use)3"])
    list(adj_RR_c3_vs_c1 = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = "failed"))

  # Expand each patient to 3 rows weighted by traj_prob_c1/c2/c3 (soft assignment)
  exp_df <- bind_rows(
    lm %>% mutate(soft_cls = 1L, post_w = pmax(as.numeric(traj_prob_c1), 1e-6)),
    lm %>% mutate(soft_cls = 2L, post_w = pmax(as.numeric(traj_prob_c2), 1e-6)),
    lm %>% mutate(soft_cls = 3L, post_w = pmax(as.numeric(traj_prob_c3), 1e-6))
  )
  exp_df$soft_cls <- factor(exp_df$soft_cls, levels = c(1L, 2L, 3L))
  exp_df$ev_fac <- factor(exp_df$crr_status_dual, levels = c(0L, 1L, 2L), labels = c("censor", "krt", "comp"))

  soft_fg <- tryCatch({
    fg_dat <- survival::finegray(
      Surv(time_from_72, ev_fac) ~ soft_cls + age_10 + male + ckd + shock + lact_imp + sofa0 + cohort_stay_id,
      data = exp_df, weights = post_w, etype = "krt"
    )
    cf <- survival::coxph(
      Surv(fgstart, fgstop, fgstatus) ~ soft_cls + age_10 + male + ckd + shock + lact_imp + sofa0,
      data = fg_dat, weights = fgwt, cluster = cohort_stay_id, robust = TRUE
    )
    sm <- summary(cf)$coefficients
    b <- sm["soft_cls3", "coef"]; se <- sm["soft_cls3", "robust se"]
    list(adj_sHR_c3_vs_c1 = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = paste("soft_fg_failed:", conditionMessage(e))))

  soft_m28 <- tryCatch({
    g <- suppressWarnings(glm(make28 ~ soft_cls + age_10 + male + ckd + shock + lact_imp + sofa0,
                              data = exp_df, family = poisson(link = "log"), weights = post_w))
    vc <- sandwich::vcovCL(g, cluster = ~cohort_stay_id)
    b <- coef(g)["soft_cls3"]; se <- sqrt(vc["soft_cls3", "soft_cls3"])
    list(adj_RR_c3_vs_c1 = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3),
         ci_high = round(exp(b + 1.96 * se), 3), p_value = signif(2 * pnorm(-abs(b / se)), 4))
  }, error = function(e) list(note = paste("soft_m28_failed:", conditionMessage(e))))

  list(
    n_lm72_masked = mask_n(nrow(lm)),
    hard_assignment = list(acute_krt_28d_dual_comp = hard_fg, make28 = hard_m28),
    posterior_weighted_soft_assignment = list(acute_krt_28d_dual_comp = soft_fg, make28 = soft_m28)
  )
}

# ==============================================================================
# PART 1: Class 2 Early-KRT Confounding & Pre-KRT Censored Trajectories
# ==============================================================================
cat("[Audit-04] Part 1: Early-KRT exclusion refit & pre-KRT censored trajectories...\n"); flush.console()
OC4 <- c("y_scr", "y_uo", "y_fb", "y_map")
m_no_ekrt_ids <- m_coh$cohort_stay_id[is.na(m_coh$acute_krt_onset_hr) | m_coh$acute_krt_onset_hr > 72.0]
e_no_ekrt_ids <- e_coh$cohort_stay_id[is.na(e_coh$acute_krt_onset_hr) | e_coh$acute_krt_onset_hr > 72.0]

fit_m_no_ekrt <- fit_multlcmm_k3(m_lng[m_lng$cohort_stay_id %in% m_no_ekrt_ids, ], OC4, seed = SEED + 1L)
cat("[Audit-04]   1a MIMIC no-early-KRT refit done.\n"); flush.console()
m_cmp <- m_coh %>% filter(cohort_stay_id %in% m_no_ekrt_ids) %>%
  inner_join(fit_m_no_ekrt$assign %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
agree_m_no_ekrt <- compute_agreement_3x3(m_cmp$traj_class, m_cmp$alt_cls)

# eICU: (a) frozen transfer of MIMIC no-early-KRT model; (b) eICU refit excluding early KRT
e_no_ekrt_lng <- e_lng[e_lng$cohort_stay_id %in% e_no_ekrt_ids, ]
e_fz_no_ekrt <- score_frozen_m(e_no_ekrt_lng, fit_m_no_ekrt)
e_cmp_fz <- e_coh %>% filter(cohort_stay_id %in% e_no_ekrt_ids) %>%
  inner_join(e_fz_no_ekrt %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
agree_e_fz_no_ekrt <- compute_agreement_3x3(e_cmp_fz$traj_class, e_cmp_fz$alt_cls)

fit_e_no_ekrt <- fit_multlcmm_k3(e_no_ekrt_lng, OC4, seed = SEED + 2L)
cat("[Audit-04]   1b eICU no-early-KRT refit done.\n"); flush.console()
e_cmp_rf <- e_coh %>% filter(cohort_stay_id %in% e_no_ekrt_ids) %>%
  inner_join(fit_e_no_ekrt$assign %>% select(cohort_stay_id, alt_cls = traj_class), by = "cohort_stay_id")
agree_e_rf_no_ekrt <- compute_agreement_3x3(e_cmp_rf$traj_class, e_cmp_rf$alt_cls)

# Pre-KRT censored 0-72h trajectories (strictly windows completed before acute_krt_onset_hr)
pre_krt_traj_summary <- function(coh_df, lng_df) {
  j <- lng_df %>%
    inner_join(coh_df %>% select(cohort_stay_id, traj_class, acute_krt_onset_hr), by = "cohort_stay_id") %>%
    filter(is.na(acute_krt_onset_hr) | window_end_hr <= acute_krt_onset_hr)
  out <- list()
  for (k in 1:3) {
    dk <- j[j$traj_class == k, , drop = FALSE]
    wins <- lapply(0:5, function(w) {
      dw <- dk[dk$window_idx == w, , drop = FALSE]
      list(
        window_idx = w,
        window_label = sprintf("%d-%dh", w * 12L, (w + 1L) * 12L),
        scr_mg_dl = med_iqr_masked(dw$scr_mg_dl, 2),
        urine_output_ml = med_iqr_masked(dw$urine_output_ml, 0),
        net_fluid_balance_ml = med_iqr_masked(dw$net_fluid_balance_ml, 0),
        map_mmhg = med_iqr_masked(dw$map_mmhg, 1)
      )
    })
    out[[paste0("Class_", k)]] <- wins
  }
  out
}

pre_krt_mimic <- pre_krt_traj_summary(m_coh, m_lng)
pre_krt_eicu  <- pre_krt_traj_summary(e_coh, e_lng)

# Posterior-weighted 72h Landmark sensitivity
pw_mimic <- fit_posterior_weighted_lm72(m_coh)
pw_eicu  <- fit_posterior_weighted_lm72(e_coh)

# ==============================================================================
# PART 2A: Real eICU Structured Intake Coverage Across Hospitals
# ==============================================================================
cat("[Audit-04] Part 2A: eICU real structured intake coverage...\n")
e_pat_intake <- e_lng %>%
  group_by(cohort_stay_id) %>%
  summarise(
    n_win = n(),
    n_in_nonnull = sum(!is.na(fluid_in_ml)),
    n_in_pos = sum(!is.na(fluid_in_ml) & fluid_in_ml > 0),
    any_in_nonnull = as.integer(n_in_nonnull > 0L),
    any_in_pos = as.integer(n_in_pos > 0L),
    .groups = "drop"
  ) %>%
  inner_join(e_coh %>% select(cohort_stay_id, hospitalid, traj_class), by = "cohort_stay_id")

e_hosp_intake <- e_pat_intake %>%
  group_by(hospitalid) %>%
  summarise(
    n_pat = n(),
    pat_nonnull_cov = mean(any_in_nonnull),
    pat_pos_cov = mean(any_in_pos),
    win_nonnull_cov = sum(n_in_nonnull) / sum(n_win),
    .groups = "drop"
  )

high_cov_hosps <- e_hosp_intake$hospitalid[e_hosp_intake$pat_nonnull_cov >= 0.50]
low_cov_hosps  <- e_hosp_intake$hospitalid[e_hosp_intake$pat_nonnull_cov < 0.50]

e_hi <- e_coh[e_coh$hospitalid %in% high_cov_hosps, , drop = FALSE]
e_lo <- e_coh[e_coh$hospitalid %in% low_cov_hosps, , drop = FALSE]

eicu_intake_audit <- list(
  n_hospitals_total = nrow(e_hosp_intake),
  hospital_patient_nonnull_intake_cov = med_iqr_masked(100 * e_hosp_intake$pat_nonnull_cov, 1),
  hospital_patient_positive_intake_cov = med_iqr_masked(100 * e_hosp_intake$pat_pos_cov, 1),
  hospital_window_nonnull_intake_cov = med_iqr_masked(100 * e_hosp_intake$win_nonnull_cov, 1),
  hospitals_nonnull_cov_ge_80pct_masked = mask_n(sum(e_hosp_intake$pat_nonnull_cov >= 0.80)),
  hospitals_nonnull_cov_ge_50pct_masked = mask_n(sum(e_hosp_intake$pat_nonnull_cov >= 0.50)),
  hospitals_nonnull_cov_0pct_masked = mask_n(sum(e_hosp_intake$pat_nonnull_cov == 0.0)),
  hospitals_positive_cov_ge_50pct_masked = mask_n(sum(e_hosp_intake$pat_pos_cov >= 0.50)),
  hospitals_positive_cov_0pct_masked = mask_n(sum(e_hosp_intake$pat_pos_cov == 0.0)),
  stratified_ge50_vs_lt50_nonnull = list(
    high_intake_hospitals = list(
      n_patients_masked = mask_n(nrow(e_hi)),
      class_pct = setNames(as.list(round(100 * vapply(1:3, function(k) mean(e_hi$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)),
      lm72_acute_krt_28d = fit_fg_c3_vs_c1(build_lm72_krt(e_hi, e_hi$traj_class))
    ),
    low_intake_hospitals = list(
      n_patients_masked = mask_n(nrow(e_lo)),
      class_pct = setNames(as.list(round(100 * vapply(1:3, function(k) mean(e_lo$traj_class == k), numeric(1)), 2)), paste0("Class_", 1:3)),
      lm72_acute_krt_28d = fit_fg_c3_vs_c1(build_lm72_krt(e_lo, e_lo$traj_class))
    )
  )
)

# ==============================================================================
# PART 2B: Marker Ablation (4-marker vs 3-marker no-FB vs 2-marker SCr+UO)
# ==============================================================================
cat("[Audit-04] Part 2B: Fitting 3-marker (no FB) and 2-marker (SCr+UO) models...\n")
OC3 <- c("y_scr", "y_uo", "y_map")
OC2 <- c("y_scr", "y_uo")

fit_m3 <- fit_multlcmm_k3(m_lng, OC3, seed = SEED + 11L)
fit_m2 <- fit_multlcmm_k3(m_lng, OC2, seed = SEED + 12L)

e_assign_3m <- score_frozen_m(e_lng, fit_m3)
e_assign_2m <- score_frozen_m(e_lng, fit_m2)

# Save frozen 3-marker & 2-marker parameters ONLY (zero patient data) for Audit 6
saveRDS(
  list(
    meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")),
    model_3marker_no_fb = list(best = fit_m3$best, conv = fit_m3$conv, outcome_cols = fit_m3$outcome_cols, perm = fit_m3$perm, frozen_params = fit_m3$frozen_params),
    model_2marker_scr_uo = list(best = fit_m2$best, conv = fit_m2$conv, outcome_cols = fit_m2$outcome_cols, perm = fit_m2$perm, frozen_params = fit_m2$frozen_params)
  ),
  file = file.path(MODEL_DIR, "audit_04_ablation_models.rds")
)

# 0-48h early classifier AUROC for predicting final Class 3 (trained in MIMIC, frozen in eICU)
# Strictly ID-aligned via inner_join on cohort_stay_id (never positional vectors!)
build_48h_feats <- function(coh_df, lng_df, cls_map_df) {
  stopifnot(is.data.frame(cls_map_df), all(c("cohort_stay_id", "alt_cls") %in% names(cls_map_df)))
  cls_clean <- cls_map_df %>%
    select(cohort_stay_id, alt_cls) %>%
    filter(!is.na(alt_cls)) %>%
    distinct(cohort_stay_id, .keep_all = TRUE)
  w <- lng_df %>% filter(window_idx <= 3L) %>%
    group_by(cohort_stay_id) %>%
    summarise(
      scr_last48 = if (any(is.finite(scr_mg_dl))) scr_mg_dl[max(which(is.finite(scr_mg_dl)))] else NA_real_,
      scr_first = if (any(is.finite(scr_mg_dl))) scr_mg_dl[min(which(is.finite(scr_mg_dl)))] else NA_real_,
      uo_48_ml = if (any(is.finite(urine_output_ml))) sum(urine_output_ml, na.rm = TRUE) else NA_real_,
      fb_48_ml = if (any(is.finite(net_fluid_balance_ml))) sum(net_fluid_balance_ml, na.rm = TRUE) else NA_real_,
      map_48_mean = if (any(is.finite(map_mmhg))) mean(map_mmhg, na.rm = TRUE) else NA_real_,
      vis_48_max = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else 0.0,
      furo_48_mg = if (any(is.finite(furosemide_eq_mg))) sum(furosemide_eq_mg, na.rm = TRUE) else 0.0,
      .groups = "drop"
    )
  d <- coh_df %>% select(cohort_stay_id, age_years, gender, baseline_ckd_flag, has_cardiogenic_shock,
                         baseline_scr_mg_dl, baseline_lactate_imputed, non_renal_sofa_w0, kdigo_stage_48h) %>%
    inner_join(cls_clean, by = "cohort_stay_id") %>%
    mutate(y_c3 = as.integer(alt_cls == 3L), male = as.integer(toupper(as.character(gender)) == "M")) %>%
    left_join(w, by = "cohort_stay_id") %>%
    mutate(scr_delta48 = scr_last48 - scr_first, log_uo48 = log1p(pmax(0, uo_48_ml)), asinh_fb48 = asinh(fb_48_ml / 500))
  d
}

calc_auroc <- function(y, p) {
  ok <- !is.na(y) & is.finite(p); y <- y[ok]; p <- p[ok]
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 3L || n0 < 3L) return(NA_real_)
  r <- rank(p)
  round((sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0), 4)
}

eval_48h_c3_auroc <- function(m_cls_map, e_cls_map) {
  dm <- build_48h_feats(m_coh, m_lng, m_cls_map)
  de <- build_48h_feats(e_coh, e_lng, e_cls_map)
  fcols <- c("age_years", "male", "baseline_ckd_flag", "has_cardiogenic_shock", "baseline_scr_mg_dl",
             "baseline_lactate_imputed", "non_renal_sofa_w0", "kdigo_stage_48h",
             "scr_last48", "scr_delta48", "log_uo48", "asinh_fb48", "map_48_mean", "vis_48_max", "furo_48_mg")
  for (fc in fcols) {
    med <- median(dm[[fc]], na.rm = TRUE); if (!is.finite(med)) med <- 0
    dm[[fc]][!is.finite(dm[[fc]])] <- med
    de[[fc]][!is.finite(de[[fc]])] <- med
  }
  fml <- as.formula(paste("y_c3 ~", paste(fcols, collapse = " + ")))
  g <- suppressWarnings(glm(fml, data = dm, family = binomial()))
  pe <- suppressWarnings(predict(g, newdata = de, type = "response"))
  list(
    auroc = calc_auroc(de$y_c3, pe),
    n_mimic_train_masked = mask_n(nrow(dm)),
    n_evaluated_masked = mask_n(nrow(de))
  )
}

eval_ablation_arm <- function(label, m_assign, e_assign) {
  m_map <- m_assign %>% select(cohort_stay_id, alt_cls = traj_class)
  e_map <- e_assign %>% select(cohort_stay_id, alt_cls = traj_class)
  m_j <- m_coh %>% inner_join(m_map, by = "cohort_stay_id")
  e_j <- e_coh %>% inner_join(e_map, by = "cohort_stay_id")
  auroc_res <- eval_48h_c3_auroc(m_map, e_map)
  list(
    model = label,
    mimic = list(
      n_evaluated_masked = mask_n(nrow(m_j)),
      fit_quality = compute_entropy_avepp(m_assign),
      agreement_vs_4marker = compute_agreement_3x3(m_j$traj_class, m_j$alt_cls),
      lm72_acute_krt_28d = fit_fg_c3_vs_c1(build_lm72_krt(m_j, m_j$alt_cls))
    ),
    eicu_frozen = list(
      n_evaluated_masked = mask_n(nrow(e_j)),
      fit_quality = compute_entropy_avepp(e_assign),
      agreement_vs_4marker = compute_agreement_3x3(e_j$traj_class, e_j$alt_cls),
      lm72_acute_krt_28d = fit_fg_c3_vs_c1(build_lm72_krt(e_j, e_j$alt_cls)),
      early_48h_external_auroc_for_class3 = auroc_res$auroc,
      early_48h_eval_n_masked = auroc_res$n_evaluated_masked
    )
  )
}

m_assign_4m <- m_coh %>% select(cohort_stay_id, traj_class, traj_prob_c1, traj_prob_c2, traj_prob_c3)
e_assign_4m <- e_coh %>% select(cohort_stay_id, traj_class, traj_prob_c1, traj_prob_c2, traj_prob_c3)

ablation_res <- list(
  model_4marker_primary = eval_ablation_arm("4-marker (SCr + UO + NetFB + MAP)", m_assign_4m, e_assign_4m),
  model_3marker_no_fb   = eval_ablation_arm("3-marker (SCr + UO + MAP, no NetFB)", fit_m3$assign, e_assign_3m),
  model_2marker_scr_uo  = eval_ablation_arm("2-marker (SCr + UO only)", fit_m2$assign, e_assign_2m)
)

# --- Assemble & Write Output JSON ---
out_payload <- list(
  audit_id = "audit_04_class2_and_ablation",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  privacy_guard = list(small_cell_threshold = SMALL_CELL, individual_rows_exported = FALSE, extrema_excluded = TRUE),
  part1_class2_early_krt_confounding = list(
    mimic_no_early_krt_refit_vs_primary = agree_m_no_ekrt,
    eicu_no_early_krt_frozen_vs_primary = agree_e_fz_no_ekrt,
    eicu_no_early_krt_refit_vs_primary = agree_e_rf_no_ekrt,
    pre_krt_censored_0_72h_trajectories = list(mimic = pre_krt_mimic, eicu = pre_krt_eicu),
    posterior_weighted_lm72_sensitivity = list(mimic = pw_mimic, eicu = pw_eicu)
  ),
  part2_eicu_real_intake_coverage = eicu_intake_audit,
  part3_marker_ablation_4_vs_3_vs_2 = ablation_res,
  frozen_ablation_models_saved = file.path(MODEL_DIR, "audit_04_ablation_models.rds")
)

out_path <- file.path(OUTDIR, "audit_04_class2_and_ablation.json")
write_json(out_payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[Audit-04] Completed mode=%s -> %s\n", MODE, out_path))
