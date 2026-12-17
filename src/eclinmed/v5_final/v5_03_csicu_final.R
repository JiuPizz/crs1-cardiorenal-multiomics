#!/usr/bin/env Rscript
# ==============================================================================
# v5_03_csicu_final.R — Renji CSICU final precision audit (called ONLY by run_csicu_v5_final.py)
#   1. Preoperative LVEF missingness bias audit (full cohort n=288 & no-early-CRRT n=277):
#      observed vs missing LVEF across age, sex, shock/LCOS, SOFA, CVP, RPP, peak VIS, CPB,
#      trajectory class distribution, CRRT, and 28-day mortality (with p values).
#   2. Complete forensics of Renji v3 combined vs v4 pure-physiological fixed-12h-window
#      KDIGO reclassification on the identical 72-h landmark (real n=266, 65 -> 6 trace):
#      4x5 reclassification matrices (overall & Class 1/2/3), raw urine unit/weight/threshold
#      checks, and exact decomposition of downgrades caused by omitting adjudicated kdigo_stage_48h.
#   3. Unified 48-h evaluation using v5_strict48_models.rds (BOTH frozen A48 [full n=278 &
#      still-in-CSICU-at-48h subset] AND frozen B48_extended + A48 no-SOFA sensitivity),
#      with explicit b_8var labels, 95% CIs, paired deltas, and 200-draw tie-broken workloads.
# ==============================================================================

V4_TAG <- "v5_03-R"
T0_START <- proc.time()[["elapsed"]]
source("src/eclinmed/v4_final/v4_common.R")
suppressPackageStartupMessages({ library(mvtnorm); library(grf) })
install_r_print_guard()
source_functions_only(
  "src/r/01_trajectory_lcmm.R",
  keep = c("compute_relative_entropy", "preprocess_longitudinal_panel", "format_posterior_assignments",
           "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)

IN_DIR     <- get_arg("--in-dir")
OUT_JSON   <- get_arg("--out-json")
MODE       <- tolower(get_arg("--mode", "mock"))
LCMM_JSON  <- get_arg("--lcmm-summary")
S48_RDS    <- get_arg("--strict48-rds")
N_BOOT     <- as.integer(get_arg("--n-boot", "40"))
CORES      <- max(1L, as.integer(get_arg("--cores", "2")))
TIE_DRAWS  <- as.integer(get_arg("--tie-draws", "200"))
MASK_SMALL <- tolower(get_arg("--mask-small-cells", "false")) %in% c("true", "1", "yes")
CONT_FLOOR <- if (MASK_SMALL) 10L else 5L
set.seed(20261217L)

mask_c <- function(n) { n <- as.integer(n); if (is.na(n)) return(NA); if (MASK_SMALL && n > 0L && n < 10L) "<10" else n }
pct_c <- function(k, d) { k <- as.integer(k); d <- as.integer(d); if (is.na(d) || d <= 0L) return(NULL); if (MASK_SMALL && k > 0L && k < 10L) return(NULL); round(100.0 * k / d, 2) }
med_c <- function(x, dig = 1L) {
  x <- as.numeric(x); x <- x[is.finite(x)]; n <- length(x)
  if (n < CONT_FLOOR) return(list(n_masked = mask_c(n), median = NULL, q25 = NULL, q75 = NULL, note = sprintf("suppressed (<%d)", CONT_FLOOR)))
  q <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_c(n), median = round(q[2], dig), q25 = round(q[1], dig), q75 = round(q[3], dig))
}
wx_p <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 2L || length(b) < 2L) return(NULL)
  tryCatch(signif(suppressWarnings(wilcox.test(a, b)$p.value), 4), error = function(e) NULL)
}
fi_p <- function(tab) {
  if (nrow(tab) < 2L || ncol(tab) < 2L || sum(tab) == 0L) return(NULL)
  tryCatch(signif(fisher.test(tab, simulate.p.value = (nrow(tab) > 2L || ncol(tab) > 2L))$p.value, 4), error = function(e) NULL)
}

cohort <- as.data.frame(nanoparquet::read_parquet(file.path(IN_DIR, "cohort.parquet")))
long   <- as.data.frame(nanoparquet::read_parquet(file.path(IN_DIR, "long.parquet")))
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

S48 <- readRDS(S48_RDS)
if (!identical(S48$meta$execution_mode, MODE)) stop("Mode mismatch in v5_strict48_models.rds; refusing silent fallback.")
if (!identical(S48$meta$schema, "v5_unified_48h_A48_B48")) stop("Unexpected schema in v5_strict48_models.rds.")

# Frozen 4-marker trajectory assignment
frozen <- fromJSON(LCMM_JSON, simplifyVector = FALSE)
OUTCOMES4 <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN4 <- as.numeric(unlist(frozen$frozen_model_coefficients))
FROZEN_STD4 <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd), severity_sign = as.numeric(p$severity_sign))
})
derive_perm_k3 <- function(b) {
  t <- (0:5) / 6; beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  ord <- order(as.numeric(beta %*% c(1, mean(t), mean(t^2)))); o2n <- integer(3); o2n[ord] <- 1:3
  list(new_to_old = ord, old_to_new = o2n)
}
post_m <- function(dat, b, ocols) {
  M <- length(ocols); pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  se <- b[11:(10L + M)]; L1 <- b[seq(11L + M, 10L + 3L * M, by = 2L)]; L2 <- b[seq(12L + M, 10L + 3L * M, by = 2L)]
  ids <- sort(unique(dat$subj_int))
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]; z <- numeric(0); mk <- integer(0); tt <- numeric(0)
    for (k in seq_len(M)) { ok <- !is.na(di[[ocols[k]]]); if (any(ok)) { z <- c(z, (di[[ocols[k]]][ok] - L1[k]) / L2[k]); mk <- c(mk, rep(k, sum(ok))); tt <- c(tt, di$time_12h[ok]) } }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}
long_m <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
                             scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg)
dat4 <- preprocess_longitudinal_panel(long_m, frozen_params = FROZEN_STD4)$data
dat4 <- dat4[rowSums(!is.na(dat4[, OUTCOMES4, drop = FALSE])) > 0L, , drop = FALSE]
ids4 <- sort(unique(dat4$cohort_stay_id)); dat4$subj_int <- match(dat4$cohort_stay_id, ids4)
assign4 <- format_posterior_assignments(post_m(dat4, B_FROZEN4, OUTCOMES4), data.frame(subj_int = seq_along(ids4), cohort_stay_id = ids4), derive_perm_k3(B_FROZEN4), 3L)

hemo_all <- long %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
  .groups = "drop"
)
df <- cohort %>%
  inner_join(assign4 %>% select(cohort_stay_id, traj_class, traj_prob_c3), by = "cohort_stay_id") %>%
  left_join(hemo_all, by = "cohort_stay_id")

# ==============================================================================
# PART 1: Preoperative LVEF Missingness Bias Audit (full n=288 & no-early-CRRT n=277)
# ==============================================================================
log_ts("Part 1: Renji preoperative LVEF missingness bias audit (full & no-early-CRRT cohorts)...")
audit_lvef_missing <- function(d_in, lbl) {
  obs <- is.finite(d_in$baseline_lvef_pct)
  g1 <- d_in[obs, , drop = FALSE]; g0 <- d_in[!obs, , drop = FALSE]
  cont_row <- function(col, dig = 1L) {
    list(lvef_observed = med_c(g1[[col]], dig), lvef_missing = med_c(g0[[col]], dig),
         wilcoxon_p = wx_p(g1[[col]], g0[[col]]))
  }
  bin_row <- function(col) {
    k1 <- sum(g1[[col]] == 1, na.rm = TRUE); n1 <- sum(!is.na(g1[[col]]))
    k0 <- sum(g0[[col]] == 1, na.rm = TRUE); n0 <- sum(!is.na(g0[[col]]))
    tab <- matrix(c(k1, n1 - k1, k0, n0 - k0), nrow = 2L, byrow = TRUE)
    list(
      lvef_observed = list(n_events_masked = mask_c(k1), n_eval_masked = mask_c(n1), pct = pct_c(k1, n1)),
      lvef_missing  = list(n_events_masked = mask_c(k0), n_eval_masked = mask_c(n0), pct = pct_c(k0, n0)),
      fisher_p = fi_p(tab)
    )
  }
  cls_tab <- table(factor(ifelse(obs, "obs", "miss"), levels = c("obs", "miss")), factor(d_in$traj_class, levels = 1:3))
  cls_dist <- list(
    lvef_observed = setNames(lapply(1:3, function(k) list(n_masked = mask_c(cls_tab["obs", k]), pct = pct_c(cls_tab["obs", k], nrow(g1)))), paste0("Class_", 1:3)),
    lvef_missing  = setNames(lapply(1:3, function(k) list(n_masked = mask_c(cls_tab["miss", k]), pct = pct_c(cls_tab["miss", k], nrow(g0)))), paste0("Class_", 1:3)),
    fisher_p = fi_p(cls_tab)
  )
  # Post-72h CRRT among 72-h landmark subset
  l72 <- d_in[d_in$landmark_72h_alive_crrt_free == 1, , drop = FALSE]
  l_obs <- is.finite(l72$baseline_lvef_pct)
  lk1 <- sum(l72$post_72h_new_crrt[l_obs] == 1, na.rm = TRUE); ln1 <- sum(l_obs)
  lk0 <- sum(l72$post_72h_new_crrt[!l_obs] == 1, na.rm = TRUE); ln0 <- sum(!l_obs)
  lm72_crrt <- list(
    lvef_observed = list(events_masked = mask_c(lk1), n_lm72_masked = mask_c(ln1), pct = pct_c(lk1, ln1)),
    lvef_missing  = list(events_masked = mask_c(lk0), n_lm72_masked = mask_c(ln0), pct = pct_c(lk0, ln0)),
    fisher_p = fi_p(matrix(c(lk1, ln1 - lk1, lk0, ln0 - lk0), nrow = 2L, byrow = TRUE))
  )
  list(
    cohort_label = lbl,
    n_total_masked = mask_c(nrow(d_in)),
    n_lvef_observed_masked = mask_c(nrow(g1)), pct_lvef_observed = pct_c(nrow(g1), nrow(d_in)),
    n_lvef_missing_masked = mask_c(nrow(g0)), pct_lvef_missing = pct_c(nrow(g0), nrow(d_in)),
    continuous_comparisons = list(
      age_yr = cont_row("age_yr", 0L),
      non_renal_sofa = cont_row("non_renal_sofa", 0L),
      baseline_scr_mgdl = cont_row("baseline_scr_mgdl", 2L),
      baseline_ntprobnp_pgml = cont_row("baseline_np_pgml", 0L),
      invasive_cvp_mmhg = cont_row("cvp_med", 1L),
      rpp_mmhg = cont_row("rpp_med", 1L),
      peak_vis_score = cont_row("vis_peak", 1L),
      cpb_minutes = cont_row("cpb_minutes", 0L)
    ),
    binary_comparisons = list(
      male_sex = bin_row("male"),
      shock_or_lcos = bin_row("shock_or_lcos"),
      cardiogenic_shock = bin_row("cardiogenic_shock"),
      crrt_any_28d = bin_row("crrt_any"),
      death_28d = bin_row("death_28d")
    ),
    post_72h_crrt_among_lm72 = lm72_crrt,
    trajectory_class_distribution = cls_dist
  )
}

no_early <- df %>% filter(crrt_any == 0 | is.na(crrt_onset_hr) | crrt_onset_hr > 72.0)
part1_lvef <- list(
  full_cohort = audit_lvef_missing(df, "Full CSICU analysis cohort (real n=288)"),
  excl_early_crrt_le72h = audit_lvef_missing(no_early, "Excluding <=72 h CRRT (real n=277)")
)

# ==============================================================================
# PART 2: Renji v3 vs v4 KDIGO 2-3 Reclassification Forensics (65 -> 6 trace!)
# ==============================================================================
log_ts("Part 2: Forensics of Renji v3 combined vs v4 pure-physiological fixed-12h-window KDIGO (n=266)...")
kd_forensics <- long %>%
  inner_join(cohort %>% select(cohort_stay_id, baseline_scr_mgdl, weight_kg, crrt_any, crrt_onset_hr, kdigo_stage_48h, kdigo_stage_7d), by = "cohort_stay_id") %>%
  arrange(cohort_stay_id, window_idx) %>%
  group_by(cohort_stay_id) %>%
  summarise(
    scr_eval = as.integer(is.finite(first(baseline_scr_mgdl)) && first(baseline_scr_mgdl) > 0 && any(is.finite(scr_mgdl))),
    scr_stg72 = {
      b <- first(baseline_scr_mgdl); s <- scr_mgdl; w <- window_idx
      if (!is.finite(b) || b <= 0 || !any(is.finite(s))) NA_integer_ else {
        pk <- max(s, na.rm = TRUE); r48 <- FALSE
        for (i in seq_along(s)) {
          if (!is.finite(s[i])) next
          pv <- c(b, s[seq_len(i - 1L)][which((w[i] - w[seq_len(i - 1L)]) <= 4L)])
          pv <- pv[is.finite(pv)]; if (length(pv) && (s[i] - min(pv)) >= 0.3) r48 <- TRUE
        }
        if (pk / b >= 3.0 || (pk >= 4.0 && (r48 || pk / b >= 1.5))) 3L else if (pk / b >= 2.0) 2L else if (pk / b >= 1.5 || r48) 1L else 0L
      }
    },
    uo_eval = as.integer(any(is.finite(uo_ml_kg_h))),
    n_uo_ml_nonmiss_windows = sum(is.finite(urine_ml_12h)),
    n_uo_rate_nonmiss_windows = sum(is.finite(uo_ml_kg_h)),
    lowest_12h_uo_rate = if (any(is.finite(uo_ml_kg_h))) min(uo_ml_kg_h, na.rm = TRUE) else NA_real_,
    med_12h_uo_rate = if (any(is.finite(uo_ml_kg_h))) median(uo_ml_kg_h, na.rm = TRUE) else NA_real_,
    any_12h_uo_lt05 = as.integer(any(is.finite(uo_ml_kg_h) & uo_ml_kg_h < 0.5)),
    any_12h_uo_lt03 = as.integer(any(is.finite(uo_ml_kg_h) & uo_ml_kg_h < 0.3)),
    any_12h_uo_lt005 = as.integer(any(is.finite(uo_ml_kg_h) & uo_ml_kg_h < 0.05)),
    uo_stg72 = {
      u <- uo_ml_kg_h
      if (!any(is.finite(u))) NA_integer_ else {
        s3a <- any(is.finite(u) & u < 0.05)
        s3b <- length(u) >= 2L && any(vapply(2:length(u), function(i) is.finite(u[i - 1L]) && is.finite(u[i]) && ((u[i - 1L] + u[i]) / 2) < 0.3, logical(1)))
        s2  <- any(is.finite(u) & u < 0.5)
        if (s3a || s3b) 3L else if (s2) 2L else 0L
      }
    },
    crrt_stg72 = if (first(crrt_any) == 1 && is.finite(first(crrt_onset_hr)) && first(crrt_onset_hr) <= 72.0) 3L else 0L,
    kd48_wb = first(kdigo_stage_48h),
    kd7d_wb = first(kdigo_stage_7d),
    .groups = "drop"
  ) %>%
  mutate(
    v3_combined_kd72 = pmax(ifelse(is.na(scr_stg72), 0L, scr_stg72), ifelse(is.na(uo_stg72), 0L, uo_stg72),
                            crrt_stg72, ifelse(is.finite(kd48_wb), as.integer(kd48_wb), 0L)),
    v4_phys_12h_kd72 = ifelse(scr_eval == 0L & uo_eval == 0L, NA_integer_,
                              pmax(ifelse(is.na(scr_stg72), -1L, scr_stg72), ifelse(is.na(uo_stg72), -1L, uo_stg72)))
  )

df_kd <- df %>% left_join(kd_forensics, by = "cohort_stay_id")

reclass_audit <- function(d_sub, ev_col, lbl) {
  v3_l <- as.character(d_sub$v3_combined_kd72)
  v4_l <- ifelse(is.na(d_sub$v4_phys_12h_kd72), "not_assessable", as.character(d_sub$v4_phys_12h_kd72))
  mk_mat <- function(idx) {
    a <- v3_l[idx]; b <- v4_l[idx]
    r_lv <- c("0", "1", "2", "3"); c_lv <- c("0", "1", "2", "3", "not_assessable")
    setNames(lapply(r_lv, function(rv) setNames(lapply(c_lv, function(cv) mask_c(sum(a == rv & b == cv))), c_lv)), paste0("v3_stage_", r_lv))
  }
  by_cls_mat <- setNames(lapply(1:3, function(k) mk_mat(which(d_sub$traj_class == k))), paste0("Class_", 1:3))

  v3_23 <- d_sub$v3_combined_kd72 %in% c(2L, 3L)
  v4_23 <- !is.na(d_sub$v4_phys_12h_kd72) & d_sub$v4_phys_12h_kd72 %in% c(2L, 3L)
  downgraded <- v3_23 & !v4_23
  kd48_driven <- downgraded & is.finite(d_sub$kd48_wb) & d_sub$kd48_wb >= 2 &
                 (is.na(d_sub$scr_stg72) | d_sub$scr_stg72 < 2L) & (is.na(d_sub$uo_stg72) | d_sub$uo_stg72 < 2L) &
                 d_sub$crrt_stg72 < 2L
  crrt_driven <- downgraded & d_sub$crrt_stg72 >= 2L &
                 (is.na(d_sub$scr_stg72) | d_sub$scr_stg72 < 2L) & (is.na(d_sub$uo_stg72) | d_sub$uo_stg72 < 2L)

  stage23_by_cls <- function(fl) {
    setNames(lapply(1:3, function(k) {
      w <- fl & d_sub$traj_class == k
      list(n_masked = mask_c(sum(w)), crrt_events_masked = mask_c(sum(w & d_sub[[ev_col]] == 1, na.rm = TRUE)),
           crrt_pct = pct_c(sum(w & d_sub[[ev_col]] == 1, na.rm = TRUE), sum(w)))
    }), paste0("Class_", 1:3))
  }

  # Raw urine unit, weight & 12h-window threshold audit on the patients in d_sub
  l_sub <- long %>% filter(cohort_stay_id %in% d_sub$cohort_stay_id)
  u_ml <- l_sub$urine_ml_12h[is.finite(l_sub$urine_ml_12h)]
  u_rt <- l_sub$uo_ml_kg_h[is.finite(l_sub$uo_ml_kg_h)]

  list(
    subset = lbl,
    n_masked = mask_c(nrow(d_sub)),
    matrix_4x5_overall_v3_rows_vs_v4_cols = mk_mat(seq_len(nrow(d_sub))),
    matrix_4x5_by_class = by_cls_mat,
    stage23_counts_and_crrt_comparison = list(
      v3_combined_stage23_total_masked = mask_c(sum(v3_23)),
      v4_phys_12h_stage23_total_masked = mask_c(sum(v4_23)),
      v3_combined_stage23_by_class = stage23_by_cls(v3_23),
      v4_phys_12h_stage23_by_class = stage23_by_cls(v4_23)
    ),
    downgrade_forensics_v3_stage23_to_v4_lt2 = list(
      total_downgraded_masked = mask_c(sum(downgraded)),
      downgraded_by_class_masked = setNames(lapply(1:3, function(k) mask_c(sum(downgraded & d_sub$traj_class == k))), paste0("Class_", 1:3)),
      solely_due_to_omitting_adjudicated_kdigo_stage_48h_masked = mask_c(sum(kd48_driven)),
      solely_due_to_omitting_crrt_le72h_trigger_masked = mask_c(sum(crrt_driven)),
      downgraded_with_weight_missing_blocking_uo_masked = mask_c(sum(downgraded & !is.finite(d_sub$weight_kg))),
      downgraded_lowest_12h_uo_rate_med_iqr = med_c(d_sub$lowest_12h_uo_rate[downgraded], 2L),
      downgraded_had_any_12h_window_uo_lt05_masked = mask_c(sum(downgraded & d_sub$any_12h_uo_lt05 == 1L)),
      component_distributions_among_all = list(
        kdigo_stage_48h_ge2_masked = mask_c(sum(is.finite(d_sub$kd48_wb) & d_sub$kd48_wb >= 2)),
        kdigo_stage_7d_ge2_masked  = mask_c(sum(is.finite(d_sub$kd7d_wb) & d_sub$kd7d_wb >= 2)),
        scr_stg72_ge2_masked       = mask_c(sum(!is.na(d_sub$scr_stg72) & d_sub$scr_stg72 >= 2L)),
        uo_stg72_12h_fixed_ge2_masked = mask_c(sum(!is.na(d_sub$uo_stg72) & d_sub$uo_stg72 >= 2L))
      )
    ),
    urine_unit_weight_and_12h_threshold_audit = list(
      weight_kg_nonmissing_patients_masked = mask_c(sum(is.finite(d_sub$weight_kg))),
      weight_kg_missing_patients_masked = mask_c(sum(!is.finite(d_sub$weight_kg))),
      weight_kg_med_iqr = med_c(d_sub$weight_kg, 1L),
      urine_ml_12h_window_med_iqr = med_c(u_ml, 0L),
      urine_ml_12h_windows_nonmissing_masked = mask_c(length(u_ml)),
      urine_ml_12h_windows_zero_masked = mask_c(sum(u_ml == 0)),
      urine_ml_12h_windows_lt300ml_masked = mask_c(sum(u_ml < 300)),
      uo_ml_kg_h_window_med_iqr = med_c(u_rt, 2L),
      lowest_12h_window_uo_rate_by_class_med_iqr = setNames(lapply(1:3, function(k) med_c(d_sub$lowest_12h_uo_rate[d_sub$traj_class == k], 2L)), paste0("Class_", 1:3)),
      patients_any_12h_window_uo_lt05_masked = mask_c(sum(d_sub$any_12h_uo_lt05 == 1L)),
      patients_any_12h_window_uo_lt03_masked = mask_c(sum(d_sub$any_12h_uo_lt03 == 1L)),
      patients_any_12h_window_uo_lt005_masked = mask_c(sum(d_sub$any_12h_uo_lt005 == 1L)),
      unit_plausibility_note = "preprocess.py computes uo_ml_kg_h = urine_ml_12h / (weight_kg * 12.0); window median urine_ml_12h in ~500-2000 mL range confirms 12-h volume units. Fixed 12-h blocks smooth transient 6-h or cross-boundary 12-h oliguria captured by bedside-adjudicated kdigo_stage_48h."
    )
  )
}

part2_reclass <- list(
  lm72_cohort_n266 = reclass_audit(df_kd %>% filter(landmark_72h_alive_crrt_free == 1), "post_72h_new_crrt", "72-h landmark cohort (real n=266)"),
  full_cohort_n288 = reclass_audit(df_kd, "crrt_any", "Full analysis cohort (real n=288)")
)

# ==============================================================================
# PART 3: Unified 48-h Evaluation using v5_strict48_models.rds (A48 + B48_extended)
# ==============================================================================
log_ts("Part 3: Evaluating v5_strict48_models.rds (Suite A48 & Suite B48_extended + A48 no-SOFA) on Renji...")
w03 <- long %>% filter(window_idx %in% 0:3) %>% inner_join(df %>% select(cohort_stay_id, baseline_scr_mgdl), by = "cohort_stay_id") %>% arrange(cohort_stay_id, window_idx)
scr48 <- w03 %>% group_by(cohort_stay_id) %>% summarise(
  scr_first_s48 = { v <- scr_mgdl[is.finite(scr_mgdl)]; if (length(v)) v[1L] else NA_real_ },
  scr_last_s48  = { v <- scr_mgdl[is.finite(scr_mgdl)]; if (length(v)) v[length(v)] else NA_real_ },
  scr_slope_win4_s48 = {
    locf <- first(baseline_scr_mgdl); diffs <- numeric(0)
    for (val in scr_mgdl) if (is.finite(val)) { if (is.finite(locf)) diffs <- c(diffs, val - locf); locf <- val }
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
fm <- S48$frozen_meds; d48 <- df %>% left_join(scr48, by = "cohort_stay_id")
bc <- ifelse(is.finite(d48$baseline_scr_mgdl) & d48$baseline_scr_mgdl > 0, d48$baseline_scr_mgdl, fm$base_scr)
fc <- ifelse(is.finite(d48$scr_first_s48) & d48$scr_first_s48 > 0, d48$scr_first_s48, bc)
lc <- ifelse(is.finite(d48$scr_last_s48) & d48$scr_last_s48 > 0, d48$scr_last_s48, bc)
feat_r <- data.frame(
  cohort_stay_id = d48$cohort_stay_id,
  age_10 = ifelse(is.finite(d48$age_yr), d48$age_yr / 10.0, 6.5),
  male = as.numeric(d48$male == 1),
  lac_imp = ifelse(is.finite(d48$baseline_lactate), d48$baseline_lactate, fm$lac),
  lac_miss = as.numeric(!is.finite(d48$baseline_lactate)),
  sofa48 = ifelse(is.finite(d48$non_renal_sofa), d48$non_renal_sofa, fm$sofa48),
  sofa0  = ifelse(is.finite(d48$non_renal_sofa), d48$non_renal_sofa, fm$sofa0),
  kdigo48 = ifelse(is.finite(d48$kdigo_stage_48h), pmin(3.0, pmax(0.0, d48$kdigo_stage_48h)), 0.0),
  log_base_scr = log(pmax(bc, 0.2)), log_last_scr = log(pmax(lc, 0.2)),
  delta_scr_vs_base = lc - bc, delta_scr_in_win = lc - fc,
  scr_slope_subwin = ifelse(is.finite(d48$scr_slope_win4_s48), d48$scr_slope_win4_s48, 0.0),
  scr_slope_win4   = ifelse(is.finite(d48$scr_slope_win4_s48), d48$scr_slope_win4_s48, 0.0),
  log1p_uo = log1p(pmax(0.0, ifelse(is.finite(d48$uo_48h_s48_ml), d48$uo_48h_s48_ml, fm$uo_ml)) / 100.0),
  uo_rate  = ifelse(is.finite(d48$uo_rate_48h_s48), pmax(0.0, d48$uo_rate_48h_s48), fm$uo_rt),
  asinh_fb = asinh(ifelse(is.finite(d48$net_fb_48h_s48_ml), d48$net_fb_48h_s48_ml, fm$fb_ml) / 500.0),
  map_10   = ifelse(is.finite(d48$map_mean_s48), d48$map_mean_s48, fm$map) / 10.0,
  asinh_vis = asinh(pmax(0.0, ifelse(is.finite(d48$vis_max_s48), d48$vis_max_s48, 0.0)) / 10.0),
  log1p_furo = log1p(pmax(0.0, ifelse(is.finite(d48$furo_sum_s48), d48$furo_sum_s48, 0.0)) / 40.0),
  stringsAsFactors = FALSE
)

pred_fg <- function(obj, d) { lp <- as.numeric(as.matrix(d[, obj$vars, drop = FALSE]) %*% as.numeric(obj$coef)); list(lp = lp, prob = pmin(0.999, pmax(1e-5, 1 - exp(-obj$bh0_624 * exp(pmin(pmax(lp, -8), 8)))))) }
pred_lr <- function(cf, d) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(d))
  for (nm in setdiff(names(cf), "(Intercept)")) { v <- as.numeric(cf[[nm]]); if (is.finite(v) && nm %in% names(d)) lp <- lp + v * as.numeric(d[[nm]]) }
  p <- pmin(0.999, pmax(1e-5, plogis(lp))); list(lp = qlogis(p), prob = p)
}
eval_tie <- function(y, prob, lead_hr, budget, sd0) {
  n <- length(y); k <- max(1L, as.integer(round(n * budget / 1000))); cutv <- sort(prob, decreasing = TRUE)[min(k, n)]
  mat <- matrix(NA_real_, nrow = TIE_DRAWS, ncol = 6L)
  for (r in seq_len(TIE_DRAWS)) {
    set.seed(sd0 + r); fl <- rank(-prob, ties.method = "random") <= k
    tp <- sum(fl & y == 1L); fp <- sum(fl & y == 0L); fn <- sum(!fl & y == 1L)
    lds <- lead_hr[fl & y == 1L & is.finite(lead_hr)]
    mat[r, ] <- c(1000 * tp / n, 1000 * fp / n, 1000 * fn / n,
                  if (tp + fp > 0) 100 * tp / (tp + fp) else NA_real_,
                  if (tp + fn > 0) 100 * tp / (tp + fn) else NA_real_,
                  if (length(lds) >= CONT_FLOOR) median(lds) else NA_real_)
  }
  fc <- function(j, dg = 2L) { v <- mat[, j]; v <- v[is.finite(v)]; if (!length(v)) return(list(mean = NULL, ci_low = NULL, ci_high = NULL))
    q <- quantile(v, c(0.025, 0.975)); list(mean = round(mean(v), dg), ci_low = round(unname(q[1]), dg), ci_high = round(unname(q[2]), dg)) }
  list(alert_budget_per1000 = budget, n_random_tie_draws = TIE_DRAWS, n_tied_at_cutoff_masked = mask_c(sum(abs(prob - cutv) <= 1e-12)),
       tp_per1000 = fc(1), fp_per1000 = fc(2), fn_per1000 = fc(3), ppv_pct = fc(4), sensitivity_pct = fc(5), median_lead_time_hr = fc(6, 1))
}

eval_renji_v5_bundle <- function(bundle, lbl, icu_only_boundary = FALSE, seed0 = 5000L) {
  p_c3 <- pmin(0.995, pmax(0.005, as.numeric(predict(bundle$stage1_grf, newdata = as.matrix(feat_r[, bundle$stage1_feature_cols, drop = FALSE]))$predictions[, "1"])))
  y_c3 <- as.integer(d48$traj_class == 3L)
  fr <- feat_r; fr$logit_p_c3_48h <- qlogis(p_c3)

  if (icu_only_boundary) {
    idx48 <- which(d48$landmark_48h_alive_crrt_free == 1 & is.finite(d48$icu_los_hr) & d48$icu_los_hr > 48.0)
  } else {
    idx48 <- which(d48$landmark_48h_alive_crrt_free == 1)
  }
  dm <- d48[idx48, , drop = FALSE]; fm48 <- fr[idx48, , drop = FALSE]
  t_crrt <- ifelse(dm$post_48h_new_crrt == 1 & is.finite(dm$crrt_onset_hr), as.numeric(dm$crrt_onset_hr), NA_real_)
  t_dth  <- ifelse(dm$death_28d == 1 & is.finite(dm$outcome_time_hr), as.numeric(dm$outcome_time_hr), NA_real_)
  if (icu_only_boundary) {
    icu_l <- as.numeric(dm$icu_los_hr)
    t_crrt <- ifelse(is.finite(t_crrt) & t_crrt <= icu_l + 1e-6, t_crrt, NA_real_)
    t_dth_i <- ifelse(is.finite(t_dth) & t_dth <= icu_l + 1.0, t_dth, NA_real_)
    t_ex_i  <- ifelse(is.na(t_dth_i), icu_l, NA_real_)
    t1 <- ifelse(is.finite(t_crrt) & t_crrt > 48 & t_crrt <= 672, t_crrt, Inf)
    t2 <- ifelse(is.finite(t_dth_i) & t_dth_i > 48 & t_dth_i <= 672, t_dth_i, Inf)
    t3 <- ifelse(is.finite(t_ex_i)  & t_ex_i  > 48 & t_ex_i  <= 672, t_ex_i,  Inf)
  } else {
    t_out <- ifelse(is.finite(dm$outcome_time_hr) & dm$outcome_time_hr > 48, as.numeric(dm$outcome_time_hr), 672.0)
    t1 <- ifelse(is.finite(t_crrt) & t_crrt > 48 & t_crrt <= 672, t_crrt, Inf)
    t2 <- ifelse(is.finite(t_dth)  & t_dth  > 48 & t_dth  <= 672, t_dth,  Inf)
    t3 <- ifelse(!is.finite(t2) & is.finite(t_out) & t_out > 48 & t_out <= 672, t_out, Inf)
  }
  tev <- pmin(t1, t2, t3, 672.0)
  st48 <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
  tm48 <- pmax(0.05, tev - 48.0); y48 <- as.integer(st48 == 1L)
  lead <- ifelse(y48 == 1L, pmax(0.0, t_crrt - 48.0), NA_real_)
  sn <- bundle$strategy_names
  p2  <- pmin(0.999, pmax(1e-5, as.numeric(predict(bundle$fit_d2,  newdata = as.matrix(fm48[, bundle$direct_vars, drop = FALSE]))$predictions[, "1"])))
  p2p <- pmin(0.999, pmax(1e-5, as.numeric(predict(bundle$fit_d2p, newdata = as.matrix(fm48[, bundle$direct_plus_vars, drop = FALSE]))$predictions[, "1"])))
  pr <- setNames(list(pred_fg(bundle$mod_a, fm48), pred_fg(bundle$mod_b, fm48), pred_fg(bundle$mod_c, fm48),
                      pred_lr(bundle$d1_coef, fm48), list(lp = qlogis(p2), prob = p2), list(lp = qlogis(p2p), prob = p2p)), sn)
  pairs <- list(c_vs_a = c(sn[1], sn[3]), c_vs_b = c(sn[2], sn[3]), d2_all_vs_c = c(sn[3], sn[5]), d2_all_plus_pC3_vs_d2_all = c(sn[5], sn[6]))
  n48 <- nrow(dm)
  ev_idx <- function(idx) {
    if (sum(y48[idx] == 1L) < 2L || sum(y48[idx] == 0L) < 2L) return(NULL)
    sg <- lapply(sn, function(s) {
      c(uno_c = calc_uno_fg_ipcw_cindex(tm48[idx], st48[idx], pr[[s]]$lp[idx], tau = 624.0),
        harrell_c = calc_harrell_cindex(tm48[idx], st48[idx], pr[[s]]$lp[idx]),
        calc_cal_metrics(y48[idx], pr[[s]]$prob[idx]),
        dca5 = calc_dca_nb(y48[idx], pr[[s]]$prob[idx], 0.05),
        dca10 = calc_dca_nb(y48[idx], pr[[s]]$prob[idx], 0.10),
        dca15 = calc_dca_nb(y48[idx], pr[[s]]$prob[idx], 0.15))
    }); names(sg) <- sn
    dl <- lapply(pairs, function(pp) {
      a <- pp[1]; b <- pp[2]; ni <- calc_cnri_idi(y48[idx], pr[[a]]$prob[idx], pr[[b]]$prob[idx])
      c(delta_uno_c = unname(sg[[b]]["uno_c"] - sg[[a]]["uno_c"]), delta_brier = unname(sg[[b]]["brier"] - sg[[a]]["brier"]),
        cnri = ni$cnri, idi = ni$idi,
        delta_dca5 = unname(sg[[b]]["dca5"] - sg[[a]]["dca5"]), delta_dca10 = unname(sg[[b]]["dca10"] - sg[[a]]["dca10"]),
        delta_dca15 = unname(sg[[b]]["dca15"] - sg[[a]]["dca15"]))
    })
    list(sg = sg, dl = dl)
  }
  pt <- ev_idx(seq_len(n48))
  if (is.null(pt)) return(list(suite = lbl, n_lm48_masked = mask_c(n48), observed_crrt_masked = mask_c(sum(y48 == 1L)), note = "insufficient_events"))
  bt <- Filter(Negate(is.null), mclapply(seq_len(N_BOOT), function(b) { set.seed(seed0 + b); ev_idx(sample.int(n48, n48, replace = TRUE)) }, mc.cores = CORES))
  single <- setNames(lapply(sn, function(s) {
    mn <- names(pt$sg[[s]])
    ro <- setNames(lapply(mn, function(m) summ_boot(unname(pt$sg[[s]][m]), vapply(bt, function(x) unname(x$sg[[s]][m]), numeric(1)),
                                                    if (grepl("^dca", m)) 2L else 4L, FALSE)), mn)
    ro$expected_crrt_sum <- round(sum(pr[[s]]$prob), 2); ro$observed_crrt_masked <- mask_c(sum(y48 == 1L))
    ro$workload_100_per1000 <- eval_tie(y48, pr[[s]]$prob, lead, 100, seed0 + 200L)
    ro$workload_150_per1000 <- eval_tie(y48, pr[[s]]$prob, lead, 150, seed0 + 500L)
    ro
  }), sn)
  deltas <- setNames(lapply(names(pairs), function(pn) {
    dn <- names(pt$dl[[pn]])
    setNames(lapply(dn, function(m) summ_boot(unname(pt$dl[[pn]][m]), vapply(bt, function(x) unname(x$dl[[pn]][m]), numeric(1)),
                                              if (grepl("dca", m)) 2L else 4L, TRUE)), dn)
  }), names(pairs))
  list(suite = lbl, icu_only_boundary = icu_only_boundary, n_lm48_masked = mask_c(n48),
       observed_crrt_masked = mask_c(sum(y48 == 1L)), n_boot_requested = N_BOOT, n_boot_valid = length(bt),
       stage1_0_48h_class3_grf_auroc = round(calc_auroc(y_c3, p_c3), 4),
       single_models = single, paired_deltas = deltas)
}

part3_48h <- list(
  v5_frozen_rds_schema = S48$meta$schema,
  suite_A48_harmonized_on_renji_lm48 = eval_renji_v5_bundle(S48$suite_A48$harmonized_3cohort, "Frozen A48 harmonized evaluated on Renji full 48-h landmark", FALSE, 5000L),
  suite_A48_harmonized_on_renji_still_in_csicu_48h = eval_renji_v5_bundle(S48$suite_A48$harmonized_3cohort, "Frozen A48 harmonized evaluated on Renji still-in-CSICU at 48 h (in-ICU CRRT)", TRUE, 6000L),
  suite_B48_extended_harmonized_on_renji_lm48 = eval_renji_v5_bundle(S48$suite_B48_extended$harmonized_3cohort, "Frozen B48_extended harmonized evaluated on Renji full 48-h landmark", FALSE, 7000L),
  suite_A48_no_sofa_harmonized_on_renji_lm48 = eval_renji_v5_bundle(S48$suite_A48$no_sofa_harmonized, "Frozen A48 no-SOFA harmonized evaluated on Renji full 48-h landmark", FALSE, 8000L)
)

payload <- list(
  audit_id = "v5_03_csicu_final",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  n_boot = N_BOOT,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE,
                       mask_small_cells = MASK_SMALL, continuous_cell_floor = CONT_FLOOR),
  part1_lvef_missingness_bias_audit = part1_lvef,
  part2_v3_vs_v4_kdigo_reclassification_forensics = part2_reclass,
  part3_v5_unified_48h_A48_and_B48 = part3_48h
)
assert_no_forbidden_keys(payload)
write_json(payload, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Completed v5_03-R in %.1f s -> %s", payload$elapsed_sec, OUT_JSON))
