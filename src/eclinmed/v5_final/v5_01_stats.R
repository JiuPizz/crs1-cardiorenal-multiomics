#!/usr/bin/env Rscript
# ==============================================================================
# v5_01_stats.R — R statistical kernel for v5_01_pathway_std_status72_and_stage3_bench.py
# Reads ONLY a 0700 temp analysis parquet; exports ONLY masked aggregate statistics.
# ==============================================================================

V4_TAG <- "v5_01-R"
source("src/eclinmed/v4_final/v4_common.R")
source_functions_only(
  "src/r/01_trajectory_lcmm.R",
  keep = c("preprocess_longitudinal_panel", "format_posterior_assignments",
           "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)

MODE     <- tolower(get_arg("--mode", "mock"))
ANA_PQ   <- get_arg("--analysis-pq")
TS_M     <- get_arg("--ts-mimic")
TS_E     <- get_arg("--ts-eicu")
AB_RDS   <- get_arg("--ablation-rds")
OUT_JSON <- get_arg("--out-json")
N_BOOT   <- as.integer(get_arg("--n-boot", "40"))
CORES    <- max(1L, as.integer(get_arg("--cores", "2")))
T0       <- 600.0
TIE_DRAWS <- 200L
set.seed(20261217L)

ana <- as.data.frame(nanoparquet::read_parquet(ANA_PQ))
AB <- readRDS(AB_RDS)
if (!identical(AB$meta$execution_mode, MODE)) stop("Mode mismatch in v3_ablation_models.rds; refusing silent fallback.")

kd_lab <- function(x) ifelse(is.finite(x), as.character(as.integer(x)), "not_assessable")

# ---------------- 1-marker SCr-only frozen class scoring ----------------------
closed_form_posterior_1m <- function(dat, hp, outcome_col) {
  ids <- sort(unique(dat$subj_int))
  tau2 <- if (!is.null(hp$tau2)) hp$tau2 else hp$tau^2
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]
    ok <- !is.na(di[[outcome_col]])
    y <- di[[outcome_col]][ok]; tt <- di$time_12h[ok]; n_i <- length(y)
    V <- matrix(tau2, n_i, n_i) + diag(hp$sigma^2, nrow = n_i)
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(y, hp$beta[g, 1] + hp$beta[g, 2] * tt + hp$beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(hp$pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}
score_1marker <- function(ts_path, ids) {
  ts <- as.data.frame(nanoparquet::read_parquet(ts_path))
  ts <- ts[ts$cohort_stay_id %in% ids, c("cohort_stay_id", "window_idx", "scr_mg_dl", "urine_output_ml", "net_fluid_balance_ml", "map_mmhg"), drop = FALSE]
  mo <- AB$model_1marker_scr_only
  dat <- preprocess_longitudinal_panel(ts, frozen_params = mo$frozen_params)$data
  oc <- mo$outcome_cols
  dat <- dat[rowSums(!is.na(dat[, oc, drop = FALSE])) > 0L, , drop = FALSE]
  uid <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, uid)
  id_map <- data.frame(subj_int = seq_along(uid), cohort_stay_id = uid)
  pp <- closed_form_posterior_1m(dat, mo$hlme_params, oc[1L])
  a <- format_posterior_assignments(pp, id_map, mo$perm, 3L)
  data.frame(cohort_stay_id = a$cohort_stay_id, traj1_class = as.integer(a$traj_class))
}

cohorts <- list()
for (cn in c("mimic", "eicu")) {
  d <- prep_covs(ana[ana$cohort == cn, , drop = FALSE])
  d$traj_class <- as.integer(d$traj_class)
  d$kd_lab <- kd_lab(d$kd72s)
  d$stage_path_dir <- ifelse(d$kd_lab %in% c("2", "3"), paste0("stage", d$kd_lab, "_", d$kd72s_pathway_dir), "other")
  s1 <- tryCatch(score_1marker(if (cn == "mimic") TS_M else TS_E, d$cohort_stay_id),
                 error = function(e) { log_ts(paste("1-marker scoring error:", conditionMessage(e))); NULL })
  d$traj1_class <- if (is.null(s1)) NA_integer_ else s1$traj1_class[match(d$cohort_stay_id, s1$cohort_stay_id)]
  cohorts[[cn]] <- d
}
log_ts(sprintf("Loaded v5_01 table: MIMIC n=%d, eICU n=%d (N_BOOT=%d, CORES=%d)", nrow(cohorts$mimic), nrow(cohorts$eicu), N_BOOT, CORES))

# ==============================================================================
# PART 1: MIMIC ICD chartdate boundary sensitivity & Dedicated Cardiac ICU subset
# ==============================================================================
log_ts("Part 1: MIMIC ICD chartdate boundary sensitivity (00:00 / 12:00 / 23:59) & dedicated cardiac ICU subset...")
mimic_icd_sens <- local({
  B <- cohorts$mimic[cohorts$mimic$rsB72 == 1, , drop = FALSE]
  arms <- list(
    chartdate_00_00 = c("B72_tm_icd00", "B72_st_icd00"),
    chartdate_12_00_primary = c("B72_tm_ext", "B72_st_ext"),
    chartdate_23_59 = c("B72_tm_icd2359", "B72_st_icd2359")
  )
  setNames(lapply(seq_along(arms), function(i) {
    nm <- names(arms)[i]; tm_c <- arms[[i]][1]; st_c <- arms[[i]][2]
    list(
      overall_7cov_fine_gray = boot_fg_c3(B, tm_c, st_c, NULL, N_BOOT, CORES, 1100L + i * 100L),
      stage3_within_ard = run_strat_ard(B, "kd_lab", c("2", "3"), tm_c, st_c, T0, NULL, N_BOOT, CORES, 1500L + i * 100L)
    )
  }), names(arms))
})

cardiac_unit_subsets <- setNames(lapply(c("mimic", "eicu"), function(cn) {
  is_e <- cn == "eicu"
  A <- cohorts[[cn]][cohorts[[cn]]$rsA72 == 1, , drop = FALSE]
  run_sub <- function(sub, lbl, sd) {
    cl <- if (is_e) sub$hospitalid else NULL
    list(
      subset = lbl,
      n_A72_masked = mask_n(nrow(sub)),
      hospitals_nonmissing = if (is_e) length(unique(na.omit(sub$hospitalid))) else 1L,
      events_masked = mask_n(sum(sub$A72_st == 1L, na.rm = TRUE)),
      overall_7cov_fine_gray = boot_fg_c3(sub, "A72_tm", "A72_st", cl, N_BOOT, CORES, sd),
      within_stage23_ard = run_strat_ard(sub, "kd_lab", c("2", "3"), "A72_tm", "A72_st", T0, cl, N_BOOT, CORES, sd + 50L)
    )
  }
  list(
    dedicated_cardiac_or_csicu_A72 = run_sub(A[A$is_cardiac_icu == 1, , drop = FALSE], "Dedicated cardiac / CSICU (Risk Set A)", if (is_e) 2200L else 2000L),
    non_cardiac_icu_A72 = run_sub(A[A$is_cardiac_icu == 0, , drop = FALSE], "General / medical / surgical / other ICU (Risk Set A)", if (is_e) 2300L else 2100L)
  )
}), c("mimic_iv", "eicu_crd"))

# ==============================================================================
# PART 2: Directional pathway CIF/ARD + Formal Pathway-Standardised Stage 3 ARD
# ==============================================================================
log_ts("Part 2: Directional pathway CIF/ARD & formal pathway-standardised Stage 3 ARD (with interaction)...")
DIR_PATH_LV <- c(
  paste0("stage2_", c("uo_only", "scr_only", "both", "scr_stage_uo_not_assessable", "uo_stage_scr_not_assessable")),
  paste0("stage3_", c("uo_only", "scr_only", "both", "scr_stage_uo_not_assessable", "uo_stage_scr_not_assessable"))
)

dir_pathway_ard <- setNames(lapply(c("mimic", "eicu"), function(cn) {
  is_e <- cn == "eicu"; d <- cohorts[[cn]]
  A <- d[d$rsA72 == 1, , drop = FALSE]; B <- d[d$rsB72 == 1, , drop = FALSE]
  clA <- if (is_e) A$hospitalid else NULL; clB <- if (is_e) B$hospitalid else NULL
  list(
    riskset_A = run_strat_ard(A, "stage_path_dir", DIR_PATH_LV, "A72_tm", "A72_st", T0, clA, N_BOOT, CORES, if (is_e) 3100L else 3000L),
    riskset_B = run_strat_ard(B, "stage_path_dir", DIR_PATH_LV, "B72_tm_ext", "B72_st_ext", T0, clB, N_BOOT, CORES, if (is_e) 3300L else 3200L)
  )
}), c("mimic_iv", "eicu_crd"))

# Formal pathway-standardised ARD within dual-assessable Stage 3 (uo_only, scr_only, both)
run_pathway_std_stage3 <- function(d_rs, tm_col, st_col, is_e, seed) {
  PWS <- c("uo_only", "scr_only", "both")
  s3 <- d_rs[d_rs$kd_lab == "3" & d_rs$scr_eval == 1 & d_rs$uo_eval == 1 & d_rs$kd72s_pathway_dir %in% PWS, , drop = FALSE]
  if (nrow(s3) < 20L) return(list(n_dual_assessable_stage3_masked = mask_n(nrow(s3)), note = "insufficient"))
  pw <- as.character(s3$kd72s_pathway_dir)
  cls <- as.integer(s3$traj_class)
  tm <- as.numeric(s3[[tm_col]]); st <- as.integer(s3[[st_col]])
  cl <- if (is_e) s3$hospitalid else NULL

  w0 <- vapply(PWS, function(p) mean(pw == p), numeric(1))

  eval_one <- function(idx) {
    p_i <- pw[idx]; c_i <- cls[idx]; t_i <- tm[idx]; e_i <- st[idx]
    # Crude C1 / C3 CIF on same dual-assessable subset
    w1_all <- which(c_i == 1L); w3_all <- which(c_i == 3L)
    crude_r1 <- if (length(w1_all) >= 2L) aj_cif(t_i[w1_all], e_i[w1_all], T0) else NA_real_
    crude_r3 <- if (length(w3_all) >= 2L) aj_cif(t_i[w3_all], e_i[w3_all], T0) else NA_real_

    r1 <- r3 <- wp <- rep(NA_real_, 3L)
    for (j in seq_along(PWS)) {
      in_p <- p_i == PWS[j]
      wp[j] <- mean(in_p)
      i1 <- which(in_p & c_i == 1L); i3 <- which(in_p & c_i == 3L)
      if (length(i1) >= 2L && length(i3) >= 2L) {
        r1[j] <- aj_cif(t_i[i1], e_i[i1], T0)
        r3[j] <- aj_cif(t_i[i3], e_i[i3], T0)
      }
    }
    est_ok <- is.finite(r1) & is.finite(r3) & wp > 0
    n_ok <- sum(est_ok)
    std_r1_dyn <- std_r3_dyn <- std_ard_dyn <- NA_real_
    std_r1_fix <- std_r3_fix <- std_ard_fix <- NA_real_
    if (n_ok >= 2L) {
      wd <- wp[est_ok] / sum(wp[est_ok])
      std_r1_dyn <- sum(wd * r1[est_ok]); std_r3_dyn <- sum(wd * r3[est_ok]); std_ard_dyn <- std_r3_dyn - std_r1_dyn
      wf <- w0[est_ok] / sum(w0[est_ok])
      std_r1_fix <- sum(wf * r1[est_ok]); std_r3_fix <- sum(wf * r3[est_ok]); std_ard_fix <- std_r3_fix - std_r1_fix
    }
    ard_p <- r3 - r1
    c(
      crude_r1 = crude_r1, crude_r3 = crude_r3, crude_ard = crude_r3 - crude_r1,
      std_r1_dyn = std_r1_dyn, std_r3_dyn = std_r3_dyn, std_ard_dyn = std_ard_dyn,
      std_r1_fix = std_r1_fix, std_r3_fix = std_r3_fix, std_ard_fix = std_ard_fix,
      ard_uo = ard_p[1], ard_scr = ard_p[2], ard_both = ard_p[3],
      diff_both_vs_uo = ard_p[3] - ard_p[1], diff_scr_vs_uo = ard_p[2] - ard_p[1],
      n_pathways_est = as.numeric(n_ok)
    )
  }

  pt <- eval_one(seq_len(nrow(s3)))
  rs <- make_resampler(nrow(s3), cl)
  bm <- do.call(rbind, mclapply(seq_len(N_BOOT), function(b) { set.seed(seed + b); eval_one(rs()) }, mc.cores = CORES))

  # Multiplicative Fine-Gray Pathway x Trajectory interaction on C1 vs C3 dual-assessable Stage 3
  fg_int <- list(converged = FALSE)
  s13 <- s3[s3$traj_class %in% c(1L, 3L), , drop = FALSE]
  if (nrow(s13) >= 30L && sum(s13[[st_col]] == 1L) >= 5L) {
    c3v <- as.numeric(s13$traj_class == 3L)
    p_scr <- as.numeric(s13$kd72s_pathway_dir == "scr_only")
    p_both <- as.numeric(s13$kd72s_pathway_dir == "both")
    Xi <- cbind(c3 = c3v, pw_scr = p_scr, pw_both = p_both, c3_x_scr = c3v * p_scr, c3_x_both = c3v * p_both)
    kp <- apply(Xi, 2, function(cc) sd(cc) > 1e-8)
    Xi <- Xi[, kp, drop = FALSE]
    fit_i <- tryCatch(cmprsk::crr(s13[[tm_col]], s13[[st_col]], Xi, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    if (!is.null(fit_i) && isTRUE(fit_i$converged)) {
      int_nms <- intersect(c("c3_x_scr", "c3_x_both"), names(fit_i$coef))
      if (length(int_nms) >= 1L) {
        idx_i <- match(int_nms, names(fit_i$coef))
        bi <- as.numeric(fit_i$coef[idx_i])
        Vi <- fit_i$var[idx_i, idx_i, drop = FALSE]
        w_stat <- tryCatch(as.numeric(t(bi) %*% solve(Vi) %*% bi), error = function(e) NA_real_)
        p_wald <- if (is.finite(w_stat) && w_stat >= 0) signif(pchisq(w_stat, df = length(int_nms), lower.tail = FALSE), 4) else NULL
        fg_int <- list(
          converged = TRUE,
          n_c1_c3_masked = mask_n(nrow(s13)),
          events_c1_c3_masked = mask_n(sum(s13[[st_col]] == 1L)),
          interaction_terms_tested = as.list(int_nms),
          joint_wald_chisq = r_or_null(w_stat, 3),
          df = length(int_nms),
          joint_wald_p = p_wald,
          term_log_sHR = setNames(lapply(seq_along(int_nms), function(k) {
            se <- sqrt(max(1e-12, Vi[k, k]))
            list(log_sHR = round(bi[k], 3), ratio_of_sHR = round(exp(bi[k]), 3),
                 p_value = signif(2 * pnorm(-abs(bi[k] / se)), 4))
          }), int_nms)
        )
      }
    }
  }

  pw_desc <- setNames(lapply(PWS, function(p) {
    sub <- s3[s3$kd72s_pathway_dir == p, , drop = FALSE]
    list(n_masked = mask_n(nrow(sub)), target_weight_pct = round(100 * mean(pw == p), 2),
         n_class1_masked = mask_n(sum(sub$traj_class == 1L)), n_class3_masked = mask_n(sum(sub$traj_class == 3L)),
         events_masked = mask_n(sum(sub[[st_col]] == 1L)))
  }), PWS)

  list(
    n_dual_assessable_stage3_masked = mask_n(nrow(s3)),
    events_dual_assessable_stage3_masked = mask_n(sum(st == 1L)),
    n_hospitals = if (is_e) length(unique(na.omit(cl))) else 1L,
    target_pathway_composition = pw_desc,
    crude_on_same_dual_assessable_subset = list(
      class1_cif600_pct = summ_boot(100 * pt["crude_r1"], 100 * bm[, "crude_r1"], 2L, FALSE),
      class3_cif600_pct = summ_boot(100 * pt["crude_r3"], 100 * bm[, "crude_r3"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["crude_ard"], 100 * bm[, "crude_ard"], 2L, TRUE)
    ),
    pathway_standardised_draw_reweighted = list(
      class1_risk_pct = summ_boot(100 * pt["std_r1_dyn"], 100 * bm[, "std_r1_dyn"], 2L, FALSE),
      class3_risk_pct = summ_boot(100 * pt["std_r3_dyn"], 100 * bm[, "std_r3_dyn"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["std_ard_dyn"], 100 * bm[, "std_ard_dyn"], 2L, TRUE)
    ),
    pathway_standardised_fixed_target_weights = list(
      class1_risk_pct = summ_boot(100 * pt["std_r1_fix"], 100 * bm[, "std_r1_fix"], 2L, FALSE),
      class3_risk_pct = summ_boot(100 * pt["std_r3_fix"], 100 * bm[, "std_r3_fix"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["std_ard_fix"], 100 * bm[, "std_ard_fix"], 2L, TRUE)
    ),
    sparse_cell_bootstrap_audit = list(
      n_boot_requested = N_BOOT,
      n_draws_all_3_pathways_estimable = sum(bm[, "n_pathways_est"] == 3, na.rm = TRUE),
      n_draws_2_pathways_renormalised = sum(bm[, "n_pathways_est"] == 2, na.rm = TRUE),
      n_draws_dropped_lt2_pathways = sum(bm[, "n_pathways_est"] < 2 | is.na(bm[, "n_pathways_est"])),
      rule = "Within each resample, pathways with >=2 patients in both Class 1 and Class 3 contribute to direct standardisation; if 1 of 3 pathways is sparse (<2 in either class), weights are renormalised across remaining estimable pathways; draws with <2 estimable pathways are omitted."
    ),
    additive_pathway_interaction_ard_diff_pp = list(
      both_minus_uo_only = summ_boot(100 * pt["diff_both_vs_uo"], 100 * bm[, "diff_both_vs_uo"], 2L, TRUE),
      scr_only_minus_uo_only = summ_boot(100 * pt["diff_scr_vs_uo"], 100 * bm[, "diff_scr_vs_uo"], 2L, TRUE)
    ),
    multiplicative_fine_gray_interaction = fg_int
  )
}

stage3_pw_std <- setNames(lapply(c("mimic", "eicu"), function(cn) {
  is_e <- cn == "eicu"; d <- cohorts[[cn]]
  list(
    riskset_A = run_pathway_std_stage3(d[d$rsA72 == 1, , drop = FALSE], "A72_tm", "A72_st", is_e, if (is_e) 3600L else 3500L),
    riskset_B = run_pathway_std_stage3(d[d$rsB72 == 1, , drop = FALSE], "B72_tm_ext", "B72_st_ext", is_e, if (is_e) 3800L else 3700L)
  )
}), c("mimic_iv", "eicu_crd"))

# ==============================================================================
# PART 3: Rebuilt 72-h current AKI status CIF/ARD within max Stage 3
# ==============================================================================
log_ts("Part 3: Rebuilt 72-h current AKI status (4 mutually exclusive strata) CIF/ARD in max Stage 3...")
STATUS_LV <- c("still_stage3_at_72h", "downgraded_to_stage1_2_at_72h",
               "no_measurable_aki_at_72h", "insufficient_recent_data_at_72h")

status72_cif_ard <- setNames(lapply(c("mimic", "eicu"), function(cn) {
  is_e <- cn == "eicu"; d <- cohorts[[cn]]
  A3 <- d[d$rsA72 == 1 & d$kd_lab == "3", , drop = FALSE]
  B3 <- d[d$rsB72 == 1 & d$kd_lab == "3", , drop = FALSE]
  list(
    riskset_A_stage3 = run_strat_ard(A3, "status_at_72h", STATUS_LV, "A72_tm", "A72_st", T0, if (is_e) A3$hospitalid else NULL, N_BOOT, CORES, if (is_e) 4200L else 4000L),
    riskset_B_stage3 = run_strat_ard(B3, "status_at_72h", STATUS_LV, "B72_tm_ext", "B72_st_ext", T0, if (is_e) B3$hospitalid else NULL, N_BOOT, CORES, if (is_e) 4300L else 4100L)
  )
}), c("mimic_iv", "eicu_crd"))

# ==============================================================================
# PART 4: Locked full-risk-set 72-h benchmarks evaluated on Stage 3 + raw_missing ablation
#         + Simple clinical rule head-to-head comparison inside Stage 3
# ==============================================================================
log_ts("Part 4: Locked 72-h benchmarks (overall & Stage 3), raw_missing ablation, and simple rule comparison...")
build_feats <- function(d, fz = NULL) {
  kd <- as.numeric(d$kd72s)
  base <- as.numeric(d$base_scr_strict); last <- as.numeric(d$scr72_last); uo <- as.numeric(d$uo72_rate_mean)
  if (is.null(fz)) {
    sm <- function(x, fb) { v <- median(x[is.finite(x)]); if (is.finite(v)) v else fb }
    fz <- list(base = sm(base[base > 0], 1.0), uo = sm(uo[uo >= 0], 0.8))
  }
  bi <- ifelse(is.finite(base) & base > 0, base, fz$base)
  li <- ifelse(is.finite(last) & last > 0, last, bi)
  ui <- ifelse(is.finite(uo), pmax(uo, 0), fz$uo)
  f <- data.frame(
    kd1 = as.numeric(is.finite(kd) & kd == 1), kd2 = as.numeric(is.finite(kd) & kd == 2),
    kd3 = as.numeric(is.finite(kd) & kd == 3), kd_na = as.numeric(!is.finite(kd)),
    log_last_scr72 = log(pmax(li, 0.2)), delta_scr72 = li - bi, log1p_uo72_rate = log1p(ui),
    raw_missing = as.numeric(!is.finite(last) | !is.finite(uo)),
    c2 = as.numeric(d$traj_class == 2L), c3 = as.numeric(d$traj_class == 3L),
    t1_c2 = as.numeric(!is.na(d$traj1_class) & d$traj1_class == 2L), t1_c3 = as.numeric(!is.na(d$traj1_class) & d$traj1_class == 3L)
  )
  f <- cbind(f, d[, COV7_NAMES, drop = FALSE])
  list(f = f, fz = fz)
}
add_ns <- function(f, basis = NULL) {
  if (is.null(basis)) {
    b1 <- splines::ns(f$log_last_scr72, df = 3); b2 <- splines::ns(f$delta_scr72, df = 3)
    basis <- list(k1 = attr(b1, "knots"), bk1 = attr(b1, "Boundary.knots"), k2 = attr(b2, "knots"), bk2 = attr(b2, "Boundary.knots"))
  }
  n1 <- splines::ns(f$log_last_scr72, knots = basis$k1, Boundary.knots = basis$bk1)
  n2 <- splines::ns(f$delta_scr72, knots = basis$k2, Boundary.knots = basis$bk2)
  colnames(n1) <- paste0("ns_lastscr_", 1:3); colnames(n2) <- paste0("ns_dscr_", 1:3)
  list(f = cbind(f, as.data.frame(n1), as.data.frame(n2)), basis = basis)
}

VARS_M0 <- c(COV7_NAMES, "kd1", "kd2", "kd3", "kd_na")
VARS_RAW <- c(VARS_M0, "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")
VARS_RAW_NOMISS <- c(VARS_M0, "log_last_scr72", "delta_scr72", "log1p_uo72_rate")
VARS_NL <- c(VARS_M0, paste0("ns_lastscr_", 1:3), paste0("ns_dscr_", 1:3), "log1p_uo72_rate", "raw_missing")

fit_fg_frozen <- function(f, tm, st, vars) {
  keep <- vapply(vars, function(v) sd(f[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]
  X <- as.matrix(f[, uv, drop = FALSE]); mu <- colMeans(X)
  Xc <- sweep(X, 2, mu)
  fg <- tryCatch(cmprsk::crr(tm, st, Xc, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  if (is.null(fg)) return(NULL)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xc)))
  idx <- which(pr0[, 1] <= T0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(vars = uv, mu = mu, coef = as.numeric(fg$coef), cif0 = cif0, converged = isTRUE(fg$converged),
       dropped_zero_var = vars[!keep])
}
predict_frozen <- function(obj, f) {
  X <- sweep(as.matrix(f[, obj$vars, drop = FALSE]), 2, obj$mu)
  lp <- pmin(pmax(as.numeric(X %*% obj$coef), -10), 10)
  list(lp = lp, prob = pmin(0.999, pmax(1e-6, 1 - (1 - obj$cif0)^exp(lp))))
}
single_metrics <- function(tm, st, pr) {
  y <- as.integer(st == 1L)
  cm <- calc_cal_metrics(y, pr$prob)
  c(uno_c = calc_uno_fg_ipcw_cindex(tm, st, pr$lp, tau = T0), cm,
    dca5 = calc_dca_nb(y, pr$prob, 0.05), dca10 = calc_dca_nb(y, pr$prob, 0.10), dca15 = calc_dca_nb(y, pr$prob, 0.15))
}
run_paired_eval <- function(tm, st, cl, pr_list, pairs, B, seed) {
  strats <- names(pr_list)
  ev_idx <- function(idx) {
    if (sum(st[idx] == 1L) < 2L || sum(st[idx] != 1L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) single_metrics(tm[idx], st[idx], list(lp = pr_list[[s]]$lp[idx], prob = pr_list[[s]]$prob[idx])))
    names(sg) <- strats
    dl <- lapply(pairs, function(p) {
      a <- sg[[p[1]]]; b <- sg[[p[2]]]
      c(delta_uno_c = unname(b["uno_c"] - a["uno_c"]), delta_brier = unname(b["brier"] - a["brier"]),
        delta_oe = unname(b["oe"] - a["oe"]), delta_slope = unname(b["slope"] - a["slope"]),
        delta_dca5 = unname(b["dca5"] - a["dca5"]), delta_dca10 = unname(b["dca10"] - a["dca10"]),
        delta_dca15 = unname(b["dca15"] - a["dca15"]))
    })
    list(single = sg, deltas = dl)
  }
  pt <- ev_idx(seq_along(tm))
  if (is.null(pt)) return(list(n_masked = mask_n(length(tm)), n_events_masked = mask_n(sum(st == 1L)), note = "insufficient"))
  rs <- make_resampler(length(tm), cl)
  bt <- Filter(Negate(is.null), mclapply(seq_len(B), function(b) { set.seed(seed + b); ev_idx(rs()) }, mc.cores = CORES))
  single <- setNames(lapply(strats, function(s) {
    mn <- names(pt$single[[s]])
    res <- setNames(lapply(mn, function(m) {
      dig <- if (grepl("^dca", m)) 2L else 4L
      summ_boot(unname(pt$single[[s]][m]), vapply(bt, function(x) unname(x$single[[s]][m]), numeric(1)), dig)
    }), mn)
    res$expected_events_sum <- round(sum(pr_list[[s]]$prob), 2)
    res$observed_events_masked <- mask_n(sum(st == 1L))
    res
  }), strats)
  deltas <- setNames(lapply(names(pairs), function(pn) {
    dn <- names(pt$deltas[[pn]])
    setNames(lapply(dn, function(m) {
      dig <- if (grepl("dca", m)) 2L else 4L
      summ_boot(unname(pt$deltas[[pn]][m]), vapply(bt, function(x) unname(x$deltas[[pn]][m]), numeric(1)), dig, with_p = TRUE)
    }), dn)
  }), names(pairs))
  list(n_masked = mask_n(length(tm)), n_events_masked = mask_n(sum(st == 1L)),
       n_hospitals = if (is.null(cl)) 1L else length(unique(na.omit(cl))),
       n_boot_requested = B, n_boot_valid = length(bt), single_models = single, paired_deltas = deltas)
}

raw_missing_audit <- function(d_sub) {
  n <- nrow(d_sub)
  m_lscr <- !is.finite(d_sub$scr72_last)
  m_base <- !(is.finite(d_sub$base_scr_strict) & d_sub$base_scr_strict > 0)
  m_dscr <- m_lscr | m_base
  m_uo <- !is.finite(d_sub$uo72_rate_mean)
  m_any <- m_lscr | m_uo
  list(
    n_masked = mask_n(n),
    log_last_scr72_missing_n_masked = mask_n(sum(m_lscr)), log_last_scr72_missing_pct = pct_safe(sum(m_lscr), n),
    delta_scr72_missing_n_masked = mask_n(sum(m_dscr)), delta_scr72_missing_pct = pct_safe(sum(m_dscr), n),
    log1p_uo72_rate_missing_n_masked = mask_n(sum(m_uo)), log1p_uo72_rate_missing_pct = pct_safe(sum(m_uo), n),
    composite_raw_missing_flag_n_masked = mask_n(sum(m_any)), composite_raw_missing_flag_pct = pct_safe(sum(m_any), n)
  )
}

equal_budget_eval <- function(y, prob, k, sd0) {
  n <- length(y)
  if (n == 0L || k <= 0L) return(list(k_budget_masked = mask_n(k), note = "empty"))
  k <- min(as.integer(k), n)
  mat <- matrix(NA_real_, nrow = TIE_DRAWS, ncol = 3L)
  for (r in seq_len(TIE_DRAWS)) {
    set.seed(sd0 + r)
    fl <- rank(-prob, ties.method = "random") <= k
    tp <- sum(fl & y == 1L)
    mat[r, ] <- c(tp, if (sum(y == 1L) > 0L) 100 * tp / sum(y == 1L) else NA_real_, 100 * tp / k)
  }
  tp_m <- mean(mat[, 1], na.rm = TRUE)
  masked_tp <- is.finite(tp_m) && tp_m > 0 && tp_m < SMALL_CELL
  list(
    k_budget_masked = mask_n(k),
    review_fraction_pct = round(100 * k / n, 2),
    tp_events_mean_masked = if (masked_tp) "<10" else round(tp_m, 2),
    sensitivity_pct_mean = if (masked_tp) NULL else round(mean(mat[, 2], na.rm = TRUE), 2),
    ppv_pct_mean = if (masked_tp) NULL else round(mean(mat[, 3], na.rm = TRUE), 2),
    n_random_tie_draws = TIE_DRAWS
  )
}

simple_rule_stage3 <- function(d_rs, st_col, pr_raw_vec, pr_traj4_vec, sd0) {
  idx3 <- which(d_rs$kd_lab == "3")
  s3 <- d_rs[idx3, , drop = FALSE]; p3 <- pr_raw_vec[idx3]; p3_t4 <- pr_traj4_vec[idx3]
  y <- as.integer(s3[[st_col]] == 1L); n <- nrow(s3); ev_tot <- sum(y == 1L)
  r_c3 <- s3$traj_class == 3L
  r_scr3 <- (s3$scr_eval == 1) & is.finite(s3$kd72s_scr_only) & (s3$kd72s_scr_only == 3)

  cell <- function(mask) {
    nm <- sum(mask); em <- sum(mask & y == 1L)
    list(n_masked = mask_n(nm), events_masked = mask_n(em),
         pct_of_stage3 = pct_safe(nm, n), event_capture_pct = pct_safe(em, ev_tot),
         ppv_pct = pct_safe(em, nm))
  }
  rule_perf <- function(fl) {
    tp <- sum(fl & y == 1L); fp <- sum(fl & y == 0L); fn <- sum(!fl & y == 1L); tn <- sum(!fl & y == 0L)
    list(n_flagged_masked = mask_n(sum(fl)), flag_pct = pct_safe(sum(fl), n),
         tp_masked = mask_n(tp), fn_missed_masked = mask_n(fn),
         sensitivity_pct = pct_safe(tp, ev_tot), specificity_pct = pct_safe(tn, tn + fp),
         ppv_pct = pct_safe(tp, tp + fp), npv_pct = pct_safe(tn, tn + fn))
  }
  list(
    n_stage3_masked = mask_n(n), events_stage3_masked = mask_n(ev_tot),
    crosstab_2x2_class3_vs_scr_stage3 = list(
      both_class3_and_scr3 = cell(r_c3 & r_scr3),
      class3_only_not_scr3 = cell(r_c3 & !r_scr3),
      scr3_only_not_class3 = cell(!r_c3 & r_scr3),
      neither_class3_nor_scr3 = cell(!r_c3 & !r_scr3)
    ),
    rule_performance = list(
      class3_worsening_trajectory = rule_perf(r_c3),
      scr_reached_stage3_simple_rule = rule_perf(r_scr3),
      union_class3_or_scr3 = rule_perf(r_c3 | r_scr3),
      intersection_class3_and_scr3 = rule_perf(r_c3 & r_scr3)
    ),
    equal_budget_m_raw_all_comparison = list(
      at_class3_review_budget_m_raw_all = equal_budget_eval(y, p3, sum(r_c3), sd0),
      at_class3_review_budget_m_raw_all_plus_traj4 = equal_budget_eval(y, p3_t4, sum(r_c3), sd0 + 150L),
      at_scr_stage3_review_budget_m_raw_all = equal_budget_eval(y, p3, sum(r_scr3), sd0 + 300L)
    )
  )
}

run_v5_bench <- function(rs_col, tm_col, st_col, seed) {
  dm <- cohorts$mimic[cohorts$mimic[[rs_col]] == 1, , drop = FALSE]
  de <- cohorts$eicu[cohorts$eicu[[rs_col]] == 1, , drop = FALSE]
  fm <- build_feats(dm); fe <- build_feats(de, fm$fz)
  nm <- add_ns(fm$f); ne <- add_ns(fe$f, nm$basis)
  fmf <- nm$f; fef <- ne$f

  # Fit LOCKED full-risk-set MIMIC models ONLY (never refit on Stage 3!)
  model_specs <- list(
    m0 = VARS_M0,
    m_raw_all = VARS_RAW,
    m_raw_nl = VARS_NL,
    m_raw_all_plus_traj4 = c(VARS_RAW, "c2", "c3"),
    m_raw_no_missflag = VARS_RAW_NOMISS,
    m_raw_no_missflag_plus_traj4 = c(VARS_RAW_NOMISS, "c2", "c3")
  )
  objs <- lapply(model_specs, function(v) fit_fg_frozen(fmf, dm[[tm_col]], dm[[st_col]], v))
  ok_m1 <- !is.na(dm$traj1_class); ok_e1 <- !is.na(de$traj1_class)
  obj_raw_c <- fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], VARS_RAW)
  obj_t4_c  <- fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], c(VARS_RAW, "c2", "c3"))
  obj_t1    <- fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], c(VARS_RAW, "t1_c2", "t1_c3"))

  pr_m <- lapply(objs, predict_frozen, f = fmf)
  pr_e <- lapply(objs, predict_frozen, f = fef)

  pairs_full <- list(
    raw_all_vs_m0 = c("m0", "m_raw_all"),
    raw_nl_vs_raw_all = c("m_raw_all", "m_raw_nl"),
    traj4_vs_raw_all = c("m_raw_all", "m_raw_all_plus_traj4"),
    raw_no_missflag_vs_raw_all = c("m_raw_all", "m_raw_no_missflag"),
    traj4_vs_raw_no_missflag = c("m_raw_no_missflag", "m_raw_no_missflag_plus_traj4")
  )

  # Overall eICU evaluation (includes raw_missing ablation!)
  eicu_all <- run_paired_eval(de[[tm_col]], de[[st_col]], de$hospitalid, pr_e, pairs_full, N_BOOT, seed)

  # Overall eICU traj1 common subset (explicitly exports n_hospitals & m_raw_all_common!)
  fe1 <- fef[ok_e1, , drop = FALSE]
  eicu_t1_all <- run_paired_eval(
    de[[tm_col]][ok_e1], de[[st_col]][ok_e1], de$hospitalid[ok_e1],
    list(m_raw_all_common = predict_frozen(obj_raw_c, fe1),
         m_raw_all_plus_traj4_common = predict_frozen(obj_t4_c, fe1),
         m_raw_all_plus_traj1 = predict_frozen(obj_t1, fe1)),
    list(traj1_vs_raw_all_common = c("m_raw_all_common", "m_raw_all_plus_traj1"),
         traj4_vs_raw_all_common = c("m_raw_all_common", "m_raw_all_plus_traj4_common")),
    N_BOOT, seed + 200L
  )

  # Directly apply LOCKED full-risk-set models to Stage 3 subset (ZERO refitting!)
  e3_idx <- which(de$kd_lab == "3"); m3_idx <- which(dm$kd_lab == "3")
  pr_e3 <- lapply(pr_e, function(p) list(lp = p$lp[e3_idx], prob = p$prob[e3_idx]))
  eicu_stage3 <- run_paired_eval(de[[tm_col]][e3_idx], de[[st_col]][e3_idx], de$hospitalid[e3_idx], pr_e3, pairs_full, N_BOOT, seed + 400L)

  e3_1_idx <- which(de$kd_lab == "3" & ok_e1)
  fe3_1 <- fef[e3_1_idx, , drop = FALSE]
  eicu_stage3_t1 <- run_paired_eval(
    de[[tm_col]][e3_1_idx], de[[st_col]][e3_1_idx], de$hospitalid[e3_1_idx],
    list(m_raw_all_common = predict_frozen(obj_raw_c, fe3_1),
         m_raw_all_plus_traj4_common = predict_frozen(obj_t4_c, fe3_1),
         m_raw_all_plus_traj1 = predict_frozen(obj_t1, fe3_1)),
    list(traj1_vs_raw_all_common = c("m_raw_all_common", "m_raw_all_plus_traj1"),
         traj4_vs_raw_all_common = c("m_raw_all_common", "m_raw_all_plus_traj4_common")),
    N_BOOT, seed + 600L
  )

  mimic_stage3_apparent <- setNames(lapply(names(pr_m), function(s) {
    as.list(round(single_metrics(dm[[tm_col]][m3_idx], dm[[st_col]][m3_idx],
                                 list(lp = pr_m[[s]]$lp[m3_idx], prob = pr_m[[s]]$prob[m3_idx])), 4))
  }), names(pr_m))

  # Raw_missing coefficient from frozen m_raw_all
  rm_idx <- match("raw_missing", objs$m_raw_all$vars)
  rm_coef <- if (!is.na(rm_idx)) list(log_sHR = round(objs$m_raw_all$coef[rm_idx], 4), sHR = round(exp(objs$m_raw_all$coef[rm_idx]), 3)) else NULL

  # Simple rule head-to-head comparison inside Stage 3 (MIMIC & eICU)
  sr_m <- simple_rule_stage3(dm, st_col, pr_m$m_raw_all$prob, pr_m$m_raw_all_plus_traj4$prob, seed + 800L)
  sr_e <- simple_rule_stage3(de, st_col, pr_e$m_raw_all$prob, pr_e$m_raw_all_plus_traj4$prob, seed + 900L)

  list(
    raw_missing_audit = list(
      mimic_all = raw_missing_audit(dm),
      eicu_all = raw_missing_audit(de),
      mimic_stage3 = raw_missing_audit(dm[m3_idx, , drop = FALSE]),
      eicu_stage3 = raw_missing_audit(de[e3_idx, , drop = FALSE]),
      frozen_m_raw_all_raw_missing_coef = rm_coef
    ),
    eicu_all_with_raw_missing_ablation = eicu_all,
    eicu_all_traj1_common_subset = eicu_t1_all,
    eicu_stage3_locked_models = eicu_stage3,
    eicu_stage3_traj1_common_subset = eicu_stage3_t1,
    mimic_stage3_apparent_reference = list(
      n_stage3_masked = mask_n(length(m3_idx)), events_stage3_masked = mask_n(sum(dm[[st_col]][m3_idx] == 1L)),
      metrics = mimic_stage3_apparent
    ),
    simple_rule_stage3 = list(mimic_iv = sr_m, eicu_crd = sr_e)
  )
}

b5_A <- run_v5_bench("rsA72", "A72_tm", "A72_st", 5000L)
b5_B <- run_v5_bench("rsB72", "B72_tm_ext", "B72_st_ext", 6000L)

# ==============================================================================
# PART 5: eICU Positive-Intake 3-Strata on LOCKED A & B + Interaction + Cluster CIs
# ==============================================================================
log_ts("Part 5: eICU positive-intake 3-strata on locked Risk Sets A & B + interaction & cluster CIs...")
run_pos_intake_locked <- function(d_rs, tm_col, st_col, seed) {
  d_rs$pi_grp <- ifelse(d_rs$pos_intake_cov <= 0.0, "intake_0pct",
                 ifelse(d_rs$pos_intake_cov < 0.50, "intake_gt0_lt50pct", "intake_ge50pct"))
  strata <- c("intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct")
  per_stratum <- setNames(lapply(seq_along(strata), function(i) {
    sub <- d_rs[d_rs$pi_grp == strata[i], , drop = FALSE]
    c(list(n_hospitals = length(unique(na.omit(sub$hospitalid)))),
      boot_fg_c3(sub, tm_col, st_col, sub$hospitalid, N_BOOT, CORES, seed + i * 100L))
  }), strata)

  # Interaction test: Fine-Gray 2-df Wald (c3 x intake_gt0_lt50, c3 x intake_ge50) + cluster bootstrap contrast
  int_res <- list(converged = FALSE)
  if (nrow(d_rs) >= 50L && sum(d_rs[[st_col]] == 1L) >= 10L) {
    des <- fg_design(d_rs, COV7_NAMES)
    g1 <- as.numeric(d_rs$pi_grp == "intake_gt0_lt50pct")
    g2 <- as.numeric(d_rs$pi_grp == "intake_ge50pct")
    c3v <- as.numeric(d_rs$traj_class == 3L)
    Xi <- cbind(des$X, pi_gt0_lt50 = g1, pi_ge50 = g2, c3_x_gt0_lt50 = c3v * g1, c3_x_ge50 = c3v * g2)
    kp <- apply(Xi, 2, function(cc) sd(cc) > 1e-8)
    Xi <- Xi[, kp, drop = FALSE]
    fit_i <- tryCatch(cmprsk::crr(d_rs[[tm_col]], d_rs[[st_col]], Xi, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
    if (!is.null(fit_i) && isTRUE(fit_i$converged)) {
      tn <- intersect(c("c3_x_gt0_lt50", "c3_x_ge50"), names(fit_i$coef))
      if (length(tn) >= 1L) {
        ii <- match(tn, names(fit_i$coef)); bi <- as.numeric(fit_i$coef[ii]); Vi <- fit_i$var[ii, ii, drop = FALSE]
        ws <- tryCatch(as.numeric(t(bi) %*% solve(Vi) %*% bi), error = function(e) NA_real_)
        int_res <- list(
          converged = TRUE,
          interaction_terms = as.list(tn),
          joint_wald_chisq = r_or_null(ws, 3),
          df = length(tn),
          joint_wald_p = if (is.finite(ws) && ws >= 0) signif(pchisq(ws, df = length(tn), lower.tail = FALSE), 4) else NULL,
          term_ratios = setNames(lapply(seq_along(tn), function(k) {
            se <- sqrt(max(1e-12, Vi[k, k]))
            list(ratio_of_sHR_vs_intake0 = round(exp(bi[k]), 3), p_value = signif(2 * pnorm(-abs(bi[k] / se)), 4))
          }), tn)
        )
      }
    }
  }
  # Cluster-bootstrap contrast: log sHR(intake_ge50pct) - log sHR(intake_0pct)
  s0 <- d_rs[d_rs$pi_grp == "intake_0pct", , drop = FALSE]
  s2 <- d_rs[d_rs$pi_grp == "intake_ge50pct", , drop = FALSE]
  c_boot <- NULL
  if (isTRUE(per_stratum$intake_0pct$converged) && isTRUE(per_stratum$intake_ge50pct$converged)) {
    pt_diff <- log(per_stratum$intake_ge50pct$c3_vs_c1_sHR) - log(per_stratum$intake_0pct$c3_vs_c1_sHR)
    rs0 <- make_resampler(nrow(s0), s0$hospitalid); rs2 <- make_resampler(nrow(s2), s2$hospitalid)
    X0 <- fg_design(s0, COV7_NAMES)$X; X2 <- fg_design(s2, COV7_NAMES)$X
    one_b <- function(tm_v, st_v, Xm, idx) {
      if (sum(st_v[idx] == 1L) < 3L) return(NA_real_)
      Xb <- Xm[idx, , drop = FALSE]; kp <- apply(Xb, 2, function(cc) sd(cc) > 1e-8)
      if (!isTRUE(kp["c3"])) return(NA_real_)
      f <- tryCatch(cmprsk::crr(tm_v[idx], st_v[idx], Xb[, kp, drop = FALSE], failcode = 1, cencode = 0, maxiter = 80), error = function(e) NULL)
      if (is.null(f) || !isTRUE(f$converged)) return(NA_real_)
      v <- as.numeric(f$coef["c3"]); if (!is.finite(v) || abs(v) > 8) NA_real_ else v
    }
    dv <- unlist(mclapply(seq_len(N_BOOT), function(b) {
      set.seed(seed + 700L + b)
      b0 <- one_b(s0[[tm_col]], s0[[st_col]], X0, rs0())
      b2 <- one_b(s2[[tm_col]], s2[[st_col]], X2, rs2())
      if (is.finite(b0) && is.finite(b2)) b2 - b0 else NA_real_
    }, mc.cores = CORES))
    c_boot <- summ_boot(pt_diff, dv, 3L, TRUE)
    c_boot$interpretation <- "Cluster-bootstrap log-sHR difference: intake_ge50pct minus intake_0pct (positive = stronger C3 vs C1 effect in >=50% intake hospitals)."
  }
  list(strata = per_stratum, fine_gray_interaction_wald = int_res, cluster_boot_contrast_ge50_vs_0pct = c_boot)
}

deA <- cohorts$eicu[cohorts$eicu$rsA72 == 1, , drop = FALSE]
deB <- cohorts$eicu[cohorts$eicu$rsB72 == 1, , drop = FALSE]
pos_in_AB <- list(
  riskset_A = run_pos_intake_locked(deA, "A72_tm", "A72_st", 7000L),
  riskset_B_extended = run_pos_intake_locked(deB, "B72_tm_ext", "B72_st_ext", 8000L)
)

log_ts("Part 5B: Computing 1,000-rep hospital-cluster CIs for all key eICU sensitivity regressions...")
eicu_sens_cl <- list(
  riskset_B_strict_crrt_same_locked_set = c(
    list(n_hospitals = length(unique(na.omit(deB$hospitalid)))),
    boot_fg_c3(deB, "B72_tm_crrt", "B72_st_crrt", deB$hospitalid, N_BOOT, CORES, 9001L)
  ),
  pre_icu_baseline_subset_riskset_A = {
    sub <- deA[deA$baseline_src_strict == "pre_icu_7d", , drop = FALSE]
    c(list(n_hospitals = length(unique(na.omit(sub$hospitalid)))),
      boot_fg_c3(sub, "A72_tm", "A72_st", sub$hospitalid, N_BOOT, CORES, 9101L))
  },
  pre_icu_baseline_subset_riskset_B_extended = {
    sub <- deB[deB$baseline_src_strict == "pre_icu_7d", , drop = FALSE]
    c(list(n_hospitals = length(unique(na.omit(sub$hospitalid)))),
      boot_fg_c3(sub, "B72_tm_ext", "B72_st_ext", sub$hospitalid, N_BOOT, CORES, 9201L))
  },
  tx_coverage_ge80_riskset_A = {
    sub <- deA[is.finite(deA$tx_cov) & deA$tx_cov >= 0.80, , drop = FALSE]
    c(list(n_hospitals = length(unique(na.omit(sub$hospitalid)))),
      boot_fg_c3(sub, "A72_tm", "A72_st", sub$hospitalid, N_BOOT, CORES, 9301L))
  },
  tx_coverage_ge80_riskset_B_extended = {
    sub <- deB[is.finite(deB$tx_cov) & deB$tx_cov >= 0.80, , drop = FALSE]
    c(list(n_hospitals = length(unique(na.omit(sub$hospitalid)))),
      boot_fg_c3(sub, "B72_tm_ext", "B72_st_ext", sub$hospitalid, N_BOOT, CORES, 9401L))
  }
)

payload <- list(
  method_notes = list(
    pathway_standardisation = "Direct standardisation of Class 1 and Class 3 28-day Aalen-Johansen CIFs (tau=600 h) across dual-assessable Stage 3 pathways (uo_only, scr_only, both) inside each bootstrap draw (1,000 patient draws in MIMIC; 1,000 hospital-cluster draws in eICU), reporting both draw-reweighted and fixed-target-weight standardised ARDs alongside crude ARD on the identical subset.",
    status_at_72h = "Evaluated strictly from last SCr in [48, 72] h and latest complete rolling 6h/12h/24h UO window ending in [60, 72] h; partitions max Stage 3 into 4 mutually exclusive states (still_stage3_at_72h, downgraded_to_stage1_2_at_72h, no_measurable_aki_at_72h, insufficient_recent_data_at_72h).",
    locked_stage3_benchmark = "All 72-h Fine-Gray models are fitted ONLY on the full MIMIC-IV Risk Set A or Risk Set B (never refitted on Stage 3) and applied frozen without recalibration to eICU overall and Stage 3 subsets; includes explicit raw_missing ablation (m_raw_no_missflag).",
    cluster_inference = "All eICU primary, positive-intake strata, and key sensitivity Fine-Gray sHRs report 1,000-replicate hospital-cluster bootstrap 95% percentile CIs."
  ),
  mimic_icd_chartdate_sensitivity = mimic_icd_sens,
  dedicated_cardiac_icu_subsets = cardiac_unit_subsets,
  directional_pathway_cif_ard = dir_pathway_ard,
  stage3_pathway_standardised_ard = stage3_pw_std,
  stage3_simple_rule_comparison = list(riskset_A = b5_A$simple_rule_stage3, riskset_B = b5_B$simple_rule_stage3),
  status_at_72h_cif_ard = status72_cif_ard,
  benchmark_72h_v5 = list(
    riskset_A = b5_A[setdiff(names(b5_A), "simple_rule_stage3")],
    riskset_B = b5_B[setdiff(names(b5_B), "simple_rule_stage3")]
  ),
  eicu_positive_intake_locked_AB = pos_in_AB,
  eicu_sensitivity_cluster_cis = eicu_sens_cl
)
assert_no_forbidden_keys(payload)
write_json(payload, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Wrote v5_01_stats.R output -> %s", basename(OUT_JSON)))
