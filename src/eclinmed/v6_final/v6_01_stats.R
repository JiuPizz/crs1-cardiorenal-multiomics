#!/usr/bin/env Rscript
# ==============================================================================
# v6_01_stats.R — R statistical kernel for v6_01_final_targeted_checks.py
# Reads ONLY 0700 temp parquets; exports ONLY PhysioNet DUA-masked aggregates.
# Never modifies earlier scripts; never exports individual rows, IDs, or extrema.
# ==============================================================================

V4_TAG <- "v6_01-R"
source("src/eclinmed/v4_final/v4_common.R")
suppressPackageStartupMessages(library(grf))

MODE       <- tolower(get_arg("--mode", "mock"))
ANA_PQ     <- get_arg("--analysis-pq")
PREP48_DIR <- get_arg("--prep48-dir")
PROC_DIR   <- get_arg("--proc-dir")
OUT_JSON   <- get_arg("--out-json")
N_BOOT     <- as.integer(get_arg("--n-boot", if (MODE == "mock") "40" else "1000"))
N_BOOT_48H <- as.integer(get_arg("--n-boot-48h", if (MODE == "mock") "40" else "400"))
NUM_TREES  <- as.integer(get_arg("--num-trees", if (MODE == "mock") "200" else "1500"))
CORES      <- max(1L, as.integer(get_arg("--cores", if (MODE == "mock") "2" else "8")))
T0         <- 600.0
SEED       <- 20261217L
set.seed(SEED)

ana <- as.data.frame(nanoparquet::read_parquet(ANA_PQ))
kd_lab <- function(x) ifelse(is.finite(x), as.character(as.integer(x)), "not_assessable")

cohorts <- list()
for (cn in c("mimic", "eicu")) {
  d <- prep_covs(ana[ana$cohort == cn, , drop = FALSE])
  d$traj_class <- as.integer(d$traj_class)
  d$kd_lab <- kd_lab(d$kd72s)
  d$kd_anuria_lab <- kd_lab(d$kd72s_strict_anuria)
  cohorts[[cn]] <- d
}
log_ts(sprintf("Loaded v6_01 table: MIMIC n=%d, eICU n=%d (N_BOOT=%d, N_BOOT_48H=%d, CORES=%d)",
               nrow(cohorts$mimic), nrow(cohorts$eicu), N_BOOT, N_BOOT_48H, CORES))

# ==============================================================================
# Shared 72-h Frozen Fine-Gray Feature & Evaluation Helpers
# ==============================================================================
COV5_RT72 <- c("age_per_10yr", "gender_male", "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0")

build_feats72 <- function(d, fz = NULL) {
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
    c2 = as.numeric(d$traj_class == 2L), c3 = as.numeric(d$traj_class == 3L)
  )
  f <- cbind(f, d[, COV7_NAMES, drop = FALSE])
  list(f = f, fz = fz)
}

fit_fg_frozen <- function(f, tm, st, vars) {
  keep <- vapply(vars, function(v) sd(f[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]
  X <- as.matrix(f[, uv, drop = FALSE]); mu <- colMeans(X)
  Xc <- sweep(X, 2, mu)
  fg <- tryCatch(cmprsk::crr(tm, st, Xc, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  if (is.null(fg)) return(NULL)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xc)))
  idx <- which(pr0[, 1] <= T0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(vars = uv, mu = mu, coef = setNames(as.numeric(fg$coef), uv), cif0 = cif0,
       converged = isTRUE(fg$converged), dropped_zero_var = vars[!keep])
}

predict_frozen <- function(obj, f) {
  X <- sweep(as.matrix(f[, obj$vars, drop = FALSE]), 2, obj$mu)
  lp <- pmin(pmax(as.numeric(X %*% as.numeric(obj$coef)), -10), 10)
  list(lp = lp, prob = pmin(0.999, pmax(1e-6, 1 - (1 - obj$cif0)^exp(lp))))
}

single_metrics72 <- function(tm, st, pr) {
  y <- as.integer(st == 1L)
  cm <- calc_cal_metrics(y, pr$prob)
  c(uno_c = calc_uno_fg_ipcw_cindex(tm, st, pr$lp, tau = T0), cm,
    dca5 = calc_dca_nb(y, pr$prob, 0.05), dca10 = calc_dca_nb(y, pr$prob, 0.10), dca15 = calc_dca_nb(y, pr$prob, 0.15))
}

run_paired_eval72 <- function(tm, st, cl, pr_list, pairs, B, seed) {
  strats <- names(pr_list)
  ev_idx <- function(idx) {
    if (sum(st[idx] == 1L) < 2L || sum(st[idx] != 1L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) single_metrics72(tm[idx], st[idx], list(lp = pr_list[[s]]$lp[idx], prob = pr_list[[s]]$prob[idx])))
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

# ==============================================================================
# MODULE 1: Strict <=72 h 5-covariate (`rt72`) Models on Unchanged Risk Set A
#           (plus original 7-cov fits retained for Module 3)
# ==============================================================================
log_ts("Module 1: Fitting locked 7-cov and strict <=72h 5-cov (rt72) models on MIMIC Risk Set A & evaluating in eICU...")

dmA <- cohorts$mimic[cohorts$mimic$rsA72 == 1, , drop = FALSE]
deA <- cohorts$eicu[cohorts$eicu$rsA72 == 1, , drop = FALSE]
dmB <- cohorts$mimic[cohorts$mimic$rsB72 == 1, , drop = FALSE]
deB <- cohorts$eicu[cohorts$eicu$rsB72 == 1, , drop = FALSE]

fmA <- build_feats72(dmA); feA <- build_feats72(deA, fmA$fz)
fmB <- build_feats72(dmB); feB <- build_feats72(deB, fmB$fz)

VARS_M0_7   <- c(COV7_NAMES, "kd1", "kd2", "kd3", "kd_na")
VARS_RAW_7  <- c(VARS_M0_7, "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")
VARS_NM_7   <- c(VARS_M0_7, "log_last_scr72", "delta_scr72", "log1p_uo72_rate")

VARS_M0_5   <- c(COV5_RT72, "kd1", "kd2", "kd3", "kd_na")
VARS_RAW_5  <- c(VARS_M0_5, "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")
VARS_NM_5   <- c(VARS_M0_5, "log_last_scr72", "delta_scr72", "log1p_uo72_rate")

objsA_7 <- list(
  m0 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_M0_7),
  m_raw_all = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_RAW_7),
  m_raw_all_plus_traj4 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_RAW_7, "c2", "c3")),
  m_raw_no_missflag = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_NM_7),
  m_raw_no_missflag_plus_traj4 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_NM_7, "c2", "c3"))
)
objsA_5 <- list(
  m0_rt72 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_M0_5),
  m_raw_all_rt72 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_RAW_5),
  m_raw_all_plus_traj4_rt72 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_RAW_5, "c2", "c3")),
  m_raw_no_missflag_rt72 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_NM_5),
  m_raw_no_missflag_plus_traj4_rt72 = fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_NM_5, "c2", "c3"))
)
objsB_mix <- list(
  m_raw_all = fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, VARS_RAW_7),
  m_raw_all_plus_traj4 = fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, c(VARS_RAW_7, "c2", "c3")),
  m_raw_all_rt72 = fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, VARS_RAW_5),
  m_raw_all_plus_traj4_rt72 = fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, c(VARS_RAW_5, "c2", "c3"))
)

pr_mA_7 <- lapply(objsA_7, predict_frozen, f = fmA$f)
pr_eA_7 <- lapply(objsA_7, predict_frozen, f = feA$f)
pr_mA_5 <- lapply(objsA_5, predict_frozen, f = fmA$f)
pr_eA_5 <- lapply(objsA_5, predict_frozen, f = feA$f)
pr_eB_mix <- lapply(objsB_mix, predict_frozen, f = feB$f)

pairs_rt72 <- list(
  raw_all_vs_m0 = c("m0_rt72", "m_raw_all_rt72"),
  traj4_vs_raw_all = c("m_raw_all_rt72", "m_raw_all_plus_traj4_rt72"),
  raw_no_missflag_vs_raw_all = c("m_raw_all_rt72", "m_raw_no_missflag_rt72"),
  traj4_vs_raw_no_missflag = c("m_raw_no_missflag_rt72", "m_raw_no_missflag_plus_traj4_rt72")
)

subset_pr <- function(pr_list, idx) lapply(pr_list, function(p) list(lp = p$lp[idx], prob = p$prob[idx]))

eA_st3_idx <- which(deA$kd_lab == "3")
eA_id_idx  <- which(deA$eicu_early_identifiable_le72h == 1)
eA_id3_idx <- which(deA$eicu_early_identifiable_le72h == 1 & deA$kd_lab == "3")
mA_st3_idx <- which(dmA$kd_lab == "3")

mod1_rt72 <- list(
  covariates_rt72 = as.list(COV5_RT72),
  excluded_untimed_covariates = list("baseline_ckd_flag", "has_cardiogenic_shock"),
  mimic_train_riskset_A_masked = mask_n(nrow(dmA)),
  mimic_train_events_masked = mask_n(sum(dmA$A72_st == 1L)),
  frozen_coefficients_mimic_rt72 = lapply(objsA_5, function(o) {
    list(converged = o$converged, n_vars = length(o$vars),
         sHR_per_unit = setNames(as.list(round(exp(as.numeric(o$coef)), 3)), o$vars))
  }),
  mimic_apparent_all_A = lapply(pr_mA_5, function(p) as.list(round(single_metrics72(dmA$A72_tm, dmA$A72_st, p), 4))),
  mimic_apparent_stage3_A = lapply(subset_pr(pr_mA_5, mA_st3_idx), function(p) as.list(round(single_metrics72(dmA$A72_tm[mA_st3_idx], dmA$A72_st[mA_st3_idx], p), 4))),
  eicu_all_riskset_A = run_paired_eval72(deA$A72_tm, deA$A72_st, deA$hospitalid, pr_eA_5, pairs_rt72, N_BOOT, 11000L),
  eicu_stage3_riskset_A = run_paired_eval72(deA$A72_tm[eA_st3_idx], deA$A72_st[eA_st3_idx], deA$hospitalid[eA_st3_idx],
                                            subset_pr(pr_eA_5, eA_st3_idx), pairs_rt72, N_BOOT, 12000L),
  eicu_early_identifiable_le72h_all_A = run_paired_eval72(deA$A72_tm[eA_id_idx], deA$A72_st[eA_id_idx], deA$hospitalid[eA_id_idx],
                                                          subset_pr(pr_eA_5, eA_id_idx), pairs_rt72, N_BOOT, 13000L),
  eicu_early_identifiable_le72h_stage3_A = run_paired_eval72(deA$A72_tm[eA_id3_idx], deA$A72_st[eA_id3_idx], deA$hospitalid[eA_id3_idx],
                                                             subset_pr(pr_eA_5, eA_id3_idx), pairs_rt72, N_BOOT, 14000L)
)

# ==============================================================================
# MODULE 2: Stage 3 Pathway Standardisation Expansion
#   2.1 Paired attenuation (crude - std, pp, 95% CI)
#   2.2 Four standard weight schemes (own, pooled MIMIC+eICU, stable C1, worsening C3)
#   2.3 eICU 4-stratum sensitivity (incl. scr_stage_uo_not_assessable) & exact 12-h zero-mL anuria
#   2.4 Independent cross-cohort additive interaction difference (eICU - MIMIC)
# ==============================================================================
log_ts("Module 2: Stage 3 pathway standardisation (paired attenuation, 4 weight schemes, 4-stratum, exact anuria, cross-cohort additive diff)...")
PWS3 <- c("uo_only", "scr_only", "both")
PWS4_EICU <- c("uo_only", "scr_only", "both", "scr_stage_uo_not_assessable")

std_calc <- function(r1, r3, w) {
  ok <- is.finite(r1) & is.finite(r3) & is.finite(w) & w > 0
  if (sum(ok) < 2L) return(c(r1 = NA_real_, r3 = NA_real_, ard = NA_real_))
  wn <- w[ok] / sum(w[ok])
  s1 <- sum(wn * r1[ok]); s3 <- sum(wn * r3[ok])
  c(r1 = s1, r3 = s3, ard = s3 - s1)
}

run_dual_pathway_expanded <- function(d_rs, tm_col, st_col, is_e, w_pooled, seed,
                                      kd_col = "kd_lab", pw_col = "kd72s_pathway_dir") {
  s3 <- d_rs[d_rs[[kd_col]] == "3" & d_rs$scr_eval == 1 & d_rs$uo_eval == 1 & d_rs[[pw_col]] %in% PWS3, , drop = FALSE]
  if (nrow(s3) < 20L) return(list(res = list(n_masked = mask_n(nrow(s3)), note = "insufficient"), raw_boot = NULL, raw_pt = NULL))
  pw <- as.character(s3[[pw_col]])
  cls <- as.integer(s3$traj_class)
  tm <- as.numeric(s3[[tm_col]]); st <- as.integer(s3[[st_col]])
  cl <- if (is_e) s3$hospitalid else NULL

  w_own_pt <- vapply(PWS3, function(p) mean(pw == p), numeric(1))
  w_c1_pt  <- vapply(PWS3, function(p) mean(pw[cls == 1L] == p), numeric(1))
  w_c3_pt  <- vapply(PWS3, function(p) mean(pw[cls == 3L] == p), numeric(1))

  eval_one <- function(idx) {
    p_i <- pw[idx]; c_i <- cls[idx]; t_i <- tm[idx]; e_i <- st[idx]
    w1_all <- which(c_i == 1L); w3_all <- which(c_i == 3L)
    cr1 <- if (length(w1_all) >= 2L) aj_cif(t_i[w1_all], e_i[w1_all], T0) else NA_real_
    cr3 <- if (length(w3_all) >= 2L) aj_cif(t_i[w3_all], e_i[w3_all], T0) else NA_real_
    cr_ard <- cr3 - cr1

    r1 <- r3 <- wp_own <- wp_c1 <- wp_c3 <- rep(NA_real_, 3L)
    for (j in 1:3) {
      in_p <- p_i == PWS3[j]
      wp_own[j] <- mean(in_p)
      wp_c1[j]  <- if (length(w1_all) > 0L) mean(in_p[w1_all]) else 0.0
      wp_c3[j]  <- if (length(w3_all) > 0L) mean(in_p[w3_all]) else 0.0
      i1 <- which(in_p & c_i == 1L); i3 <- which(in_p & c_i == 3L)
      if (length(i1) >= 2L && length(i3) >= 2L) {
        r1[j] <- aj_cif(t_i[i1], e_i[i1], T0)
        r3[j] <- aj_cif(t_i[i3], e_i[i3], T0)
      }
    }
    n_ok <- sum(is.finite(r1) & is.finite(r3) & wp_own > 0)
    s_own_d <- std_calc(r1, r3, wp_own)
    s_own_f <- std_calc(r1, r3, w_own_pt)
    s_pool  <- std_calc(r1, r3, w_pooled)
    s_c1_d  <- std_calc(r1, r3, wp_c1)
    s_c3_d  <- std_calc(r1, r3, wp_c3)
    ard_p <- r3 - r1
    c(
      cr_r1 = cr1, cr_r3 = cr3, cr_ard = cr_ard,
      own_d_r1 = s_own_d[["r1"]], own_d_r3 = s_own_d[["r3"]], own_d_ard = s_own_d[["ard"]],
      own_f_r1 = s_own_f[["r1"]], own_f_r3 = s_own_f[["r3"]], own_f_ard = s_own_f[["ard"]],
      pool_r1  = s_pool[["r1"]],  pool_r3  = s_pool[["r3"]],  pool_ard  = s_pool[["ard"]],
      c1w_r1   = s_c1_d[["r1"]],  c1w_r3   = s_c1_d[["r3"]],  c1w_ard   = s_c1_d[["ard"]],
      c3w_r1   = s_c3_d[["r1"]],  c3w_r3   = s_c3_d[["r3"]],  c3w_ard   = s_c3_d[["ard"]],
      atten_own_d = cr_ard - s_own_d[["ard"]],
      atten_own_f = cr_ard - s_own_f[["ard"]],
      atten_pool  = cr_ard - s_pool[["ard"]],
      diff_both_vs_uo = ard_p[3] - ard_p[1],
      diff_scr_vs_uo  = ard_p[2] - ard_p[1],
      n_ok = as.numeric(n_ok)
    )
  }

  pt <- eval_one(seq_len(nrow(s3)))
  rs <- make_resampler(nrow(s3), cl)
  bm <- do.call(rbind, mclapply(seq_len(N_BOOT), function(b) { set.seed(seed + b); eval_one(rs()) }, mc.cores = CORES))

  pack_scheme <- function(prefix) {
    list(
      class1_risk_pct = summ_boot(100 * pt[paste0(prefix, "_r1")], 100 * bm[, paste0(prefix, "_r1")], 2L, FALSE),
      class3_risk_pct = summ_boot(100 * pt[paste0(prefix, "_r3")], 100 * bm[, paste0(prefix, "_r3")], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt[paste0(prefix, "_ard")], 100 * bm[, paste0(prefix, "_ard")], 2L, TRUE)
    )
  }

  pt_ratio_own <- if (is.finite(pt["cr_ard"]) && abs(pt["cr_ard"]) > 1e-8 && is.finite(pt["atten_own_d"])) {
    round(100 * pt["atten_own_d"] / pt["cr_ard"], 1)
  } else NULL

  res <- list(
    n_dual_assessable_stage3_masked = mask_n(nrow(s3)),
    events_dual_assessable_stage3_masked = mask_n(sum(st == 1L)),
    n_hospitals = if (is_e) length(unique(na.omit(cl))) else 1L,
    standard_weight_distributions_pct = list(
      own_dual_assessable = setNames(as.list(round(100 * w_own_pt, 2)), PWS3),
      pooled_mimic_plus_eicu = setNames(as.list(round(100 * w_pooled, 2)), PWS3),
      stable_class1_weights = setNames(as.list(round(100 * w_c1_pt, 2)), PWS3),
      worsening_class3_weights = setNames(as.list(round(100 * w_c3_pt, 2)), PWS3)
    ),
    crude_on_same_dual_assessable_subset = list(
      class1_cif600_pct = summ_boot(100 * pt["cr_r1"], 100 * bm[, "cr_r1"], 2L, FALSE),
      class3_cif600_pct = summ_boot(100 * pt["cr_r3"], 100 * bm[, "cr_r3"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["cr_ard"], 100 * bm[, "cr_ard"], 2L, TRUE)
    ),
    standardised_by_weight_scheme = list(
      i_own_dual_draw_reweighted = pack_scheme("own_d"),
      i_own_dual_fixed_weights = pack_scheme("own_f"),
      ii_pooled_mimic_eicu_weights = pack_scheme("pool"),
      iii_stable_class1_weights = pack_scheme("c1w"),
      iv_worsening_class3_weights = pack_scheme("c3w")
    ),
    paired_attenuation_crude_minus_std_pp = list(
      own_draw_reweighted = summ_boot(100 * pt["atten_own_d"], 100 * bm[, "atten_own_d"], 2L, TRUE),
      own_fixed_weights = summ_boot(100 * pt["atten_own_f"], 100 * bm[, "atten_own_f"], 2L, TRUE),
      pooled_mimic_eicu_weights = summ_boot(100 * pt["atten_pool"], 100 * bm[, "atten_pool"], 2L, TRUE),
      descriptive_point_attenuation_pct_of_crude = pt_ratio_own,
      inference_note = "Formal 95% CIs are reported for the paired absolute reduction (crude_ARD - std_ARD, in percentage points) inside each bootstrap replicate; ratio percentage is descriptive point estimate only."
    ),
    within_cohort_additive_interaction_pp = list(
      both_minus_uo_only = summ_boot(100 * pt["diff_both_vs_uo"], 100 * bm[, "diff_both_vs_uo"], 2L, TRUE),
      scr_only_minus_uo_only = summ_boot(100 * pt["diff_scr_vs_uo"], 100 * bm[, "diff_scr_vs_uo"], 2L, TRUE)
    ),
    sparse_cell_bootstrap_audit = list(
      n_boot_requested = N_BOOT,
      n_draws_all_3_estimable = sum(bm[, "n_ok"] == 3, na.rm = TRUE),
      n_draws_2_renormalised = sum(bm[, "n_ok"] == 2, na.rm = TRUE),
      n_draws_dropped_lt2 = sum(bm[, "n_ok"] < 2 | is.na(bm[, "n_ok"]))
    )
  )
  list(res = res, raw_boot = bm, raw_pt = pt)
}

# Pooled MIMIC + eICU dual-assessable pathway weights for Risk Set A and Risk Set B
calc_pooled_weights <- function(d_m, d_e, kd_col = "kd_lab", pw_col = "kd72s_pathway_dir") {
  pm <- as.character(d_m[[pw_col]][d_m[[kd_col]] == "3" & d_m$scr_eval == 1 & d_m$uo_eval == 1 & d_m[[pw_col]] %in% PWS3])
  pe <- as.character(d_e[[pw_col]][d_e[[kd_col]] == "3" & d_e$scr_eval == 1 & d_e$uo_eval == 1 & d_e[[pw_col]] %in% PWS3])
  pall <- c(pm, pe)
  vapply(PWS3, function(p) mean(pall == p), numeric(1))
}

w_pool_A <- calc_pooled_weights(dmA, deA)
w_pool_B <- calc_pooled_weights(dmB, deB)

m2_mA <- run_dual_pathway_expanded(dmA, "A72_tm", "A72_st", FALSE, w_pool_A, 21000L)
m2_eA <- run_dual_pathway_expanded(deA, "A72_tm", "A72_st", TRUE,  w_pool_A, 22000L)
m2_mB <- run_dual_pathway_expanded(dmB, "B72_tm_ext", "B72_st_ext", FALSE, w_pool_B, 23000L)
m2_eB <- run_dual_pathway_expanded(deB, "B72_tm_ext", "B72_st_ext", TRUE,  w_pool_B, 24000L)

# 2.3A: eICU 4-stratum sensitivity retaining scr_stage_uo_not_assessable (n=710 in Risk Set A, + Risk Set B)
run_eicu_4stratum <- function(d_rs, tm_col, st_col, seed) {
  s4 <- d_rs[d_rs$kd_lab == "3" & d_rs$kd72s_pathway_dir %in% PWS4_EICU, , drop = FALSE]
  if (nrow(s4) < 20L) return(list(n_4stratum_masked = mask_n(nrow(s4)), note = "insufficient"))
  pw <- as.character(s4$kd72s_pathway_dir)
  cls <- as.integer(s4$traj_class)
  tm <- as.numeric(s4[[tm_col]]); st <- as.integer(s4[[st_col]]); cl <- s4$hospitalid
  w0 <- vapply(PWS4_EICU, function(p) mean(pw == p), numeric(1))

  eval_one <- function(idx) {
    p_i <- pw[idx]; c_i <- cls[idx]; t_i <- tm[idx]; e_i <- st[idx]
    w1_all <- which(c_i == 1L); w3_all <- which(c_i == 3L)
    cr1 <- if (length(w1_all) >= 2L) aj_cif(t_i[w1_all], e_i[w1_all], T0) else NA_real_
    cr3 <- if (length(w3_all) >= 2L) aj_cif(t_i[w3_all], e_i[w3_all], T0) else NA_real_
    cr_ard <- cr3 - cr1
    r1 <- r3 <- wp <- rep(NA_real_, 4L)
    for (j in 1:4) {
      in_p <- p_i == PWS4_EICU[j]
      wp[j] <- mean(in_p)
      i1 <- which(in_p & c_i == 1L); i3 <- which(in_p & c_i == 3L)
      if (length(i1) >= 2L && length(i3) >= 2L) {
        r1[j] <- aj_cif(t_i[i1], e_i[i1], T0)
        r3[j] <- aj_cif(t_i[i3], e_i[i3], T0)
      }
    }
    n_ok <- sum(is.finite(r1) & is.finite(r3) & wp > 0)
    sd_d <- std_calc(r1, r3, wp)
    sd_f <- std_calc(r1, r3, w0)
    c(cr1 = cr1, cr3 = cr3, cr_ard = cr_ard,
      d_r1 = sd_d[["r1"]], d_r3 = sd_d[["r3"]], d_ard = sd_d[["ard"]],
      f_r1 = sd_f[["r1"]], f_r3 = sd_f[["r3"]], f_ard = sd_f[["ard"]],
      atten_d = cr_ard - sd_d[["ard"]], atten_f = cr_ard - sd_f[["ard"]], n_ok = as.numeric(n_ok))
  }
  pt <- eval_one(seq_len(nrow(s4)))
  rs <- make_resampler(nrow(s4), cl)
  bm <- do.call(rbind, mclapply(seq_len(N_BOOT), function(b) { set.seed(seed + b); eval_one(rs()) }, mc.cores = CORES))

  str_desc <- setNames(lapply(PWS4_EICU, function(p) {
    sub <- s4[s4$kd72s_pathway_dir == p, , drop = FALSE]
    list(n_masked = mask_n(nrow(sub)), events_masked = mask_n(sum(sub[[st_col]] == 1L)),
         weight_pct = round(100 * mean(pw == p), 2))
  }), PWS4_EICU)

  list(
    n_4stratum_stage3_masked = mask_n(nrow(s4)),
    events_4stratum_stage3_masked = mask_n(sum(st == 1L)),
    n_hospitals = length(unique(na.omit(cl))),
    strata_composition = str_desc,
    crude_4stratum = list(
      class1_cif600_pct = summ_boot(100 * pt["cr1"], 100 * bm[, "cr1"], 2L, FALSE),
      class3_cif600_pct = summ_boot(100 * pt["cr3"], 100 * bm[, "cr3"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["cr_ard"], 100 * bm[, "cr_ard"], 2L, TRUE)
    ),
    standardised_4stratum_draw_reweighted = list(
      class1_risk_pct = summ_boot(100 * pt["d_r1"], 100 * bm[, "d_r1"], 2L, FALSE),
      class3_risk_pct = summ_boot(100 * pt["d_r3"], 100 * bm[, "d_r3"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["d_ard"], 100 * bm[, "d_ard"], 2L, TRUE)
    ),
    standardised_4stratum_fixed_weights = list(
      class1_risk_pct = summ_boot(100 * pt["f_r1"], 100 * bm[, "f_r1"], 2L, FALSE),
      class3_risk_pct = summ_boot(100 * pt["f_r3"], 100 * bm[, "f_r3"], 2L, FALSE),
      ard_class3_vs_class1_pp = summ_boot(100 * pt["f_ard"], 100 * bm[, "f_ard"], 2L, TRUE)
    ),
    paired_attenuation_4stratum_pp = list(
      draw_reweighted = summ_boot(100 * pt["atten_d"], 100 * bm[, "atten_d"], 2L, TRUE),
      fixed_weights = summ_boot(100 * pt["atten_f"], 100 * bm[, "atten_f"], 2L, TRUE)
    ),
    sparse_cell_bootstrap_audit = list(
      n_boot_requested = N_BOOT,
      n_draws_all_4_estimable = sum(bm[, "n_ok"] == 4, na.rm = TRUE),
      n_draws_3_renormalised = sum(bm[, "n_ok"] == 3, na.rm = TRUE),
      n_draws_2_renormalised = sum(bm[, "n_ok"] == 2, na.rm = TRUE),
      n_draws_dropped_lt2 = sum(bm[, "n_ok"] < 2 | is.na(bm[, "n_ok"]))
    )
  )
}

eicu_4str_A <- run_eicu_4stratum(deA, "A72_tm", "A72_st", 25000L)
eicu_4str_B <- run_eicu_4stratum(deB, "B72_tm_ext", "B72_st_ext", 26000L)

# 2.3B: Exact 12-h zero-mL anuria (uo == 0 mL) Stage 3 dual-assessable standardised ARD
w_pool_A_an <- calc_pooled_weights(dmA, deA, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")
w_pool_B_an <- calc_pooled_weights(dmB, deB, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")
anuria_mA <- run_dual_pathway_expanded(dmA, "A72_tm", "A72_st", FALSE, w_pool_A_an, 27000L, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")$res
anuria_eA <- run_dual_pathway_expanded(deA, "A72_tm", "A72_st", TRUE,  w_pool_A_an, 28000L, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")$res
anuria_mB <- run_dual_pathway_expanded(dmB, "B72_tm_ext", "B72_st_ext", FALSE, w_pool_B_an, 29000L, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")$res
anuria_eB <- run_dual_pathway_expanded(deB, "B72_tm_ext", "B72_st_ext", TRUE,  w_pool_B_an, 30000L, "kd_anuria_lab", "kd72s_strict_anuria_pathway_dir")$res

# 2.4: Independent cross-cohort additive interaction difference: eICU(both - uo) - MIMIC(both - uo)
cross_cohort_add <- function(m_obj, e_obj, rs_lbl) {
  if (is.null(m_obj$raw_boot) || is.null(e_obj$raw_boot)) return(list(note = "insufficient"))
  k <- min(nrow(m_obj$raw_boot), nrow(e_obj$raw_boot))
  eval_col <- function(col_nm) {
    pt_d <- 100 * (e_obj$raw_pt[col_nm] - m_obj$raw_pt[col_nm])
    bv_d <- 100 * (e_obj$raw_boot[seq_len(k), col_nm] - m_obj$raw_boot[seq_len(k), col_nm])
    s <- summ_boot(pt_d, bv_d, 2L, TRUE)
    s$eicu_point_pp <- r_or_null(100 * e_obj$raw_pt[col_nm], 2L)
    s$mimic_point_pp <- r_or_null(100 * m_obj$raw_pt[col_nm], 2L)
    s
  }
  list(
    risk_set = rs_lbl,
    eicu_minus_mimic_both_minus_uo_only_pp = eval_col("diff_both_vs_uo"),
    eicu_minus_mimic_scr_minus_uo_only_pp = eval_col("diff_scr_vs_uo"),
    method_note = "Paired across independent bootstrap draws (patient-level in MIMIC-IV, hospital-cluster in eICU-CRD); replaces unstable multiplicative Fine-Gray Wald test affected by zero-event separation."
  )
}

mod2_res <- list(
  dual_assessable_expanded = list(
    mimic_iv = list(riskset_A = m2_mA$res, riskset_B = m2_mB$res),
    eicu_crd = list(riskset_A = m2_eA$res, riskset_B = m2_eB$res)
  ),
  eicu_4stratum_retaining_uo_unassessable = list(riskset_A = eicu_4str_A, riskset_B = eicu_4str_B),
  exact_12h_zero_ml_anuria_standardised = list(
    mimic_iv = list(riskset_A = anuria_mA, riskset_B = anuria_mB),
    eicu_crd = list(riskset_A = anuria_eA, riskset_B = anuria_eB)
  ),
  cross_cohort_additive_interaction_eicu_minus_mimic = list(
    riskset_A = cross_cohort_add(m2_mA, m2_eA, "Risk Set A"),
    riskset_B = cross_cohort_add(m2_mB, m2_eB, "Risk Set B")
  )
)

# ==============================================================================
# MODULE 3: eICU Stage 3 Equal-Review-Budget Cluster CIs + Calibration Coords +
#           raw_missing 2x2 Decomposition & Zeroed-Coefficient Counterfactual
# ==============================================================================
log_ts("Module 3: eICU Stage 3 equal-budget cluster CIs, calibration deciles/quintiles, and raw_missing 2x2 + zero-coef audit...")

# 3.1 Equal-review-budget hospital-cluster paired CIs (Stage 3 A & Stage 3 B)
budget_metrics_once <- function(y, score, k, n_ties, seed_t) {
  n <- length(y); ev <- sum(y == 1L)
  k <- max(1L, min(as.integer(k), n))
  if (length(unique(score)) == n) {
    fl <- rank(-score, ties.method = "first") <= k
    tp <- sum(fl & y == 1L)
    return(c(tp_per1000 = 1000.0 * tp / n, sens = if (ev > 0L) 100.0 * tp / ev else NA_real_, ppv = 100.0 * tp / k))
  }
  acc <- matrix(NA_real_, nrow = n_ties, ncol = 3L)
  for (r in seq_len(n_ties)) {
    set.seed(seed_t + r)
    fl <- rank(-score, ties.method = "random") <= k
    tp <- sum(fl & y == 1L)
    acc[r, ] <- c(1000.0 * tp / n, if (ev > 0L) 100.0 * tp / ev else NA_real_, 100.0 * tp / k)
  }
  setNames(colMeans(acc, na.rm = TRUE), c("tp_per1000", "sens", "ppv"))
}

run_stage3_budget_cluster <- function(de_rs, st_col, p_raw7, p_traj7, p_raw5, p_traj5, seed) {
  i3 <- which(de_rs$kd_lab == "3")
  s3 <- de_rs[i3, , drop = FALSE]
  y <- as.integer(s3[[st_col]] == 1L); cl <- s3$hospitalid
  r_c3 <- as.numeric(s3$traj_class == 3L)
  r_scr3 <- as.numeric((s3$scr_eval == 1) & is.finite(s3$kd72s_scr_only) & (s3$kd72s_scr_only == 3))
  s_raw7 <- p_raw7[i3]; s_trj7 <- p_traj7[i3]; s_raw5 <- p_raw5[i3]; s_trj5 <- p_traj5[i3]

  eval_pair_stream <- function(idx, n_ties, sd_i) {
    yi <- y[idx]; ni <- length(yi)
    if (sum(yi == 1L) < 2L || ni < 20L) return(NULL)
    k25 <- max(1L, as.integer(round(0.250 * ni)))
    k32 <- max(1L, as.integer(round(0.320 * ni)))
    k_c3_obs  <- max(1L, as.integer(sum(r_c3[idx] == 1)))
    k_scr_obs <- max(1L, as.integer(sum(r_scr3[idx] == 1)))

    # Fixed 25.0% review budget
    m_c3_25   <- budget_metrics_once(yi, r_c3[idx],   k25, n_ties, sd_i + 1L)
    m_r7_25   <- budget_metrics_once(yi, s_raw7[idx], k25, n_ties, sd_i + 101L)
    m_t7_25   <- budget_metrics_once(yi, s_trj7[idx], k25, n_ties, sd_i + 201L)
    m_r5_25   <- budget_metrics_once(yi, s_raw5[idx], k25, n_ties, sd_i + 301L)
    m_t5_25   <- budget_metrics_once(yi, s_trj5[idx], k25, n_ties, sd_i + 401L)

    # Fixed 32.0% review budget
    m_scr_32  <- budget_metrics_once(yi, r_scr3[idx], k32, n_ties, sd_i + 501L)
    m_r7_32   <- budget_metrics_once(yi, s_raw7[idx], k32, n_ties, sd_i + 601L)

    # Matched-to-exact-rule-flag-count per bootstrap draw (sensitivity check)
    ev_i <- sum(yi == 1L)
    tp_c3_ex  <- sum(r_c3[idx] == 1 & yi == 1L)
    m_c3_ex   <- c(tp_per1000 = 1000 * tp_c3_ex / ni, sens = 100 * tp_c3_ex / ev_i, ppv = 100 * tp_c3_ex / k_c3_obs)
    m_r7_c3ex <- budget_metrics_once(yi, s_raw7[idx], k_c3_obs, n_ties, sd_i + 701L)
    tp_sc_ex  <- sum(r_scr3[idx] == 1 & yi == 1L)
    m_sc_ex   <- c(tp_per1000 = 1000 * tp_sc_ex / ni, sens = 100 * tp_sc_ex / ev_i, ppv = 100 * tp_sc_ex / k_scr_obs)
    m_r7_scex <- budget_metrics_once(yi, s_raw7[idx], k_scr_obs, n_ties, sd_i + 801L)

    pack <- function(b_arm, a_arm) c(d_tp1000 = unname(b_arm["tp_per1000"] - a_arm["tp_per1000"]),
                                     d_sens = unname(b_arm["sens"] - a_arm["sens"]),
                                     d_ppv = unname(b_arm["ppv"] - a_arm["ppv"]),
                                     a_tp1000 = unname(a_arm["tp_per1000"]), b_tp1000 = unname(b_arm["tp_per1000"]),
                                     a_sens = unname(a_arm["sens"]), b_sens = unname(b_arm["sens"]))
    list(
      raw7_vs_class3_25pct = pack(m_r7_25, m_c3_25),
      traj4_vs_raw7_25pct = pack(m_t7_25, m_r7_25),
      traj4_rt72_vs_raw5_rt72_25pct = pack(m_t5_25, m_r5_25),
      raw7_vs_scr_stage3_32pct = pack(m_r7_32, m_scr_32),
      matched_rule_k_raw7_vs_class3 = pack(m_r7_c3ex, m_c3_ex),
      matched_rule_k_raw7_vs_scr_stage3 = pack(m_r7_scex, m_sc_ex)
    )
  }

  pt <- eval_pair_stream(seq_len(nrow(s3)), 200L, seed)
  rs <- make_resampler(nrow(s3), cl)
  bt <- Filter(Negate(is.null), mclapply(seq_len(N_BOOT), function(b) {
    set.seed(seed + b * 1000L)
    eval_pair_stream(rs(), 10L, seed + b * 1000L + 7L)
  }, mc.cores = CORES))

  comp_names <- names(pt)
  comps <- setNames(lapply(comp_names, function(cn) {
    grab <- function(k, wp) summ_boot(unname(pt[[cn]][k]), vapply(bt, function(x) unname(x[[cn]][k]), numeric(1)), 2L, wp)
    list(
      delta_tp_per_1000_stage3 = grab("d_tp1000", TRUE),
      delta_sensitivity_pp = grab("d_sens", TRUE),
      delta_ppv_pp = grab("d_ppv", TRUE),
      comparator_arm_tp_per_1000 = grab("a_tp1000", FALSE),
      evaluated_arm_tp_per_1000 = grab("b_tp1000", FALSE),
      comparator_arm_sensitivity_pct = grab("a_sens", FALSE),
      evaluated_arm_sensitivity_pct = grab("b_sens", FALSE)
    )
  }), comp_names)

  list(
    n_stage3_masked = mask_n(nrow(s3)),
    events_stage3_masked = mask_n(sum(y == 1L)),
    n_hospitals = length(unique(na.omit(cl))),
    observed_class3_prevalence_pct = round(100 * mean(r_c3 == 1), 2),
    observed_scr_stage3_prevalence_pct = round(100 * mean(r_scr3 == 1), 2),
    n_boot_requested = N_BOOT, n_boot_valid = length(bt),
    comparisons = comps
  )
}

budget_st3_A <- run_stage3_budget_cluster(deA, "A72_st", pr_eA_7$m_raw_all$prob, pr_eA_7$m_raw_all_plus_traj4$prob,
                                          pr_eA_5$m_raw_all_rt72$prob, pr_eA_5$m_raw_all_plus_traj4_rt72$prob, 31000L)
budget_st3_B <- run_stage3_budget_cluster(deB, "B72_st_ext", pr_eB_mix$m_raw_all$prob, pr_eB_mix$m_raw_all_plus_traj4$prob,
                                          pr_eB_mix$m_raw_all_rt72$prob, pr_eB_mix$m_raw_all_plus_traj4_rt72$prob, 32000L)

# 3.2 Calibration curve quantile-bin coordinates (DUA-safe: events 1..9 masked "<10", obs_crude NULL when 1..9, obs 28d AJ CIF + cluster CI)
build_cal_bins <- function(tm, st, cl, prob, n_bins_target, seed) {
  n <- length(tm)
  nb <- min(as.integer(n_bins_target), max(2L, as.integer(floor(n / 12L))))
  if (n < 24L) return(list(n_bins = 0L, bins = list(), note = "insufficient"))
  b_id <- dplyr::ntile(prob, nb)
  b_cal <- min(N_BOOT, 200L)
  rs <- make_resampler(n, cl)
  boot_mat <- do.call(rbind, mclapply(seq_len(b_cal), function(b) {
    set.seed(seed + b)
    idx <- rs()
    bi <- b_id[idx]; ti <- tm[idx]; si <- st[idx]
    vapply(seq_len(nb), function(g) {
      wg <- which(bi == g)
      if (length(wg) < 5L) NA_real_ else 100.0 * aj_cif(ti[wg], si[wg], T0)
    }, numeric(1))
  }, mc.cores = CORES))

  bins <- lapply(seq_len(nb), function(g) {
    wg <- which(b_id == g)
    ng <- length(wg); evg <- sum(st[wg] == 1L)
    obs_cif <- 100.0 * aj_cif(tm[wg], st[wg], T0)
    bv <- boot_mat[, g]; bv <- bv[is.finite(bv)]
    qs <- if (length(bv) >= 10L) unname(quantile(bv, c(0.025, 0.975))) else c(NA_real_, NA_real_)
    list(
      bin_idx = g,
      n_bin_masked = mask_n(ng),
      events_bin_masked = mask_n(evg),
      mean_pred_risk_pct = round(100.0 * mean(prob[wg]), 3),
      obs_28d_aj_cif_pct = round(obs_cif, 3),
      obs_cif_ci_low_pct = r_or_null(qs[1], 3L),
      obs_cif_ci_high_pct = r_or_null(qs[2], 3L),
      obs_crude_rate_pct = pct_safe(evg, ng, 3L)
    )
  })
  list(n_masked = mask_n(n), n_bins = nb, n_boot_ci = b_cal, bins = bins)
}

cal_models_eA <- list(
  m0 = pr_eA_7$m0$prob,
  m_raw_all = pr_eA_7$m_raw_all$prob,
  m_raw_no_missflag = pr_eA_7$m_raw_no_missflag$prob,
  m_raw_all_plus_traj4 = pr_eA_7$m_raw_all_plus_traj4$prob,
  m_raw_all_rt72 = pr_eA_5$m_raw_all_rt72$prob
)
cal_coords <- list(
  eicu_all_riskset_A_deciles = setNames(lapply(seq_along(cal_models_eA), function(i) {
    build_cal_bins(deA$A72_tm, deA$A72_st, deA$hospitalid, cal_models_eA[[i]], 10L, 33000L + i * 500L)
  }), names(cal_models_eA)),
  eicu_stage3_riskset_A_quintiles = setNames(lapply(seq_along(cal_models_eA), function(i) {
    build_cal_bins(deA$A72_tm[eA_st3_idx], deA$A72_st[eA_st3_idx], deA$hospitalid[eA_st3_idx],
                   cal_models_eA[[i]][eA_st3_idx], 5L, 36000L + i * 500L)
  }), names(cal_models_eA))
)

# 3.3 raw_missing 2x2 decomposition + zeroed-coefficient counterfactual (WITHOUT refitting!)
raw_miss_2x2 <- function(d_sub, tm_col, st_col, prob_raw_vec) {
  n <- nrow(d_sub)
  s_m <- !is.finite(d_sub$scr72_last)
  u_m <- !is.finite(d_sub$uo72_rate_mean)
  cells <- list(
    scr_obs__uo_obs = (!s_m) & (!u_m),
    scr_obs__uo_miss = (!s_m) & u_m,
    scr_miss__uo_obs = s_m & (!u_m),
    scr_miss__uo_miss = s_m & u_m
  )
  out_c <- setNames(lapply(names(cells), function(nm) {
    w <- which(cells[[nm]]); nc <- length(w)
    ev <- sum(d_sub[[st_col]][w] == 1L)
    list(
      n_masked = mask_n(nc),
      pct_of_set = pct_safe(nc, n),
      events_masked = mask_n(ev),
      obs_28d_aj_cif_pct = if (nc >= SMALL_CELL) round(100.0 * aj_cif(d_sub[[tm_col]][w], d_sub[[st_col]][w], T0), 2) else NULL,
      obs_crude_pct = pct_safe(ev, nc),
      m_raw_all_mean_pred_risk_pct = if (nc >= SMALL_CELL) round(100.0 * mean(prob_raw_vec[w]), 2) else NULL
    )
  }), names(cells))
  list(n_set_masked = mask_n(n), events_set_masked = mask_n(sum(d_sub[[st_col]] == 1L)), cells_2x2 = out_c)
}

# Zero-coefficient counterfactual on exact frozen m_raw_all (NO refitting)
obj_zero_coef <- objsA_7$m_raw_all
if ("raw_missing" %in% names(obj_zero_coef$coef)) obj_zero_coef$coef["raw_missing"] <- 0.0
feA_force0 <- feA$f; feA_force0$raw_missing <- 0.0

pr_eA_rm_cf <- list(
  m_raw_all_frozen = pr_eA_7$m_raw_all,
  m_raw_all_zero_miss_coef_no_refit = predict_frozen(obj_zero_coef, feA$f),
  m_raw_all_force_raw_missing_0_no_refit = predict_frozen(objsA_7$m_raw_all, feA_force0),
  m_raw_no_missflag_refit = pr_eA_7$m_raw_no_missflag
)
pairs_rm_cf <- list(
  zero_miss_coef_vs_orig = c("m_raw_all_frozen", "m_raw_all_zero_miss_coef_no_refit"),
  force_raw_missing_0_vs_orig = c("m_raw_all_frozen", "m_raw_all_force_raw_missing_0_no_refit"),
  refit_no_missflag_vs_zero_miss_coef = c("m_raw_all_zero_miss_coef_no_refit", "m_raw_no_missflag_refit")
)

raw_miss_audit_v6 <- list(
  crosstab_2x2_scr_miss_x_uo_miss = list(
    mimic_all_riskset_A = raw_miss_2x2(dmA, "A72_tm", "A72_st", pr_mA_7$m_raw_all$prob),
    mimic_stage3_riskset_A = raw_miss_2x2(dmA[mA_st3_idx, , drop = FALSE], "A72_tm", "A72_st", pr_mA_7$m_raw_all$prob[mA_st3_idx]),
    eicu_all_riskset_A = raw_miss_2x2(deA, "A72_tm", "A72_st", pr_eA_7$m_raw_all$prob),
    eicu_stage3_riskset_A = raw_miss_2x2(deA[eA_st3_idx, , drop = FALSE], "A72_tm", "A72_st", pr_eA_7$m_raw_all$prob[eA_st3_idx])
  ),
  zeroed_raw_missing_coef_counterfactual_without_refit = list(
    frozen_m_raw_all_raw_missing_coef = list(
      log_sHR = r_or_null(objsA_7$m_raw_all$coef["raw_missing"], 4L),
      sHR = r_or_null(exp(objsA_7$m_raw_all$coef["raw_missing"]), 3L),
      mimic_train_mu_raw_missing = r_or_null(objsA_7$m_raw_all$mu["raw_missing"], 4L)
    ),
    eicu_all_riskset_A = run_paired_eval72(deA$A72_tm, deA$A72_st, deA$hospitalid, pr_eA_rm_cf, pairs_rm_cf, N_BOOT, 39000L),
    eicu_stage3_riskset_A = run_paired_eval72(deA$A72_tm[eA_st3_idx], deA$A72_st[eA_st3_idx], deA$hospitalid[eA_st3_idx],
                                              subset_pr(pr_eA_rm_cf, eA_st3_idx), pairs_rm_cf, N_BOOT, 40000L)
  )
)

mod3_res <- list(
  stage3_equal_review_budget_cluster_paired = list(
    eicu_stage3_riskset_A = budget_st3_A,
    eicu_stage3_riskset_B = budget_st3_B
  ),
  absolute_risk_calibration_curve_coords = cal_coords,
  raw_missing_2x2_and_zero_coef_counterfactual = raw_miss_audit_v6
)

# ==============================================================================
# MODULE 4A: Strictly Time-Aligned Subsequent Renal-Only Composite (Risk Set B)
# ==============================================================================
log_ts("Module 4A: Strictly time-aligned subsequent renal-only composite on locked Risk Set B...")

run_time_aligned_renal_comp <- function(dB, is_e) {
  ev_krt <- as.integer(dB$B72_st_ext == 1L)
  has_p72 <- (dB$has_scr_post72_in_hosp == 1) & is.finite(dB$scr2x_post72_in_hosp)
  ev_scr2x <- as.integer(has_p72 & dB$scr2x_post72_in_hosp == 1)
  determ <- (ev_krt == 1L) | has_p72
  indet <- !determ
  y_obs <- ifelse(ev_krt == 1L | ev_scr2x == 1L, 1.0, ifelse(has_p72, 0.0, NA_real_))

  asc_class <- setNames(lapply(1:3, function(k) {
    w <- dB$traj_class == k; nk <- sum(w)
    list(
      n_masked = mask_n(nk),
      post72_valid_krt_masked = mask_n(sum(w & ev_krt == 1L)),
      post72_scr2x_only_no_krt_masked = mask_n(sum(w & ev_krt == 0L & ev_scr2x == 1L)),
      known_no_event_masked = mask_n(sum(w & ev_krt == 0L & has_p72 & ev_scr2x == 0L)),
      indeterminate_no_post72_scr_no_krt_masked = mask_n(sum(w & indet)),
      indeterminate_pct = pct_safe(sum(w & indet), nk)
    )
  }), paste0("Class_", 1:3))

  fit_log_rr <- function(df_x, y_vec, lbl, is_frac = FALSE) {
    ok <- is.finite(y_vec)
    x <- df_x[ok, , drop = FALSE]; yv <- y_vec[ok]
    if (nrow(x) < 30L || sum(yv) < 5.0 || sum(x$traj_class == 3L) < 3L) {
      return(list(regime = lbl, n_masked = mask_n(nrow(x)), note = "insufficient"))
    }
    x$y_fit <- yv; x$c2 <- as.numeric(x$traj_class == 2L); x$c3 <- as.numeric(x$traj_class == 3L)
    used <- COV7_NAMES[vapply(COV7_NAMES, function(v) sd(x[[v]]) > 1e-8, logical(1))]
    fml <- as.formula(paste("y_fit ~ c2 + c3 +", paste(used, collapse = " + ")))
    fam <- if (is_frac) quasipoisson(link = "log") else poisson(link = "log")
    g <- tryCatch(suppressWarnings(glm(fml, data = x, family = fam)), error = function(e) NULL)
    if (is.null(g)) return(list(regime = lbl, note = "fit_failed"))
    V <- tryCatch(if (is_e) sandwich::vcovCL(g, cluster = x$hospitalid, type = "HC0") else sandwich::vcovHC(g, type = "HC0"),
                  error = function(e) vcov(g))
    b <- coef(g)["c3"]; se <- suppressWarnings(sqrt(V["c3", "c3"]))
    if (!is.finite(b) || !is.finite(se)) return(list(regime = lbl, note = "non_finite_se"))
    crude <- setNames(lapply(1:3, function(k) {
      xk <- x[x$traj_class == k, , drop = FALSE]; nk <- nrow(xk); ek <- sum(xk$y_fit)
      ek_small <- is.finite(ek) && ek > 0 && ek < SMALL_CELL
      list(n_masked = mask_n(nk),
           events_masked = if (ek_small) "<10" else if (is_frac) round(ek, 1) else mask_n(as.integer(round(ek))),
           pct = if (ek_small || (nk > 0L && nk < SMALL_CELL)) NULL else if (is_frac) round(100 * ek / nk, 2) else pct_safe(as.integer(round(ek)), nk))
    }), paste0("Class_", 1:3))
    tot_ev <- sum(yv); tot_small <- is.finite(tot_ev) && tot_ev > 0 && tot_ev < SMALL_CELL
    list(
      regime = lbl, n_masked = mask_n(nrow(x)),
      events_masked = if (tot_small) "<10" else if (is_frac) round(tot_ev, 1) else mask_n(as.integer(round(tot_ev))),
      crude_by_class = crude,
      c3_vs_c1_adj_RR = round(exp(b), 3),
      ci_low = round(exp(b - 1.96 * se), 3),
      ci_high = round(exp(b + 1.96 * se), 3),
      p_value = signif(2 * pnorm(-abs(b / se)), 4),
      variance = if (is_e) "hospital-cluster robust (vcovCL HC0)" else "robust HC0"
    )
  }

  # Observed Class 1 scr2x-only rate among post-72h SCr-tested non-KRT patients (for plausible clinical bound)
  c1_obs_scr2x_rate <- {
    w <- (dB$traj_class == 1L) & (ev_krt == 0L) & has_p72
    if (sum(w) > 0L) mean(ev_scr2x[w] == 1L) else 0.02
  }
  y_indet0   <- ifelse(is.na(y_obs), 0.0, y_obs)
  y_plaus_2x <- ifelse(is.na(y_obs), ifelse(dB$traj_class == 1L, min(0.50, 2.0 * c1_obs_scr2x_rate), 0.0), y_obs)
  y_plaus_10 <- ifelse(is.na(y_obs), ifelse(dB$traj_class == 1L, 0.10, 0.0), y_obs)
  y_worst    <- ifelse(is.na(y_obs), ifelse(dB$traj_class == 1L, 1.0, 0.0), y_obs)
  y_best     <- ifelse(is.na(y_obs), ifelse(dB$traj_class == 3L, 1.0, 0.0), y_obs)

  list(
    n_riskset_B_masked = mask_n(nrow(dB)),
    n_hospitals = if (is_e) length(unique(na.omit(dB$hospitalid))) else 1L,
    overall_ascertainment = list(
      post72_valid_krt_masked = mask_n(sum(ev_krt == 1L)),
      post72_scr2x_only_no_krt_masked = mask_n(sum(ev_krt == 0L & ev_scr2x == 1L)),
      known_no_event_masked = mask_n(sum(ev_krt == 0L & has_p72 & ev_scr2x == 0L)),
      indeterminate_masked = mask_n(sum(indet)),
      indeterminate_pct = pct_safe(sum(indet), nrow(dB)),
      observed_class1_nonkrt_post72_scr2x_rate_pct = round(100 * c1_obs_scr2x_rate, 2)
    ),
    ascertainment_by_class = asc_class,
    regimes = list(
      complete_case_determinable = fit_log_rr(dB, y_obs, "Complete-case determinable (valid post-72h KRT or in-hosp post-72h SCr)", FALSE),
      indeterminate_as_non_event = fit_log_rr(dB, y_indet0, "Indeterminate treated as non-event (conservative EHR convention)", FALSE),
      plausible_bound_2x_c1_obs_rate_vs_0_c3 = fit_log_rr(dB, y_plaus_2x, "Plausible missingness bound: indeterminate Class 1 imputed at 2x observed C1 post-72h SCr>=2x rate vs 0% in Class 3", TRUE),
      plausible_bound_10pct_c1_vs_0pct_c3 = fit_log_rr(dB, y_plaus_10, "Plausible tipping bound: 10% missed SCr>=2x among indeterminate Class 1 vs 0% in Class 3", TRUE),
      extreme_worst_case_c1_1_c3_0 = fit_log_rr(dB, y_worst, "Extreme worst-case bound (all indeterminate Class 1 = 1, Class 2/3 = 0)", FALSE),
      extreme_best_case_c1_0_c3_1 = fit_log_rr(dB, y_best, "Extreme best-case bound (all indeterminate Class 3 = 1, Class 1/2 = 0)", FALSE)
    )
  )
}

mod4_renal <- list(
  mimic_iv = run_time_aligned_renal_comp(dmB, FALSE),
  eicu_crd = run_time_aligned_renal_comp(deB, TRUE)
)

# ==============================================================================
# MODULE 4B: Dual-Channel Completeness Inside `no_measurable_aki_at_72h`
# ==============================================================================
log_ts("Module 4B: Dual-channel completeness audit inside Stage 3 `no_measurable_aki_at_72h`...")

audit_no_aki_dual <- function(d_rs, tm_col, st_col) {
  sub <- d_rs[d_rs$kd_lab == "3" & d_rs$status_at_72h == "no_measurable_aki_at_72h", , drop = FALSE]
  both_ok <- (sub$recent_scr_eval_48_72 == 1) & (sub$recent_uo_eval_60_72 == 1)
  sngl_ok <- (sub$recent_scr_eval_48_72 + sub$recent_uo_eval_60_72) == 1
  summ_sub <- function(x) {
    n <- nrow(x); ev <- sum(x[[st_col]] == 1L)
    by_c <- setNames(lapply(1:3, function(k) {
      xk <- x[x$traj_class == k, , drop = FALSE]; nk <- nrow(xk); ek <- sum(xk[[st_col]] == 1L)
      list(n_masked = mask_n(nk), pct = pct_safe(nk, n), events_masked = mask_n(ek),
           cif600_pct = if (nk >= SMALL_CELL) round(100 * aj_cif(xk[[tm_col]], xk[[st_col]], T0), 2) else NULL)
    }), paste0("Class_", 1:3))
    list(n_masked = mask_n(n), events_masked = mask_n(ev),
         cif600_overall_pct = if (n >= SMALL_CELL) round(100 * aj_cif(x[[tm_col]], x[[st_col]], T0), 2) else NULL,
         by_class = by_c)
  }
  list(
    total_no_measurable_aki_stage3 = summ_sub(sub),
    both_recent_channels_complete_scr48_72_and_uo60_72 = summ_sub(sub[both_ok, , drop = FALSE]),
    single_recent_channel_only = summ_sub(sub[sngl_ok, , drop = FALSE])
  )
}

mod4_noaki <- list(
  mimic_iv = list(riskset_A = audit_no_aki_dual(dmA, "A72_tm", "A72_st"),
                  riskset_B = audit_no_aki_dual(dmB, "B72_tm_ext", "B72_st_ext")),
  eicu_crd = list(riskset_A = audit_no_aki_dual(deA, "A72_tm", "A72_st"),
                  riskset_B = audit_no_aki_dual(deB, "B72_tm_ext", "B72_st_ext"))
)

# ==============================================================================
# MODULE 4C: `suite_A48_strict_index_icu` No-Diuretic (`log1p_furo` Removed) Check
# ==============================================================================
log_ts(sprintf("Module 4C: Suite A48 no-diuretic (log1p_furo removed) sensitivity (B=%d hospital-cluster reps)...", N_BOOT_48H))

m_s48 <- as.data.frame(nanoparquet::read_parquet(file.path(PREP48_DIR, "mimic_strict48_clean.parquet")))
e_s48 <- as.data.frame(nanoparquet::read_parquet(file.path(PREP48_DIR, "eicu_strict48_clean.parquet")))
m_p5  <- as.data.frame(nanoparquet::read_parquet(file.path(PREP48_DIR, "v5_02_prep_mimic.parquet")))
e_p5  <- as.data.frame(nanoparquet::read_parquet(file.path(PREP48_DIR, "v5_02_prep_eicu.parquet")))
m_lock <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "v3_unified", "mimic_v3_locked.parquet")))
e_lock <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "v3_unified", "eicu_v3_locked.parquet")))
m_wide <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "mimic", "cohort_wide.parquet")))
e_wide <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "eicu", "cohort_wide.parquet")))
m_ts   <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "mimic", "timeseries_72h_long.parquet")))
e_ts   <- as.data.frame(nanoparquet::read_parquet(file.path(PROC_DIR, "eicu", "timeseries_72h_long.parquet")))

sofa_le48 <- function(ts_df) {
  ts_df %>% filter(as.integer(window_idx) <= 3L) %>% group_by(cohort_stay_id) %>%
    summarise(sofa48_max = if (any(is.finite(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_, .groups = "drop")
}
m_sf48 <- sofa_le48(m_ts); e_sf48 <- sofa_le48(e_ts)

assemble_A48 <- function(wide_df, lock_df, s48_df, p5_df, sf48_df, is_eicu = FALSE) {
  d <- wide_df %>%
    select(cohort_stay_id, age_years, gender, non_renal_sofa_w0, in_hosp_death_hr_from_icu, death_in_hosp, icu_los_hours) %>%
    left_join(lock_df %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id") %>%
    left_join(s48_df, by = "cohort_stay_id") %>%
    left_join(p5_df, by = "cohort_stay_id") %>%
    left_join(sf48_df, by = "cohort_stay_id")
  t_dth  <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), d$in_hosp_death_hr_from_icu, NA_real_)
  t_pre  <- as.numeric(d$v5_pre_krt_hr)
  t_ikrt <- as.numeric(d$v5_icu_krt_onset_hr)
  icu_los <- as.numeric(d$icu_los_hours)
  at_A48 <- (icu_los > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_pre) | t_pre > 48.0)
  icu_dth <- ifelse(is.finite(t_dth) & t_dth <= icu_los + 1.0, t_dth, NA_real_)
  icu_ex  <- ifelse(is.na(icu_dth), icu_los, NA_real_)
  ka1 <- is.finite(t_ikrt) & t_ikrt > 48.0 & t_ikrt <= pmin(icu_los + 1e-6, 672.0)
  ka2 <- is.finite(icu_dth) & icu_dth > 48.0 & icu_dth <= 672.0
  ka3 <- is.finite(icu_ex)  & icu_ex  > 48.0 & icu_ex  <= 672.0
  ta1 <- ifelse(ka1, t_ikrt, Inf); ta2 <- ifelse(ka2, icu_dth, Inf); ta3 <- ifelse(ka3, icu_ex, Inf)
  teva <- pmin(ta1, ta2, ta3, 672.0)
  sta <- ifelse(ta1 <= ta2 & ta1 <= ta3 & ta1 <= 672.0, 1L, ifelse((ta2 <= ta3 & ta2 <= 672.0) | (ta3 <= 672.0), 2L, 0L))
  d$A48_at_risk <- as.integer(at_A48); d$A48_ev <- as.integer(at_A48 & sta == 1L)
  d$A48_tm <- pmax(0.05, teva - 48.0); d$A48_st <- sta
  if (is_eicu) d$hospitalid <- as.integer(d$raw_hospitalid)
  d
}

m48 <- assemble_A48(m_wide, m_lock, m_s48, m_p5, m_sf48, FALSE)
e48 <- assemble_A48(e_wide, e_lock, e_s48, e_p5, e_sf48, TRUE)

build_feats48 <- function(df, fz = NULL) {
  b_scr <- as.numeric(df$baseline_scr_s48); f_scr <- as.numeric(df$scr_first_s48); l_scr <- as.numeric(df$scr_last_s48)
  uo_ml <- as.numeric(df$uo_48h_s48_ml); uo_rt <- as.numeric(df$uo_rate_48h_s48); fb_ml <- as.numeric(df$net_fb_48h_s48_ml)
  mp <- as.numeric(df$map_mean_s48); lac <- as.numeric(df$lac_s48)
  sf48 <- ifelse(is.finite(df$sofa48_max), as.numeric(df$sofa48_max), as.numeric(df$non_renal_sofa_w0))
  kd48 <- as.numeric(df$kdigo_stage_48h_strict)
  if (is.null(fz)) {
    sm <- function(x, fb) { v <- median(x[is.finite(x)]); if (is.finite(v)) v else fb }
    fz <- list(base_scr = sm(b_scr[b_scr > 0], 1.1), uo_ml = sm(uo_ml[uo_ml >= 0], 2500), uo_rt = sm(uo_rt[uo_rt >= 0], 0.7),
               fb_ml = sm(fb_ml, 500), map = sm(mp, 75), lac = sm(lac, 2.0), sofa48 = sm(sf48, 4.0))
  }
  bc <- ifelse(is.finite(b_scr) & b_scr > 0, b_scr, fz$base_scr)
  fc <- ifelse(is.finite(f_scr) & f_scr > 0, f_scr, bc)
  lc <- ifelse(is.finite(l_scr) & l_scr > 0, l_scr, bc)
  feat <- data.frame(
    age_10 = ifelse(is.finite(df$age_years), as.numeric(df$age_years) / 10.0, 6.5),
    male = ifelse(is.na(df$gender), 0.0, as.numeric(toupper(as.character(df$gender)) == "M")),
    lac_imp = ifelse(is.finite(lac), lac, fz$lac), lac_miss = as.numeric(!is.finite(lac)),
    sofa48 = ifelse(is.finite(sf48), sf48, fz$sofa48),
    kdigo48 = ifelse(is.finite(kd48), pmin(3.0, pmax(0.0, kd48)), 0.0),
    log_base_scr = log(pmax(bc, 0.2)), log_last_scr = log(pmax(lc, 0.2)),
    delta_scr_vs_base = lc - bc, delta_scr_in_win = lc - fc,
    scr_slope_subwin = ifelse(is.finite(df$scr_slope_subwin_s48), as.numeric(df$scr_slope_subwin_s48), 0.0),
    log1p_uo = log1p(pmax(0.0, ifelse(is.finite(uo_ml), uo_ml, fz$uo_ml)) / 100.0),
    uo_rate = ifelse(is.finite(uo_rt), pmax(0.0, uo_rt), fz$uo_rt),
    asinh_fb = asinh(ifelse(is.finite(fb_ml), fb_ml, fz$fb_ml) / 500.0),
    map_10 = ifelse(is.finite(mp), mp, fz$map) / 10.0,
    asinh_vis = asinh(pmax(0.0, ifelse(is.finite(df$vis_max_s48), as.numeric(df$vis_max_s48), 0.0)) / 10.0),
    log1p_furo = log1p(pmax(0.0, ifelse(is.finite(df$furo_sum_s48), as.numeric(df$furo_sum_s48), 0.0)) / 40.0)
  )
  list(feat = feat, frozen_meds = fz)
}

fm48 <- build_feats48(m48, NULL); fe48 <- build_feats48(e48, fm48$frozen_meds)
FEATS_S1_ORIG   <- c("age_10", "male", "lac_imp", "lac_miss", "sofa48", "log_base_scr", "log_last_scr",
                     "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_subwin", "log1p_uo", "uo_rate",
                     "asinh_fb", "map_10", "asinh_vis", "log1p_furo")
FEATS_S1_NOFURO <- setdiff(FEATS_S1_ORIG, "log1p_furo")
FEATS_B8        <- c("age_10", "male", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_D2_ORIG   <- c(FEATS_S1_ORIG, "kdigo48")
FEATS_D2_NOFURO <- c(FEATS_S1_NOFURO, "kdigo48")

fit_s1_48 <- function(cols) {
  tr <- which(!is.na(m48$traj_class)); yc <- as.integer(m48$traj_class[tr] == 3L)
  pf <- grf::probability_forest(X = as.matrix(fm48$feat[tr, cols, drop = FALSE]),
                                Y = factor(yc, levels = c(0L, 1L)),
                                num.trees = NUM_TREES, num.threads = CORES, seed = SEED)
  p_oob <- pmin(0.995, pmax(0.005, as.numeric(predict(pf)$predictions[, "1"])))
  pm <- rep(NA_real_, nrow(m48)); pm[tr] <- p_oob
  nt <- which(is.na(m48$traj_class))
  if (length(nt) > 0L) pm[nt] <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = as.matrix(fm48$feat[nt, cols, drop = FALSE]))$predictions[, "1"])))
  pe <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = as.matrix(fe48$feat[, cols, drop = FALSE]))$predictions[, "1"])))
  ei <- which(!is.na(e48$traj_class)); ye <- as.integer(e48$traj_class[ei] == 3L)
  list(pm = pm, pe = pe, mimic_oob_auroc = round(calc_auroc(yc, p_oob), 4),
       eicu_frozen_auroc = round(calc_auroc(ye, pe[ei]), 4), eicu_frozen_auprc = round(calc_auprc(ye, pe[ei]), 4))
}

fit_fg48 <- function(d, vars) {
  uv <- vars[vapply(vars, function(v) sd(d[[v]], na.rm = TRUE) > 1e-8, logical(1))]
  X <- as.matrix(d[, uv, drop = FALSE])
  fg <- cmprsk::crr(d$A48_tm, d$A48_st, X, failcode = 1, cencode = 0, maxiter = 100)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(X)))
  idx <- which(pr0[, 1] <= 624.0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(vars = uv, coef = setNames(as.numeric(fg$coef), uv), bh0_624 = -log(1.0 - cif0))
}
pred_fg48 <- function(obj, d) {
  lp <- as.numeric(as.matrix(d[, obj$vars, drop = FALSE]) %*% as.numeric(obj$coef))
  list(lp = lp, prob = pmin(0.999, pmax(1e-5, 1.0 - exp(-obj$bh0_624 * exp(pmin(pmax(lp, -8), 8))))))
}

s1_orig   <- fit_s1_48(FEATS_S1_ORIG)
s1_nofuro <- fit_s1_48(FEATS_S1_NOFURO)

dm48 <- cbind(m48[, c("A48_at_risk", "A48_ev", "A48_tm", "A48_st"), drop = FALSE], fm48$feat)
dm48$logit_p_orig <- qlogis(s1_orig$pm); dm48$logit_p_nf <- qlogis(s1_nofuro$pm)
dm48 <- dm48[dm48$A48_at_risk == 1L, , drop = FALSE]

de48 <- cbind(e48[, c("A48_at_risk", "A48_ev", "A48_tm", "A48_st", "hospitalid"), drop = FALSE], fe48$feat)
de48$logit_p_orig <- qlogis(s1_orig$pe); de48$logit_p_nf <- qlogis(s1_nofuro$pe)
de48 <- de48[de48$A48_at_risk == 1L, , drop = FALSE]

mb8 <- fit_fg48(dm48, FEATS_B8)
mc_o <- fit_fg48(dm48, c(FEATS_B8, "logit_p_orig"))
mc_n <- fit_fg48(dm48, c(FEATS_B8, "logit_p_nf"))

fit_pf48 <- function(cols, sd_p) {
  grf::probability_forest(X = as.matrix(dm48[, cols, drop = FALSE]),
                          Y = factor(dm48$A48_ev, levels = c(0L, 1L)),
                          num.trees = NUM_TREES, num.threads = CORES, seed = sd_p)
}
pred_pf48 <- function(pf, cols) {
  p <- pmin(0.999, pmax(1e-5, as.numeric(predict(pf, newdata = as.matrix(de48[, cols, drop = FALSE]))$predictions[, "1"])))
  list(lp = qlogis(p), prob = p)
}

pf_d2_o  <- fit_pf48(FEATS_D2_ORIG, SEED + 11L)
pf_d2p_o <- fit_pf48(c(FEATS_D2_ORIG, "logit_p_orig"), SEED + 22L)
pf_d2_n  <- fit_pf48(FEATS_D2_NOFURO, SEED + 33L)
pf_d2p_n <- fit_pf48(c(FEATS_D2_NOFURO, "logit_p_nf"), SEED + 44L)

pr_e48 <- list(
  b_8var = pred_fg48(mb8, de48),
  c_8var_plus_pC3_orig = pred_fg48(mc_o, de48),
  c_8var_plus_pC3_nofuro = pred_fg48(mc_n, de48),
  d2_17var_orig = pred_pf48(pf_d2_o, FEATS_D2_ORIG),
  d2_16var_nofuro = pred_pf48(pf_d2_n, FEATS_D2_NOFURO),
  d2_17var_plus_pC3_orig = pred_pf48(pf_d2p_o, c(FEATS_D2_ORIG, "logit_p_orig")),
  d2_16var_nofuro_plus_pC3 = pred_pf48(pf_d2p_n, c(FEATS_D2_NOFURO, "logit_p_nf"))
)
pairs_48 <- list(
  c_nofuro_vs_c_orig = c("c_8var_plus_pC3_orig", "c_8var_plus_pC3_nofuro"),
  d2_nofuro_vs_d2_orig = c("d2_17var_orig", "d2_16var_nofuro"),
  d2p_nofuro_vs_d2p_orig = c("d2_17var_plus_pC3_orig", "d2_16var_nofuro_plus_pC3"),
  c_nofuro_vs_b_8var = c("b_8var", "c_8var_plus_pC3_nofuro"),
  d2p_nofuro_vs_d2_nofuro = c("d2_16var_nofuro", "d2_16var_nofuro_plus_pC3"),
  d2_nofuro_vs_c_nofuro = c("c_8var_plus_pC3_nofuro", "d2_16var_nofuro")
)

eval_48_paired <- function(de_df, pr_list, pairs, B, seed) {
  strats <- names(pr_list)
  tm <- de_df$A48_tm; st <- de_df$A48_st; y <- de_df$A48_ev; cl <- de_df$hospitalid
  ev_idx <- function(idx) {
    if (sum(y[idx] == 1L) < 2L || sum(y[idx] == 0L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) {
      lp <- pr_list[[s]]$lp[idx]; p <- pr_list[[s]]$prob[idx]
      c(uno_c = calc_uno_fg_ipcw_cindex(tm[idx], st[idx], lp, tau = 624.0),
        calc_cal_metrics(y[idx], p),
        dca5 = calc_dca_nb(y[idx], p, 0.05), dca10 = calc_dca_nb(y[idx], p, 0.10), dca15 = calc_dca_nb(y[idx], p, 0.15))
    }); names(sg) <- strats
    dl <- lapply(pairs, function(pr) {
      a <- pr[1]; b <- pr[2]
      c(delta_uno_c = unname(sg[[b]]["uno_c"] - sg[[a]]["uno_c"]),
        delta_brier = unname(sg[[b]]["brier"] - sg[[a]]["brier"]),
        delta_oe = unname(sg[[b]]["oe"] - sg[[a]]["oe"]),
        delta_dca5 = unname(sg[[b]]["dca5"] - sg[[a]]["dca5"]),
        delta_dca10 = unname(sg[[b]]["dca10"] - sg[[a]]["dca10"]),
        delta_dca15 = unname(sg[[b]]["dca15"] - sg[[a]]["dca15"]))
    })
    list(single = sg, deltas = dl)
  }
  pt <- ev_idx(seq_len(nrow(de_df)))
  rs <- make_resampler(nrow(de_df), cl)
  bt <- Filter(Negate(is.null), mclapply(seq_len(B), function(b) { set.seed(seed + b); ev_idx(rs()) }, mc.cores = CORES))
  single <- setNames(lapply(strats, function(s) {
    mn <- names(pt$single[[s]])
    res <- setNames(lapply(mn, function(m) summ_boot(unname(pt$single[[s]][m]), vapply(bt, function(x) unname(x$single[[s]][m]), numeric(1)),
                                                     if (grepl("^dca", m)) 2L else 4L, FALSE)), mn)
    res$expected_events_sum <- round(sum(pr_list[[s]]$prob), 2); res$observed_events_masked <- mask_n(sum(y == 1L))
    res
  }), strats)
  deltas <- setNames(lapply(names(pairs), function(pn) {
    dn <- names(pt$deltas[[pn]])
    setNames(lapply(dn, function(m) summ_boot(unname(pt$deltas[[pn]][m]), vapply(bt, function(x) unname(x$deltas[[pn]][m]), numeric(1)),
                                              if (grepl("dca", m)) 2L else 4L, TRUE)), dn)
  }), names(pairs))
  list(n_lm48_masked = mask_n(nrow(de_df)), n_hospitals = length(unique(na.omit(cl))),
       n_events_masked = mask_n(sum(y == 1L)), n_boot_requested = B, n_boot_valid = length(bt),
       single_models = single, paired_deltas = deltas)
}

mod4_a48_nofuro <- list(
  mimic_train_A48_masked = mask_n(nrow(dm48)),
  mimic_train_A48_events_masked = mask_n(sum(dm48$A48_ev == 1L)),
  stage1_classifier_comparison = list(
    original_16var = list(n_features = length(FEATS_S1_ORIG), mimic_oob_auroc = s1_orig$mimic_oob_auroc,
                          eicu_frozen_auroc = s1_orig$eicu_frozen_auroc, eicu_frozen_auprc = s1_orig$eicu_frozen_auprc),
    no_furo_15var = list(n_features = length(FEATS_S1_NOFURO), mimic_oob_auroc = s1_nofuro$mimic_oob_auroc,
                         eicu_frozen_auroc = s1_nofuro$eicu_frozen_auroc, eicu_frozen_auprc = s1_nofuro$eicu_frozen_auprc)
  ),
  eicu_suite_A48_paired_evaluation = eval_48_paired(de48, pr_e48, pairs_48, N_BOOT_48H, 45000L)
)

# ==============================================================================
# Assemble & Guard Final R Payload
# ==============================================================================
payload <- list(
  method_notes = list(
    module1_rt72 = "Removed baseline_ckd_flag and has_cardiogenic_shock (untimed discharge/full-stay diagnoses) from all 72-h models; kept MIMIC-IV Risk Set A, eICU-CRD Risk Set A, Stage 3 A, and locked trajectory assignments strictly unchanged; fitted solely on full MIMIC-IV Risk Set A and evaluated frozen in eICU overall A, Stage 3 A, and <=72-h early-identifiable A with 1,000 hospital-cluster bootstrap replicates.",
    module2_pathway_std = "Paired absolute attenuation (crude_ARD - std_ARD, pp) computed inside each bootstrap draw; evaluated across 4 standard population weight schemes (own, pooled MIMIC+eICU, stable Class 1, worsening Class 3), eICU 4-stratum retaining scr_stage_uo_not_assessable, and exact 12-h zero-mL anuria; cross-cohort additive interaction difference replaces unstable zero-event multiplicative Fine-Gray Wald test.",
    module3_budget_cal_rawmiss = "Fixed review budgets (25.0% matching worsening trajectory; 32.0% matching SCr-reached-Stage-3) evaluated with 1,000 hospital-cluster paired bootstrap replicates plus matched-rule-count sensitivity; calibration curve bins export mean predicted risk and 28-day Aalen-Johansen CIF with PhysioNet <10 event masking; zero-coefficient raw_missing counterfactual isolates direct coefficient effect without refitting.",
    module4_renal_and_48h = "Time-aligned renal composite restricts KRT to valid post-72h Risk Set B extended KRT and SCr>=2x to last in-hospital SCr strictly at t > 72 h and <= min(672 h, death/discharge), marking stays without post-72h SCr or KRT as indeterminate; Suite A48 no-diuretic sensitivity removes log1p_furo from both Stage 1 and Stage 2 GRF with 400 hospital-cluster replicates."
  ),
  module1_rt72_benchmarks = mod1_rt72,
  module2_pathway_std_expansion = mod2_res,
  module3_budget_cal_rawmiss = mod3_res,
  module4_time_aligned_renal_composite = mod4_renal,
  module4_no_measurable_aki_dual_channel = mod4_noaki,
  module4_suite_A48_no_furo = mod4_a48_nofuro
)
assert_no_forbidden_keys(payload)
write_json(payload, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Wrote v6_01_stats.R output -> %s", basename(OUT_JSON)))
