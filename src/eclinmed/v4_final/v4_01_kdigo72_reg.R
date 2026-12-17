#!/usr/bin/env Rscript
# ==============================================================================
# v4_01_kdigo72_reg.R — R helper for v4_01_boundary_kdigo72_and_bench.py
#   (1) Locked 7-covariate Fine-Gray C3 vs C1 sHR on risk sets A / B (index, extended,
#       strict CRRT on same set), pre-ICU-baseline subset, eICU tx-coverage >= 80 %;
#       MIMIC patient bootstrap / eICU hospital-cluster bootstrap CIs.
#   (2) Within-stage (kdigo_72h_strict 0-3) CIF at 600 h and ARD C3-C1 / C3-C2 with
#       bootstrap CI + empirical p; pathway (UO-only / SCr-only / both / other channel
#       not assessable), persistence, strict-anuria, SCr-only and pre-ICU-baseline variants.
#   (3) 72-h benchmark: m0, m_raw_all, m_raw_nl (ns df=3), m_raw_all_plus_traj4,
#       m_raw_all_plus_traj1 (frozen 1-marker SCr-only classes, common scorable subset);
#       fit MIMIC -> frozen eICU; paired eICU hospital-cluster bootstrap of deltas.
#   (4) Renal-only composite adjusted RR (complete SCr follow-up subset vs all).
# Reads only a 0700 temp analysis parquet; writes only masked aggregates.
# ==============================================================================

V4_TAG <- "v4_01-R"
source("src/eclinmed/v4_final/v4_common.R")
source_functions_only("src/r/01_trajectory_lcmm.R", keep = c("preprocess_longitudinal_panel", "format_posterior_assignments",
                                                         "summarise_sanitized_dist", "compute_skewness", "mask_small_cell"))

MODE     <- tolower(get_arg("--mode", "mock"))
ANA_PQ   <- get_arg("--analysis-pq")
TS_M     <- get_arg("--ts-mimic")
TS_E     <- get_arg("--ts-eicu")
AB_RDS   <- get_arg("--ablation-rds")
OUT_JSON <- get_arg("--out-json")
N_BOOT   <- as.integer(get_arg("--n-boot", "40"))
CORES    <- max(1L, as.integer(get_arg("--cores", "2")))
T0       <- 600.0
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
  prep <- preprocess_longitudinal_panel(ts, frozen_params = mo$frozen_params)
  dat <- prep$data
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
  d$kd_strict_anuria_lab <- kd_lab(d$kd72s_strict_anuria)
  d$kd_scr_only_lab <- kd_lab(d$kd72s_scr_only)
  d$stage_path <- ifelse(d$kd_lab %in% c("2", "3"), paste0("stage", d$kd_lab, "_", d$kd72s_pathway), "other")
  d$stage_persist <- ifelse(d$kd_lab %in% c("2", "3") & is.finite(d$kd72s_persistent_at_72h),
                            paste0("stage", d$kd_lab, ifelse(d$kd72s_persistent_at_72h == 1, "_persistent_at_72h", "_recovered_by_72h")), "other")
  s1 <- tryCatch(score_1marker(if (cn == "mimic") TS_M else TS_E, d$cohort_stay_id), error = function(e) { log_ts(paste("1-marker scoring failed:", conditionMessage(e))); NULL })
  d$traj1_class <- if (is.null(s1)) NA_integer_ else s1$traj1_class[match(d$cohort_stay_id, s1$cohort_stay_id)]
  cohorts[[cn]] <- d
}
log_ts(sprintf("Loaded analysis table: MIMIC n=%d, eICU n=%d", nrow(cohorts$mimic), nrow(cohorts$eicu)))

# ---------------- (1) Fine-Gray sHR blocks ------------------------------------
fg_blocks <- function(d, is_e, seed) {
  cl <- function(x) if (is_e) x$hospitalid else NULL
  A <- d[d$rsA72 == 1, , drop = FALSE]; B <- d[d$rsB72 == 1, , drop = FALSE]
  Apre <- A[A$baseline_src_strict == "pre_icu_7d", , drop = FALSE]
  Bpre <- B[B$baseline_src_strict == "pre_icu_7d", , drop = FALSE]
  out <- list(
    riskset_A_strict_index_icu = boot_fg_c3(A, "A72_tm", "A72_st", cl(A), N_BOOT, CORES, seed + 1L),
    riskset_B_index_capture = fit_fg_c3(B, "B72_tm_idx", "B72_st_idx"),
    riskset_B_extended_capture = boot_fg_c3(B, "B72_tm_ext", "B72_st_ext", cl(B), N_BOOT, CORES, seed + 2L),
    riskset_B_strict_crrt_same_locked_set = fit_fg_c3(B, "B72_tm_crrt", "B72_st_crrt"),
    pre_icu_baseline_subset_riskset_A = fit_fg_c3(Apre, "A72_tm", "A72_st"),
    pre_icu_baseline_subset_riskset_B_extended = fit_fg_c3(Bpre, "B72_tm_ext", "B72_st_ext")
  )
  if (is_e) {
    Ah <- A[is.finite(A$tx_cov) & A$tx_cov >= 0.8, , drop = FALSE]
    Bh <- B[is.finite(B$tx_cov) & B$tx_cov >= 0.8, , drop = FALSE]
    out$tx_coverage_ge80_riskset_A <- c(fit_fg_c3(Ah, "A72_tm", "A72_st"), list(hospitals_nonmissing = length(unique(na.omit(Ah$hospitalid)))))
    out$tx_coverage_ge80_riskset_B_extended <- c(fit_fg_c3(Bh, "B72_tm_ext", "B72_st_ext"), list(hospitals_nonmissing = length(unique(na.omit(Bh$hospitalid)))))
  }
  out
}

# ---------------- (2) Within-stage CIF / ARD blocks ---------------------------
STAGES <- c("0", "1", "2", "3")
PATH_LV <- c(paste0("stage2_", c("uo_only", "scr_only", "both", "other_channel_not_assessable")),
             paste0("stage3_", c("uo_only", "scr_only", "both", "other_channel_not_assessable")))
PERS_LV <- c("stage2_persistent_at_72h", "stage2_recovered_by_72h", "stage3_persistent_at_72h", "stage3_recovered_by_72h")

ard_blocks <- function(d, is_e, seed) {
  cl <- function(x) if (is_e) x$hospitalid else NULL
  A <- d[d$rsA72 == 1, , drop = FALSE]; B <- d[d$rsB72 == 1, , drop = FALSE]
  rb <- function(x, col, lv, tm, st, s) run_strat_ard(x, col, lv, tm, st, T0, cl(x), N_BOOT, CORES, s)
  out <- list(
    resampling = if (is_e) "eICU hospital-cluster percentile bootstrap" else "MIMIC patient-level percentile bootstrap",
    riskset_A_by_kdigo72_strict = rb(A, "kd_lab", STAGES, "A72_tm", "A72_st", seed + 10L),
    riskset_B_by_kdigo72_strict = rb(B, "kd_lab", STAGES, "B72_tm_ext", "B72_st_ext", seed + 20L),
    riskset_A_pathway_within_stage23 = rb(A, "stage_path", PATH_LV, "A72_tm", "A72_st", seed + 30L),
    riskset_B_pathway_within_stage23 = rb(B, "stage_path", PATH_LV, "B72_tm_ext", "B72_st_ext", seed + 40L),
    riskset_A_persistence_within_stage23 = rb(A, "stage_persist", PERS_LV, "A72_tm", "A72_st", seed + 50L),
    riskset_B_persistence_within_stage23 = rb(B, "stage_persist", PERS_LV, "B72_tm_ext", "B72_st_ext", seed + 60L),
    riskset_A_strict_anuria_exact_zero_staging = rb(A, "kd_strict_anuria_lab", STAGES, "A72_tm", "A72_st", seed + 65L),
    riskset_B_strict_anuria_exact_zero_staging = rb(B, "kd_strict_anuria_lab", STAGES, "B72_tm_ext", "B72_st_ext", seed + 70L),
    riskset_A_scr_only_kdigo_staging = rb(A, "kd_scr_only_lab", STAGES, "A72_tm", "A72_st", seed + 75L),
    riskset_B_scr_only_kdigo_staging = rb(B, "kd_scr_only_lab", STAGES, "B72_tm_ext", "B72_st_ext", seed + 80L),
    riskset_A_pre_icu_baseline_subset_by_stage = rb(A[A$baseline_src_strict == "pre_icu_7d", , drop = FALSE], "kd_lab", c("2", "3"), "A72_tm", "A72_st", seed + 90L),
    riskset_B_pre_icu_baseline_subset_by_stage = rb(B[B$baseline_src_strict == "pre_icu_7d", , drop = FALSE], "kd_lab", c("2", "3"), "B72_tm_ext", "B72_st_ext", seed + 95L)
  )
  if (is_e) {
    Ah <- A[is.finite(A$tx_cov) & A$tx_cov >= 0.8, , drop = FALSE]
    Bh <- B[is.finite(B$tx_cov) & B$tx_cov >= 0.8, , drop = FALSE]
    out$tx_coverage_ge80_riskset_A_by_kdigo72_strict <- rb(Ah, "kd_lab", STAGES, "A72_tm", "A72_st", seed + 110L)
    out$tx_coverage_ge80_riskset_B_by_kdigo72_strict <- rb(Bh, "kd_lab", STAGES, "B72_tm_ext", "B72_st_ext", seed + 120L)
  }
  out
}

res_fg <- list(); res_ard <- list()
for (cn in names(cohorts)) {
  is_e <- cn == "eicu"
  log_ts(sprintf("[%s] Fine-Gray locked 7-covariate sHR blocks (n_boot=%d)...", cn, N_BOOT))
  res_fg[[cn]] <- fg_blocks(cohorts[[cn]], is_e, if (is_e) 2000L else 1000L)
  log_ts(sprintf("[%s] Within-stage CIF/ARD bootstrap blocks...", cn))
  res_ard[[cn]] <- ard_blocks(cohorts[[cn]], is_e, if (is_e) 4000L else 3000L)
}

# ---------------- (3) 72-h benchmark models -----------------------------------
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
VARS_NL <- c(VARS_M0, paste0("ns_lastscr_", 1:3), paste0("ns_dscr_", 1:3), "log1p_uo72_rate", "raw_missing")
MODEL_VARS <- list(m0 = VARS_M0, m_raw_all = VARS_RAW, m_raw_nl = VARS_NL,
                   m_raw_all_plus_traj4 = c(VARS_RAW, "c2", "c3"), m_raw_all_plus_traj1 = c(VARS_RAW, "t1_c2", "t1_c3"))

fit_fg_frozen <- function(f, tm, st, vars) {
  keep <- vapply(vars, function(v) sd(f[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]
  X <- as.matrix(f[, uv, drop = FALSE]); mu <- colMeans(X)
  Xc <- sweep(X, 2, mu)
  fg <- tryCatch(cmprsk::crr(tm, st, Xc, failcode = 1, cencode = 0, maxiter = 100), error = function(e) NULL)
  if (is.null(fg)) return(NULL)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xc)))
  idx <- which(pr0[, 1] <= T0); cif0 <- if (length(idx)) pr0[max(idx), 2] else 1e-5
  cif0 <- min(max(cif0, 1e-5), 0.999)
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
    if (sum(st[idx] == 1L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) single_metrics(tm[idx], st[idx], list(lp = pr_list[[s]]$lp[idx], prob = pr_list[[s]]$prob[idx])))
    names(sg) <- strats
    dl <- lapply(pairs, function(p) {
      a <- sg[[p[1]]]; b <- sg[[p[2]]]
      c(delta_uno_c = unname(b["uno_c"] - a["uno_c"]), delta_brier = unname(b["brier"] - a["brier"]),
        delta_oe = unname(b["oe"] - a["oe"]), delta_slope = unname(b["slope"] - a["slope"]),
        delta_dca5 = unname(b["dca5"] - a["dca5"]), delta_dca10 = unname(b["dca10"] - a["dca10"]), delta_dca15 = unname(b["dca15"] - a["dca15"]))
    })
    list(single = sg, deltas = dl)
  }
  pt <- ev_idx(seq_along(tm))
  if (is.null(pt)) return(list(note = "insufficient events for evaluation"))
  rs <- make_resampler(length(tm), cl)
  bt <- Filter(Negate(is.null), mclapply(seq_len(B), function(b) { set.seed(seed + b); ev_idx(rs()) }, mc.cores = CORES))
  single <- setNames(lapply(strats, function(s) {
    mn <- names(pt$single[[s]])
    setNames(lapply(mn, function(m) {
      dig <- if (grepl("^dca", m)) 2L else 4L
      summ_boot(unname(pt$single[[s]][m]), vapply(bt, function(x) unname(x$single[[s]][m]), numeric(1)), dig)
    }), mn)
  }), strats)
  deltas <- setNames(lapply(names(pairs), function(pn) {
    dn <- names(pt$deltas[[pn]])
    setNames(lapply(dn, function(m) {
      dig <- if (grepl("dca", m)) 2L else 4L
      summ_boot(unname(pt$deltas[[pn]][m]), vapply(bt, function(x) unname(x$deltas[[pn]][m]), numeric(1)), dig, with_p = TRUE)
    }), dn)
  }), names(pairs))
  list(n_masked = mask_n(length(tm)), n_events_masked = mask_n(sum(st == 1L)),
       n_clusters = if (is.null(cl)) NULL else length(unique(na.omit(cl))),
       n_boot_requested = B, n_boot_valid = length(bt), single_models = single, paired_deltas = deltas)
}

bench_set <- function(rs_col, tm_col, st_col, seed) {
  dm <- cohorts$mimic[cohorts$mimic[[rs_col]] == 1, , drop = FALSE]
  de <- cohorts$eicu[cohorts$eicu[[rs_col]] == 1, , drop = FALSE]
  fm <- build_feats(dm); fe <- build_feats(de, fm$fz)
  nm <- add_ns(fm$f); ne <- add_ns(fe$f, nm$basis)
  fmf <- nm$f; fef <- ne$f
  objs <- lapply(MODEL_VARS[c("m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4")], function(v) fit_fg_frozen(fmf, dm[[tm_col]], dm[[st_col]], v))
  ok_m1 <- !is.na(dm$traj1_class); ok_e1 <- !is.na(de$traj1_class)
  obj_t1 <- if (sum(ok_m1) > 20L) fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], MODEL_VARS$m_raw_all_plus_traj1) else NULL
  obj_t4_c <- if (sum(ok_m1) > 20L) fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], MODEL_VARS$m_raw_all_plus_traj4) else NULL
  obj_raw_c <- if (sum(ok_m1) > 20L) fit_fg_frozen(fmf[ok_m1, , drop = FALSE], dm[[tm_col]][ok_m1], dm[[st_col]][ok_m1], VARS_RAW) else NULL
  failed <- names(objs)[vapply(objs, is.null, logical(1))]
  if (length(failed) > 0L) return(list(note = paste("Fine-Gray fit failed:", paste(failed, collapse = ","))))
  pr_e <- lapply(objs, predict_frozen, f = fef)
  pr_m <- lapply(objs, predict_frozen, f = fmf)
  mimic_apparent <- lapply(pr_m, function(p) {
    s <- single_metrics(dm[[tm_col]], dm[[st_col]], p); as.list(round(s, 4))
  })
  main_eval <- run_paired_eval(de[[tm_col]], de[[st_col]], de$hospitalid, pr_e,
                               list(raw_all_vs_m0 = c("m0", "m_raw_all"), raw_nl_vs_raw_all = c("m_raw_all", "m_raw_nl"),
                                    traj4_vs_raw_all = c("m_raw_all", "m_raw_all_plus_traj4")), N_BOOT, seed)
  t1_eval <- NULL
  if (!is.null(obj_t1) && !is.null(obj_t4_c) && !is.null(obj_raw_c) && sum(ok_e1) > 20L) {
    fe1 <- fef[ok_e1, , drop = FALSE]
    t1_eval <- run_paired_eval(de[[tm_col]][ok_e1], de[[st_col]][ok_e1], de$hospitalid[ok_e1],
                               list(m_raw_all_common = predict_frozen(obj_raw_c, fe1),
                                    m_raw_all_plus_traj4_common = predict_frozen(obj_t4_c, fe1),
                                    m_raw_all_plus_traj1 = predict_frozen(obj_t1, fe1)),
                               list(traj1_vs_raw_all_common_subset = c("m_raw_all_common", "m_raw_all_plus_traj1"),
                                    traj4_vs_raw_all_common_subset = c("m_raw_all_common", "m_raw_all_plus_traj4_common")),
                               N_BOOT, seed + 500L)
    t1_eval$common_scorable_subset_mimic_masked <- mask_n(sum(ok_m1))
    t1_eval$common_scorable_subset_eicu_masked <- mask_n(sum(ok_e1))
  }
  coef_tab <- lapply(objs, function(o) {
    hr <- setNames(as.list(round(exp(o$coef), 3)), o$vars)
    list(converged = o$converged, n_vars = length(o$vars), dropped_zero_var = as.list(o$dropped_zero_var), sHR_per_unit = hr)
  })
  list(n_mimic_masked = mask_n(nrow(dm)), n_eicu_masked = mask_n(nrow(de)),
       mimic_events_masked = mask_n(sum(dm[[st_col]] == 1L)), eicu_events_masked = mask_n(sum(de[[st_col]] == 1L)),
       eicu_hospitals = length(unique(na.omit(de$hospitalid))),
       frozen_coefficients_mimic = coef_tab, mimic_apparent_metrics = mimic_apparent,
       eicu_frozen_paired_cluster_bootstrap = main_eval, eicu_frozen_traj1_common_subset = t1_eval)
}

log_ts("72-h benchmark: risk set A (strict index ICU)...")
bench_A <- bench_set("rsA72", "A72_tm", "A72_st", 6000L)
log_ts("72-h benchmark: risk set B (hospital-wide, extended capture)...")
bench_B <- bench_set("rsB72", "B72_tm_ext", "B72_st_ext", 6500L)

traj_agree <- lapply(cohorts, function(d) {
  ok <- !is.na(d$traj1_class) & !is.na(d$traj_class)
  tab <- table(factor(d$traj_class[ok], levels = 1:3), factor(d$traj1_class[ok], levels = 1:3))
  list(n_scored_masked = mask_n(sum(ok)), agreement_pct = pct_safe(sum(diag(tab)), sum(tab)),
       crosstab_4marker_rows_vs_1marker_cols_masked = lapply(setNames(1:3, paste0("C4m_", 1:3)), function(i)
         setNames(lapply(1:3, function(j) mask_n(tab[i, j])), paste0("C1m_", 1:3))))
})

# ---------------- (4) Renal-only composite RR ---------------------------------
renal_rr <- function(d, is_e) {
  B <- d[d$rsB72 == 1, , drop = FALSE]
  fit_rr <- function(x, lbl) {
    if (nrow(x) < 30L || sum(x$renal_only_comp) < 5L || sum(x$traj_class == 3L) < 3L) return(list(subset = lbl, n_masked = mask_n(nrow(x)), note = "insufficient"))
    x$c2 <- as.numeric(x$traj_class == 2L); x$c3 <- as.numeric(x$traj_class == 3L)
    used <- COV7_NAMES[vapply(COV7_NAMES, function(v) sd(x[[v]]) > 1e-8, logical(1))]
    fml <- as.formula(paste("renal_only_comp ~ c2 + c3 +", paste(used, collapse = " + ")))
    g <- tryCatch(suppressWarnings(glm(fml, data = x, family = poisson(link = "log"))), error = function(e) NULL)
    if (is.null(g)) return(list(subset = lbl, note = "fit failed"))
    V <- tryCatch(if (is_e) sandwich::vcovCL(g, cluster = x$hospitalid, type = "HC0") else sandwich::vcovHC(g, type = "HC0"), error = function(e) vcov(g))
    b <- coef(g)["c3"]; se <- suppressWarnings(sqrt(V["c3", "c3"]))
    if (!is.finite(se) || !is.finite(b)) return(list(subset = lbl, n_masked = mask_n(nrow(x)), note = "non-finite robust variance"))
    crude <- setNames(lapply(1:3, function(k) { xk <- x[x$traj_class == k, ]; list(n_masked = mask_n(nrow(xk)), events_masked = mask_n(sum(xk$renal_only_comp)), pct = pct_safe(sum(xk$renal_only_comp), nrow(xk))) }), paste0("Class_", 1:3))
    list(subset = lbl, n_masked = mask_n(nrow(x)), events_masked = mask_n(sum(x$renal_only_comp)), crude_by_class = crude,
         c3_vs_c1_adj_RR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * se), 3), ci_high = round(exp(b + 1.96 * se), 3),
         p_value = signif(2 * pnorm(-abs(b / se)), 4),
         variance = if (is_e) "hospital-cluster robust (vcovCL HC0)" else "robust HC0")
  }
  list(all_riskset_B = fit_rr(B, "all B72"),
       complete_scr_followup_subset = fit_rr(B[B$has_scr_post72 == 1, , drop = FALSE], ">=1 in-hospital SCr after 72 h"))
}
res_rr <- list(mimic = renal_rr(cohorts$mimic, FALSE), eicu = renal_rr(cohorts$eicu, TRUE))

payload <- list(
  method_notes = list(
    fine_gray = "cmprsk::crr, locked 7 covariates + Class 2/Class 3 indicators; zero-variance covariates dropped and listed.",
    cif = "Aalen-Johansen cumulative incidence of first definite KRT at 600 h after the 72 h landmark; ARD in percentage points; percentile 95% CI; empirical two-sided p = min(1, 2*min(P(<=0), P(>=0))).",
    benchmark = "Fine-Gray fitted in MIMIC-IV with MIMIC-mean-centred covariates; frozen baseline CIF at 600 h; eICU predictions with zero recalibration. Uno IPCW competing-risk C (calc_uno_fg_ipcw_cindex, tau = 600); O:E, slope, Brier and DCA on the 28-day cumulative-incidence indicator.",
    natural_splines = "splines::ns(df = 3) bases for log last 72 h SCr and 0-72 h delta SCr with MIMIC-frozen knots."
  ),
  fine_gray_7cov = res_fg,
  within_stage_cif_ard = res_ard,
  benchmark_72h_riskset_A = bench_A,
  benchmark_72h_riskset_B = bench_B,
  four_marker_vs_one_marker_class_agreement = traj_agree,
  renal_only_composite_rr = res_rr
)
assert_no_forbidden_keys(payload)
write_json(payload, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Wrote helper JSON (%s)", basename(OUT_JSON)))
