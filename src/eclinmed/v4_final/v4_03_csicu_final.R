#!/usr/bin/env Rscript
# ==============================================================================
# v4_03_csicu_final.R — Renji CSICU final precision audit (called ONLY by run_csicu_v4_final.py)
#   1. KRT modality schema coverage + baseline SCr source breakdown by trajectory class.
#   2. Pure physiological 0-72h KDIGO stage 2-3 pathway decomposition (SCr-only / UO-only /
#      Both / other channel not assessable) with class composition & CRRT events;
#      physiology re-check (preop LVEF, invasive CVP, peak VIS, RPP, NT-proBNP, MAP)
#      (a) full cohort (4-marker), (b) excluding early <=72h CRRT & pre-CRRT windows only
#      (4-marker), (c) frozen 1-marker SCr-only classes (full & excl. early CRRT/pre-CRRT).
#   3. 72-h landmark (real n = 266) day-28 SCr unassessability by class + renal-only
#      composite (excl. death) RR under Primary, Complete-Case, Conservative Worst-Case
#      (C1 missing -> 1, C3 missing -> 0) and Optimistic Best-Case (C1 -> 0, C3 -> 1).
#   4. 48-h 3-cohort harmonized suite using v4_strict48_models.rds (explicit b_8var /
#      c_8var_plus_pC3 labels, 200-draw random tie-broken workload & 95% CI, plus
#      de-diuretic harmonized sensitivity).
# ==============================================================================

V4_TAG <- "v4_03-R"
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
AB_RDS     <- get_arg("--ablation-rds")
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
kw_p <- function(x, g) {
  ok <- is.finite(x) & !is.na(g); x <- x[ok]; g <- factor(g[ok])
  if (nlevels(g) < 2L || min(table(g)) < 2L) return(NULL)
  tryCatch(signif(kruskal.test(x ~ g)$p.value, 4), error = function(e) NULL)
}
wx_p <- function(a, b) {
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (length(a) < 2L || length(b) < 2L) return(NULL)
  tryCatch(signif(suppressWarnings(wilcox.test(a, b)$p.value), 4), error = function(e) NULL)
}

# --- Load surrogate-ID inputs & mode-matched frozen bundles ---
cohort <- as.data.frame(nanoparquet::read_parquet(file.path(IN_DIR, "cohort.parquet")))
long   <- as.data.frame(nanoparquet::read_parquet(file.path(IN_DIR, "long.parquet")))
meta_h <- fromJSON(file.path(IN_DIR, "meta_handoff.json"), simplifyVector = FALSE)
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

AB  <- readRDS(AB_RDS)
S48 <- readRDS(S48_RDS)
if (!identical(AB$meta$execution_mode, MODE)) stop("Mode mismatch in v3_ablation_models.rds; refusing silent fallback.")
if (!identical(S48$meta$execution_mode, MODE)) stop("Mode mismatch in v4_strict48_models.rds; refusing silent fallback.")
if (!identical(S48$meta$schema, "v4_strict48_b8var")) stop("Unexpected schema in v4_strict48_models.rds.")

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
post_1m <- function(dat, hp, ocol) {
  ids <- sort(unique(dat$subj_int)); tau2 <- if (!is.null(hp$tau2)) hp$tau2 else hp$tau^2
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]; ok <- !is.na(di[[ocol]])
    y <- di[[ocol]][ok]; tt <- di$time_12h[ok]; ni <- length(y)
    V <- matrix(tau2, ni, ni) + diag(hp$sigma^2, nrow = ni)
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(y, hp$beta[g, 1] + hp$beta[g, 2] * tt + hp$beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(hp$pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}
score_panel <- function(lm_df, b, ocols, params, perm, mtype = "multlcmm", hp = NULL) {
  dat <- preprocess_longitudinal_panel(lm_df, frozen_params = params)$data
  dat <- dat[rowSums(!is.na(dat[, ocols, drop = FALSE])) > 0L, , drop = FALSE]
  ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
  id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
  pp <- if (identical(mtype, "hlme_1marker")) post_1m(dat, hp, ocols[1L]) else post_m(dat, b, ocols)
  format_posterior_assignments(pp, id_map, perm, 3L)
}

long_m <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
                             scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg)
assign4 <- score_panel(long_m, B_FROZEN4, OUTCOMES4, FROZEN_STD4, derive_perm_k3(B_FROZEN4))
m1 <- AB$model_1marker_scr_only
assign1 <- score_panel(long_m, NULL, m1$outcome_cols, m1$frozen_params, m1$perm, "hlme_1marker", m1$hlme_params)

df <- cohort %>%
  inner_join(assign4 %>% select(cohort_stay_id, traj_class, traj_prob_c3), by = "cohort_stay_id") %>%
  left_join(assign1 %>% select(cohort_stay_id, traj1_class = traj_class), by = "cohort_stay_id")

# ==============================================================================
# PART 1: KRT modality coverage + Baseline SCr source by class
# ==============================================================================
log_ts("Part 1: KRT modality coverage & baseline SCr source by class...")
bsrc_lvls <- c("pre_icu_7d_lowest", "icu_0_6h_lowest", "icu_6_24h_first", "cached_value_fallback", "missing")
bsrc_tab <- setNames(lapply(c("all", "1", "2", "3"), function(cl) {
  sub <- if (cl == "all") df else df[df$traj_class == as.integer(cl), , drop = FALSE]
  n <- nrow(sub)
  out <- list(n_masked = mask_c(n))
  for (lv in bsrc_lvls) {
    k <- sum(as.character(sub$baseline_scr_source) == lv, na.rm = TRUE)
    out[[paste0(lv, "_n_masked")]] <- mask_c(k)
    out[[paste0(lv, "_pct")]] <- pct_c(k, n)
  }
  out
}), c("overall", "Class_1", "Class_2", "Class_3"))

part1 <- list(
  krt_modality_schema_audit = meta_h$krt_modality_schema_audit,
  crrt_event_counts = list(
    n_analysis_cohort_masked = mask_c(nrow(df)),
    crrt_any_28d_masked = mask_c(sum(df$crrt_any == 1, na.rm = TRUE)),
    crrt_le48h_masked = mask_c(sum(df$crrt_any == 1 & is.finite(df$crrt_onset_hr) & df$crrt_onset_hr <= 48, na.rm = TRUE)),
    crrt_le72h_masked = mask_c(sum(df$crrt_any == 1 & is.finite(df$crrt_onset_hr) & df$crrt_onset_hr <= 72, na.rm = TRUE)),
    post_48h_new_crrt_masked = mask_c(sum(df$post_48h_new_crrt == 1, na.rm = TRUE)),
    post_72h_new_crrt_masked = mask_c(sum(df$post_72h_new_crrt == 1, na.rm = TRUE))
  ),
  baseline_scr_source_by_class = bsrc_tab
)

# ==============================================================================
# PART 2: KDIGO 2-3 pathway decomposition + Pre-CRRT & 1-marker physiology audit
# ==============================================================================
log_ts("Part 2: Pure physiological 0-72h KDIGO 2-3 pathway & pre-CRRT / 1-marker physiology audit...")
kd_phys <- long %>%
  inner_join(cohort %>% select(cohort_stay_id, baseline_scr_mgdl), by = "cohort_stay_id") %>%
  arrange(cohort_stay_id, window_idx) %>%
  group_by(cohort_stay_id) %>%
  summarise(
    scr_eval = as.integer(is.finite(first(baseline_scr_mgdl)) && first(baseline_scr_mgdl) > 0 && any(is.finite(scr_mgdl))),
    scr_stg = {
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
    uo_stg = {
      u <- uo_ml_kg_h
      if (!any(is.finite(u))) NA_integer_ else {
        s3a <- any(is.finite(u) & u < 0.05)
        s3b <- length(u) >= 2L && any(vapply(2:length(u), function(i) is.finite(u[i - 1L]) && is.finite(u[i]) && ((u[i - 1L] + u[i]) / 2) < 0.3, logical(1)))
        s2  <- any(is.finite(u) & u < 0.5)
        if (s3a || s3b) 3L else if (s2) 2L else 0L
      }
    },
    .groups = "drop"
  ) %>%
  mutate(
    kd72_phys = ifelse(scr_eval == 0L & uo_eval == 0L, NA_integer_, pmax(ifelse(is.na(scr_stg), -1L, scr_stg), ifelse(is.na(uo_stg), -1L, uo_stg))),
    pathway = case_when(
      is.na(kd72_phys) | kd72_phys == 0L ~ "not_applicable",
      scr_eval == 1L & uo_eval == 1L & scr_stg >= kd72_phys & uo_stg >= kd72_phys ~ "both",
      scr_eval == 1L & scr_stg >= kd72_phys & uo_eval == 1L ~ "scr_only",
      uo_eval == 1L  & uo_stg >= kd72_phys & scr_eval == 1L ~ "uo_only",
      TRUE ~ "other_channel_not_assessable"
    )
  )
df <- df %>% left_join(kd_phys, by = "cohort_stay_id")

summarise_pathways <- function(d_sub, ev_col) {
  pws <- c("uo_only", "scr_only", "both", "other_channel_not_assessable")
  setNames(lapply(c(2L, 3L), function(stg) {
    ds <- d_sub[!is.na(d_sub$kd72_phys) & d_sub$kd72_phys == stg, , drop = FALSE]
    setNames(lapply(pws, function(pw) {
      dp <- ds[ds$pathway == pw, , drop = FALSE]
      by_c <- setNames(lapply(1:3, function(k) {
        dk <- dp[dp$traj_class == k, , drop = FALSE]
        list(n_masked = mask_c(nrow(dk)), crrt_events_masked = mask_c(sum(dk[[ev_col]] == 1, na.rm = TRUE)),
             pct_of_pathway = pct_c(nrow(dk), nrow(dp)))
      }), paste0("Class_", 1:3))
      list(n_pathway_masked = mask_c(nrow(dp)), crrt_events_masked = mask_c(sum(dp[[ev_col]] == 1, na.rm = TRUE)), by_class = by_c)
    }), pws)
  }), c("stage_2", "stage_3"))
}

# Physiology aggregation helper (all 0-72h windows vs pre-CRRT windows only)
agg_hemo <- function(l_in) {
  l_in %>% group_by(cohort_stay_id) %>% summarise(
    cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
    rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
    map_med = if (any(is.finite(map_mmhg))) median(map_mmhg, na.rm = TRUE) else NA_real_,
    vis_peak = if (any(is.finite(vis_score))) max(vis_score, na.rm = TRUE) else NA_real_,
    .groups = "drop"
  )
}
hemo_all <- agg_hemo(long)
long_pre <- long %>% inner_join(cohort %>% select(cohort_stay_id, crrt_any, crrt_onset_hr), by = "cohort_stay_id") %>%
  filter(crrt_any == 0 | is.na(crrt_onset_hr) | ((window_idx + 1L) * 12.0 <= crrt_onset_hr))
hemo_pre <- agg_hemo(long_pre)

phys_table <- function(d_in, hemo_df, cls_col, lbl) {
  j <- d_in %>% left_join(hemo_df, by = "cohort_stay_id")
  j <- j[!is.na(j[[cls_col]]), , drop = FALSE]
  cls <- as.integer(j[[cls_col]])
  vars <- list(
    preop_lvef_pct = list(col = "baseline_lvef_pct", dig = 0L),
    invasive_cvp_mmhg = list(col = "cvp_med", dig = 1L),
    peak_vis_score = list(col = "vis_peak", dig = 1L),
    rpp_mmhg = list(col = "rpp_med", dig = 1L),
    baseline_ntprobnp_pgml = list(col = "baseline_np_pgml", dig = 0L),
    map_mmhg = list(col = "map_med", dig = 1L)
  )
  rows <- setNames(lapply(names(vars), function(vn) {
    v <- j[[vars[[vn]]$col]]; dg <- vars[[vn]]$dig
    list(Class_1 = med_c(v[cls == 1L], dg), Class_2 = med_c(v[cls == 2L], dg), Class_3 = med_c(v[cls == 3L], dg),
         kruskal_wallis_p = kw_p(v, cls), c3_vs_c1_wilcoxon_p = wx_p(v[cls == 3L], v[cls == 1L]))
  }), names(vars))
  list(setting = lbl, n_total_masked = mask_c(nrow(j)),
       class_counts_masked = list(Class_1 = mask_c(sum(cls == 1L)), Class_2 = mask_c(sum(cls == 2L)), Class_3 = mask_c(sum(cls == 3L))),
       physiology = rows)
}

no_early_crrt <- df %>% filter(crrt_any == 0 | is.na(crrt_onset_hr) | crrt_onset_hr > 72.0)
part2 <- list(
  kdigo72_pure_physiological_note = "Derived purely from 0-72h SCr and 12-h window UO without CRRT trigger.",
  kdigo72_stage23_pathway_full_cohort = summarise_pathways(df, "crrt_any"),
  kdigo72_stage23_pathway_lm72_cohort = summarise_pathways(df %>% filter(landmark_72h_alive_crrt_free == 1), "post_72h_new_crrt"),
  physiology_recheck = list(
    primary_4marker_full_cohort = phys_table(df, hemo_all, "traj_class", "4-marker classes, full cohort, all 0-72h windows"),
    primary_4marker_pre_crrt_windows_all_patients = phys_table(df, hemo_pre, "traj_class", "4-marker classes, all patients, strictly pre-CRRT windows only"),
    primary_4marker_excl_early_crrt_and_pre_crrt_windows = phys_table(no_early_crrt, hemo_pre, "traj_class", "4-marker classes, excluding <=72h CRRT patients, pre-CRRT windows only"),
    one_marker_scr_only_full_cohort = phys_table(df, hemo_all, "traj1_class", "1-marker (SCr-only) classes, full cohort, all 0-72h windows"),
    one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows = phys_table(no_early_crrt, hemo_pre, "traj1_class", "1-marker (SCr-only) classes, excluding <=72h CRRT patients, pre-CRRT windows only")
  )
)

# ==============================================================================
# PART 3: 72-h Landmark (real n=266) Day-28 SCr Unassessability & Renal-Only RR Sensitivity
# ==============================================================================
log_ts("Part 3: 72-h landmark day-28 SCr unassessability & renal-only composite RR bounds...")
lm72 <- df %>% filter(landmark_72h_alive_crrt_free == 1)
lm72$miss_final_scr <- is.na(lm72$final_scr_28d_umol)
lm72$miss_base_scr  <- is.na(lm72$baseline_scr_umol)
lm72$scr2x_unassess <- lm72$miss_final_scr | lm72$miss_base_scr
lm72$crrt_post72    <- as.integer(lm72$post_72h_new_crrt == 1)
# Note: patients who already had post-72h CRRT have renal_only_composite = 1 regardless of day-28 SCr!
lm72$comp_unassess_no_crrt <- lm72$scr2x_unassess & (lm72$crrt_post72 == 0L)
lm72$age_10 <- (lm72$age_yr - 65.0) / 10.0
lm72$sofa0  <- ifelse(is.finite(lm72$non_renal_sofa), lm72$non_renal_sofa, median(lm72$non_renal_sofa, na.rm = TRUE))

unassess_by_cls <- setNames(lapply(c("all", "1", "2", "3"), function(cl) {
  s <- if (cl == "all") lm72 else lm72[lm72$traj_class == as.integer(cl), , drop = FALSE]
  n <- nrow(s)
  list(
    n_lm72_masked = mask_c(n),
    scr2x_unassessable_n_masked = mask_c(sum(s$scr2x_unassess)),
    scr2x_unassessable_pct = pct_c(sum(s$scr2x_unassess), n),
    missing_final_scr_28d_n_masked = mask_c(sum(s$miss_final_scr)),
    missing_baseline_scr_n_masked = mask_c(sum(s$miss_base_scr)),
    unassessable_without_post72h_crrt_n_masked = mask_c(sum(s$comp_unassess_no_crrt)),
    unassessable_among_28d_survivors_n_masked = mask_c(sum(s$scr2x_unassess & s$death_28d == 0)),
    unassessable_among_28d_deaths_n_masked = mask_c(sum(s$scr2x_unassess & s$death_28d == 1))
  )
}), c("overall", "Class_1", "Class_2", "Class_3"))

fit_rr_scen <- function(d_s, y_vec, lbl) {
  d_s$y <- as.integer(y_vec)
  d_s$c2 <- as.numeric(d_s$traj_class == 2L); d_s$c3 <- as.numeric(d_s$traj_class == 3L)
  by_c <- setNames(lapply(1:3, function(k) {
    dk <- d_s[d_s$traj_class == k, , drop = FALSE]
    list(n_masked = mask_c(nrow(dk)), events_masked = mask_c(sum(dk$y == 1L)), pct = pct_c(sum(dk$y == 1L), nrow(dk)))
  }), paste0("Class_", 1:3))
  n1 <- sum(d_s$traj_class == 1L); e1 <- sum(d_s$traj_class == 1L & d_s$y == 1L)
  n3 <- sum(d_s$traj_class == 3L); e3 <- sum(d_s$traj_class == 3L & d_s$y == 1L)
  # Crude RR (with Haldane 0.5 correction if zero cell)
  cc <- (e1 == 0L || e3 == 0L)
  p1 <- (e1 + if (cc) 0.5 else 0) / (n1 + if (cc) 1 else 0)
  p3 <- (e3 + if (cc) 0.5 else 0) / (n3 + if (cc) 1 else 0)
  rr_c <- p3 / p1
  se_c <- sqrt((1 / (e3 + if (cc) 0.5 else 0) - 1 / (n3 + if (cc) 1 else 0)) + (1 / (e1 + if (cc) 0.5 else 0) - 1 / (n1 + if (cc) 1 else 0)))
  fp <- tryCatch(signif(fisher.test(matrix(c(e3, n3 - e3, e1, n1 - e1), 2, byrow = TRUE))$p.value, 4), error = function(e) NULL)

  # Parsimonious modified Poisson RR (age_10 + sofa0) with HC0 robust SE
  adj <- list(converged = FALSE)
  if (nrow(d_s) >= 20L && sum(d_s$y == 1L) >= 3L && e1 >= 1L && e3 >= 1L) {
    g <- tryCatch(suppressWarnings(glm(y ~ c2 + c3 + age_10 + sofa0, data = d_s, family = poisson(link = "log"))), error = function(e) NULL)
    if (!is.null(g) && is.finite(coef(g)["c3"])) {
      V <- tryCatch(sandwich::vcovHC(g, type = "HC0"), error = function(e) vcov(g))
      b <- as.numeric(coef(g)["c3"]); se <- suppressWarnings(sqrt(as.numeric(V["c3", "c3"])))
      if (is.finite(se) && se < 5.0) {
        adj <- list(converged = TRUE, c3_vs_c1_adj_RR = round(exp(b), 3),
                    ci_low = round(exp(b - 1.96 * se), 3), ci_high = round(exp(b + 1.96 * se), 3),
                    p_value = signif(2 * pnorm(-abs(b / se)), 4), covariates = c("age_per_10yr", "non_renal_sofa"))
      }
    }
  }
  list(scenario = lbl, n_masked = mask_c(nrow(d_s)), events_masked = mask_c(sum(d_s$y == 1L)), by_class = by_c,
       crude_c3_vs_c1_RR = round(rr_c, 3), crude_ci_low = round(exp(log(rr_c) - 1.96 * se_c), 3),
       crude_ci_high = round(exp(log(rr_c) + 1.96 * se_c), 3), crude_continuity_corrected = cc,
       fisher_exact_p = fp, parsimonious_adj_poisson = adj)
}

y_pri <- as.integer(lm72$crrt_post72 == 1L | lm72$persistent_scr_2x == 1L)
# Complete-case 1: exclude only stays where composite status is genuinely unknown (no CRRT AND unassessable SCr)
cc_comp <- !lm72$comp_unassess_no_crrt
# Complete-case 2: strictly require assessable day-28 SCr for every stay
cc_scr  <- !lm72$scr2x_unassess
# Conservative worst-case: unassessable without CRRT -> Class 1 = 1, Class 3 = 0 (Class 2 = 0)
y_worst <- ifelse(lm72$comp_unassess_no_crrt & lm72$traj_class == 1L, 1L,
           ifelse(lm72$comp_unassess_no_crrt & lm72$traj_class == 3L, 0L, y_pri))
# Optimistic best-case: unassessable without CRRT -> Class 1 = 0, Class 3 = 1 (Class 2 = 0)
y_best  <- ifelse(lm72$comp_unassess_no_crrt & lm72$traj_class == 3L, 1L,
           ifelse(lm72$comp_unassess_no_crrt & lm72$traj_class == 1L, 0L, y_pri))

part3 <- list(
  preprocess_confirmation = meta_h$preprocess_persistent_scr_zero_fill_confirmation,
  lm72_day28_scr_unassessability_by_class = unassess_by_cls,
  renal_only_composite_rr_sensitivity = list(
    primary_unassessable_indicator_0 = fit_rr_scen(lm72, y_pri, "Primary (unassessable persistent_scr_2x indicator = 0)"),
    complete_case_known_composite = fit_rr_scen(lm72[cc_comp, , drop = FALSE], y_pri[cc_comp], "Complete-case (excluding unassessable SCr without post-72h CRRT)"),
    complete_case_strict_assessable_scr = fit_rr_scen(lm72[cc_scr, , drop = FALSE], y_pri[cc_scr], "Complete-case strict (requiring assessable baseline & day-28 SCr)"),
    conservative_worst_case_c1_1_c3_0 = fit_rr_scen(lm72, y_worst, "Conservative worst-case (unassessable non-CRRT: Class 1 -> 1, Class 3 -> 0)"),
    optimistic_best_case_c1_0_c3_1 = fit_rr_scen(lm72, y_best, "Optimistic best-case (unassessable non-CRRT: Class 1 -> 0, Class 3 -> 1)")
  )
)

# ==============================================================================
# PART 4: 48-h 3-Cohort Harmonized Suite using v4_strict48_models.rds (b_8var)
# ==============================================================================
log_ts("Part 4: Evaluating v4_strict48_models.rds harmonized suite (b_8var, 200 tie draws)...")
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

eval_v4_suite <- function(bundle, lbl, seed0) {
  p_c3 <- pmin(0.995, pmax(0.005, as.numeric(predict(bundle$stage1_grf, newdata = as.matrix(feat_r[, bundle$stage1_feature_cols, drop = FALSE]))$predictions[, "1"])))
  p_lr <- pred_lr(bundle$stage1_lr_coef, feat_r)$prob
  y_c3 <- as.integer(d48$traj_class == 3L)
  fr <- feat_r; fr$logit_p_c3_48h <- qlogis(p_c3)
  idx48 <- which(d48$landmark_48h_alive_crrt_free == 1)
  dm <- d48[idx48, , drop = FALSE]; fm48 <- fr[idx48, , drop = FALSE]
  t_crrt <- ifelse(dm$post_48h_new_crrt == 1 & is.finite(dm$crrt_onset_hr), as.numeric(dm$crrt_onset_hr), NA_real_)
  t_dth  <- ifelse(dm$death_28d == 1 & is.finite(dm$outcome_time_hr), as.numeric(dm$outcome_time_hr), NA_real_)
  t_out  <- ifelse(is.finite(dm$outcome_time_hr) & dm$outcome_time_hr > 48, as.numeric(dm$outcome_time_hr), 672.0)
  t1 <- ifelse(is.finite(t_crrt) & t_crrt > 48 & t_crrt <= 672, t_crrt, Inf)
  t2 <- ifelse(is.finite(t_dth)  & t_dth  > 48 & t_dth  <= 672, t_dth,  Inf)
  t3 <- ifelse(!is.finite(t2) & is.finite(t_out) & t_out > 48 & t_out <= 672, t_out, Inf)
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
  list(suite = lbl, n_lm48_masked = mask_c(n48), observed_post48h_crrt_masked = mask_c(sum(y48 == 1L)),
       n_boot_requested = N_BOOT, n_boot_valid = length(bt),
       stage1_0_48h_class3 = list(grf_auroc = round(calc_auroc(y_c3, p_c3), 4), grf_auprc = round(calc_auprc(y_c3, p_c3), 4),
                                  grf_brier = round(mean((y_c3 - p_c3)^2), 4), lr_auroc = round(calc_auroc(y_c3, p_lr), 4),
                                  lr_auprc = round(calc_auprc(y_c3, p_lr), 4)),
       single_models = single, paired_deltas = deltas)
}

part4 <- list(
  v4_frozen_rds_schema = S48$meta$schema,
  harmonized_3cohort_b8var = eval_v4_suite(S48$harmonized_3cohort, "harmonized_3cohort_b8var", 5000L),
  de_diuretic_harmonized_b8var = eval_v4_suite(S48$de_diuretic_harmonized, "de_diuretic_harmonized_b8var", 6000L),
  primary_icd_free_win4slope_b8var = eval_v4_suite(S48$primary_icd_free, "primary_icd_free_with_renji_win4_slope_b8var", 7000L)
)

payload <- list(
  audit_id = "v4_03_csicu_final",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  n_boot = N_BOOT,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE,
                       mask_small_cells = MASK_SMALL, continuous_cell_floor = CONT_FLOOR),
  part1_krt_modality_and_baseline_scr_source = part1,
  part2_kdigo23_pathway_and_physiology_recheck = part2,
  part3_lm72_day28_scr_unassessability_and_renal_rr_bounds = part3,
  part4_v4_strict48_harmonized_b8var = part4
)
assert_no_forbidden_keys(payload)
write_json(payload, OUT_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Completed v4_03-R in %.1f s -> %s", payload$elapsed_sec, OUT_JSON))
