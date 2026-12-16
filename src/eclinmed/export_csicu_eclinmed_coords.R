#!/usr/bin/env Rscript
# ==============================================================================
# export_csicu_eclinmed_coords.R
# Invoked by run_csicu_eclinmed_coords.py to export ONLY aggregate plot
# coordinates for Renji CSICU (Fig 1 flow, Fig 3a/3b CIF & risk table,
# Fig 4a/4b/4c 48h pure-frozen calibration bins, DCA curves 1%-25%, & workload).
# Zero patient IDs, zero timestamps, zero clinical extrema.
# ==============================================================================

suppressPackageStartupMessages({
  library(cmprsk)
  library(survival)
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
  keep = c("preprocess_longitudinal_panel", "format_posterior_assignments",
           "summarise_sanitized_dist", "compute_skewness", "mask_small_cell")
)
source_functions_only(
  file.path(REPO_ROOT, "src", "r", "03b_incremental_value_and_bridge.R"),
  keep = c("calc_harrell_cindex", "calc_uno_fg_ipcw_cindex",
           "extract_early_window_features", "prepare_48h_landmark_features")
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
  direct_krt_models = get_arg("--direct-krt-models"),
  mask_small_cells = identical(tolower(get_arg("--mask-small-cells", "false")), "true")
)
CONT_FLOOR <- if (CFG$mask_small_cells) 10L else 5L
SMALL_THR <- 10L
mask_c <- function(n) {
  n <- as.integer(n)
  if (is.na(n)) return(NA)
  if (CFG$mask_small_cells && n > 0L && n < SMALL_THR) "<10" else n
}
med_iqr_c <- function(x, digits = 1L) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < CONT_FLOOR) return(list(n_masked = mask_c(n), median = NULL, q25 = NULL, q75 = NULL))
  qs <- unname(quantile(x, c(0.25, 0.50, 0.75)))
  list(n_masked = mask_c(n), median = round(qs[2], digits), q25 = round(qs[1], digits), q75 = round(qs[3], digits))
}

install_r_print_guard()
cohort <- read_pq_any(file.path(CFG$in_dir, "cohort.parquet"))
long   <- read_pq_any(file.path(CFG$in_dir, "long.parquet"))
stopifnot(!("patient_id" %in% names(cohort)), !("patient_id" %in% names(long)))

# Frozen 4-marker posterior assignment
frozen <- fromJSON(CFG$lcmm_summary, simplifyVector = FALSE)
OUTCOMES4 <- as.character(unlist(frozen$primary_trajectory_variables))
B_FROZEN4 <- as.numeric(unlist(frozen$frozen_model_coefficients))
FROZEN_STD4 <- lapply(frozen$frozen_standardization, function(p) {
  list(transform_formula = p$transform_formula, winsor_p01 = as.numeric(p$winsor_p01), winsor_p99 = as.numeric(p$winsor_p99),
       post_winsor_mean = as.numeric(p$post_winsor_mean), post_winsor_sd = as.numeric(p$post_winsor_sd),
       severity_sign = as.numeric(p$severity_sign))
})
derive_perm <- function(b) {
  t <- (0:5) / 6; beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  sev <- as.numeric(beta %*% c(1, mean(t), mean(t^2)))
  n2o <- order(sev); o2n <- integer(3); o2n[n2o] <- 1:3; list(new_to_old = n2o, old_to_new = o2n)
}
closed_form_p4 <- function(dat, b, oc) {
  pri <- exp(c(b[1], b[2], 0)); pri <- pri / sum(pri)
  beta <- rbind(c(0, b[5], b[8]), c(b[3], b[6], b[9]), c(b[4], b[7], b[10]))
  se <- b[11:14]; L1 <- b[c(15, 17, 19, 21)]; L2 <- b[c(16, 18, 20, 22)]
  ids <- sort(unique(dat$subj_int))
  out <- t(vapply(ids, function(i) {
    di <- dat[dat$subj_int == i, , drop = FALSE]; z <- c(); mk <- c(); tt <- c()
    for (k in 1:4) { ok <- !is.na(di[[oc[k]]]); z <- c(z, (di[[oc[k]]][ok] - L1[k]) / L2[k]); mk <- c(mk, rep(k, sum(ok))); tt <- c(tt, di$time_12h[ok]) }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}

long_m <- long %>% transmute(cohort_stay_id = as.numeric(cohort_stay_id), window_idx = as.integer(window_idx),
  scr_mg_dl = scr_mgdl, urine_output_ml = urine_ml_12h, net_fluid_balance_ml = net_fb_ml_12h, map_mmhg = map_mmhg)
prep <- preprocess_longitudinal_panel(long_m, frozen_params = FROZEN_STD4)
dat <- prep$data; dat <- dat[rowSums(!is.na(dat[, OUTCOMES4, drop = FALSE])) > 0L, , drop = FALSE]
ids <- sort(unique(dat$cohort_stay_id)); dat$subj_int <- match(dat$cohort_stay_id, ids)
id_map <- data.frame(subj_int = seq_along(ids), cohort_stay_id = ids)
assign4 <- format_posterior_assignments(closed_form_p4(dat, B_FROZEN4, OUTCOMES4), id_map, derive_perm(B_FROZEN4), 3L)

df <- cohort %>% inner_join(assign4 %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id")

# --- 1. Hemodynamics & LVEF/CPB (Fig 3a) ---
pat_hemo <- long %>% group_by(cohort_stay_id) %>% summarise(
  cvp_med = if (any(is.finite(cvp_mmhg))) median(cvp_mmhg, na.rm = TRUE) else NA_real_,
  rpp_med = if (any(is.finite(rpp_mmhg))) median(rpp_mmhg, na.rm = TRUE) else NA_real_,
  .groups = "drop"
)
df_h <- df %>% left_join(pat_hemo, by = "cohort_stay_id")
long_c <- long %>% inner_join(df %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id")

hemo_csicu <- setNames(lapply(1:3, function(k) {
  dk <- df_h[df_h$traj_class == k, , drop = FALSE]
  wk <- long_c[long_c$traj_class == k, , drop = FALSE]
  nc <- sum(is.finite(wk$cvp_mmhg)); nr <- sum(is.finite(wk$rpp_mmhg))
  list(
    lvef_pct = med_iqr_c(dk$baseline_lvef_pct, 0),
    cpb_minutes = med_iqr_c(dk$cpb_minutes, 0),
    cvp_patient_median = med_iqr_c(dk$cvp_med, 1),
    rpp_patient_median = med_iqr_c(dk$rpp_med, 1),
    cvp_windows_gt12_pct = if (nc >= CONT_FLOOR) round(100 * mean(wk$cvp_mmhg[is.finite(wk$cvp_mmhg)] > 12), 1) else NULL,
    rpp_windows_lt60_pct = if (nr >= CONT_FLOOR) round(100 * mean(wk$rpp_mmhg[is.finite(wk$rpp_mmhg)] < 60), 1) else NULL
  )
}), paste0("Class_", 1:3))

# --- 2. 72h Landmark Flow, CIF Curves (0..600h) & Risk Table (Fig 3b) ---
lm72 <- df %>% filter(landmark_72h_alive_crrt_free == 1)
t_crrt <- ifelse(lm72$post_72h_new_crrt == 1 & is.finite(lm72$crrt_onset_hr), as.numeric(lm72$crrt_onset_hr), NA_real_)
t_dth  <- ifelse(lm72$death_28d == 1 & is.finite(lm72$outcome_time_hr), as.numeric(lm72$outcome_time_hr), NA_real_)
t_out  <- ifelse(is.finite(lm72$outcome_time_hr) & lm72$outcome_time_hr > 72, as.numeric(lm72$outcome_time_hr), 672.0)
k1 <- is.finite(t_crrt) & t_crrt > 72 & t_crrt <= 672
k2 <- is.finite(t_dth) & t_dth > 72 & t_dth <= 672
k3 <- !k2 & is.finite(t_out) & t_out > 72 & t_out <= 672
t1 <- ifelse(k1, t_crrt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, t_out, Inf)
tev <- pmin(t1, t2, t3, 672.0)
lm72$st_dual <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672, 1L, ifelse((t2 < t1 & t2 <= 672) | (t3 < t1 & t3 <= 672), 2L, 0L))
lm72$tm_dual <- pmax(0.05, tev - 72.0)

ci_obj <- cmprsk::cuminc(ftime = lm72$tm_dual, fstatus = lm72$st_dual, group = lm72$traj_class, cencode = 0)
grid_t <- seq(0, 600, by = 24)
cif_curves <- setNames(lapply(1:3, function(k) {
  nm <- paste0(k, " 1")
  if (!(nm %in% names(ci_obj))) return(data.frame(time_hr = grid_t, cif_pct = rep(0.0, length(grid_t))))
  ct <- ci_obj[[nm]]$time; ce <- ci_obj[[nm]]$est
  vals <- vapply(grid_t, function(tg) { idx <- which(ct <= tg); if (length(idx) == 0L) 0.0 else round(100.0 * ce[max(idx)], 2) }, numeric(1))
  data.frame(time_hr = grid_t, cif_pct = vals)
}), paste0("Class_", 1:3))
gray_p <- tryCatch(signif(as.numeric(ci_obj$Tests[1, "pv"]), 4), error = function(e) NA_real_)
rt_grid <- c(0, 120, 240, 360, 480, 600)
risk_table <- setNames(lapply(1:3, function(k) {
  dk <- lm72[lm72$traj_class == k, , drop = FALSE]
  setNames(lapply(rt_grid, function(tg) mask_c(sum(dk$tm_dual >= tg))), paste0("h", rt_grid))
}), paste0("Class_", 1:3))

# --- 3. 48h Landmark Pure-Frozen Calibration Bins & DCA (1%-25%) (Fig 4a/4b) ---
EARLY <- readRDS(CFG$early_models); DIRM <- readRDS(CFG$direct_krt_models)
if (!identical(EARLY$meta$execution_mode, CFG$mode) || !identical(DIRM$meta$execution_mode, CFG$mode)) {
  stop("Mode mismatch in frozen early / direct-KRT models.")
}
traj_ms <- df %>% transmute(
  cohort_stay_id = as.numeric(cohort_stay_id), traj_class = traj_class,
  age_years = age_yr, gender = ifelse(male == 1, "M", "F"), baseline_ckd_flag = baseline_ckd,
  has_cardiogenic_shock = cardiogenic_shock, baseline_scr_mg_dl = baseline_scr_mgdl,
  baseline_lactate_imputed = baseline_lactate, lactate_missing_flag = lactate_missing,
  non_renal_sofa_w0 = non_renal_sofa, kdigo_stage_48h = kdigo_stage_48h,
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
for (cn in fcols17) { v <- as.numeric(X17_all[[cn]]); v[!is.finite(v)] <- median(v, na.rm = TRUE); v[!is.finite(v)] <- 0; X17_all[[cn]] <- v }
p_c3 <- as.numeric(predict(EARLY$windows[["48h"]]$forest, newdata = as.matrix(X17_all))$predictions[, "1"])
pw <- data.frame(cohort_stay_id = ef48$cohort_stay_id, p_class3_48h = p_c3)
lm48_prep <- prepare_48h_landmark_features(traj_ms, ts_ms, pw, frozen_meds = DIRM$frozen_meds_lm48)$data
lm48_d <- df %>% filter(landmark_48h_alive_crrt_free == 1) %>%
  select(cohort_stay_id, post_48h_new_crrt, crrt_onset_hr, death_28d, outcome_time_hr) %>%
  inner_join(lm48_prep %>% select(-any_of(c("crrt_onset_hr"))), by = "cohort_stay_id")
X17_48 <- X17_all[match(lm48_d$cohort_stay_id, ef48$cohort_stay_id), fcols17, drop = FALSE]

tc48 <- ifelse(lm48_d$post_48h_new_crrt == 1 & is.finite(lm48_d$crrt_onset_hr), as.numeric(lm48_d$crrt_onset_hr), NA_real_)
td48 <- ifelse(lm48_d$death_28d == 1 & is.finite(lm48_d$outcome_time_hr), as.numeric(lm48_d$outcome_time_hr), NA_real_)
to48 <- ifelse(is.finite(lm48_d$outcome_time_hr) & lm48_d$outcome_time_hr > 48, as.numeric(lm48_d$outcome_time_hr), 672.0)
u1 <- ifelse(is.finite(tc48) & tc48 > 48 & tc48 <= 672, tc48, Inf)
u2 <- ifelse(is.finite(td48) & td48 > 48 & td48 <= 672, td48, Inf)
u3 <- ifelse(!(is.finite(td48) & td48 > 48 & td48 <= 672) & is.finite(to48) & to48 > 48 & to48 <= 672, to48, Inf)
uev <- pmin(u1, u2, u3, 672.0)
st48 <- ifelse(u1 <= u2 & u1 <= u3 & u1 <= 672, 1L, ifelse((u2 < u1 & u2 <= 672) | (u3 < u1 & u3 <= 672), 2L, 0L))
tm48 <- pmax(0.05, uev - 48.0)
y48  <- as.integer(st48 == 1L)

pred_fg <- function(m_obj) {
  Xm <- as.matrix(lm48_d[, m_obj$vars, drop = FALSE])
  lp <- as.numeric(Xm %*% as.numeric(m_obj$coef))
  p  <- pmin(0.999, pmax(1e-4, 1.0 - exp(-m_obj$bh0_624 * exp(pmin(pmax(lp, -8.0), 8.0)))))
  list(lp = lp, p = p)
}
pred_glm <- function(cf, df_x) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(df_x))
  for (nm in setdiff(names(cf), "(Intercept)")) { v <- as.numeric(cf[[nm]]); if (is.finite(v) && nm %in% names(df_x)) lp <- lp + v * as.numeric(df_x[[nm]]) }
  p <- pmin(0.999, pmax(1e-4, plogis(lp)))
  list(lp = qlogis(p), p = p)
}
p_d2_v <- pmin(0.999, pmax(1e-4, as.numeric(predict(DIRM$fit_d2_grf, newdata = as.matrix(X17_48))$predictions[, "1"])))

strats <- list(
  strategy_a_kdigo = pred_fg(DIRM$mod_a_fg),
  strategy_b_9var  = pred_fg(DIRM$mod_b_fg),
  strategy_c_9var_plus_c3 = pred_fg(DIRM$mod_c_fg),
  strategy_d1_direct_logistic = pred_glm(DIRM$fit_d1_coef, X17_48),
  strategy_d2_direct_grf = list(lp = qlogis(p_d2_v), p = p_d2_v)
)
dca_pts <- seq(0.01, 0.25, by = 0.01)
n48 <- length(y48)
treat_all_nb <- vapply(dca_pts, function(pt) round(1000.0 * (mean(y48) - (1 - mean(y48)) * (pt / (1 - pt))), 2), numeric(1))

out_strats <- lapply(names(strats), function(sn) {
  pr <- strats[[sn]]$p; lp <- strats[[sn]]$lp
  brks <- unique(quantile(pr, probs = seq(0, 1, by = 0.25)))
  if (length(brks) < 3L) {
    cal_bins <- data.frame(bin = 1L, n_masked = mask_c(n48), mean_pred_pct = round(100 * mean(pr), 2), obs_rate_pct = round(100 * mean(y48), 2))
  } else {
    grp <- cut(pr, breaks = brks, include.lowest = TRUE, labels = FALSE)
    cal_bins <- bind_rows(lapply(sort(unique(grp)), function(g) {
      idx <- which(grp == g); if (length(idx) < CONT_FLOOR) return(NULL)
      data.frame(bin = as.integer(g), n_masked = mask_c(length(idx)),
                 mean_pred_pct = round(100 * mean(pr[idx]), 2), obs_rate_pct = round(100 * mean(y48[idx]), 2))
    }))
  }
  dca_nb <- vapply(dca_pts, function(pt) {
    tp <- sum(pr >= pt & y48 == 1L); fp <- sum(pr >= pt & y48 == 0L)
    round(1000.0 * ((tp / n48) - (fp / n48) * (pt / (1 - pt))), 2)
  }, numeric(1))
  list(
    uno_ipcw_cindex = round(calc_uno_fg_ipcw_cindex(tm48, st48, lp, tau = 624.0), 4),
    harrell_cindex = round(calc_harrell_cindex(tm48, st48, lp), 4),
    oe_ratio = round(sum(y48) / max(1e-6, sum(pr)), 4),
    brier_score = round(mean((y48 - pr)^2), 4),
    calibration_bins = cal_bins,
    dca_net_benefit_per1000 = data.frame(threshold_pct = round(100 * dca_pts, 0), net_benefit_per1000 = dca_nb)
  )
})
names(out_strats) <- names(strats)

payload <- list(
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = CFG$mode,
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE, mask_small_cells = CFG$mask_small_cells, continuous_cell_floor = CONT_FLOOR),
  flow = list(
    n_trajectory_assigned_masked = mask_c(nrow(df)),
    n_landmark_48h_masked = mask_c(n48),
    n_landmark_72h_masked = mask_c(nrow(lm72)),
    n_events_post72h_28d_masked = mask_c(sum(lm72$st_dual == 1L))
  ),
  hemodynamics = hemo_csicu,
  landmark72_cif = list(
    grays_test_p = gray_p,
    cif_curves_0_to_600h = cif_curves,
    risk_table_at_risk_masked = risk_table
  ),
  csicu_48h_pure_frozen_coords = list(
    n_lm48_masked = mask_c(n48),
    events_28d_masked = mask_c(sum(y48 == 1L)),
    treat_all_dca = data.frame(threshold_pct = round(100 * dca_pts, 0), net_benefit_per1000 = treat_all_nb),
    strategies = out_strats
  )
)

write_json(payload, CFG$out_json, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("[eClinMed-CSICU-R] Completed mode=%s | N=%d -> %s\n", CFG$mode, nrow(df), CFG$out_json))
