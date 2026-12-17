#!/usr/bin/env Rscript
# ==============================================================================
# v5_02_unified_48h_boundary.R — Unified boundary-matched 48-h evaluation (A48 + B48_extended)
#   * Eliminates denominator/outcome mismatch by training AND validating separately on:
#       Suite A48 (primary strictly observable): still in index ICU at 48 h; outcome = in-ICU
#         definite KRT <= 672 h; competing = ICU death & alive index-ICU transfer.
#       Suite B48_extended (hospital-wide comparator): alive in hospital at 48 h; outcome =
#         extended hospital-wide definite KRT (index + later ICU + MIMIC post-ICU ICD);
#         competing = in-hospital death & alive hospital discharge.
#   * Audits upstream pre-aggregated SOFA boundary via:
#       (a) Direct SOFA removal (no_sofa_primary & no_sofa_harmonized) + paired delta vs b_8var/c
#       (b) Strictly t <= 48 h truncated raw non-renal labs (bili_max_s48, plt_min_s48) replacing sofa48
#   * Exports transparent exact feature manifest (explicitly confirming no separate MCS column),
#     100% denominator-equality assertions, perturbation-invariance scope statement, and saves
#     models/frozen/<mode>/v5_strict48_models.rds for Script 3 (Renji CSICU).
# ==============================================================================

V4_TAG <- "v5_02"
T0_START <- proc.time()[["elapsed"]]
source("src/eclinmed/v4_final/v4_common.R")
suppressPackageStartupMessages(library(grf))

MODE      <- tolower(get_arg("--mode", "mock"))
if (!(MODE %in% c("mock", "real"))) stop("--mode must be mock or real")
OUTDIR    <- get_arg("--outdir", "results/v5_final")
N_BOOT    <- as.integer(get_arg("--n-boot", if (MODE == "mock") "40" else "1000"))
CORES     <- max(1L, as.integer(get_arg("--cores", if (MODE == "mock") "2" else "8")))
NUM_TREES <- as.integer(get_arg("--num-trees", if (MODE == "mock") "300" else "1500"))
TIE_DRAWS <- as.integer(get_arg("--tie-draws", "200"))
ENV_FILE  <- get_arg("--env-file", NULL)
SEED      <- 20261217L
set.seed(SEED)

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
MODEL_DIR <- file.path("models", "frozen", MODE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)

# --- 1. Run self-contained deterministic v5_02_prep.py into 0700 temp dir ---
tmp_dir <- tempfile("v5_02_prep_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
env_args <- if (!is.null(ENV_FILE)) c("--env-file", ENV_FILE) else character(0)
log_ts(sprintf("Starting v5_02 (mode=%s, n_boot=%d, cores=%d, num_trees=%d, tie_draws=%d)", MODE, N_BOOT, CORES, NUM_TREES, TIE_DRAWS))
rc <- system2(py_bin, c("src/eclinmed/v5_final/v5_02_prep.py", "--mode", MODE, "--out-dir", tmp_dir, "--cores", as.character(CORES), env_args))
if (rc != 0L) stop("v5_02_prep.py failed: ", rc)

v5_p_audit  <- fromJSON(file.path(tmp_dir, "v5_02_prep_audit.json"), simplifyVector = FALSE)
prep_audit  <- v5_p_audit
m_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_clean.parquet")))
m_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_perturbed.parquet")))
e_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_clean.parquet")))
e_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_perturbed.parquet")))
m_p5        <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "v5_02_prep_mimic.parquet")))
e_p5        <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "v5_02_prep_eicu.parquet")))

LOCK_DIR <- file.path("data/processed", MODE, "v3_unified")
m_lock <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "mimic_v3_locked.parquet")))
e_lock <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "eicu_v3_locked.parquet")))
e_hosp_attrs <- as.data.frame(nanoparquet::read_parquet(file.path(LOCK_DIR, "eicu_hospital_attrs.parquet")))
m_wide <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/cohort_wide.parquet")))
e_wide <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/cohort_wide.parquet")))
m_ts   <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "mimic/timeseries_72h_long.parquet")))
e_ts   <- as.data.frame(nanoparquet::read_parquet(file.path("data/processed", MODE, "eicu/timeseries_72h_long.parquet")))

sofa_le48 <- function(ts_df) {
  ts_df %>% filter(as.integer(window_idx) <= 3L) %>% group_by(cohort_stay_id) %>%
    summarise(sofa48_max = if (any(is.finite(non_renal_sofa))) max(non_renal_sofa, na.rm = TRUE) else NA_real_, .groups = "drop")
}
m_sf48 <- sofa_le48(m_ts); e_sf48 <- sofa_le48(e_ts)

assemble_v5 <- function(wide_df, lock_df, s48_df, p5_df, sf48_df, is_eicu = FALSE) {
  d <- wide_df %>%
    select(cohort_stay_id, age_years, gender, baseline_ckd_flag, has_cardiogenic_shock,
           non_renal_sofa_w0, hosp_disch_hr_from_icu, in_hosp_death_hr_from_icu,
           death_in_hosp, icu_los_hours) %>%
    left_join(lock_df %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id") %>%
    left_join(s48_df, by = "cohort_stay_id") %>%
    left_join(p5_df, by = "cohort_stay_id") %>%
    left_join(sf48_df, by = "cohort_stay_id")

  eff_dis <- ifelse(is.finite(d$hosp_disch_hr_from_icu) & d$hosp_disch_hr_from_icu > 0,
                    d$hosp_disch_hr_from_icu, ifelse(is.finite(d$icu_los_hours) & d$icu_los_hours > 0, d$icu_los_hours, 672.0))
  t_dth  <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), d$in_hosp_death_hr_from_icu, NA_real_)
  t_pre  <- as.numeric(d$v5_pre_krt_hr)
  t_ikrt <- as.numeric(d$v5_icu_krt_onset_hr)
  t_ext  <- as.numeric(d$v5_ext_krt_onset_hr)
  icu_los <- as.numeric(d$icu_los_hours)

  # --- Suite A48: strictly still in index ICU at 48 h; outcome = in-ICU KRT <= 672 h ---
  at_A48 <- (icu_los > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_pre) | t_pre > 48.0)
  icu_dth <- ifelse(is.finite(t_dth) & t_dth <= icu_los + 1.0, t_dth, NA_real_)
  icu_ex  <- ifelse(is.na(icu_dth), icu_los, NA_real_)
  ka1 <- is.finite(t_ikrt) & t_ikrt > 48.0 & t_ikrt <= pmin(icu_los + 1e-6, 672.0)
  ka2 <- is.finite(icu_dth) & icu_dth > 48.0 & icu_dth <= 672.0
  ka3 <- is.finite(icu_ex)  & icu_ex  > 48.0 & icu_ex  <= 672.0
  ta1 <- ifelse(ka1, t_ikrt, Inf); ta2 <- ifelse(ka2, icu_dth, Inf); ta3 <- ifelse(ka3, icu_ex, Inf)
  teva <- pmin(ta1, ta2, ta3, 672.0)
  sta <- ifelse(ta1 <= ta2 & ta1 <= ta3 & ta1 <= 672.0, 1L, ifelse((ta2 <= ta3 & ta2 <= 672.0) | (ta3 <= 672.0), 2L, 0L))
  d$A48_at_risk <- as.integer(at_A48)
  d$A48_ev      <- as.integer(at_A48 & sta == 1L)
  d$A48_tm      <- pmax(0.05, teva - 48.0)
  d$A48_st      <- sta
  d$A48_lead_hr <- ifelse(d$A48_ev == 1L & is.finite(t_ikrt), pmax(0.0, t_ikrt - 48.0), NA_real_)

  # --- Suite B48_extended: alive in hospital at 48 h; outcome = extended hospital-wide KRT <= 672 h ---
  at_B48 <- (eff_dis > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_pre) | t_pre > 48.0)
  kb1 <- is.finite(t_ext) & t_ext > 48.0 & t_ext <= 672.0
  kb2 <- is.finite(t_dth) & t_dth > 48.0 & t_dth <= 672.0
  kb3 <- (d$death_in_hosp == 0) & is.finite(eff_dis) & eff_dis > 48.0 & eff_dis <= 672.0
  tb1 <- ifelse(kb1, t_ext, Inf); tb2 <- ifelse(kb2, t_dth, Inf); tb3 <- ifelse(kb3, eff_dis, Inf)
  tevb <- pmin(tb1, tb2, tb3, 672.0)
  stb <- ifelse(tb1 <= tb2 & tb1 <= tb3 & tb1 <= 672.0, 1L, ifelse((tb2 <= tb3 & tb2 <= 672.0) | (tb3 <= 672.0), 2L, 0L))
  d$B48_at_risk <- as.integer(at_B48)
  d$B48_ev      <- as.integer(at_B48 & stb == 1L)
  d$B48_tm      <- pmax(0.05, tevb - 48.0)
  d$B48_st      <- stb
  d$B48_lead_hr <- ifelse(d$B48_ev == 1L & is.finite(t_ext), pmax(0.0, t_ext - 48.0), NA_real_)

  if (is_eicu) {
    d$hospitalid <- as.integer(d$raw_hospitalid)
    if (any(is.na(d$hospitalid))) stop("Found NA eICU hospitalid after raw patient mapping!")
    ha <- e_hosp_attrs %>% mutate(hospitalid = as.integer(hospitalid))
    d <- d %>% left_join(ha %>% select(hospitalid, cohort_n, tx_cov, pos_intake_cov, numbedscategory, teachingstatus), by = "hospitalid")
    wide_n_by_h <- d %>% group_by(hospitalid) %>% summarise(wide_n = n(), .groups = "drop")
    d <- d %>% left_join(wide_n_by_h, by = "hospitalid")
    d$cohort_n <- ifelse(is.finite(d$cohort_n), d$cohort_n, d$wide_n)
    d$pos_intake_cov <- ifelse(is.finite(d$pos_intake_cov), d$pos_intake_cov, 0.0)
    nb <- ifelse(!is.na(d$numbedscategory) & nzchar(trimws(as.character(d$numbedscategory))), as.character(d$numbedscategory),
          ifelse(!is.na(d$raw_numbedscategory) & nzchar(trimws(as.character(d$raw_numbedscategory))), as.character(d$raw_numbedscategory), NA_character_))
    ts <- ifelse(!is.na(d$teachingstatus) & nzchar(trimws(as.character(d$teachingstatus))), as.character(d$teachingstatus),
          ifelse(!is.na(d$raw_teachingstatus) & nzchar(trimws(as.character(d$raw_teachingstatus))), as.character(d$raw_teachingstatus), NA_character_))
    d$numbedscategory <- nb; d$teachingstatus <- ts
  }
  d
}

m_full <- assemble_v5(m_wide, m_lock, m_s48_clean, m_p5, m_sf48, FALSE)
m_pert <- assemble_v5(m_wide, m_lock, m_s48_pert,  m_p5, m_sf48, FALSE)
e_full <- assemble_v5(e_wide, e_lock, e_s48_clean, e_p5, e_sf48, TRUE)
e_pert <- assemble_v5(e_wide, e_lock, e_s48_pert,  e_p5, e_sf48, TRUE)

# --- 2. Strict-48h feature matrix (+ strict-48h raw bili/plt for SOFA-free check) ---
build_feats48 <- function(df, fz = NULL) {
  b_scr <- as.numeric(df$baseline_scr_s48); f_scr <- as.numeric(df$scr_first_s48); l_scr <- as.numeric(df$scr_last_s48)
  uo_ml <- as.numeric(df$uo_48h_s48_ml); uo_rt <- as.numeric(df$uo_rate_48h_s48); fb_ml <- as.numeric(df$net_fb_48h_s48_ml)
  mp <- as.numeric(df$map_mean_s48); lac <- as.numeric(df$lac_s48)
  sf48 <- ifelse(is.finite(df$sofa48_max), as.numeric(df$sofa48_max), as.numeric(df$non_renal_sofa_w0))
  sf0 <- as.numeric(df$non_renal_sofa_w0); kd48 <- as.numeric(df$kdigo_stage_48h_strict)
  bili <- as.numeric(df$bili_max_s48); plt <- as.numeric(df$plt_min_s48)
  if (is.null(fz)) {
    sm <- function(x, fb) { v <- median(x[is.finite(x)]); if (is.finite(v)) v else fb }
    fz <- list(base_scr = sm(b_scr[b_scr > 0], 1.1), uo_ml = sm(uo_ml[uo_ml >= 0], 2500), uo_rt = sm(uo_rt[uo_rt >= 0], 0.7),
               fb_ml = sm(fb_ml, 500), map = sm(mp, 75), lac = sm(lac, 2.0), sofa48 = sm(sf48, 4.0), sofa0 = sm(sf0, 4.0),
               bili = sm(bili[bili > 0], 0.9), plt = sm(plt[plt > 0], 190.0))
  }
  bc <- ifelse(is.finite(b_scr) & b_scr > 0, b_scr, fz$base_scr)
  fc <- ifelse(is.finite(f_scr) & f_scr > 0, f_scr, bc)
  lc <- ifelse(is.finite(l_scr) & l_scr > 0, l_scr, bc)
  feat <- data.frame(
    cohort_stay_id = df$cohort_stay_id,
    age_10 = ifelse(is.finite(df$age_years), as.numeric(df$age_years) / 10.0, 6.5),
    male = ifelse(is.na(df$gender), 0.0, as.numeric(toupper(as.character(df$gender)) == "M")),
    lac_imp = ifelse(is.finite(lac), lac, fz$lac),
    lac_miss = as.numeric(!is.finite(lac)),
    sofa48 = ifelse(is.finite(sf48), sf48, fz$sofa48),
    sofa0 = ifelse(is.finite(sf0), sf0, fz$sofa0),
    kdigo48 = ifelse(is.finite(kd48), pmin(3.0, pmax(0.0, kd48)), 0.0),
    log_base_scr = log(pmax(bc, 0.2)), log_last_scr = log(pmax(lc, 0.2)),
    delta_scr_vs_base = lc - bc, delta_scr_in_win = lc - fc,
    scr_slope_subwin = ifelse(is.finite(df$scr_slope_subwin_s48), as.numeric(df$scr_slope_subwin_s48), 0.0),
    scr_slope_win4 = ifelse(is.finite(df$scr_slope_win4_s48), as.numeric(df$scr_slope_win4_s48), 0.0),
    log1p_uo = log1p(pmax(0.0, ifelse(is.finite(uo_ml), uo_ml, fz$uo_ml)) / 100.0),
    uo_rate = ifelse(is.finite(uo_rt), pmax(0.0, uo_rt), fz$uo_rt),
    asinh_fb = asinh(ifelse(is.finite(fb_ml), fb_ml, fz$fb_ml) / 500.0),
    map_10 = ifelse(is.finite(mp), mp, fz$map) / 10.0,
    asinh_vis = asinh(pmax(0.0, ifelse(is.finite(df$vis_max_s48), as.numeric(df$vis_max_s48), 0.0)) / 10.0),
    log1p_furo = log1p(pmax(0.0, ifelse(is.finite(df$furo_sum_s48), as.numeric(df$furo_sum_s48), 0.0)) / 40.0),
    log1p_bili_s48 = log1p(pmax(0.0, ifelse(is.finite(bili), bili, fz$bili))),
    bili_miss_s48 = as.numeric(!is.finite(bili)),
    log1p_plt_s48 = log1p(pmax(0.0, ifelse(is.finite(plt), plt, fz$plt)) / 50.0),
    plt_miss_s48 = as.numeric(!is.finite(plt)),
    stringsAsFactors = FALSE
  )
  list(feat = feat, frozen_meds = fz)
}
fm_m <- build_feats48(m_full, NULL); fm_m_p <- build_feats48(m_pert, fm_m$frozen_meds)
fm_e <- build_feats48(e_full, fm_m$frozen_meds); fm_e_p <- build_feats48(e_pert, fm_m$frozen_meds)

# Exact named feature lists (ZERO separate MCS column!)
FEATS_S1_PRIMARY  <- c("age_10", "male", "lac_imp", "lac_miss", "sofa48", "log_base_scr", "log_last_scr",
                       "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_subwin", "log1p_uo", "uo_rate",
                       "asinh_fb", "map_10", "asinh_vis", "log1p_furo")
FEATS_S1_HARM     <- c("age_10", "male", "lac_imp", "lac_miss", "sofa0",  "log_base_scr", "log_last_scr",
                       "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_win4",   "log1p_uo", "uo_rate",
                       "asinh_fb", "map_10", "asinh_vis", "log1p_furo")
FEATS_S1_NOSOFA_P <- setdiff(FEATS_S1_PRIMARY, "sofa48")
FEATS_S1_NOSOFA_H <- setdiff(FEATS_S1_HARM,    "sofa0")
FEATS_S1_RAWPHYS  <- c(FEATS_S1_NOSOFA_P, "log1p_bili_s48", "bili_miss_s48", "log1p_plt_s48", "plt_miss_s48")

FEATS_B8_P        <- c("age_10", "male", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_B8_H        <- c("age_10", "male", "sofa0",  "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_B7_NOSOFA   <- c("age_10", "male", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_B_RAWPHYS   <- c("age_10", "male", "log1p_bili_s48", "bili_miss_s48", "log1p_plt_s48", "plt_miss_s48",
                       "map_10", "asinh_vis", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")

SN_MAIN    <- c("a_kdigo48", "b_8var", "c_8var_plus_pC3", "d1_all_17var", "d2_all_17var", "d2_all_17var_plus_pC3")
SN_NOSOFA  <- c("a_kdigo48", "b_7var_nosofa", "c_7var_nosofa_plus_pC3", "d1_16var_nosofa", "d2_16var_nosofa", "d2_16var_nosofa_plus_pC3")
SN_RAWPHYS <- c("a_kdigo48", "b_rawphys48", "c_rawphys48_plus_pC3", "d1_rawphys48", "d2_rawphys48", "d2_rawphys48_plus_pC3")

# --- 3. Stage-1 & Stage-2 helpers (boundary-parameterised!) ---
m_tr_idx <- which(!is.na(m_full$traj_class))
y_c3_m <- as.integer(m_full$traj_class[m_tr_idx] == 3L)

fit_s1 <- function(feat_cols, lbl) {
  X_tr <- as.matrix(fm_m$feat[m_tr_idx, feat_cols, drop = FALSE])
  pf <- grf::probability_forest(X = X_tr, Y = factor(y_c3_m, levels = c(0L, 1L)),
                                num.trees = NUM_TREES, num.threads = CORES, seed = SEED)
  p_oob <- pmin(0.995, pmax(0.005, as.numeric(predict(pf)$predictions[, "1"])))
  p_m <- rep(NA_real_, nrow(m_full)); p_m[m_tr_idx] <- p_oob
  non_tr <- which(is.na(m_full$traj_class))
  if (length(non_tr) > 0L) p_m[non_tr] <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = as.matrix(fm_m$feat[non_tr, feat_cols, drop = FALSE]))$predictions[, "1"])))
  df_lr <- as.data.frame(X_tr); df_lr$y <- y_c3_m
  lr_full <- suppressWarnings(glm(y ~ ., data = df_lr, family = binomial()))
  X_e <- as.matrix(fm_e$feat[, feat_cols, drop = FALSE]); X_ep <- as.matrix(fm_e_p$feat[, feat_cols, drop = FALSE])
  p_e <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_e)$predictions[, "1"])))
  p_ep <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_ep)$predictions[, "1"])))
  ei <- which(!is.na(e_full$traj_class)); ye <- as.integer(e_full$traj_class[ei] == 3L)
  list(label = lbl, feature_cols = feat_cols, grf_model = pf, lr_coef = coef(lr_full),
       p_m_oob_all = p_m, p_e_grf = p_e, p_e_grf_pert = p_ep,
       summary = list(n_features = length(feat_cols), feature_names = as.list(feat_cols),
                      mimic_grf_oob_auroc = round(calc_auroc(y_c3_m, p_oob), 4),
                      eicu_grf_frozen_auroc = round(calc_auroc(ye, p_e[ei]), 4),
                      eicu_grf_frozen_auprc = round(calc_auprc(ye, p_e[ei]), 4),
                      eicu_grf_pert_max_abs_diff = max(abs(p_e - p_ep))))
}

fit_fg48 <- function(d, vars, tm_col, st_col) {
  uv <- vars[vapply(vars, function(v) sd(d[[v]], na.rm = TRUE) > 1e-8, logical(1))]
  X <- as.matrix(d[, uv, drop = FALSE])
  fg <- cmprsk::crr(d[[tm_col]], d[[st_col]], X, failcode = 1, cencode = 0, maxiter = 100)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(X)))
  idx <- which(pr0[, 1] <= 624.0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(type = "fine_gray_frozen", vars = uv, coef = setNames(as.numeric(fg$coef), uv), bh0_624 = -log(1.0 - cif0))
}
pred_fg48 <- function(obj, d) {
  lp <- as.numeric(as.matrix(d[, obj$vars, drop = FALSE]) %*% as.numeric(obj$coef))
  list(lp = lp, prob = pmin(0.999, pmax(1e-5, 1.0 - exp(-obj$bh0_624 * exp(pmin(pmax(lp, -8), 8))))))
}
pred_lr48 <- function(cf, d) {
  lp <- rep(as.numeric(cf[["(Intercept)"]]), nrow(d))
  for (nm in setdiff(names(cf), "(Intercept)")) {
    v <- as.numeric(cf[[nm]]); if (is.finite(v) && nm %in% names(d)) lp <- lp + v * as.numeric(d[[nm]])
  }
  p <- pmin(0.999, pmax(1e-5, plogis(lp)))
  list(lp = qlogis(p), prob = p)
}

build_s2_boundary <- function(s1, bench_vars, direct_vars, strat_names, tag, ar_col, tm_col, st_col, ev_col, lead_col) {
  mf <- fm_m$feat; mf$logit_p_c3_48h <- qlogis(s1$p_m_oob_all)
  ef <- fm_e$feat; ef$logit_p_c3_48h <- qlogis(s1$p_e_grf)
  epf <- fm_e_p$feat; epf$logit_p_c3_48h <- qlogis(s1$p_e_grf_pert)
  m_keep <- c(ar_col, ev_col, tm_col, st_col, lead_col, "traj_class")
  e_keep <- c(m_keep, "hospitalid", "cohort_n", "tx_cov", "pos_intake_cov", "numbedscategory", "teachingstatus")
  dm <- bind_cols(m_full[, m_keep, drop = FALSE], mf) %>% filter(.data[[ar_col]] == 1L)
  de <- bind_cols(e_full[, e_keep, drop = FALSE], ef) %>% filter(.data[[ar_col]] == 1L)
  dep <- bind_cols(e_pert[, ar_col, drop = FALSE], epf) %>% filter(.data[[ar_col]] == 1L)

  ma <- fit_fg48(dm, "kdigo48", tm_col, st_col)
  mb <- fit_fg48(dm, bench_vars, tm_col, st_col)
  mc <- fit_fg48(dm, c(bench_vars, "logit_p_c3_48h"), tm_col, st_col)
  d1_df <- dm[, direct_vars, drop = FALSE]; d1_df$y <- dm[[ev_col]]
  d1_cf <- coef(suppressWarnings(glm(y ~ ., data = d1_df, family = binomial())))
  fit_d2 <- grf::probability_forest(X = as.matrix(dm[, direct_vars, drop = FALSE]),
                                    Y = factor(dm[[ev_col]], levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = SEED + 11L)
  dp_vars <- c(direct_vars, "logit_p_c3_48h")
  fit_d2p <- grf::probability_forest(X = as.matrix(dm[, dp_vars, drop = FALSE]),
                                     Y = factor(dm[[ev_col]], levels = c(0L, 1L)),
                                     num.trees = NUM_TREES, num.threads = CORES, seed = SEED + 22L)
  score_df <- function(df_x) {
    p_d2 <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2, newdata = as.matrix(df_x[, direct_vars, drop = FALSE]))$predictions[, "1"])))
    p_d2p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fit_d2p, newdata = as.matrix(df_x[, dp_vars, drop = FALSE]))$predictions[, "1"])))
    setNames(list(pred_fg48(ma, df_x), pred_fg48(mb, df_x), pred_fg48(mc, df_x),
                  pred_lr48(d1_cf, df_x), list(lp = qlogis(p_d2), prob = p_d2), list(lp = qlogis(p_d2p), prob = p_d2p)),
             strat_names)
  }
  pr_e <- score_df(de); pr_ep <- score_df(dep)
  max_diff <- max(vapply(strat_names, function(s) max(abs(pr_e[[s]]$prob - pr_ep[[s]]$prob)), numeric(1)))
  list(tag = tag, strat_names = strat_names, dm = dm, de = de, pr_e = pr_e, max_prob_diff_perturbed = max_diff,
       bundle = list(stage1_feature_cols = s1$feature_cols, stage1_grf = s1$grf_model, stage1_lr_coef = s1$lr_coef,
                     bench_vars = bench_vars, direct_vars = direct_vars, direct_plus_vars = dp_vars,
                     strategy_names = strat_names, outcome_boundary = ar_col,
                     mod_a = ma, mod_b = mb, mod_c = mc, d1_coef = d1_cf, fit_d2 = fit_d2, fit_d2p = fit_d2p))
}

run_mimic_5fold_cv_b <- function(s1_cols, bench_vars, direct_vars, strat_names, ar_col, tm_col, st_col, ev_col, seed_cv) {
  dm <- bind_cols(m_full[, c(ar_col, ev_col, tm_col, st_col, "traj_class"), drop = FALSE], fm_m$feat) %>%
    filter(.data[[ar_col]] == 1L)
  set.seed(seed_cv); n <- nrow(dm); folds <- integer(n)
  i1 <- which(dm[[ev_col]] == 1L); i0 <- which(dm[[ev_col]] == 0L)
  folds[i1] <- sample(rep(1:5, length.out = length(i1))); folds[i0] <- sample(rep(1:5, length.out = length(i0)))
  oof <- setNames(lapply(strat_names, function(s) list(lp = rep(NA_real_, n), prob = rep(NA_real_, n))), strat_names)
  dp_vars <- c(direct_vars, "logit_p_c3_48h")
  for (k in 1:5) {
    val_ids <- dm$cohort_stay_id[folds == k]
    tr_s1 <- which(!is.na(m_full$traj_class) & !(m_full$cohort_stay_id %in% val_ids))
    pf_k <- grf::probability_forest(X = as.matrix(fm_m$feat[tr_s1, s1_cols, drop = FALSE]),
                                    Y = factor(as.integer(m_full$traj_class[tr_s1] == 3L), levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = seed_cv + k)
    oob_map <- setNames(pmin(0.995, pmax(0.005, as.numeric(predict(pf_k)$predictions[, "1"]))),
                        as.character(m_full$cohort_stay_id[tr_s1]))
    d_tr <- dm[folds != k, , drop = FALSE]; d_va <- dm[folds == k, , drop = FALSE]
    p_tr <- unname(oob_map[as.character(d_tr$cohort_stay_id)])
    miss_tr <- which(is.na(p_tr))
    if (length(miss_tr) > 0L) p_tr[miss_tr] <- pmin(0.995, pmax(0.005, as.numeric(predict(pf_k, newdata = as.matrix(d_tr[miss_tr, s1_cols, drop = FALSE]))$predictions[, "1"])))
    p_va <- pmin(0.995, pmax(0.005, as.numeric(predict(pf_k, newdata = as.matrix(d_va[, s1_cols, drop = FALSE]))$predictions[, "1"])))
    d_tr$logit_p_c3_48h <- qlogis(p_tr); d_va$logit_p_c3_48h <- qlogis(p_va)

    ma <- fit_fg48(d_tr, "kdigo48", tm_col, st_col); mb <- fit_fg48(d_tr, bench_vars, tm_col, st_col); mc <- fit_fg48(d_tr, c(bench_vars, "logit_p_c3_48h"), tm_col, st_col)
    df1 <- d_tr[, direct_vars, drop = FALSE]; df1$y <- d_tr[[ev_col]]
    cf1 <- coef(suppressWarnings(glm(y ~ ., data = df1, family = binomial())))
    fd2 <- grf::probability_forest(X = as.matrix(d_tr[, direct_vars, drop = FALSE]), Y = factor(d_tr[[ev_col]], levels = c(0L, 1L)),
                                   num.trees = NUM_TREES, num.threads = CORES, seed = seed_cv + 100L + k)
    fd2p <- grf::probability_forest(X = as.matrix(d_tr[, dp_vars, drop = FALSE]), Y = factor(d_tr[[ev_col]], levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = seed_cv + 200L + k)
    p2  <- pmin(0.999, pmax(1e-5, as.numeric(predict(fd2,  newdata = as.matrix(d_va[, direct_vars, drop = FALSE]))$predictions[, "1"])))
    p2p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fd2p, newdata = as.matrix(d_va[, dp_vars, drop = FALSE]))$predictions[, "1"])))
    preds <- list(pred_fg48(ma, d_va), pred_fg48(mb, d_va), pred_fg48(mc, d_va),
                  pred_lr48(cf1, d_va), list(lp = qlogis(p2), prob = p2), list(lp = qlogis(p2p), prob = p2p))
    vk <- which(folds == k)
    for (j in seq_along(strat_names)) { oof[[strat_names[j]]]$lp[vk] <- preds[[j]]$lp; oof[[strat_names[j]]]$prob[vk] <- preds[[j]]$prob }
  }
  metrics <- setNames(lapply(strat_names, function(s) {
    pr <- oof[[s]]; cm <- calc_cal_metrics(dm[[ev_col]], pr$prob)
    list(uno_c = r_or_null(calc_uno_fg_ipcw_cindex(dm[[tm_col]], dm[[st_col]], pr$lp, tau = 624.0), 4),
         oe_ratio = r_or_null(cm["oe"], 4), cal_slope = r_or_null(cm["slope"], 4), brier = r_or_null(cm["brier"], 5),
         dca5 = r_or_null(calc_dca_nb(dm[[ev_col]], pr$prob, 0.05), 2),
         dca10 = r_or_null(calc_dca_nb(dm[[ev_col]], pr$prob, 0.10), 2),
         dca15 = r_or_null(calc_dca_nb(dm[[ev_col]], pr$prob, 0.15), 2))
  }), strat_names)
  list(n_lm48_masked = mask_n(n), n_events_masked = mask_n(sum(dm[[ev_col]] == 1L)), metrics = metrics)
}

run_paired_eicu <- function(de_df, pr_list, tm_col, st_col, y_col, B, seed, custom_pairs = NULL) {
  strats <- names(pr_list)
  tm <- de_df[[tm_col]]; st <- de_df[[st_col]]; y <- de_df[[y_col]]; cl <- de_df$hospitalid
  if (any(is.na(cl))) stop("NA hospitalid inside paired cluster evaluator!")
  n_cl <- length(unique(cl))
  pairs <- if (!is.null(custom_pairs)) custom_pairs else list(
    c_vs_a = c(strats[1], strats[3]), c_vs_b = c(strats[2], strats[3]),
    d2_all_vs_c = c(strats[3], strats[5]), d2_all_plus_pC3_vs_d2_all = c(strats[5], strats[6])
  )
  ev_idx <- function(idx) {
    if (sum(y[idx] == 1L) < 2L || sum(y[idx] == 0L) < 2L) return(NULL)
    sg <- lapply(strats, function(s) {
      lp <- pr_list[[s]]$lp[idx]; p <- pr_list[[s]]$prob[idx]
      c(uno_c = calc_uno_fg_ipcw_cindex(tm[idx], st[idx], lp, tau = 624.0),
        harrell_c = calc_harrell_cindex(tm[idx], st[idx], lp), calc_cal_metrics(y[idx], p),
        dca5 = calc_dca_nb(y[idx], p, 0.05), dca10 = calc_dca_nb(y[idx], p, 0.10), dca15 = calc_dca_nb(y[idx], p, 0.15))
    }); names(sg) <- strats
    dl <- lapply(pairs, function(pr) {
      a <- pr[1]; b <- pr[2]; ni <- calc_cnri_idi(y[idx], pr_list[[a]]$prob[idx], pr_list[[b]]$prob[idx])
      c(delta_uno_c = unname(sg[[b]]["uno_c"] - sg[[a]]["uno_c"]), delta_brier = unname(sg[[b]]["brier"] - sg[[a]]["brier"]),
        delta_oe = unname(sg[[b]]["oe"] - sg[[a]]["oe"]), cnri = ni$cnri, idi = ni$idi,
        delta_dca5 = unname(sg[[b]]["dca5"] - sg[[a]]["dca5"]), delta_dca10 = unname(sg[[b]]["dca10"] - sg[[a]]["dca10"]),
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
  list(n_lm48_exact = nrow(de_df), n_lm48_masked = mask_n(nrow(de_df)), n_hospitals = n_cl,
       n_events_masked = mask_n(sum(y == 1L)), n_boot_requested = B, n_boot_valid = length(bt),
       single_models = single, paired_deltas = deltas)
}

eval_workload <- function(de_df, pr_list, ev_col, lead_col, seed0) {
  y <- de_df[[ev_col]]; ld <- de_df[[lead_col]]; n <- length(y)
  one <- function(prob, budget, sd) {
    k <- max(1L, as.integer(round(n * budget / 1000.0)))
    cutv <- sort(prob, decreasing = TRUE)[min(k, n)]
    mat <- matrix(NA_real_, nrow = TIE_DRAWS, ncol = 6L)
    for (r in seq_len(TIE_DRAWS)) {
      set.seed(sd + r); fl <- rank(-prob, ties.method = "random") <= k
      tp <- sum(fl & y == 1L); fp <- sum(fl & y == 0L); fn <- sum(!fl & y == 1L)
      lds <- ld[fl & y == 1L & is.finite(ld)]
      mat[r, ] <- c(1000 * tp / n, 1000 * fp / n, 1000 * fn / n,
                    if (tp + fp > 0) 100 * tp / (tp + fp) else NA_real_,
                    if (tp + fn > 0) 100 * tp / (tp + fn) else NA_real_,
                    if (length(lds) >= SMALL_CELL) median(lds) else NA_real_)
    }
    fc <- function(j, d = 2L) { v <- mat[, j]; v <- v[is.finite(v)]; if (!length(v)) return(list(mean = NULL, ci_low = NULL, ci_high = NULL))
      q <- quantile(v, c(0.025, 0.975)); list(mean = round(mean(v), d), ci_low = round(unname(q[1]), d), ci_high = round(unname(q[2]), d)) }
    list(alert_budget_per1000 = budget, n_random_tie_draws = TIE_DRAWS,
         n_tied_at_cutoff_masked = mask_n(sum(abs(prob - cutv) <= 1e-12)),
         tp_per1000 = fc(1), fp_per1000 = fc(2), fn_per1000 = fc(3),
         ppv_pct = fc(4), sensitivity_pct = fc(5), median_lead_time_hr = fc(6, 1))
  }
  setNames(lapply(names(pr_list), function(s) list(budget_100_per1000 = one(pr_list[[s]]$prob, 100, seed0),
                                                   budget_150_per1000 = one(pr_list[[s]]$prob, 150, seed0 + 400L))), names(pr_list))
}

run_center_cal <- function(de_p, pr_list, ev_col, ev_pri_ref, seed_base) {
  h_df <- de_p %>% group_by(hospitalid) %>% summarise(lm48_n = n(), cohort_n = first(cohort_n), .groups = "drop")
  qs_v <- quantile(h_df$cohort_n, probs = c(1/3, 2/3), na.rm = TRUE)
  h_df$vol_tertile <- ifelse(h_df$cohort_n <= qs_v[1], "T1_Small_Cohort",
                      ifelse(h_df$cohort_n <= qs_v[2], "T2_Medium_Cohort", "T3_Large_Cohort"))
  de_p$vol_tertile <- h_df$vol_tertile[match(de_p$hospitalid, h_df$hospitalid)]
  de_p$pos_in_stratum <- ifelse(de_p$pos_intake_cov <= 0.0, "intake_0pct",
                         ifelse(de_p$pos_intake_cov < 0.50, "intake_gt0_lt50pct", "intake_ge50pct"))
  has_beds <- any(!is.na(de_p$numbedscategory)); has_tch <- any(!is.na(de_p$teachingstatus))
  if (has_beds) de_p$bed_grp <- ifelse(is.na(de_p$numbedscategory), "Unknown", as.character(de_p$numbedscategory))
  if (has_tch)  de_p$tch_grp <- ifelse(is.na(de_p$teachingstatus),  "Unknown", as.character(de_p$teachingstatus))

  eval_st <- function(sub_df, p_vec, sd) {
    y <- sub_df[[ev_col]]; cl <- sub_df$hospitalid; nh <- length(unique(cl)); cm <- calc_cal_metrics(y, p_vec)
    out <- list(n_exact = nrow(sub_df), n_hospitals_exact = nh, n_hospitals_masked = mask_n(nh),
                n_lm48_masked = mask_n(nrow(sub_df)), obs_krt_masked = mask_n(sum(y == 1L)),
                expected_krt = round(sum(p_vec), 2), oe_ratio = r_or_null(cm["oe"], 4),
                cal_slope = r_or_null(cm["slope"], 4), brier = r_or_null(cm["brier"], 5))
    if (nh >= 5L && sum(y == 1L) >= 3L) {
      rs <- make_resampler(nrow(sub_df), cl)
      bm <- do.call(rbind, mclapply(seq_len(min(N_BOOT, 400L)), function(b) {
        set.seed(sd + b); idx <- rs(); if (sum(y[idx] == 1L) < 2L) return(c(NA_real_, NA_real_))
        cb <- calc_cal_metrics(y[idx], p_vec[idx]); c(unname(cb["oe"]), unname(cb["slope"]))
      }, mc.cores = CORES))
      oe_ok <- bm[, 1][is.finite(bm[, 1])]; sl_ok <- bm[, 2][is.finite(bm[, 2])]
      if (length(oe_ok) >= 10L) { q <- quantile(oe_ok, c(0.025, 0.975)); out$oe_ci_low <- round(unname(q[1]), 4); out$oe_ci_high <- round(unname(q[2]), 4) }
      if (length(sl_ok) >= 10L) { q <- quantile(sl_ok, c(0.025, 0.975)); out$slope_ci_low <- round(unname(q[1]), 4); out$slope_ci_high <- round(unname(q[2]), 4) }
    }
    out
  }
  strat_c <- function(col, lvls, sd0) {
    setNames(lapply(c("c_8var_plus_pC3", "d2_all_17var"), function(s) {
      setNames(lapply(seq_along(lvls), function(i) {
        idx <- which(as.character(de_p[[col]]) == lvls[i])
        if (!length(idx)) return(list(n_exact = 0L, n_hospitals_exact = 0L, n_lm48_masked = 0L, n_hospitals_masked = 0L))
        eval_st(de_p[idx, , drop = FALSE], pr_list[[s]]$prob[idx], sd0 + i * 100L)
      }), lvls)
    }), c("c_8var_plus_pC3", "d2_all_17var"))
  }
  cal_vol <- strat_c("vol_tertile", c("T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort"), seed_base)
  cal_pin <- strat_c("pos_in_stratum", c("intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct"), seed_base + 500L)
  cal_bed <- if (has_beds) strat_c("bed_grp", sort(unique(de_p$bed_grp)), seed_base + 1000L) else NULL
  cal_tch <- if (has_tch)  strat_c("tch_grp", sort(unique(de_p$tch_grp)), seed_base + 1500L) else NULL

  N_E <- nrow(de_p); H_E <- length(unique(de_p$hospitalid))
  sn <- function(blk) sum(vapply(blk$c_8var_plus_pC3, function(x) as.integer(x$n_exact), integer(1)))
  sh <- function(blk) sum(vapply(blk$c_8var_plus_pC3, function(x) as.integer(x$n_hospitals_exact), integer(1)))
  asrt <- list(
    total_n = N_E, total_hospitals = H_E, na_hospitalid_n = sum(is.na(de_p$hospitalid)),
    cluster_n_eq_total = (ev_pri_ref$n_lm48_exact == N_E), cluster_h_eq_total = (ev_pri_ref$n_hospitals == H_E),
    vol_n_sum_eq_total = sn(cal_vol) == N_E, vol_h_sum_eq_total = sh(cal_vol) == H_E,
    pin_n_sum_eq_total = sn(cal_pin) == N_E, pin_h_sum_eq_total = sh(cal_pin) == H_E,
    bed_n_sum_eq_total = if (has_beds) sn(cal_bed) == N_E else NA,
    tch_n_sum_eq_total = if (has_tch)  sn(cal_tch) == N_E else NA
  )
  all_ok <- isTRUE(asrt$na_hospitalid_n == 0L) && isTRUE(asrt$cluster_n_eq_total) && isTRUE(asrt$cluster_h_eq_total) &&
            isTRUE(asrt$vol_n_sum_eq_total) && isTRUE(asrt$vol_h_sum_eq_total) && isTRUE(asrt$pin_n_sum_eq_total) &&
            isTRUE(asrt$pin_h_sum_eq_total) && (!has_beds || isTRUE(asrt$bed_n_sum_eq_total)) && (!has_tch || isTRUE(asrt$tch_n_sum_eq_total))
  asrt$all_denominator_assertions_pass <- all_ok
  if (!all_ok) stop("DENOMINATOR ALIGNMENT ASSERTION FAILED!")
  strip_ex <- function(blk) if (is.null(blk)) NULL else lapply(blk, function(st) lapply(st, function(el) { el$n_exact <- NULL; el$n_hospitals_exact <- NULL; el }))
  list(
    denominator_assertions = asrt,
    by_study_cohort_size_tertile = strip_ex(cal_vol),
    by_positive_intake_completeness = strip_ex(cal_pin),
    by_hospital_bed_size = strip_ex(cal_bed),
    by_hospital_teaching_status = strip_ex(cal_tch)
  )
}

# --- 4. Fit Stage-1 classifiers ---
log_ts("Fitting Stage-1 classifiers (primary, harmonized, no-SOFA primary/harmonized, strict48 raw-phys)...")
s1_pri      <- fit_s1(FEATS_S1_PRIMARY,  "primary_icd_free")
s1_harm     <- fit_s1(FEATS_S1_HARM,     "harmonized_3cohort")
s1_nosofa_p <- fit_s1(FEATS_S1_NOSOFA_P, "no_sofa_primary")
s1_nosofa_h <- fit_s1(FEATS_S1_NOSOFA_H, "no_sofa_harmonized")
s1_rawphys  <- fit_s1(FEATS_S1_RAWPHYS,  "strict48_raw_nonrenal_phys")

# --- 5. SUITE A48 (Primary strictly observable: still in index ICU at 48 h, in-ICU KRT outcome) ---
log_ts("SUITE A48: Fitting MIMIC A48 models & evaluating eICU A48 (primary, harmonized, SOFA-free, raw-phys)...")
A48_pri      <- build_s2_boundary(s1_pri,      FEATS_B8_P,      c(FEATS_S1_PRIMARY,  "kdigo48"), SN_MAIN,    "A48_primary",     "A48_at_risk", "A48_tm", "A48_st", "A48_ev", "A48_lead_hr")
A48_harm     <- build_s2_boundary(s1_harm,     FEATS_B8_H,      c(FEATS_S1_HARM,     "kdigo48"), SN_MAIN,    "A48_harmonized",  "A48_at_risk", "A48_tm", "A48_st", "A48_ev", "A48_lead_hr")
A48_nosofa_p <- build_s2_boundary(s1_nosofa_p, FEATS_B7_NOSOFA, c(FEATS_S1_NOSOFA_P, "kdigo48"), SN_NOSOFA,  "A48_nosofa_pri",  "A48_at_risk", "A48_tm", "A48_st", "A48_ev", "A48_lead_hr")
A48_nosofa_h <- build_s2_boundary(s1_nosofa_h, FEATS_B7_NOSOFA, c(FEATS_S1_NOSOFA_H, "kdigo48"), SN_NOSOFA,  "A48_nosofa_harm", "A48_at_risk", "A48_tm", "A48_st", "A48_ev", "A48_lead_hr")
A48_rawphys  <- build_s2_boundary(s1_rawphys,  FEATS_B_RAWPHYS, c(FEATS_S1_RAWPHYS,  "kdigo48"), SN_RAWPHYS, "A48_rawphys",     "A48_at_risk", "A48_tm", "A48_st", "A48_ev", "A48_lead_hr")

ev_A48_pri      <- run_paired_eicu(A48_pri$de,      A48_pri$pr_e,      "A48_tm", "A48_st", "A48_ev", N_BOOT, 1000L)
ev_A48_harm     <- run_paired_eicu(A48_harm$de,     A48_harm$pr_e,     "A48_tm", "A48_st", "A48_ev", N_BOOT, 2000L)
ev_A48_nosofa_p <- run_paired_eicu(A48_nosofa_p$de, A48_nosofa_p$pr_e, "A48_tm", "A48_st", "A48_ev", min(N_BOOT, 400L), 3000L)
ev_A48_rawphys  <- run_paired_eicu(A48_rawphys$de,  A48_rawphys$pr_e,  "A48_tm", "A48_st", "A48_ev", min(N_BOOT, 400L), 3500L)

# Direct paired head-to-head: no_sofa & rawphys vs primary b_8var / c_8var_plus_pC3 on identical A48 eICU stays
ev_A48_sofa_impact <- run_paired_eicu(
  A48_pri$de,
  list(b_8var = A48_pri$pr_e$b_8var, c_8var_plus_pC3 = A48_pri$pr_e$c_8var_plus_pC3,
       b_7var_nosofa = A48_nosofa_p$pr_e$b_7var_nosofa, c_7var_nosofa_plus_pC3 = A48_nosofa_p$pr_e$c_7var_nosofa_plus_pC3,
       b_rawphys48 = A48_rawphys$pr_e$b_rawphys48, c_rawphys48_plus_pC3 = A48_rawphys$pr_e$c_rawphys48_plus_pC3),
  "A48_tm", "A48_st", "A48_ev", min(N_BOOT, 400L), 3800L,
  custom_pairs = list(
    b_nosofa_vs_b_8var = c("b_8var", "b_7var_nosofa"),
    c_nosofa_vs_c_8var = c("c_8var_plus_pC3", "c_7var_nosofa_plus_pC3"),
    b_rawphys_vs_b_8var = c("b_8var", "b_rawphys48"),
    c_rawphys_vs_c_8var = c("c_8var_plus_pC3", "c_rawphys48_plus_pC3")
  )
)

wk_A48_pri  <- eval_workload(A48_pri$de,  A48_pri$pr_e,  "A48_ev", "A48_lead_hr", 4000L)
wk_A48_harm <- eval_workload(A48_harm$de, A48_harm$pr_e, "A48_ev", "A48_lead_hr", 4500L)
cal_A48     <- run_center_cal(A48_pri$de, A48_pri$pr_e,  "A48_ev", ev_A48_pri, 5000L)
cv_A48_pri  <- run_mimic_5fold_cv_b(FEATS_S1_PRIMARY, FEATS_B8_P, c(FEATS_S1_PRIMARY, "kdigo48"), SN_MAIN, "A48_at_risk", "A48_tm", "A48_st", "A48_ev", 5600L)
cv_A48_harm <- run_mimic_5fold_cv_b(FEATS_S1_HARM,    FEATS_B8_H, c(FEATS_S1_HARM,    "kdigo48"), SN_MAIN, "A48_at_risk", "A48_tm", "A48_st", "A48_ev", 5800L)

# --- 6. SUITE B48_extended (Hospital-wide extended capture comparator) ---
log_ts("SUITE B48_extended: Fitting MIMIC B48_extended models & evaluating eICU B48_extended...")
B48_pri  <- build_s2_boundary(s1_pri,  FEATS_B8_P, c(FEATS_S1_PRIMARY, "kdigo48"), SN_MAIN, "B48_primary",    "B48_at_risk", "B48_tm", "B48_st", "B48_ev", "B48_lead_hr")
B48_harm <- build_s2_boundary(s1_harm, FEATS_B8_H, c(FEATS_S1_HARM,    "kdigo48"), SN_MAIN, "B48_harmonized", "B48_at_risk", "B48_tm", "B48_st", "B48_ev", "B48_lead_hr")

ev_B48_pri  <- run_paired_eicu(B48_pri$de,  B48_pri$pr_e,  "B48_tm", "B48_st", "B48_ev", N_BOOT, 6000L)
ev_B48_harm <- run_paired_eicu(B48_harm$de, B48_harm$pr_e, "B48_tm", "B48_st", "B48_ev", N_BOOT, 7000L)
wk_B48_pri  <- eval_workload(B48_pri$de,  B48_pri$pr_e,  "B48_ev", "B48_lead_hr", 8000L)
wk_B48_harm <- eval_workload(B48_harm$de, B48_harm$pr_e, "B48_ev", "B48_lead_hr", 8500L)
cal_B48     <- run_center_cal(B48_pri$de, B48_pri$pr_e,  "B48_ev", ev_B48_pri, 9000L)
cv_B48_pri  <- run_mimic_5fold_cv_b(FEATS_S1_PRIMARY, FEATS_B8_P, c(FEATS_S1_PRIMARY, "kdigo48"), SN_MAIN, "B48_at_risk", "B48_tm", "B48_st", "B48_ev", 9600L)
cv_B48_harm <- run_mimic_5fold_cv_b(FEATS_S1_HARM,    FEATS_B8_H, c(FEATS_S1_HARM,    "kdigo48"), SN_MAIN, "B48_at_risk", "B48_tm", "B48_st", "B48_ev", 9800L)

# --- 7. Leakage invariance assertion & save v5_strict48_models.rds ---
leak_pass <- isTRUE(prep_audit$feature_invariance_test$feature_invariance_pass) &&
             isTRUE(v5_p_audit$strict48_bili_plt_invariance_pass) &&
             A48_pri$max_prob_diff_perturbed == 0.0 && A48_harm$max_prob_diff_perturbed == 0.0 &&
             A48_rawphys$max_prob_diff_perturbed == 0.0 && B48_pri$max_prob_diff_perturbed == 0.0 &&
             B48_harm$max_prob_diff_perturbed == 0.0
log_ts(sprintf("Perturbation invariance PASS=%s (A48_pri=%.2e, A48_rawphys=%.2e, B48_pri=%.2e)",
               leak_pass, A48_pri$max_prob_diff_perturbed, A48_rawphys$max_prob_diff_perturbed, B48_pri$max_prob_diff_perturbed))
if (!leak_pass) stop("PERTURBATION INVARIANCE FAILED!")

v5_rds <- file.path(MODEL_DIR, "v5_strict48_models.rds")
saveRDS(list(
  meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
              leakage_invariance_test_pass = leak_pass, schema = "v5_unified_48h_A48_B48"),
  frozen_meds = fm_m$frozen_meds,
  suite_A48 = list(
    primary_icd_free = A48_pri$bundle,
    harmonized_3cohort = A48_harm$bundle,
    no_sofa_harmonized = A48_nosofa_h$bundle
  ),
  suite_B48_extended = list(
    primary_icd_free = B48_pri$bundle,
    harmonized_3cohort = B48_harm$bundle
  )
), v5_rds)
log_ts(sprintf("Saved v5 frozen 48-h models -> %s", v5_rds))

# Strip internal n_lm48_exact before JSON export
strip_ev <- function(ev) { ev$n_lm48_exact <- NULL; ev }

payload <- list(
  audit_id = "v5_02_unified_48h",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  n_boot = N_BOOT,
  num_trees = NUM_TREES,
  tie_draws = TIE_DRAWS,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  privacy_guard = list(individual_rows_exported = FALSE, small_cell_threshold = SMALL_CELL, extrema_excluded = TRUE),
  perturbation_invariance_audit = list(
    overall_pass = leak_pass,
    max_prob_diff = list(
      A48_primary = A48_pri$max_prob_diff_perturbed,
      A48_harmonized = A48_harm$max_prob_diff_perturbed,
      A48_strict48_raw_nonrenal_phys = A48_rawphys$max_prob_diff_perturbed,
      B48_primary = B48_pri$max_prob_diff_perturbed,
      B48_harmonized = B48_harm$max_prob_diff_perturbed
    ),
    strict48_bili_plt_invariance = v5_p_audit$strict48_bili_plt_perturbation_max_abs_diff,
    scope_statement = "Perturbation invariance verifies max|diff| == 0.0 across ALL physically truncated raw t <= 48.0 h features: SCr, urine output, net fluid balance, MAP, <=48 h weight, vasoactives (VIS), loop diuretics, lactate, KDIGO-48h, and strict-48h bilirubin/platelets. Upstream pre-aggregated non_renal_sofa (sofa48/sofa0) comes from 0-48h windows of timeseries_72h_long and is explicitly audited outside this raw test via the A48 no_sofa and strict48_raw_nonrenal_phys sensitivities."
  ),
  feature_inventory = list(
    contains_separate_mcs_column = FALSE,
    mcs_clarification = "Mechanical circulatory support (IABP/ECMO/VAD) is NOT a separate predictor column in the 17-feature d1/d2 models; haemodynamic support is represented by mean arterial pressure (map_10) and vasoactive-inotropic score (asinh_vis).",
    primary_icd_free = list(
      a_kdigo48 = list("kdigo48"),
      b_8var = as.list(FEATS_B8_P),
      c_8var_plus_pC3 = as.list(c(FEATS_B8_P, "logit_p_c3_48h")),
      d1_all_17var = as.list(c(FEATS_S1_PRIMARY, "kdigo48")),
      d2_all_17var = as.list(c(FEATS_S1_PRIMARY, "kdigo48")),
      d2_all_17var_plus_pC3 = as.list(c(FEATS_S1_PRIMARY, "kdigo48", "logit_p_c3_48h"))
    ),
    harmonized_3cohort = list(
      a_kdigo48 = list("kdigo48"),
      b_8var = as.list(FEATS_B8_H),
      c_8var_plus_pC3 = as.list(c(FEATS_B8_H, "logit_p_c3_48h")),
      d1_all_17var = as.list(c(FEATS_S1_HARM, "kdigo48")),
      d2_all_17var = as.list(c(FEATS_S1_HARM, "kdigo48")),
      d2_all_17var_plus_pC3 = as.list(c(FEATS_S1_HARM, "kdigo48", "logit_p_c3_48h"))
    ),
    no_sofa_primary = list(b_7var_nosofa = as.list(FEATS_B7_NOSOFA), d_16var_nosofa = as.list(c(FEATS_S1_NOSOFA_P, "kdigo48"))),
    strict48_raw_nonrenal_phys = list(b_rawphys48 = as.list(FEATS_B_RAWPHYS), d_rawphys48 = as.list(c(FEATS_S1_RAWPHYS, "kdigo48")))
  ),
  stage1_classifiers = list(
    primary_icd_free = s1_pri$summary,
    harmonized_3cohort = s1_harm$summary,
    no_sofa_primary = s1_nosofa_p$summary,
    no_sofa_harmonized = s1_nosofa_h$summary,
    strict48_raw_nonrenal_phys = s1_rawphys$summary
  ),
  suite_A48_strict_index_icu = list(
    boundary_definition = "Both MIMIC training and eICU external validation restricted strictly to patients alive, KRT-free, and still in the index ICU at 48 h; outcome = first in-index-ICU definite KRT <= 672 h; competing events = ICU death and alive index-ICU transfer.",
    mimic_train_n_masked = mask_n(nrow(A48_pri$dm)),
    mimic_train_events_masked = mask_n(sum(A48_pri$dm$A48_ev == 1L)),
    mimic_5fold_nested_cv = list(primary_icd_free = cv_A48_pri, harmonized_3cohort = cv_A48_harm),
    eicu_frozen_evaluations = list(
      primary_icd_free = strip_ev(ev_A48_pri),
      harmonized_3cohort = strip_ev(ev_A48_harm),
      sensitivity_no_sofa_primary = strip_ev(ev_A48_nosofa_p),
      sensitivity_strict48_raw_nonrenal_phys = strip_ev(ev_A48_rawphys),
      paired_sofa_impact_vs_primary = strip_ev(ev_A48_sofa_impact)
    ),
    eicu_tie_broken_alert_workload = list(primary_icd_free = wk_A48_pri, harmonized_3cohort = wk_A48_harm),
    eicu_non_circular_center_calibration = cal_A48
  ),
  suite_B48_hospital_wide_extended = list(
    boundary_definition = "Both MIMIC training and eICU external validation include all hospitalised KRT-free patients at 48 h; outcome = extended hospital-wide definite KRT (index + later ICU stays + MIMIC post-ICU ICD dialysis) <= 672 h; competing events = in-hospital death and alive hospital discharge.",
    mimic_train_n_masked = mask_n(nrow(B48_pri$dm)),
    mimic_train_events_masked = mask_n(sum(B48_pri$dm$B48_ev == 1L)),
    mimic_5fold_nested_cv = list(primary_icd_free = cv_B48_pri, harmonized_3cohort = cv_B48_harm),
    eicu_frozen_evaluations = list(
      primary_icd_free = strip_ev(ev_B48_pri),
      harmonized_3cohort = strip_ev(ev_B48_harm)
    ),
    eicu_tie_broken_alert_workload = list(primary_icd_free = wk_B48_pri, harmonized_3cohort = wk_B48_harm),
    eicu_non_circular_center_calibration = cal_B48
  )
)

assert_no_forbidden_keys(payload)
out_json <- file.path(OUTDIR, "v5_02_unified_48h.json")
write_json(payload, out_json, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Completed v5_02 in %.1f s -> %s", payload$elapsed_sec, out_json))
