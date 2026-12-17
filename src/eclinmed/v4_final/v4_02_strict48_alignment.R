#!/usr/bin/env Rscript
# ==============================================================================
# v4_02_strict48_alignment.R — 48-h secondary analysis alignment & audit
#   (1) Raw patient hospitalid + unified locked KRT onset for ALL cohort_wide stays
#       (eliminates 8,418 vs 8,413 mismatch); hard assertions that total N, hospitals,
#       cluster bootstrap, and every non-circular center stratum sum strictly match;
#       plus still-in-index-ICU-at-48h subset sensitivity.
#   (2) Corrected variable-count strategy labels:
#         Primary / Harmonized : a_kdigo48, b_8var, c_8var_plus_pC3,
#                                d1_all_17var, d2_all_17var, d2_all_17var_plus_pC3
#         CKD-code sensitivity : b_9var_with_ckd, c_9var_with_ckd, ...
#       Complete eICU primary (ICD-free) + harmonized (3-cohort) single-model &
#       paired hospital-cluster bootstrap + 200-draw tie-broken workload;
#       saves models/frozen/<mode>/v4_strict48_models.rds.
#   (3) Three targeted audits:
#         (a) De-diuretic sensitivity (drop log1p_furo; primary & harmonized);
#         (b) <= 48 h real-time identifiability coverage & subset performance;
#         (c) MIMIC-IV 5-fold stratified cross-fitted Stage-2 (true out-of-fold).
# Outputs ONLY masked aggregates to results/v4_final/v4_02_strict48_alignment.json.
# ==============================================================================

V4_TAG <- "v4_02"
T0_START <- proc.time()[["elapsed"]]
source("src/eclinmed/v4_final/v4_common.R")
suppressPackageStartupMessages(library(grf))

MODE      <- tolower(get_arg("--mode", "mock"))
if (!(MODE %in% c("mock", "real"))) stop("--mode must be mock or real")
OUTDIR    <- get_arg("--outdir", "results/v4_final")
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

# --- 1. Run unchanged v3_03 strict48 prep + v4_02 raw alignment prep into 0700 temp dir ---
tmp_dir <- tempfile("v4_02_prep_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
env_args <- if (!is.null(ENV_FILE)) c("--env-file", ENV_FILE) else character(0)
log_ts(sprintf("Starting v4_02 (mode=%s, n_boot=%d, cores=%d, num_trees=%d, tie_draws=%d)", MODE, N_BOOT, CORES, NUM_TREES, TIE_DRAWS))
rc1 <- system2(py_bin, c("src/eclinmed/v3_unified/v3_03_strict48_prep.py", "--mode", MODE, "--out-dir", tmp_dir, "--cores", as.character(CORES), env_args))
if (rc1 != 0L) stop("v3_03_strict48_prep.py failed: ", rc1)
rc2 <- system2(py_bin, c("src/eclinmed/v4_final/v4_02_prep.py", "--mode", MODE, "--out-dir", tmp_dir, "--cores", as.character(CORES), env_args))
if (rc2 != 0L) stop("v4_02_prep.py failed: ", rc2)

prep_audit  <- fromJSON(file.path(tmp_dir, "prep_audit.json"), simplifyVector = FALSE)
m_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_clean.parquet")))
m_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "mimic_strict48_perturbed.parquet")))
e_s48_clean <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_clean.parquet")))
e_s48_pert  <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "eicu_strict48_perturbed.parquet")))
m_p4        <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "v4_02_prep_mimic.parquet")))
e_p4        <- as.data.frame(nanoparquet::read_parquet(file.path(tmp_dir, "v4_02_prep_eicu.parquet")))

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

assemble_v4 <- function(wide_df, lock_df, s48_df, p4_df, sf48_df, is_eicu = FALSE) {
  d <- wide_df %>%
    select(cohort_stay_id, age_years, gender, baseline_ckd_flag, has_cardiogenic_shock,
           non_renal_sofa_w0, hosp_disch_hr_from_icu, in_hosp_death_hr_from_icu,
           death_in_hosp, icu_los_hours) %>%
    left_join(lock_df %>% select(cohort_stay_id, traj_class), by = "cohort_stay_id") %>%
    left_join(s48_df, by = "cohort_stay_id") %>%
    left_join(p4_df, by = "cohort_stay_id") %>%
    left_join(sf48_df, by = "cohort_stay_id")

  # Unified locked KRT onset + discharge rule applied identically to EVERY stay (no crrt_onset_hr fallback!)
  eff_dis <- ifelse(is.finite(d$hosp_disch_hr_from_icu) & d$hosp_disch_hr_from_icu > 0,
                    d$hosp_disch_hr_from_icu, ifelse(is.finite(d$icu_los_hours) & d$icu_los_hours > 0, d$icu_los_hours, 672.0))
  t_dth <- ifelse(d$death_in_hosp == 1 & is.finite(d$in_hosp_death_hr_from_icu), d$in_hosp_death_hr_from_icu, NA_real_)
  t_krt <- as.numeric(d$v4_krt_onset_hr)
  t_ikrt <- as.numeric(d$v4_icu_krt_onset_hr)
  icu_los <- as.numeric(d$icu_los_hours)

  at48 <- (eff_dis > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_krt) | t_krt > 48.0)
  k1 <- is.finite(t_krt) & t_krt > 48.0 & t_krt <= 672.0
  k2 <- is.finite(t_dth) & t_dth > 48.0 & t_dth <= 672.0
  k3 <- (d$death_in_hosp == 0) & is.finite(eff_dis) & eff_dis > 48.0 & eff_dis <= 672.0
  t1 <- ifelse(k1, t_krt, Inf); t2 <- ifelse(k2, t_dth, Inf); t3 <- ifelse(k3, eff_dis, Inf)
  tev <- pmin(t1, t2, t3, 672.0)
  st <- ifelse(t1 <= t2 & t1 <= t3 & t1 <= 672.0, 1L, ifelse((t2 <= t3 & t2 <= 672.0) | (t3 <= 672.0), 2L, 0L))

  d$v4_lm48_at_risk <- as.integer(at48)
  d$v4_lm48_krt28_ev <- as.integer(at48 & st == 1L)
  d$v4_lm48_tm_dual <- pmax(0.05, tev - 48.0)
  d$v4_lm48_st_dual <- st
  d$lead_hr <- ifelse(d$v4_lm48_krt28_ev == 1L & is.finite(t_krt), pmax(0.0, t_krt - 48.0), NA_real_)

  # Still-in-index-ICU at 48 h sensitivity (ICU death & alive ICU discharge competing)
  at48_icu <- (icu_los > 48.0) & (is.na(t_dth) | t_dth > 48.0) & (is.na(t_krt) | t_krt > 48.0)
  icu_dth <- ifelse(is.finite(t_dth) & t_dth <= icu_los + 1.0, t_dth, NA_real_)
  icu_ex  <- ifelse(is.na(icu_dth), icu_los, NA_real_)
  ki1 <- is.finite(t_ikrt) & t_ikrt > 48.0 & t_ikrt <= pmin(icu_los, 672.0)
  ki2 <- is.finite(icu_dth) & icu_dth > 48.0 & icu_dth <= 672.0
  ki3 <- is.finite(icu_ex)  & icu_ex  > 48.0 & icu_ex  <= 672.0
  ti1 <- ifelse(ki1, t_ikrt, Inf); ti2 <- ifelse(ki2, icu_dth, Inf); ti3 <- ifelse(ki3, icu_ex, Inf)
  tevi <- pmin(ti1, ti2, ti3, 672.0)
  sti <- ifelse(ti1 <= ti2 & ti1 <= ti3 & ti1 <= 672.0, 1L, ifelse((ti2 <= ti3 & ti2 <= 672.0) | (ti3 <= 672.0), 2L, 0L))
  d$v4_lm48_icu_at_risk <- as.integer(at48_icu)
  d$v4_lm48_icu_krt28_ev <- as.integer(at48_icu & sti == 1L)
  d$v4_lm48_icu_tm <- pmax(0.05, tevi - 48.0)
  d$v4_lm48_icu_st <- sti

  if (is_eicu) {
    d$hospitalid <- as.integer(d$raw_hospitalid)
    if (any(is.na(d$hospitalid))) stop("Found NA eICU hospitalid after raw patient mapping!")
    # Join hospital attributes BY hospitalid (covers stays without 72h trajectory too!)
    ha <- e_hosp_attrs %>% mutate(hospitalid = as.integer(hospitalid))
    d <- d %>% left_join(ha %>% select(hospitalid, cohort_n, tx_cov, pos_intake_cov, numbedscategory, teachingstatus), by = "hospitalid")
    # Backfill any hospital that appeared only in cohort_wide (0 trajectory stays)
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

m_full <- assemble_v4(m_wide, m_lock, m_s48_clean, m_p4, m_sf48, FALSE)
m_pert <- assemble_v4(m_wide, m_lock, m_s48_pert,  m_p4, m_sf48, FALSE)
e_full <- assemble_v4(e_wide, e_lock, e_s48_clean, e_p4, e_sf48, TRUE)
e_pert <- assemble_v4(e_wide, e_lock, e_s48_pert,  e_p4, e_sf48, TRUE)

# --- 2. Strict-48h feature matrix (frozen MIMIC medians) ---
build_feats48 <- function(df, fz = NULL) {
  b_scr <- as.numeric(df$baseline_scr_s48); f_scr <- as.numeric(df$scr_first_s48); l_scr <- as.numeric(df$scr_last_s48)
  uo_ml <- as.numeric(df$uo_48h_s48_ml); uo_rt <- as.numeric(df$uo_rate_48h_s48); fb_ml <- as.numeric(df$net_fb_48h_s48_ml)
  mp <- as.numeric(df$map_mean_s48); lac <- as.numeric(df$lac_s48)
  sf48 <- ifelse(is.finite(df$sofa48_max), as.numeric(df$sofa48_max), as.numeric(df$non_renal_sofa_w0))
  sf0 <- as.numeric(df$non_renal_sofa_w0); kd48 <- as.numeric(df$kdigo_stage_48h_strict)
  if (is.null(fz)) {
    sm <- function(x, fb) { v <- median(x[is.finite(x)]); if (is.finite(v)) v else fb }
    fz <- list(base_scr = sm(b_scr[b_scr > 0], 1.1), uo_ml = sm(uo_ml[uo_ml >= 0], 2500), uo_rt = sm(uo_rt[uo_rt >= 0], 0.7),
               fb_ml = sm(fb_ml, 500), map = sm(mp, 75), lac = sm(lac, 2.0), sofa48 = sm(sf48, 4.0), sofa0 = sm(sf0, 4.0))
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
    ckd_discharge_icd = ifelse(is.na(df$baseline_ckd_flag), 0.0, as.numeric(df$baseline_ckd_flag == 1)),
    shock_discharge_icd = ifelse(is.na(df$has_cardiogenic_shock), 0.0, as.numeric(df$has_cardiogenic_shock == 1)),
    stringsAsFactors = FALSE
  )
  list(feat = feat, frozen_meds = fz)
}
fm_m <- build_feats48(m_full, NULL); fm_m_p <- build_feats48(m_pert, fm_m$frozen_meds)
fm_e <- build_feats48(e_full, fm_m$frozen_meds); fm_e_p <- build_feats48(e_pert, fm_m$frozen_meds)

# Explicitly named feature sets
FEATS_S1_PRIMARY <- c("age_10", "male", "lac_imp", "lac_miss", "sofa48", "log_base_scr", "log_last_scr",
                      "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_subwin", "log1p_uo", "uo_rate",
                      "asinh_fb", "map_10", "asinh_vis", "log1p_furo")
FEATS_S1_HARM    <- c("age_10", "male", "lac_imp", "lac_miss", "sofa0",  "log_base_scr", "log_last_scr",
                      "delta_scr_vs_base", "delta_scr_in_win", "scr_slope_win4",   "log1p_uo", "uo_rate",
                      "asinh_fb", "map_10", "asinh_vis", "log1p_furo")
FEATS_S1_NOFURO_P <- setdiff(FEATS_S1_PRIMARY, "log1p_furo")
FEATS_S1_NOFURO_H <- setdiff(FEATS_S1_HARM,    "log1p_furo")

FEATS_BENCH_8VAR_P <- c("age_10", "male", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_BENCH_8VAR_H <- c("age_10", "male", "sofa0",  "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")
FEATS_BENCH_9VAR_CKD <- c("age_10", "male", "ckd_discharge_icd", "sofa48", "kdigo48", "log_last_scr", "delta_scr_vs_base", "log1p_uo", "asinh_fb")

# --- 3. Stage-1 & Stage-2 fit/predict helpers ---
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

  # 5-fold stratified OOF logistic
  set.seed(SEED + 7L); folds <- integer(length(y_c3_m))
  i1 <- which(y_c3_m == 1L); i0 <- which(y_c3_m == 0L)
  folds[i1] <- sample(rep(1:5, length.out = length(i1))); folds[i0] <- sample(rep(1:5, length.out = length(i0)))
  df_lr <- as.data.frame(X_tr); df_lr$y <- y_c3_m
  p_oof_lr <- rep(NA_real_, length(y_c3_m))
  for (k in 1:5) {
    gk <- suppressWarnings(glm(y ~ ., data = df_lr[folds != k, , drop = FALSE], family = binomial()))
    p_oof_lr[folds == k] <- pmin(0.995, pmax(0.005, as.numeric(suppressWarnings(predict(gk, newdata = df_lr[folds == k, , drop = FALSE], type = "response")))))
  }
  lr_full <- suppressWarnings(glm(y ~ ., data = df_lr, family = binomial()))
  X_e <- as.matrix(fm_e$feat[, feat_cols, drop = FALSE]); X_ep <- as.matrix(fm_e_p$feat[, feat_cols, drop = FALSE])
  p_e <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_e)$predictions[, "1"])))
  p_ep <- pmin(0.995, pmax(0.005, as.numeric(predict(pf, newdata = X_ep)$predictions[, "1"])))
  p_e_lr <- pmin(0.995, pmax(0.005, as.numeric(suppressWarnings(predict(lr_full, newdata = as.data.frame(X_e), type = "response")))))
  ei <- which(!is.na(e_full$traj_class)); ye <- as.integer(e_full$traj_class[ei] == 3L)
  list(label = lbl, feature_cols = feat_cols, grf_model = pf, lr_coef = coef(lr_full),
       p_m_oob_all = p_m, p_e_grf = p_e, p_e_grf_pert = p_ep,
       summary = list(n_features = length(feat_cols),
                      mimic_grf_oob_auroc = round(calc_auroc(y_c3_m, p_oob), 4),
                      mimic_grf_oob_auprc = round(calc_auprc(y_c3_m, p_oob), 4),
                      mimic_lr_5fold_oof_auroc = round(calc_auroc(y_c3_m, p_oof_lr), 4),
                      eicu_grf_frozen_auroc = round(calc_auroc(ye, p_e[ei]), 4),
                      eicu_grf_frozen_auprc = round(calc_auprc(ye, p_e[ei]), 4),
                      eicu_lr_frozen_auroc = round(calc_auroc(ye, p_e_lr[ei]), 4),
                      eicu_grf_pert_max_abs_diff = max(abs(p_e - p_ep))))
}

fit_fg48 <- function(d, vars, tm_col = "v4_lm48_tm_dual", st_col = "v4_lm48_st_dual") {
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

build_s2 <- function(s1, bench_vars, direct_vars, strat_names, tag) {
  mf <- fm_m$feat; mf$logit_p_c3_48h <- qlogis(s1$p_m_oob_all)
  ef <- fm_e$feat; ef$logit_p_c3_48h <- qlogis(s1$p_e_grf)
  epf <- fm_e_p$feat; epf$logit_p_c3_48h <- qlogis(s1$p_e_grf_pert)
  m_keep <- c("v4_lm48_at_risk", "v4_lm48_krt28_ev", "v4_lm48_tm_dual", "v4_lm48_st_dual",
              "v4_lm48_icu_at_risk", "v4_lm48_icu_krt28_ev", "v4_lm48_icu_tm", "v4_lm48_icu_st",
              "lead_hr", "traj_class", "hf_dx_le48", "cardiac_unit_flag", "bnp_le48", "inotrope_le48",
              "furo_sum_s48", "vis_max_s48")
  e_keep <- c(m_keep, "hospitalid", "cohort_n", "tx_cov", "pos_intake_cov", "numbedscategory", "teachingstatus")
  dm <- bind_cols(m_full[, m_keep, drop = FALSE], mf) %>% filter(v4_lm48_at_risk == 1L)
  de <- bind_cols(e_full[, e_keep, drop = FALSE], ef) %>% filter(v4_lm48_at_risk == 1L)
  dep <- bind_cols(e_pert[, "v4_lm48_at_risk", drop = FALSE], epf) %>% filter(v4_lm48_at_risk == 1L)

  ma <- fit_fg48(dm, "kdigo48")
  mb <- fit_fg48(dm, bench_vars)
  mc <- fit_fg48(dm, c(bench_vars, "logit_p_c3_48h"))
  d1_df <- dm[, direct_vars, drop = FALSE]; d1_df$y <- dm$v4_lm48_krt28_ev
  d1_cf <- coef(suppressWarnings(glm(y ~ ., data = d1_df, family = binomial())))
  fit_d2 <- grf::probability_forest(X = as.matrix(dm[, direct_vars, drop = FALSE]),
                                    Y = factor(dm$v4_lm48_krt28_ev, levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = SEED + 11L)
  dp_vars <- c(direct_vars, "logit_p_c3_48h")
  fit_d2p <- grf::probability_forest(X = as.matrix(dm[, dp_vars, drop = FALSE]),
                                     Y = factor(dm$v4_lm48_krt28_ev, levels = c(0L, 1L)),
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
                     strategy_names = strat_names,
                     mod_a = ma, mod_b = mb, mod_c = mc, d1_coef = d1_cf, fit_d2 = fit_d2, fit_d2p = fit_d2p))
}

# --- 4. Fit all suites ---
SN_MAIN <- c("a_kdigo48", "b_8var", "c_8var_plus_pC3", "d1_all_17var", "d2_all_17var", "d2_all_17var_plus_pC3")
SN_NOFURO <- c("a_kdigo48", "b_8var", "c_8var_plus_pC3_nofuro", "d1_all_16var_nofuro", "d2_all_16var_nofuro", "d2_all_16var_nofuro_plus_pC3")
SN_CKD9 <- c("a_kdigo48", "b_9var_with_ckd", "c_9var_with_ckd", "d1_all_with_icd", "d2_all_with_icd", "d2_all_with_icd_plus_pC3")

log_ts("Stage 1: fitting primary ICD-free, harmonized 3-cohort, de-diuretic, and CKD-code sensitivity classifiers...")
s1_pri  <- fit_s1(FEATS_S1_PRIMARY,  "primary_icd_free")
s1_harm <- fit_s1(FEATS_S1_HARM,     "harmonized_3cohort")
s1_nf_p <- fit_s1(FEATS_S1_NOFURO_P, "de_diuretic_primary")
s1_nf_h <- fit_s1(FEATS_S1_NOFURO_H, "de_diuretic_harmonized")
s1_ckd  <- fit_s1(c(FEATS_S1_PRIMARY, "ckd_discharge_icd", "shock_discharge_icd"), "sensitivity_with_discharge_icd")

log_ts("Stage 2: fitting purely frozen 48-h outcome suites...")
s2_pri  <- build_s2(s1_pri,  FEATS_BENCH_8VAR_P,   c(FEATS_S1_PRIMARY,  "kdigo48"), SN_MAIN,   "primary_icd_free")
s2_harm <- build_s2(s1_harm, FEATS_BENCH_8VAR_H,   c(FEATS_S1_HARM,     "kdigo48"), SN_MAIN,   "harmonized_3cohort")
s2_nf_p <- build_s2(s1_nf_p, FEATS_BENCH_8VAR_P,   c(FEATS_S1_NOFURO_P, "kdigo48"), SN_NOFURO, "de_diuretic_primary")
s2_nf_h <- build_s2(s1_nf_h, FEATS_BENCH_8VAR_H,   c(FEATS_S1_NOFURO_H, "kdigo48"), SN_NOFURO, "de_diuretic_harmonized")
s2_ckd  <- build_s2(s1_ckd,  FEATS_BENCH_9VAR_CKD, c(FEATS_S1_PRIMARY,  "ckd_discharge_icd", "shock_discharge_icd", "kdigo48"), SN_CKD9, "sensitivity_with_ckd9")

leak_pass <- isTRUE(prep_audit$feature_invariance_test$feature_invariance_pass) &&
             s2_pri$max_prob_diff_perturbed == 0.0 && s2_harm$max_prob_diff_perturbed == 0.0
log_ts(sprintf("End-to-end leakage invariance: pass=%s (primary=%.2e, harm=%.2e)", leak_pass, s2_pri$max_prob_diff_perturbed, s2_harm$max_prob_diff_perturbed))
if (!leak_pass) stop("LEAKAGE INVARIANCE FAILED!")

# Save v4 frozen bundle for Renji Script 3
v4_rds <- file.path(MODEL_DIR, "v4_strict48_models.rds")
saveRDS(list(
  meta = list(execution_mode = MODE, created_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
              leakage_invariance_test_pass = leak_pass, schema = "v4_strict48_b8var"),
  frozen_meds = fm_m$frozen_meds,
  primary_icd_free = s2_pri$bundle,
  harmonized_3cohort = s2_harm$bundle,
  de_diuretic_primary = s2_nf_p$bundle,
  de_diuretic_harmonized = s2_nf_h$bundle
), v4_rds)
log_ts(sprintf("Saved v4 frozen 48-h models -> %s", v4_rds))

# --- 5. True 5-fold stratified cross-fitting in MIMIC-IV (Stage 1 + Stage 2 out-of-fold!) ---
run_mimic_5fold_cv <- function(s1_cols, bench_vars, direct_vars, strat_names, seed_cv) {
  dm <- bind_cols(m_full[, c("v4_lm48_at_risk", "v4_lm48_krt28_ev", "v4_lm48_tm_dual", "v4_lm48_st_dual",
                             "v4_lm48_icu_at_risk", "v4_lm48_icu_krt28_ev", "v4_lm48_icu_tm", "v4_lm48_icu_st",
                             "traj_class", "hf_dx_le48", "cardiac_unit_flag", "bnp_le48", "inotrope_le48",
                             "furo_sum_s48", "vis_max_s48"), drop = FALSE], fm_m$feat) %>%
    filter(v4_lm48_at_risk == 1L)
  set.seed(seed_cv)
  n <- nrow(dm); folds <- integer(n)
  i1 <- which(dm$v4_lm48_krt28_ev == 1L); i0 <- which(dm$v4_lm48_krt28_ev == 0L)
  folds[i1] <- sample(rep(1:5, length.out = length(i1))); folds[i0] <- sample(rep(1:5, length.out = length(i0)))

  oof <- setNames(lapply(strat_names, function(s) list(lp = rep(NA_real_, n), prob = rep(NA_real_, n))), strat_names)
  dp_vars <- c(direct_vars, "logit_p_c3_48h")
  for (k in 1:5) {
    val_ids <- dm$cohort_stay_id[folds == k]
    # Fit Stage-1 GRF strictly excluding validation fold stays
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

    ma <- fit_fg48(d_tr, "kdigo48"); mb <- fit_fg48(d_tr, bench_vars); mc <- fit_fg48(d_tr, c(bench_vars, "logit_p_c3_48h"))
    df1 <- d_tr[, direct_vars, drop = FALSE]; df1$y <- d_tr$v4_lm48_krt28_ev
    cf1 <- coef(suppressWarnings(glm(y ~ ., data = df1, family = binomial())))
    fd2 <- grf::probability_forest(X = as.matrix(d_tr[, direct_vars, drop = FALSE]), Y = factor(d_tr$v4_lm48_krt28_ev, levels = c(0L, 1L)),
                                   num.trees = NUM_TREES, num.threads = CORES, seed = seed_cv + 100L + k)
    fd2p <- grf::probability_forest(X = as.matrix(d_tr[, dp_vars, drop = FALSE]), Y = factor(d_tr$v4_lm48_krt28_ev, levels = c(0L, 1L)),
                                    num.trees = NUM_TREES, num.threads = CORES, seed = seed_cv + 200L + k)
    p2  <- pmin(0.999, pmax(1e-5, as.numeric(predict(fd2,  newdata = as.matrix(d_va[, direct_vars, drop = FALSE]))$predictions[, "1"])))
    p2p <- pmin(0.999, pmax(1e-5, as.numeric(predict(fd2p, newdata = as.matrix(d_va[, dp_vars, drop = FALSE]))$predictions[, "1"])))
    preds <- list(pred_fg48(ma, d_va), pred_fg48(mb, d_va), pred_fg48(mc, d_va),
                  pred_lr48(cf1, d_va), list(lp = qlogis(p2), prob = p2), list(lp = qlogis(p2p), prob = p2p))
    vk <- which(folds == k)
    for (j in seq_along(strat_names)) { oof[[strat_names[j]]]$lp[vk] <- preds[[j]]$lp; oof[[strat_names[j]]]$prob[vk] <- preds[[j]]$prob }
  }
  metrics <- setNames(lapply(strat_names, function(s) {
    pr <- oof[[s]]; cm <- calc_cal_metrics(dm$v4_lm48_krt28_ev, pr$prob)
    list(uno_c = r_or_null(calc_uno_fg_ipcw_cindex(dm$v4_lm48_tm_dual, dm$v4_lm48_st_dual, pr$lp, tau = 624.0), 4),
         harrell_c = r_or_null(calc_harrell_cindex(dm$v4_lm48_tm_dual, dm$v4_lm48_st_dual, pr$lp), 4),
         oe_ratio = r_or_null(cm["oe"], 4), cal_slope = r_or_null(cm["slope"], 4), citl = r_or_null(cm["citl"], 4),
         brier = r_or_null(cm["brier"], 5),
         dca5 = r_or_null(calc_dca_nb(dm$v4_lm48_krt28_ev, pr$prob, 0.05), 2),
         dca10 = r_or_null(calc_dca_nb(dm$v4_lm48_krt28_ev, pr$prob, 0.10), 2),
         dca15 = r_or_null(calc_dca_nb(dm$v4_lm48_krt28_ev, pr$prob, 0.15), 2))
  }), strat_names)
  idx_icu <- which(dm$v4_lm48_icu_at_risk == 1L)
  metrics_icu <- if (length(idx_icu) >= 20L && sum(dm$v4_lm48_icu_krt28_ev[idx_icu] == 1L) >= 3L) {
    setNames(lapply(strat_names, function(s) {
      lp <- oof[[s]]$lp[idx_icu]; p <- oof[[s]]$prob[idx_icu]; cm <- calc_cal_metrics(dm$v4_lm48_icu_krt28_ev[idx_icu], p)
      list(uno_c = r_or_null(calc_uno_fg_ipcw_cindex(dm$v4_lm48_icu_tm[idx_icu], dm$v4_lm48_icu_st[idx_icu], lp, tau = 624.0), 4),
           oe_ratio = r_or_null(cm["oe"], 4), brier = r_or_null(cm["brier"], 5))
    }), strat_names)
  } else NULL
  list(n_lm48_masked = mask_n(n), n_events_masked = mask_n(sum(dm$v4_lm48_krt28_ev == 1L)),
       n_lm48_still_in_icu_masked = mask_n(length(idx_icu)),
       n_events_still_in_icu_masked = mask_n(sum(dm$v4_lm48_icu_krt28_ev[idx_icu] == 1L)),
       validation_method = "5-fold stratified nested cross-fitting (Stage-1 GRF & Stage-2 FG/LR/GRF strictly out-of-fold)",
       dm = dm, oof = oof, metrics = metrics, metrics_still_in_index_icu = metrics_icu)
}

log_ts("Running MIMIC-IV 5-fold stratified cross-fitting (primary & harmonized)...")
mimic_cv_pri  <- run_mimic_5fold_cv(FEATS_S1_PRIMARY, FEATS_BENCH_8VAR_P, c(FEATS_S1_PRIMARY, "kdigo48"), SN_MAIN, 3001L)
mimic_cv_harm <- run_mimic_5fold_cv(FEATS_S1_HARM,    FEATS_BENCH_8VAR_H, c(FEATS_S1_HARM,    "kdigo48"), SN_MAIN, 3501L)

# --- 6. Paired hospital-cluster bootstrap evaluator ---
run_paired_eicu <- function(de_df, pr_list, tm_col, st_col, y_col, B, seed) {
  strats <- names(pr_list)
  tm <- de_df[[tm_col]]; st <- de_df[[st_col]]; y <- de_df[[y_col]]; cl <- de_df$hospitalid
  if (any(is.na(cl))) stop("NA hospitalid inside paired cluster evaluator!")
  n_cl <- length(unique(cl))
  pairs <- list(c_vs_a = c(strats[1], strats[3]), c_vs_b = c(strats[2], strats[3]),
                d2_all_vs_c = c(strats[3], strats[5]), d2_all_plus_pC3_vs_d2_all = c(strats[5], strats[6]))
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
      c(delta_uno_c = unname(sg[[b]]["uno_c"] - sg[[a]]["uno_c"]), delta_harrell_c = unname(sg[[b]]["harrell_c"] - sg[[a]]["harrell_c"]),
        delta_brier = unname(sg[[b]]["brier"] - sg[[a]]["brier"]), cnri = ni$cnri, idi = ni$idi,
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

log_ts(sprintf("Running eICU %d-rep hospital-cluster paired evaluations (primary, harmonized, de-diuretic, CKD9, ICU-at-48h)...", N_BOOT))
ev_pri  <- run_paired_eicu(s2_pri$de,  s2_pri$pr_e,  "v4_lm48_tm_dual", "v4_lm48_st_dual", "v4_lm48_krt28_ev", N_BOOT, 7000L)
ev_harm <- run_paired_eicu(s2_harm$de, s2_harm$pr_e, "v4_lm48_tm_dual", "v4_lm48_st_dual", "v4_lm48_krt28_ev", N_BOOT, 8000L)
ev_ckd  <- run_paired_eicu(s2_ckd$de,  s2_ckd$pr_e,  "v4_lm48_tm_dual", "v4_lm48_st_dual", "v4_lm48_krt28_ev", min(N_BOOT, 400L), 9000L)
ev_nf_p <- run_paired_eicu(s2_nf_p$de, s2_nf_p$pr_e, "v4_lm48_tm_dual", "v4_lm48_st_dual", "v4_lm48_krt28_ev", min(N_BOOT, 400L), 9500L)
ev_nf_h <- run_paired_eicu(s2_nf_h$de, s2_nf_h$pr_e, "v4_lm48_tm_dual", "v4_lm48_st_dual", "v4_lm48_krt28_ev", min(N_BOOT, 400L), 9800L)

# Still-in-index-ICU-at-48h sensitivity (Risk Set A equivalent at 48 h)
idx_icu_e <- which(s2_pri$de$v4_lm48_icu_at_risk == 1L)
pr_pri_icu  <- lapply(s2_pri$pr_e,  function(x) list(lp = x$lp[idx_icu_e], prob = x$prob[idx_icu_e]))
pr_harm_icu <- lapply(s2_harm$pr_e, function(x) list(lp = x$lp[idx_icu_e], prob = x$prob[idx_icu_e]))
ev_pri_icu  <- run_paired_eicu(s2_pri$de[idx_icu_e, , drop = FALSE],  pr_pri_icu,  "v4_lm48_icu_tm", "v4_lm48_icu_st", "v4_lm48_icu_krt28_ev", min(N_BOOT, 400L), 10200L)
ev_harm_icu <- run_paired_eicu(s2_harm$de[idx_icu_e, , drop = FALSE], pr_harm_icu, "v4_lm48_icu_tm", "v4_lm48_icu_st", "v4_lm48_icu_krt28_ev", min(N_BOOT, 400L), 10600L)

# --- 7. 200-draw tie-broken workload (BOTH primary & harmonized!) ---
eval_workload <- function(de_df, pr_list, seed0) {
  y <- de_df$v4_lm48_krt28_ev; ld <- de_df$lead_hr; n <- length(y)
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
log_ts("Computing 200-draw random tie-broken alert workloads (primary & harmonized)...")
wk_pri  <- eval_workload(s2_pri$de,  s2_pri$pr_e,  11000L)
wk_harm <- eval_workload(s2_harm$de, s2_harm$pr_e, 12000L)

# --- 8. Non-circular center-level calibration heterogeneity + HARD DENOMINATOR ASSERTIONS ---
de_p <- s2_pri$de
h_df <- de_p %>% group_by(hospitalid) %>% summarise(lm48_n = n(), cohort_n = first(cohort_n), .groups = "drop")
qs_v <- quantile(h_df$cohort_n, probs = c(1/3, 2/3), na.rm = TRUE)
h_df$vol_tertile <- ifelse(h_df$cohort_n <= qs_v[1], "T1_Small_Cohort",
                    ifelse(h_df$cohort_n <= qs_v[2], "T2_Medium_Cohort", "T3_Large_Cohort"))
de_p$vol_tertile <- h_df$vol_tertile[match(de_p$hospitalid, h_df$hospitalid)]
de_p$pos_in_stratum <- ifelse(de_p$pos_intake_cov <= 0.0, "intake_0pct",
                       ifelse(de_p$pos_intake_cov < 0.50, "intake_gt0_lt50pct", "intake_ge50pct"))

eval_cal_st <- function(sub_df, p_vec, seed_s) {
  y <- sub_df$v4_lm48_krt28_ev; cl <- sub_df$hospitalid; nh <- length(unique(cl))
  cm <- calc_cal_metrics(y, p_vec)
  out <- list(n_exact = nrow(sub_df), n_hospitals_exact = nh,
              n_hospitals_masked = mask_n(nh), n_lm48_masked = mask_n(nrow(sub_df)),
              obs_krt_masked = mask_n(sum(y == 1L)), expected_krt = round(sum(p_vec), 2),
              oe_ratio = r_or_null(cm["oe"], 4), cal_slope = r_or_null(cm["slope"], 4),
              citl = r_or_null(cm["citl"], 4), brier = r_or_null(cm["brier"], 5))
  if (nh >= 5L && sum(y == 1L) >= 3L) {
    rs <- make_resampler(nrow(sub_df), cl)
    bm <- do.call(rbind, mclapply(seq_len(min(N_BOOT, 400L)), function(b) {
      set.seed(seed_s + b); idx <- rs(); if (sum(y[idx] == 1L) < 2L) return(c(NA_real_, NA_real_))
      cb <- calc_cal_metrics(y[idx], p_vec[idx]); c(unname(cb["oe"]), unname(cb["slope"]))
    }, mc.cores = CORES))
    oe_ok <- bm[, 1][is.finite(bm[, 1])]; sl_ok <- bm[, 2][is.finite(bm[, 2])]
    if (length(oe_ok) >= 10L) { q <- quantile(oe_ok, c(0.025, 0.975)); out$oe_ci_low <- round(unname(q[1]), 4); out$oe_ci_high <- round(unname(q[2]), 4) }
    if (length(sl_ok) >= 10L) { q <- quantile(sl_ok, c(0.025, 0.975)); out$slope_ci_low <- round(unname(q[1]), 4); out$slope_ci_high <- round(unname(q[2]), 4) }
  }
  out
}
strat_cal <- function(col, lvls, seed_base) {
  setNames(lapply(c("c_8var_plus_pC3", "d2_all_17var"), function(s) {
    setNames(lapply(seq_along(lvls), function(i) {
      idx <- which(as.character(de_p[[col]]) == lvls[i])
      if (!length(idx)) return(list(n_exact = 0L, n_hospitals_exact = 0L, n_lm48_masked = 0L, n_hospitals_masked = 0L))
      eval_cal_st(de_p[idx, , drop = FALSE], s2_pri$pr_e[[s]]$prob[idx], seed_base + i * 100L)
    }), lvls)
  }), c("c_8var_plus_pC3", "d2_all_17var"))
}

vol_lv <- c("T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort")
pin_lv <- c("intake_0pct", "intake_gt0_lt50pct", "intake_ge50pct")
cal_vol <- strat_cal("vol_tertile", vol_lv, 13000L)
cal_pin <- strat_cal("pos_in_stratum", pin_lv, 14000L)
has_beds <- any(!is.na(de_p$numbedscategory))
has_tch  <- any(!is.na(de_p$teachingstatus))
if (has_beds) de_p$bed_grp <- ifelse(is.na(de_p$numbedscategory), "Unknown", as.character(de_p$numbedscategory))
if (has_tch)  de_p$tch_grp <- ifelse(is.na(de_p$teachingstatus),  "Unknown", as.character(de_p$teachingstatus))
cal_bed <- if (has_beds) strat_cal("bed_grp", sort(unique(de_p$bed_grp)), 15000L) else NULL
cal_tch <- if (has_tch)  strat_cal("tch_grp", sort(unique(de_p$tch_grp)), 16000L) else NULL

# Hard equality assertions across EVERY denominator!
N_E <- nrow(de_p); H_E <- length(unique(de_p$hospitalid))
sum_n <- function(blk) sum(vapply(blk$c_8var_plus_pC3, function(x) as.integer(x$n_exact), integer(1)))
sum_h <- function(blk) sum(vapply(blk$c_8var_plus_pC3, function(x) as.integer(x$n_hospitals_exact), integer(1)))
assertions <- list(
  eicu_lm48_total_n = N_E,
  eicu_lm48_hospitals = H_E,
  eicu_na_hospitalid_n = sum(is.na(de_p$hospitalid)),
  cluster_bootstrap_n_equals_total = (ev_pri$n_lm48_exact == N_E) && (ev_harm$n_lm48_exact == N_E),
  cluster_bootstrap_hospitals_equals_total = (ev_pri$n_hospitals == H_E) && (ev_harm$n_hospitals == H_E),
  vol_tertile_n_sum_equals_total = sum_n(cal_vol) == N_E,
  vol_tertile_hospitals_sum_equals_total = sum_h(cal_vol) == H_E,
  pos_intake_n_sum_equals_total = sum_n(cal_pin) == N_E,
  pos_intake_hospitals_sum_equals_total = sum_h(cal_pin) == H_E,
  bed_size_n_sum_equals_total = if (has_beds) sum_n(cal_bed) == N_E else NA,
  teaching_n_sum_equals_total = if (has_tch)  sum_n(cal_tch) == N_E else NA
)
# Strip internal n_exact / n_hospitals_exact before JSON export if <10 to preserve masking!
strip_exact <- function(blk) {
  if (is.null(blk)) return(NULL)
  lapply(blk, function(st) lapply(st, function(el) { el$n_exact <- NULL; el$n_hospitals_exact <- NULL; el }))
}
all_ok <- isTRUE(assertions$eicu_na_hospitalid_n == 0L) &&
          isTRUE(assertions$cluster_bootstrap_n_equals_total) &&
          isTRUE(assertions$cluster_bootstrap_hospitals_equals_total) &&
          isTRUE(assertions$vol_tertile_n_sum_equals_total) &&
          isTRUE(assertions$vol_tertile_hospitals_sum_equals_total) &&
          isTRUE(assertions$pos_intake_n_sum_equals_total) &&
          isTRUE(assertions$pos_intake_hospitals_sum_equals_total) &&
          (!has_beds || isTRUE(assertions$bed_size_n_sum_equals_total)) &&
          (!has_tch  || isTRUE(assertions$teaching_n_sum_equals_total))
assertions$all_denominator_assertions_pass <- all_ok
log_ts(sprintf("Denominator alignment assertions: pass=%s (eICU lm48 N=%d, hospitals=%d)", all_ok, N_E, H_E))
if (!all_ok) stop("DENOMINATOR ALIGNMENT ASSERTION FAILED!")

# --- 9. 48-h real-time identifiability audit (MIMIC & eICU) ---
log_ts("Auditing <= 48 h real-time cohort identifiability and subset discrimination...")
ident_audit <- function(df, pr_list, is_e) {
  dx <- df$hf_dx_le48 == 1L
  cu <- df$cardiac_unit_flag == 1L
  bn <- df$bnp_le48 == 1L
  in_ <- df$inotrope_le48 == 1L
  fr <- is.finite(df$furo_sum_s48) & df$furo_sum_s48 > 0
  vs <- is.finite(df$vis_max_s48)  & df$vis_max_s48 > 0
  any_cardiac <- dx | bn | in_ | fr | cu
  any_dx_or_bio_rx <- dx | bn | in_ | fr
  n <- nrow(df)
  eval_sub <- function(mask, lbl) {
    idx <- which(mask); ns <- length(idx); evs <- sum(df$v4_lm48_krt28_ev[idx] == 1L)
    res <- list(subset = lbl, n_masked = mask_n(ns), pct_of_lm48 = pct_safe(ns, n), events_masked = mask_n(evs))
    if (ns >= 20L && evs >= 3L) {
      res$strategies <- setNames(lapply(c("b_8var", "c_8var_plus_pC3", "d2_all_17var"), function(s) {
        lp <- pr_list[[s]]$lp[idx]; p <- pr_list[[s]]$prob[idx]
        cm <- calc_cal_metrics(df$v4_lm48_krt28_ev[idx], p)
        list(uno_c = r_or_null(calc_uno_fg_ipcw_cindex(df$v4_lm48_tm_dual[idx], df$v4_lm48_st_dual[idx], lp, tau = 624.0), 4),
             oe_ratio = r_or_null(cm["oe"], 4), brier = r_or_null(cm["brier"], 5))
      }), c("b_8var", "c_8var_plus_pC3", "d2_all_17var"))
    }
    res
  }
  out <- list(
    n_lm48_masked = mask_n(n),
    note = if (is_e) "eICU has timestamped admissionDx/diagnosis <= 48 h plus cardiac labs/therapies."
           else "MIMIC-IV diagnoses_icd are discharge billing codes without admission timestamps; <= 48 h identifiability relies on cardiac clinical clues (NT-proBNP, inotropes, IV loop diuretics, CCU/CVICU unit).",
    clue_counts_masked = list(
      explicit_hf_cs_dx_le48 = list(n_masked = mask_n(sum(dx)), pct = pct_safe(sum(dx), n)),
      cardiac_or_cvicu_unit  = list(n_masked = mask_n(sum(cu)), pct = pct_safe(sum(cu), n)),
      bnp_or_ntprobnp_le48   = list(n_masked = mask_n(sum(bn)), pct = pct_safe(sum(bn), n)),
      dobutamine_or_milrinone_le48 = list(n_masked = mask_n(sum(in_)), pct = pct_safe(sum(in_), n)),
      iv_loop_diuretic_le48  = list(n_masked = mask_n(sum(fr)), pct = pct_safe(sum(fr), n)),
      vasopressor_vis_gt0_le48 = list(n_masked = mask_n(sum(vs)), pct = pct_safe(sum(vs), n)),
      identifiable_dx_or_cardiac_clue_le48 = list(n_masked = mask_n(sum(any_cardiac)), pct = pct_safe(sum(any_cardiac), n)),
      identifiable_dx_or_bnp_inotrope_diuretic_le48 = list(n_masked = mask_n(sum(any_dx_or_bio_rx)), pct = pct_safe(sum(any_dx_or_bio_rx), n)),
      discharge_billing_only_no_le48_cardiac_clue = list(n_masked = mask_n(sum(!any_cardiac)), pct = pct_safe(sum(!any_cardiac), n))
    ),
    subset_performance = list(
      identifiable_dx_or_cardiac_clue_le48 = eval_sub(any_cardiac, "dx / BNP / inotrope / IV loop / cardiac ICU <= 48 h"),
      identifiable_dx_or_bnp_inotrope_diuretic_le48 = eval_sub(any_dx_or_bio_rx, "dx / BNP / inotrope / IV loop <= 48 h (excl. unit-only)"),
      discharge_billing_only = eval_sub(!any_cardiac, "no <= 48 h cardiac clue (discharge billing only)")
    )
  )
  if (is_e) {
    out$subset_performance$explicit_hf_cs_dx_le48_strict <- eval_sub(dx, "explicit HF/CS diagnosis <= 48 h")
    out$subset_performance$cardiac_clue_without_explicit_dx_le48 <- eval_sub(!dx & any_cardiac, "no explicit HF/CS dx <= 48 h, but BNP/inotrope/IV loop/cardiac ICU clue <= 48 h")
  }
  out
}
ident_m <- ident_audit(mimic_cv_pri$dm, mimic_cv_pri$oof, FALSE)
ident_e <- ident_audit(s2_pri$de, s2_pri$pr_e, TRUE)

# --- 10. Assemble & write JSON ---
# Remove internal exact counts from ev_pri / ev_harm before writing
clean_ev <- function(ev) { ev$n_lm48_exact <- NULL; ev }
payload <- list(
  audit_id = "v4_02_strict48_alignment",
  generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  execution_mode = MODE,
  n_boot = N_BOOT,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 1),
  leakage_invariance_test_pass = leak_pass,
  methodology_notes = list(
    naming_correction = "ICD-free primary and 3-cohort harmonized clinical benchmarks have 8 predictors (b_8var: age_10, male, sofa48 [or sofa0], kdigo48, log_last_scr, delta_scr_vs_base, log1p_uo, asinh_fb) + logit_p_c3_48h (c_8var_plus_pC3). CKD-code sensitivity has 9 predictors (b_9var_with_ckd, c_9var_with_ckd).",
    hospitalid_alignment = "Every cohort_wide eICU stay maps hospitalid directly from raw eicu.patient and uses the identical locked definite KRT onset (zero fallback to crrt_onset_hr).",
    mimic_internal_validation = "5-fold stratified nested cross-fitting for both Stage-1 GRF and Stage-2 FG/LR/GRF (replaces apparent in-sample evaluation).",
    c_index_function = "calc_uno_fg_ipcw_cindex(time, status, lp, tau = 624.0) with dual competing events (in-hospital death and alive hospital discharge; or ICU death and alive ICU discharge in the still-in-ICU-at-48h sensitivity).",
    frozen_v4_strict48_rds = v4_rds
  ),
  privacy_guard = list(individual_rows_exported = FALSE, extrema_excluded = TRUE, small_cell_threshold = SMALL_CELL),
  denominator_alignment_assertions = assertions,
  eligibility_summary = list(
    mimic_cohort_wide_n_masked = mask_n(nrow(m_full)),
    mimic_lm48_n_masked = mask_n(sum(m_full$v4_lm48_at_risk == 1L)),
    mimic_lm48_without_72h_traj_n_masked = mask_n(sum(m_full$v4_lm48_at_risk == 1L & is.na(m_full$traj_class))),
    mimic_lm48_still_in_index_icu_n_masked = mask_n(sum(m_full$v4_lm48_icu_at_risk == 1L)),
    eicu_cohort_wide_n_masked = mask_n(nrow(e_full)),
    eicu_lm48_n_masked = mask_n(sum(e_full$v4_lm48_at_risk == 1L)),
    eicu_lm48_without_72h_traj_n_masked = mask_n(sum(e_full$v4_lm48_at_risk == 1L & is.na(e_full$traj_class))),
    eicu_lm48_still_in_index_icu_n_masked = mask_n(sum(e_full$v4_lm48_icu_at_risk == 1L))
  ),
  stage1_classifiers = list(
    primary_icd_free = s1_pri$summary,
    harmonized_3cohort = s1_harm$summary,
    de_diuretic_primary = s1_nf_p$summary,
    de_diuretic_harmonized = s1_nf_h$summary,
    sensitivity_with_discharge_icd = s1_ckd$summary
  ),
  mimic_internal_5fold_crossfit = list(
    primary_icd_free = list(n_lm48_masked = mimic_cv_pri$n_lm48_masked, n_events_masked = mimic_cv_pri$n_events_masked,
                            n_lm48_still_in_icu_masked = mimic_cv_pri$n_lm48_still_in_icu_masked,
                            n_events_still_in_icu_masked = mimic_cv_pri$n_events_still_in_icu_masked,
                            validation_method = mimic_cv_pri$validation_method, metrics = mimic_cv_pri$metrics,
                            metrics_still_in_index_icu = mimic_cv_pri$metrics_still_in_index_icu),
    harmonized_3cohort = list(n_lm48_masked = mimic_cv_harm$n_lm48_masked, n_events_masked = mimic_cv_harm$n_events_masked,
                              n_lm48_still_in_icu_masked = mimic_cv_harm$n_lm48_still_in_icu_masked,
                              n_events_still_in_icu_masked = mimic_cv_harm$n_events_still_in_icu_masked,
                              validation_method = mimic_cv_harm$validation_method, metrics = mimic_cv_harm$metrics,
                              metrics_still_in_index_icu = mimic_cv_harm$metrics_still_in_index_icu)
  ),
  eicu_frozen_evaluations = list(
    primary_icd_free = clean_ev(ev_pri),
    harmonized_3cohort = clean_ev(ev_harm),
    sensitivity_with_ckd9 = clean_ev(ev_ckd),
    sensitivity_de_diuretic_primary = clean_ev(ev_nf_p),
    sensitivity_de_diuretic_harmonized = clean_ev(ev_nf_h),
    sensitivity_still_in_index_icu_at_48h_primary = clean_ev(ev_pri_icu),
    sensitivity_still_in_index_icu_at_48h_harmonized = clean_ev(ev_harm_icu)
  ),
  eicu_tie_broken_alert_workload = list(primary_icd_free = wk_pri, harmonized_3cohort = wk_harm),
  eicu_non_circular_center_calibration = list(
    by_study_cohort_size_tertile = strip_exact(cal_vol),
    by_positive_intake_completeness = strip_exact(cal_pin),
    hospital_table_attributes_available = list(numbedscategory = has_beds, teachingstatus = has_tch),
    by_hospital_bed_size = strip_exact(cal_bed),
    by_hospital_teaching_status = strip_exact(cal_tch)
  ),
  realtime_48h_identifiability_audit = list(mimic_iv = ident_m, eicu_crd = ident_e),
  prep_audit_invariance = prep_audit$feature_invariance_test
)
assert_no_forbidden_keys(payload)
out_path <- file.path(OUTDIR, "v4_02_strict48_alignment.json")
write_json(payload, out_path, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Completed v4_02 in %.1f s -> %s", payload$elapsed_sec, out_path))
