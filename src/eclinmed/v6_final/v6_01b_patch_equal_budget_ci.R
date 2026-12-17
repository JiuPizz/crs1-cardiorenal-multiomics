#!/usr/bin/env Rscript
# ==============================================================================
# v6_01b_patch_equal_budget_ci.R — Fast (~10 s) hotfix patch for Module 3
#   `stage3_equal_review_budget_cluster_paired` in results/v6_final/v6_01_targeted_checks.json
#
# Root cause fixed: `budget_metrics_once()` returned an unnamed vector from
# `colMeans(acc)` whenever ties occurred (always true in cluster resamples and
# for binary flags), causing `b_arm["tp_per1000"]` to evaluate to NA.
#
# Reuses exact v5_01 raw KRT/SCr/UO extraction into a 0700 temp parquet (zero
# 48-h GRF), fits only the 4 locked MIMIC Fine-Gray models on Risk Set A & B,
# runs 1,000-rep hospital-cluster paired bootstrap on eICU Stage 3 A (n=716) &
# Stage 3 B (n=1,078), asserts all n_boot_valid == N_BOOT and non-null CIs, and
# hot-patches ONLY `stage3_equal_review_budget_cluster_paired` in target JSON.
# ==============================================================================

V4_TAG <- "v6_01b-patch"
T0_START <- proc.time()[["elapsed"]]
source("src/eclinmed/v4_final/v4_common.R")

MODE        <- tolower(get_arg("--mode", "mock"))
if (!(MODE %in% c("mock", "real"))) stop("--mode must be mock or real")
TARGET_JSON <- get_arg("--target-json", if (MODE == "mock") "/tmp/v6_patch_mock/v6_01_targeted_checks.json" else "results/v6_final/v6_01_targeted_checks.json")
PROC_ROOT   <- get_arg("--processed-root", "data/processed")
ENV_FILE    <- get_arg("--env-file", NULL)
N_BOOT      <- as.integer(get_arg("--n-boot", if (MODE == "mock") "40" else "1000"))
CORES       <- max(1L, as.integer(get_arg("--cores", if (MODE == "mock") "2" else "8")))
T0          <- 600.0
SEED        <- 20261217L
set.seed(SEED)

if (!file.exists(TARGET_JSON)) stop("Target JSON does not exist: ", TARGET_JSON)
log_ts(sprintf("Starting v6_01b_patch_equal_budget_ci (mode=%s, n_boot=%d, cores=%d, target=%s)",
               MODE, N_BOOT, CORES, TARGET_JSON))

# --- 1. Extract exact 72-h Risk Set A & B parquet into 0700 temp dir (no 48-h GRF) ---
tmp_dir <- tempfile("v6_01b_")
dir.create(tmp_dir, mode = "0700", recursive = TRUE)
on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
ana_pq <- file.path(tmp_dir, "v6_01b_ana.parquet")

py_prep <- "
import sys
from pathlib import Path
import duckdb, numpy as np, pandas as pd
sys.path.insert(0, str(Path.cwd()))
from src.eclinmed.v4_final.v4_common import resolve_dirs
from src.eclinmed.v5_final.v5_01_pathway_std_status72_and_stage3_bench import (
    extract_mimic_raw_v5, extract_eicu_raw_v5, derive_strict_kdigo_v5, build_risk_sets_v5
)
mode, proc_root, out_pq, cores_s, env_s = sys.argv[1:6]
cores = max(1, min(int(cores_s), 8))
env_p = Path(env_s) if env_s != 'NONE' else None
m_dir, e_dir = resolve_dirs(mode, env_p)
lock_dir = Path(proc_root) / mode / 'v3_unified'
m_lock = pd.read_parquet(lock_dir / 'mimic_v3_locked.parquet')
e_lock = pd.read_parquet(lock_dir / 'eicu_v3_locked.parquet')
con = duckdb.connect(':memory:')
con.execute(f'PRAGMA threads={cores};')
m_raw = extract_mimic_raw_v5(con, m_dir, m_lock)
e_raw = extract_eicu_raw_v5(con, e_dir, e_lock)
con.close()
keep = [
    'cohort', 'cohort_stay_id', 'traj_class', 'age_years', 'gender',
    'baseline_ckd_flag', 'has_cardiogenic_shock', 'baseline_lactate_imputed',
    'lactate_missing_flag', 'non_renal_sofa_w0', 'kd72s', 'kd72s_scr_only',
    'base_scr_strict', 'scr72_last', 'uo72_rate_mean', 'scr_eval', 'uo_eval',
    'rsA72', 'A72_tm', 'A72_st', 'rsB72', 'B72_tm_ext', 'B72_st_ext', 'hospitalid'
]
frames = []
for tag, lock, raw, is_e in (('mimic', m_lock, m_raw, False), ('eicu', e_lock, e_raw, True)):
    d = lock.merge(raw['krt'], on='cohort_stay_id', how='left')
    if is_e:
        rh = pd.to_numeric(d['raw_hospital'], errors='coerce')
        lh = pd.to_numeric(d['hospitalid'], errors='coerce')
        d['hospitalid'] = rh.where(rh.notna(), lh)
    else:
        d['hospitalid'] = np.nan
    dflag = pd.to_numeric(d['death_in_hosp'], errors='coerce').fillna(0).astype(int)
    td = pd.to_numeric(d['in_hosp_death_hr_from_icu'], errors='coerce').where(dflag == 1)
    he = td.where(td.notna(), pd.to_numeric(d['v3_eff_disch_hr'], errors='coerce'))
    kd = derive_strict_kdigo_v5(d, raw, he, tag)
    d = build_risk_sets_v5(d.merge(kd, on='cohort_stay_id', how='left'))
    d['cohort'] = tag
    frames.append(d[keep])
ana = pd.concat(frames, ignore_index=True)
for c in ana.columns:
    ana[c] = ana[c].astype(str) if c in ('cohort', 'gender') else pd.to_numeric(ana[c], errors='coerce').astype(float)
ana.to_parquet(out_pq, index=False)
"

py_file <- file.path(tmp_dir, "prep_v6_01b.py")
writeLines(py_prep, py_file)
py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
rc <- system2(py_bin, c(py_file, MODE, PROC_ROOT, ana_pq, as.character(CORES),
                        if (!is.null(ENV_FILE)) ENV_FILE else "NONE"))
if (rc != 0L) stop("Python prep failed with exit code: ", rc)

ana <- as.data.frame(nanoparquet::read_parquet(ana_pq))
kd_lab <- function(x) ifelse(is.finite(x), as.character(as.integer(x)), "not_assessable")
cohorts <- setNames(lapply(c("mimic", "eicu"), function(cn) {
  d <- prep_covs(ana[ana$cohort == cn, , drop = FALSE])
  d$traj_class <- as.integer(d$traj_class)
  d$kd_lab <- kd_lab(d$kd72s)
  d
}), c("mimic", "eicu"))

COV5_RT72 <- c("age_per_10yr", "gender_male", "baseline_lactate_imputed", "lactate_missing_flag", "non_renal_sofa_w0")
VARS_RAW_7 <- c(COV7_NAMES, "kd1", "kd2", "kd3", "kd_na", "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")
VARS_RAW_5 <- c(COV5_RT72,  "kd1", "kd2", "kd3", "kd_na", "log_last_scr72", "delta_scr72", "log1p_uo72_rate", "raw_missing")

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
  list(f = cbind(f, d[, COV7_NAMES, drop = FALSE]), fz = fz)
}
fit_fg_frozen <- function(f, tm, st, vars) {
  keep <- vapply(vars, function(v) sd(f[[v]], na.rm = TRUE) > 1e-8, logical(1))
  uv <- vars[keep]; X <- as.matrix(f[, uv, drop = FALSE]); mu <- colMeans(X); Xc <- sweep(X, 2, mu)
  fg <- cmprsk::crr(tm, st, Xc, failcode = 1, cencode = 0, maxiter = 100)
  pr0 <- predict(fg, cov1 = rep(0.0, ncol(Xc)))
  idx <- which(pr0[, 1] <= T0); cif0 <- min(max(if (length(idx)) pr0[max(idx), 2] else 1e-5, 1e-5), 0.999)
  list(vars = uv, mu = mu, coef = setNames(as.numeric(fg$coef), uv), cif0 = cif0)
}
predict_frozen <- function(obj, f) {
  X <- sweep(as.matrix(f[, obj$vars, drop = FALSE]), 2, obj$mu)
  lp <- pmin(pmax(as.numeric(X %*% as.numeric(obj$coef)), -10), 10)
  pmin(0.999, pmax(1e-6, 1 - (1 - obj$cif0)^exp(lp)))
}

log_ts("Fitting locked MIMIC Fine-Gray models on Risk Set A & B...")
dmA <- cohorts$mimic[cohorts$mimic$rsA72 == 1, , drop = FALSE]
deA <- cohorts$eicu[cohorts$eicu$rsA72 == 1, , drop = FALSE]
dmB <- cohorts$mimic[cohorts$mimic$rsB72 == 1, , drop = FALSE]
deB <- cohorts$eicu[cohorts$eicu$rsB72 == 1, , drop = FALSE]
fmA <- build_feats72(dmA); feA <- build_feats72(deA, fmA$fz)
fmB <- build_feats72(dmB); feB <- build_feats72(deB, fmB$fz)

pA_raw7  <- predict_frozen(fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_RAW_7), feA$f)
pA_trj7  <- predict_frozen(fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_RAW_7, "c2", "c3")), feA$f)
pA_raw5  <- predict_frozen(fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, VARS_RAW_5), feA$f)
pA_trj5  <- predict_frozen(fit_fg_frozen(fmA$f, dmA$A72_tm, dmA$A72_st, c(VARS_RAW_5, "c2", "c3")), feA$f)

pB_raw7  <- predict_frozen(fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, VARS_RAW_7), feB$f)
pB_trj7  <- predict_frozen(fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, c(VARS_RAW_7, "c2", "c3")), feB$f)
pB_raw5  <- predict_frozen(fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, VARS_RAW_5), feB$f)
pB_trj5  <- predict_frozen(fit_fg_frozen(fmB$f, dmB$B72_tm_ext, dmB$B72_st_ext, c(VARS_RAW_5, "c2", "c3")), feB$f)

# --- 2. Fixed named budget_metrics_once() & 1,000-rep hospital-cluster bootstrap ---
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

    m_c3_25   <- budget_metrics_once(yi, r_c3[idx],   k25, n_ties, sd_i + 1L)
    m_r7_25   <- budget_metrics_once(yi, s_raw7[idx], k25, n_ties, sd_i + 101L)
    m_t7_25   <- budget_metrics_once(yi, s_trj7[idx], k25, n_ties, sd_i + 201L)
    m_r5_25   <- budget_metrics_once(yi, s_raw5[idx], k25, n_ties, sd_i + 301L)
    m_t5_25   <- budget_metrics_once(yi, s_trj5[idx], k25, n_ties, sd_i + 401L)

    m_scr_32  <- budget_metrics_once(yi, r_scr3[idx], k32, n_ties, sd_i + 501L)
    m_r7_32   <- budget_metrics_once(yi, s_raw7[idx], k32, n_ties, sd_i + 601L)

    ev_i <- sum(yi == 1L)
    tp_c3_ex  <- sum(r_c3[idx] == 1 & yi == 1L)
    m_c3_ex   <- c(tp_per1000 = 1000 * tp_c3_ex / ni, sens = 100 * tp_c3_ex / ev_i, ppv = 100 * tp_c3_ex / k_c3_obs)
    m_r7_c3ex <- budget_metrics_once(yi, s_raw7[idx], k_c3_obs, n_ties, sd_i + 701L)
    tp_sc_ex  <- sum(r_scr3[idx] == 1 & yi == 1L)
    m_sc_ex   <- c(tp_per1000 = 1000 * tp_sc_ex / ni, sens = 100 * tp_sc_ex / ev_i, ppv = 100 * tp_sc_ex / k_scr_obs)
    m_r7_scex <- budget_metrics_once(yi, s_raw7[idx], k_scr_obs, n_ties, sd_i + 801L)

    pack <- function(b_arm, a_arm) c(d_tp1000 = unname(b_arm[["tp_per1000"]] - a_arm[["tp_per1000"]]),
                                     d_sens = unname(b_arm[["sens"]] - a_arm[["sens"]]),
                                     d_ppv = unname(b_arm[["ppv"]] - a_arm[["ppv"]]),
                                     a_tp1000 = unname(a_arm[["tp_per1000"]]), b_tp1000 = unname(b_arm[["tp_per1000"]]),
                                     a_sens = unname(a_arm[["sens"]]), b_sens = unname(b_arm[["sens"]]))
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
    grab <- function(k, wp) summ_boot(unname(pt[[cn]][[k]]), vapply(bt, function(x) unname(x[[cn]][[k]]), numeric(1)), 2L, wp)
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

  # Hard assertion: every metric must have valid non-null CIs and n_boot_valid == N_BOOT (in real mode)
  for (cn in comp_names) {
    for (mk in names(comps[[cn]])) {
      obj <- comps[[cn]][[mk]]
      if (is.null(obj$ci_low) || is.null(obj$ci_high)) {
        stop(sprintf("ASSERT FAILED: null CI in %s -> %s (n_boot_valid=%s)", cn, mk, obj$n_boot_valid))
      }
      if (MODE == "real" && obj$n_boot_valid != N_BOOT) {
        stop(sprintf("ASSERT FAILED: %s -> %s n_boot_valid=%d != %d", cn, mk, obj$n_boot_valid, N_BOOT))
      }
    }
  }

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

log_ts(sprintf("Running %d-rep hospital-cluster equal-budget paired bootstrap (Stage 3 A & B)...", N_BOOT))
res_A <- run_stage3_budget_cluster(deA, "A72_st", pA_raw7, pA_trj7, pA_raw5, pA_trj5, 31000L)
res_B <- run_stage3_budget_cluster(deB, "B72_st_ext", pB_raw7, pB_trj7, pB_raw5, pB_trj5, 32000L)

# --- 3. Hot-patch ONLY stage3_equal_review_budget_cluster_paired in target JSON ---
orig <- fromJSON(TARGET_JSON, simplifyVector = FALSE)
orig$module3_stage3_equal_budget_calibration_and_raw_missing$stage3_equal_review_budget_cluster_paired <- list(
  eicu_stage3_riskset_A = res_A,
  eicu_stage3_riskset_B = res_B
)
orig$equal_budget_patch_meta <- list(
  patched_by = "src/eclinmed/v6_final/v6_01b_patch_equal_budget_ci.R",
  patched_at_utc = format(as.POSIXct(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"),
  n_boot_A_valid = res_A$n_boot_valid,
  n_boot_B_valid = res_B$n_boot_valid,
  elapsed_sec = round(proc.time()[["elapsed"]] - T0_START, 2)
)
assert_no_forbidden_keys(orig)
write_json(orig, TARGET_JSON, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = NA)
log_ts(sprintf("Hot-patched %s in %.2f s (Stage 3 A valid=%d, Stage 3 B valid=%d; all CIs non-null)",
               TARGET_JSON, orig$equal_budget_patch_meta$elapsed_sec, res_A$n_boot_valid, res_B$n_boot_valid))
