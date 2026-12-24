# S05 numeric transform, entropy and two-way severity map. No historical entry points.
compute_relative_entropy <- function(prob_mat) {
  k <- ncol(prob_mat)
  if (k <= 1L) return(1.0)
  n <- nrow(prob_mat)
  p_clipped <- pmax(as.matrix(prob_mat), 1e-12)
  raw_ent <- -sum(p_clipped * log(p_clipped))
  val <- 1.0 - (raw_ent / (n * log(k)))
  max(0.0, min(1.0, as.numeric(val)))
}
preprocess_longitudinal_panel <- function(df, frozen_params = NULL) {
  out <- df %>%
    mutate(
      cohort_stay_id = as.numeric(cohort_stay_id),
      window_idx = as.integer(window_idx),
      # Time axis strictly scaled to [0, 1] (`window_idx / 6.0`) to prevent quadratic Hessian blow-up
      time_12h = as.numeric(window_idx) / 6.0,
      time_12h_sq = (as.numeric(window_idx) / 6.0)^2,
      raw_scr = as.numeric(scr_mg_dl),
      raw_uo = as.numeric(urine_output_ml),
      raw_fb = as.numeric(net_fluid_balance_ml),
      raw_map = as.numeric(map_mmhg),
      # Domain-specific nonlinear stabilization transforms
      t_scr = ifelse(is.na(raw_scr), NA_real_, log(pmax(raw_scr, 0.05))),
      t_uo = ifelse(is.na(raw_uo), NA_real_, log1p(pmax(raw_uo, 0.0))),
      t_fb = ifelse(is.na(raw_fb), NA_real_, asinh(raw_fb / 500.0)),
      t_map = raw_map
    ) %>%
    filter(!is.na(t_scr) | !is.na(t_uo) | !is.na(t_fb) | !is.na(t_map))

  fit_one_param <- function(v, formula_label, sign_dir) {
    qs <- quantile(v, probs = c(0.01, 0.99), na.rm = TRUE, names = FALSE)
    p01 <- as.numeric(qs[1])
    p99 <- as.numeric(qs[2])
    w <- ifelse(is.na(v), NA_real_, pmin(pmax(v, p01), p99))
    mu <- mean(w, na.rm = TRUE)
    s <- sd(w, na.rm = TRUE)
    if (is.na(s) || s < 1e-8) s <- 1.0
    list(
      transform_formula = formula_label,
      winsor_p01 = p01,
      winsor_p99 = p99,
      post_winsor_mean = mu,
      post_winsor_sd = s,
      severity_sign = sign_dir
    )
  }

  if (is.null(frozen_params)) {
    frozen_params <- list(
      creatinine = fit_one_param(out$t_scr, "log(pmax(scr_mg_dl, 0.05))", +1.0),
      urine_output = fit_one_param(out$t_uo, "log1p(pmax(urine_output_ml, 0))", -1.0),
      net_fluid_balance = fit_one_param(out$t_fb, "asinh(net_fluid_balance_ml / 500)", +1.0),
      map = fit_one_param(out$t_map, "linear(map_mmhg)", -1.0)
    )
  }

  apply_frozen <- function(v, p) {
    w <- ifelse(is.na(v), NA_real_, pmin(pmax(v, p$winsor_p01), p$winsor_p99))
    (w - p$post_winsor_mean) / p$post_winsor_sd
  }

  out <- out %>%
    mutate(
      z_scr = apply_frozen(t_scr, frozen_params$creatinine),
      z_uo = apply_frozen(t_uo, frozen_params$urine_output),
      z_fb = apply_frozen(t_fb, frozen_params$net_fluid_balance),
      z_map = apply_frozen(t_map, frozen_params$map),
      # Polarity-aligned outcomes (`+` = worsening cardiorenal congestion/hypoperfusion for `eta_1m > 0`)
      y_scr = +1.0 * z_scr,
      y_uo = -1.0 * z_uo,
      y_fb = +1.0 * z_fb,
      y_map = -1.0 * z_map
    ) %>%
    arrange(cohort_stay_id, window_idx)

  id_levels <- sort(unique(out$cohort_stay_id))
  out$subj_int <- match(out$cohort_stay_id, id_levels)

  list(data=out,frozen_params=frozen_params)
}
build_severity_permutation <- function(fit_df, id_map, pprob, k, outcome_cols) {
  cls_df <- data.frame(
    subj_int = as.integer(as.character(pprob$subj_int)),
    raw_class = as.integer(as.character(pprob$class))
  ) %>%
    inner_join(id_map, by = "subj_int")

  merged <- fit_df %>%
    inner_join(cls_df, by = c("subj_int", "cohort_stay_id"))

  obs_cls <- sort(unique(merged$raw_class))
  sev_scores <- vapply(obs_cls, function(g) {
    sub_g <- merged[merged$raw_class == g, outcome_cols, drop = FALSE]
    sum(vapply(outcome_cols, function(col) mean(sub_g[[col]], na.rm = TRUE), numeric(1)), na.rm = TRUE)
  }, numeric(1))
  severity_tbl <- data.frame(raw_class = obs_cls, severity_score = sev_scores)

  all_cls <- data.frame(raw_class = seq_len(k)) %>%
    left_join(severity_tbl, by = "raw_class") %>%
    mutate(severity_score = ifelse(is.na(severity_score), Inf, severity_score)) %>%
    arrange(severity_score, raw_class)

  old_to_new <- integer(k)
  for (new_idx in seq_len(k)) {
    old_to_new[all_cls$raw_class[new_idx]] <- new_idx
  }
  list(old_to_new = old_to_new, new_to_old = all_cls$raw_class)
}

format_posterior_assignments <- function(pprob_df, id_map, perm, k) {
  prob_cols_old <- paste0("prob", perm$new_to_old)
  prob_mat_ordered <- as.matrix(pprob_df[, prob_cols_old, drop = FALSE])
  colnames(prob_mat_ordered) <- paste0("traj_prob_c", seq_len(k))

  modal_ordered <- apply(prob_mat_ordered, 1L, which.max)
  max_prob <- apply(prob_mat_ordered, 1L, max)

  res <- data.frame(
    subj_int = as.integer(as.character(pprob_df$subj_int)),
    traj_class = as.integer(modal_ordered),
    traj_label = paste0("Class ", modal_ordered),
    traj_posterior_max = round(as.numeric(max_prob), 4),
    stringsAsFactors = FALSE
  )
  res <- cbind(res, round(as.data.frame(prob_mat_ordered), 4))
  res %>%
    inner_join(id_map, by = "subj_int") %>%
    select(-subj_int)
}
# S22 pure computation only. Pre-index row groups to avoid quadratic lookups.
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
  groups <- split(seq_len(nrow(dat)), dat$subj_int); out <- t(vapply(ids, function(i) {
    di <- dat[groups[[as.character(i)]], , drop = FALSE]; z <- numeric(0); mk <- integer(0); tt <- numeric(0)
    for (k in seq_len(M)) { ok <- !is.na(di[[ocols[k]]]); if (any(ok)) { z <- c(z, (di[[ocols[k]]][ok] - L1[k]) / L2[k]); mk <- c(mk, rep(k, sum(ok))); tt <- c(tt, di$time_12h[ok]) } }
    V <- matrix(1, length(z), length(z)) + diag(se[mk]^2, nrow = length(z))
    ll <- vapply(1:3, function(g) mvtnorm::dmvnorm(z, beta[g, 1] + beta[g, 2] * tt + beta[g, 3] * tt^2, V, log = TRUE), numeric(1))
    lw <- log(pri) + ll; w <- exp(lw - max(lw)); w / sum(w)
  }, numeric(3)))
  data.frame(subj_int = ids, class = apply(out, 1, which.max), prob1 = out[, 1], prob2 = out[, 2], prob3 = out[, 3])
}
