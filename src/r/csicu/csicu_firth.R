# ==============================================================================
# Firth-type penalised likelihood engine (Jeffreys-prior penalty 0.5 * log|I(beta)|)
# Script: src/r/csicu/csicu_firth.R
#
# Generic optimiser + profile-penalised-likelihood CI / penalised LRT p-value (as in `logistf`
# / `coxphf`), with model-specific log-likelihood/information evaluators for:
#   * Cox proportional hazards (Heinze & Schemper 2001)  -> survival::coxph(iter.max = 0)
#   * Fine-Gray subdistribution hazards (finegray-weighted Cox pseudo-likelihood)
#   * Poisson log-link GLM (MAKE-28 relative risk)
# Used automatically for sparse-event / separation scenarios in the CSICU landmark models.
# ==============================================================================

firth_fit <- function(ll_info, init, target_idx = 1L, profile_ci = TRUE) {
  p <- length(init)
  pen <- function(b) {
    r <- tryCatch(ll_info(b), error = function(e) NULL)
    if (is.null(r) || !is.finite(r$ll) || any(!is.finite(r$info))) return(-Inf)
    dd <- tryCatch(determinant(r$info, logarithm = TRUE), error = function(e) NULL)
    if (is.null(dd) || dd$sign <= 0) return(-Inf)
    r$ll + 0.5 * as.numeric(dd$modulus)
  }
  negpen <- function(b) { v <- pen(b); if (is.finite(v)) -v else 1e12 }
  opt <- optim(init, negpen, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
  opt2 <- optim(opt$par, negpen, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-12))
  if (opt2$value < opt$value) opt <- opt2
  opt <- optim(opt$par, negpen, method = "BFGS", control = list(maxit = 500, reltol = 1e-12))
  b_hat <- opt$par
  pl_max <- -opt$value
  info <- tryCatch(ll_info(b_hat)$info, error = function(e) NULL)
  se <- tryCatch(sqrt(diag(solve(info))), error = function(e) rep(NA_real_, p))

  prof <- function(j, v) {
    free <- setdiff(seq_len(p), j)
    f <- function(bf) { b <- numeric(p); b[j] <- v; b[free] <- bf; negpen(b) }
    if (length(free) == 0L) return(-f(numeric(0)))
    o <- optim(b_hat[free], f, method = "BFGS", control = list(maxit = 300, reltol = 1e-10))
    -o$value
  }
  j <- target_idx
  crit <- pl_max - qchisq(0.95, 1) / 2
  ci <- c(NA_real_, NA_real_)
  p_lrt <- NA_real_
  if (isTRUE(profile_ci) && is.finite(pl_max)) {
    g <- function(v) prof(j, v) - crit
    step0 <- if (is.finite(se[j]) && se[j] > 0) 2 * se[j] else 1
    for (side in c(-1, 1)) {
      step <- step0; found <- FALSE
      for (it in 1:10) {
        v <- b_hat[j] + side * step
        if (is.finite(g(v)) && g(v) < 0) { found <- TRUE; break }
        step <- step * 1.8
      }
      if (found) {
        rt <- tryCatch(uniroot(g, sort(c(b_hat[j], v)), tol = 1e-5)$root, error = function(e) NA_real_)
        ci[if (side < 0) 1 else 2] <- rt
      }
    }
    p_lrt <- tryCatch(pchisq(max(0, 2 * (pl_max - prof(j, 0))), df = 1, lower.tail = FALSE), error = function(e) NA_real_)
  } else if (is.finite(se[j])) {
    ci <- b_hat[j] + c(-1, 1) * qnorm(0.975) * se[j]
    p_lrt <- 2 * pnorm(-abs(b_hat[j] / se[j]))
  }
  list(beta = b_hat, se = se, ci_beta = ci, p_value = p_lrt, converged = (opt$convergence == 0),
       ci_method = if (isTRUE(profile_ci)) "profile penalised likelihood" else "Wald (penalised information)")
}

# ---- Cox --------------------------------------------------------------------------------------
cox_ll_info_factory <- function(time, event, X, ties = "efron") {
  X <- as.matrix(X)
  function(b) {
    fit <- suppressWarnings(survival::coxph(survival::Surv(time, event) ~ X, init = b, ties = ties,
                                            control = survival::coxph.control(iter.max = 0)))
    v <- if (!is.null(fit$naive.var)) fit$naive.var else fit$var
    list(ll = fit$loglik[2], info = solve(v))
  }
}

# ---- Fine-Gray via finegray-weighted counting-process Cox (Breslow ties, as cmprsk::crr) -------
fg_ll_info_factory <- function(time, status, X) {
  X <- as.matrix(X)
  cn <- paste0("x", seq_len(ncol(X)))
  dat <- data.frame(time = time, fst = factor(status, levels = 0:2, labels = c("censor", "event", "compete")))
  dat <- cbind(dat, setNames(as.data.frame(X), cn))
  fgd <- survival::finegray(survival::Surv(time, fst) ~ ., data = dat, etype = "event")
  Xf <- as.matrix(fgd[, cn, drop = FALSE])
  function(b) {
    fit <- suppressWarnings(survival::coxph(survival::Surv(fgd$fgstart, fgd$fgstop, fgd$fgstatus) ~ Xf,
                                            weights = fgd$fgwt, init = b, ties = "breslow",
                                            control = survival::coxph.control(iter.max = 0)))
    v <- if (!is.null(fit$naive.var)) fit$naive.var else fit$var
    list(ll = fit$loglik[2], info = solve(v))
  }
}

# ---- Poisson log link (intercept in column 1 of X) --------------------------------------------
poisson_ll_info_factory <- function(y, X) {
  X <- as.matrix(X)
  function(b) {
    eta <- pmin(pmax(as.numeric(X %*% b), -30), 30)
    mu <- exp(eta)
    list(ll = sum(y * eta - mu), info = crossprod(X, X * mu))
  }
}
