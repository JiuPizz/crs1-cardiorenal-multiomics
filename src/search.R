# Reconstruction functions only. Use an isolated R process with approved inputs.
# The historical progress callback has no logging or output here.
mark <- function(...) invisible(NULL)
# Derived from S05 L404-655. Keep only k=3; retain diagnostics before seed-copy conv override.
subIndex <- function(n)if(n>2000) sort(sample(seq_len(n),size=2000L,replace=FALSE)) else seq_len(n)
eligible <- function(s)which(vapply(s,function(x)isTRUE(x$ok)&&is.finite(x$loglik)&&!is.null(x$best),TRUE))
diag1 <- function(o)if(is.null(o))list(failed=TRUE) else list(conv=o$conv,iterations=o$niter,loglik=round(o$loglik,4),BIC=round(o$BIC,4))
safeWarning <- function(w){
  msg <- conditionMessage(w)
  if(msg %in% c("NaNs produced","NAs introduced by coercion","the condition has length > 1"))msg else "warning-text-protected"
}
run_multlcmm_tier <- function(
  prep_df, tier_id, outcome_cols, cfg, psock_cl = NULL, effective_threads = 1L
) {
  # Filter rows with at least 1 observed value among this tier's active outcomes
  has_obs <- rowSums(!is.na(prep_df[, outcome_cols, drop = FALSE])) > 0L
  fit_df <- prep_df[has_obs, , drop = FALSE]
  id_levels <- sort(unique(fit_df$cohort_stay_id))
  fit_df$subj_int <- match(fit_df$cohort_stay_id, id_levels)
  tier_id_map <- data.frame(subj_int = seq_along(id_levels), cohort_stay_id = id_levels)

  lhs_str <- paste(outcome_cols, collapse = " + ")
  fixed_fml <- as.formula(paste0(lhs_str, " ~ 1 + time_12h + time_12h_sq"))
  mix_fml <- ~ 1 + time_12h + time_12h_sq

  assign(".tier_fit_df", fit_df, envir = globalenv())
  assign(".tier_fixed_fml", fixed_fml, envir = globalenv())
  assign(".tier_mix_fml", mix_fml, envir = globalenv())

  # Step A: Fit ng = 1 reference model `m1`
  t0_m1 <- proc.time()[3]
  m1_warn <- character(0)
  m1_err <- NULL
  ctype <- if (effective_threads > 1L) "PSOCK" else NULL

  fit_m1_call <- function(init_B = NULL) {
    if (is.null(init_B)) {
      multlcmm(
        fixed = .tier_fixed_fml,
        random = ~ 1,
        subject = "subj_int",
        data = .tier_fit_df,
        ng = 1,
        link = "linear",
        maxiter = cfg$maxiter,
        convB = 1e-3,
        convL = 1e-4,
        convG = 1e-3,
        nproc = effective_threads,
        clustertype = ctype,
        verbose = FALSE
      )
    } else {
      multlcmm(
        fixed = .tier_fixed_fml,
        random = ~ 1,
        subject = "subj_int",
        data = .tier_fit_df,
        ng = 1,
        link = "linear",
        B = init_B,
        maxiter = cfg$maxiter,
        convB = 1e-3,
        convL = 1e-4,
        convG = 1e-3,
        nproc = effective_threads,
        clustertype = ctype,
        verbose = FALSE
      )
    }
  }

  mark("reference")
  m1 <- tryCatch(
    withCallingHandlers(
      fit_m1_call(NULL),
      warning = function(w) {
        m1_warn <<- c(m1_warn, safeWarning(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      m1_err <<- conditionMessage(e)
      NULL
    }
  )

  audit$initial <- diag1(m1); audit$warnings1 <- m1_warn; audit$continued <- FALSE
  # Continuation polish if m1 paused at maxiter (`conv == 2` or `3`)
  if (!is.null(m1) && !(m1$conv == 1L) && (m1$conv %in% c(2L, 3L))) {
    audit$continued <- TRUE
    m1_cont <- tryCatch(fit_m1_call(m1$best), error = function(e) NULL)
    if (!is.null(m1_cont) && is.finite(m1_cont$loglik) && (m1_cont$conv == 1L || m1_cont$loglik >= m1$loglik)) {
      m1 <- m1_cont
    }
  }
  audit$reference <- diag1(m1)
  elapsed_m1 <- round(as.numeric(proc.time()[3] - t0_m1), 2)

  baseline_k1_diag <- if (is.null(m1)) {
    list(
      conv_code = NA_integer_, n_iter = NA_integer_, loglik = NA_real_,
      AIC = NA_real_, BIC = NA_real_, elapsed_sec = elapsed_m1,
      status_note = paste0("m1_error: ", ifelse(is.null(m1_err), "unknown", m1_err))
    )
  } else {
    list(
      conv_code = as.integer(m1$conv),
      n_iter = as.integer(m1$niter),
      loglik = round(as.numeric(m1$loglik), 3),
      AIC = round(as.numeric(m1$AIC), 3),
      BIC = round(as.numeric(m1$BIC), 3),
      elapsed_sec = elapsed_m1,
      status_note = if (length(m1_warn) > 0L) paste(m1_warn, collapse = " | ") else "ok"
    )
  }

  if (is.null(m1)) {
    return(list(
      tier_id = tier_id,
      engine = "lcmm::multlcmm",
      outcomes_used = outcome_cols,
      baseline_k1 = baseline_k1_diag,
      candidates_diag = list(),
      models = list(),
      id_map = tier_id_map,
      fit_df = fit_df,
      tier_passed = FALSE,
      selected_k = NA_integer_,
      selection_rule = NA_character_,
      escalation_reason = baseline_k1_diag$status_note
    ))
  }

  # Allow `lcmm::random(m1_seed)` even if `m1$conv` was 2/3, without mutating `m1` diagnostic code.
  # For large cohorts (N > 2000, e.g. real MIMIC-IV N=8,612), evaluate the `rep = 15, maxiter = 30`
  # multi-start basin search on a reproducible 2,000-subject subsample, then run the exact full-cohort
  # `maxiter = 250` MLE optimization across 100% of subjects from the winning start `best_init_B`.
  n_subj_tier <- length(id_levels)
  audit$fallback <- FALSE; mark("search")
  if (n_subj_tier > 2000L) {
    set.seed(cfg$seed + 77L)
    sub_ids <- subIndex(n_subj_tier)
    search_df <- fit_df[fit_df$subj_int %in% sub_ids, , drop = FALSE]
    search_df$subj_int <- match(search_df$subj_int, sub_ids)
    assign(".tier_search_df", search_df, envir = globalenv())
    m1_search <- tryCatch(
      multlcmm(
        fixed = .tier_fixed_fml, random = ~ 1, subject = "subj_int",
        data = .tier_search_df, ng = 1, link = "linear",
        B = m1$best, maxiter = 60L, convB = 1e-3, convL = 1e-4, convG = 1e-3,
        nproc = effective_threads, clustertype = ctype, verbose = FALSE
      ),
      error = function(e){audit$fallback <- TRUE; m1}
    )
    m1_seed <- m1_search
  } else {
    assign(".tier_search_df", fit_df, envir = globalenv())
    m1_seed <- m1
  }
  audit$search <- diag1(m1_seed)
  m1_seed$conv <- 1L
  assign(".tier_m1_seed", m1_seed, envir = globalenv())

  if (!is.null(psock_cl)) {
    parallel::clusterExport(
      psock_cl,
      varlist = c(".tier_search_df", ".tier_fixed_fml", ".tier_mix_fml", ".tier_m1_seed"),
      envir = globalenv()
    )
  }

  models <- list()
  candidates_diag <- list()

  # Conditional R1: Fit only K = 3 via fault-tolerant 15-start `random(m1)` search (`gs_maxiter`) + full-cohort `maxiter` polish
  for (k in 3L) {
    t0_k <- proc.time()[3]
    set.seed(cfg$seed + k * 1009L)
    k_notes <- character(0)

    run_single_start <- function(rep_idx, k_val, gs_iter, base_seed) {
      set.seed(base_seed + rep_idx * 97L)
      wtxt <- character()
      tryCatch({
        expr_s <- bquote(
          multlcmm(
            fixed = .tier_fixed_fml,
            random = ~ 1,
            subject = "subj_int",
            data = .tier_search_df,
            ng = .(as.integer(k_val)),
            mixture = .tier_mix_fml,
            nwg = FALSE,
            link = "linear",
            B = random(.tier_m1_seed),
            maxiter = .(as.integer(gs_iter)),
            convB = 1e-3,
            convL = 1e-4,
            convG = 1e-3,
            nproc = 1L,
            verbose = FALSE
          )
        )
        mod_s <- withCallingHandlers(eval(expr_s, envir = globalenv()),warning=function(w){
          wtxt <<- c(wtxt,safeWarning(w));invokeRestart("muffleWarning")})
        list(ok = is.finite(mod_s$loglik), loglik = as.numeric(mod_s$loglik), best = mod_s$best, mod = NULL, err = NULL, warnings=wtxt, conv=mod_s$conv, iter=mod_s$niter)
      }, error = function(e) {
        list(ok = FALSE, loglik = -Inf, best = NULL, mod = NULL, err = "start-error", warnings=wtxt)
      })
    }

    mark("starts")
    start_results <- if (!is.null(psock_cl) && cfg$n_starts > 1L) {
      parallel::parLapply(
        psock_cl,
        seq_len(cfg$n_starts),
        run_single_start,
        k_val = k,
        gs_iter = cfg$gs_maxiter,
        base_seed = cfg$seed + k * 1009L
      )
    } else {
      lapply(
        seq_len(cfg$n_starts),
        run_single_start,
        k_val = k,
        gs_iter = cfg$gs_maxiter,
        base_seed = cfg$seed + k * 1009L
      )
    }

    ids <- eligible(start_results)
    valid_starts <- start_results[ids]
    audit$starts <- lapply(start_results,function(q)list(ok=q$ok,conv=q$conv,iterations=q$iter,
      ll=if(q$ok)round(q$loglik,4) else NULL,warnings=q$warnings))
    audit$success <- length(ids)
    failed_starts_n <- cfg$n_starts - length(valid_starts)
    if (failed_starts_n > 0L) {
      errs <- unique(unlist(lapply(start_results, function(x) x$err)))
      k_notes <- c(k_notes, sprintf("%d/%d warm-starts failed (%s)", failed_starts_n, cfg$n_starts, paste(head(errs, 2L), collapse = "; ")))
    }

    mod_final <- NULL
    if (length(valid_starts) > 0L) {
      lls <- vapply(valid_starts, function(x) x$loglik, numeric(1))
      best_idx <- which.max(lls)
      audit$selected <- ids[best_idx]; mark("polish")
      assign(".tier_best_init_B", valid_starts[[best_idx]]$best, envir = globalenv())

      mod_final <- tryCatch({
        expr_f <- bquote(
          multlcmm(
            fixed = .tier_fixed_fml,
            random = ~ 1,
            subject = "subj_int",
            data = .tier_fit_df,
            ng = .(as.integer(k)),
            mixture = .tier_mix_fml,
            nwg = FALSE,
            link = "linear",
            B = .tier_best_init_B,
            maxiter = .(as.integer(cfg$maxiter)),
            convB = 1e-3,
            convL = 1e-4,
            convG = 1e-3,
            nproc = .(as.integer(effective_threads)),
            clustertype = .(ctype),
            verbose = FALSE
          )
        )
        eval(expr_f, envir = globalenv())
      }, error = function(e) {
        k_notes <<- c(k_notes, paste0("final_polish_error: ", conditionMessage(e)))
        NULL
      })
    }
    return(list(model=mod_final,id_map=tier_id_map,fit_df=fit_df))
  }
}
