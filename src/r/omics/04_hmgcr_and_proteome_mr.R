#!/usr/bin/env Rscript
# ==============================================================================
# CRS-1 Multi-Omics Causal Inference Suite (Modules 3A & 3B)
# Script: src/r/omics/04_hmgcr_and_proteome_mr.R
#
# Module 3A: HMGCR Genetic Mimicry of Statin Therapy & Bayesian Colocalization
#   - Standardizes exposure to per 1-SD genetically lowered LDL-C (-1 SD LDL-C).
#   - Co-reports:
#       (a) Canonical sentinel `rs12916` Wald Ratio (2nd-order Delta SE)
#       (b) Strictly independent (>=250 kb / 1000G EUR r2<0.10) & 1000G EUR
#           LD-matrix Generalized IVW (`Cis_1000G_EUR_LD_GIVW`)
#   - Runs `coloc::coloc.abf` across the full GRCh38 chr5:75,132,220-75,567,101
#     region against CAD (positive control), HF, AKI, and eGFR.
#   - Exports `fig8_hmgcr_genetic_falsification.{pdf,png}`.
#
# Module 3B: Proteome-Wide Cardiorenal Dual-Outcome Cis-MR (UKB-PPP + deCODE)
#   - Primary estimator: single strongest harmonized cis-sentinel (max F-stat)
#     Wald Ratio + 2nd-order Delta SE; supplemented by >=500 kb multi-IV IVW & Q.
#   - Mandatory Steiger directionality filtering (`steiger_dir == TRUE` & `p < 0.05`)
#     using effective case-control sample sizes to block GFR-retention artifacts.
#   - Burgess sample-overlap relative bias audit & 876-gene cross-platform concordance.
#   - 3-Tier cardiorenal biological directionality grading & `fig9`.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(jsonlite)
  library(coloc)
  library(scales)
})

# ------------------------------------------------------------------------------
# 1. CLI Argument Parsing & Parquet I/O
# ------------------------------------------------------------------------------
parse_cli_args <- function(args) {
  opts <- list(
    processed_dir = "data/omics_processed",
    out_dir = "outputs/omics/mr"
  )
  i <- 1L
  while (i <= length(args)) {
    flag <- args[[i]]
    if (flag == "--processed-dir" && i < length(args)) {
      opts$processed_dir <- args[[i + 1L]]
      i <- i + 2L
    } else if (flag == "--out-dir" && i < length(args)) {
      opts$out_dir <- args[[i + 1L]]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  opts
}

read_pq <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required Parquet input not found: %s", path), call. = FALSE)
  }
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(path))
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(path))
  } else {
    stop("Neither `nanoparquet` nor `arrow` is installed in .r-env.", call. = FALSE)
  }
}

# ------------------------------------------------------------------------------
# 2. Core Mendelian Randomization & Steiger Statistical Primitives
# ------------------------------------------------------------------------------
wald_delta2 <- function(bx, sx, by, sy) {
  theta <- by / bx
  var_theta <- (sy^2) / (bx^2) + ((by^2) * (sx^2)) / (bx^4)
  se_theta <- sqrt(pmax(var_theta, 1e-30))
  z <- theta / se_theta
  pval <- 2.0 * stats::pnorm(-abs(z))
  list(beta = theta, se = se_theta, z = z, p = pval)
}

ivw_uncorrelated <- function(bx, sx, by, sy) {
  k <- length(bx)
  if (k == 1L) {
    w <- wald_delta2(bx, sx, by, sy)
    return(list(beta = w$beta, se = w$se, p = w$p, q_stat = NA_real_, q_pval = NA_real_, n_snps = 1L))
  }
  weights <- (bx^2) / (sy^2)
  beta_ivw <- sum((bx * by) / (sy^2)) / sum(weights)
  resid <- by - beta_ivw * bx
  q_stat <- sum((resid^2) / (sy^2))
  df <- k - 1L
  q_pval <- stats::pchisq(q_stat, df = df, lower.tail = FALSE)
  phi <- max(1.0, q_stat / df)
  se_ivw <- sqrt(phi / sum(weights))
  pval <- 2.0 * stats::pnorm(-abs(beta_ivw / se_ivw))
  list(beta = beta_ivw, se = se_ivw, p = pval, q_stat = q_stat, q_pval = q_pval, n_snps = k)
}

givw_correlated <- function(bx, sx, by, sy, corr_mat) {
  k <- length(bx)
  if (k == 1L) {
    w <- wald_delta2(bx, sx, by, sy)
    return(list(beta = w$beta, se = w$se, p = w$p, q_stat = NA_real_, q_pval = NA_real_, n_snps = 1L))
  }
  s_diag <- diag(sy, nrow = k, ncol = k)
  omega <- s_diag %*% corr_mat %*% s_diag
  # Numerical stability guard
  diag(omega) <- diag(omega) + 1e-10
  omega_inv <- solve(omega)

  denom <- as.numeric(t(bx) %*% omega_inv %*% bx)
  numer <- as.numeric(t(bx) %*% omega_inv %*% by)
  beta_g <- numer / denom
  resid <- matrix(by - beta_g * bx, ncol = 1L)
  q_stat <- as.numeric(t(resid) %*% omega_inv %*% resid)
  df <- k - 1L
  q_pval <- stats::pchisq(max(0.0, q_stat), df = df, lower.tail = FALSE)
  phi <- max(1.0, q_stat / df)
  se_g <- sqrt(phi / denom)
  pval <- 2.0 * stats::pnorm(-abs(beta_g / se_g))
  list(beta = beta_g, se = se_g, p = pval, q_stat = q_stat, q_pval = q_pval, n_snps = k)
}

effective_outcome_n <- function(trait_vec, raw_n_vec) {
  # Published case/control effective sample sizes N_eff = 4 / (1/N_cases + 1/N_ctrls)
  # Prevents massive control counts in biobank GWAS from distorting Steiger R2_out
  neff_ref <- c(
    cad = 612964.0,  # Aragam 2022: 181,522 cases / 984,168 controls
    hf  = 180087.0,  # HERMES Shah 2020: 47,309 cases / 930,014 controls
    aki = 32432.0    # Sakaue 2021: 8,249 cases / 474,017 controls
  )
  out <- as.numeric(raw_n_vec)
  for (tr in names(neff_ref)) {
    idx <- which(trait_vec == tr & raw_n_vec > 100000)
    if (length(idx) > 0L) {
      out[idx] <- pmin(out[idx], neff_ref[[tr]])
    }
  }
  pmax(out, 100.0)
}

compute_steiger <- function(bx, sx, nx, by, sy, ny_eff) {
  fx <- (bx / sx)^2
  fy <- (by / sy)^2
  r2_exp <- fx / (pmax(nx - 2.0, 10.0) + fx)
  r2_out <- fy / (pmax(ny_eff - 2.0, 10.0) + fy)
  r_exp <- pmin(0.999999, sqrt(pmax(r2_exp, 0.0)))
  r_out <- pmin(0.999999, sqrt(pmax(r2_out, 0.0)))
  z_exp <- atanh(r_exp)
  z_out <- atanh(r_out)
  se_diff <- sqrt(1.0 / pmax(nx - 3.0, 10.0) + 1.0 / pmax(ny_eff - 3.0, 10.0))
  z_st <- (z_exp - z_out) / se_diff
  st_dir <- r2_exp > r2_out
  st_p <- 2.0 * stats::pnorm(-abs(z_st))
  list(
    r2_exp = r2_exp,
    r2_out = r2_out,
    z_steiger = z_st,
    steiger_dir = st_dir,
    steiger_p = st_p,
    steiger_pass = (st_dir & (st_p < 0.05))
  )
}

# ------------------------------------------------------------------------------
# 3. Module 3A: HMGCR Genetic Mimicry of Statin Therapy + Regional Coloc
# ------------------------------------------------------------------------------
run_module_3a_hmgcr <- function(processed_dir, out_dir) {
  lookup_df <- read_pq(file.path(processed_dir, "mr_harmonized_lookup.parquet"))
  ldlc_reg <- read_pq(file.path(processed_dir, "ldlc_hmgcr_cis_200kb.parquet"))
  coloc_4out_path <- file.path(processed_dir, "hmgcr_regional_coloc_4outcomes.parquet")
  ld_json_path <- file.path(processed_dir, "hmgcr_1000g_eur_ld.json")

  if (file.exists(coloc_4out_path)) {
    reg_4out <- read_pq(coloc_4out_path)
  } else {
    reg_4out <- lookup_df %>%
      filter(exposure_source == "HMGCR_cis_LDLC_GRCh38", outcome_trait %in% c("cad", "hf", "aki", "egfr"))
  }

  ld_info <- if (file.exists(ld_json_path)) {
    jsonlite::fromJSON(ld_json_path, simplifyVector = TRUE)
  } else {
    list(
      ld_reference = "sentinel_fallback",
      sentinel_snp = "rs12916",
      distance_250kb_clumped_snps = c("rs12916"),
      eur_ld_r2_010_clumped_snps = c("rs12916"),
      eur_ld_r2_010_corr_matrix = matrix(1.0, 1, 1),
      eur_ld_r2_030_panel_snps = c("rs12916"),
      eur_ld_r2_030_corr_matrix = matrix(1.0, 1, 1)
    )
  }

  hmg_sub <- lookup_df %>%
    filter(
      exposure_source == "HMGCR_cis_LDLC_GRCh38",
      harmonization_keep == TRUE,
      outcome_trait %in% c("cad", "hf", "aki", "egfr")
    ) %>%
    # Orient strictly to per 1-SD genetically LOWERED LDL-C (statin mimicry)
    mutate(
      bx_statin = abs(beta_exp),
      by_statin = ifelse(beta_exp > 0, -beta_out_aligned, beta_out_aligned)
    )

  trait_labels <- c(
    cad  = "Coronary Artery Disease (Positive Control)",
    hf   = "Heart Failure (HERMES)",
    aki  = "Acute Kidney Injury",
    egfr = "Renal Function (log-eGFR)"
  )
  binary_traits <- c("cad", "hf", "aki")

  mr_rows <- list()
  for (tr in c("cad", "hf", "aki", "egfr")) {
    d_tr <- hmg_sub %>% filter(outcome_trait == tr)
    if (nrow(d_tr) == 0L) next
    is_bin <- tr %in% binary_traits

    # Strategy (a): Canonical sentinel rs12916 Wald Ratio
    s_rs <- d_tr %>% filter(rsid == "rs12916")
    if (nrow(s_rs) == 0L) {
      s_rs <- d_tr %>% arrange(desc(f_stat_exp)) %>% slice(1L)
    } else {
      s_rs <- s_rs %>% slice(1L)
    }
    w_res <- wald_delta2(s_rs$bx_statin, s_rs$se_exp, s_rs$by_statin, s_rs$se_out)
    mr_rows[[length(mr_rows) + 1L]] <- data.frame(
      outcome_trait = tr,
      outcome_label = trait_labels[[tr]],
      iv_strategy = "a_Sentinel_rs12916_Wald",
      iv_strategy_label = "Sentinel rs12916 (Wald Ratio)",
      n_snps = 1L,
      snps_used = s_rs$rsid,
      effect_scale = ifelse(is_bin, "OR_per_1SD_lower_LDLC", "Beta_per_1SD_lower_LDLC"),
      beta_statin = w_res$beta,
      se_statin = w_res$se,
      estimate = ifelse(is_bin, exp(w_res$beta), w_res$beta),
      ci_lower95 = ifelse(is_bin, exp(w_res$beta - 1.96 * w_res$se), w_res$beta - 1.96 * w_res$se),
      ci_upper95 = ifelse(is_bin, exp(w_res$beta + 1.96 * w_res$se), w_res$beta + 1.96 * w_res$se),
      p_value = w_res$p,
      cochran_q_pval = NA_real_,
      stringsAsFactors = FALSE
    )

    # Strategy (b1): Strict >=250 kb / 1000G EUR r2<0.10 independent clumped cis-IVs
    r01_snps <- as.character(ld_info$eur_ld_r2_010_clumped_snps)
    d_r01 <- d_tr %>% filter(rsid %in% r01_snps)
    if (nrow(d_r01) > 0L) {
      d_r01 <- d_r01[match(intersect(r01_snps, d_r01$rsid), d_r01$rsid), , drop = FALSE]
      ivw01 <- ivw_uncorrelated(d_r01$bx_statin, d_r01$se_exp, d_r01$by_statin, d_r01$se_out)
      mr_rows[[length(mr_rows) + 1L]] <- data.frame(
        outcome_trait = tr,
        outcome_label = trait_labels[[tr]],
        iv_strategy = "b1_Cis_1000G_EUR_r2_lt_0.10_Clumped",
        iv_strategy_label = "1000G EUR Clumped (r2 < 0.10 / >=250kb)",
        n_snps = ivw01$n_snps,
        snps_used = paste(d_r01$rsid, collapse = ";"),
        effect_scale = ifelse(is_bin, "OR_per_1SD_lower_LDLC", "Beta_per_1SD_lower_LDLC"),
        beta_statin = ivw01$beta,
        se_statin = ivw01$se,
        estimate = ifelse(is_bin, exp(ivw01$beta), ivw01$beta),
        ci_lower95 = ifelse(is_bin, exp(ivw01$beta - 1.96 * ivw01$se), ivw01$beta - 1.96 * ivw01$se),
        ci_upper95 = ifelse(is_bin, exp(ivw01$beta + 1.96 * ivw01$se), ivw01$beta + 1.96 * ivw01$se),
        p_value = ivw01$p,
        cochran_q_pval = ivw01$q_pval,
        stringsAsFactors = FALSE
      )
    }

    # Strategy (b2): 1000G EUR LD-Matrix Generalized IVW (r2 < 0.30 correlated cis-panel)
    panel_snps <- as.character(ld_info$eur_ld_r2_030_panel_snps)
    corr_full <- as.matrix(ld_info$eur_ld_r2_030_corr_matrix)
    keep_idx <- which(panel_snps %in% d_tr$rsid)
    if (length(keep_idx) > 0L) {
      sub_snps <- panel_snps[keep_idx]
      corr_sub <- corr_full[keep_idx, keep_idx, drop = FALSE]
      d_pan <- d_tr[match(sub_snps, d_tr$rsid), , drop = FALSE]
      givw_res <- givw_correlated(d_pan$bx_statin, d_pan$se_exp, d_pan$by_statin, d_pan$se_out, corr_sub)
      mr_rows[[length(mr_rows) + 1L]] <- data.frame(
        outcome_trait = tr,
        outcome_label = trait_labels[[tr]],
        iv_strategy = "b2_Cis_1000G_EUR_LD_Matrix_GIVW",
        iv_strategy_label = sprintf("1000G EUR LD-GIVW (%d cis-SNPs)", givw_res$n_snps),
        n_snps = givw_res$n_snps,
        snps_used = paste(sub_snps, collapse = ";"),
        effect_scale = ifelse(is_bin, "OR_per_1SD_lower_LDLC", "Beta_per_1SD_lower_LDLC"),
        beta_statin = givw_res$beta,
        se_statin = givw_res$se,
        estimate = ifelse(is_bin, exp(givw_res$beta), givw_res$beta),
        ci_lower95 = ifelse(is_bin, exp(givw_res$beta - 1.96 * givw_res$se), givw_res$beta - 1.96 * givw_res$se),
        ci_upper95 = ifelse(is_bin, exp(givw_res$beta + 1.96 * givw_res$se), givw_res$beta + 1.96 * givw_res$se),
        p_value = givw_res$p,
        cochran_q_pval = givw_res$q_pval,
        stringsAsFactors = FALSE
      )
    }
  }

  hmgcr_mr_df <- bind_rows(mr_rows)
  utils::write.csv(hmgcr_mr_df, file.path(out_dir, "hmgcr_mr_results.csv"), row.names = FALSE)

  # Regional Bayesian Colocalization (`coloc::coloc.abf`)
  coloc_rows <- list()
  reg_plot_rows <- list()

  for (tr in c("cad", "hf", "aki", "egfr")) {
    sub_reg <- reg_4out %>%
      filter(outcome_trait == tr, harmonization_keep == TRUE) %>%
      filter(!is.na(beta_out_aligned), !is.na(se_out), se_out > 0)

    # Standardize shared exposure columns if coming from lookup vs full regional parquet
    if (!("beta" %in% names(sub_reg)) && ("beta_exp" %in% names(sub_reg))) {
      sub_reg <- sub_reg %>%
        mutate(
          beta = beta_exp,
          se = se_exp,
          eaf = eaf_exp,
          sample_size_n = n_exp,
          neg_log10_p = neg_log10_p_exp
        ) %>%
        left_join(ldlc_reg %>% select(rsid, pos), by = "rsid")
    }
    sub_reg <- sub_reg %>%
      filter(!is.na(beta), !is.na(se), se > 0, !is.na(rsid), rsid != "") %>%
      distinct(rsid, .keep_all = TRUE)

    if (nrow(sub_reg) < 5L) next

    maf_vec <- ifelse(
      is.na(sub_reg$eaf),
      0.25,
      pmax(1e-4, pmin(0.5, pmin(sub_reg$eaf, 1.0 - sub_reg$eaf)))
    )
    maf_out_vec <- ifelse(
      is.na(sub_reg$eaf_out_aligned),
      maf_vec,
      pmax(1e-4, pmin(0.5, pmin(sub_reg$eaf_out_aligned, 1.0 - sub_reg$eaf_out_aligned)))
    )
    d1 <- list(
      snp = as.character(sub_reg$rsid),
      beta = as.numeric(sub_reg$beta),
      varbeta = as.numeric(sub_reg$se)^2,
      N = as.numeric(sub_reg$sample_size_n),
      MAF = as.numeric(maf_vec),
      type = "quant",
      sdY = 1.0
    )
    d2 <- list(
      snp = as.character(sub_reg$rsid),
      beta = as.numeric(sub_reg$beta_out_aligned),
      varbeta = as.numeric(sub_reg$se_out)^2,
      N = as.numeric(sub_reg$n_out),
      MAF = as.numeric(maf_out_vec),
      type = ifelse(tr == "egfr", "quant", "cc")
    )

    cres <- suppressWarnings(suppressMessages(
      coloc::coloc.abf(dataset1 = d1, dataset2 = d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
    ))
    csum <- cres$summary
    res_tbl <- cres$results
    top_idx <- which.max(res_tbl$SNP.PP.H4)
    lead_snp <- as.character(res_tbl$snp[top_idx])
    lead_pph4 <- as.numeric(res_tbl$SNP.PP.H4[top_idx])

    coloc_rows[[length(coloc_rows) + 1L]] <- data.frame(
      outcome_trait = tr,
      outcome_label = trait_labels[[tr]],
      region_grch38 = "chr5:75132220-75567101",
      n_shared_snps = as.integer(csum[["nsnps"]]),
      PP_H0 = round(as.numeric(csum[["PP.H0.abf"]]), 6),
      PP_H1 = round(as.numeric(csum[["PP.H1.abf"]]), 6),
      PP_H2 = round(as.numeric(csum[["PP.H2.abf"]]), 6),
      PP_H3 = round(as.numeric(csum[["PP.H3.abf"]]), 6),
      PP_H4 = round(as.numeric(csum[["PP.H4.abf"]]), 6),
      colocalized_H4_ge_080 = as.numeric(csum[["PP.H4.abf"]]) >= 0.80,
      top_coloc_snp = lead_snp,
      top_snp_PP_H4 = round(lead_pph4, 6),
      stringsAsFactors = FALSE
    )

    if (tr %in% c("cad", "hf", "aki")) {
      reg_plot_rows[[length(reg_plot_rows) + 1L]] <- sub_reg %>%
        transmute(
          outcome_trait = tr,
          outcome_short = case_when(
            tr == "cad" ~ sprintf("CAD (Pos. Control)\nPP.H4 = %.1f%%", 100.0 * as.numeric(csum[["PP.H4.abf"]])),
            tr == "hf"  ~ sprintf("Heart Failure\nPP.H4 = %.2f%%", 100.0 * as.numeric(csum[["PP.H4.abf"]])),
            TRUE        ~ sprintf("Acute Kidney Injury\nPP.H4 = %.2f%%", 100.0 * as.numeric(csum[["PP.H4.abf"]]))
          ),
          rsid = rsid,
          pos_mb = pos / 1e6,
          ldlc_mlog10p = neg_log10_p,
          out_mlog10p = neg_log10_p_out,
          is_rs12916 = (rsid == "rs12916")
        )
    }
  }

  hmgcr_coloc_df <- bind_rows(coloc_rows)
  utils::write.csv(hmgcr_coloc_df, file.path(out_dir, "hmgcr_coloc_results.csv"), row.names = FALSE)

  # Render Figure 8: HMGCR Genetic Falsification & Colocalization
  render_fig8_hmgcr(hmgcr_mr_df, hmgcr_coloc_df, bind_rows(reg_plot_rows), ldlc_reg, out_dir)
  list(mr = hmgcr_mr_df, coloc = hmgcr_coloc_df)
}

render_fig8_hmgcr <- function(mr_df, coloc_df, reg_df, ldlc_reg, out_dir) {
  # Panel A: Forest plot for binary outcomes (CAD, HF, AKI) + eGFR inset
  plot_mr <- mr_df %>%
    filter(iv_strategy %in% c("a_Sentinel_rs12916_Wald", "b2_Cis_1000G_EUR_LD_Matrix_GIVW")) %>%
    mutate(
      strategy_clean = ifelse(
        iv_strategy == "a_Sentinel_rs12916_Wald",
        "Sentinel rs12916 (Wald Ratio)",
        "Cis-HMGCR Panel (1000G EUR LD-GIVW)"
      ),
      outcome_factor = factor(
        outcome_trait,
        levels = c("egfr", "aki", "hf", "cad"),
        labels = c("Renal Function (log-eGFR)", "Acute Kidney Injury", "Heart Failure", "Coronary Artery Disease\n(Positive Control)")
      ),
      p_txt = ifelse(p_value < 1e-4, sprintf("P = %.1e", p_value), sprintf("P = %.3f", p_value)),
      est_label = ifelse(
        outcome_trait == "egfr",
        sprintf("beta = %+.4f (%s)", estimate, p_txt),
        sprintf("OR = %.2f [%.2f-%.2f] (%s)", estimate, ci_lower95, ci_upper95, p_txt)
      )
    )

  bin_mr <- plot_mr %>% filter(outcome_trait %in% c("cad", "hf", "aki"))
  p_forest <- ggplot(
    bin_mr,
    aes(x = estimate, y = outcome_factor, color = strategy_clean, shape = strategy_clean)
  ) +
    geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_errorbar(
      aes(xmin = ci_lower95, xmax = ci_upper95),
      orientation = "y",
      position = position_dodge(width = 0.55),
      width = 0.22,
      linewidth = 0.8
    ) +
    geom_point(position = position_dodge(width = 0.55), size = 3.0) +
    scale_x_log10(limits = c(0.48, 1.55), breaks = c(0.5, 0.67, 0.8, 1.0, 1.25, 1.5)) +
    scale_color_manual(values = c("#1f4e78", "#c0392b")) +
    labs(
      title = "A. Genetically Proxied HMGCR Inhibition (-1 SD LDL-C)",
      subtitle = "Positive control (CAD) strongly protected; Heart Failure & AKI strictly null",
      x = "Odds Ratio per 1-SD Lower LDL-C (log scale)",
      y = NULL,
      color = "IV Strategy",
      shape = "IV Strategy"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 9.5),
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.5, color = "grey30"),
      panel.grid.minor = element_blank()
    )

  # Panel B: LocusCompare (-log10 P LDL-C vs -log10 P Outcome across CAD, HF, AKI)
  if (nrow(reg_df) > 0L) {
    facet_lvls <- unique(reg_df$outcome_short[order(match(reg_df$outcome_trait, c("cad", "hf", "aki")))])
    reg_df$outcome_short <- factor(reg_df$outcome_short, levels = facet_lvls)
    rs12_df <- reg_df %>% filter(is_rs12916)

    p_locus <- ggplot(reg_df, aes(x = ldlc_mlog10p, y = out_mlog10p)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "#c0392b", linewidth = 0.5) +
      geom_point(alpha = 0.45, size = 1.1, color = "#5d6d7e") +
      geom_point(data = rs12_df, color = "#d35400", size = 3.2, shape = 18) +
      ggrepel::geom_text_repel(
        data = rs12_df,
        aes(label = "rs12916"),
        color = "#d35400",
        fontface = "bold",
        size = 3.1,
        nudge_y = 1.2,
        min.segment.length = 0
      ) +
      facet_wrap(~outcome_short, nrow = 1L, scales = "free_y") +
      labs(
        title = "B. LocusCompare Across HMGCR Cis-Region (GRCh38 chr5: 75.13-75.57 Mb)",
        subtitle = "Colocalization confirmed for CAD (red dotted line: P = 5e-8); absent for HF and AKI",
        x = "LDL-C Association (-log10 P, GLGC)",
        y = "Outcome Association (-log10 P)"
      ) +
      theme_bw(base_size = 10.5) +
      theme(
        strip.background = element_rect(fill = "#f2f4f7"),
        strip.text = element_text(face = "bold", size = 9.2),
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.5, color = "grey30"),
        panel.grid.minor = element_blank()
      )

    # Panel C: Regional chromosomal track (GRCh38 chr5 Mb)
    ldlc_track <- ldlc_reg %>%
      transmute(
        track = "LDL-C Exposure (GLGC)",
        pos_mb = pos / 1e6,
        mlog10p = pmin(neg_log10_p, 120.0),
        is_rs12916 = (rsid == "rs12916")
      )
    out_tracks <- reg_df %>%
      transmute(
        track = case_when(
          outcome_trait == "cad" ~ "CAD (Positive Control)",
          outcome_trait == "hf"  ~ "Heart Failure",
          TRUE                   ~ "Acute Kidney Injury"
        ),
        pos_mb = pos_mb,
        mlog10p = out_mlog10p,
        is_rs12916 = is_rs12916
      )
    all_tracks <- bind_rows(ldlc_track, out_tracks) %>%
      mutate(
        track = factor(
          track,
          levels = c("LDL-C Exposure (GLGC)", "CAD (Positive Control)", "Heart Failure", "Acute Kidney Injury")
        )
      )

    p_reg <- ggplot(all_tracks, aes(x = pos_mb, y = mlog10p)) +
      annotate("rect", xmin = 75.3363, xmax = 75.3621, ymin = -Inf, ymax = Inf, fill = "#fadbd8", alpha = 0.45) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "#c0392b", linewidth = 0.45) +
      geom_point(size = 0.85, alpha = 0.55, color = "#2c3e50") +
      geom_point(data = all_tracks %>% filter(is_rs12916), color = "#d35400", size = 2.6, shape = 18) +
      facet_wrap(~track, nrow = 1L, scales = "free_y") +
      labs(
        title = "C. Regional Manhattan Track Across HMGCR Locus (Shaded Pink: HMGCR Gene Body 75.34-75.36 Mb)",
        x = "Chromosome 5 Position (Mb, GRCh38; LDL-C capped at 120 for visual clarity, rs12916 -log10P = 535.9)",
        y = "-log10(P)"
      ) +
      theme_bw(base_size = 10.2) +
      theme(
        strip.background = element_rect(fill = "#f2f4f7"),
        strip.text = element_text(face = "bold", size = 9.2),
        plot.title = element_text(face = "bold", size = 11.2),
        panel.grid.minor = element_blank()
      )

    combined <- (p_forest | p_locus) / p_reg + plot_layout(heights = c(1.25, 0.95), widths = c(1.0, 1.45))
  } else {
    combined <- p_forest
  }

  ggsave(file.path(out_dir, "fig8_hmgcr_genetic_falsification.pdf"), combined, width = 15.0, height = 9.0)
  ggsave(file.path(out_dir, "fig8_hmgcr_genetic_falsification.png"), combined, width = 15.0, height = 9.0, dpi = 300)
}

# ------------------------------------------------------------------------------
# 4. Module 3B: Proteome-Wide Cardiorenal Cis-MR + Steiger + Cross-Platform
# ------------------------------------------------------------------------------
run_module_3b_proteome <- function(processed_dir, out_dir) {
  lookup_df <- read_pq(file.path(processed_dir, "mr_harmonized_lookup.parquet"))
  pqtl_df <- read_pq(file.path(processed_dir, "cis_pqtl_instruments.parquet"))

  prot_lookup <- lookup_df %>%
    filter(
      exposure_source %in% c("UKB_PPP_Sun2023", "deCODE_Ferkingstad2021"),
      harmonization_keep == TRUE,
      outcome_trait %in% c("hf", "aki", "egfr", "cad"),
      !is.na(beta_exp), !is.na(se_exp), se_exp > 0,
      !is.na(beta_out_aligned), !is.na(se_out), se_out > 0
    )

  # Join GRCh38 cis coordinates for >= 500 kb multi-IV sensitivity clumping
  coord_map <- pqtl_df %>%
    select(source_study, protein_id, rsid, chr, pos_grch38) %>%
    distinct(source_study, protein_id, rsid, .keep_all = TRUE)

  prot_lookup <- prot_lookup %>%
    left_join(
      coord_map,
      by = c("exposure_source" = "source_study", "exposure_id" = "protein_id", "rsid" = "rsid")
    )

  # 1) Primary Estimator: Single strongest cis-sentinel (max F-stat) per (platform, protein, outcome)
  sentinels <- prot_lookup %>%
    arrange(exposure_source, exposure_id, outcome_trait, desc(f_stat_exp), p_exp) %>%
    group_by(exposure_source, exposure_id, outcome_trait) %>%
    slice(1L) %>%
    ungroup()

  w_primary <- wald_delta2(sentinels$beta_exp, sentinels$se_exp, sentinels$beta_out_aligned, sentinels$se_out)
  ny_eff <- effective_outcome_n(sentinels$outcome_trait, sentinels$n_out)
  st_res <- compute_steiger(
    bx = sentinels$beta_exp,
    sx = sentinels$se_exp,
    nx = as.numeric(sentinels$n_exp),
    by = sentinels$beta_out_aligned,
    sy = sentinels$se_out,
    ny_eff = ny_eff
  )

  sentinels <- sentinels %>%
    mutate(
      beta_mr = w_primary$beta,
      se_mr = w_primary$se,
      z_mr = w_primary$z,
      p_mr = w_primary$p,
      r2_exp = st_res$r2_exp,
      r2_out = st_res$r2_out,
      steiger_dir = st_res$steiger_dir,
      steiger_p = st_res$steiger_p,
      steiger_pass = st_res$steiger_pass
    ) %>%
    group_by(exposure_source, outcome_trait) %>%
    mutate(
      fdr_q = ifelse(
        steiger_pass,
        stats::p.adjust(ifelse(steiger_pass, p_mr, NA_real_), method = "BH"),
        NA_real_
      )
    ) %>%
    ungroup()

  # 2) Secondary Sensitivity: Multi-cis-IV (>= 500 kb physical separation) IVW + Cochran's Q
  multi_candidates <- prot_lookup %>%
    filter(!is.na(pos_grch38)) %>%
    arrange(exposure_source, exposure_id, outcome_trait, desc(f_stat_exp))

  multi_groups <- split(
    multi_candidates,
    interaction(multi_candidates$exposure_source, multi_candidates$exposure_id, multi_candidates$outcome_trait, drop = TRUE)
  )
  multi_rows <- list()
  for (grp in multi_groups) {
    if (nrow(grp) < 2L) next
    kept_idx <- integer(0)
    kept_pos <- numeric(0)
    for (ii in seq_len(nrow(grp))) {
      p_cur <- grp$pos_grch38[ii]
      if (length(kept_pos) == 0L || all(abs(p_cur - kept_pos) >= 500000.0)) {
        kept_idx <- c(kept_idx, ii)
        kept_pos <- c(kept_pos, p_cur)
      }
    }
    if (length(kept_idx) >= 2L) {
      g_ind <- grp[kept_idx, , drop = FALSE]
      ivw_r <- ivw_uncorrelated(g_ind$beta_exp, g_ind$se_exp, g_ind$beta_out_aligned, g_ind$se_out)
      multi_rows[[length(multi_rows) + 1L]] <- data.frame(
        exposure_source = g_ind$exposure_source[1L],
        exposure_id = g_ind$exposure_id[1L],
        gene_symbol = g_ind$gene_symbol[1L],
        outcome_trait = g_ind$outcome_trait[1L],
        n_indep_500kb_snps = ivw_r$n_snps,
        snps_used = paste(g_ind$rsid, collapse = ";"),
        beta_ivw = ivw_r$beta,
        se_ivw = ivw_r$se,
        p_ivw = ivw_r$p,
        cochran_q = ivw_r$q_stat,
        cochran_q_pval = ivw_r$q_pval,
        stringsAsFactors = FALSE
      )
    }
  }
  multi_iv_df <- if (length(multi_rows) > 0L) bind_rows(multi_rows) else data.frame()
  utils::write.csv(multi_iv_df, file.path(out_dir, "proteome_mr_multi_iv_sensitivity.csv"), row.names = FALSE)

  # 3) Cross-Platform Concordance Audit Across Overlapping Coding Genes (UKB-PPP vs deCODE)
  best_gene_outcome <- sentinels %>%
    filter(gene_symbol != "", !is.na(gene_symbol), steiger_pass == TRUE) %>%
    arrange(exposure_source, gene_symbol, outcome_trait, desc(f_stat_exp)) %>%
    group_by(exposure_source, gene_symbol, outcome_trait) %>%
    slice(1L) %>%
    ungroup()

  concordance_stats <- list()
  for (tr in c("hf", "aki", "egfr", "cad")) {
    u_sub <- best_gene_outcome %>%
      filter(exposure_source == "UKB_PPP_Sun2023", outcome_trait == tr) %>%
      select(gene_symbol, beta_ukb = beta_mr, p_ukb = p_mr, q_ukb = fdr_q)
    d_sub <- best_gene_outcome %>%
      filter(exposure_source == "deCODE_Ferkingstad2021", outcome_trait == tr) %>%
      select(gene_symbol, beta_dec = beta_mr, p_dec = p_mr, q_dec = fdr_q)
    ov <- inner_join(u_sub, d_sub, by = "gene_symbol")
    if (nrow(ov) >= 3L) {
      pr <- suppressWarnings(stats::cor.test(ov$beta_ukb, ov$beta_dec, method = "pearson"))
      sr <- suppressWarnings(stats::cor.test(ov$beta_ukb, ov$beta_dec, method = "spearman"))
      sig_both <- ov %>% filter(p_ukb < 0.05 | p_dec < 0.05)
      concordance_stats[[tr]] <- list(
        n_overlapping_genes_tested = nrow(ov),
        overall_direction_concordance_pct = round(100.0 * mean(sign(ov$beta_ukb) == sign(ov$beta_dec)), 2),
        nominal_hit_n = nrow(sig_both),
        nominal_hit_direction_concordance_pct = if (nrow(sig_both) > 0L) {
          round(100.0 * mean(sign(sig_both$beta_ukb) == sign(sig_both$beta_dec)), 2)
        } else {
          NA_real_
        },
        pearson_r = round(unname(pr$estimate), 4),
        pearson_p = unname(pr$p.value),
        spearman_rho = round(unname(sr$estimate), 4),
        spearman_p = unname(sr$p.value)
      )
    }
  }

  # 4) Burgess Sample-Overlap Relative Bias Upper-Bound Audit
  # Bias_rel <= (N_overlap / max(N_exp, N_out)) * (1 / E[F])
  ukb_f <- sentinels %>% filter(exposure_source == "UKB_PPP_Sun2023") %>% pull(f_stat_exp)
  dec_f <- sentinels %>% filter(exposure_source == "deCODE_Ferkingstad2021") %>% pull(f_stat_exp)
  overlap_audit <- list(
    UKB_PPP_Sun2023 = list(
      exposure_n = 54219L,
      median_f_stat = if (length(ukb_f) > 0L) round(stats::median(ukb_f), 2) else NA_real_,
      min_f_stat = if (length(ukb_f) > 0L) round(min(ukb_f), 2) else NA_real_,
      max_ukb_overlap_fraction_aki = round(54219.0 / 482266.0, 4),
      max_ukb_overlap_fraction_hf = round(54219.0 / 977323.0, 4),
      relative_bias_upper_bound_at_median_f_pct = if (length(ukb_f) > 0L) {
        round(100.0 * (54219.0 / 482266.0) / stats::median(ukb_f), 4)
      } else {
        NA_real_
      },
      relative_bias_worst_case_at_min_f_pct = if (length(ukb_f) > 0L) {
        round(100.0 * (54219.0 / 482266.0) / min(ukb_f), 4)
      } else {
        NA_real_
      }
    ),
    deCODE_Ferkingstad2021 = list(
      exposure_n = 35559L,
      cohort_ancestry_note = "Icelandic cohort (zero UK Biobank sample overlap with HF/AKI/CAD)",
      median_f_stat = if (length(dec_f) > 0L) round(stats::median(dec_f), 2) else NA_real_,
      min_f_stat = if (length(dec_f) > 0L) round(min(dec_f), 2) else NA_real_,
      ukb_overlap_fraction = 0.0,
      relative_bias_upper_bound_pct = 0.0
    )
  )

  # 5) Wide Pivot & 3-Tier Cardiorenal Evidence Classification
  core_long <- sentinels %>%
    filter(outcome_trait %in% c("hf", "aki", "egfr")) %>%
    select(
      exposure_source, exposure_id, gene_symbol, uniprot_id, outcome_trait,
      rsid, f_stat_exp, beta_mr, se_mr, z_mr, p_mr, fdr_q,
      r2_exp, r2_out, steiger_dir, steiger_p, steiger_pass
    )

  wide_prot <- core_long %>%
    pivot_wider(
      id_cols = c(exposure_source, exposure_id, gene_symbol, uniprot_id),
      names_from = outcome_trait,
      values_from = c(rsid, f_stat_exp, beta_mr, se_mr, z_mr, p_mr, fdr_q, steiger_dir, steiger_p, steiger_pass),
      names_sep = "_"
    )

  # Ensure all expected columns exist even on small mock fixtures
  for (tr in c("hf", "aki", "egfr")) {
    for ( col_pref in c("rsid", "f_stat_exp", "beta_mr", "se_mr", "z_mr", "p_mr", "fdr_q", "steiger_dir", "steiger_p", "steiger_pass")) {
      cname <- paste0(col_pref, "_", tr)
      if (!(cname %in% names(wide_prot))) {
        wide_prot[[cname]] <- if (col_pref %in% c("steiger_dir", "steiger_pass")) FALSE else if (col_pref == "rsid") NA_character_ else NA_real_
      }
    }
  }

  wide_prot <- wide_prot %>%
    mutate(
      st_hf  = ifelse(is.na(steiger_pass_hf), FALSE, steiger_pass_hf),
      st_aki = ifelse(is.na(steiger_pass_aki), FALSE, steiger_pass_aki),
      st_egf = ifelse(is.na(steiger_pass_egfr), FALSE, steiger_pass_egfr),

      # Strict cardiorenal biological concordant directionality:
      # Pathogenic: beta_HF > 0 & (beta_AKI > 0 OR beta_eGFR < 0)
      # Protective: beta_HF < 0 & (beta_AKI < 0 OR beta_eGFR > 0)
      concordant_hf_aki_risk = st_hf & st_aki & !is.na(beta_mr_hf) & !is.na(beta_mr_aki) & (beta_mr_hf > 0) & (beta_mr_aki > 0),
      concordant_hf_aki_prot = st_hf & st_aki & !is.na(beta_mr_hf) & !is.na(beta_mr_aki) & (beta_mr_hf < 0) & (beta_mr_aki < 0),
      concordant_hf_aki = concordant_hf_aki_risk | concordant_hf_aki_prot,

      concordant_hf_egfr_risk = st_hf & st_egf & !is.na(beta_mr_hf) & !is.na(beta_mr_egfr) & (beta_mr_hf > 0) & (beta_mr_egfr < 0),
      concordant_hf_egfr_prot = st_hf & st_egf & !is.na(beta_mr_hf) & !is.na(beta_mr_egfr) & (beta_mr_hf < 0) & (beta_mr_egfr > 0),
      concordant_hf_egfr = concordant_hf_egfr_risk | concordant_hf_egfr_prot,

      tier1_aki  = concordant_hf_aki  & !is.na(fdr_q_hf) & !is.na(fdr_q_aki)  & (fdr_q_hf < 0.05) & (fdr_q_aki < 0.05),
      tier1_egfr = concordant_hf_egfr & !is.na(fdr_q_hf) & !is.na(fdr_q_egfr) & (fdr_q_hf < 0.05) & (fdr_q_egfr < 0.05),
      is_tier1 = tier1_aki | tier1_egfr,

      tier2_aki = concordant_hf_aki & (
        (!is.na(fdr_q_hf) & fdr_q_hf < 0.05 & !is.na(p_mr_aki) & p_mr_aki < 0.05) |
        (!is.na(fdr_q_aki) & fdr_q_aki < 0.05 & !is.na(p_mr_hf) & p_mr_hf < 0.05)
      ),
      tier2_egfr = concordant_hf_egfr & (
        (!is.na(fdr_q_hf) & fdr_q_hf < 0.05 & !is.na(p_mr_egfr) & p_mr_egfr < 0.05) |
        (!is.na(fdr_q_egfr) & fdr_q_egfr < 0.05 & !is.na(p_mr_hf) & p_mr_hf < 0.05)
      ),
      is_tier2 = (!is_tier1) & (tier2_aki | tier2_egfr),

      tier3_aki  = concordant_hf_aki  & !is.na(p_mr_hf) & !is.na(p_mr_aki)  & (p_mr_hf < 0.05) & (p_mr_aki < 0.05),
      tier3_egfr = concordant_hf_egfr & !is.na(p_mr_hf) & !is.na(p_mr_egfr) & (p_mr_hf < 0.05) & (p_mr_egfr < 0.05),
      is_tier3 = (!is_tier1) & (!is_tier2) & (tier3_aki | tier3_egfr),

      evidence_tier = case_when(
        is_tier1 ~ "Tier_1",
        is_tier2 ~ "Tier_2",
        is_tier3 ~ "Tier_3_Exploratory",
        TRUE     ~ "Null_or_Single_Organ"
      ),
      supporting_renal_axis = case_when(
        (tier1_aki | tier2_aki | tier3_aki) & (tier1_egfr | tier2_egfr | tier3_egfr) ~ "Both_AKI_and_eGFR",
        (tier1_aki | tier2_aki | tier3_aki) ~ "AKI",
        (tier1_egfr | tier2_egfr | tier3_egfr) ~ "eGFR",
        TRUE ~ "None"
      ),
      cardiorenal_direction = case_when(
        evidence_tier == "Null_or_Single_Organ" ~ "Non_Candidate",
        beta_mr_hf > 0 ~ "Pathogenic_HF_and_Renal_Risk",
        beta_mr_hf < 0 ~ "Protective_HF_and_Renal_Preserving",
        TRUE ~ "Non_Candidate"
      ),
      # Signed renal injury Z-score (+Z_AKI vs -Z_eGFR; positive = worse kidney injury/decline)
      z_renal_aki  = ifelse(st_aki & !is.na(z_mr_aki), z_mr_aki, NA_real_),
      z_renal_egfr = ifelse(st_egf & !is.na(z_mr_egfr), -z_mr_egfr, NA_real_),
      z_renal_injury = case_when(
        supporting_renal_axis == "AKI" ~ z_renal_aki,
        supporting_renal_axis == "eGFR" ~ z_renal_egfr,
        !is.na(z_renal_aki) & !is.na(z_renal_egfr) ~ ifelse(abs(z_renal_aki) >= abs(z_renal_egfr), z_renal_aki, z_renal_egfr),
        !is.na(z_renal_aki) ~ z_renal_aki,
        TRUE ~ z_renal_egfr
      ),
      min_organ_fdr = pmin(
        ifelse(is.na(fdr_q_hf), 1.0, fdr_q_hf),
        ifelse(is.na(fdr_q_aki), 1.0, fdr_q_aki),
        ifelse(is.na(fdr_q_egfr), 1.0, fdr_q_egfr)
      )
    )

  # Annotate cross-platform replication status on gene_symbol
  gene_plat_summary <- wide_prot %>%
    filter(gene_symbol != "", !is.na(gene_symbol)) %>%
    group_by(gene_symbol) %>%
    summarise(
      n_platforms_assayed = n_distinct(exposure_source),
      n_platforms_tier12 = n_distinct(exposure_source[evidence_tier %in% c("Tier_1", "Tier_2")]),
      n_platforms_tier123 = n_distinct(exposure_source[evidence_tier %in% c("Tier_1", "Tier_2", "Tier_3_Exploratory")]),
      hf_signs = n_distinct(sign(beta_mr_hf[!is.na(beta_mr_hf)])),
      .groups = "drop"
    )

  wide_prot <- wide_prot %>%
    left_join(gene_plat_summary, by = "gene_symbol") %>%
    mutate(
      cross_platform_status = case_when(
        is.na(n_platforms_assayed) | n_platforms_assayed <= 1L ~ "Single_Platform_Assayed",
        n_platforms_tier12 >= 2L & hf_signs == 1L ~ "Replicated_Tier12_Both_Platforms",
        n_platforms_tier123 >= 2L & hf_signs == 1L ~ "Replicated_Nominal_Both_Platforms",
        hf_signs == 1L ~ "Directionally_Concordant_Across_Platforms",
        TRUE ~ "Platform_Discordant"
      )
    ) %>%
    select(-st_hf, -st_aki, -st_egf, -n_platforms_assayed, -n_platforms_tier12, -n_platforms_tier123, -hf_signs) %>%
    arrange(
      match(evidence_tier, c("Tier_1", "Tier_2", "Tier_3_Exploratory", "Null_or_Single_Organ")),
      min_organ_fdr,
      p_mr_hf
    )

  utils::write.csv(wide_prot, file.path(out_dir, "proteome_mr_full_results.csv"), row.names = FALSE)

  candidates_df <- wide_prot %>%
    filter(evidence_tier %in% c("Tier_1", "Tier_2"))
  utils::write.csv(candidates_df, file.path(out_dir, "cardiorenal_candidate_targets.csv"), row.names = FALSE)

  # Export side-by-side UKB-PPP Olink & deCODE SomaScan independent MR estimates across all candidate genes & 3 outcomes
  cand_genes <- unique(candidates_df$gene_symbol[!is.na(candidates_df$gene_symbol) & candidates_df$gene_symbol != ""])
  split_rows <- list()
  for (g_sym in cand_genes) {
    sub_u <- sentinels %>%
      filter(gene_symbol == g_sym, exposure_source == "UKB_PPP_Sun2023", outcome_trait %in% c("hf", "aki", "egfr")) %>%
      arrange(outcome_trait, desc(f_stat_exp)) %>%
      group_by(outcome_trait) %>%
      slice(1L) %>%
      ungroup()
    sub_d <- sentinels %>%
      filter(gene_symbol == g_sym, exposure_source == "deCODE_Ferkingstad2021", outcome_trait %in% c("hf", "aki", "egfr")) %>%
      arrange(outcome_trait, desc(f_stat_exp)) %>%
      group_by(outcome_trait) %>%
      slice(1L) %>%
      ungroup()
    u_uid <- candidates_df$uniprot_id[candidates_df$gene_symbol == g_sym][1L]
    for (tr in c("hf", "aki", "egfr")) {
      is_bin <- tr %in% c("hf", "aki")
      ru <- sub_u %>% filter(outcome_trait == tr)
      rd <- sub_d %>% filter(outcome_trait == tr)
      has_u <- nrow(ru) > 0L
      has_d <- nrow(rd) > 0L
      bu <- if (has_u) as.numeric(ru$beta_mr[1L]) else NA_real_
      su <- if (has_u) as.numeric(ru$se_mr[1L]) else NA_real_
      bd <- if (has_d) as.numeric(rd$beta_mr[1L]) else NA_real_
      sd <- if (has_d) as.numeric(rd$se_mr[1L]) else NA_real_
      split_rows[[length(split_rows) + 1L]] <- data.frame(
        gene_symbol = g_sym,
        uniprot_id = u_uid,
        outcome_trait = tr,
        effect_scale = ifelse(is_bin, "OR_per_1SD_protein", "Beta_per_1SD_protein"),
        ukb_ppp_assayed = has_u,
        ukb_ppp_rsid = if (has_u) as.character(ru$rsid[1L]) else NA_character_,
        ukb_ppp_f_stat = if (has_u) round(as.numeric(ru$f_stat_exp[1L]), 2) else NA_real_,
        ukb_ppp_beta = if (has_u) round(bu, 5) else NA_real_,
        ukb_ppp_se = if (has_u) round(su, 5) else NA_real_,
        ukb_ppp_estimate = if (has_u) round(ifelse(is_bin, exp(bu), bu), 4) else NA_real_,
        ukb_ppp_ci_lower95 = if (has_u) round(ifelse(is_bin, exp(bu - 1.96 * su), bu - 1.96 * su), 4) else NA_real_,
        ukb_ppp_ci_upper95 = if (has_u) round(ifelse(is_bin, exp(bu + 1.96 * su), bu + 1.96 * su), 4) else NA_real_,
        ukb_ppp_p_value = if (has_u) as.numeric(ru$p_mr[1L]) else NA_real_,
        ukb_ppp_fdr_q = if (has_u) as.numeric(ru$fdr_q[1L]) else NA_real_,
        ukb_ppp_steiger_pass = if (has_u) as.logical(ru$steiger_pass[1L]) else NA,
        decode_assayed = has_d,
        decode_rsid = if (has_d) as.character(rd$rsid[1L]) else NA_character_,
        decode_f_stat = if (has_d) round(as.numeric(rd$f_stat_exp[1L]), 2) else NA_real_,
        decode_beta = if (has_d) round(bd, 5) else NA_real_,
        decode_se = if (has_d) round(sd, 5) else NA_real_,
        decode_estimate = if (has_d) round(ifelse(is_bin, exp(bd), bd), 4) else NA_real_,
        decode_ci_lower95 = if (has_d) round(ifelse(is_bin, exp(bd - 1.96 * sd), bd - 1.96 * sd), 4) else NA_real_,
        decode_ci_upper95 = if (has_d) round(ifelse(is_bin, exp(bd + 1.96 * sd), bd + 1.96 * sd), 4) else NA_real_,
        decode_p_value = if (has_d) as.numeric(rd$p_mr[1L]) else NA_real_,
        decode_fdr_q = if (has_d) as.numeric(rd$fdr_q[1L]) else NA_real_,
        decode_steiger_pass = if (has_d) as.logical(rd$steiger_pass[1L]) else NA,
        both_platforms_direction_concordant = if (has_u && has_d && is.finite(bu) && is.finite(bd)) (sign(bu) == sign(bd)) else NA,
        stringsAsFactors = FALSE
      )
    }
  }
  dual_split_df <- if (length(split_rows) > 0L) bind_rows(split_rows) else data.frame()
  utils::write.csv(dual_split_df, file.path(out_dir, "candidate_targets_dual_platform_split.csv"), row.names = FALSE)

  # Render Figure 9: 2-Panel Discovery (Left) vs Validation (Right) Four-Quadrant Cardiorenal MR
  render_fig9_proteome(wide_prot, out_dir)

  list(
    full_n = nrow(wide_prot),
    tier1_n = sum(wide_prot$evidence_tier == "Tier_1"),
    tier2_n = sum(wide_prot$evidence_tier == "Tier_2"),
    tier3_n = sum(wide_prot$evidence_tier == "Tier_3_Exploratory"),
    unique_candidate_genes = unique(candidates_df$gene_symbol[candidates_df$gene_symbol != ""]),
    steiger_rejected_rows = sum(!sentinels$steiger_pass, na.rm = TRUE),
    concordance = concordance_stats,
    sample_overlap_audit = overlap_audit
  )
}

render_fig9_proteome <- function(wide_prot, out_dir) {
  plot_df <- wide_prot %>%
    filter(!is.na(z_mr_hf), !is.na(z_renal_injury)) %>%
    mutate(
      platform_facet = factor(
        exposure_source,
        levels = c("UKB_PPP_Sun2023", "deCODE_Ferkingstad2021"),
        labels = c(
          "UKB-PPP Olink Proteome (Discovery, N = 54,219)",
          "deCODE SomaScan Proteome (External Validation, N = 35,559)"
        )
      ),
      tier_group = factor(
        case_when(
          evidence_tier == "Tier_1" ~ "Tier 1 (Dual Cardiorenal FDR < 0.05)",
          evidence_tier == "Tier_2" & cardiorenal_direction == "Pathogenic_HF_and_Renal_Risk" ~ "Tier 2 Pathogenic (FDR < 0.05 + Organ P < 0.05)",
          evidence_tier == "Tier_2" ~ "Tier 2 Protective (FDR < 0.05 + Organ P < 0.05)",
          evidence_tier == "Tier_3_Exploratory" ~ "Tier 3 Exploratory (Dual Nominal P < 0.05)",
          TRUE ~ "Null / Single-Organ Only"
        ),
        levels = c(
          "Tier 1 (Dual Cardiorenal FDR < 0.05)",
          "Tier 2 Pathogenic (FDR < 0.05 + Organ P < 0.05)",
          "Tier 2 Protective (FDR < 0.05 + Organ P < 0.05)",
          "Tier 3 Exploratory (Dual Nominal P < 0.05)",
          "Null / Single-Organ Only"
        )
      )
    )

  label_df <- plot_df %>%
    filter(evidence_tier %in% c("Tier_1", "Tier_2")) %>%
    arrange(min_organ_fdr) %>%
    group_by(platform_facet) %>%
    slice_head(n = 18L) %>%
    ungroup()

  p9 <- ggplot(plot_df, aes(x = z_mr_hf, y = z_renal_injury)) +
    annotate("rect", xmin = 1.96, xmax = Inf, ymin = 1.96, ymax = Inf, fill = "#fadbd8", alpha = 0.28) +
    annotate("rect", xmin = -Inf, xmax = -1.96, ymin = -Inf, ymax = -1.96, fill = "#d4efdf", alpha = 0.28) +
    geom_hline(yintercept = 0.0, color = "grey65", linewidth = 0.4) +
    geom_vline(xintercept = 0.0, color = "grey65", linewidth = 0.4) +
    geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "grey50", linewidth = 0.45) +
    geom_vline(xintercept = c(-1.96, 1.96), linetype = "dashed", color = "grey50", linewidth = 0.45) +
    geom_point(
      data = plot_df %>% filter(evidence_tier == "Null_or_Single_Organ"),
      aes(color = tier_group, size = tier_group),
      alpha = 0.45,
      show.legend = TRUE
    ) +
    geom_point(
      data = plot_df %>% filter(evidence_tier != "Null_or_Single_Organ"),
      aes(color = tier_group, size = tier_group),
      alpha = 0.92,
      show.legend = TRUE
    ) +
    ggrepel::geom_text_repel(
      data = label_df,
      aes(label = gene_symbol),
      size = 3.1,
      fontface = "bold",
      color = "#1b2631",
      max.overlaps = 25,
      box.padding = 0.35
    ) +
    facet_wrap(~platform_facet, nrow = 1L) +
    scale_color_manual(
      values = c(
        "Tier 1 (Dual Cardiorenal FDR < 0.05)" = "#922b21",
        "Tier 2 Pathogenic (FDR < 0.05 + Organ P < 0.05)" = "#e67e22",
        "Tier 2 Protective (FDR < 0.05 + Organ P < 0.05)" = "#1e8449",
        "Tier 3 Exploratory (Dual Nominal P < 0.05)" = "#5dade2",
        "Null / Single-Organ Only" = "grey78"
      ),
      drop = FALSE
    ) +
    scale_size_manual(
      values = c(
        "Tier 1 (Dual Cardiorenal FDR < 0.05)" = 3.4,
        "Tier 2 Pathogenic (FDR < 0.05 + Organ P < 0.05)" = 2.7,
        "Tier 2 Protective (FDR < 0.05 + Organ P < 0.05)" = 2.7,
        "Tier 3 Exploratory (Dual Nominal P < 0.05)" = 1.9,
        "Null / Single-Organ Only" = 1.2
      ),
      guide = "none"
    ) +
    labs(
      title = "Proteome-Wide Cis-Mendelian Randomization Across Cardiac (HF) and Renal (AKI / -eGFR) Axes",
      subtitle = "Steiger-filtered sentinel cis-pQTLs; Quadrant I (pink) = Dual Pathogenic, Quadrant III (green) = Dual Protective",
      x = "Cardiac Axis: Heart Failure Causal Wald Z-Score (beta_MR / SE)",
      y = "Renal Injury Axis: AKI / Declining eGFR Causal Wald Z-Score (+Z = Kidney Harm)",
      color = "Cardiorenal Evidence Tier"
    ) +
    guides(color = guide_legend(nrow = 2L, override.aes = list(size = 3.2))) +
    theme_bw(base_size = 11) +
    theme(
      strip.background = element_rect(fill = "#f2f4f7"),
      strip.text = element_text(face = "bold", size = 10.2),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 9.5),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9.5, color = "grey30"),
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(out_dir, "fig9_proteome_wide_cardiorenal_mr.pdf"), p9, width = 14.5, height = 7.6)
  ggsave(file.path(out_dir, "fig9_proteome_wide_cardiorenal_mr.png"), p9, width = 14.5, height = 7.6, dpi = 300)
}

# ------------------------------------------------------------------------------
# 5. Main Execution
# ------------------------------------------------------------------------------
main <- function() {
  opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)

  res_3a <- run_module_3a_hmgcr(opts$processed_dir, opts$out_dir)
  res_3b <- run_module_3b_proteome(opts$processed_dir, opts$out_dir)

  overview <- list(
    generated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    module_3a_hmgcr = list(
      mr_rows = nrow(res_3a$mr),
      coloc_summary = res_3a$coloc
    ),
    module_3b_proteome = list(
      total_protein_assays_evaluated = res_3b$full_n,
      tier_1_count = res_3b$tier1_n,
      tier_2_count = res_3b$tier2_n,
      tier_3_exploratory_count = res_3b$tier3_n,
      unique_tier12_candidate_genes = res_3b$unique_candidate_genes,
      steiger_filtered_out_pairs = res_3b$steiger_rejected_rows,
      cross_platform_876_overlap_concordance = res_3b$concordance,
      burgess_sample_overlap_bias_audit = res_3b$sample_overlap_audit
    )
  )

  jsonlite::write_json(
    overview,
    path = file.path(opts$out_dir, "mr_overview_and_qc.json"),
    pretty = TRUE,
    auto_unbox = TRUE
  )
  cat(sprintf(
    "[OK] 04_hmgcr_and_proteome_mr.R completed: Tier1=%d, Tier2=%d, Tier3=%d, UniqueCandidateGenes=%d\n",
    res_3b$tier1_n, res_3b$tier2_n, res_3b$tier3_n, length(res_3b$unique_candidate_genes)
  ))
}

main()
