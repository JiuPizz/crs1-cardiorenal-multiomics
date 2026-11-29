#!/usr/bin/env Rscript
# ==============================================================================
# 05_stage3_coloc.R
# Stage 3: Regional Bayesian Colocalization (`coloc::coloc.abf`) Across
#          12 Tier-2 Cardiorenal Candidate Targets & 3 Cardiorenal Outcomes
#
# Methodological Locks:
# 1. Exact cross-build alignment via `rsid` + uppercase `A/C/G/T` alleles across
#    HF (GRCh38), AKI (GRCh38), and eGFR (GRCh37) within `tss_grch38 +/- 500 kb`,
#    resolving multi-sentinel discrepancies (such as `ABO`) on a unified SNP set.
# 2. Primary estimator: LD-free `coloc::coloc.abf` (`p1=1e-4, p2=1e-4, p12=1e-5`
#    plus conservative sensitivity `p12=5e-6`).
#    - Strong colocalization: `PP.H4 >= 0.80`
#    - Moderate support:      `0.50 <= PP.H4 < 0.80`
#    Strictly prohibits running `coloc.susie` without a genuine local LD matrix.
# 3. Explicitly stratifies `ABO` and `SH2B3` as `Known_Pleiotropic_Benchmark_Locus`
#    separately from `Specific_Candidate_Target` candidates in tables and plots.
# ==============================================================================

suppressPackageStartupMessages({
  library(coloc)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(jsonlite)
})

read_pq <- function(path) {
  if (requireNamespace("nanoparquet", quietly = TRUE)) {
    as.data.frame(nanoparquet::read_parquet(path))
  } else if (requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(path))
  } else {
    stop("Neither nanoparquet nor arrow is installed in .r-env", call. = FALSE)
  }
}

options(stringsAsFactors = FALSE, scipen = 999)

PLEIOTROPIC_BENCHMARKS <- c("ABO", "SH2B3")

OUTCOME_CASE_PROPORTIONS <- list(
  hf = 47309 / 977323,
  aki = 22916 / 482266,
  egfr = NA_real_
)

OUTCOME_LABELS <- c(
  hf = "Heart Failure",
  aki = "Acute Kidney Injury",
  egfr = "Renal Function (eGFR)"
)

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  cfg <- list(
    coloc_dir = "data/omics_processed/coloc_regions",
    candidates_csv = "outputs/omics/mr/cardiorenal_candidate_targets.csv",
    druggability_csv = "outputs/omics/mr/cardiorenal_targets_druggability.csv",
    manifest_json = "outputs/omics/omics_manifest.json",
    out_dir = "outputs/omics/coloc"
  )
  i <- 1L
  while (i <= length(args)) {
    key <- args[[i]]
    if (key == "--coloc-dir" && i < length(args)) {
      cfg$coloc_dir <- args[[i + 1L]]; i <- i + 2L
    } else if (key == "--candidates-csv" && i < length(args)) {
      cfg$candidates_csv <- args[[i + 1L]]; i <- i + 2L
    } else if (key == "--druggability-csv" && i < length(args)) {
      cfg$druggability_csv <- args[[i + 1L]]; i <- i + 2L
    } else if (key == "--manifest-json" && i < length(args)) {
      cfg$manifest_json <- args[[i + 1L]]; i <- i + 2L
    } else if (key == "--out-dir" && i < length(args)) {
      cfg$out_dir <- args[[i + 1L]]; i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  cfg
}

complement_nt <- function(x) {
  chartr("ACGT", "TGCA", toupper(x))
}

align_regional_snps <- function(df_exp, df_out) {
  m <- inner_join(
    df_exp %>%
      filter(grepl("^rs[0-9]+$", rsid), !is.na(beta), !is.na(se), se > 0) %>%
      arrange(desc(neg_log10_p)) %>%
      distinct(rsid, .keep_all = TRUE),
    df_out %>%
      filter(grepl("^rs[0-9]+$", rsid), !is.na(beta_out), !is.na(se_out), se_out > 0) %>%
      arrange(desc(neg_log10_p_out)) %>%
      distinct(rsid, .keep_all = TRUE),
    by = "rsid"
  )
  if (nrow(m) == 0L) return(m)

  ee <- toupper(m$ea)
  ne <- toupper(m$nea)
  eo <- toupper(m$ea_out)
  no <- toupper(m$nea_out)

  is_pal <- (ee == "A" & ne == "T") | (ee == "T" & ne == "A") |
    (ee == "C" & ne == "G") | (ee == "G" & ne == "C")
  exp_mid <- is.na(m$eaf) | (m$eaf >= 0.42 & m$eaf <= 0.58)
  out_mid <- is.na(m$eaf_out) | (m$eaf_out >= 0.42 & m$eaf_out <= 0.58)
  ambig_pal <- is_pal & (exp_mid | out_mid)

  same_dir <- (eo == ee & no == ne)
  flip_dir <- (eo == ne & no == ee)
  eo_c <- complement_nt(eo)
  no_c <- complement_nt(no)
  comp_same <- (!is_pal) & (eo_c == ee & no_c == ne)
  comp_flip <- (!is_pal) & (eo_c == ne & no_c == ee)

  keep <- (!ambig_pal) & (same_dir | flip_dir | comp_same | comp_flip)
  sign_mult <- ifelse(flip_dir | comp_flip, -1.0, 1.0)
  eaf_aligned <- ifelse(
    flip_dir | comp_flip,
    ifelse(is.na(m$eaf_out), NA_real_, 1.0 - m$eaf_out),
    m$eaf_out
  )

  m$beta_out_aligned <- m$beta_out * sign_mult
  m$eaf_out_aligned <- eaf_aligned
  m$keep_aligned <- keep
  m %>% filter(keep_aligned)
}

classify_coloc_evidence <- function(pph4, pph3, pph1) {
  if (is.na(pph4)) return("Unavailable_Portal_Gated")
  if (pph4 >= 0.80) return("Strong_Colocalization_H4_ge_0.80")
  if (pph4 >= 0.50) return("Moderate_Colocalization_H4_0.50_0.80")
  if (!is.na(pph3) && pph3 > 0.60) return("Distinct_Causal_Signals_H3_gt_0.60")
  if (!is.na(pph1) && pph1 >= 0.70) return("Protein_Signal_Only_Subthreshold_GWAS_H1")
  "Null_or_Inconclusive"
}

run_stage3_coloc <- function(cfg) {
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  cand_df <- if (file.exists(cfg$candidates_csv)) utils::read.csv(cfg$candidates_csv) else data.frame()
  drug_df <- if (file.exists(cfg$druggability_csv)) utils::read.csv(cfg$druggability_csv) else data.frame()

  manifest_s3 <- list()
  if (file.exists(cfg$manifest_json)) {
    mf <- jsonlite::fromJSON(cfg$manifest_json, simplifyVector = FALSE)
    if (!is.null(mf$stage3_coloc)) manifest_s3 <- mf$stage3_coloc
  }

  # Discover all `<GENE>_*_cis*kb.parquet` exposure slices in `coloc_dir`
  all_pqs <- list.files(cfg$coloc_dir, pattern = "_cis[0-9]+kb\\.parquet$", full.names = TRUE)
  exp_pqs <- all_pqs[!grepl("_outcomes_", basename(all_pqs))]

  target_genes <- if (nrow(cand_df) > 0L) unique(as.character(cand_df$gene_symbol)) else character(0)
  if (length(target_genes) == 0L && length(exp_pqs) > 0L) {
    target_genes <- unique(sub("_.*$", "", basename(exp_pqs)))
  }

  results_rows <- list()
  locus_tracks <- list()

  for (gene in target_genes) {
    gene_up <- toupper(gene)
    locus_cat <- if (gene_up %in% PLEIOTROPIC_BENCHMARKS) {
      "Known_Pleiotropic_Benchmark_Locus"
    } else {
      "Specific_Candidate_Target"
    }

    cand_sub <- if (nrow(cand_df) > 0L) cand_df %>% filter(toupper(gene_symbol) == gene_up) else data.frame()
    supp_axis <- if (nrow(cand_sub) > 0L && "supporting_renal_axis" %in% names(cand_sub)) {
      as.character(cand_sub$supporting_renal_axis[1L])
    } else {
      "eGFR"
    }
    cr_dir <- if (nrow(cand_sub) > 0L && "cardiorenal_direction" %in% names(cand_sub)) {
      as.character(cand_sub$cardiorenal_direction[1L])
    } else {
      "Unknown"
    }

    gene_exp_files <- exp_pqs[grepl(paste0("^", gene_up, "_"), basename(exp_pqs))]
    out_pq_file <- file.path(cfg$coloc_dir, paste0(gene_up, "_outcomes_hf_aki_egfr_cis500kb.parquet"))

    if (length(gene_exp_files) == 0L || !file.exists(out_pq_file)) {
      for (tr in c("hf", "aki", "egfr")) {
        results_rows[[length(results_rows) + 1L]] <- data.frame(
          gene_symbol = gene_up,
          locus_pleiotropy_category = locus_cat,
          cardiorenal_direction = cr_dir,
          supporting_renal_axis = supp_axis,
          coloc_exposure_source = "deCODE_Portal_Email_Token_Required",
          outcome_trait = tr,
          outcome_label = OUTCOME_LABELS[[tr]],
          region_grch38 = NA_character_,
          n_shared_snps = 0L,
          PP_H0 = NA_real_,
          PP_H1 = NA_real_,
          PP_H2 = NA_real_,
          PP_H3 = NA_real_,
          PP_H4 = NA_real_,
          PP_H4_sens_p12_5e6 = NA_real_,
          coloc_classification = "Unavailable_Portal_Gated",
          strong_coloc_H4_ge_080 = FALSE,
          moderate_coloc_H4_ge_050 = FALSE,
          requires_ld_susie_review_H3_gt_060 = FALSE,
          top_coloc_snp = NA_character_,
          top_snp_PP_H4 = NA_real_,
          min_p_exposure = NA_real_,
          min_p_outcome = NA_real_,
          stringsAsFactors = FALSE
        )
      }
      next
    }

    exp_file <- gene_exp_files[1L]
    exp_src <- sub(paste0("^", gene_up, "_(.*)_cis[0-9]+kb\\.parquet$"), "\\1", basename(exp_file))
    df_exp <- read_pq(exp_file)
    df_out_all <- read_pq(out_pq_file)

    reg_str <- sprintf("chr%s:%d-%d", df_exp$chr[1L], min(df_exp$pos, na.rm = TRUE), max(df_exp$pos, na.rm = TRUE))

    for (tr in c("hf", "aki", "egfr")) {
      df_out_tr <- df_out_all %>% filter(outcome_trait == tr)
      harm <- align_regional_snps(df_exp, df_out_tr)

      if (nrow(harm) < 15L) {
        results_rows[[length(results_rows) + 1L]] <- data.frame(
          gene_symbol = gene_up,
          locus_pleiotropy_category = locus_cat,
          cardiorenal_direction = cr_dir,
          supporting_renal_axis = supp_axis,
          coloc_exposure_source = exp_src,
          outcome_trait = tr,
          outcome_label = OUTCOME_LABELS[[tr]],
          region_grch38 = reg_str,
          n_shared_snps = nrow(harm),
          PP_H0 = NA_real_, PP_H1 = NA_real_, PP_H2 = NA_real_, PP_H3 = NA_real_, PP_H4 = NA_real_,
          PP_H4_sens_p12_5e6 = NA_real_,
          coloc_classification = "Insufficient_Regional_SNP_Overlap",
          strong_coloc_H4_ge_080 = FALSE,
          moderate_coloc_H4_ge_050 = FALSE,
          requires_ld_susie_review_H3_gt_060 = FALSE,
          top_coloc_snp = NA_character_,
          top_snp_PP_H4 = NA_real_,
          min_p_exposure = if (nrow(harm) > 0L) min(harm$p, na.rm = TRUE) else NA_real_,
          min_p_outcome = if (nrow(harm) > 0L) min(harm$p_out, na.rm = TRUE) else NA_real_,
          stringsAsFactors = FALSE
        )
        next
      }

      maf_exp <- pmin(harm$eaf, 1.0 - harm$eaf)
      maf_exp[is.na(maf_exp) | maf_exp <= 0 | maf_exp >= 0.5] <- 0.25
      maf_out <- pmin(harm$eaf_out_aligned, 1.0 - harm$eaf_out_aligned)
      maf_out[is.na(maf_out) | maf_out <= 0 | maf_out >= 0.5] <- maf_exp[is.na(maf_out) | maf_out <= 0 | maf_out >= 0.5]

      d1 <- list(
        snp = as.character(harm$rsid),
        beta = as.numeric(harm$beta),
        varbeta = as.numeric(harm$se)^2,
        N = as.numeric(harm$sample_size_n[1L]),
        MAF = as.numeric(maf_exp),
        type = "quant",
        sdY = 1.0
      )

      if (tr %in% c("hf", "aki")) {
        d2 <- list(
          snp = as.character(harm$rsid),
          beta = as.numeric(harm$beta_out_aligned),
          varbeta = as.numeric(harm$se_out)^2,
          N = as.numeric(harm$n_out[1L]),
          MAF = as.numeric(maf_out),
          type = "cc",
          s = OUTCOME_CASE_PROPORTIONS[[tr]]
        )
      } else {
        d2 <- list(
          snp = as.character(harm$rsid),
          beta = as.numeric(harm$beta_out_aligned),
          varbeta = as.numeric(harm$se_out)^2,
          N = as.numeric(harm$n_out[1L]),
          MAF = as.numeric(maf_out),
          type = "quant"
        )
      }

      c_primary <- suppressMessages(suppressWarnings(
        coloc::coloc.abf(dataset1 = d1, dataset2 = d2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)
      ))
      c_sens <- suppressMessages(suppressWarnings(
        coloc::coloc.abf(dataset1 = d1, dataset2 = d2, p1 = 1e-4, p2 = 1e-4, p12 = 5e-6)
      ))

      csum <- c_primary$summary
      pph0 <- as.numeric(csum[["PP.H0.abf"]])
      pph1 <- as.numeric(csum[["PP.H1.abf"]])
      pph2 <- as.numeric(csum[["PP.H2.abf"]])
      pph3 <- as.numeric(csum[["PP.H3.abf"]])
      pph4 <- as.numeric(csum[["PP.H4.abf"]])
      pph4_sens <- as.numeric(c_sens$summary[["PP.H4.abf"]])

      res_tbl <- c_primary$results
      top_idx <- which.max(res_tbl$SNP.PP.H4)
      lead_snp <- as.character(res_tbl$snp[top_idx])
      lead_pph4 <- as.numeric(res_tbl$SNP.PP.H4[top_idx])

      results_rows[[length(results_rows) + 1L]] <- data.frame(
        gene_symbol = gene_up,
        locus_pleiotropy_category = locus_cat,
        cardiorenal_direction = cr_dir,
        supporting_renal_axis = supp_axis,
        coloc_exposure_source = exp_src,
        outcome_trait = tr,
        outcome_label = OUTCOME_LABELS[[tr]],
        region_grch38 = reg_str,
        n_shared_snps = as.integer(csum[["nsnps"]]),
        PP_H0 = round(pph0, 6),
        PP_H1 = round(pph1, 6),
        PP_H2 = round(pph2, 6),
        PP_H3 = round(pph3, 6),
        PP_H4 = round(pph4, 6),
        PP_H4_sens_p12_5e6 = round(pph4_sens, 6),
        coloc_classification = classify_coloc_evidence(pph4, pph3, pph1),
        strong_coloc_H4_ge_080 = (pph4 >= 0.80),
        moderate_coloc_H4_ge_050 = (pph4 >= 0.50),
        requires_ld_susie_review_H3_gt_060 = (pph3 > 0.60),
        top_coloc_snp = lead_snp,
        top_snp_PP_H4 = round(lead_pph4, 6),
        min_p_exposure = min(harm$p, na.rm = TRUE),
        min_p_outcome = min(harm$p_out, na.rm = TRUE),
        stringsAsFactors = FALSE
      )

      locus_tracks[[length(locus_tracks) + 1L]] <- harm %>%
        transmute(
          gene_symbol = gene_up,
          locus_pleiotropy_category = locus_cat,
          outcome_trait = tr,
          outcome_label = OUTCOME_LABELS[[tr]],
          rsid = rsid,
          pos_mb = pos / 1e6,
          exp_mlog10p = pmin(neg_log10_p, 150.0),
          out_mlog10p = neg_log10_p_out,
          PP_H4 = pph4,
          PP_H3 = pph3,
          is_lead_coloc = (rsid == lead_snp)
        )
    }
  }

  coloc_df <- bind_rows(results_rows)
  utils::write.csv(coloc_df, file.path(cfg$out_dir, "stage3_coloc_results.csv"), row.names = FALSE)

  render_fig10_coloc(coloc_df, bind_rows(locus_tracks), cfg$out_dir)

  cat(sprintf(
    "[OK] 05_stage3_coloc.R completed: %d target-outcome pairs | Strong(H4>=0.80)=%d | Moderate(H4>=0.50)=%d\n",
    nrow(coloc_df),
    sum(coloc_df$strong_coloc_H4_ge_080, na.rm = TRUE),
    sum(coloc_df$moderate_coloc_H4_ge_050, na.rm = TRUE)
  ))
}

render_fig10_coloc <- function(coloc_df, tracks_df, out_dir) {
  plot_hm <- coloc_df %>%
    mutate(
      cat_facet = factor(
        locus_pleiotropy_category,
        levels = c("Specific_Candidate_Target", "Known_Pleiotropic_Benchmark_Locus"),
        labels = c("Specific Cardiorenal Targets", "Pleiotropic\nBenchmarks")
      ),
      outcome_f = factor(
        outcome_trait,
        levels = c("hf", "aki", "egfr"),
        labels = c("Heart Failure\n(HERMES)", "Acute Kidney Injury\n(GCST90018790)", "Renal Function\n(CKDGen eGFR)")
      ),
      cell_txt = case_when(
        is.na(PP_H4) ~ "Portal\nGated",
        PP_H4 >= 0.80 ~ sprintf("H4=%.2f**\n(H3=%.2f)", PP_H4, PP_H3),
        PP_H4 >= 0.50 ~ sprintf("H4=%.2f*\n(H3=%.2f)", PP_H4, PP_H3),
        TRUE ~ sprintf("H4=%.2f\n(H3=%.2f)", PP_H4, PP_H3)
      )
    )

  # Order genes within each facet by max PP_H4
  gene_ord <- plot_hm %>%
    group_by(gene_symbol) %>%
    summarise(m_h4 = ifelse(all(is.na(PP_H4)), -1.0, max(PP_H4, na.rm = TRUE)), .groups = "drop") %>%
    arrange(m_h4) %>%
    pull(gene_symbol)
  plot_hm$gene_f <- factor(plot_hm$gene_symbol, levels = gene_ord)

  p_heat <- ggplot(plot_hm, aes(x = outcome_f, y = gene_f, fill = PP_H4)) +
    geom_tile(color = "white", linewidth = 0.7) +
    geom_text(aes(label = cell_txt), size = 2.85, fontface = "bold", lineheight = 0.95, color = "#1b2631") +
    facet_grid(cat_facet ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      low = "#f4f6f7",
      mid = "#f9e79f",
      high = "#d35400",
      midpoint = 0.45,
      limits = c(0, 1),
      na.value = "#e5e7e9",
      name = "Posterior\nPP.H4"
    ) +
    labs(
      title = "A. Bayesian Colocalization (coloc.abf) Across Cardiorenal Targets",
      subtitle = "** Strong (PP.H4 >= 0.80) | * Moderate (PP.H4 >= 0.50); Pleiotropic benchmarks separated",
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      strip.background = element_rect(fill = "#ebedef"),
      strip.text.y = element_text(face = "bold", size = 8.8),
      axis.text.x = element_text(face = "bold", size = 9.2),
      axis.text.y = element_text(face = "bold", size = 9.5),
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.0, color = "grey30"),
      panel.grid = element_blank()
    )

  if (nrow(tracks_df) > 0L) {
    # Pick top 6 best gene-outcome LocusCompare panels (prioritizing Specific_Candidate_Target with highest PP.H4)
    best_pairs <- coloc_df %>%
      filter(!is.na(PP_H4)) %>%
      mutate(is_spec = ifelse(locus_pleiotropy_category == "Specific_Candidate_Target", 1L, 0L)) %>%
      arrange(desc(is_spec), desc(PP_H4), min_p_outcome) %>%
      group_by(gene_symbol) %>%
      slice(1L) %>%
      ungroup() %>%
      arrange(desc(is_spec), desc(PP_H4)) %>%
      slice_head(n = 6L)

    lc_sub <- tracks_df %>%
      inner_join(
        best_pairs %>% select(gene_symbol, outcome_trait, top_coloc_snp),
        by = c("gene_symbol", "outcome_trait")
      ) %>%
      mutate(
        panel_lbl = sprintf(
          "%s vs %s\nPP.H4 = %.1f%% (PP.H3 = %.1f%%)",
          gene_symbol,
          outcome_label,
          100.0 * PP_H4,
          100.0 * PP_H3
        )
      )

    # Preserve best_pairs ordering
    panel_levels <- unique(lc_sub$panel_lbl[order(match(lc_sub$gene_symbol, best_pairs$gene_symbol))])
    lc_sub$panel_lbl <- factor(lc_sub$panel_lbl, levels = panel_levels)
    lead_pts <- lc_sub %>% filter(is_lead_coloc)

    p_lc <- ggplot(lc_sub, aes(x = exp_mlog10p, y = out_mlog10p)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "#c0392b", linewidth = 0.45) +
      geom_point(alpha = 0.48, size = 1.15, color = "#34495e") +
      geom_point(data = lead_pts, color = "#d35400", size = 3.0, shape = 18) +
      ggrepel::geom_label_repel(
        data = lead_pts,
        aes(label = rsid),
        color = "#b03a2e",
        fill = scales::alpha("white", 0.86),
        label.size = 0.15,
        fontface = "bold",
        size = 2.85,
        min.segment.length = 0,
        box.padding = 0.35,
        max.overlaps = Inf
      ) +
      scale_x_continuous(expand = expansion(mult = c(0.04, 0.09))) +
      scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
      facet_wrap(~panel_lbl, ncol = 2L, scales = "free") +
      labs(
        title = "B. Regional LocusCompare Within TSS +/- 500 kb Cis-Windows",
        subtitle = "Shared variant signal between plasma protein pQTL (-log10 P, capped at 150) and primary cardiorenal outcome",
        x = "Plasma Protein Cis-pQTL (-log10 P)",
        y = "Cardiorenal GWAS Outcome (-log10 P)"
      ) +
      theme_bw(base_size = 10.2) +
      theme(
        strip.background = element_rect(fill = "#f2f4f7"),
        strip.text = element_text(face = "bold", size = 8.6, lineheight = 1.05),
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.0, color = "grey30"),
        panel.grid.minor = element_blank()
      )

    combined <- p_heat | p_lc + plot_layout(widths = c(1.05, 1.45))
    combined <- p_heat + p_lc + plot_layout(widths = c(1.05, 1.45))
  } else {
    combined <- p_heat
  }

  ggsave(file.path(out_dir, "fig10_stage3_locuscompare_coloc.pdf"), combined, width = 15.5, height = 8.8)
  ggsave(file.path(out_dir, "fig10_stage3_locuscompare_coloc.png"), combined, width = 15.5, height = 8.8, dpi = 300)
}

cfg <- parse_args()
run_stage3_coloc(cfg)
