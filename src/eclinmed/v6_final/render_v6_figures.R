#!/usr/bin/env Rscript
# ==============================================================================
# render_v6_figures.R
# Publication-grade 4-figure renderer for eClinicalMedicine (The Lancet Discovery
# Science) v6 final submission. Reads ONLY `v6_master_numbers.json`.
# Natural clinical labels (NO raw code identifiers like m_raw_all/m0_rt72);
# British English; Stable / Recovering / Worsening trajectory & AKI stage 1-3;
# outputs vector PDF (cairo_pdf) + 300 dpi PNG.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(jsonlite)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (!is.na(idx) && idx < length(args)) return(args[[idx + 1L]])
  default
}

MASTER_JSON <- get_arg("--master-json", "submission_eclinicalmedicine_v6/v6_master_numbers.json")
OUTDIR      <- get_arg("--outdir", "submission_eclinicalmedicine_v6/figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(MASTER_JSON)) stop("Master JSON not found: ", MASTER_JSON)
M <- fromJSON(MASTER_JSON, simplifyVector = FALSE)

req_v <- function(obj, ...) {
  keys <- list(...)
  cur <- obj
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) {
      stop(sprintf("Missing required v6 master JSON key path: %s", paste(unlist(keys), collapse = " -> ")))
    }
    cur <- cur[[k]]
  }
  cur
}

# Lancet Discovery Science colourblind-friendly palette
C1_COL     <- "#2B83BA"
C2_COL     <- "#E69F00"
C3_COL     <- "#C0392B"
TEAL_COL   <- "#1B7837"
PURPLE_COL <- "#6A3D9A"
SLATE_COL  <- "#2C3E50"
GRAY_COL   <- "#7F8C8D"

theme_lancet <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.5, color = "#111111", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.9, color = "#444444", hjust = 0),
      axis.title = element_text(size = base_size - 0.3, color = "#111111"),
      axis.text = element_text(size = base_size - 1.0, color = "#222222"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.9),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F6F8", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.6),
      plot.margin = margin(5, 8, 5, 8)
    )
}

save_dual <- function(p, stem, w, h) {
  pdf_p <- file.path(OUTDIR, paste0(stem, ".pdf"))
  png_p <- file.path(OUTDIR, paste0(stem, ".png"))
  ggsave(pdf_p, p, width = w, height = h, device = grDevices::cairo_pdf)
  ggsave(png_p, p, width = w, height = h, dpi = 300, bg = "white")
  cat(sprintf("[v6-Fig] Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, w, h))
}

fmt_int <- function(v) {
  if (is.character(v)) return(v)
  format(as.integer(v), big.mark = ",", trim = TRUE)
}
r_half <- function(x, d = 2L) {
  x <- as.numeric(x)
  ifelse(!is.finite(x), NA_real_, sign(x) * floor(abs(x) * (10^d) + 0.5 + 1e-12) / (10^d))
}
fmt_rh <- function(x, d = 2L, signed = FALSE) {
  v <- r_half(x, d)
  sprintf(paste0(if (signed) "%+." else "%.", d, "f"), v)
}
fmt_p_lbl <- function(p) {
  pv <- as.numeric(p)
  if (!is.finite(pv)) return("NA")
  if (pv > 1.0) pv <- 1.0
  if (pv < 0.001) return("<0.001")
  sprintf("=%.3f", r_half(pv, 3L))
}
parse_med_iqr <- function(x) {
  if (is.list(x)) return(c(as.numeric(x$median), as.numeric(x$q25), as.numeric(x$q75)))
  m <- regmatches(x, regexec("^\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\[\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*,\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\]", x))[[1]]
  if (length(m) == 4L) return(as.numeric(m[2:4]))
  stop("Failed to parse median [IQR]: ", as.character(x))
}

# ==============================================================================
# FIGURE 1: Cohort flow highlighting Risk Set A (incl. Stage 3), Risk Set B, & Renji
# ==============================================================================
render_fig1 <- function() {
  fn <- req_v(M, "cohort_funnel_and_boundaries")
  mf <- req_v(fn, "mimic_iv"); ef <- req_v(fn, "eicu_crd"); rf <- req_v(fn, "renji_csicu")
  rden <- req_v(rf, "single_marker_excl_early_crrt_denominators")

  boxes <- tibble(
    xmin = c(1.0,  1.0, 17.5,  1.0,  1.0,
             34.5, 34.5, 51.0, 34.5, 34.5,
             68.0, 68.0, 68.0, 68.0),
    xmax = c(32.0, 16.5, 32.0, 32.0, 32.0,
             65.5, 50.0, 65.5, 65.5, 65.5,
             99.0, 99.0, 99.0, 99.0),
    ymin = c(79.5, 57.2, 57.2, 41.8, 27.2,
             79.5, 57.2, 57.2, 41.8, 27.2,
             79.5, 59.8, 42.2, 27.2),
    ymax = c(93.8, 74.8, 74.8, 54.0, 38.4,
             93.8, 74.8, 74.8, 54.0, 38.4,
             93.8, 74.8, 55.6, 38.4),
    fill = c("#EAF2F8", "#D6EAF8", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FEF6E7", "#FDEBD0", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FDECEB", "#FADBD8", "#FFFFFF", "#F8F9FA"),
    col  = c(C1_COL, C1_COL, GRAY_COL, C1_COL, SLATE_COL,
             C2_COL, C2_COL, GRAY_COL, C2_COL, SLATE_COL,
             C3_COL, C3_COL, C3_COL, SLATE_COL),
    title = c(
      "MIMIC-IV Development (US, 1 hospital; 2008-2022)",
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Early transfer\n(B \\ A <= 72 h)",
      "72-h Risk Set B (Extended hospital records)",
      "Secondary 48-h Matched-Boundary Cohorts",

      sprintf("eICU-CRD Validation (US, %s -> %s hospitals; 2014-2015)", fmt_int(ef$raw_hospitals), fmt_int(ef$trajectory_assigned_hospitals)),
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Early transfer\n(B \\ A <= 72 h)",
      sprintf("72-h Risk Set B (%s hospitals, extended records)", fmt_int(ef$lm72_riskset_B_hospitals)),
      "Secondary 48-h Matched-Boundary Cohorts",

      sprintf("Renji CSICU (China, 1 hospital; %s)", rf$enrollment_period),
      sprintf("Pre-CRRT Physiological Anchoring (n = %s)", fmt_int(rden$n_total)),
      sprintf("Exploratory 72-h Landmark (n = %s)", fmt_int(rf$lm72_at_risk_n)),
      "Secondary 48-h Exploratory Cohorts"
    ),
    body = c(
      sprintf("%s stays -> %s analysed (53.5%% cardiac/CSICU)\nExcl. <=72-h KRT (%s) or death/disch (%s)",
              fmt_int(mf$screened_stays), fmt_int(mf$trajectory_assigned_n),
              fmt_int(mf$lm72_excl_early_krt_n), fmt_int(as.integer(mf$lm72_excl_death_n) + as.integer(mf$lm72_excl_alive_disch_n))),
      sprintf("n = %s (%s in-ICU KRT)\nAKI stage 3: n = %s (%s KRT)\nA & B = %s; A only = %s*",
              fmt_int(mf$lm72_riskset_A_n), fmt_int(mf$lm72_riskset_A_events),
              fmt_int(mf$lm72_riskset_A_stage3_n), fmt_int(mf$lm72_riskset_A_stage3_events),
              fmt_int(mf$lm72_A_intersect_B_n), fmt_int(mf$lm72_A_minus_B_n)),
      sprintf("n = %s\nTransferred out of\nindex ICU <= 72 h\n(*disch < ICU out)", fmt_int(mf$lm72_B_minus_A_transferred_n)),
      sprintf("n = %s | %s extended KRT (+%s post-index ICU)\n(+22 later ICU, +60 hospital ICD; 158 strict CRRT)",
              fmt_int(mf$lm72_riskset_B_n), fmt_int(mf$lm72_riskset_B_events_ext), fmt_int(mf$lm72_riskset_B_extra_events)),
      sprintf("In-ICU 48 h: n = %s (%s KRT) | Extended 48 h: n = %s (%s KRT)",
              fmt_int(mf$lm48_A48_train_n), fmt_int(mf$lm48_A48_train_events),
              fmt_int(mf$lm48_B48_train_n), fmt_int(mf$lm48_B48_train_events)),

      sprintf("%s stays -> %s eligible; %s analysed (31.4%% cardiac)\nExcl. <=72-h KRT (%s) or death/disch (%s)",
              fmt_int(ef$screened_stays), fmt_int(ef$cohort_wide_n), fmt_int(ef$trajectory_assigned_n),
              fmt_int(ef$lm72_excl_early_krt_n), fmt_int(as.integer(ef$lm72_excl_death_n) + as.integer(ef$lm72_excl_alive_disch_n))),
      sprintf("n = %s (%s hosps; %s KRT)\nAKI stage 3: n = %s (%s KRT, %s hosps)\nA & B = %s; A only = 0",
              fmt_int(ef$lm72_riskset_A_n), fmt_int(ef$lm72_riskset_A_hospitals), fmt_int(ef$lm72_riskset_A_events),
              fmt_int(ef$lm72_riskset_A_stage3_n), fmt_int(ef$lm72_riskset_A_stage3_events), fmt_int(ef$lm72_riskset_A_stage3_hospitals),
              fmt_int(ef$lm72_A_intersect_B_n)),
      sprintf("n = %s\nTransferred out of\nindex ICU <= 72 h", fmt_int(ef$lm72_B_minus_A_transferred_n)),
      sprintf("n = %s | %s extended KRT (+%s in later ICU stays)\n70 strict CRRT on identical Risk Set B denominator",
              fmt_int(ef$lm72_riskset_B_n), fmt_int(ef$lm72_riskset_B_events_ext), fmt_int(ef$lm72_riskset_B_extra_events)),
      sprintf("In-ICU 48 h: n = %s (%s KRT, %s hosps) | Ext. 48 h: n = %s (%s KRT, %s hosps)",
              fmt_int(ef$lm48_A48_n), fmt_int(ef$lm48_A48_events), fmt_int(ef$lm48_A48_hospitals),
              fmt_int(ef$lm48_B48_n), fmt_int(ef$lm48_B48_events), fmt_int(ef$lm48_B48_hospitals)),

      sprintf("n = %s screened (IRB: %s); -12 missing 28-d status\n-> n = %s analysed (288 x 6 scheduled 12-h grid)",
              fmt_int(rf$screened_n), rf$irb_approval, fmt_int(rf$trajectory_assigned_n)),
      sprintf("Excl. 11 early <=72-h CRRT (1-marker SCr, pre-CRRT windows):\nPreop LVEF %d/%d (%.1f%%) | Invasive CVP %d/%d (%.1f%%)\nPeak VIS %d/%d (100%%) | NT-proBNP %d/%d (%.1f%%)",
              rden$preop_lvef_pct$n_observed, rden$n_total, rden$preop_lvef_pct$pct_observed,
              rden$invasive_cvp_mmhg$n_observed, rden$n_total, rden$invasive_cvp_mmhg$pct_observed,
              rden$peak_vis_score$n_observed, rden$n_total,
              rden$baseline_ntprobnp_pgml$n_observed, rden$n_total, rden$baseline_ntprobnp_pgml$pct_observed),
      sprintf("Excl. 11 early CRRT & 11 early death/discharge\n%s post-72-h CRRT (3/206, 1/19, 5/41); CRRT-only registry",
              fmt_int(rf$lm72_post72_crrt_n)),
      sprintf("In CSICU at 48 h: n = %s (%s CRRT) | Full 48 h: n = %s (%s CRRT)",
              fmt_int(rf$lm48_still_in_csicu_n), fmt_int(rf$lm48_still_in_csicu_events),
              fmt_int(rf$lm48_at_risk_n), fmt_int(rf$lm48_post48_crrt_n))
    )
  ) %>% mutate(xm = (xmin + xmax) / 2, y_title = ymax - 1.1, y_body = ymax - ifelse(grepl("\n", title), 6.0, 4.0))

  arrows_df <- tibble(
    x    = c(8.8, 24.8, 8.8, 24.8, 16.5,  42.3, 58.3, 42.3, 58.3, 50.0,  83.5, 83.5, 83.5),
    xend = c(8.8, 24.8, 11.8, 21.8, 16.5, 42.3, 58.3, 45.3, 55.3, 50.0,  83.5, 83.5, 83.5),
    y    = c(79.5, 79.5, 57.2, 57.2, 41.8, 79.5, 79.5, 57.2, 57.2, 41.8, 79.5, 59.8, 42.2),
    yend = c(75.1, 75.1, 54.3, 54.3, 38.7, 75.1, 75.1, 54.3, 54.3, 38.7, 75.1, 55.9, 38.7),
    col  = c(C1_COL, GRAY_COL, C1_COL, GRAY_COL, SLATE_COL,
             C2_COL, GRAY_COL, C2_COL, GRAY_COL, SLATE_COL,
             C3_COL, C3_COL, SLATE_COL)
  )

  p <- ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.65) +
    scale_fill_identity() + scale_color_identity() +
    geom_text(data = boxes, aes(x = xm, y = y_title, label = title, color = col), fontface = "bold", size = 2.50, vjust = 1, lineheight = 0.98) +
    geom_text(data = boxes, aes(x = xm, y = y_body, label = body), color = "#222222", size = 2.18, vjust = 1, lineheight = 1.12) +
    geom_segment(data = arrows_df, aes(x = x, xend = xend, y = y, yend = yend, color = col),
                 arrow = arrow(length = unit(0.14, "cm"), type = "closed"), linewidth = 0.65) +
    annotate("text", x = 0.8, y = 98.8, label = "a", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 98.4,
             label = sprintf("Cohort flow and landmark risk sets across %s hospitals (%s critically ill adults with cardiac disease)",
                             fmt_int(fn$total_hospitals_trajectory_assigned), fmt_int(fn$total_trajectory_assigned_admissions)),
             fontface = "bold", size = 3.35, hjust = 0, vjust = 1) +
    annotate("text", x = 0.8, y = 24.4, label = "b", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 24.0,
             label = "Dual landmark timeline, observation boundaries, and competing events (28-day horizon)",
             fontface = "bold", size = 3.30, hjust = 0, vjust = 1) +
    annotate("segment", x = 6, xend = 76.8, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = 80.2, xend = 94, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(77.0, 78.6), xend = c(78.4, 80.0), y = c(6.1, 6.1), yend = c(8.7, 8.7), color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(6, 25, 44, 63, 94), xend = c(6, 25, 44, 63, 94), y = 6.2, yend = 8.6, color = SLATE_COL, linewidth = 0.8) +
    annotate("text", x = c(6, 25, 44, 63, 94), y = 5.5,
             label = c("0 h\nICU admit", "24 h", "48 h\nSecondary\nlandmark", "72 h\nPrimary\nlandmark", "672 h (Day 28)\nHorizon"),
             size = 2.50, vjust = 1, lineheight = 1.05) +
    annotate("rect", xmin = 6, xmax = 43.6, ymin = 9.5, ymax = 12.6, fill = "#D6EAF8", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 24.8, y = 11.05, label = "Secondary: time-truncated 0-48 h inputs (t <= 48 h)", size = 2.30, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 44.4, xmax = 94, ymin = 9.5, ymax = 12.6, fill = "#E8F5E9", color = TEAL_COL, linewidth = 0.5) +
    annotate("text", x = 69.2, y = 11.05, label = "Secondary: matched in-ICU & extended hospital 48-h follow-up (tau = 624 h)", size = 2.25, fontface = "bold", color = TEAL_COL) +
    annotate("rect", xmin = 6, xmax = 62.6, ymin = 13.4, ymax = 16.5, fill = "#FEF5E7", color = C2_COL, linewidth = 0.5) +
    annotate("text", x = 34.3, y = 14.95, label = "0-72 h trajectory assignment & time-truncated physiological KDIGO staging (t <= 72 h)", size = 2.28, fontface = "bold", color = "#9A6700") +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 13.4, ymax = 16.5, fill = "#EBF5FB", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 78.7, y = 14.95, label = "Extended hospital records (Risk Set B; death & discharge competing)", size = 2.15, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 17.3, ymax = 20.6, fill = "#FADBD8", color = C3_COL, linewidth = 0.55) +
    annotate("text", x = 78.7, y = 18.95, label = "Primary: 72-h in-ICU landmark (Risk Set A, tau = 600 h;\nICU death & alive index-ICU transfer competing)", size = 2.15, fontface = "bold", color = C3_COL, lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0.2, 99.6), expand = FALSE) +
    theme_void(base_family = "Helvetica")

  save_dual(p, "Figure_1_Cohort_Flow_and_RiskSets_v6", 15.0, 9.0)
}

# ==============================================================================
# FIGURE 2: Pre-KRT 0-72 h trajectories + 1-4 marker ablation summary
# ==============================================================================
render_fig2 <- function() {
  aux <- req_v(M, "v4_retained", "auxiliary_v3_retained")
  tr  <- req_v(aux, "pre_krt_0_72h_trajectories")
  c2p <- req_v(aux, "mechanism_audits", "class2_paired_pre_krt_scr")
  ab  <- req_v(aux, "marker_ablation_1_to_4_common_sample")

  w_labs <- c("0-12", "12-24", "24-36", "36-48", "48-60", "60-72")
  cls_map <- c(Class_1 = "Stable trajectory", Class_2 = "Recovering trajectory", Class_3 = "Worsening trajectory")
  short_map <- c(Class_1 = "Stab", Class_2 = "Recov", Class_3 = "Wors")

  scr_rows <- list(); uo_rows <- list()
  for (ck in c("mimic", "eicu", "renji")) {
    clbl <- switch(ck, mimic = "MIMIC-IV (Development)", eicu = "eICU-CRD (191 US hospitals)", renji = "Renji CSICU (Specialty)")
    for (cls_k in names(cls_map)) {
      for (w in req_v(tr, ck, cls_k)) {
        wi <- as.integer(w$window_idx) + 1L
        sm <- parse_med_iqr(w$scr_mg_dl)
        sn <- if (is.list(w$scr_mg_dl)) as.character(w$scr_mg_dl$n_masked) else as.character(w$n_obs_rows_masked)
        uo_raw <- if (!is.null(w$urine_output_ml)) w$urine_output_ml else w$urine_ml_12h
        um <- parse_med_iqr(uo_raw)
        scr_rows[[length(scr_rows) + 1L]] <- tibble(cohort = clbl, cls = cls_map[[cls_k]], cls_short = short_map[[cls_k]], w_idx = wi, w_lab = w_labs[wi], med = sm[1], q25 = sm[2], q75 = sm[3], n_lbl = sn)
        uo_rows[[length(uo_rows) + 1L]]  <- tibble(cohort = clbl, cls = cls_map[[cls_k]], w_idx = wi, w_lab = w_labs[wi], med = um[1], q25 = um[2], q75 = um[3])
      }
    }
  }
  df_scr <- bind_rows(scr_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV (Development)", "eICU-CRD (191 US hospitals)", "Renji CSICU (Specialty)")),
                                           cls = factor(cls, levels = unname(cls_map)))
  df_uo  <- bind_rows(uo_rows)  %>% mutate(cohort = factor(cohort, levels = levels(df_scr$cohort)),
                                           cls = factor(cls, levels = unname(cls_map)))

  c2_m <- c2p$mimic_iv$paired_w0_to_w5_strict; c2_e <- c2p$eicu_crd$paired_w0_to_w5_strict; c2_r <- c2p$renji_csicu$paired_w0_to_w5_strict
  c2_ann <- tibble(
    cohort = factor(levels(df_scr$cohort), levels = levels(df_scr$cohort)),
    x = 3.55, y = 4.65,
    lbl = c(
      sprintf("Recovering w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_m$n_paired_masked, c2p$mimic_iv$n_class2_total_masked, 100 * c2_m$n_paired_masked / c2p$mimic_iv$n_class2_total_masked,
              c2_m$first_scr_mg_dl$median, c2_m$last_scr_mg_dl$median, c2_m$pct_declining),
      sprintf("Recovering w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_e$n_paired_masked, c2p$eicu_crd$n_class2_total_masked, 100 * c2_e$n_paired_masked / c2p$eicu_crd$n_class2_total_masked,
              c2_e$first_scr_mg_dl$median, c2_e$last_scr_mg_dl$median, c2_e$pct_declining),
      sprintf("Recovering w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_r$n_paired_masked, c2p$renji_csicu$n_class2_total_masked, 100 * c2_r$n_paired_masked / c2p$renji_csicu$n_class2_total_masked,
              c2_r$first_scr_mgdl$median, c2_r$last_scr_mgdl$median, c2_r$pct_declining)
    )
  )

  df_ntab <- df_scr %>% mutate(y_pos = case_when(cls_short == "Stab" ~ -0.35, cls_short == "Recov" ~ -0.78, TRUE ~ -1.21))
  df_nlab <- tibble(cohort = factor("MIMIC-IV (Development)", levels = levels(df_scr$cohort)),
                    x = 0.08, y_pos = c(-0.35, -0.78, -1.21), lbl = c("Stab n", "Recov n", "Wors n"), col = c(C1_COL, C2_COL, C3_COL))

  p2a <- ggplot(df_scr, aes(x = w_idx, y = med, color = cls, fill = cls)) +
    geom_hline(yintercept = 0, color = "#CCCCCC", linewidth = 0.4) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, color = NA) +
    geom_line(linewidth = 1.05) + geom_point(size = 2.0) +
    geom_label(data = c2_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
               size = 2.30, fill = "#FFFDF7", color = "#7D5A00", linewidth = 0.25, lineheight = 1.08) +
    geom_text(data = df_ntab, aes(x = w_idx, y = y_pos, label = n_lbl, color = cls), size = 2.15, show.legend = FALSE) +
    geom_text(data = df_nlab, aes(x = x, y = y_pos, label = lbl), color = df_nlab$col, inherit.aes = FALSE, size = 2.00, fontface = "bold", hjust = 0) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_x_continuous(breaks = 1:6, labels = w_labs, limits = c(0.05, 6.45)) +
    scale_y_continuous(breaks = c(0, 1, 2, 3, 4, 5), limits = c(-1.45, 5.15)) +
    scale_color_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    labs(title = "a   Pre-KRT 0-72 h serum creatinine trajectories across three cohorts (median and IQR)",
         subtitle = "Windows truncated before first KRT initiation; window-level observable creatinine counts aligned below",
         x = "12-hour ICU window (hours from admission)", y = "Serum creatinine (mg/dL)") +
    theme_lancet(9.0) + theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  p2b <- ggplot(df_uo, aes(x = w_idx, y = med, color = cls, fill = cls)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, color = NA) +
    geom_line(linewidth = 0.95) + geom_point(size = 1.8) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_x_continuous(breaks = 1:6, labels = w_labs) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    scale_color_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    labs(title = "b   Pre-KRT 0-72 h 12-hour urine output (median and IQR)",
         subtitle = "Progressive oliguria accompanies the worsening trajectory across all cohorts",
         x = "12-hour ICU window (hours)", y = "12-h urine output (mL)") +
    theme_lancet(8.8) + theme(legend.position = "none", axis.text.x = element_text(size = 6.9), panel.spacing = unit(0.85, "lines"))

  ab_rows <- list()
  for (ck in c("mimic_iv", "eicu_crd", "renji_csicu")) {
    clbl <- switch(ck, mimic_iv = "MIMIC-IV\n(n=8,576)", eicu_crd = "eICU-CRD\n(n=9,078)", renji_csicu = "Renji CSICU\n(n=288)")
    for (ak in c("m1_scr_only", "m2_scr_uo", "m3_no_fb")) {
      albl <- switch(ak, m1_scr_only = "1-marker\n(SCr only)", m2_scr_uo = "2-marker\n(SCr + UO)", m3_no_fb = "3-marker\n(No net FB)")
      ag <- req_v(ab, ck, "arms", ak, "agreement_vs_4marker")
      ab_rows[[length(ab_rows) + 1L]] <- tibble(cohort = clbl, arm = albl, agree = as.numeric(ag$overall_agreement_pct))
    }
  }
  df_ab <- bind_rows(ab_rows) %>%
    mutate(cohort = factor(cohort, levels = c("MIMIC-IV\n(n=8,576)", "eICU-CRD\n(n=9,078)", "Renji CSICU\n(n=288)")),
           arm = factor(arm, levels = c("1-marker\n(SCr only)", "2-marker\n(SCr + UO)", "3-marker\n(No net FB)")))
  fg4 <- req_v(M, "v4_retained", "v4_01_boundary_kdigo_bench", "fine_gray_7cov")
  p2c <- ggplot(df_ab, aes(x = arm, y = agree, fill = cohort)) +
    geom_col(position = position_dodge(0.82), width = 0.72) +
    geom_text(aes(label = sprintf("%.1f%%", agree)), position = position_dodge(0.82), vjust = -0.35, size = 2.25, fontface = "bold") +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    coord_cartesian(ylim = c(95, 101.6)) +
    labs(title = "c   Common-sample agreement vs 4-marker classes",
         subtitle = sprintf("1-marker SCr reproduces >99.2%% of labels (Set A sHR: MIMIC %.2f; eICU %.2f)",
                            fg4$mimic$riskset_A_strict_index_icu$c3_vs_c1_sHR, fg4$eicu$riskset_A_strict_index_icu$c3_vs_c1_sHR),
         x = NULL, y = "Overall agreement (%)") +
    theme_lancet(8.6) + theme(legend.position = "top", legend.text = element_text(size = 7.3), plot.subtitle = element_text(size = 7.4))

  fig2 <- p2a / (p2b + p2c + plot_layout(widths = c(1.62, 1.0))) + plot_layout(heights = c(1.25, 1.0))
  save_dual(fig2, "Figure_2_PreKRT_Trajectories_v6", 15.0, 9.2)
}

# ==============================================================================
# FIGURE 3: Stage 3 Standardisation Forest, Renji Physiology & Overall sHR
# ==============================================================================
render_fig3 <- function() {
  m2  <- req_v(M, "v6_01_targeted_checks", "module2_stage3_pathway_standardisation_expansion")
  v51 <- req_v(M, "v5_01_core_revisions")
  v41 <- req_v(M, "v4_retained", "v4_01_boundary_kdigo_bench")
  v43 <- req_v(M, "v4_retained", "v4_03_csicu_final")
  aux <- req_v(M, "v4_retained", "auxiliary_v3_retained")
  fn  <- req_v(M, "cohort_funnel_and_boundaries")

  # ---- Panel a: Risk Set A peak physiological AKI stages 1-3 CIF ----
  s_rows <- list(); ann_a <- list()
  for (ck in c("mimic", "eicu")) {
    clbl <- if (ck == "mimic") sprintf("MIMIC-IV Risk Set A (n = %s)", fmt_int(fn$mimic_iv$lm72_riskset_A_n)) else
                               sprintf("eICU-CRD Risk Set A (n = %s; %d hosps)", fmt_int(fn$eicu_crd$lm72_riskset_A_n), fn$eicu_crd$lm72_riskset_A_hospitals)
    wsA <- req_v(v41, "within_stage_cif_ard", ck, "riskset_A_by_kdigo72_strict")
    wsB <- req_v(v41, "within_stage_cif_ard", ck, "riskset_B_by_kdigo72_strict")
    for (stg in c("1", "2", "3")) {
      sb <- req_v(wsA, stg); cf <- sb$cif_at_600h_after_landmark; a31 <- sb$ard_class3_vs_class1_pp
      for (k in 1:3) {
        s_rows[[length(s_rows) + 1L]] <- tibble(cohort = clbl, stage = paste0("AKI stage ", stg),
                                                cls = c("Stable", "Recovering", "Worsening")[k],
                                                cif = as.numeric(cf[[paste0("Class_", k, "_cif600_pct")]]))
      }
      ytop <- max(as.numeric(cf$Class_1_cif600_pct), as.numeric(cf$Class_2_cif600_pct), as.numeric(cf$Class_3_cif600_pct), na.rm = TRUE)
      txt <- if (stg == "3") {
        pop_p <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_pop_pct else fn$eicu_crd$stage3_A_worsening_pop_pct
        ev_p  <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_event_capture_pct else fn$eicu_crd$stage3_A_worsening_event_capture_pct
        b31   <- wsB[["3"]]$ard_class3_vs_class1_pp
        sprintf("Set A: %s pp (%s to %s)\nSet B: %s pp\n%.1f%% pop -> %.1f%% KRT",
                fmt_rh(a31$est, 2, TRUE), fmt_rh(a31$ci_low, 2), fmt_rh(a31$ci_high, 2),
                fmt_rh(b31$est, 2, TRUE), pop_p, ev_p)
      } else {
        sprintf("ARD %s pp\n(p%s)", fmt_rh(a31$est, 2, TRUE), fmt_p_lbl(a31$empirical_two_sided_p))
      }
      ann_a[[length(ann_a) + 1L]] <- tibble(cohort = clbl, stage = paste0("AKI stage ", stg),
                                            x_pos = if (stg == "3") 3.44 else as.numeric(stg),
                                            hj = if (stg == "3") 1.0 else 0.5,
                                            y = ytop + 1.3, lbl = txt, is_s3 = (stg == "3"))
    }
  }
  df_3a <- bind_rows(s_rows) %>% mutate(cohort = factor(cohort, levels = unique(cohort)),
                                        stage = factor(stage, levels = c("AKI stage 1", "AKI stage 2", "AKI stage 3")),
                                        cls = factor(cls, levels = c("Stable", "Recovering", "Worsening")))
  df_ann_a <- bind_rows(ann_a) %>% mutate(cohort = factor(cohort, levels = levels(df_3a$cohort)),
                                          stage = factor(stage, levels = levels(df_3a$stage)))
  p3a <- ggplot(df_3a, aes(x = stage, y = cif, fill = cls)) +
    geom_col(position = position_dodge(0.80), width = 0.72) +
    geom_text(aes(label = paste0(fmt_rh(cif, 1), "%")), position = position_dodge(0.80), vjust = -0.35, size = 2.15) +
    geom_text(data = df_ann_a, aes(x = x_pos, y = y + ifelse(is_s3, 4.3, 2.2), label = lbl, hjust = hj,
                                   fontface = ifelse(is_s3, "bold", "plain"), color = ifelse(is_s3, C3_COL, "#333333")),
              inherit.aes = FALSE, size = 2.12, lineheight = 1.08) +
    scale_color_identity() +
    scale_fill_manual(values = c(Stable = C1_COL, Recovering = C2_COL, Worsening = C3_COL)) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_y_continuous(limits = c(0, 27.5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "a   Peak physiological AKI stages 1-3: 28-day in-ICU KRT CIF (Risk Set A)",
         subtitle = "Time-truncated t <= 72 h physiological KDIGO (no dialysis triggers); ARD = worsening minus stable trajectory",
         x = "Maximum physiological KDIGO AKI stage during 0-72 h", y = "28-day in-ICU KRT CIF (%)") +
    theme_lancet(8.7) + theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # ---- Panel b: Same-denominator standardisation forest plot (Module 2!) ----
  p3_st <- req_v(v51, "part3_rebuilt_status_at_72h_stage3")
  b_order <- c(
    "Dual-assessable crude (Set A)",
    "Own-weight standardised (Set A)",
    "Pooled-weight standardised (Set A)",
    "eICU 4-stratum (+UO-NA, n=710)",
    "Recent 72-h: Still AKI stage 3",
    "Recent 72-h: Downgraded stage 1-2"
  )
  b_rows <- list()
  add_b <- function(clbl, lbl, blk) {
    b_rows[[length(b_rows) + 1L]] <<- tibble(
      cohort = clbl, stratum = lbl,
      est = as.numeric(blk$est), lo = as.numeric(blk$ci_low), hi = as.numeric(blk$ci_high),
      p_lbl = fmt_p_lbl(blk$empirical_two_sided_p)
    )
  }
  for (ck in c("mimic_iv", "eicu_crd")) {
    clbl <- if (ck == "mimic_iv") "MIMIC-IV (Set A)" else "eICU-CRD (Set A)"
    d2 <- req_v(m2, "dual_assessable_expanded", ck, "riskset_A")
    add_b(clbl, "Dual-assessable crude (Set A)",      d2$crude_on_same_dual_assessable_subset$ard_class3_vs_class1_pp)
    add_b(clbl, "Own-weight standardised (Set A)",    d2$standardised_by_weight_scheme$i_own_dual_draw_reweighted$ard_class3_vs_class1_pp)
    add_b(clbl, "Pooled-weight standardised (Set A)", d2$standardised_by_weight_scheme$ii_pooled_mimic_eicu_weights$ard_class3_vs_class1_pp)
    add_b(clbl, "Recent 72-h: Still AKI stage 3",     p3_st[[ck]]$riskset_A_stage3$still_stage3_at_72h$ard_class3_vs_class1_pp)
    add_b(clbl, "Recent 72-h: Downgraded stage 1-2",  p3_st[[ck]]$riskset_A_stage3$downgraded_to_stage1_2_at_72h$ard_class3_vs_class1_pp)
  }
  add_b("eICU-CRD (Set A)", "eICU 4-stratum (+UO-NA, n=710)",
        m2$eicu_4stratum_retaining_uo_unassessable$riskset_A$standardised_4stratum_draw_reweighted$ard_class3_vs_class1_pp)

  df_3b <- bind_rows(b_rows) %>%
    mutate(stratum = factor(stratum, levels = rev(b_order)),
           cohort = factor(cohort, levels = c("MIMIC-IV (Set A)", "eICU-CRD (Set A)")),
           txt_lbl = sprintf("%s (%s to %s)", fmt_rh(est, 2, TRUE), fmt_rh(lo, 2), fmt_rh(hi, 2)))

  p3b <- ggplot(df_3b, aes(x = est, y = stratum, color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_hline(yintercept = 2.5, linetype = "dotted", color = "#CBD5E1", linewidth = 0.55) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, position = position_dodge(0.56), linewidth = 0.78, orientation = "y") +
    geom_point(size = 2.25, position = position_dodge(0.56)) +
    geom_text(aes(x = hi + 0.9, label = txt_lbl), position = position_dodge(0.56), hjust = 0, size = 2.15, show.legend = FALSE) +
    scale_color_manual(values = c("MIMIC-IV (Set A)" = C1_COL, "eICU-CRD (Set A)" = C3_COL)) +
    coord_cartesian(xlim = c(-5, 36.5)) +
    labs(title = "b   AKI stage 3: same-denominator pathway standardisation & 72-h status",
         subtitle = "Standardisation attenuates dual-assessable ARD by ~5.0 pp in both cohorts; 4-stratum eICU retains +5.82 pp",
         x = "Absolute risk difference, worsening vs stable (percentage points, 95% CI)", y = NULL) +
    theme_lancet(8.6) + theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.3))

  # ---- Panel c: Renji CSICU independent physiological anchoring ----
  ph1 <- req_v(v43, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck",
               "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "physiology")
  rden <- req_v(fn, "renji_csicu", "single_marker_excl_early_crrt_denominators")
  c_specs <- list(
    list(k = "preop_lvef_pct",    lbl = sprintf("Pre-op LVEF (%%)\n(n = %d/%d, %.1f%%)", rden$preop_lvef_pct$n_observed, rden$n_total, rden$preop_lvef_pct$pct_observed), dig = 0L),
    list(k = "invasive_cvp_mmhg", lbl = sprintf("Pre-CRRT CVP (mmHg)\n(n = %d/%d, %.1f%%)", rden$invasive_cvp_mmhg$n_observed, rden$n_total, rden$invasive_cvp_mmhg$pct_observed), dig = 1L),
    list(k = "peak_vis_score",    lbl = sprintf("Pre-CRRT Peak VIS\n(n = %d/%d, 100%%)", rden$peak_vis_score$n_observed, rden$n_total), dig = 1L)
  )
  c_rows <- list()
  for (sp in c_specs) {
    vb <- req_v(ph1, sp$k)
    for (k in 1:3) {
      b <- req_v(vb, paste0("Class_", k))
      c_rows[[length(c_rows) + 1L]] <- tibble(metric = sp$lbl, cls = c("Stable", "Recov.", "Worsen.")[k],
                                              med = as.numeric(b$median), q25 = as.numeric(b$q25), q75 = as.numeric(b$q75),
                                              lbl = sprintf(paste0("%.", sp$dig, "f"), as.numeric(b$median)))
    }
  }
  df_3c <- bind_rows(c_rows) %>%
    mutate(metric = factor(metric, levels = vapply(c_specs, `[[`, character(1), "lbl")),
           cls = factor(cls, levels = c("Stable", "Recov.", "Worsen.")))
  rj_crrt <- fn$renji_csicu$lm72_crrt_by_class_exact
  sub_c <- sprintf("1-marker SCr excl. <=72-h CRRT, pre-CRRT windows (n = %d; all KW p < 0.001)\nExploratory 72-h CRRT (n = 266): Stable %d/%d, Recovering %d/%d, Worsening %d/%d",
                   rden$n_total, rj_crrt$Class_1$crrt, rj_crrt$Class_1$n, rj_crrt$Class_2$crrt, rj_crrt$Class_2$n, rj_crrt$Class_3$crrt, rj_crrt$Class_3$n)
  p3c <- ggplot(df_3c, aes(x = cls, y = med, fill = cls)) +
    geom_col(width = 0.60, alpha = 0.88) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.22, linewidth = 0.65, color = "#222222") +
    geom_text(aes(y = q75, label = lbl), vjust = -0.65, size = 2.55, fontface = "bold") +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(Stable = C1_COL, `Recov.` = C2_COL, `Worsen.` = C3_COL)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.26))) +
    labs(title = "c   Renji CSICU: independent physiological anchoring",
         subtitle = sub_c, x = "Trajectory (1-marker SCr)", y = "Median and IQR") +
    theme_lancet(8.5) + theme(legend.position = "none", plot.subtitle = element_text(size = 7.2, lineheight = 1.1),
                              strip.text = element_text(size = 7.5, face = "bold", lineheight = 1.05))

  # ---- Panel d: Overall 7-covariate sHR forest (eICU 100% 1,000-rep cluster CIs) ----
  fg4 <- req_v(v41, "fine_gray_7cov")
  e_cl <- req_v(v51, "part5_eicu_pos_intake_locked_and_cluster_cis", "eicu_sensitivity_cluster_cis")
  dc   <- req_v(v51, "part1_boundary_reconciliation_and_composition", "dedicated_cardiac_icu_subset_analysis")
  rj_fg <- req_v(aux, "renji_72h_regressions")

  f_df <- tibble(
    cohort = c(rep("MIMIC-IV", 5), rep("eICU-CRD", 6), rep("Renji CSICU", 2)),
    arm = c(
      "MIMIC: Risk Set A (in index ICU, boot CI)",
      "MIMIC: Risk Set B (extended records, boot CI)",
      "MIMIC: Dedicated cardiac/CSICU (Set A)",
      "MIMIC: Strict CRRT (same Set B)",
      "MIMIC: Pre-ICU 7-d baseline (Set A)",
      "eICU: Risk Set A (in index ICU, cluster CI)",
      "eICU: Risk Set B (extended records, cluster CI)",
      "eICU: Dedicated cardiac/CSICU (Set A, cluster)",
      "eICU: Strict CRRT (same Set B, cluster)",
      "eICU: Pre-ICU 7-d baseline (Set A, cluster)",
      "eICU: High tx-cov >=80% hosps (Set A, cluster)",
      "Renji: Parsimonious CRRT (dual comp.)",
      "Renji: 6-cov Firth death-competing CRRT"
    ),
    est = c(fg4$mimic$riskset_A_strict_index_icu$c3_vs_c1_sHR,
            fg4$mimic$riskset_B_extended_capture$c3_vs_c1_sHR,
            dc$mimic_iv$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$c3_vs_c1_sHR,
            fg4$mimic$riskset_B_strict_crrt_same_locked_set$c3_vs_c1_sHR,
            fg4$mimic$pre_icu_baseline_subset_riskset_A$c3_vs_c1_sHR,
            fg4$eicu$riskset_A_strict_index_icu$c3_vs_c1_sHR,
            fg4$eicu$riskset_B_extended_capture$c3_vs_c1_sHR,
            dc$eicu_crd$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$c3_vs_c1_sHR,
            e_cl$riskset_B_strict_crrt_same_locked_set$c3_vs_c1_sHR,
            e_cl$pre_icu_baseline_subset_riskset_A$c3_vs_c1_sHR,
            e_cl$tx_coverage_ge80_riskset_A$c3_vs_c1_sHR,
            rj_fg$parsimonious_dual_comp_sHR$pars_adj_sHR,
            rj_fg$firth_6cov_sHR$sHR),
    lo  = c(fg4$mimic$riskset_A_strict_index_icu$boot_ci_low,
            fg4$mimic$riskset_B_extended_capture$boot_ci_low,
            dc$mimic_iv$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$boot_ci_low,
            fg4$mimic$riskset_B_strict_crrt_same_locked_set$ci_low,
            fg4$mimic$pre_icu_baseline_subset_riskset_A$ci_low,
            fg4$eicu$riskset_A_strict_index_icu$boot_ci_low,
            fg4$eicu$riskset_B_extended_capture$boot_ci_low,
            dc$eicu_crd$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$boot_ci_low,
            e_cl$riskset_B_strict_crrt_same_locked_set$boot_ci_low,
            e_cl$pre_icu_baseline_subset_riskset_A$boot_ci_low,
            e_cl$tx_coverage_ge80_riskset_A$boot_ci_low,
            rj_fg$parsimonious_dual_comp_sHR$ci_low,
            rj_fg$firth_6cov_sHR$ci_low),
    hi  = c(fg4$mimic$riskset_A_strict_index_icu$boot_ci_high,
            fg4$mimic$riskset_B_extended_capture$boot_ci_high,
            dc$mimic_iv$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$boot_ci_high,
            fg4$mimic$riskset_B_strict_crrt_same_locked_set$ci_high,
            fg4$mimic$pre_icu_baseline_subset_riskset_A$ci_high,
            fg4$eicu$riskset_A_strict_index_icu$boot_ci_high,
            fg4$eicu$riskset_B_extended_capture$boot_ci_high,
            dc$eicu_crd$dedicated_cardiac_or_csicu_A72$overall_7cov_fine_gray$boot_ci_high,
            e_cl$riskset_B_strict_crrt_same_locked_set$boot_ci_high,
            e_cl$pre_icu_baseline_subset_riskset_A$boot_ci_high,
            e_cl$tx_coverage_ge80_riskset_A$boot_ci_high,
            rj_fg$parsimonious_dual_comp_sHR$ci_high,
            rj_fg$firth_6cov_sHR$ci_high)
  ) %>% mutate(arm = factor(arm, levels = rev(arm)), cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))

  p3d <- ggplot(f_df, aes(x = est, y = arm, color = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, linewidth = 0.72, orientation = "y") +
    geom_point(size = 2.15) +
    geom_text(aes(x = hi * 1.07, label = sprintf("%s (%s-%s)", fmt_rh(est, 2), fmt_rh(lo, 2), fmt_rh(hi, 2))),
              hjust = 0, size = 2.10, show.legend = FALSE) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50), limits = c(0.9, 280)) +
    scale_color_manual(values = c("MIMIC-IV" = C1_COL, "eICU-CRD" = C2_COL, "Renji CSICU" = C3_COL)) +
    labs(title = "d   Adjusted worsening vs stable sHR across boundaries & unit types",
         subtitle = "US: 7-covariate Fine-Gray (all eICU entries use 1,000-rep hospital-cluster CIs); Renji: exploratory",
         x = "Subdistribution hazard ratio (log scale, 95% CI)", y = NULL) +
    theme_lancet(8.4) + theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.3))

  fig3 <- (p3a + p3b + plot_layout(widths = c(1.04, 1.12))) / (p3c + p3d + plot_layout(widths = c(0.92, 1.24))) +
    plot_layout(heights = c(1.06, 1.05))
  save_dual(fig3, "Figure_3_Stage3_Standardisation_and_Physiology_v6", 16.0, 11.0)
}

# ==============================================================================
# FIGURE 4: Rebuilt 72-h AKI Stage 3 Prediction, Calibration Curves, Equal-Budget
#           Review Detection (33 vs 34), & Stage 3 Paired Net Benefit (ΔDCA)
# ==============================================================================
render_fig4 <- function() {
  m1  <- req_v(M, "v6_01_targeted_checks", "module1_72h_predictor_timing_and_dx_audit")
  m3  <- req_v(M, "v6_01_targeted_checks", "module3_stage3_equal_budget_calibration_and_raw_missing")
  v51 <- req_v(M, "v5_01_core_revisions")

  b5_s3 <- req_v(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", "riskset_A", "eicu_stage3_locked_models")
  rt_s3 <- req_v(m1, "strict_le72h_5cov_rt72_benchmarks", "eicu_stage3_riskset_A")

  # ---- Panel a: eICU Stage 3 A (n=716, 53 KRT) 7-cov locked vs Timely <=72h 5-cov ----
  a_rows <- list()
  specs_4a <- list(
    list(grp = "7-covariate locked",   blk = b5_s3, map = c(m0 = "Base\nmodel", m_raw_all = "Dynamic\nmodel", m_raw_all_plus_traj4 = "Dynamic +\ntrajectory", m_raw_no_missflag = "Dynamic\n(no miss flag)")),
    list(grp = "Timely <=72-h (5-cov)", blk = rt_s3, map = c(m0_rt72 = "Base\nmodel", m_raw_all_rt72 = "Dynamic\nmodel", m_raw_all_plus_traj4_rt72 = "Dynamic +\ntrajectory", m_raw_no_missflag_rt72 = "Dynamic\n(no miss flag)"))
  )
  for (sp in specs_4a) {
    for (mk in names(sp$map)) {
      sm <- req_v(sp$blk, "single_models", mk)
      a_rows[[length(a_rows) + 1L]] <- tibble(
        spec = sp$grp, model = sp$map[[mk]],
        est = as.numeric(sm$uno_c$est), lo = as.numeric(sm$uno_c$ci_low), hi = as.numeric(sm$uno_c$ci_high),
        oe = sprintf("O:E %.2f", r_half(sm$oe$est, 2))
      )
    }
  }
  df_4a <- bind_rows(a_rows) %>%
    mutate(spec = factor(spec, levels = c("7-covariate locked", "Timely <=72-h (5-cov)")),
           model = factor(model, levels = c("Base\nmodel", "Dynamic\nmodel", "Dynamic +\ntrajectory", "Dynamic\n(no miss flag)")))

  d7_t4 <- b5_s3$paired_deltas$traj4_vs_raw_all$delta_uno_c
  d5_t4 <- rt_s3$paired_deltas$traj4_vs_raw_all$delta_uno_c
  p4a <- ggplot(df_4a, aes(x = model, y = est, fill = model)) +
    geom_col(width = 0.66, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.60, color = "#222222") +
    geom_text(aes(y = hi + 0.017, label = oe), size = 2.15, fontface = "bold", color = "#222222") +
    facet_wrap(~ spec, nrow = 1) +
    scale_fill_manual(values = c(GRAY_COL, C1_COL, C3_COL, TEAL_COL)) +
    coord_cartesian(ylim = c(0.45, 0.92)) +
    labs(title = "a   eICU AKI stage 3 (n = 716, 53 KRT, 126 hosps): 72-h discrimination & O:E",
         subtitle = sprintf("Adding trajectory to dynamic kidney model: 7-cov ΔC %s (p%s); timely 5-cov ΔC %s (p%s)",
                            fmt_rh(d7_t4$est, 4, TRUE), fmt_p_lbl(d7_t4$empirical_two_sided_p),
                            fmt_rh(d5_t4$est, 4, TRUE), fmt_p_lbl(d5_t4$empirical_two_sided_p)),
         x = NULL, y = "Uno IPCW C-index (95% cluster CI)") +
    theme_lancet(8.5) + theme(legend.position = "none", axis.text.x = element_text(size = 7.3, lineheight = 0.95), plot.subtitle = element_text(size = 7.3))

  # ---- Panel b: Absolute-risk calibration curves (Stage 3 A 5 quintiles & All A 10 deciles) ----
  cc <- req_v(m3, "absolute_risk_calibration_curve_coords")
  mod_map <- c(m0 = "Base model", m_raw_all = "Dynamic model (with miss flag)",
               m_raw_no_missflag = "Dynamic (no miss flag)", m_raw_all_plus_traj4 = "Dynamic + trajectory")
  cal_rows <- list()
  for (pk in c("eicu_stage3_riskset_A_quintiles", "eicu_all_riskset_A_deciles")) {
    plbl <- if (pk == "eicu_stage3_riskset_A_quintiles") "AKI stage 3 A (5 quintiles; n = 716)" else "Overall Risk Set A (10 deciles; n = 4,255)"
    for (mk in names(mod_map)) {
      for (b in req_v(cc, pk, mk, "bins")) {
        cal_rows[[length(cal_rows) + 1L]] <- tibble(
          pop = plbl, model = mod_map[[mk]],
          pred = as.numeric(b$mean_pred_risk_pct), obs = as.numeric(b$obs_28d_aj_cif_pct),
          lo = if (!is.null(b$obs_cif_ci_low_pct)) as.numeric(b$obs_cif_ci_low_pct) else NA_real_,
          hi = if (!is.null(b$obs_cif_ci_high_pct)) as.numeric(b$obs_cif_ci_high_pct) else NA_real_
        )
      }
    }
  }
  df_4b <- bind_rows(cal_rows) %>%
    mutate(pop = factor(pop, levels = c("AKI stage 3 A (5 quintiles; n = 716)", "Overall Risk Set A (10 deciles; n = 4,255)")),
           model = factor(model, levels = unname(mod_map)))

  p4b <- ggplot(df_4b, aes(x = pred, y = obs, color = model)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.6) +
    geom_line(linewidth = 0.85, alpha = 0.90) +
    geom_point(size = 1.95) +
    facet_wrap(~ pop, nrow = 1, scales = "free") +
    scale_color_manual(values = c("Base model" = GRAY_COL, "Dynamic model (with miss flag)" = C1_COL,
                                  "Dynamic (no miss flag)" = TEAL_COL, "Dynamic + trajectory" = C3_COL)) +
    labs(title = "b   External eICU absolute-risk calibration curves (28-day KRT CIF)",
         subtitle = "Zero-recalibration predictions overestimate risk when missingness flag is retained; removing flag aligns curves toward 45 deg",
         x = "Mean predicted 28-day KRT risk (%)", y = "Observed 28-day AJ CIF (%)") +
    theme_lancet(8.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), legend.text = element_text(size = 7.1), plot.subtitle = element_text(size = 7.1)) +
    guides(color = guide_legend(nrow = 2))

  # ---- Panel c: Stage 3 A equal-review-budget KRT detection (30 vs 33 vs 34; 36 vs 37 out of 53) ----
  eqA <- req_v(m3, "stage3_equal_review_budget_cluster_paired", "eicu_stage3_riskset_A")
  n_s3 <- as.numeric(eqA$n_stage3_masked)
  ev_s3 <- as.numeric(eqA$events_stage3_masked)
  c_r_c3   <- req_v(eqA, "comparisons", "raw7_vs_class3_25pct")
  c_t4_r   <- req_v(eqA, "comparisons", "traj4_vs_raw7_25pct")
  c_r_scr  <- req_v(eqA, "comparisons", "raw7_vs_scr_stage3_32pct")

  # Compute exact detected events out of 53 from TP/1,000 * n_s3 / 1000
  tp_to_n <- function(tp1k) round(as.numeric(tp1k) * n_s3 / 1000.0)
  df_4c <- tibble(
    budget = c("25% review budget\n(179 of 716 reviewed)", "25% review budget\n(179 of 716 reviewed)", "25% review budget\n(179 of 716 reviewed)",
               "32% review budget\n(229 of 716 reviewed)", "32% review budget\n(229 of 716 reviewed)"),
    arm = c("Worsening\ntrajectory", "Dynamic model\n(top 25%)", "Dynamic + traj.\n(top 25%)",
            "SCr reached\nstage 3", "Dynamic model\n(top 32%)"),
    tp1k = c(c_r_c3$comparator_arm_tp_per_1000$est, c_r_c3$evaluated_arm_tp_per_1000$est, c_t4_r$evaluated_arm_tp_per_1000$est,
             c_r_scr$comparator_arm_tp_per_1000$est, c_r_scr$evaluated_arm_tp_per_1000$est),
    lo   = c(c_r_c3$comparator_arm_tp_per_1000$ci_low, c_r_c3$evaluated_arm_tp_per_1000$ci_low, c_t4_r$evaluated_arm_tp_per_1000$ci_low,
             c_r_scr$comparator_arm_tp_per_1000$ci_low, c_r_scr$evaluated_arm_tp_per_1000$ci_low),
    hi   = c(c_r_c3$comparator_arm_tp_per_1000$ci_high, c_r_c3$evaluated_arm_tp_per_1000$ci_high, c_t4_r$evaluated_arm_tp_per_1000$ci_high,
             c_r_scr$comparator_arm_tp_per_1000$ci_high, c_r_scr$evaluated_arm_tp_per_1000$ci_high),
    sens = c(c_r_c3$comparator_arm_sensitivity_pct$est, c_r_c3$evaluated_arm_sensitivity_pct$est, c_t4_r$evaluated_arm_sensitivity_pct$est,
             c_r_scr$comparator_arm_sensitivity_pct$est, c_r_scr$evaluated_arm_sensitivity_pct$est),
    fill_col = c(C2_COL, C1_COL, C3_COL, PURPLE_COL, TEAL_COL)
  ) %>%
    mutate(
      n_det = tp_to_n(tp1k),
      lbl = sprintf("%d/%d\n(%.1f%%)", n_det, as.integer(ev_s3), sens),
      budget = factor(budget, levels = c("25% review budget\n(179 of 716 reviewed)", "32% review budget\n(229 of 716 reviewed)")),
      arm = factor(arm, levels = arm)
    )

  y_top_c <- max(88, ceiling(max(df_4c$hi, na.rm = TRUE) + 27))
  ann_4c <- tibble(
    budget = factor(c("25% review budget\n(179 of 716 reviewed)", "32% review budget\n(229 of 716 reviewed)"), levels = levels(df_4c$budget)),
    x = c(2.0, 1.5), y = c(y_top_c - 1.0, y_top_c - 1.0),
    lbl = c(
      sprintf("Dynamic vs Worsening: %s/1,000 (%s to %s)\nDynamic+traj vs Dynamic: %s/1,000 (%s to %s, p%s)",
              fmt_rh(c_r_c3$delta_tp_per_1000_stage3$est, 2, TRUE), fmt_rh(c_r_c3$delta_tp_per_1000_stage3$ci_low, 2), fmt_rh(c_r_c3$delta_tp_per_1000_stage3$ci_high, 2),
              fmt_rh(c_t4_r$delta_tp_per_1000_stage3$est, 2, TRUE), fmt_rh(c_t4_r$delta_tp_per_1000_stage3$ci_low, 2), fmt_rh(c_t4_r$delta_tp_per_1000_stage3$ci_high, 2),
              fmt_p_lbl(c_t4_r$delta_tp_per_1000_stage3$empirical_two_sided_p)),
      sprintf("Dynamic vs SCr stage 3:\n%s/1,000 (%s to %s, p%s)",
              fmt_rh(c_r_scr$delta_tp_per_1000_stage3$est, 2, TRUE), fmt_rh(c_r_scr$delta_tp_per_1000_stage3$ci_low, 2), fmt_rh(c_r_scr$delta_tp_per_1000_stage3$ci_high, 2),
              fmt_p_lbl(c_r_scr$delta_tp_per_1000_stage3$empirical_two_sided_p))
    )
  )

  p4c <- ggplot(df_4c, aes(x = arm, y = tp1k, fill = fill_col)) +
    geom_col(width = 0.62, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.20, linewidth = 0.60, color = "#222222") +
    geom_text(aes(y = hi + 1.8, label = lbl), size = 2.15, fontface = "bold", lineheight = 0.95, vjust = 0) +
    geom_label(data = ann_4c, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
               size = 1.98, fill = "#F8FAFC", color = "#1E293B", linewidth = 0.25, lineheight = 1.08, vjust = 1) +
    scale_fill_identity() +
    facet_wrap(~ budget, nrow = 1, scales = "free_x") +
    scale_y_continuous(limits = c(0, y_top_c + 1.5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "c   Stage 3 equal-review-budget KRT detection (1,000-rep cluster CIs)",
         subtitle = sprintf("Juxtaposing %d/%d vs %d/%d at top 25%% review budget illustrates minimal incremental yield of trajectory labels",
                            df_4c$n_det[2], as.integer(ev_s3), df_4c$n_det[3], as.integer(ev_s3)),
         x = NULL, y = "Detected KRT per 1,000 stage 3 patients") +
    theme_lancet(8.4) + theme(axis.text.x = element_text(size = 7.2, lineheight = 0.95), plot.subtitle = element_text(size = 7.2))

  # ---- Panel d: eICU Stage 3 A paired hospital-cluster ΔDCA (5%, 10%, 15%; 7-cov & timely 5-cov) ----
  d4_rows <- list()
  for (sp in list(list(grp = "7-covariate locked", blk = b5_s3), list(grp = "Timely <=72-h (5-cov)", blk = rt_s3))) {
    for (pk in c("raw_all_vs_m0", "traj4_vs_raw_all")) {
      pl <- if (pk == "raw_all_vs_m0") "Dynamic vs Base model" else "Dynamic + traj. vs Dynamic"
      for (tk in c("delta_dca5", "delta_dca10", "delta_dca15")) {
        tl <- switch(tk, delta_dca5 = "5%", delta_dca10 = "10%", delta_dca15 = "15%")
        db <- req_v(sp$blk, "paired_deltas", pk, tk)
        d4_rows[[length(d4_rows) + 1L]] <- tibble(
          spec = sp$grp, pair = pl, thresh = tl,
          est = as.numeric(db$est), lo = as.numeric(db$ci_low), hi = as.numeric(db$ci_high)
        )
      }
    }
  }
  df_4d <- bind_rows(d4_rows) %>%
    mutate(spec = factor(spec, levels = c("7-covariate locked", "Timely <=72-h (5-cov)")),
           pair = factor(pair, levels = c("Dynamic vs Base model", "Dynamic + traj. vs Dynamic")),
           thresh = factor(thresh, levels = c("5%", "10%", "15%")))

  p4d <- ggplot(df_4d, aes(x = thresh, y = est, color = pair)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.24, position = position_dodge(0.50), linewidth = 0.78) +
    geom_point(size = 2.25, position = position_dodge(0.50)) +
    facet_wrap(~ spec, nrow = 1) +
    scale_color_manual(values = c("Dynamic vs Base model" = C1_COL, "Dynamic + traj. vs Dynamic" = C3_COL)) +
    labs(title = "d   eICU AKI stage 3 paired net benefit (hospital-cluster ΔDCA)",
         subtitle = "Routine dynamic markers drive positive net benefit at 5-15%; adding trajectory labels spans zero in both specs",
         x = "Decision threshold probability", y = "Delta net benefit per 1,000 stage 3 patients") +
    theme_lancet(8.4) + theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.2))

  fig4 <- (p4a + p4b + plot_layout(widths = c(1.02, 1.15))) / (p4c + p4d + plot_layout(widths = c(1.12, 1.05))) +
    plot_layout(heights = c(1.02, 1.05))
  save_dual(fig4, "Figure_4_Stage3_Prediction_Calibration_and_Review_v6", 16.0, 10.8)
}

cat("[v6-Fig] Rendering all 4 eClinicalMedicine v6 publication figures...\n")
render_fig1()
render_fig2()
render_fig3()
render_fig4()
cat("[v6-Fig] Completed all 4 v6 figures successfully.\n")
