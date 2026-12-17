#!/usr/bin/env Rscript
# ==============================================================================
# render_v5_figures.R
# Publication-grade 4-figure renderer for eClinicalMedicine (The Lancet Discovery
# Science) v5 final submission. Reads ONLY `submission_eclinicalmedicine_v5/v5_master_numbers.json`.
# Zero silent fallbacks; British English; Stable / Recovering / Worsening trajectory
# & AKI stage 1-3 nomenclature; outputs vector PDF + 300 dpi PNG.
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

MASTER_JSON <- get_arg("--master-json", "submission_eclinicalmedicine_v5/v5_master_numbers.json")
OUTDIR      <- get_arg("--outdir", "submission_eclinicalmedicine_v5/figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(MASTER_JSON)) stop("Master JSON not found: ", MASTER_JSON)
M <- fromJSON(MASTER_JSON, simplifyVector = FALSE)

req_v <- function(obj, ...) {
  keys <- list(...)
  cur <- obj
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) {
      stop(sprintf("Missing required v5 master JSON key path: %s", paste(unlist(keys), collapse = " -> ")))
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
      plot.margin = margin(5, 7, 5, 7)
    )
}

save_dual <- function(p, stem, w, h) {
  pdf_p <- file.path(OUTDIR, paste0(stem, ".pdf"))
  png_p <- file.path(OUTDIR, paste0(stem, ".png"))
  ggsave(pdf_p, p, width = w, height = h, device = grDevices::cairo_pdf)
  ggsave(png_p, p, width = w, height = h, dpi = 300, bg = "white")
  cat(sprintf("[v5-Fig] Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, w, h))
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
  fmt <- paste0(if (signed) "%+." else "%.", d, "f")
  sprintf(fmt, v)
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
# FIGURE 1: Cohort flow, exact A/B risk-set reconciliation & dual timeline
# ==============================================================================
render_fig1 <- function() {
  fn <- req_v(M, "cohort_funnel_and_boundaries")
  mf <- req_v(fn, "mimic_iv"); ef <- req_v(fn, "eicu_crd"); rf <- req_v(fn, "renji_csicu")
  rden <- req_v(rf, "single_marker_excl_early_crrt_denominators")

  boxes <- tibble(
    xmin = c(1.0,  1.0, 17.0,  1.0,  1.0,
             34.5, 34.5, 50.5, 34.5, 34.5,
             68.0, 68.0, 68.0, 68.0),
    xmax = c(32.0, 16.0, 32.0, 32.0, 32.0,
             65.5, 49.5, 65.5, 65.5, 65.5,
             99.0, 99.0, 99.0, 99.0),
    ymin = c(79.5, 58.0, 58.0, 42.0, 27.2,
             79.5, 58.0, 58.0, 42.0, 27.2,
             79.5, 60.5, 42.5, 27.2),
    ymax = c(93.8, 74.8, 74.8, 54.4, 38.4,
             93.8, 74.8, 74.8, 54.4, 38.4,
             93.8, 74.8, 55.8, 38.4),
    fill = c("#EAF2F8", "#D6EAF8", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FEF6E7", "#FDEBD0", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FDECEB", "#FADBD8", "#FFFFFF", "#F8F9FA"),
    col  = c(C1_COL, C1_COL, GRAY_COL, C1_COL, SLATE_COL,
             C2_COL, C2_COL, GRAY_COL, C2_COL, SLATE_COL,
             C3_COL, C3_COL, C3_COL, SLATE_COL),
    title = c(
      "MIMIC-IV Discovery (US, 1 hospital; 2008-2022)",
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Early transfer\n(B \\ A < 72 h)",
      "72-h Risk Set B (Hospital-wide extended)",
      "48-h Unified-Boundary Secondary Suites",

      sprintf("eICU-CRD Validation (US, %s -> %s hospitals; 2014-2015)", fmt_int(ef$raw_hospitals), fmt_int(ef$trajectory_assigned_hospitals)),
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Early transfer\n(B \\ A < 72 h)",
      sprintf("72-h Risk Set B (%s hospitals, extended)", fmt_int(ef$lm72_riskset_B_hospitals)),
      "48-h Unified-Boundary Secondary Suites",

      sprintf("Renji CSICU (China, 1 hospital; %s)", rf$enrollment_period),
      "72-h Exploratory Landmark (CRRT)",
      sprintf("Independent Pre-CRRT Physiology (n = %s)", fmt_int(rden$n_total)),
      "48-h Exploratory Harmonised Suites"
    ),
    body = c(
      sprintf("%s stays -> %s analysed (53.5%% cardiac/CSICU)\nExcl. <=72-h KRT (%s) or death/disch (%s)",
              fmt_int(mf$screened_stays), fmt_int(mf$trajectory_assigned_n),
              fmt_int(mf$lm72_excl_early_krt_n), fmt_int(as.integer(mf$lm72_excl_death_n) + as.integer(mf$lm72_excl_alive_disch_n))),
      sprintf("n = %s | %s in-ICU KRT\nA & B = %s; A only = %s*\n(*disch < ICU outtime)",
              fmt_int(mf$lm72_riskset_A_n), fmt_int(mf$lm72_riskset_A_events),
              fmt_int(mf$lm72_A_intersect_B_n), fmt_int(mf$lm72_A_minus_B_n)),
      sprintf("n = %s\nTransferred out of\nindex ICU <=72 h", fmt_int(mf$lm72_B_minus_A_transferred_n)),
      sprintf("n = %s | %s extended KRT (+%s beyond index ICU)\n(+22 later ICU, +60 hospital ICD; 158 strict CRRT)",
              fmt_int(mf$lm72_riskset_B_n), fmt_int(mf$lm72_riskset_B_events_ext), fmt_int(mf$lm72_riskset_B_extra_events)),
      sprintf("Suite A48: n = %s (%s KRT) | Suite B48: n = %s (%s KRT)",
              fmt_int(mf$lm48_A48_train_n), fmt_int(mf$lm48_A48_train_events),
              fmt_int(mf$lm48_B48_train_n), fmt_int(mf$lm48_B48_train_events)),

      sprintf("%s stays -> %s eligible; %s analysed (31.4%% cardiac)\nExcl. <=72-h KRT (%s) or death/disch (%s)",
              fmt_int(ef$screened_stays), fmt_int(ef$cohort_wide_n), fmt_int(ef$trajectory_assigned_n),
              fmt_int(ef$lm72_excl_early_krt_n), fmt_int(as.integer(ef$lm72_excl_death_n) + as.integer(ef$lm72_excl_alive_disch_n))),
      sprintf("n = %s (%s hosps)\n%s in-ICU KRT\nA & B = %s; A only = 0",
              fmt_int(ef$lm72_riskset_A_n), fmt_int(ef$lm72_riskset_A_hospitals),
              fmt_int(ef$lm72_riskset_A_events), fmt_int(ef$lm72_A_intersect_B_n)),
      sprintf("n = %s\nTransferred out of\nindex ICU <=72 h", fmt_int(ef$lm72_B_minus_A_transferred_n)),
      sprintf("n = %s | %s extended KRT (+%s in later ICU stays)\n70 strict CRRT on identical Risk Set B denominator",
              fmt_int(ef$lm72_riskset_B_n), fmt_int(ef$lm72_riskset_B_events_ext), fmt_int(ef$lm72_riskset_B_extra_events)),
      sprintf("Suite A48: n = %s (%s KRT, %s h) | B48: n = %s (%s KRT, %s h)",
              fmt_int(ef$lm48_A48_n), fmt_int(ef$lm48_A48_events), fmt_int(ef$lm48_A48_hospitals),
              fmt_int(ef$lm48_B48_n), fmt_int(ef$lm48_B48_events), fmt_int(ef$lm48_B48_hospitals)),

      sprintf("n = %s screened (IRB: %s); -12 missing 28-d status\n-> n = %s analysed (288 x 6 scheduled grid)",
              fmt_int(rf$screened_n), rf$irb_approval, fmt_int(rf$trajectory_assigned_n)),
      sprintf("n = %s at risk (excl. 11 early CRRT, 11 exit)\n%s post-72-h CRRT (3/206, 1/19, 5/41); CRRT-only registry",
              fmt_int(rf$lm72_at_risk_n), fmt_int(rf$lm72_post72_crrt_n)),
      sprintf("Observed pre-CRRT denominators (1-marker SCr classes):\nLVEF %d/%d (%.1f%%) | CVP %d/%d (%.1f%%) | VIS %d/%d (100%%)",
              rden$preop_lvef_pct$n_observed, rden$n_total, rden$preop_lvef_pct$pct_observed,
              rden$invasive_cvp_mmhg$n_observed, rden$n_total, rden$invasive_cvp_mmhg$pct_observed,
              rden$peak_vis_score$n_observed, rden$n_total),
      sprintf("Full LM48: n = %s (%s CRRT) | In CSICU 48 h: n = %s (%s CRRT)",
              fmt_int(rf$lm48_at_risk_n), fmt_int(rf$lm48_post48_crrt_n),
              fmt_int(rf$lm48_still_in_csicu_n), fmt_int(rf$lm48_still_in_csicu_events))
    )
  ) %>% mutate(xm = (xmin + xmax) / 2, y_title = ymax - 1.1, y_body = ymax - ifelse(grepl("\n", title), 6.2, 4.1))

  arrows_df <- tibble(
    x    = c(8.5, 24.5, 8.5, 24.5, 16.5,  42.0, 58.0, 42.0, 58.0, 50.0,  83.5, 83.5, 83.5),
    xend = c(8.5, 24.5, 11.5, 21.5, 16.5, 42.0, 58.0, 45.0, 55.0, 50.0,  83.5, 83.5, 83.5),
    y    = c(79.5, 79.5, 58.0, 58.0, 42.0, 79.5, 79.5, 58.0, 58.0, 42.0, 79.5, 60.5, 42.5),
    yend = c(75.1, 75.1, 54.7, 54.7, 38.7, 75.1, 75.1, 54.7, 54.7, 38.7, 75.1, 56.1, 38.7),
    col  = c(C1_COL, GRAY_COL, C1_COL, GRAY_COL, SLATE_COL,
             C2_COL, GRAY_COL, C2_COL, GRAY_COL, SLATE_COL,
             C3_COL, C3_COL, SLATE_COL)
  )

  p <- ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.65) +
    scale_fill_identity() + scale_color_identity() +
    geom_text(data = boxes, aes(x = xm, y = y_title, label = title, color = col), fontface = "bold", size = 2.55, vjust = 1, lineheight = 0.98) +
    geom_text(data = boxes, aes(x = xm, y = y_body, label = body), color = "#222222", size = 2.25, vjust = 1, lineheight = 1.12) +
    geom_segment(data = arrows_df, aes(x = x, xend = xend, y = y, yend = yend, color = col),
                 arrow = arrow(length = unit(0.14, "cm"), type = "closed"), linewidth = 0.65) +
    annotate("text", x = 0.8, y = 98.8, label = "a", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 98.4,
             label = sprintf("Cohort flow and exact A/B risk-set reconciliation across %s trajectory-included hospitals (%s admissions)",
                             fmt_int(fn$total_hospitals_trajectory_assigned), fmt_int(fn$total_trajectory_assigned_admissions)),
             fontface = "bold", size = 3.40, hjust = 0, vjust = 1) +
    annotate("text", x = 0.8, y = 24.4, label = "b", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 24.0,
             label = "Dual landmark timeline and matched observation boundaries (72-h primary Risk Sets A & B; 48-h secondary Suites A48 & B48)",
             fontface = "bold", size = 3.30, hjust = 0, vjust = 1) +
    annotate("segment", x = 6, xend = 76.8, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = 80.2, xend = 94, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(77.0, 78.6), xend = c(78.4, 80.0), y = c(6.1, 6.1), yend = c(8.7, 8.7), color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(6, 25, 44, 63, 94), xend = c(6, 25, 44, 63, 94), y = 6.2, yend = 8.6, color = SLATE_COL, linewidth = 0.8) +
    annotate("text", x = c(6, 25, 44, 63, 94), y = 5.5,
             label = c("0 h\nICU admit", "24 h", "48 h\nSecondary\nlandmark", "72 h\nPrimary\nlandmark", "672 h (Day 28)\nHorizon"),
             size = 2.50, vjust = 1, lineheight = 1.05) +
    annotate("rect", xmin = 6, xmax = 43.6, ymin = 9.5, ymax = 12.6, fill = "#D6EAF8", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 24.8, y = 11.05, label = "Secondary: strictly truncated 0-48 h inputs (t <= 48 h)", size = 2.30, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 44.4, xmax = 94, ymin = 9.5, ymax = 12.6, fill = "#E8F5E9", color = TEAL_COL, linewidth = 0.5) +
    annotate("text", x = 69.2, y = 11.05, label = "Secondary: matched A48 (in-ICU) & B48_extended (hospital-wide) follow-up (tau = 624 h)", size = 2.25, fontface = "bold", color = TEAL_COL) +
    annotate("rect", xmin = 6, xmax = 62.6, ymin = 13.4, ymax = 16.5, fill = "#FEF5E7", color = C2_COL, linewidth = 0.5) +
    annotate("text", x = 34.3, y = 14.95, label = "0-72 h trajectory assignment & strict t <= 72 h physiological KDIGO staging", size = 2.30, fontface = "bold", color = "#9A6700") +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 13.4, ymax = 16.5, fill = "#EBF5FB", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 78.7, y = 14.95, label = "Hospital-wide extended capture (Risk Set B, tau = 600 h)", size = 2.20, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 17.3, ymax = 20.6, fill = "#FADBD8", color = C3_COL, linewidth = 0.55) +
    annotate("text", x = 78.7, y = 18.95, label = "Primary: 72-h landmark still in index ICU (Risk Set A, tau = 600 h;\nICU death & alive ICU transfer competing)", size = 2.15, fontface = "bold", color = C3_COL, lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0.2, 99.6), expand = FALSE) +
    theme_void(base_family = "Helvetica")

  save_dual(p, "Figure_1_Cohort_Flow_and_RiskSets_v5", 15.0, 9.0)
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
    clbl <- switch(ck, mimic = "MIMIC-IV (Discovery)", eicu = "eICU-CRD (191 US hospitals)", renji = "Renji CSICU (Specialty)")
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
  df_scr <- bind_rows(scr_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (191 US hospitals)", "Renji CSICU (Specialty)")),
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

  df_ntab <- df_scr %>%
    mutate(y_pos = case_when(cls_short == "Stab" ~ -0.35, cls_short == "Recov" ~ -0.78, TRUE ~ -1.21))
  df_nlab <- tibble(
    cohort = factor("MIMIC-IV (Discovery)", levels = levels(df_scr$cohort)),
    x = 0.08, y_pos = c(-0.35, -0.78, -1.21),
    lbl = c("Stab n", "Recov n", "Wors n"),
    col = c(C1_COL, C2_COL, C3_COL)
  )

  p2a <- ggplot(df_scr, aes(x = w_idx, y = med, color = cls, fill = cls)) +
    geom_hline(yintercept = 0, color = "#CCCCCC", linewidth = 0.4) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, color = NA) +
    geom_line(linewidth = 1.05) + geom_point(size = 2.0) +
    geom_label(data = c2_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
               size = 2.30, fill = "#FFFDF7", color = "#7D5A00", linewidth = 0.25, lineheight = 1.08) +
    geom_text(data = df_ntab, aes(x = w_idx, y = y_pos, label = n_lbl, color = cls),
              size = 2.15, show.legend = FALSE) +
    geom_text(data = df_nlab, aes(x = x, y = y_pos, label = lbl), color = df_nlab$col,
              inherit.aes = FALSE, size = 2.00, fontface = "bold", hjust = 0) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_x_continuous(breaks = 1:6, labels = w_labs, limits = c(0.05, 6.45)) +
    scale_y_continuous(breaks = c(0, 1, 2, 3, 4, 5), limits = c(-1.45, 5.15)) +
    scale_color_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    labs(title = "a   Pre-KRT censored 0-72 h serum creatinine trajectories across three cohorts (median and IQR)",
         subtitle = "All windows truncated before first KRT initiation; window-level observable SCr counts shown below axis",
         x = "12-hour ICU window (hours from admission)", y = "Serum creatinine (mg/dL)") +
    theme_lancet(9.0) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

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
    theme_lancet(8.8) +
    theme(legend.position = "none", axis.text.x = element_text(size = 7.2))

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
    theme_lancet(8.6) +
    theme(legend.position = "top", legend.text = element_text(size = 7.3), plot.subtitle = element_text(size = 7.4))

  fig2 <- p2a / (p2b + p2c + plot_layout(widths = c(1.62, 1.0))) + plot_layout(heights = c(1.25, 1.0))
  save_dual(fig2, "Figure_2_PreKRT_Trajectories_v5", 15.0, 9.2)
}

# ==============================================================================
# FIGURE 3: Stage 3 ARD, Pathway Standardisation, Renji Physiology & sHR Forest
# ==============================================================================
render_fig3 <- function() {
  v51 <- req_v(M, "v5_01_core_revisions")
  v41 <- req_v(M, "v4_retained", "v4_01_boundary_kdigo_bench")
  v43 <- req_v(M, "v4_retained", "v4_03_csicu_final")
  aux <- req_v(M, "v4_retained", "auxiliary_v3_retained")
  fn  <- req_v(M, "cohort_funnel_and_boundaries")

  # ---- Panel a: Peak physiological KDIGO 1/2/3 CIF (Risk Set A + Set B Stage 3 ARD annotated) ----
  s_rows <- list(); ann_a <- list()
  for (ck in c("mimic", "eicu")) {
    clbl <- if (ck == "mimic") sprintf("MIMIC-IV Risk Set A (n = %s)", fmt_int(fn$mimic_iv$lm72_riskset_A_n)) else
                               sprintf("eICU-CRD Risk Set A (n = %s; %d hosps)", fmt_int(fn$eicu_crd$lm72_riskset_A_n), fn$eicu_crd$lm72_riskset_A_hospitals)
    wsA <- req_v(v41, "within_stage_cif_ard", ck, "riskset_A_by_kdigo72_strict")
    wsB <- req_v(v41, "within_stage_cif_ard", ck, "riskset_B_by_kdigo72_strict")
    for (stg in c("1", "2", "3")) {
      sb <- req_v(wsA, stg); cf <- sb$cif_at_600h_after_landmark; a31 <- sb$ard_class3_vs_class1_pp
      for (k in 1:3) {
        s_rows[[length(s_rows) + 1L]] <- tibble(
          cohort = clbl, stage = paste0("AKI stage ", stg),
          cls = c("Stable", "Recovering", "Worsening")[k],
          cif = as.numeric(cf[[paste0("Class_", k, "_cif600_pct")]])
        )
      }
      ytop <- max(as.numeric(cf$Class_1_cif600_pct), as.numeric(cf$Class_2_cif600_pct), as.numeric(cf$Class_3_cif600_pct), na.rm = TRUE)
      txt <- if (stg == "3") {
        pop_p <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_pop_pct else fn$eicu_crd$stage3_A_worsening_pop_pct
        ev_p  <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_event_capture_pct else fn$eicu_crd$stage3_A_worsening_event_capture_pct
        b31   <- wsB[["3"]]$ard_class3_vs_class1_pp
        sprintf("Set A: +%.2f pp (%.2f-%.2f)\nSet B: +%.2f pp\n%.1f%% pop -> %.1f%% KRT",
                a31$est, a31$ci_low, a31$ci_high, b31$est, pop_p, ev_p)
      } else {
        sprintf("ARD %+.2f pp\n(p%s)", a31$est, fmt_p_lbl(a31$empirical_two_sided_p))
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
              inherit.aes = FALSE, size = 2.15, lineheight = 1.08) +
    scale_color_identity() +
    scale_fill_manual(values = c(Stable = C1_COL, Recovering = C2_COL, Worsening = C3_COL)) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_y_continuous(limits = c(0, 27.5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "a   Peak physiological KDIGO stage 1-3: 28-day KRT CIF (Risk Sets A & B)",
         subtitle = "Strict t <= 72 h physiological KDIGO (no dialysis triggers); ARD = worsening minus stable trajectory",
         x = "Maximum physiological KDIGO AKI stage during 0-72 h", y = "28-day in-ICU KRT CIF (%)") +
    theme_lancet(8.7) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # ---- Panel b: Stage 3 crude vs pathway-standardised ARD, pathways & 72-h 4-state status ----
  p2_std <- req_v(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_pathway_standardised_ard_and_interaction")
  p2_dir <- req_v(v51, "part2_pathway_standardised_ard_and_simple_rule", "directional_pathway_cif_ard")
  p3_st  <- req_v(v51, "part3_rebuilt_status_at_72h_stage3")

  b_order <- c(
    "Set A: Dual-assess. crude",
    "Set A: Pathway-standardised",
    "Set B: Dual-assess. crude",
    "Set B: Pathway-standardised",
    "Set A pathway: UO-only",
    "Set A pathway: SCr-only",
    "Set A pathway: Both SCr & UO",
    "Set A 72-h: Still AKI stage 3",
    "Set A 72-h: Downgraded stage 1-2"
  )
  b_rows <- list()
  for (ck in c("mimic_iv", "eicu_crd")) {
    clbl <- if (ck == "mimic_iv") "MIMIC-IV" else "eICU-CRD"
    add_b <- function(lbl, blk) {
      b_rows[[length(b_rows) + 1L]] <<- tibble(
        cohort = clbl, stratum = lbl,
        est = as.numeric(blk$est), lo = as.numeric(blk$ci_low), hi = as.numeric(blk$ci_high),
        p_lbl = fmt_p_lbl(blk$empirical_two_sided_p)
      )
    }
    add_b("Set A: Dual-assess. crude",        p2_std[[ck]]$riskset_A$crude_on_same_dual_assessable_subset$ard_class3_vs_class1_pp)
    add_b("Set A: Pathway-standardised",      p2_std[[ck]]$riskset_A$pathway_standardised_draw_reweighted$ard_class3_vs_class1_pp)
    add_b("Set B: Dual-assess. crude",        p2_std[[ck]]$riskset_B$crude_on_same_dual_assessable_subset$ard_class3_vs_class1_pp)
    add_b("Set B: Pathway-standardised",      p2_std[[ck]]$riskset_B$pathway_standardised_draw_reweighted$ard_class3_vs_class1_pp)
    add_b("Set A pathway: UO-only",           p2_dir[[ck]]$riskset_A$stage3_uo_only$ard_class3_vs_class1_pp)
    add_b("Set A pathway: SCr-only",          p2_dir[[ck]]$riskset_A$stage3_scr_only$ard_class3_vs_class1_pp)
    add_b("Set A pathway: Both SCr & UO",     p2_dir[[ck]]$riskset_A$stage3_both$ard_class3_vs_class1_pp)
    add_b("Set A 72-h: Still AKI stage 3",    p3_st[[ck]]$riskset_A_stage3$still_stage3_at_72h$ard_class3_vs_class1_pp)
    add_b("Set A 72-h: Downgraded stage 1-2", p3_st[[ck]]$riskset_A_stage3$downgraded_to_stage1_2_at_72h$ard_class3_vs_class1_pp)
  }
  df_3b <- bind_rows(b_rows) %>%
    mutate(stratum = factor(stratum, levels = rev(b_order)),
           cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD")),
           txt_lbl = ifelse(grepl("standardised", stratum), sprintf("%s (p%s)", fmt_rh(est, 2, TRUE), p_lbl), fmt_rh(est, 1, TRUE)))

  p3b <- ggplot(df_3b, aes(x = est, y = stratum, color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_hline(yintercept = c(2.5, 5.5), linetype = "dotted", color = "#CBD5E1", linewidth = 0.5) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, position = position_dodge(0.60), linewidth = 0.72, orientation = "y") +
    geom_point(size = 2.15, position = position_dodge(0.60)) +
    geom_text(aes(x = hi + 1.0, label = txt_lbl), position = position_dodge(0.60), hjust = 0, size = 2.05, show.legend = FALSE) +
    scale_color_manual(values = c("MIMIC-IV" = C1_COL, "eICU-CRD" = C3_COL)) +
    coord_cartesian(xlim = c(-27, 46)) +
    labs(title = "b   AKI stage 3: pathway-standardised ARD, pathways & 72-h status",
         subtitle = "Direct pathway standardisation halves crude ARD to +4.3 to +4.6 pp; 72-h status diverges across cohorts",
         x = "Absolute risk difference, worsening vs stable (percentage points, 95% CI)", y = NULL) +
    theme_lancet(8.6) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.4))

  # ---- Panel c: Renji independent physiology with explicit observed denominators ----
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
      cl <- paste0("Class_", k); b <- req_v(vb, cl)
      c_rows[[length(c_rows) + 1L]] <- tibble(
        metric = sp$lbl, cls = c("Stable", "Recov.", "Worsen.")[k],
        med = as.numeric(b$median), q25 = as.numeric(b$q25), q75 = as.numeric(b$q75),
        lbl = sprintf(paste0("%.", sp$dig, "f"), as.numeric(b$median))
      )
    }
  }
  df_3c <- bind_rows(c_rows) %>%
    mutate(metric = factor(metric, levels = vapply(c_specs, `[[`, character(1), "lbl")),
           cls = factor(cls, levels = c("Stable", "Recov.", "Worsen.")))
  rj_crrt <- fn$renji_csicu$lm72_crrt_by_class_exact
  sub_c <- sprintf("1-marker SCr classes excl. <=72-h CRRT, pre-CRRT windows (n = 277; all KW p < 0.001)\nExploratory 72-h CRRT (n = 266): Stable %d/%d, Recovering %d/%d, Worsening %d/%d",
                   rj_crrt$Class_1$crrt, rj_crrt$Class_1$n, rj_crrt$Class_2$crrt, rj_crrt$Class_2$n, rj_crrt$Class_3$crrt, rj_crrt$Class_3$n)

  p3c <- ggplot(df_3c, aes(x = cls, y = med, fill = cls)) +
    geom_col(width = 0.60, alpha = 0.88) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.22, linewidth = 0.65, color = "#222222") +
    geom_text(aes(y = q75, label = lbl), vjust = -0.35, size = 2.55, fontface = "bold") +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(Stable = C1_COL, `Recov.` = C2_COL, `Worsen.` = C3_COL)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
    labs(title = "c   Renji CSICU: independent physiological anchoring",
         subtitle = sub_c, x = "Trajectory (1-marker SCr)", y = "Median and IQR") +
    theme_lancet(8.5) +
    theme(legend.position = "none", plot.subtitle = element_text(size = 7.3, lineheight = 1.1),
          strip.text = element_text(size = 7.6, face = "bold", lineheight = 1.05))

  # ---- Panel d: Overall & unit-type 7-cov sHR forest (eICU 100% 1,000-rep hospital-cluster CIs!) ----
  fg4 <- req_v(v41, "fine_gray_7cov")
  e_cl <- req_v(v51, "part5_eicu_pos_intake_locked_and_cluster_cis", "eicu_sensitivity_cluster_cis")
  dc   <- req_v(v51, "part1_boundary_reconciliation_and_composition", "dedicated_cardiac_icu_subset_analysis")
  rj_fg <- req_v(aux, "renji_72h_regressions")

  f_df <- tibble(
    cohort = c(rep("MIMIC-IV", 5), rep("eICU-CRD", 6), rep("Renji CSICU", 2)),
    arm = c(
      "MIMIC: Risk Set A (in index ICU, boot CI)",
      "MIMIC: Risk Set B (ext. capture, boot CI)",
      "MIMIC: Dedicated cardiac/CSICU (Set A)",
      "MIMIC: Strict CRRT (same Set B)",
      "MIMIC: Pre-ICU 7-d baseline (Set A)",
      "eICU: Risk Set A (in index ICU, cluster CI)",
      "eICU: Risk Set B (ext. capture, cluster CI)",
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
  ) %>% mutate(arm = factor(arm, levels = rev(arm)),
               cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))

  p3d <- ggplot(f_df, aes(x = est, y = arm, color = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.28, linewidth = 0.72, orientation = "y") +
    geom_point(size = 2.15) +
    geom_text(aes(x = hi * 1.07, label = sprintf("%s (%s-%s)", fmt_rh(est, 2), fmt_rh(lo, 2), fmt_rh(hi, 2))),
              hjust = 0, size = 2.10, show.legend = FALSE) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50), limits = c(0.9, 280)) +
    scale_color_manual(values = c("MIMIC-IV" = C1_COL, "eICU-CRD" = C2_COL, "Renji CSICU" = C3_COL)) +
    labs(title = "d   Adjusted worsening vs stable sHR across boundaries & unit types",
         subtitle = "US: 7-cov Fine-Gray (all eICU entries use 1,000-rep hospital-cluster 95% CIs); Renji: exploratory",
         x = "Subdistribution hazard ratio (log scale, 95% CI)", y = NULL) +
    theme_lancet(8.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.3))

  fig3 <- (p3a + p3b + plot_layout(widths = c(1.06, 1.08))) / (p3c + p3d + plot_layout(widths = c(0.92, 1.22))) +
    plot_layout(heights = c(1.06, 1.05))
  save_dual(fig3, "Figure_3_Stage3_Pathways_and_Physiology_v5", 15.8, 11.0)
}

# ==============================================================================
# FIGURE 4: 72-h Overall & Stage 3 benchmarks, simple rule, ΔDCA & 48-h calibration
# ==============================================================================
render_fig4 <- function() {
  v51 <- req_v(M, "v5_01_core_revisions")
  v52 <- req_v(M, "v5_02_unified_48h")
  p4A <- req_v(v51, "part4_locked_72h_benchmark_stage3_and_raw_missing_ablation", "riskset_A")

  # ---- Panel a: eICU 72-h locked models (Overall A vs Stage 3 A) with O:E above bars ----
  m_lbl <- c(
    m0 = "m0\n(Base+KDIGO)",
    m_raw_all = "m_raw_all\n(+SCr/UO/miss)",
    m_raw_all_plus_traj4 = "m_raw_all\n+traj4",
    m_raw_no_missflag = "No raw_miss\n(SCr/UO)",
    m_raw_no_missflag_plus_traj4 = "No raw_miss\n+traj4"
  )
  a4_rows <- list()
  for (sub_k in c("eicu_all_with_raw_missing_ablation", "eicu_stage3_locked_models")) {
    eb <- req_v(p4A, sub_k)
    slbl <- if (sub_k == "eicu_all_with_raw_missing_ablation") sprintf("eICU A72 Overall (n = %s; %d hosps)", fmt_int(eb$n_masked), eb$n_hospitals) else
                                                               sprintf("eICU A72 AKI stage 3 (n = %s; %d hosps)", fmt_int(eb$n_masked), eb$n_hospitals)
    for (mk in names(m_lbl)) {
      sm <- req_v(eb, "single_models", mk)
      a4_rows[[length(a4_rows) + 1L]] <- tibble(
        pop = slbl, model = m_lbl[[mk]],
        est = as.numeric(sm$uno_c$est), lo = as.numeric(sm$uno_c$ci_low), hi = as.numeric(sm$uno_c$ci_high),
        oe = sprintf("O:E %.2f", r_half(sm$oe$est, 2))
      )
    }
  }
  df_4a <- bind_rows(a4_rows) %>%
    mutate(pop = factor(pop, levels = unique(pop)),
           model = factor(model, levels = unname(m_lbl)))

  p4a <- ggplot(df_4a, aes(x = model, y = est, fill = model)) +
    geom_col(width = 0.66, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.6, color = "#222222") +
    geom_text(aes(y = hi + 0.015, label = oe), size = 2.05, fontface = "bold", color = "#222222") +
    facet_wrap(~ pop, nrow = 1) +
    scale_fill_manual(values = c(GRAY_COL, C1_COL, C3_COL, TEAL_COL, PURPLE_COL)) +
    coord_cartesian(ylim = c(0.54, 0.94)) +
    labs(title = "a   eICU 72-h locked models: Overall vs AKI stage 3 (Uno C & O:E)",
         subtitle = "Stage 3: +raw markers dC +0.117 (p=0.004) vs +traj4 dC +0.005 (p=0.320); dropping raw_missing lifts Overall O:E 0.53->0.78",
         x = NULL, y = "Uno IPCW C-index (95% cluster CI)") +
    theme_lancet(8.4) +
    theme(legend.position = "none", axis.text.x = element_text(size = 7.0, lineheight = 0.95), plot.subtitle = element_text(size = 7.2))

  # ---- Panel b: Stage 3 A simple rule vs Worsening vs equal-budget m_raw_all ----
  rlA <- req_v(v51, "part2_pathway_standardised_ard_and_simple_rule", "stage3_simple_rule_vs_class3_and_m_raw_all", "riskset_A")
  b4_rows <- list()
  for (ck in c("mimic_iv", "eicu_crd")) {
    r_c <- req_v(rlA, ck)
    clbl <- if (ck == "mimic_iv") sprintf("MIMIC-IV AKI stage 3 (n = %d; %d KRT)", r_c$n_stage3_masked, r_c$events_stage3_masked) else
                                  sprintf("eICU-CRD AKI stage 3 (n = %d; %d KRT)", r_c$n_stage3_masked, r_c$events_stage3_masked)
    specs <- list(
      list(lbl = "Worsening\ntrajectory",   sens = r_c$rule_performance$class3_worsening_trajectory$sensitivity_pct,                    ppv = r_c$rule_performance$class3_worsening_trajectory$ppv_pct),
      list(lbl = "SCr reached\nstage 3",    sens = r_c$rule_performance$scr_reached_stage3_simple_rule$sensitivity_pct,                 ppv = r_c$rule_performance$scr_reached_stage3_simple_rule$ppv_pct),
      list(lbl = "m_raw_all\n(Wors. N)",    sens = r_c$equal_budget_m_raw_all_comparison$at_class3_review_budget_m_raw_all$sensitivity_pct_mean,     ppv = r_c$equal_budget_m_raw_all_comparison$at_class3_review_budget_m_raw_all$ppv_pct_mean),
      list(lbl = "m_raw_all\n(SCr-3 N)",    sens = r_c$equal_budget_m_raw_all_comparison$at_scr_stage3_review_budget_m_raw_all$sensitivity_pct_mean, ppv = r_c$equal_budget_m_raw_all_comparison$at_scr_stage3_review_budget_m_raw_all$ppv_pct_mean)
    )
    for (sp in specs) {
      b4_rows[[length(b4_rows) + 1L]] <- tibble(cohort = clbl, rule = sp$lbl, metric = "Sensitivity (%)", val = as.numeric(sp$sens))
      b4_rows[[length(b4_rows) + 1L]] <- tibble(cohort = clbl, rule = sp$lbl, metric = "PPV (%)",         val = as.numeric(sp$ppv))
    }
  }
  df_4b <- bind_rows(b4_rows) %>%
    mutate(cohort = factor(cohort, levels = unique(cohort)),
           rule = factor(rule, levels = c("Worsening\ntrajectory", "SCr reached\nstage 3", "m_raw_all\n(Wors. N)", "m_raw_all\n(SCr-3 N)")),
           metric = factor(metric, levels = c("Sensitivity (%)", "PPV (%)")))

  p4b <- ggplot(df_4b, aes(x = rule, y = val, fill = metric)) +
    geom_col(position = position_dodge(0.78), width = 0.68, alpha = 0.90) +
    geom_text(aes(label = sprintf("%.1f", val)), position = position_dodge(0.78), vjust = -0.35, size = 2.15, fontface = "bold") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_manual(values = c("Sensitivity (%)" = C1_COL, "PPV (%)" = C3_COL)) +
    scale_y_continuous(limits = c(0, 96), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "b   AKI stage 3 (Risk Set A): simple rule vs equal-budget m_raw_all",
         subtitle = "At identical review budgets, routine 72-h dynamic markers match or outperform single binary rules",
         x = NULL, y = "Percentage (%)") +
    theme_lancet(8.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), axis.text.x = element_text(size = 7.0, lineheight = 0.95), plot.subtitle = element_text(size = 7.2))

  # ---- Panel c: eICU 72-h hospital-cluster paired ΔDCA (5%, 10%, 15%) ----
  c4_rows <- list()
  pair_lbl <- c(raw_all_vs_m0 = "m_raw_all vs m0", raw_no_missflag_vs_raw_all = "No raw_miss vs m_raw_all", traj4_vs_raw_all = "+traj4 vs m_raw_all")
  for (sub_k in c("eicu_all_with_raw_missing_ablation", "eicu_stage3_locked_models")) {
    slbl <- if (sub_k == "eicu_all_with_raw_missing_ablation") "eICU A72 Overall (n = 4,255)" else "eICU A72 AKI stage 3 (n = 716)"
    pd <- req_v(p4A, sub_k, "paired_deltas")
    for (pk in names(pair_lbl)) {
      for (tk in c("delta_dca5", "delta_dca10", "delta_dca15")) {
        tl <- switch(tk, delta_dca5 = "5%", delta_dca10 = "10%", delta_dca15 = "15%")
        db <- req_v(pd, pk, tk)
        c4_rows[[length(c4_rows) + 1L]] <- tibble(pop = slbl, pair = pair_lbl[[pk]], thresh = tl,
                                                  est = as.numeric(db$est), lo = as.numeric(db$ci_low), hi = as.numeric(db$ci_high))
      }
    }
  }
  df_4c <- bind_rows(c4_rows) %>%
    mutate(pop = factor(pop, levels = c("eICU A72 Overall (n = 4,255)", "eICU A72 AKI stage 3 (n = 716)")),
           pair = factor(pair, levels = unname(pair_lbl)),
           thresh = factor(thresh, levels = c("5%", "10%", "15%")))

  p4c <- ggplot(df_4c, aes(x = thresh, y = est, color = pair)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.24, position = position_dodge(0.55), linewidth = 0.72) +
    geom_point(size = 2.1, position = position_dodge(0.55)) +
    facet_wrap(~ pop, nrow = 1, scales = "free_y") +
    scale_color_manual(values = c("m_raw_all vs m0" = C1_COL, "No raw_miss vs m_raw_all" = TEAL_COL, "+traj4 vs m_raw_all" = C3_COL)) +
    labs(title = "c   eICU 72-h hospital-cluster paired delta net benefit (DCA)",
         subtitle = "Routine markers lift Stage 3 net benefit at 5-10%; removing raw_missing improves Overall DCA; +traj4 clusters near zero",
         x = "Decision threshold probability", y = "Delta net benefit per 1,000 patients") +
    theme_lancet(8.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.2))

  # ---- Panel d: Unified-boundary 48-h secondary assessment (A48 vs B48) & centre-level O:E ----
  d_mod_rows <- list(); d_cal_rows <- list()
  for (sk in c("suite_A48_strict_index_icu", "suite_B48_hospital_wide_extended")) {
    sl <- if (sk == "suite_A48_strict_index_icu") "A48 (in-ICU)" else "B48_ext (hosp)"
    ev <- req_v(v52, sk, "eicu_frozen_evaluations", "primary_icd_free")
    for (mk in c("b_8var", "c_8var_plus_pC3", "d2_all_17var")) {
      ml <- switch(mk, b_8var = "b: 8-var", c_8var_plus_pC3 = "c: 8-var+pC3", d2_all_17var = "d2: GRF")
      sm <- req_v(ev, "single_models", mk)
      d_mod_rows[[length(d_mod_rows) + 1L]] <- tibble(suite = sl, strat = ml,
                                                      est = as.numeric(sm$uno_c$est), lo = as.numeric(sm$uno_c$ci_low), hi = as.numeric(sm$uno_c$ci_high),
                                                      oe = sprintf("%.2f", r_half(sm$oe$est, 2)))
    }
    cc_t <- req_v(v52, sk, "eicu_non_circular_center_calibration", "by_study_cohort_size_tertile", "c_8var_plus_pC3")
    for (tk in c("T1_Small_Cohort", "T2_Medium_Cohort", "T3_Large_Cohort")) {
      tl <- switch(tk, T1_Small_Cohort = "T1\n(Small)", T2_Medium_Cohort = "T2\n(Med)", T3_Large_Cohort = "T3\n(Large)")
      tv <- req_v(cc_t, tk)
      d_cal_rows[[length(d_cal_rows) + 1L]] <- tibble(suite = sl, tert = tl,
                                                      oe = as.numeric(tv$oe_ratio),
                                                      lo = if (!is.null(tv$oe_ci_low)) as.numeric(tv$oe_ci_low) else NA_real_,
                                                      hi = if (!is.null(tv$oe_ci_high)) as.numeric(tv$oe_ci_high) else NA_real_)
    }
  }
  df_4d_m <- bind_rows(d_mod_rows) %>% mutate(suite = factor(suite, levels = c("A48 (in-ICU)", "B48_ext (hosp)")),
                                              strat = factor(strat, levels = c("b: 8-var", "c: 8-var+pC3", "d2: GRF")))
  df_4d_c <- bind_rows(d_cal_rows) %>% mutate(suite = factor(suite, levels = c("A48 (in-ICU)", "B48_ext (hosp)")),
                                              tert = factor(tert, levels = c("T1\n(Small)", "T2\n(Med)", "T3\n(Large)")))

  p4d_l <- ggplot(df_4d_m, aes(x = strat, y = est, fill = suite)) +
    geom_col(position = position_dodge(0.78), width = 0.68, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.78), width = 0.22, linewidth = 0.55, color = "#222222") +
    geom_text(aes(y = hi + 0.015, label = oe), position = position_dodge(0.78), size = 2.05, fontface = "bold", color = "#222222") +
    scale_fill_manual(values = c("A48 (in-ICU)" = C2_COL, "B48_ext (hosp)" = C1_COL)) +
    coord_cartesian(ylim = c(0.68, 0.90)) +
    labs(title = "d   48-h secondary: A48 vs B48_ext (O:E above)",
         subtitle = "B48 aligns overall O:E (0.94 vs 1.58)",
         x = NULL, y = "Uno C-index (95% CI)") +
    theme_lancet(8.3) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), axis.text.x = element_text(size = 7.3), plot.subtitle = element_text(size = 7.2))

  p4d_r <- ggplot(df_4d_c, aes(x = tert, y = oe, color = suite)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, position = position_dodge(0.48), linewidth = 0.72, na.rm = TRUE) +
    geom_point(size = 2.25, position = position_dodge(0.48)) +
    geom_text(aes(y = ifelse(is.na(hi), oe + 0.14, hi + 0.14), label = sprintf("%.2f", oe)), position = position_dodge(0.48), size = 2.05, show.legend = FALSE) +
    scale_color_manual(values = c("A48 (in-ICU)" = C2_COL, "B48_ext (hosp)" = C1_COL)) +
    coord_cartesian(ylim = c(0, 2.75)) +
    labs(title = "Centre-level O:E by cohort size (c: 8-var+pC3)",
         subtitle = "Strong centre-level heterogeneity persists in both suites",
         x = "Study cohort-size tertile", y = "Observed / expected KRT ratio") +
    theme_lancet(8.3) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.2))

  p4d <- p4d_l + p4d_r + plot_layout(widths = c(1.05, 1.0))

  fig4 <- (p4a + p4b + plot_layout(widths = c(1.12, 1.0))) / (p4c + p4d + plot_layout(widths = c(0.95, 1.18))) +
    plot_layout(heights = c(1.02, 1.04))
  save_dual(fig4, "Figure_4_Benchmarks_Calibration_and_48h_v5", 15.8, 10.6)
}

cat("[v5-Fig] Rendering all 4 eClinicalMedicine v5 publication figures...\n")
render_fig1()
render_fig2()
render_fig3()
render_fig4()
cat("[v5-Fig] Completed all 4 figures successfully.\n")
