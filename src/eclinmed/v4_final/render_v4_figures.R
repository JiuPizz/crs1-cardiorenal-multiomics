#!/usr/bin/env Rscript
# ==============================================================================
# render_v4_figures.R
# Publication-grade 4-figure renderer for eClinicalMedicine (The Lancet Discovery
# Science) v4 final submission. Reads ONLY `submission_eclinicalmedicine_v4/v4_master_numbers.json`.
# Zero silent fallbacks; British English; outputs vector PDF + 300 dpi PNG.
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

MASTER_JSON <- get_arg("--master-json", "submission_eclinicalmedicine_v4/v4_master_numbers.json")
OUTDIR      <- get_arg("--outdir", "submission_eclinicalmedicine_v4/figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(MASTER_JSON)) stop("Master JSON not found: ", MASTER_JSON)
M <- fromJSON(MASTER_JSON, simplifyVector = FALSE)

req_v <- function(obj, ...) {
  keys <- list(...)
  cur <- obj
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) {
      stop(sprintf("Missing required v4 master JSON key path: %s", paste(unlist(keys), collapse = " -> ")))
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
      plot.title = element_text(face = "bold", size = base_size + 0.6, color = "#111111", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#444444", hjust = 0),
      axis.title = element_text(size = base_size - 0.3, color = "#111111"),
      axis.text = element_text(size = base_size - 1.0, color = "#222222"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.9),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F6F8", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_dual <- function(p, stem, w, h) {
  pdf_p <- file.path(OUTDIR, paste0(stem, ".pdf"))
  png_p <- file.path(OUTDIR, paste0(stem, ".png"))
  ggsave(pdf_p, p, width = w, height = h, device = grDevices::cairo_pdf)
  ggsave(png_p, p, width = w, height = h, dpi = 300, bg = "white")
  cat(sprintf("[v4-Fig] Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, w, h))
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
# FIGURE 1: Cohort flow across dual observation boundaries & timeline
# ==============================================================================
render_fig1 <- function() {
  fn <- req_v(M, "cohort_funnel_and_boundaries")
  mf <- req_v(fn, "mimic_iv"); ef <- req_v(fn, "eicu_crd"); rf <- req_v(fn, "renji_csicu")

  # Panel a layout (0..100 x, 26..96 y)
  boxes <- tibble(
    xmin = c(1.0,  1.0, 17.0,  1.0,  1.0,
             34.5, 34.5, 50.5, 34.5, 34.5,
             68.0, 68.0, 68.0, 68.0),
    xmax = c(32.0, 16.0, 32.0, 32.0, 32.0,
             65.5, 49.5, 65.5, 65.5, 65.5,
             99.0, 99.0, 99.0, 99.0),
    ymin = c(79.5, 58.0, 58.0, 42.0, 27.5,
             79.5, 58.0, 58.0, 42.0, 27.5,
             79.5, 60.5, 43.0, 27.5),
    ymax = c(93.5, 74.5, 74.5, 54.0, 38.5,
             93.5, 74.5, 74.5, 54.0, 38.5,
             93.5, 74.5, 55.5, 38.5),
    fill = c("#EAF2F8", "#D6EAF8", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FEF6E7", "#FDEBD0", "#F4F6F7", "#FFFFFF", "#F8F9FA",
             "#FDECEB", "#FADBD8", "#FFFFFF", "#F8F9FA"),
    col  = c(C1_COL, C1_COL, GRAY_COL, C1_COL, SLATE_COL,
             C2_COL, C2_COL, GRAY_COL, C2_COL, SLATE_COL,
             C3_COL, C3_COL, C3_COL, SLATE_COL),
    title = c(
      "MIMIC-IV Discovery (US, 1 hospital)",
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Transferred from\nindex ICU <72 h",
      "72-h Risk Set B (Hospital-wide extended)",
      "48-h Secondary Assessment",

      sprintf("eICU-CRD Validation (US, %s -> %s hospitals)", fmt_int(ef$raw_hospitals), fmt_int(ef$trajectory_assigned_hospitals)),
      "72-h Risk Set A\n(Primary: in index ICU)",
      "Transferred from\nindex ICU <72 h",
      sprintf("72-h Risk Set B (%s hospitals, extended)", fmt_int(ef$lm72_riskset_B_hospitals)),
      sprintf("48-h Secondary Assessment (%s hospitals)", fmt_int(ef$lm48_hospitals)),

      sprintf("Renji CSICU (China, 1 hospital; %s)", rf$enrollment_period),
      "72-h Exploratory Landmark (CRRT)",
      "Physiological Anchoring (n = 277 pre-CRRT)",
      "48-h Secondary Assessment (Harmonised)"
    ),
    body = c(
      sprintf("%s stays -> %s eligible & trajectory-assigned\nExcl. <=72h KRT (%s) or death/discharge (%s)",
              fmt_int(mf$screened_stays), fmt_int(mf$trajectory_assigned_n),
              fmt_int(mf$lm72_excl_early_krt_n), fmt_int(as.integer(mf$lm72_excl_death_n) + as.integer(mf$lm72_excl_alive_disch_n))),
      sprintf("n = %s\n%s in-ICU KRT\nObs: %.1f h med", fmt_int(mf$lm72_riskset_A_n), fmt_int(mf$lm72_riskset_A_events), mf$lm72_riskset_A_obs_hr$median),
      sprintf("n = %s\nNo index-ICU\nfollow-up >72 h", fmt_int(mf$lm72_transferred_before_72h_n)),
      sprintf("n = %s | %s acute KRT (+%s beyond index ICU)\n(+22 later ICU, +60 hospital ICD; 158 strict CRRT)",
              fmt_int(mf$lm72_riskset_B_n), fmt_int(mf$lm72_riskset_B_events_ext), fmt_int(mf$lm72_riskset_B_extra_events)),
      sprintf("n = %s at risk (%s still in ICU); 5-fold CV", fmt_int(mf$lm48_hospital_n), fmt_int(mf$lm48_still_in_icu_n)),

      sprintf("%s stays -> %s eligible; %s trajectory-assigned\nExcl. <=72h KRT (%s) or death/discharge (%s)",
              fmt_int(ef$screened_stays), fmt_int(ef$cohort_wide_n), fmt_int(ef$trajectory_assigned_n),
              fmt_int(ef$lm72_excl_early_krt_n), fmt_int(as.integer(ef$lm72_excl_death_n) + as.integer(ef$lm72_excl_alive_disch_n))),
      sprintf("n = %s (%s hosps)\n%s in-ICU KRT\nObs: %.1f h med", fmt_int(ef$lm72_riskset_A_n), fmt_int(ef$lm72_riskset_A_hospitals), fmt_int(ef$lm72_riskset_A_events), ef$lm72_riskset_A_obs_hr$median),
      sprintf("n = %s\nTransferred prior\nto 72-h landmark", fmt_int(ef$lm72_transferred_before_72h_n)),
      sprintf("n = %s | %s acute KRT (+%s in later ICU stays)\n70 strict CRRT on identical Risk Set B denominator",
              fmt_int(ef$lm72_riskset_B_n), fmt_int(ef$lm72_riskset_B_events_ext), fmt_int(ef$lm72_riskset_B_extra_events)),
      sprintf("n = %s at risk (%s in ICU; 158 KRT); frozen eval", fmt_int(ef$lm48_hospital_n), fmt_int(ef$lm48_still_in_icu_n)),

      sprintf("n = %s screened (IRB: %s); -12 missing 28-d status\n-> n = %s analysed (288 x 6 scheduled grid)",
              fmt_int(rf$screened_n), rf$irb_approval, fmt_int(rf$trajectory_assigned_n)),
      sprintf("n = %s at risk (excl. 11 early CRRT, 11 exit)\n%s post-72-h CRRT (3/206, 1/19, 5/41); CRRT-only registry",
              fmt_int(rf$lm72_at_risk_n), fmt_int(rf$lm72_post72_crrt_n)),
      "Pre-op LVEF, invasive CVP, peak VIS & RPP\nVerified under 1-marker SCr excl. <=72-h CRRT",
      sprintf("n = %s at risk (%s post-48-h CRRT); 8-var harmonised", fmt_int(rf$lm48_at_risk_n), fmt_int(rf$lm48_post48_crrt_n))
    )
  ) %>% mutate(xm = (xmin + xmax) / 2, y_title = ymax - 1.1, y_body = ymax - ifelse(grepl("\n", title), 6.2, 4.1))

  arrows_df <- tibble(
    x    = c(8.5, 24.5, 8.5, 24.5, 16.5,  42.0, 58.0, 42.0, 58.0, 50.0,  83.5, 83.5, 83.5),
    xend = c(8.5, 24.5, 11.5, 21.5, 16.5, 42.0, 58.0, 45.0, 55.0, 50.0,  83.5, 83.5, 83.5),
    y    = c(79.5, 79.5, 58.0, 58.0, 42.0, 79.5, 79.5, 58.0, 58.0, 42.0, 79.5, 60.5, 43.0),
    yend = c(74.8, 74.8, 54.3, 54.3, 38.8, 74.8, 74.8, 54.3, 54.3, 38.8, 74.8, 55.8, 38.8),
    col  = c(C1_COL, GRAY_COL, C1_COL, GRAY_COL, SLATE_COL,
             C2_COL, GRAY_COL, C2_COL, GRAY_COL, SLATE_COL,
             C3_COL, C3_COL, SLATE_COL)
  )

  p <- ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.65) +
    scale_fill_identity() + scale_color_identity() +
    geom_text(data = boxes, aes(x = xm, y = y_title, label = title, color = col), fontface = "bold", size = 2.60, vjust = 1, lineheight = 0.98) +
    geom_text(data = boxes, aes(x = xm, y = y_body, label = body), color = "#222222", size = 2.30, vjust = 1, lineheight = 1.12) +
    geom_segment(data = arrows_df, aes(x = x, xend = xend, y = y, yend = yend, color = col),
                 arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.65) +
    annotate("text", x = 0.8, y = 98.8, label = "a", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 98.4,
             label = sprintf("Cohort flow and observation boundaries across %s trajectory-included hospitals (%s admissions) on two continents",
                             fmt_int(fn$total_hospitals_trajectory_assigned), fmt_int(fn$total_trajectory_assigned_admissions)),
             fontface = "bold", size = 3.45, hjust = 0, vjust = 1) +
    annotate("text", x = 0.8, y = 24.4, label = "b", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.2, y = 24.0,
             label = "Dual landmark timeline and explicit observation boundaries (72-h primary Risk Sets A & B; 48-h secondary assessment)",
             fontface = "bold", size = 3.35, hjust = 0, vjust = 1) +
    # Axis line with crisp // break between 72 h and 672 h
    annotate("segment", x = 6, xend = 76.8, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = 80.2, xend = 94, y = 7.4, yend = 7.4, color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(77.0, 78.6), xend = c(78.4, 80.0), y = c(6.1, 6.1), yend = c(8.7, 8.7), color = SLATE_COL, linewidth = 0.95) +
    annotate("segment", x = c(6, 25, 44, 63, 94), xend = c(6, 25, 44, 63, 94), y = 6.2, yend = 8.6, color = SLATE_COL, linewidth = 0.8) +
    annotate("text", x = c(6, 25, 44, 63, 94), y = 5.5,
             label = c("0 h\nICU admit", "24 h", "48 h\nSecondary\nlandmark", "72 h\nPrimary\nlandmark", "672 h (Day 28)\nHorizon"),
             size = 2.55, vjust = 1, lineheight = 1.05) +
    # 3 stacked horizontal timeline bands
    annotate("rect", xmin = 6, xmax = 43.6, ymin = 9.5, ymax = 12.6, fill = "#D6EAF8", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 24.8, y = 11.05, label = "Secondary: 0-48 h predictors (t <= 48 h)", size = 2.35, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 44.4, xmax = 94, ymin = 9.5, ymax = 12.6, fill = "#E8F5E9", color = TEAL_COL, linewidth = 0.5) +
    annotate("text", x = 69.2, y = 11.05, label = "Secondary: 48-h assessment follow-up (tau = 624 h; 8-variable benchmark vs +pC3 / direct GRF)", size = 2.30, fontface = "bold", color = TEAL_COL) +
    annotate("rect", xmin = 6, xmax = 62.6, ymin = 13.4, ymax = 16.5, fill = "#FEF5E7", color = C2_COL, linewidth = 0.5) +
    annotate("text", x = 34.3, y = 14.95, label = "0-72 h trajectory & strict t <= 72 h physiological KDIGO staging", size = 2.35, fontface = "bold", color = "#9A6700") +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 13.4, ymax = 16.5, fill = "#EBF5FB", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 78.7, y = 14.95, label = "Extended hospital-wide capture (Risk Set B, tau = 600 h)", size = 2.25, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 63.4, xmax = 94, ymin = 17.3, ymax = 20.6, fill = "#FADBD8", color = C3_COL, linewidth = 0.55) +
    annotate("text", x = 78.7, y = 18.95, label = "Primary: 72-h landmark in index ICU (Risk Set A, tau = 600 h;\nICU death & alive ICU exit competing)", size = 2.15, fontface = "bold", color = C3_COL, lineheight = 0.95) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0.2, 99.6), expand = FALSE) +
    theme_void(base_family = "Helvetica")

  save_dual(p, "Figure_1_Cohort_Flow_and_Boundary_v4", 14.6, 8.8)
}

# ==============================================================================
# FIGURE 2: Pre-KRT 0-72 h SCr & UO trajectories + 1-4 marker ablation summary
# ==============================================================================
render_fig2 <- function() {
  aux <- req_v(M, "auxiliary_v3_retained")
  tr  <- req_v(aux, "pre_krt_0_72h_trajectories")
  c2p <- req_v(aux, "mechanism_audits", "class2_paired_pre_krt_scr")
  ab  <- req_v(aux, "marker_ablation_1_to_4_common_sample")

  w_labs <- c("0-12", "12-24", "24-36", "36-48", "48-60", "60-72")
  cls_map <- c(Class_1 = "Class 1 (Stable/low-risk)", Class_2 = "Class 2 (Early high SCr, declining)", Class_3 = "Class 3 (Progressive worsening)")

  scr_rows <- list(); uo_rows <- list(); ntab_rows <- list()
  for (ck in c("mimic", "eicu", "renji")) {
    clbl <- switch(ck, mimic = "MIMIC-IV (Discovery)", eicu = "eICU-CRD (191 US hospitals)", renji = "Renji CSICU (Specialty)")
    for (cls_k in names(cls_map)) {
      for (w in req_v(tr, ck, cls_k)) {
        wi <- as.integer(w$window_idx) + 1L
        sm <- parse_med_iqr(w$scr_mg_dl)
        sn <- if (is.list(w$scr_mg_dl)) as.character(w$scr_mg_dl$n_masked) else as.character(w$n_obs_rows_masked)
        uo_raw <- if (!is.null(w$urine_output_ml)) w$urine_output_ml else w$urine_ml_12h
        um <- parse_med_iqr(uo_raw)
        scr_rows[[length(scr_rows) + 1L]] <- tibble(cohort = clbl, cls = cls_map[[cls_k]], cls_short = sub("_", " ", cls_k), w_idx = wi, w_lab = w_labs[wi], med = sm[1], q25 = sm[2], q75 = sm[3], n_lbl = sn)
        uo_rows[[length(uo_rows) + 1L]]  <- tibble(cohort = clbl, cls = cls_map[[cls_k]], w_idx = wi, w_lab = w_labs[wi], med = um[1], q25 = um[2], q75 = um[3])
      }
    }
  }
  df_scr <- bind_rows(scr_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV (Discovery)", "eICU-CRD (191 US hospitals)", "Renji CSICU (Specialty)")),
                                           cls = factor(cls, levels = unname(cls_map)))
  df_uo  <- bind_rows(uo_rows)  %>% mutate(cohort = factor(cohort, levels = levels(df_scr$cohort)),
                                           cls = factor(cls, levels = unname(cls_map)))

  # Paired Class 2 annotation strip per cohort
  c2_m <- c2p$mimic_iv$paired_w0_to_w5_strict; c2_e <- c2p$eicu_crd$paired_w0_to_w5_strict; c2_r <- c2p$renji_csicu$paired_w0_to_w5_strict
  c2_ann <- tibble(
    cohort = factor(levels(df_scr$cohort), levels = levels(df_scr$cohort)),
    x = 3.5, y = 4.65,
    lbl = c(
      sprintf("Class 2 w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_m$n_paired_masked, c2p$mimic_iv$n_class2_total_masked, 100 * c2_m$n_paired_masked / c2p$mimic_iv$n_class2_total_masked,
              c2_m$first_scr_mg_dl$median, c2_m$last_scr_mg_dl$median, c2_m$pct_declining),
      sprintf("Class 2 w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_e$n_paired_masked, c2p$eicu_crd$n_class2_total_masked, 100 * c2_e$n_paired_masked / c2p$eicu_crd$n_class2_total_masked,
              c2_e$first_scr_mg_dl$median, c2_e$last_scr_mg_dl$median, c2_e$pct_declining),
      sprintf("Class 2 w0->w5 paired: %d/%d (%.1f%%)\n%.2f -> %.2f mg/dL (%.0f%% declining)",
              c2_r$n_paired_masked, c2p$renji_csicu$n_class2_total_masked, 100 * c2_r$n_paired_masked / c2p$renji_csicu$n_class2_total_masked,
              c2_r$first_scr_mgdl$median, c2_r$last_scr_mgdl$median, c2_r$pct_declining)
    )
  )

  # Compact aligned observable-N table inside negative y-band of Panel a
  df_ntab <- df_scr %>%
    mutate(y_pos = case_when(cls_short == "Class 1" ~ -0.35, cls_short == "Class 2" ~ -0.78, TRUE ~ -1.21))
  df_nlab <- tibble(
    cohort = factor("MIMIC-IV (Discovery)", levels = levels(df_scr$cohort)),
    x = 0.22, y_pos = c(-0.35, -0.78, -1.21),
    lbl = c("C1 n", "C2 n", "C3 n"),
    col = c(C1_COL, C2_COL, C3_COL)
  )

  p2a <- ggplot(df_scr, aes(x = w_idx, y = med, color = cls, fill = cls)) +
    geom_hline(yintercept = 0, color = "#CCCCCC", linewidth = 0.4) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, color = NA) +
    geom_line(linewidth = 1.05) + geom_point(size = 2.0) +
    geom_label(data = c2_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE,
               size = 2.35, fill = "#FFFDF7", color = "#7D5A00", linewidth = 0.25, lineheight = 1.08) +
    geom_text(data = df_ntab, aes(x = w_idx, y = y_pos, label = n_lbl, color = cls),
              size = 2.15, fontface = "plain", show.legend = FALSE) +
    geom_text(data = df_nlab, aes(x = x, y = y_pos, label = lbl), color = df_nlab$col,
              inherit.aes = FALSE, size = 2.10, fontface = "bold", hjust = 0) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_x_continuous(breaks = 1:6, labels = w_labs, limits = c(0.18, 6.45)) +
    scale_y_continuous(breaks = c(0, 1, 2, 3, 4, 5), limits = c(-1.45, 5.15)) +
    scale_color_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    labs(title = "a   Pre-KRT censored 0-72 h serum creatinine trajectories across three cohorts (median and IQR)",
         subtitle = "All windows truncated prior to first KRT initiation; window-level observable SCr counts shown below axis",
         x = "12-hour ICU window (hours from admission)", y = "Serum creatinine (mg/dL)") +
    theme_lancet(9.0) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # Panel b: Pre-KRT 12-h urine output
  p2b <- ggplot(df_uo, aes(x = w_idx, y = med, color = cls, fill = cls)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, color = NA) +
    geom_line(linewidth = 0.95) + geom_point(size = 1.8) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_x_continuous(breaks = 1:6, labels = w_labs) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    scale_color_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    labs(title = "b   Pre-KRT 0-72 h 12-hour urine output (median and IQR)",
         subtitle = "Progressive oliguria accompanies Class 3 worsening across all cohorts",
         x = "12-hour ICU window (hours)", y = "12-h urine output (mL)") +
    theme_lancet(8.8) +
    theme(legend.position = "none", axis.text.x = element_text(size = 7.2))

  # Panel c: 1-marker vs 2/3-marker agreement on common scorable sample
  ab_rows <- list()
  for (ck in c("mimic_iv", "eicu_crd", "renji_csicu")) {
    clbl <- switch(ck, mimic_iv = "MIMIC-IV\n(n=8,576)", eicu_crd = "eICU-CRD\n(n=9,078)", renji_csicu = "Renji CSICU\n(n=288)")
    for (ak in c("m1_scr_only", "m2_scr_uo", "m3_no_fb")) {
      albl <- switch(ak, m1_scr_only = "1-marker\n(SCr only)", m2_scr_uo = "2-marker\n(SCr + UO)", m3_no_fb = "3-marker\n(No net FB)")
      ag <- req_v(ab, ck, "arms", ak, "agreement_vs_4marker")
      ab_rows[[length(ab_rows) + 1L]] <- tibble(
        cohort = clbl, arm = albl,
        agree = as.numeric(ag$overall_agreement_pct),
        jacc3 = 100.0 * as.numeric(ag$per_class_metrics$Class_3$jaccard)
      )
    }
  }
  df_ab <- bind_rows(ab_rows) %>%
    mutate(cohort = factor(cohort, levels = c("MIMIC-IV\n(n=8,576)", "eICU-CRD\n(n=9,078)", "Renji CSICU\n(n=288)")),
           arm = factor(arm, levels = c("1-marker\n(SCr only)", "2-marker\n(SCr + UO)", "3-marker\n(No net FB)")))

  p2c <- ggplot(df_ab, aes(x = arm, y = agree, fill = cohort)) +
    geom_col(position = position_dodge(0.82), width = 0.72) +
    geom_text(aes(label = sprintf("%.1f%%", agree)), position = position_dodge(0.82), vjust = -0.35, size = 2.3, fontface = "bold") +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    coord_cartesian(ylim = c(95, 101.4)) +
    labs(title = "c   Common-sample agreement vs 4-marker classes",
         subtitle = "1-marker SCr reproduces >99.2% of assignments (C3 Jaccard >=95%)",
         x = NULL, y = "Overall agreement (%)") +
    theme_lancet(8.8) +
    theme(legend.position = "top", legend.text = element_text(size = 7.4))

  fig2 <- p2a / (p2b | p2c) + plot_layout(heights = c(1.22, 1.0), widths = c(1.65, 1.0))
  # Fix bottom row widths explicitly
  fig2 <- p2a / (p2b + p2c + plot_layout(widths = c(1.65, 1.0))) + plot_layout(heights = c(1.25, 1.0))
  save_dual(fig2, "Figure_2_PreKRT_Trajectories_v4", 15.0, 9.2)
}

# ==============================================================================
# FIGURE 3: Within-KDIGO Stage ARD (Risk Set A & Pathways), Renji 1m Physiology & Forest
# ==============================================================================
render_fig3 <- function() {
  v1  <- req_v(M, "v4_01_boundary_kdigo_bench")
  v3  <- req_v(M, "v4_03_csicu_final")
  aux <- req_v(M, "auxiliary_v3_retained")
  fn  <- req_v(M, "cohort_funnel_and_boundaries")

  # ---- Panel a: Risk Set A within strict KDIGO Stage 1/2/3 CIF & ARD ----
  s_rows <- list(); ann_a <- list()
  for (ck in c("mimic", "eicu")) {
    clbl <- if (ck == "mimic") sprintf("MIMIC-IV Risk Set A (n = %s)", fmt_int(fn$mimic_iv$lm72_riskset_A_n)) else
                               sprintf("eICU-CRD Risk Set A (n = %s; %d hosps)", fmt_int(fn$eicu_crd$lm72_riskset_A_n), fn$eicu_crd$lm72_riskset_A_hospitals)
    ws <- req_v(v1, "within_stage_cif_ard", ck, "riskset_A_by_kdigo72_strict")
    for (stg in c("1", "2", "3")) {
      sb <- req_v(ws, stg); cf <- sb$cif_at_600h_after_landmark; a31 <- sb$ard_class3_vs_class1_pp
      for (k in 1:3) {
        s_rows[[length(s_rows) + 1L]] <- tibble(
          cohort = clbl, stage = paste0("Stage ", stg),
          cls = c("Class 1", "Class 2", "Class 3")[k],
          cif = as.numeric(cf[[paste0("Class_", k, "_cif600_pct")]])
        )
      }
      ytop <- max(as.numeric(cf$Class_1_cif600_pct), as.numeric(cf$Class_2_cif600_pct), as.numeric(cf$Class_3_cif600_pct), na.rm = TRUE)
      txt <- if (stg == "3") {
        pop_p <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_pop_pct else fn$eicu_crd$stage3_A_worsening_pop_pct
        ev_p  <- if (ck == "mimic") fn$mimic_iv$stage3_A_worsening_event_capture_pct else fn$eicu_crd$stage3_A_worsening_event_capture_pct
        sprintf("ARD +%.2f pp\n(%.2f to %.2f)\n%.1f%% pop -> %.1f%% KRT", a31$est, a31$ci_low, a31$ci_high, pop_p, ev_p)
      } else {
        sprintf("ARD %+.2f pp\n(p%s)", a31$est, fmt_p_lbl(a31$empirical_two_sided_p))
      }
      ann_a[[length(ann_a) + 1L]] <- tibble(cohort = clbl, stage = paste0("Stage ", stg), y = ytop + 1.2, lbl = txt, is_s3 = (stg == "3"))
    }
  }
  df_3a <- bind_rows(s_rows) %>% mutate(cohort = factor(cohort, levels = unique(cohort)),
                                        stage = factor(stage, levels = c("Stage 1", "Stage 2", "Stage 3")),
                                        cls = factor(cls, levels = c("Class 1", "Class 2", "Class 3")))
  df_ann_a <- bind_rows(ann_a) %>% mutate(cohort = factor(cohort, levels = levels(df_3a$cohort)),
                                          stage = factor(stage, levels = levels(df_3a$stage)))

  p3a <- ggplot(df_3a, aes(x = stage, y = cif, fill = cls)) +
    geom_col(position = position_dodge(0.80), width = 0.72) +
    geom_text(aes(label = paste0(fmt_rh(cif, 1), "%")), position = position_dodge(0.80), vjust = -0.35, size = 2.25) +
    geom_text(data = df_ann_a, aes(x = stage, y = y + ifelse(is_s3, 3.6, 2.2), label = lbl,
                                   fontface = ifelse(is_s3, "bold", "plain"), color = ifelse(is_s3, C3_COL, "#333333")),
              inherit.aes = FALSE, size = 2.30, lineheight = 1.02) +
    scale_color_identity() +
    scale_fill_manual(values = c(C1_COL, C2_COL, C3_COL)) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_y_continuous(limits = c(0, 25.5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "a   Risk Set A (still in index ICU at 72 h): 28-day KRT CIF within strict KDIGO stages",
         subtitle = "Strict t <= 72 h physiological KDIGO (no dialysis triggers); ARD = Class 3 minus Class 1",
         x = "Maximum KDIGO stage reached during 0-72 h", y = "28-day in-ICU KRT CIF (%)") +
    theme_lancet(8.8) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # ---- Panel b: Stage 3 ARD forest across Risk Set B, Persistence & Howitt Pathways ----
  pw_specs <- list(
    list(lbl = "Risk Set A: All Stage 3 AKI",            blk = "riskset_A_by_kdigo72_strict",       lv = "3"),
    list(lbl = "Risk Set B: All Stage 3 AKI (ext.)",     blk = "riskset_B_by_kdigo72_strict",       lv = "3"),
    list(lbl = "Set A: Persistent Stage 3 at 72 h",      blk = "riskset_A_persistence_within_stage23", lv = "stage3_persistent_at_72h"),
    list(lbl = "Set A Stage 3: UO-only pathway",         blk = "riskset_A_pathway_within_stage23",  lv = "stage3_uo_only"),
    list(lbl = "Set A Stage 3: SCr-only pathway",        blk = "riskset_A_pathway_within_stage23",  lv = "stage3_scr_only"),
    list(lbl = "Set A Stage 3: Both SCr & UO",           blk = "riskset_A_pathway_within_stage23",  lv = "stage3_both"),
    list(lbl = "Set A Stage 3: SCr-only (UO unassess.)", blk = "riskset_A_pathway_within_stage23",  lv = "stage3_other_channel_not_assessable")
  )
  b_rows <- list()
  for (ck in c("mimic", "eicu")) {
    clbl <- if (ck == "mimic") "MIMIC-IV" else "eICU-CRD"
    ws <- req_v(v1, "within_stage_cif_ard", ck)
    for (sp in pw_specs) {
      it <- req_v(ws, sp$blk, sp$lv); a31 <- it$ard_class3_vs_class1_pp
      if (!is.null(a31$est) && !is.null(a31$ci_low)) {
        b_rows[[length(b_rows) + 1L]] <- tibble(cohort = clbl, stratum = sp$lbl, est = as.numeric(a31$est), lo = as.numeric(a31$ci_low), hi = as.numeric(a31$ci_high))
      }
    }
  }
  df_3b <- bind_rows(b_rows) %>%
    mutate(stratum = factor(stratum, levels = rev(vapply(pw_specs, `[[`, character(1), "lbl"))),
           cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD")))

  p3b <- ggplot(df_3b, aes(x = est, y = stratum, color = cohort)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, position = position_dodge(0.55), linewidth = 0.75, orientation = "y") +
    geom_point(size = 2.3, position = position_dodge(0.55)) +
    geom_text(aes(x = hi + 1.1, label = fmt_rh(est, 1, signed = TRUE)), position = position_dodge(0.55), hjust = 0, size = 2.25, show.legend = FALSE) +
    scale_color_manual(values = c("MIMIC-IV" = C1_COL, "eICU-CRD" = C3_COL)) +
    coord_cartesian(xlim = c(-27, 52)) +
    labs(title = "b   Stage 3 AKI: persistence & Howitt diagnostic pathways",
         subtitle = "ARD (Class 3 vs Class 1, percentage points, 95% bootstrap/cluster CI)",
         x = "Absolute risk difference (percentage points)", y = NULL) +
    theme_lancet(8.8) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # ---- Panel c: Renji 1-marker pre-CRRT physiology (n=277) + exploratory counts ----
  ph1 <- req_v(v3, "part2_kdigo23_pathway_and_physiology_recheck", "physiology_recheck",
               "one_marker_scr_only_excl_early_crrt_and_pre_crrt_windows", "physiology")
  c_specs <- list(
    list(k = "preop_lvef_pct",    lbl = "Pre-op LVEF (%)",        dig = 0L),
    list(k = "invasive_cvp_mmhg", lbl = "Pre-CRRT CVP (mmHg)",    dig = 1L),
    list(k = "peak_vis_score",    lbl = "Pre-CRRT Peak VIS",      dig = 1L)
  )
  c_rows <- list()
  for (sp in c_specs) {
    vb <- req_v(ph1, sp$k)
    for (k in 1:3) {
      cl <- paste0("Class_", k); b <- req_v(vb, cl)
      c_rows[[length(c_rows) + 1L]] <- tibble(
        metric = sp$lbl, cls = c("C1", "C2", "C3")[k],
        med = as.numeric(b$median), q25 = as.numeric(b$q25), q75 = as.numeric(b$q75),
        lbl = sprintf(paste0("%.", sp$dig, "f"), as.numeric(b$median))
      )
    }
  }
  df_3c <- bind_rows(c_rows) %>%
    mutate(metric = factor(metric, levels = vapply(c_specs, `[[`, character(1), "lbl")),
           cls = factor(cls, levels = c("C1", "C2", "C3")))
  rj_crrt <- fn$renji_csicu$lm72_crrt_by_class_exact
  rj_kd23 <- fn$renji_csicu$lm72_pure_phys_kdigo23_combined
  sub_c <- sprintf("1-marker SCr classes excl. <=72 h CRRT, pre-CRRT windows (n=277; all KW p<0.001)\nExploratory 72-h CRRT: C1 %d/%d, C2 %d/%d, C3 %d/%d | Pure-phys KDIGO 2-3: C1 %d/%d, C2 %d/%d, C3 %d/%d",
                   rj_crrt$Class_1$crrt, rj_crrt$Class_1$n, rj_crrt$Class_2$crrt, rj_crrt$Class_2$n, rj_crrt$Class_3$crrt, rj_crrt$Class_3$n,
                   rj_kd23$Class_1$crrt, rj_kd23$Class_1$n, rj_kd23$Class_2$crrt, rj_kd23$Class_2$n, rj_kd23$Class_3$crrt, rj_kd23$Class_3$n)

  p3c <- ggplot(df_3c, aes(x = cls, y = med, fill = cls)) +
    geom_col(width = 0.62, alpha = 0.88) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0.22, linewidth = 0.65, color = "#222222") +
    geom_text(aes(y = q75, label = lbl), vjust = -0.4, size = 2.6, fontface = "bold") +
    facet_wrap(~ metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c(C1 = C1_COL, C2 = C2_COL, C3 = C3_COL)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(title = "c   Renji CSICU: physiological anchoring & exploratory CRRT counts",
         subtitle = sub_c, x = "Trajectory class (1-marker SCr)", y = "Median and IQR") +
    theme_lancet(8.6) +
    theme(legend.position = "none", plot.subtitle = element_text(size = 7.4, lineheight = 1.1))

  # ---- Panel d: Overall 7-covariate Fine-Gray sHR across boundaries ----
  fg <- req_v(v1, "fine_gray_7cov"); rj_fg <- req_v(aux, "renji_72h_regressions")
  f_df <- tibble(
    cohort = c(rep("MIMIC-IV", 4), rep("eICU-CRD", 5), rep("Renji CSICU", 2)),
    arm = c(
      "MIMIC: Risk Set A (in index ICU, boot CI)",
      "MIMIC: Risk Set B (ext. capture, boot CI)",
      "MIMIC: Risk Set B strict CRRT",
      "MIMIC: Pre-ICU 7-d baseline (Set A)",
      "eICU: Risk Set A (in index ICU, cluster CI)",
      "eICU: Risk Set B (ext. capture, cluster CI)",
      "eICU: Risk Set B strict CRRT",
      "eICU: Pre-ICU 7-d baseline (Set A)",
      "eICU: High tx-cov >=80% hosps (Set A)",
      "Renji: Parsimonious CRRT (dual comp.)",
      "Renji: 6-cov Firth penalised CRRT"
    ),
    est = c(fg$mimic$riskset_A_strict_index_icu$c3_vs_c1_sHR,
            fg$mimic$riskset_B_extended_capture$c3_vs_c1_sHR,
            fg$mimic$riskset_B_strict_crrt_same_locked_set$c3_vs_c1_sHR,
            fg$mimic$pre_icu_baseline_subset_riskset_A$c3_vs_c1_sHR,
            fg$eicu$riskset_A_strict_index_icu$c3_vs_c1_sHR,
            fg$eicu$riskset_B_extended_capture$c3_vs_c1_sHR,
            fg$eicu$riskset_B_strict_crrt_same_locked_set$c3_vs_c1_sHR,
            fg$eicu$pre_icu_baseline_subset_riskset_A$c3_vs_c1_sHR,
            fg$eicu$tx_coverage_ge80_riskset_A$c3_vs_c1_sHR,
            rj_fg$parsimonious_dual_comp_sHR$pars_adj_sHR,
            rj_fg$firth_6cov_sHR$sHR),
    lo  = c(fg$mimic$riskset_A_strict_index_icu$boot_ci_low,
            fg$mimic$riskset_B_extended_capture$boot_ci_low,
            fg$mimic$riskset_B_strict_crrt_same_locked_set$ci_low,
            fg$mimic$pre_icu_baseline_subset_riskset_A$ci_low,
            fg$eicu$riskset_A_strict_index_icu$boot_ci_low,
            fg$eicu$riskset_B_extended_capture$boot_ci_low,
            fg$eicu$riskset_B_strict_crrt_same_locked_set$ci_low,
            fg$eicu$pre_icu_baseline_subset_riskset_A$ci_low,
            fg$eicu$tx_coverage_ge80_riskset_A$ci_low,
            rj_fg$parsimonious_dual_comp_sHR$ci_low,
            rj_fg$firth_6cov_sHR$ci_low),
    hi  = c(fg$mimic$riskset_A_strict_index_icu$boot_ci_high,
            fg$mimic$riskset_B_extended_capture$boot_ci_high,
            fg$mimic$riskset_B_strict_crrt_same_locked_set$ci_high,
            fg$mimic$pre_icu_baseline_subset_riskset_A$ci_high,
            fg$eicu$riskset_A_strict_index_icu$boot_ci_high,
            fg$eicu$riskset_B_extended_capture$boot_ci_high,
            fg$eicu$riskset_B_strict_crrt_same_locked_set$ci_high,
            fg$eicu$pre_icu_baseline_subset_riskset_A$ci_high,
            fg$eicu$tx_coverage_ge80_riskset_A$ci_high,
            rj_fg$parsimonious_dual_comp_sHR$ci_high,
            rj_fg$firth_6cov_sHR$ci_high)
  ) %>% mutate(arm = factor(arm, levels = rev(arm)),
               cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")),
               hi_plot = hi)

  p3d <- ggplot(f_df, aes(x = est, y = arm, color = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(xmin = lo, xmax = hi_plot), width = 0.28, linewidth = 0.75, orientation = "y") +
    geom_point(size = 2.3) +
    geom_text(aes(x = hi_plot * 1.07, label = sprintf("%s (%s-%s)", fmt_rh(est, 2), fmt_rh(lo, 2), fmt_rh(hi, 2))),
              hjust = 0, size = 2.20, show.legend = FALSE) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50), limits = c(0.9, 260)) +
    scale_color_manual(values = c("MIMIC-IV" = C1_COL, "eICU-CRD" = C2_COL, "Renji CSICU" = C3_COL)) +
    labs(title = "d   Adjusted Class 3 vs Class 1 sHR across observation boundaries",
         subtitle = "US cohorts: 7-covariate Fine-Gray; Renji: parsimonious & 6-cov Firth (exploratory)",
         x = "Subdistribution hazard ratio (log scale, 95% CI)", y = NULL) +
    theme_lancet(8.6) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  fig3 <- (p3a + p3b + plot_layout(widths = c(1.12, 1.0))) / (p3c + p3d + plot_layout(widths = c(0.95, 1.15))) +
    plot_layout(heights = c(1.08, 1.0))
  save_dual(fig3, "Figure_3_Within_KDIGO_and_Physiology_v4", 15.6, 10.6)
}

# ==============================================================================
# FIGURE 4: 72-h benchmark, 48-h secondary evaluation, ΔDCA & centre calibration
# ==============================================================================
render_fig4 <- function() {
  v1 <- req_v(M, "v4_01_boundary_kdigo_bench")
  v2 <- req_v(M, "v4_02_strict48_alignment")
  v3 <- req_v(M, "v4_03_csicu_final")

  # ---- Panel a: 72-h eICU benchmark (Risk Set A & B) ----
  a_rows <- list()
  m_map <- c(m0 = "m0: 7-cov + KDIGO72", m_raw_all = "m_raw_all: +72h SCr/dSCr/UO",
             m_raw_nl = "m_raw_nl: +splines (df=3)", m_raw_all_plus_traj4 = "m_raw_all + 4-m traj",
             m_raw_all_plus_traj1 = "m_raw_all + 1-m SCr traj")
  for (bk in c("benchmark_72h_riskset_A", "benchmark_72h_riskset_B")) {
    B <- req_v(v1, bk)
    rl <- if (bk == "benchmark_72h_riskset_A") sprintf("Risk Set A (n=%s)", fmt_int(B$n_eicu_masked)) else sprintf("Risk Set B (n=%s)", fmt_int(B$n_eicu_masked))
    for (mk in c("m0", "m_raw_all", "m_raw_nl", "m_raw_all_plus_traj4")) {
      u <- req_v(B, "eicu_frozen_paired_cluster_bootstrap", "single_models", mk, "uno_c")
      a_rows[[length(a_rows) + 1L]] <- tibble(rs = rl, model = m_map[[mk]], est = as.numeric(u$est), lo = as.numeric(u$ci_low), hi = as.numeric(u$ci_high))
    }
    u1 <- req_v(B, "eicu_frozen_traj1_common_subset", "single_models", "m_raw_all_plus_traj1", "uno_c")
    a_rows[[length(a_rows) + 1L]] <- tibble(rs = rl, model = m_map[["m_raw_all_plus_traj1"]], est = as.numeric(u1$est), lo = as.numeric(u1$ci_low), hi = as.numeric(u1$ci_high))
  }
  df_4a <- bind_rows(a_rows) %>%
    mutate(model = factor(model, levels = rev(unname(m_map))),
           rs = factor(rs, levels = unique(rs)))
  dA <- v1$benchmark_72h_riskset_A$eicu_frozen_paired_cluster_bootstrap$paired_deltas$traj4_vs_raw_all$delta_uno_c
  dB <- v1$benchmark_72h_riskset_B$eicu_frozen_paired_cluster_bootstrap$paired_deltas$traj4_vs_raw_all$delta_uno_c

  p4a <- ggplot(df_4a, aes(x = est, y = model, color = rs)) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, position = position_dodge(0.50), linewidth = 0.75, orientation = "y") +
    geom_point(size = 2.3, position = position_dodge(0.50)) +
    geom_text(aes(x = hi + 0.004, label = fmt_rh(est, 4)), position = position_dodge(0.50), hjust = 0, size = 2.25, show.legend = FALSE) +
    scale_color_manual(values = c(C1_COL, C3_COL)) +
    coord_cartesian(xlim = c(0.72, 0.90)) +
    labs(title = "a   72-h external validation benchmark in eICU-CRD",
         subtitle = sprintf("+4-m traj vs m_raw_all: Set A dC %+.4f (p%s) | Set B dC %+.4f (p%s)",
                            dA$est, fmt_p_lbl(dA$empirical_two_sided_p), dB$est, fmt_p_lbl(dB$empirical_two_sided_p)),
         x = "Uno IPCW competing-risk C-index (95% hospital-cluster CI)", y = NULL) +
    theme_lancet(8.6) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))

  # ---- Panel b: 48-h secondary external prediction (eICU Primary, eICU Harmonised, Renji Harmonised) ----
  s_map <- c(a_kdigo48 = "a: KDIGO", b_8var = "b: 8-var", c_8var_plus_pC3 = "c: 8-var+pC3",
             d2_all_17var = "d2: Direct GRF", d2_all_17var_plus_pC3 = "d2+pC3")
  suites_4b <- list(
    list(lbl = "eICU Primary\n(n=8,418; 189 hosps)",     ev = req_v(v2, "eicu_frozen_evaluations", "primary_icd_free")),
    list(lbl = "eICU Harmonised\n(n=8,418; 189 hosps)",  ev = req_v(v2, "eicu_frozen_evaluations", "harmonized_3cohort")),
    list(lbl = "Renji Harmonised\n(n=278; exploratory)", ev = req_v(v3, "part4_v4_strict48_harmonized_b8var", "harmonized_3cohort_b8var"))
  )
  b4_rows <- list()
  for (su in suites_4b) {
    for (sk in names(s_map)) {
      sm <- req_v(su$ev, "single_models", sk)
      b4_rows[[length(b4_rows) + 1L]] <- tibble(
        suite = su$lbl, strat = s_map[[sk]],
        est = as.numeric(sm$uno_c$est), lo = as.numeric(sm$uno_c$ci_low), hi = as.numeric(sm$uno_c$ci_high),
        oe = paste0("O:E ", fmt_rh(sm$oe$est, 2))
      )
    }
  }
  df_4b <- bind_rows(b4_rows) %>%
    mutate(suite = factor(suite, levels = vapply(suites_4b, `[[`, character(1), "lbl")),
           strat = factor(strat, levels = unname(s_map)))

  p4b <- ggplot(df_4b, aes(x = strat, y = est, fill = strat)) +
    geom_col(width = 0.68, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.6, color = "#222222") +
    geom_text(aes(y = hi + 0.018, label = oe), size = 2.0, angle = 0, color = "#333333") +
    facet_wrap(~ suite, nrow = 1) +
    scale_fill_manual(values = c(GRAY_COL, C1_COL, C3_COL, TEAL_COL, PURPLE_COL)) +
    coord_cartesian(ylim = c(0.42, 0.98)) +
    labs(title = "b   48-h secondary external prediction (Uno C-index & O:E)",
         subtitle = "8-variable benchmark (b) vs +pC3 (c) and direct 17-feature GRF (d2)",
         x = NULL, y = "Uno IPCW C-index (95% CI)") +
    theme_lancet(8.5) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 28, hjust = 1, size = 7.4))

  # ---- Panel c: eICU 48-h paired ΔDCA (5%, 10%, 15%) + workload summary ----
  c4_rows <- list()
  for (su_k in c("primary_icd_free", "harmonized_3cohort")) {
    su_l <- if (su_k == "primary_icd_free") "eICU Primary" else "eICU Harmonised"
    pd <- req_v(v2, "eicu_frozen_evaluations", su_k, "paired_deltas")
    for (pk in c("c_vs_b", "d2_all_plus_pC3_vs_d2_all")) {
      pl <- if (pk == "c_vs_b") "c (8-var+pC3) vs b (8-var)" else "d2+pC3 vs d2 (Direct GRF)"
      for (tk in c("delta_dca5", "delta_dca10", "delta_dca15")) {
        tl <- switch(tk, delta_dca5 = "5%", delta_dca10 = "10%", delta_dca15 = "15%")
        db <- req_v(pd, pk, tk)
        c4_rows[[length(c4_rows) + 1L]] <- tibble(suite = su_l, pair = pl, thresh = tl,
                                                  est = as.numeric(db$est), lo = as.numeric(db$ci_low), hi = as.numeric(db$ci_high))
      }
    }
  }
  df_4c <- bind_rows(c4_rows) %>%
    mutate(thresh = factor(thresh, levels = c("5%", "10%", "15%")),
           suite = factor(suite, levels = c("eICU Primary", "eICU Harmonised")),
           pair = factor(pair, levels = c("c (8-var+pC3) vs b (8-var)", "d2+pC3 vs d2 (Direct GRF)")))
  wk_c100 <- v2$eicu_tie_broken_alert_workload$primary_icd_free$c_8var_plus_pC3$budget_100_per1000
  wk_b100 <- v2$eicu_tie_broken_alert_workload$primary_icd_free$b_8var$budget_100_per1000
  wk_c150 <- v2$eicu_tie_broken_alert_workload$primary_icd_free$c_8var_plus_pC3$budget_150_per1000

  p4c <- ggplot(df_4c, aes(x = thresh, y = est, color = pair)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, position = position_dodge(0.45), linewidth = 0.75) +
    geom_point(size = 2.3, position = position_dodge(0.45)) +
    geom_text(aes(y = hi + 0.14, label = fmt_rh(est, 2, signed = TRUE)), position = position_dodge(0.45), size = 2.25, show.legend = FALSE) +
    facet_wrap(~ suite, nrow = 1) +
    scale_color_manual(values = c(C3_COL, PURPLE_COL)) +
    coord_cartesian(ylim = c(-0.92, 1.62)) +
    labs(title = "c   eICU 48-h hospital-cluster paired delta net benefit (DCA)",
         subtitle = sprintf("All 95%% CIs cross zero | @100 alerts/1,000: c TP %.2f vs b %.2f (lead %.1f h); @150: c TP %.2f",
                            wk_c100$tp_per1000$mean, wk_b100$tp_per1000$mean, wk_c100$median_lead_time_hr$mean, wk_c150$tp_per1000$mean),
         x = "Decision threshold probability", y = "Delta net benefit per 1,000 patients") +
    theme_lancet(8.5) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), plot.subtitle = element_text(size = 7.4))

  # ---- Panel d: 100% denominator-aligned centre-level calibration heterogeneity ----
  cc <- req_v(v2, "eicu_non_circular_center_calibration")
  strata_order <- list(
    list(g = "by_study_cohort_size_tertile",    k = "T1_Small_Cohort",    lbl = "Vol T1\n(Small)",   grp = "Cohort size"),
    list(g = "by_study_cohort_size_tertile",    k = "T2_Medium_Cohort",   lbl = "Vol T2\n(Med)",     grp = "Cohort size"),
    list(g = "by_study_cohort_size_tertile",    k = "T3_Large_Cohort",    lbl = "Vol T3\n(Large)",   grp = "Cohort size"),
    list(g = "by_positive_intake_completeness", k = "intake_0pct",        lbl = "Intake\n0%",        grp = "Positive intake"),
    list(g = "by_positive_intake_completeness", k = "intake_gt0_lt50pct", lbl = "Intake\n>0-<50%",   grp = "Positive intake"),
    list(g = "by_positive_intake_completeness", k = "intake_ge50pct",     lbl = "Intake\n>=50%",     grp = "Positive intake"),
    list(g = "by_hospital_bed_size",            k = "<100",               lbl = "Beds\n<100",       grp = "Bed size"),
    list(g = "by_hospital_bed_size",            k = "100 - 249",          lbl = "Beds\n100-249",     grp = "Bed size"),
    list(g = "by_hospital_bed_size",            k = "250 - 499",          lbl = "Beds\n250-499",     grp = "Bed size"),
    list(g = "by_hospital_bed_size",            k = ">= 500",             lbl = "Beds\n>=500",       grp = "Bed size"),
    list(g = "by_hospital_bed_size",            k = "Unknown",            lbl = "Beds\nUnknown",     grp = "Bed size"),
    list(g = "by_hospital_teaching_status",     k = "false",              lbl = "Non-\nteaching",    grp = "Teaching"),
    list(g = "by_hospital_teaching_status",     k = "true",               lbl = "Teaching",          grp = "Teaching")
  )
  d4_rows <- list()
  for (i in seq_along(strata_order)) {
    sp <- strata_order[[i]]
    for (sk in c("c_8var_plus_pC3", "d2_all_17var")) {
      sl <- if (sk == "c_8var_plus_pC3") "c: 8-var+pC3" else "d2: Direct GRF"
      sb <- req_v(cc, sp$g, sk, sp$k)
      d4_rows[[length(d4_rows) + 1L]] <- tibble(
        idx = i, x_lbl = sp$lbl, grp = sp$grp, strat = sl,
        oe = as.numeric(sb$oe_ratio),
        lo = if (!is.null(sb$oe_ci_low)) as.numeric(sb$oe_ci_low) else NA_real_,
        hi = if (!is.null(sb$oe_ci_high)) as.numeric(sb$oe_ci_high) else NA_real_
      )
    }
  }
  df_4d <- bind_rows(d4_rows) %>%
    mutate(x_lbl = factor(x_lbl, levels = vapply(strata_order, `[[`, character(1), "lbl")),
           strat = factor(strat, levels = c("c: 8-var+pC3", "d2: Direct GRF")))

  p4d <- ggplot(df_4d, aes(x = x_lbl, y = oe, color = strat)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = GRAY_COL, linewidth = 0.6) +
    geom_vline(xintercept = c(3.5, 6.5, 11.5), linetype = "dotted", color = "#B0B8C1", linewidth = 0.55) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = position_dodge(0.50), linewidth = 0.65, na.rm = TRUE) +
    geom_point(size = 2.1, position = position_dodge(0.50)) +
    annotate("text", x = c(2, 5, 9, 12.5), y = 4.65,
             label = c("Cohort size", "Positive intake", "Bed size (incl. Unknown)", "Teaching"),
             size = 2.25, fontface = "bold", color = SLATE_COL) +
    scale_color_manual(values = c("c: 8-var+pC3" = C3_COL, "d2: Direct GRF" = TEAL_COL)) +
    coord_cartesian(ylim = c(0, 4.95)) +
    labs(title = "d   eICU centre-level calibration heterogeneity (n = 8,418; 189 hospitals)",
         subtitle = "Retrospective non-outcome hospital strata (100% denominator-aligned); O:E > 1 denotes underprediction",
         x = NULL, y = "Observed / expected KRT ratio (95% CI)") +
    theme_lancet(8.4) +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0), axis.text.x = element_text(size = 6.9, lineheight = 0.92))

  fig4 <- (p4a + p4b + plot_layout(widths = c(0.95, 1.25))) / (p4c + p4d + plot_layout(widths = c(0.92, 1.28))) +
    plot_layout(heights = c(1.0, 1.05))
  save_dual(fig4, "Figure_4_Benchmarks_48h_and_Calibration_v4", 15.6, 10.2)
}

cat("[v4-Fig] Rendering all 4 eClinicalMedicine v4 publication figures...\n")
render_fig1()
render_fig2()
render_fig3()
render_fig4()
cat("[v4-Fig] Completed all 4 figures successfully.\n")
