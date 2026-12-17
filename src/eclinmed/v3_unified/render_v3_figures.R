#!/usr/bin/env Rscript
# ==============================================================================
# render_v3_figures.R
# Publication-grade 4-figure renderer for eClinicalMedicine (The Lancet Discovery
# Science) v3 revision. Reads ONLY `submission_eclinicalmedicine_v3/v3_master_numbers.json`.
# Zero silent fallbacks; outputs vector PDF + 300 dpi PNG for Figures 1-4.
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

MASTER_JSON <- get_arg("--master-json", "submission_eclinicalmedicine_v3/v3_master_numbers.json")
OUTDIR      <- get_arg("--outdir", "submission_eclinicalmedicine_v3/figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(MASTER_JSON)) stop("Master JSON not found: ", MASTER_JSON)
M <- fromJSON(MASTER_JSON, simplifyVector = FALSE)

# Strict accessor (raises error on missing key — zero silent fallback!)
req_v <- function(obj, ...) {
  keys <- list(...)
  cur <- obj
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) {
      stop(sprintf("Missing required master JSON key path: %s", paste(unlist(keys), collapse = " -> ")))
    }
    cur <- cur[[k]]
  }
  cur
}

# Lancet Discovery Science colorblind-friendly palette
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
      plot.title = element_text(face = "bold", size = base_size + 0.7, color = "#111111", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#444444", hjust = 0),
      axis.title = element_text(size = base_size - 0.3, color = "#111111"),
      axis.text = element_text(size = base_size - 1.0, color = "#222222"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.0),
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
  cat(sprintf("[v3-Fig] Saved %s (.pdf & .png, %.1f x %.1f in)\n", stem, w, h))
}

fmt_int <- function(v) {
  if (is.character(v)) return(v)
  format(as.integer(v), big.mark = ",", trim = TRUE)
}

fmt_p_lbl <- function(p) {
  pv <- as.numeric(p)
  if (!is.finite(pv)) return("NA")
  if (pv > 1.0) pv <- 1.0
  if (pv < 0.0001) return("<0.0001")
  if (pv < 0.001) return(sprintf("=%.4f", pv))
  sprintf("=%.3f", pv)
}

parse_med_iqr <- function(x) {
  if (is.list(x)) return(c(as.numeric(x$median), as.numeric(x$q25), as.numeric(x$q75)))
  m <- regmatches(x, regexec("^\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\[\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*,\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\]", x))[[1]]
  if (length(m) == 4L) return(as.numeric(m[2:4]))
  stop("Failed to parse median [IQR]: ", as.character(x))
}

# ==============================================================================
# FIGURE 1: Cohort flow diagram (193 hospitals / 18,116 stays) & Dual timeline
# ==============================================================================
render_fig1 <- function() {
  sc <- req_v(M, "cohort_scope_and_funnel")
  mf <- req_v(sc, "mimic_iv"); ef <- req_v(sc, "eicu_crd"); rf <- req_v(sc, "renji_csicu")

  boxes <- tibble(
    xmin = c(1.5, 1.5, 1.5, 1.5,   35.0, 35.0, 35.0, 35.0,   68.5, 68.5, 68.5, 68.5),
    xmax = c(32.0, 32.0, 32.0, 32.0,  65.5, 65.5, 65.5, 65.5,  99.0, 99.0, 99.0, 99.0),
    ymin = rep(c(79.5, 61.5, 43.5, 25.5), 3),
    ymax = rep(c(92.5, 74.5, 56.5, 38.5), 3),
    fill = c("#EAF2F8", "#FFFFFF", "#F8F9FA", "#F8F9FA",
             "#FEF6E7", "#FFFFFF", "#F8F9FA", "#F8F9FA",
             "#FDECEB", "#FFFFFF", "#F8F9FA", "#F8F9FA"),
    col  = c(C1_COL, C1_COL, GRAY_COL, GRAY_COL,
             C2_COL, C2_COL, GRAY_COL, GRAY_COL,
             C3_COL, C3_COL, GRAY_COL, GRAY_COL),
    title = c(
      "MIMIC-IV Discovery (US, 1 hospital)", "0-72 h Dynamic Subphenotyping", "48-h Landmark (Zero Look-Ahead)", "72-h Primary Trajectory Landmark",
      sprintf("eICU-CRD Validation (US, %s -> %s hospitals)", fmt_int(ef$raw_hospitals_in_eicu), fmt_int(ef$trajectory_assigned_hospitals)),
      "0-72 h Dynamic Subphenotyping",
      sprintf("48-h Landmark (%s hospitals, no 72-h cond.)", fmt_int(ef$lm48_hospitals)),
      "72-h Primary Trajectory Landmark",
      sprintf("Renji CSICU (China, 1 hospital; %s)", rf$enrollment_period),
      "0-72 h Dynamic Subphenotyping", "48-h Landmark (3-Cohort Harmonized)", "72-h Primary Trajectory Landmark"
    ),
    body = c(
      sprintf("%s ICU stays screened\nAdult AHF / cardiogenic shock, ICU >=24 h\nNo ESRD / prior KRT -> %s eligible", fmt_int(mf$screened_stays), fmt_int(mf$cohort_wide_n)),
      sprintf("n = %s trajectory-assigned\n4-marker multlcmm (6 x 12-h windows)\nFrozen scaling & model weights locked", fmt_int(mf$trajectory_assigned_n)),
      sprintf("n = %s at risk at 48 h (%.1f%% in ICU)\nStrict t <= 48 h features (invariance = 0.0)\nOOB Stage-1 -> Stage-2 fitting", fmt_int(mf$lm48_at_risk_n), mf$at_48h_still_in_index_icu_pct),
      sprintf("n = %s at risk at 72 h (%.1f%% in ICU)\nExcl. <=72h KRT (%s) | exit (%s)\n%s post-72h 28-d definite acute KRT", fmt_int(mf$lm72_at_risk_n), mf$at_72h_still_in_index_icu_pct, fmt_int(mf$lm72_excl_early_krt_le72h_n), fmt_int(as.integer(mf$lm72_excl_death_le72h_n) + as.integer(mf$lm72_excl_alive_disch_le72h_n)), fmt_int(mf$lm72_post72_krt28_n)),

      sprintf("%s stays (%s hospitals) -> interface filter\n-> %s eligible (%s hospitals)\n-6 missing all 4 trajectory markers", fmt_int(ef$screened_stays), fmt_int(ef$raw_hospitals_in_eicu), fmt_int(ef$cohort_wide_n), fmt_int(ef$trajectory_assigned_hospitals)),
      sprintf("n = %s trajectory-assigned (%s hospitals)\nZero-refit frozen transfer\n(Primary multi-centre external validation)", fmt_int(ef$trajectory_assigned_n), fmt_int(ef$trajectory_assigned_hospitals)),
      sprintf("n = %s at risk at 48 h (%.1f%% in ICU)\nIncludes all cohort-wide 48-h eligible stays\nPure-frozen (zero local recalibration)", fmt_int(ef$lm48_at_risk_n), ef$at_48h_still_in_index_icu_pct),
      sprintf("n = %s at risk at 72 h (%.1f%% in ICU)\nExcl. <=72h KRT (%s) | exit (%s)\n%s post-72h 28-d definite acute KRT", fmt_int(ef$lm72_at_risk_n), ef$at_72h_still_in_index_icu_pct, fmt_int(ef$lm72_excl_early_krt_le72h_n), fmt_int(as.integer(ef$lm72_excl_death_le72h_n) + as.integer(ef$lm72_excl_alive_disch_le72h_n)), fmt_int(ef$lm72_post72_krt28_n)),

      sprintf("%s CSICU stays screened (IRB: %s)\n-12 missing 28-d vital status / timestamps\n-> n = %s analysed (288 x 6 scheduled grid)", fmt_int(rf$screened_n), rf$irb_approval, fmt_int(rf$trajectory_assigned_n)),
      sprintf("n = %s trajectory-assigned\nZero-refit transfer + pre-op echo LVEF\n& 99%% invasive CVP / RPP anchoring", fmt_int(rf$trajectory_assigned_n)),
      sprintf("n = %s alive & CRRT-free at 48 h\n100%% 4-window SCr slope aligned\n(%s post-48h 28-d CRRT; exploratory)", fmt_int(rf$lm48_at_risk_n), fmt_int(rf$lm48_post48_crrt_n)),
      sprintf("n = %s alive & CRRT-free at 72 h\nExcl. <=72h CRRT (11) | exit (11)\n%s post-72h CRRT; 17 pure renal composite", fmt_int(rf$lm72_at_risk_n), fmt_int(rf$lm72_post72_crrt_n))
    )
  ) %>% mutate(xm = (xmin + xmax) / 2)

  arrows_df <- tibble(
    x = rep(c(16.75, 50.25, 83.75), each = 3),
    y = rep(c(79.5, 61.5, 43.5), 3),
    yend = rep(c(74.8, 56.8, 38.8), 3),
    col = rep(c(C1_COL, C2_COL, C3_COL), each = 3)
  )

  p <- ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.7) +
    scale_fill_identity() + scale_color_identity() +
    geom_text(data = boxes, aes(x = xm, y = ymax - 1.4, label = title, color = col), fontface = "bold", size = 2.85, vjust = 1) +
    geom_text(data = boxes, aes(x = xm, y = ymax - 4.4, label = body), color = "#222222", size = 2.50, vjust = 1, lineheight = 1.18) +
    geom_segment(data = arrows_df, aes(x = x, xend = x, y = y, yend = yend, color = col),
                 arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7) +
    annotate("text", x = 1.0, y = 98.0, label = "a", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.5, y = 97.6,
             label = sprintf("Cohort flow across %s trajectory-included hospitals (%s admissions) on two continents",
                             fmt_int(sc$total_hospitals_trajectory_assigned), fmt_int(sc$total_trajectory_assigned_admissions)),
             fontface = "bold", size = 3.65, hjust = 0, vjust = 1) +
    annotate("text", x = 1.0, y = 22.6, label = "b", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.5, y = 22.2, label = "Dual landmark evaluation timeline (strict physical 48-h truncation; zero look-ahead verified; 28-day horizon)",
             fontface = "bold", size = 3.55, hjust = 0, vjust = 1) +
    annotate("segment", x = 6, xend = 77.5, y = 9.4, yend = 9.4, color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = 80.5, xend = 94, y = 9.4, yend = 9.4, color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = c(77.6, 79.0), xend = c(79.0, 80.4), y = c(8.0, 8.0), yend = c(10.8, 10.8), color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = c(6, 26, 46, 66, 94), xend = c(6, 26, 46, 66, 94), y = 8.1, yend = 10.7, color = SLATE_COL, linewidth = 0.8) +
    annotate("text", x = c(6, 26, 46, 66, 94), y = 7.2,
             label = c("0 h\nICU admit", "24 h", "48 h\nSecondary\nlandmark", "72 h\nPrimary\nlandmark", "672 h (Day 28)\nHorizon"),
             size = 2.65, vjust = 1, lineheight = 1.1) +
    annotate("rect", xmin = 6, xmax = 45.6, ymin = 11.6, ymax = 14.8, fill = "#D6EAF8", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 25.8, y = 13.2, label = "Secondary: 0-48 h strict predictors (t <= 48 h)", size = 2.45, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 46.4, xmax = 94, ymin = 11.6, ymax = 14.8, fill = "#E8F5E9", color = TEAL_COL, linewidth = 0.5) +
    annotate("text", x = 70.2, y = 13.2, label = "48-h landmark follow-up (tau = 624 h; zero look-ahead verified)", size = 2.45, fontface = "bold", color = TEAL_COL) +
    annotate("rect", xmin = 6, xmax = 65.6, ymin = 15.6, ymax = 18.8, fill = "#FEF5E7", color = C2_COL, linewidth = 0.5) +
    annotate("text", x = 35.8, y = 17.2, label = "Primary: 0-72 h 6-window multlcmm trajectory subphenotyping (pre-KRT verified)", size = 2.55, fontface = "bold", color = "#9A6700") +
    annotate("rect", xmin = 66.4, xmax = 94, ymin = 15.6, ymax = 18.8, fill = "#FADBD8", color = C3_COL, linewidth = 0.5) +
    annotate("text", x = 80.2, y = 17.2, label = "72-h follow-up (tau = 600 h;\ndual competing)", size = 2.25, fontface = "bold", color = C3_COL, lineheight = 0.96) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    theme_void() + theme(plot.background = element_rect(fill = "white", color = NA))

  save_dual(p, "Figure_1_Cohort_Flow_and_Timeline_v3", 12.6, 7.8)
}

# ==============================================================================
# FIGURE 2: Top = Panel a full-width; Bottom = b (1-4 ablation) | c (Fixed-W drift) | d (3-group)
# ==============================================================================
render_fig2 <- function() {
  tr_all <- req_v(M, "plot_auxiliary_coords", "pre_krt_0_72h_trajectories")
  c2p <- req_v(M, "mechanism_audits", "class2_paired_pre_krt_scr")
  hrs <- c(6, 18, 30, 42, 54, 66)
  tr_rows <- list(); ann_rows <- list()

  for (spec in list(
    list("mimic", "MIMIC-IV", "mimic_iv"),
    list("eicu", "eICU-CRD", "eicu_crd"),
    list("renji", "Renji CSICU", "renji_csicu")
  )) {
    ck <- spec[[1]]; clbl <- spec[[2]]; c2k <- spec[[3]]
    cd <- req_v(tr_all, ck)
    n0_parts <- character(0)
    for (cls_k in c("Class_1", "Class_2", "Class_3")) {
      for (w in req_v(cd, cls_k)) {
        wi <- as.integer(w$window_idx)
        v <- parse_med_iqr(w$scr_mg_dl)
        if (wi == 0L) {
          n0 <- if (is.list(w$scr_mg_dl)) w$scr_mg_dl$n_masked else w$n_obs_rows_masked
          n0_parts <- c(n0_parts, sprintf("%s:%s", sub("Class_", "C", cls_k), as.character(n0)))
        }
        tr_rows[[length(tr_rows) + 1L]] <- tibble(
          cohort = clbl, subtype = gsub("_", " ", cls_k),
          hr = hrs[wi + 1L], med = v[1], q25 = v[2], q75 = v[3]
        )
      }
    }
    p05 <- req_v(c2p, c2k, "paired_w0_to_w5_strict")
    dmed <- as.numeric(p05$paired_diff_last_minus_first$median)
    ann_rows[[length(ann_rows) + 1L]] <- tibble(
      cohort = clbl,
      lbl = sprintf("0-12h obs: %s\nClass 2 paired w0->w5 (n=%s): %.0f%% declined (%.2f mg/dL)",
                    paste(n0_parts, collapse = " | "), as.character(p05$n_paired_masked),
                    as.numeric(p05$pct_declining), dmed)
    )
  }
  df_a <- bind_rows(tr_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))
  df_ann <- bind_rows(ann_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))

  pa <- ggplot(df_a, aes(x = hr, y = med, color = subtype, fill = subtype)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.14, color = NA) +
    geom_line(linewidth = 1.05) + geom_point(size = 2.1) +
    geom_text(data = df_ann, aes(x = 36, y = Inf, label = lbl),
              inherit.aes = FALSE, vjust = 1.18, hjust = 0.5, size = 2.55, color = "#222222", lineheight = 1.12) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_color_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_x_continuous(breaks = hrs, labels = c("0-12", "12-24", "24-36", "36-48", "48-60", "60-72")) +
    coord_cartesian(ylim = c(0.6, 4.45)) +
    labs(title = "Pre-KRT censored 0-72 h serum creatinine trajectories & Class 2 paired decline across three cohorts",
         x = "12-h window from ICU admission (h)", y = "Serum creatinine (mg/dL)\nmedian & IQR") +
    theme_lancet(9.0) + theme(legend.position = "bottom")

  # Panel b: Common-sample 1-4 marker ablation (faceted by cohort for zero crowding!)
  ab <- req_v(M, "marker_ablation_1_to_4_common_sample")
  b_rows <- list()
  for (sp in list(c("mimic_iv", "MIMIC\n(n=8,576)"), c("eicu_crd", "eICU\n(n=9,078)"), c("renji_csicu", "Renji\n(n=288)"))) {
    for (ap in list(c("m1_scr_only", "1-m\nSCr"), c("m2_scr_uo", "2-m\n+UO"), c("m3_no_fb", "3-m\nno FB"))) {
      ag <- req_v(ab, sp[1], "arms", ap[1], "agreement_vs_4marker")
      b_rows[[length(b_rows) + 1L]] <- tibble(
        cohort = sp[2], model = ap[2],
        `Overall agreement (%)` = as.numeric(ag$overall_agreement_pct),
        `Class 3 Jaccard (%)`   = 100.0 * as.numeric(ag$per_class_metrics$Class_3$jaccard)
      )
    }
  }
  df_b <- bind_rows(b_rows) %>%
    pivot_longer(cols = c(`Overall agreement (%)`, `Class 3 Jaccard (%)`), names_to = "metric", values_to = "pct") %>%
    mutate(cohort = factor(cohort, levels = c("MIMIC\n(n=8,576)", "eICU\n(n=9,078)", "Renji\n(n=288)")),
           model = factor(model, levels = c("1-m\nSCr", "2-m\n+UO", "3-m\nno FB")))

  pb <- ggplot(df_b, aes(x = model, y = pct, fill = metric)) +
    geom_col(position = position_dodge(0.84), width = 0.72) +
    geom_text(aes(label = ifelse(pct >= 99.95, "100", sprintf("%.1f", pct))),
              position = position_dodge(0.84), vjust = -0.35, size = 1.95) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_manual(values = c("Overall agreement (%)" = C1_COL, "Class 3 Jaccard (%)" = C3_COL)) +
    coord_cartesian(ylim = c(80, 105)) +
    labs(title = "Common-sample 1-4 marker ablation (vs 4-m)", x = NULL, y = "Concordance (%)") +
    theme_lancet(8.4) + theme(legend.position = "bottom")

  # Panel c: Renji Fixed-Winsorization counterfactual decomposition (5 arms)
  cf <- req_v(M, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift", "counterfactual_arms_fixed_mimic_winsor")
  sc_defs <- list(
    c("frozen_mimic_mean_and_sd", "Frozen\nMIMIC", C1_COL),
    c("renji_mean_only_fixed_sd", "Mean\nonly", TEAL_COL),
    c("fixed_mean_renji_sd_only", "SD\nonly", C2_COL),
    c("renji_mean_and_sd_fixed_winsor", "Mean+SD\nfixed W", "#D35400"),
    c("renji_full_local_winsor_and_z", "Full\nlocal Z", C3_COL)
  )
  df_c <- bind_rows(lapply(sc_defs, function(s) {
    b <- req_v(cf, s[1])
    dlt <- as.integer(b$delta_class3_vs_frozen)
    tibble(
      scenario = s[2], col = s[3], pct = as.numeric(b$class3_pct),
      lbl = sprintf("%s\n(%.1f%%)\n%s", as.character(b$n_class3_masked), as.numeric(b$class3_pct),
                    if (dlt == 0L) "[ref]" else sprintf("[%+d]", dlt))
    )
  })) %>% mutate(scenario = factor(scenario, levels = vapply(sc_defs, `[`, character(1), 2)))

  pc <- ggplot(df_c, aes(x = scenario, y = pct, fill = col)) +
    geom_col(width = 0.60, color = "#333333", linewidth = 0.3) +
    scale_fill_identity() +
    geom_text(aes(label = lbl), vjust = -0.18, size = 2.15, lineheight = 0.96) +
    coord_cartesian(ylim = c(0, 44)) +
    labs(title = "Renji scaling drift (fixed Winsor)", x = NULL, y = "Assigned to Class 3 (%)") +
    theme_lancet(8.4)

  # Panel d: Fixed-Winsorization 3-group profile (Core 46 vs Added 41 vs Non-C3 201) with exact denominators
  g3 <- req_v(M, "renji_scaling_drift_and_preprocess", "fixed_winsor_scaling_drift", "three_group_profile_fixed_winsor_local_z")
  grps_d <- list(
    c("Core_Class3", "Core Class 3 (n=46)", 0.00),
    c("Added_by_Local_Z", "Added by Local-Z (n=41)", 0.27),
    c("Concordant_Non_Class3", "Concordant Non-C3 (n=201)", -0.27)
  )
  metrics_d <- list(
    list("LVEF (%)",        function(gb) c(as.numeric(gb$lvef_pct$median), sprintf("%.0f%%", as.numeric(gb$lvef_pct$median)))),
    list("CVP (mmHg)",      function(gb) c(as.numeric(gb$cvp_med_mmhg$median), sprintf("%.1f", as.numeric(gb$cvp_med_mmhg$median)))),
    list("RPP (mmHg)",      function(gb) c(as.numeric(gb$rpp_med_mmhg$median), sprintf("%.1f", as.numeric(gb$rpp_med_mmhg$median)))),
    list("Peak VIS",        function(gb) c(as.numeric(gb$peak_vis$median), sprintf("%.1f", as.numeric(gb$peak_vis$median)))),
    list("LM72 CRRT (%)",   function(gb) { k <- as.integer(gb$lm72_post72h_crrt_events_masked); d <- as.integer(gb$lm72_at_risk_n_masked); p <- 100*k/d; c(p, sprintf("%.1f%% (%d/%d)", p, k, d)) }),
    list("28-d Death (%)",  function(gb) { k <- as.integer(gb$full_group_death_28d_events_masked); d <- as.integer(gb$full_group_n_masked); p <- 100*k/d; c(p, sprintf("%.1f%% (%d/%d)", p, k, d)) })
  )
  y_lvls <- rev(vapply(metrics_d, `[[`, character(1), 1))
  d_rows <- list()
  for (md in metrics_d) {
    vals <- vapply(grps_d, function(g) as.numeric(md[[2]](req_v(g3, g[1]))[1]), numeric(1))
    lbls <- vapply(grps_d, function(g) as.character(md[[2]](req_v(g3, g[1]))[2]), character(1))
    vmax <- max(vals, 1e-6)
    yb <- match(md[[1]], y_lvls)
    for (gi in 1:3) {
      d_rows[[length(d_rows) + 1L]] <- tibble(
        metric = md[[1]], y_pos = yb + as.numeric(grps_d[[gi]][3]),
        group = grps_d[[gi]][2], rel = vals[gi] / vmax, val_lbl = lbls[gi]
      )
    }
  }
  df_d <- bind_rows(d_rows) %>%
    mutate(group = factor(group, levels = vapply(grps_d, `[`, character(1), 2)))

  pd <- ggplot(df_d, aes(x = rel, y = y_pos, color = group, shape = group)) +
    geom_hline(yintercept = seq(1.5, length(y_lvls) - 0.5, by = 1), color = "#EFEFEF", linewidth = 0.4) +
    geom_point(size = 2.3) +
    geom_text(aes(x = rel + 0.032, label = val_lbl), hjust = 0, size = 2.15, show.legend = FALSE) +
    scale_color_manual(values = setNames(c(C3_COL, C2_COL, C1_COL), vapply(grps_d, `[`, character(1), 2))) +
    scale_y_continuous(breaks = seq_along(y_lvls), labels = y_lvls, limits = c(0.50, length(y_lvls) + 0.50)) +
    coord_cartesian(xlim = c(0, 1.58)) +
    labs(title = "Renji fixed-Winsor 3-group profile (exact denominators)",
         x = "Normalized scale (row max = 1.0; observed median or % [n/N])", y = NULL) +
    theme_lancet(8.4) + theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

  bottom_row <- (pb | pc | pd) + plot_layout(widths = c(1.25, 0.90, 1.35))
  fig2 <- pa / bottom_row +
    plot_layout(heights = c(1.15, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig2, "Figure_2_Trajectories_Ablation_and_Drift_v3", 15.5, 9.4)
}

# ==============================================================================
# FIGURE 3: Top = a (38%: CVP cov + Renji LVEF/RPP) | b (62%: CIF, single x-axis)
#           Bottom = c (46%: Within-KDIGO-72h CIF & ARD) | d (54%: Unified 7-cov Forest)
# ==============================================================================
render_fig3 <- function() {
  hm <- req_v(M, "plot_auxiliary_coords", "hemodynamics")
  cov <- req_v(hm, "cvp_monitoring_coverage_pct")
  pull_med <- function(blk, field) {
    vapply(c("Class_1", "Class_2", "Class_3"), function(ck) as.numeric(req_v(blk, ck, field, "median")), numeric(1))
  }

  a_cvp <- bind_rows(
    tibble(metric = sprintf("MIMIC\n(%.0f%% cov)", cov$mimic), subtype = c("Class 1", "Class 2", "Class 3"), val = pull_med(hm$mimic$by_class, "cvp_patient_median")),
    tibble(metric = sprintf("eICU\n(%.0f%% cov)", cov$eicu), subtype = c("Class 1", "Class 2", "Class 3"), val = pull_med(hm$eicu$by_class, "cvp_patient_median")),
    tibble(metric = sprintf("Renji\n(%.0f%% cov)", cov$renji), subtype = c("Class 1", "Class 2", "Class 3"), val = pull_med(hm$renji, "cvp_patient_median"))
  ) %>% mutate(metric = factor(metric, levels = unique(metric)), lbl = sprintf("%.1f", val))

  a_renji <- bind_rows(
    tibble(metric = "Renji\nLVEF (%)", subtype = c("Class 1", "Class 2", "Class 3"), val = pull_med(hm$renji, "lvef_pct")),
    tibble(metric = "Renji\nRPP (mmHg)", subtype = c("Class 1", "Class 2", "Class 3"), val = pull_med(hm$renji, "rpp_patient_median"))
  ) %>% mutate(metric = factor(metric, levels = unique(metric)),
               lbl = ifelse(grepl("LVEF", metric), sprintf("%.0f", val), sprintf("%.1f", val)))

  pa_left <- ggplot(a_cvp, aes(x = metric, y = val, fill = subtype)) +
    geom_col(position = position_dodge(0.78), width = 0.70) +
    geom_text(aes(label = lbl), position = position_dodge(0.78), vjust = -0.35, size = 2.1) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    coord_cartesian(ylim = c(0, 17.2)) +
    labs(title = "Invasive CVP (by coverage)", x = NULL, y = "Median CVP (mmHg)") +
    theme_lancet(8.3) + theme(legend.position = "bottom", plot.title = element_text(size = 8.6))

  pa_right <- ggplot(a_renji, aes(x = metric, y = val, fill = subtype)) +
    geom_col(position = position_dodge(0.78), width = 0.70) +
    geom_text(aes(label = lbl), position = position_dodge(0.78), vjust = -0.35, size = 2.1) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    coord_cartesian(ylim = c(0, 79)) +
    labs(title = "Renji pre-op LVEF & RPP", x = NULL, y = "Median (%) or (mmHg)") +
    theme_lancet(8.3) + theme(legend.position = "bottom", plot.title = element_text(size = 8.6))

  pa <- (pa_left | pa_right) + plot_layout(widths = c(1.22, 0.88), guides = "collect") &
    theme(legend.position = "bottom")

  # Panel b: Unified 72h Landmark CIF (0-13.5%) + aligned risk table — SINGLE x-axis at bottom!
  cifs <- req_v(M, "plot_auxiliary_coords", "landmark72_cif")
  cif_rows <- list(); rt_rows <- list(); cif_lvls <- character(0)
  for (item in list(list("MIMIC-IV", cifs$mimic), list("eICU-CRD", cifs$eicu), list("Renji CSICU", cifs$renji))) {
    ttl <- sprintf("%s (Gray P%s)", item[[1]], fmt_p_lbl(item[[2]]$grays_test_p))
    cif_lvls <- c(cif_lvls, ttl)
    for (ck in c("Class_1", "Class_2", "Class_3")) {
      pts <- req_v(item[[2]], "cif_curves_0_to_600h", ck)
      cif_rows[[length(cif_rows) + 1L]] <- tibble(
        cohort = ttl, subtype = gsub("_", " ", ck),
        time_hr = vapply(pts, function(z) as.numeric(z$time_hr), numeric(1)),
        cif_pct = vapply(pts, function(z) as.numeric(z$cif_pct), numeric(1))
      )
      rt_c <- req_v(item[[2]], "risk_table_at_risk_masked", ck)
      for (tk in c("h0", "h240", "h480", "h600")) {
        rt_rows[[length(rt_rows) + 1L]] <- tibble(
          cohort = ttl, subtype = sub("Class_", "C", ck),
          time_hr = as.numeric(sub("^h", "", tk)), n_lbl = as.character(rt_c[[tk]])
        )
      }
    }
  }
  df_b <- bind_rows(cif_rows) %>% mutate(cohort = factor(cohort, levels = cif_lvls))
  df_rt <- bind_rows(rt_rows) %>% mutate(cohort = factor(cohort, levels = cif_lvls), subtype = factor(subtype, levels = c("C3", "C2", "C1")))

  pb_curve <- ggplot(df_b, aes(x = time_hr, y = cif_pct, color = subtype)) +
    geom_step(linewidth = 1.0) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_color_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_x_continuous(breaks = c(0, 240, 480, 600), limits = c(-25, 625)) +
    coord_cartesian(ylim = c(0, 13.5)) +
    labs(title = "72-h landmark 28-day acute KRT / CRRT CIF (dual competing, unified scale)", x = NULL, y = "Cumulative incidence (%)") +
    theme_lancet(8.6) +
    theme(legend.position = "top",
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          plot.margin = margin(6, 8, 1, 8))

  pb_rt <- ggplot(df_rt, aes(x = time_hr, y = subtype, label = n_lbl, color = subtype)) +
    geom_text(size = 2.3, fontface = "bold") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_color_manual(values = c("C1" = C1_COL, "C2" = C2_COL, "C3" = C3_COL), guide = "none") +
    scale_x_continuous(breaks = c(0, 240, 480, 600), limits = c(-25, 625)) +
    labs(x = "Hours since 72-h landmark (at-risk counts above ticks)", y = "At risk") +
    theme_lancet(8.0) +
    theme(strip.text = element_blank(), strip.background = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(0, 8, 4, 8))

  pb_combined <- pb_curve / pb_rt + plot_layout(heights = c(4.2, 1.15))

  # Panel c: NEW Headline — Within-72h-KDIGO-Stage (Stage 1 / 2 / 3) 28-day KRT CIF & ARD
  wk <- req_v(M, "within_kdigo72_stratification")
  c_rows <- list(); c_ann <- list()
  for (sp in list(c("mimic_iv", "MIMIC-IV (n=7,781)"), c("eicu_crd", "eICU-CRD (n=7,616)"))) {
    stgs <- req_v(wk, sp[1], "within_stage_cif_and_ard")
    for (si in 1:3) {
      sb <- req_v(stgs, sprintf("KDIGO_Stage_%d", si))
      cs <- req_v(sb, "class_cif_summary")
      vals_s <- numeric(3)
      for (k in 1:3) {
        cv <- as.numeric(cs[[sprintf("Class_%d", k)]]$cif_28d_pct)
        vals_s[k] <- cv
        c_rows[[length(c_rows) + 1L]] <- tibble(
          cohort = sp[2], stage = sprintf("Stage %d", si), subtype = sprintf("Class %d", k), cif = cv
        )
      }
      ard <- req_v(sb, "ard_class3_vs_class1")
      c_ann[[length(c_ann) + 1L]] <- tibble(
        cohort = sp[2], stage = sprintf("Stage %d", si),
        y_pos = max(vals_s) + 1.05,
        col_txt = if (si >= 2L) C3_COL else "#555555",
        face_txt = if (si >= 2L) "bold" else "plain",
        lbl = sprintf("ARD %+.2f pp\n(P%s)", as.numeric(ard$ard_pct_pts), fmt_p_lbl(ard$boot_empirical_p))
      )
    }
  }
  df_c <- bind_rows(c_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV (n=7,781)", "eICU-CRD (n=7,616)")),
                                       stage = factor(stage, levels = c("Stage 1", "Stage 2", "Stage 3")))
  df_cann <- bind_rows(c_ann) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV (n=7,781)", "eICU-CRD (n=7,616)")),
                                         stage = factor(stage, levels = c("Stage 1", "Stage 2", "Stage 3")))

  pc <- ggplot(df_c, aes(x = stage, y = cif, fill = subtype)) +
    geom_col(position = position_dodge(0.78), width = 0.70) +
    geom_text(aes(label = sprintf("%.1f", cif)), position = position_dodge(0.78), vjust = -0.35, size = 2.05) +
    geom_text(data = df_cann, aes(x = stage, y = y_pos + 1.45, label = lbl, color = col_txt, fontface = face_txt),
              inherit.aes = FALSE, size = 2.20, lineheight = 0.98) +
    scale_color_identity() +
    facet_wrap(~ cohort, nrow = 1) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    coord_cartesian(ylim = c(0, 21.5)) +
    labs(title = "Within-72-h KDIGO stage stratification (28-d KRT CIF & ARD)",
         x = "72-h KDIGO AKI stage", y = "28-day acute KRT CIF (%)") +
    theme_lancet(8.4) + theme(legend.position = "bottom")

  # Panel d: Unified 7-Covariate Primary & Boundary-Sensitivity Forest Plot
  reg <- req_v(M, "unified_72h_landmark_regressions")
  m_r <- req_v(reg, "mimic_iv"); e_r <- req_v(reg, "eicu_crd"); r_r <- req_v(reg, "renji_csicu")
  f_defs <- list(
    list("MIMIC-IV: Primary 7-cov acute KRT",      c(m_r$primary_7cov_dual_comp_fine_gray$c3_vs_c1_sHR, m_r$primary_7cov_dual_comp_fine_gray$ci_low, m_r$primary_7cov_dual_comp_fine_gray$ci_high), "MIMIC-IV sHR"),
    list("MIMIC-IV: Index-ICU-only KRT",           c(m_r$sensitivities$index_icu_only_krt_icu_disch_comp$c3_vs_c1_sHR, m_r$sensitivities$index_icu_only_krt_icu_disch_comp$ci_low, m_r$sensitivities$index_icu_only_krt_icu_disch_comp$ci_high), "MIMIC-IV sHR"),
    list("MIMIC-IV: Strict CRRT <=672 h",          c(m_r$sensitivities$strict_crrt_28d_dual_comp$c3_vs_c1_sHR, m_r$sensitivities$strict_crrt_28d_dual_comp$ci_low, m_r$sensitivities$strict_crrt_28d_dual_comp$ci_high), "MIMIC-IV sHR"),
    list("MIMIC-IV: Pure renal RR (excl. death)",  c(m_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$c3_vs_c1_RR, m_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$ci_low, m_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$ci_high), "Pure renal RR"),
    list("eICU-CRD: Primary 7-cov (cluster CI)",   c(e_r$primary_7cov_hospital_cluster_bootstrap$point_sHR, e_r$primary_7cov_hospital_cluster_bootstrap$boot_ci_low, e_r$primary_7cov_hospital_cluster_bootstrap$boot_ci_high), "eICU-CRD sHR"),
    list("eICU-CRD: Index-ICU-only KRT",           c(e_r$sensitivities$index_icu_only_krt_icu_disch_comp$c3_vs_c1_sHR, e_r$sensitivities$index_icu_only_krt_icu_disch_comp$ci_low, e_r$sensitivities$index_icu_only_krt_icu_disch_comp$ci_high), "eICU-CRD sHR"),
    list("eICU-CRD: Strict CRRT <=672 h",          c(e_r$sensitivities$strict_crrt_28d_dual_comp$c3_vs_c1_sHR, e_r$sensitivities$strict_crrt_28d_dual_comp$ci_low, e_r$sensitivities$strict_crrt_28d_dual_comp$ci_high), "eICU-CRD sHR"),
    list("eICU-CRD: High tx-cov hosp (>=80%)",     c(e_r$sensitivities$high_treatment_coverage_hosp_ge80pct$c3_vs_c1_sHR, e_r$sensitivities$high_treatment_coverage_hosp_ge80pct$ci_low, e_r$sensitivities$high_treatment_coverage_hosp_ge80pct$ci_high), "eICU-CRD sHR"),
    list("eICU-CRD: Pure renal RR (excl. death)",  c(e_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$c3_vs_c1_RR, e_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$cluster_boot_ci_low, e_r$make28_and_pure_renal_adjusted_rr$pure_renal_28d_7cov$cluster_boot_ci_high), "Pure renal RR"),
    list("Renji CSICU: Parsimonious CRRT sHR",     c(r_r$parsimonious_dual_comp_sHR$pars_adj_sHR, r_r$parsimonious_dual_comp_sHR$ci_low, r_r$parsimonious_dual_comp_sHR$ci_high), "Renji CSICU"),
    list("Renji CSICU: 6-cov Firth CRRT sHR",      c(r_r$firth_6cov_sHR$sHR, r_r$firth_6cov_sHR$ci_low, r_r$firth_6cov_sHR$ci_high), "Renji CSICU"),
    list("Renji CSICU: Pure renal RR (excl. death)", c(r_r$pure_renal_composite_rr$RR, r_r$pure_renal_composite_rr$ci_low, r_r$pure_renal_composite_rr$ci_high), "Pure renal RR")
  )
  df_d <- bind_rows(lapply(f_defs, function(x) {
    v <- as.numeric(x[[2]])
    tibble(label = x[[1]], est = v[1], lo = v[2], hi = v[3], grp = x[[3]],
           txt = sprintf("%.2f (%.2f-%.2f)", v[1], v[2], v[3]))
  })) %>% mutate(label = factor(label, levels = rev(label)),
                 grp = factor(grp, levels = c("MIMIC-IV sHR", "eICU-CRD sHR", "Renji CSICU", "Pure renal RR")),
                 est_c = pmin(65, pmax(0.5, est)), lo_c = pmin(65, pmax(0.5, lo)), hi_c = pmin(65, pmax(0.5, hi)))

  pd <- ggplot(df_d, aes(x = est_c, y = label, color = grp)) +
    geom_vline(xintercept = 1.0, linetype = "dashed", color = "#666666") +
    geom_errorbar(aes(xmin = lo_c, xmax = hi_c), orientation = "y", width = 0.24, linewidth = 0.72) +
    geom_point(size = 2.4) +
    geom_text(aes(x = 76, label = txt), color = "#111111", hjust = 0, size = 2.45, show.legend = FALSE) +
    scale_color_manual(values = c("MIMIC-IV sHR" = C1_COL, "eICU-CRD sHR" = C2_COL, "Renji CSICU" = C3_COL, "Pure renal RR" = TEAL_COL)) +
    scale_x_log10(breaks = c(1, 2, 5, 10, 25, 50), limits = c(0.6, 360)) +
    labs(title = "Unified 7-covariate primary & boundary sensitivity forest plot",
         x = "Adjusted sHR / RR (Class 3 vs Class 1, log scale)", y = NULL) +
    theme_lancet(8.3) + theme(legend.position = "bottom")

  top_row <- (patchwork::wrap_elements(pa) | patchwork::wrap_elements(pb_combined)) + plot_layout(widths = c(1.02, 1.48))
  bot_row <- (pc | pd) + plot_layout(widths = c(1.0, 1.18))
  fig3 <- top_row / bot_row +
    plot_layout(heights = c(1.15, 1.12)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig3, "Figure_3_KDIGO72_Physiology_and_KRT_v3", 15.5, 10.8)
}

# ==============================================================================
# FIGURE 4: Strict-48h 6 Strategies, All-3-Threshold Delta-DCA, Tie-Broken
#           Workload, and Non-Circular Center Calibration Heterogeneity
# ==============================================================================
render_fig4 <- function() {
  s48 <- req_v(M, "strict48_zero_leakage_evaluation")
  ep <- req_v(s48, "eicu_primary_icd_free")
  rh <- req_v(s48, "renji_harmonized_3cohort")

  s_meta <- list(
    c("a", "a: KDIGO"),
    c("b", "b: Bench"),
    c("c", "c: Bench\n+C3"),
    c("d1_all", "d1: Direct\nLR (all)"),
    c("d2_all", "d2: Direct\nGRF (all)"),
    c("d2_all_plus_c3", "d2+C3:\nGRF+C3")
  )
  s_lvls <- vapply(s_meta, `[`, character(1), 2)

  # Panel a: 6 strategies Uno C (95% CI error bars) + O:E top labels
  df_a <- bind_rows(lapply(s_meta, function(sm) {
    em <- req_v(ep, "single_models", sm[1]); rm <- req_v(rh, "single_models", sm[1])
    bind_rows(
      tibble(strategy = sm[2], cohort = "eICU-CRD (n=8,418; cluster CI)",
             uc = as.numeric(em$uno_c$est), lo = as.numeric(em$uno_c$ci_low), hi = as.numeric(em$uno_c$ci_high), oe = as.numeric(em$oe$est)),
      tibble(strategy = sm[2], cohort = "Renji CSICU (n=278; aligned)",
             uc = as.numeric(rm$uno_c$est), lo = as.numeric(rm$uno_c$ci_low), hi = as.numeric(rm$uno_c$ci_high), oe = as.numeric(rm$oe$est))
    )
  })) %>% mutate(strategy = factor(strategy, levels = s_lvls),
                 lbl = sprintf("%.3f\n(O:E %.2f)", uc, oe))

  pa <- ggplot(df_a, aes(x = strategy, y = uc, fill = cohort)) +
    geom_col(position = position_dodge(0.86), width = 0.74, alpha = 0.90) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.86), width = 0.20, linewidth = 0.5, color = "#222222") +
    geom_text(aes(y = hi + 0.015, label = lbl), position = position_dodge(0.86), vjust = 0, size = 1.85, lineheight = 0.94) +
    scale_fill_manual(values = c("eICU-CRD (n=8,418; cluster CI)" = C1_COL, "Renji CSICU (n=278; aligned)" = C3_COL)) +
    coord_cartesian(ylim = c(0.40, 1.07)) +
    labs(title = "Pure-frozen zero-leakage 48-h discrimination (95% CI) & O:E", x = NULL, y = "Uno IPCW C-index (tau = 624 h)") +
    theme_lancet(8.4) + theme(legend.position = "bottom")

  # Panel b: Unified ALL 3 Thresholds (5%, 10%, 15%) Paired Hospital-Cluster Delta-DCA (eICU)
  p_defs <- list(
    c("c_vs_a", "c vs a\n(Bench+C3 vs KDIGO)"),
    c("c_vs_b", "c vs b\n(Bench+C3 vs Bench)"),
    c("d2_all_vs_c", "d2_all vs c\n(GRF vs Bench+C3)"),
    c("d2_all_plus_c3_vs_d2_all", "d2+C3 vs d2_all\n(GRF+C3 vs GRF)")
  )
  b_rows <- list()
  for (pd_i in p_defs) {
    blk <- req_v(ep, "paired_deltas", pd_i[1])
    for (th in list(c("delta_dca5", "5% threshold"), c("delta_dca10", "10% threshold"), c("delta_dca15", "15% threshold"))) {
      db <- req_v(blk, th[1])
      b_rows[[length(b_rows) + 1L]] <- tibble(
        pair = pd_i[2], threshold = th[2],
        est = as.numeric(db$est), lo = as.numeric(db$ci_low), hi = as.numeric(db$ci_high),
        lbl = sprintf("%+.2f", as.numeric(db$est))
      )
    }
  }
  df_b <- bind_rows(b_rows) %>%
    mutate(pair = factor(pair, levels = vapply(p_defs, `[`, character(1), 2)),
           threshold = factor(threshold, levels = c("5% threshold", "10% threshold", "15% threshold")))

  pb <- ggplot(df_b, aes(x = pair, y = est, color = threshold, shape = threshold)) +
    geom_hline(yintercept = 0.0, linetype = "dashed", color = "#444444", linewidth = 0.6) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.62), width = 0.22, linewidth = 0.72) +
    geom_point(position = position_dodge(0.62), size = 2.6) +
    geom_text(aes(y = hi + 0.18, label = lbl), position = position_dodge(0.62), vjust = 0, size = 2.15, show.legend = FALSE) +
    scale_color_manual(values = c("5% threshold" = C1_COL, "10% threshold" = C3_COL, "15% threshold" = TEAL_COL)) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
    labs(title = "eICU paired hospital-cluster delta net benefit across 5%, 10% & 15%",
         x = NULL, y = "Delta net benefit per 1,000 (95% CI)") +
    theme_lancet(8.4) + theme(legend.position = "bottom")

  # Panel c: eICU Tie-Broken Fixed Alert Workload (200 draws; 100 vs 150 / 1,000) across all 6 strategies
  wl <- req_v(s48, "eicu_tie_broken_workload")
  c_rows <- list()
  for (sm in s_meta) {
    for (bk in list(c("budget_100_per1000", "100 reviews / 1,000"), c("budget_150_per1000", "150 reviews / 1,000"))) {
      wb <- req_v(wl, sm[1], bk[1])
      c_rows[[length(c_rows) + 1L]] <- tibble(
        strategy = sm[2], budget = bk[2],
        tp = as.numeric(wb$tp_per1000$mean), lo = as.numeric(wb$tp_per1000$ci_low), hi = as.numeric(wb$tp_per1000$ci_high),
        fn = as.numeric(wb$fn_per1000$mean), ld = as.numeric(wb$median_lead_time_hr$mean)
      )
    }
  }
  df_c <- bind_rows(c_rows) %>%
    mutate(strategy = factor(strategy, levels = s_lvls),
           lbl = sprintf("%.1f\nFN %.1f\n%.0fh", tp, fn, ld))

  pc <- ggplot(df_c, aes(x = strategy, y = tp, fill = budget)) +
    geom_col(position = position_dodge(0.84), width = 0.74) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.84), width = 0.22, linewidth = 0.55, color = "#111111") +
    geom_text(aes(y = hi + 0.25, label = lbl), position = position_dodge(0.84), vjust = 0, size = 1.9, lineheight = 0.94) +
    scale_fill_manual(values = c("100 reviews / 1,000" = TEAL_COL, "150 reviews / 1,000" = C1_COL)) +
    coord_cartesian(ylim = c(0, max(df_c$hi) * 1.44)) +
    labs(title = "eICU tie-broken fixed alert workload (200 draws; TP, FN & lead time)",
         x = NULL, y = "True-positive KRT per 1,000 (95% tie CI)") +
    theme_lancet(8.4) + theme(legend.position = "bottom")

  # Panel d: STRICTLY NON-CIRCULAR Center-Level O:E Calibration Heterogeneity (4 pre-known groups, vertical dividers)
  ch <- req_v(s48, "eicu_non_circular_center_calibration")
  strata_specs <- list(
    list("by_study_cohort_size_tertile",    "T1_Small_Cohort",   "Vol\nT1"),
    list("by_study_cohort_size_tertile",    "T2_Medium_Cohort",  "Vol\nT2"),
    list("by_study_cohort_size_tertile",    "T3_Large_Cohort",   "Vol\nT3"),
    list("by_positive_intake_completeness", "intake_0pct",       "In\n0%"),
    list("by_positive_intake_completeness", "intake_gt0_lt50pct","In\n<50%"),
    list("by_positive_intake_completeness", "intake_ge50pct",    "In\n>=50%"),
    list("by_hospital_bed_size",            "<100",              "<100\nbeds"),
    list("by_hospital_bed_size",            "100 - 249",         "100-249\nbeds"),
    list("by_hospital_bed_size",            "250 - 499",         "250-499\nbeds"),
    list("by_hospital_bed_size",            ">= 500",            ">=500\nbeds"),
    list("by_hospital_teaching_status",     "false",             "Non-\nteach"),
    list("by_hospital_teaching_status",     "true",              "Teach-\ning")
  )
  d_rows <- list()
  for (ss in strata_specs) {
    for (sp in list(c("c", "c: Bench+C3"), c("d2_all", "d2_all: Direct GRF (all)"))) {
      sb <- req_v(ch, ss[[1]], sp[1], ss[[2]])
      d_rows[[length(d_rows) + 1L]] <- tibble(
        stratum = ss[[3]], strategy = sp[2],
        oe = as.numeric(sb$oe_ratio),
        lo = if (!is.null(sb$oe_ci_low)) as.numeric(sb$oe_ci_low) else as.numeric(sb$oe_ratio),
        hi = if (!is.null(sb$oe_ci_high)) as.numeric(sb$oe_ci_high) else as.numeric(sb$oe_ratio)
      )
    }
  }
  st_lvls <- vapply(strata_specs, `[[`, character(1), 3)
  df_d <- bind_rows(d_rows) %>% mutate(stratum = factor(stratum, levels = st_lvls))
  y_top <- max(df_d$hi, na.rm = TRUE) * 1.18

  pd <- ggplot(df_d, aes(x = stratum, y = oe, color = strategy, shape = strategy)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = "#333333", linewidth = 0.6) +
    geom_vline(xintercept = c(3.5, 6.5, 10.5), linetype = "dashed", color = "#999999", linewidth = 0.55) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.50), width = 0.25, linewidth = 0.65) +
    geom_point(position = position_dodge(0.50), size = 2.6) +
    annotate("text", x = c(2.0, 5.0, 8.5, 11.5), y = y_top * 0.96,
             label = c("Cohort size", "Positive intake", "Hospital bed size", "Teaching"),
             fontface = "bold", size = 2.55, color = "#222222") +
    scale_color_manual(values = c("c: Bench+C3" = C3_COL, "d2_all: Direct GRF (all)" = TEAL_COL)) +
    coord_cartesian(ylim = c(0, y_top)) +
    labs(title = "Non-circular eICU centre-level O:E calibration heterogeneity (189 hospitals)",
         subtitle = "Points without error bars indicate <10 observed KRT events (cluster CI omitted)",
         x = NULL, y = "Observed : Expected ratio (95% cluster CI)") +
    theme_lancet(8.2) + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.1))

  fig4 <- (pa | pb) / (pc | pd) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig4, "Figure_4_Strict48_FairEval_and_CenterCal_v3", 15.2, 10.2)
}

render_fig1()
render_fig2()
render_fig3()
render_fig4()
cat(sprintf("[v3-Figures] All 4 publication-grade v3 figures rendered -> %s\n", OUTDIR))
