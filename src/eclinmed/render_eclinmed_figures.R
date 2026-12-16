#!/usr/bin/env Rscript
# ==============================================================================
# render_eclinmed_figures.R
# Publication-grade 4-figure renderer for eClinicalMedicine (The Lancet Discovery Science).
# Reads ONLY aggregate `eclinmed_master_numbers.json`.
# Outputs vector PDF + 300 dpi PNG for Figures 1-4.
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
MASTER_JSON <- get_arg("--master-json", "submission_eclinicalmedicine/eclinmed_master_numbers.json")
OUTDIR <- get_arg("--outdir", "submission_eclinicalmedicine/figures")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

M <- fromJSON(MASTER_JSON, simplifyVector = FALSE)

# Lancet Discovery Science colorblind-friendly palette
C1_COL    <- "#2B83BA"
C2_COL    <- "#E69F00"
C3_COL    <- "#C0392B"
TEAL_COL  <- "#1B7837"
SLATE_COL <- "#2C3E50"
GRAY_COL  <- "#7F8C8D"

theme_lancet <- function(base_size = 9) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 0.8, color = "#111111", hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#444444", hjust = 0),
      axis.title = element_text(size = base_size - 0.3, color = "#111111"),
      axis.text = element_text(size = base_size - 1.0, color = "#222222"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F4F6F8", color = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_dual <- function(p, stem, w, h) {
  ggsave(file.path(OUTDIR, paste0(stem, ".pdf")), p, width = w, height = h, device = "pdf")
  ggsave(file.path(OUTDIR, paste0(stem, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
}

fmt_int <- function(v) {
  if (is.null(v)) return("NA")
  if (is.character(v)) return(v)
  format(as.integer(v), big.mark = ",", trim = TRUE)
}

parse_med_iqr <- function(x) {
  if (is.null(x)) return(c(NA_real_, NA_real_, NA_real_))
  if (is.list(x)) {
    m <- if (!is.null(x$median)) as.numeric(x$median) else NA_real_
    l <- if (!is.null(x$q25)) as.numeric(x$q25) else m
    u <- if (!is.null(x$q75)) as.numeric(x$q75) else m
    return(c(m, l, u))
  }
  if (is.character(x)) {
    m <- regmatches(x, regexec("^\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\[\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*,\\s*([-+]?[0-9]+(?:\\.[0-9]+)?)\\s*\\]", x))[[1]]
    if (length(m) == 4L) return(as.numeric(m[2:4]))
  }
  c(NA_real_, NA_real_, NA_real_)
}

parse_pct <- function(x) {
  if (is.null(x)) return(NA_real_)
  if (is.numeric(x)) return(as.numeric(x))
  if (is.character(x)) {
    m <- regmatches(x, regexec("\\(([-+]?[0-9]+(?:\\.[0-9]+)?)%\\)", x))[[1]]
    if (length(m) == 2L) return(as.numeric(m[2]))
  }
  NA_real_
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ==============================================================================
# FIGURE 1: Cohort flow diagram and dual landmark evaluation timeline
# ==============================================================================
render_fig1 <- function() {
  is_real <- identical(M$execution_mode, "real")
  sc <- M$authoritative_cohort_scope
  m_fl <- sc$mimic_flow; e_fl <- sc$eicu_flow; r_fl <- sc$renji_flow
  e_h <- sc$eicu_hospitals; tot_h <- sc$total_hospitals

  boxes <- tibble(
    xmin = c(2, 2, 2, 2,   35.5, 35.5, 35.5, 35.5,   69, 69, 69, 69),
    xmax = c(31.5, 31.5, 31.5, 31.5,  65, 65, 65, 65,  98.5, 98.5, 98.5, 98.5),
    ymin = rep(c(80, 62, 44, 26), 3),
    ymax = rep(c(92.5, 74.5, 56.5, 38.5), 3),
    fill = c("#EAF2F8", "#FFFFFF", "#F8F9FA", "#F8F9FA",
             "#FEF6E7", "#FFFFFF", "#F8F9FA", "#F8F9FA",
             "#FDECEB", "#FFFFFF", "#F8F9FA", "#F8F9FA"),
    col  = c(C1_COL, C1_COL, GRAY_COL, GRAY_COL,
             C2_COL, C2_COL, GRAY_COL, GRAY_COL,
             C3_COL, C3_COL, GRAY_COL, GRAY_COL),
    title = c(
      "MIMIC-IV Discovery (US, 1 hospital)", "0-72 h Dynamic Subphenotyping", "48-h Landmark At-Risk Set", "72-h Landmark At-Risk Set",
      sprintf("eICU-CRD Validation (US, %s hospitals)", fmt_int(e_h)), "0-72 h Dynamic Subphenotyping", "48-h Landmark At-Risk Set", "72-h Landmark At-Risk Set",
      "Renji CSICU (China, 1 hospital)", "0-72 h Dynamic Subphenotyping", "48-h Landmark At-Risk Set", "72-h Landmark At-Risk Set"
    ),
    body = c(
      if (is_real) "94,458 stays screened\nAdult AHF/CS, ICU >=24h, no ESRD" else "Synthetic discovery cohort\nAdult AHF/CS, ICU >=24h, no ESRD",
      sprintf("n = %s trajectory-assigned\n4-marker multlcmm (6 windows)\nFrozen scaling & weights locked", fmt_int(m_fl$n_trajectory_assigned_masked)),
      sprintf("n = %s at risk at 48 h\nExcl. <=48h KRT (%s) | exit (%s)", fmt_int(m_fl$n_landmark_48h_masked), fmt_int(m_fl$n_excluded_early_krt_le48h_masked), fmt_int(m_fl$n_excluded_early_exit_le48h_masked)),
      sprintf("n = %s at risk at 72 h\nExcl. <=72h KRT (%s) | exit (%s)", fmt_int(m_fl$n_landmark_72h_masked), fmt_int(m_fl$n_excluded_early_krt_le72h_masked), fmt_int(m_fl$n_excluded_early_exit_le72h_masked)),

      if (is_real) "200,859 stays -> 9,222 eligible\n-6 missing all 4 trajectory markers" else sprintf("Synthetic multi-center cohort\n(%s hospitals)", fmt_int(e_h)),
      sprintf("n = %s trajectory-assigned\nZero-refit frozen transfer\n(Primary external validation)", fmt_int(e_fl$n_trajectory_assigned_masked)),
      sprintf("n = %s at risk at 48 h\nExcl. <=48h KRT (%s) | exit (%s)", fmt_int(e_fl$n_landmark_48h_masked), fmt_int(e_fl$n_excluded_early_krt_le48h_masked), fmt_int(e_fl$n_excluded_early_exit_le48h_masked)),
      sprintf("n = %s at risk at 72 h\nExcl. <=72h KRT (%s) | exit (%s)", fmt_int(e_fl$n_landmark_72h_masked), fmt_int(e_fl$n_excluded_early_krt_le72h_masked), fmt_int(e_fl$n_excluded_early_exit_le72h_masked)),

      if (is_real) "300 stays (2024.09-2026.06)\n-12 missing 28d status/timestamps" else "60 synthetic CSICU stays\nIRB RJ-202612036",
      sprintf("n = %s trajectory-assigned\nZero-refit transfer + echo LVEF\n& invasive CVP/RPP anchoring", fmt_int(r_fl$n_trajectory_assigned_masked)),
      sprintf("n = %s at risk at 48 h\nAlive & CRRT-free at 48 h\n(Pure-frozen fair comparator)", fmt_int(r_fl$n_landmark_48h_masked)),
      sprintf("n = %s at risk at 72 h\nAlive & CRRT-free at 72 h\n(Post-72h CRRT & pure renal)", fmt_int(r_fl$n_landmark_72h_masked))
    )
  ) %>% mutate(xm = (xmin + xmax) / 2)

  arrows_df <- tibble(
    x = rep(c(16.75, 50.25, 83.75), each = 3),
    y = rep(c(80, 62, 44), 3),
    yend = rep(c(74.8, 56.8, 38.8), 3),
    col = rep(c(C1_COL, C2_COL, C3_COL), each = 3)
  )

  p <- ggplot() +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, color = col), linewidth = 0.7) +
    scale_fill_identity() + scale_color_identity() +
    geom_text(data = boxes, aes(x = xm, y = ymax - 1.6, label = title, color = col), fontface = "bold", size = 3.0, vjust = 1) +
    geom_text(data = boxes, aes(x = xm, y = ymax - 4.7, label = body), color = "#222222", size = 2.65, vjust = 1, lineheight = 1.2) +
    geom_segment(data = arrows_df, aes(x = x, xend = x, y = y, yend = yend, color = col),
                 arrow = arrow(length = unit(0.18, "cm"), type = "closed"), linewidth = 0.7) +
    # Panel labels
    annotate("text", x = 1.2, y = 98.0, label = "a", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.8, y = 97.6,
             label = sprintf("Cohort flow diagram across %s hospitals on two continents (AHF, cardiogenic shock, and postoperative LCOS)", fmt_int(tot_h)),
             fontface = "bold", size = 3.7, hjust = 0, vjust = 1) +
    annotate("text", x = 1.2, y = 21.8, label = "b", fontface = "bold", size = 4.6, hjust = 0, vjust = 1) +
    annotate("text", x = 3.8, y = 21.4, label = "Dual landmark evaluation timeline (strict 0-48h physical truncation, zero look-ahead, 28-day horizon)",
             fontface = "bold", size = 3.6, hjust = 0, vjust = 1) +
    # Timeline axis with explicit nonlinear '//' break between 72 h (x=70) and 672 h (x=94)
    annotate("segment", x = 6, xend = 80.5, y = 9.5, yend = 9.5, color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = 83.5, xend = 94, y = 9.5, yend = 9.5, color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = c(80.6, 82.0), xend = c(82.0, 83.4), y = c(8.0, 8.0), yend = c(11.0, 11.0), color = SLATE_COL, linewidth = 1.0) +
    annotate("segment", x = c(6, 28, 50, 70, 94), xend = c(6, 28, 50, 70, 94), y = 8.2, yend = 10.8, color = SLATE_COL, linewidth = 0.8) +
    annotate("text", x = c(6, 28, 50, 70, 94), y = 7.3,
             label = c("0 h\nICU admit", "24 h", "48 h\nEarly-warning\nlandmark", "72 h\nTrajectory\nlandmark", "672 h (Day 28)\nOutcome horizon"),
             size = 2.7, vjust = 1, lineheight = 1.1) +
    annotate("rect", xmin = 6, xmax = 49.5, ymin = 11.6, ymax = 14.8, fill = "#D6EAF8", color = C1_COL, linewidth = 0.5) +
    annotate("text", x = 27.75, y = 13.2, label = "0-48 h strictly truncated features (no cross-48h UO back-allocation)", size = 2.7, fontface = "bold", color = C1_COL) +
    annotate("rect", xmin = 6, xmax = 69.5, ymin = 15.6, ymax = 18.8, fill = "#FEF5E7", color = C2_COL, linewidth = 0.5) +
    annotate("text", x = 37.75, y = 17.2, label = "0-72 h 6-window multlcmm trajectory window (pre-KRT verified)", size = 2.7, fontface = "bold", color = "#9A6700") +
    annotate("rect", xmin = 50.5, xmax = 94, ymin = 11.6, ymax = 14.8, fill = "#FADBD8", color = C3_COL, linewidth = 0.5) +
    annotate("text", x = 72.25, y = 13.2, label = "48h->28d pure-frozen KRT (tau=624h) | 72h->28d CIF (tau=600h)", size = 2.65, fontface = "bold", color = C3_COL) +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100), expand = FALSE) +
    theme_void() +
    theme(plot.background = element_rect(fill = "white", color = NA))

  save_dual(p, "Figure_1_Cohort_Flow_and_Timeline", 12.0, 7.5)
}

# ==============================================================================
# FIGURE 2: Top row = Panel a full-width (52%); Bottom row = b | c | d (48%)
# ==============================================================================
render_fig2 <- function() {
  tr_all <- M$fig2_pre_krt_trajectories
  hrs <- c(6, 18, 30, 42, 54, 66)
  tr_rows <- list()
  start_n_rows <- list()
  for (pair in list(c("mimic", "MIMIC-IV"), c("eicu", "eICU-CRD"), c("renji", "Renji CSICU"))) {
    ck <- pair[1]; clbl <- pair[2]
    cd <- tr_all[[ck]]
    n0_parts <- character(0)
    for (cls_k in c("Class_1", "Class_2", "Class_3")) {
      wins <- cd[[cls_k]]
      for (w in wins) {
        wi <- as.integer(w$window_idx)
        v <- parse_med_iqr(w$scr_mg_dl)
        if (wi == 0L) {
          n0 <- if (is.list(w$scr_mg_dl)) w$scr_mg_dl$n_masked else w$n_obs_rows_masked
          n0_parts <- c(n0_parts, sprintf("%s: n=%s", sub("Class_", "C", cls_k), as.character(n0 %||% "NA")))
        }
        if (is.finite(v[1])) {
          tr_rows[[length(tr_rows) + 1L]] <- tibble(
            cohort = clbl, subtype = gsub("_", " ", cls_k),
            hr = hrs[wi + 1L], med = v[1], q25 = v[2], q75 = v[3]
          )
        }
      }
    }
    start_n_rows[[length(start_n_rows) + 1L]] <- tibble(
      cohort = clbl, n0_lbl = paste("0-12h obs:", paste(n0_parts, collapse = " | "))
    )
  }
  df_a <- bind_rows(tr_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))
  df_a_n0 <- bind_rows(start_n_rows) %>% mutate(cohort = factor(cohort, levels = c("MIMIC-IV", "eICU-CRD", "Renji CSICU")))

  pa <- ggplot(df_a, aes(x = hr, y = med, color = subtype, fill = subtype)) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.14, color = NA) +
    geom_line(linewidth = 1.05) + geom_point(size = 2.1) +
    geom_text(data = df_a_n0, aes(x = 36, y = Inf, label = n0_lbl),
              inherit.aes = FALSE, vjust = 1.35, hjust = 0.5, size = 2.65, color = "#333333") +
    facet_wrap(~ cohort, nrow = 1, scales = "free_y") +
    scale_color_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_x_continuous(breaks = hrs, labels = c("0-12", "12-24", "24-36", "36-48", "48-60", "60-72")) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
    labs(title = "Pre-KRT censored 0-72 h serum creatinine trajectories across three cohorts",
         x = "12-h window from ICU admission (h)", y = "Serum creatinine (mg/dL)\nmedian & IQR") +
    theme_lancet(9.0) + theme(legend.position = "bottom")

  # Panel b: Marker ablation (3-marker & 2-marker vs 4-marker)
  ab_us <- M$fig2_marker_ablation$us_cohorts
  ab_rj <- M$fig2_marker_ablation$renji
  gn <- function(x) if (is.null(x)) 0 else as.numeric(x)
  df_b <- tibble(
    arm = factor(c("MIMIC\n3-m", "MIMIC\n2-m", "eICU\n3-m", "eICU\n2-m", "Renji\n3-m", "Renji\n2-m"),
                 levels = c("MIMIC\n3-m", "MIMIC\n2-m", "eICU\n3-m", "eICU\n2-m", "Renji\n3-m", "Renji\n2-m")),
    Agreement = c(
      gn(ab_us$model_3marker_no_fb$mimic$agreement_vs_4marker$overall_agreement_pct),
      gn(ab_us$model_2marker_scr_uo$mimic$agreement_vs_4marker$overall_agreement_pct),
      gn(ab_us$model_3marker_no_fb$eicu_frozen$agreement_vs_4marker$overall_agreement_pct),
      gn(ab_us$model_2marker_scr_uo$eicu_frozen$agreement_vs_4marker$overall_agreement_pct),
      gn(ab_rj$frozen_3marker_no_fb$agreement_vs_4marker$overall_agreement_pct),
      gn(ab_rj$frozen_2marker_scr_uo$agreement_vs_4marker$overall_agreement_pct)
    ),
    Jaccard_C3 = 100 * c(
      gn(ab_us$model_3marker_no_fb$mimic$agreement_vs_4marker$per_class$Class_3$jaccard),
      gn(ab_us$model_2marker_scr_uo$mimic$agreement_vs_4marker$per_class$Class_3$jaccard),
      gn(ab_us$model_3marker_no_fb$eicu_frozen$agreement_vs_4marker$per_class$Class_3$jaccard),
      gn(ab_us$model_2marker_scr_uo$eicu_frozen$agreement_vs_4marker$per_class$Class_3$jaccard),
      gn(ab_rj$frozen_3marker_no_fb$agreement_vs_4marker$class3_jaccard),
      gn(ab_rj$frozen_2marker_scr_uo$agreement_vs_4marker$class3_jaccard)
    )
  ) %>% pivot_longer(cols = c(Agreement, Jaccard_C3), names_to = "metric", values_to = "pct") %>%
    mutate(metric = ifelse(metric == "Agreement", "Overall agreement (%)", "Class 3 Jaccard (%)"))

  pb <- ggplot(df_b, aes(x = arm, y = pct, fill = metric)) +
    geom_col(position = position_dodge(0.78), width = 0.70) +
    geom_text(aes(label = sprintf("%.1f", pct)), position = position_dodge(0.78), vjust = -0.35, size = 2.2) +
    scale_fill_manual(values = c("Overall agreement (%)" = C1_COL, "Class 3 Jaccard (%)" = C3_COL)) +
    coord_cartesian(ylim = c(0, 116)) +
    labs(title = "Marker ablation (3-m & 2-m vs 4-m)", x = NULL, y = "Concordance (%)") +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  # Panel c: Renji CSICU mean-shift vs variance-compression counterfactuals
  cf <- M$fig2_renji_drift_and_added42$mean_shift_vs_variance_compression$counterfactual_class_counts
  sc_defs <- list(
    c("primary_frozen_mimic_mean_and_sd", "Frozen\n(MIMIC)", C1_COL),
    c("mean_shift_only_csicu_mean_mimic_sd", "Mean\nonly", TEAL_COL),
    c("variance_compression_only_mimic_mean_csicu_sd", "SD\nonly", C2_COL),
    c("full_local_z_csicu_mean_and_sd", "Full\nlocal Z", C3_COL)
  )
  df_c <- bind_rows(lapply(sc_defs, function(s) {
    b <- cf[[s[1]]]
    tibble(
      scenario = s[2], col = s[3],
      pct = gn(b$class3_pct),
      lbl = sprintf("n=%s\n(%.1f%%)\n[%+d]", as.character(b$class3_n_masked), gn(b$class3_pct), as.integer(gn(b$net_class3_expansion_vs_frozen)))
    )
  })) %>% mutate(scenario = factor(scenario, levels = vapply(sc_defs, `[`, character(1), 2)))

  pc <- ggplot(df_c, aes(x = scenario, y = pct, fill = col)) +
    geom_col(width = 0.58, color = "#333333", linewidth = 0.3) +
    scale_fill_identity() +
    geom_text(aes(label = lbl), vjust = -0.20, size = 2.35, lineheight = 0.98) +
    coord_cartesian(ylim = c(0, max(45, max(df_c$pct) * 1.42))) +
    labs(title = "Renji scaling drift", x = NULL, y = "Assigned to Class 3 (%)") +
    theme_lancet(8.5)

  # Panel d: Renji 3 mutually exclusive groups with explicit +0.24 / 0 / -0.24 vertical offsets
  prof <- M$fig2_renji_drift_and_added42$three_group_profile$clinical_and_outcome_profiles
  names_v <- vapply(prof, function(r) as.character(r$variable), character(1))
  specs_d <- list(
    c("Baseline LVEF (%)", "LVEF (%)", "med"),
    c("Patient-level 0-72h median CVP (mmHg)", "CVP (mmHg)", "med"),
    c("Patient-level 0-72h median RPP (mmHg)", "RPP (mmHg)", "med"),
    c("Peak VIS 0-72h", "Peak VIS", "med"),
    c("Post-72h new-onset CRRT (within 72h landmark)", "Post-72h CRRT (%)", "pct"),
    c("28-day mortality", "28-d Death (%)", "pct")
  )
  y_lvls <- rev(vapply(specs_d, `[`, character(1), 2))
  offsets <- c(0.24, 0.0, -0.24)
  d_rows <- list()
  for (sp in specs_d) {
    idx <- match(sp[1], names_v)
    if (is.na(idx)) next
    r <- prof[[idx]]
    vals <- vapply(c("Core_Class3", "Added_by_Local_Z", "Concordant_Non_Class3"), function(g) {
      if (sp[3] == "med") parse_med_iqr(r[[g]])[1] else parse_pct(r[[g]])
    }, numeric(1))
    vmax <- max(vals[is.finite(vals)], 1e-6)
    y_base <- match(sp[2], y_lvls)
    for (gi in 1:3) {
      if (is.finite(vals[gi])) {
        d_rows[[length(d_rows) + 1L]] <- tibble(
          metric = sp[2],
          y_pos = y_base + offsets[gi],
          group = c("Core Class 3", "Added by Local-Z", "Concordant Non-C3")[gi],
          rel = vals[gi] / vmax,
          val_lbl = sprintf("%.1f", vals[gi])
        )
      }
    }
  }
  df_d <- bind_rows(d_rows) %>%
    mutate(group = factor(group, levels = c("Core Class 3", "Added by Local-Z", "Concordant Non-C3")))

  pd <- ggplot(df_d, aes(x = rel, y = y_pos, color = group, shape = group)) +
    geom_hline(yintercept = seq(1.5, length(y_lvls) - 0.5, by = 1), color = "#EFEFEF", linewidth = 0.4) +
    geom_point(size = 2.6) +
    geom_text(aes(label = val_lbl), hjust = -0.32, size = 2.35, show.legend = FALSE) +
    scale_color_manual(values = c("Core Class 3" = C3_COL, "Added by Local-Z" = C2_COL, "Concordant Non-C3" = C1_COL)) +
    scale_y_continuous(breaks = seq_along(y_lvls), labels = y_lvls, limits = c(0.55, length(y_lvls) + 0.45)) +
    coord_cartesian(xlim = c(0, 1.24)) +
    labs(title = "Renji 3-group profile (Core C3 vs Added-by-Local-Z)",
         x = "Normalized scale (row max = 1.0; annotated with observed median or %)", y = NULL) +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  bottom_row <- (pb | pc | pd) + plot_layout(widths = c(1.15, 0.85, 1.35))
  fig2 <- pa / bottom_row +
    plot_layout(heights = c(1.15, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig2, "Figure_2_Trajectories_Ablation_and_Drift", 15.0, 9.2)
}

# ==============================================================================
# FIGURE 3: Top row = a (38%) | b (62%, unified y 0-13.5% + risk table); Bottom = c
# ==============================================================================
render_fig3 <- function() {
  us_h <- M$fig3_hemodynamics_and_cif$us_hemodynamics
  rj_h <- M$fig3_hemodynamics_and_cif$renji_hemodynamics
  gn <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  pull3 <- function(src, field, is_med = FALSE) {
    vapply(c("Class_1", "Class_2", "Class_3"), function(ck) {
      v <- src[[ck]][[field]]
      if (is_med) parse_med_iqr(v)[1] else gn(v)
    }, numeric(1))
  }
  a_lvls <- c("MIMIC\nCVP>12%", "eICU\nCVP>12%", "Renji\nCVP>12%", "Renji\nRPP<60%", "Renji\nMedian\nLVEF (%)")
  df_a <- bind_rows(
    tibble(metric = a_lvls[1], subtype = c("Class 1", "Class 2", "Class 3"), val = pull3(us_h$mimic$by_class, "cvp_windows_gt12_pct")),
    tibble(metric = a_lvls[2], subtype = c("Class 1", "Class 2", "Class 3"), val = pull3(us_h$eicu$by_class, "cvp_windows_gt12_pct")),
    tibble(metric = a_lvls[3], subtype = c("Class 1", "Class 2", "Class 3"), val = pull3(rj_h, "cvp_windows_gt12_pct")),
    tibble(metric = a_lvls[4], subtype = c("Class 1", "Class 2", "Class 3"), val = pull3(rj_h, "rpp_windows_lt60_pct")),
    tibble(metric = a_lvls[5], subtype = c("Class 1", "Class 2", "Class 3"), val = pull3(rj_h, "lvef_pct", TRUE))
  ) %>% filter(is.finite(val)) %>%
    mutate(metric = factor(metric, levels = a_lvls))

  pa <- ggplot(df_a, aes(x = metric, y = val, fill = subtype)) +
    geom_vline(xintercept = 4.5, linetype = "dashed", color = "#AAAAAA", linewidth = 0.5) +
    geom_col(position = position_dodge(0.76), width = 0.70) +
    geom_text(aes(label = sprintf("%.0f", val)), position = position_dodge(0.76), vjust = -0.35, size = 2.3) +
    scale_fill_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    coord_cartesian(ylim = c(0, 108)) +
    labs(title = "Invasive congestion & baseline echo LVEF", x = NULL, y = "Percentage (%)") +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  # Panel b: 72h Landmark Fine-Gray CIF across 3 cohorts (unified y 0-13.5% + at-risk table below)
  us_cif <- M$fig3_hemodynamics_and_cif$us_cif_and_authoritative_sHR
  rj_cif <- M$fig3_hemodynamics_and_cif$renji_cif
  fmt_p <- function(p) {
    if (is.null(p) || !is.finite(as.numeric(p))) return("NA")
    pv <- as.numeric(p); if (pv < 0.0001) "<0.0001" else sprintf("%.4f", pv)
  }
  cif_rows <- list(); rt_rows <- list(); cif_levels <- character(0)
  for (item in list(
    list("MIMIC-IV", us_cif$mimic$cif_curves_0_to_600h, us_cif$mimic$grays_test_p, us_cif$mimic$risk_table_at_risk_masked),
    list("eICU-CRD", us_cif$eicu$cif_curves_0_to_600h, us_cif$eicu$grays_test_p, us_cif$eicu$risk_table_at_risk_masked),
    list("Renji CSICU", rj_cif$cif_curves_0_to_600h, rj_cif$grays_test_p, rj_cif$risk_table_at_risk_masked)
  )) {
    ttl <- sprintf("%s (Gray P %s)", item[[1]], fmt_p(item[[3]]))
    cif_levels <- c(cif_levels, ttl)
    for (ck in c("Class_1", "Class_2", "Class_3")) {
      pts <- item[[2]][[ck]]
      if (length(pts)) {
        cif_rows[[length(cif_rows) + 1L]] <- tibble(
          cohort = ttl, subtype = gsub("_", " ", ck),
          time_hr = vapply(pts, function(z) as.numeric(z$time_hr), numeric(1)),
          cif_pct = vapply(pts, function(z) as.numeric(z$cif_pct), numeric(1))
        )
      }
      rt_c <- item[[4]][[ck]]
      if (is.list(rt_c)) {
        for (tk in c("h0", "h240", "h480", "h600")) {
          rt_rows[[length(rt_rows) + 1L]] <- tibble(
            cohort = ttl, subtype = sub("Class_", "C", ck),
            time_hr = as.numeric(sub("^h", "", tk)),
            n_lbl = as.character(rt_c[[tk]] %||% "")
          )
        }
      }
    }
  }
  df_b <- bind_rows(cif_rows) %>% mutate(cohort = factor(cohort, levels = cif_levels))
  df_rt <- bind_rows(rt_rows) %>% mutate(cohort = factor(cohort, levels = cif_levels),
                                         subtype = factor(subtype, levels = c("C3", "C2", "C1")))

  # Compute unified y ceiling: 13.5% for real data (or slightly higher if mock synthetic data exceeds 13.5%)
  y_max_cif <- if (identical(M$execution_mode, "real")) 13.5 else max(13.5, max(df_b$cif_pct, na.rm = TRUE) * 1.08)

  pb_curve <- ggplot(df_b, aes(x = time_hr, y = cif_pct, color = subtype)) +
    geom_step(linewidth = 1.0) +
    facet_wrap(~ cohort, nrow = 1) +
    scale_color_manual(values = c("Class 1" = C1_COL, "Class 2" = C2_COL, "Class 3" = C3_COL)) +
    scale_x_continuous(breaks = c(0, 240, 480, 600), limits = c(-25, 625)) +
    coord_cartesian(ylim = c(0, y_max_cif)) +
    labs(title = "72-h landmark 28-day acute KRT / CRRT CIF (dual competing, unified scale)",
         x = NULL, y = "Cumulative incidence (%)") +
    theme_lancet(8.8) + theme(legend.position = "top", plot.margin = margin(6, 8, 2, 8))

  pb_rt <- ggplot(df_rt, aes(x = time_hr, y = subtype, label = n_lbl, color = subtype)) +
    geom_text(size = 2.35, fontface = "bold") +
    facet_wrap(~ cohort, nrow = 1) +
    scale_color_manual(values = c("C1" = C1_COL, "C2" = C2_COL, "C3" = C3_COL), guide = "none") +
    scale_x_continuous(breaks = c(0, 240, 480, 600), limits = c(-25, 625)) +
    labs(x = "Hours since 72-h landmark (at-risk counts below)", y = "At risk") +
    theme_lancet(8.0) +
    theme(strip.text = element_blank(), strip.background = element_blank(),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          plot.margin = margin(0, 8, 4, 8))

  pb_combined <- pb_curve / pb_rt + plot_layout(heights = c(4.2, 1.15))

  # Panel c: Cross-cohort & Subgroup Forest Plot
  fi <- M$fig3_hemodynamics_and_cif$forest_inputs
  pick3 <- function(blk) {
    if (!is.list(blk)) return(NULL)
    e <- blk$adj_sHR %||% blk$adjusted_sHR %||% blk$adj_sHR_c3_vs_c1 %||% blk$pars_adj_sHR %||% blk$estimate %||% blk$RR
    l <- blk$ci_low %||% blk$ci_lower95
    u <- blk$ci_high %||% blk$ci_upper95
    if (is.null(e) || is.null(l) || is.null(u)) return(NULL)
    c(as.numeric(e), as.numeric(l), as.numeric(u))
  }
  f_defs <- list(
    list("MIMIC-IV: Primary acute KRT (28d, dual comp.)", pick3(us_cif$mimic$authoritative_adj_sHR_c3_vs_c1), C1_COL),
    list("MIMIC-IV: Posterior-weighted soft assignment", pick3(fi$audit_04_posterior_weighted$mimic$posterior_weighted_soft_assignment$acute_krt_28d_dual_comp), C1_COL),
    list("MIMIC-IV: AHF without cardiogenic shock", pick3(fi$audit_05_etiology$mimic$ahf_without_cs$lm72_acute_krt_28d_c3_vs_c1), TEAL_COL),
    list("MIMIC-IV: Cardiogenic shock subgroup", pick3(fi$audit_05_etiology$mimic$cardiogenic_shock$lm72_acute_krt_28d_c3_vs_c1), TEAL_COL),
    list("eICU-CRD: Primary acute KRT (28d, dual comp.)", pick3(us_cif$eicu$authoritative_adj_sHR_c3_vs_c1), C2_COL),
    list("eICU-CRD: 6-var hospital-cluster bootstrap (1,000 reps)", pick3(fi$audit_05_cluster_boot_sHR), C2_COL),
    list("eICU-CRD: Posterior-weighted soft assignment", pick3(fi$audit_04_posterior_weighted$eicu$posterior_weighted_soft_assignment$acute_krt_28d_dual_comp), C2_COL),
    list("eICU-CRD: AHF without cardiogenic shock", pick3(fi$audit_05_etiology$eicu$ahf_without_cs$lm72_acute_krt_28d_c3_vs_c1), TEAL_COL),
    list("eICU-CRD: Cardiogenic shock subgroup", pick3(fi$audit_05_etiology$eicu$cardiogenic_shock$lm72_acute_krt_28d_c3_vs_c1), TEAL_COL),
    list("Renji CSICU: Parsimonious adj. CRRT sHR", pick3(fi$audit_06_renji_pw$hard_assignment_dual_comp), C3_COL),
    list("Renji CSICU: Posterior-weighted CRRT sHR", pick3(fi$audit_06_renji_pw$soft_assignment_dual_comp), C3_COL),
    list("Renji CSICU: Pure renal composite RR (excl. death)", pick3(fi$audit_06_renji_pure_renal$parsimonious_adj_age_sofa_c3_vs_c1), C3_COL)
  )
  f_rows <- lapply(f_defs, function(x) {
    if (is.null(x[[2]])) return(NULL)
    tibble(label = x[[1]], est = x[[2]][1], lo = x[[2]][2], hi = x[[2]][3], col = x[[3]],
           txt = sprintf("%.2f (%.2f-%.2f)", x[[2]][1], x[[2]][2], x[[2]][3]))
  })
  df_c <- bind_rows(f_rows) %>%
    mutate(label = factor(label, levels = rev(label)),
           est_c = pmin(60, pmax(0.25, est)), lo_c = pmin(60, pmax(0.25, lo)), hi_c = pmin(60, pmax(0.25, hi)))

  pc <- ggplot(df_c, aes(x = est_c, y = label, color = col)) +
    geom_vline(xintercept = 1.0, linetype = "dashed", color = "#666666") +
    geom_errorbar(aes(xmin = lo_c, xmax = hi_c), orientation = "y", width = 0.24, linewidth = 0.75) +
    geom_point(size = 2.6) +
    geom_text(aes(x = 68, label = txt), color = "#111111", hjust = 0, size = 2.8) +
    scale_color_identity() +
    scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 25, 50), limits = c(0.25, 220)) +
    labs(title = "Cross-continental 72-h landmark KRT risk gradient & sensitivity analyses",
         x = "Adjusted sHR / RR (Class 3 vs Class 1, log scale)", y = NULL) +
    theme_lancet(8.5)

  top_row <- (patchwork::free(pa) | patchwork::wrap_elements(pb_combined)) + plot_layout(widths = c(0.95, 1.60))
  fig3 <- top_row / pc +
    plot_layout(heights = c(1.30, 1.0)) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig3, "Figure_3_Hemodynamics_and_72h_KRT_Risk", 14.5, 9.8)
}

# ==============================================================================
# FIGURE 4: 48-h pure-frozen evaluation, DCA (+Treat all), workload & center dots
# ==============================================================================
render_fig4 <- function() {
  f4 <- M$fig4_48h_pure_frozen
  e_st <- f4$eicu_coords$strategies; r_st <- f4$csicu_coords$strategies
  gn <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
  s_meta <- list(
    c("strategy_a_kdigo", "a: KDIGO", GRAY_COL),
    c("strategy_b_9var", "b: 9-var", C1_COL),
    c("strategy_c_9var_plus_c3", "c: 9-var+C3", C3_COL),
    c("strategy_d1_direct_logistic", "d1: Direct LR", C2_COL),
    c("strategy_d2_direct_grf", "d2: Direct GRF", TEAL_COL)
  )
  s_lvls <- vapply(s_meta, `[`, character(1), 2)

  # Panel a: Wider dodge + smaller annotation font to prevent O:E touching
  df_a <- bind_rows(lapply(s_meta, function(sm) {
    bind_rows(
      tibble(strategy = sm[2], cohort = "eICU-CRD", uc = gn(e_st[[sm[1]]]$uno_ipcw_cindex), oe = gn(e_st[[sm[1]]]$oe_ratio)),
      tibble(strategy = sm[2], cohort = "Renji CSICU", uc = gn(r_st[[sm[1]]]$uno_ipcw_cindex), oe = gn(r_st[[sm[1]]]$oe_ratio))
    )
  })) %>% mutate(strategy = factor(strategy, levels = s_lvls),
                 lbl = sprintf("%.3f\n(O:E %.2f)", uc, oe))

  pa <- ggplot(df_a, aes(x = strategy, y = uc, fill = cohort)) +
    geom_col(position = position_dodge(0.86), width = 0.76) +
    geom_text(aes(label = lbl), position = position_dodge(0.86), vjust = -0.22, size = 1.85, lineheight = 0.96) +
    scale_fill_manual(values = c("eICU-CRD" = C1_COL, "Renji CSICU" = C3_COL)) +
    coord_cartesian(ylim = c(0.40, 1.09)) +
    labs(title = "48-h pure-frozen discrimination & O:E calibration", x = NULL, y = "Uno IPCW C-index (tau = 624 h)") +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  # Panel b: Pure-frozen DCA + clipped light gray dashed 'Treat all'
  dca_rows <- list(); ta_rows <- list()
  for (pair in list(list("eICU-CRD", f4$eicu_coords), list("Renji CSICU", f4$csicu_coords))) {
    clbl <- pair[[1]]; blk <- pair[[2]]
    s_nbs <- numeric(0)
    for (sm in s_meta) {
      pts <- blk$strategies[[sm[1]]]$dca_net_benefit_per1000
      if (length(pts)) {
        nbs <- vapply(pts, function(z) as.numeric(z$net_benefit_per1000), numeric(1))
        s_nbs <- c(s_nbs, nbs)
        dca_rows[[length(dca_rows) + 1L]] <- tibble(
          cohort = clbl, strategy = sm[2],
          thr = vapply(pts, function(z) as.numeric(z$threshold_pct), numeric(1)),
          nb  = nbs
        )
      }
    }
    ta <- blk$treat_all_dca
    if (length(ta) && length(s_nbs)) {
      y_lo <- min(0, min(s_nbs, na.rm = TRUE)) - 5
      y_hi <- max(s_nbs, na.rm = TRUE) * 1.05
      ta_df <- tibble(
        cohort = clbl, strategy = "Treat all",
        thr = vapply(ta, function(z) as.numeric(z$threshold_pct), numeric(1)),
        nb  = vapply(ta, function(z) as.numeric(z$net_benefit_per1000), numeric(1))
      ) %>% filter(nb >= y_lo & nb <= y_hi)
      ta_rows[[length(ta_rows) + 1L]] <- ta_df
    }
  }
  df_b <- bind_rows(dca_rows) %>% mutate(strategy = factor(strategy, levels = s_lvls))
  df_ta <- bind_rows(ta_rows)
  col_map <- c(setNames(vapply(s_meta, `[`, character(1), 3), s_lvls), "Treat all" = "#999999")

  pb <- ggplot(df_b, aes(x = thr, y = nb, color = strategy)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#333333", linewidth = 0.5) +
    geom_line(data = df_ta, aes(x = thr, y = nb, color = strategy), linetype = "dashed", linewidth = 0.75) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~ cohort, nrow = 1, scales = "free_y") +
    scale_color_manual(values = col_map) +
    coord_cartesian(xlim = c(1, 25)) +
    labs(title = "Pure-frozen 48-h decision curve analysis", x = "Threshold probability (%)", y = "Net benefit (per 1,000)") +
    theme_lancet(8.5) + theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2))

  # Panel c: Fixed Alert Workload (100 vs 150 per 1,000) in eICU
  df_c <- bind_rows(lapply(s_meta, function(sm) {
    w100 <- e_st[[sm[1]]]$workload_100; w150 <- e_st[[sm[1]]]$workload_150
    bind_rows(
      tibble(strategy = sm[2], budget = "100 alerts / 1,000", tp = gn(w100$tp_per1000), fn = gn(w100$fn_per1000)),
      tibble(strategy = sm[2], budget = "150 alerts / 1,000", tp = gn(w150$tp_per1000), fn = gn(w150$fn_per1000))
    )
  })) %>% mutate(strategy = factor(strategy, levels = s_lvls),
                 lbl = sprintf("TP %.1f\nFN %.1f", tp, fn))

  pc <- ggplot(df_c, aes(x = strategy, y = tp, fill = budget)) +
    geom_col(position = position_dodge(0.82), width = 0.74) +
    geom_text(aes(label = lbl), position = position_dodge(0.82), vjust = -0.25, size = 2.0, lineheight = 0.98) +
    scale_fill_manual(values = c("100 alerts / 1,000" = TEAL_COL, "150 alerts / 1,000" = C1_COL)) +
    coord_cartesian(ylim = c(0, max(20, max(df_c$tp, na.rm = TRUE) * 1.38))) +
    labs(title = "eICU fixed alert workload (100 vs 150 reviews / 1,000)", x = NULL, y = "True-positive KRT per 1,000") +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  # Panel d: Grouped dot plot (NO connecting lines across unrelated strata) + vertical divider
  vt <- f4$eicu_center_calibration$volume_tertiles
  ep <- f4$eicu_center_calibration$event_presence
  st_list <- list(
    list("Vol T1\n(Low)", vt$volume_tertile_1),
    list("Vol T2\n(Mid)", vt$volume_tertile_2),
    list("Vol T3\n(High)", vt$volume_tertile_3),
    list("Centers\n>=1 KRT", ep$hospitals_with_ge1_krt48),
    list("Centers\n0 KRT", ep$hospitals_with_0_krt48)
  )
  d_rows <- list()
  for (st in st_list) {
    if (is.null(st[[2]])) next
    for (p_s in list(c("strategy_b_9var", "b: 9-var"), c("strategy_c_9var_c3", "c: 9-var+C3"), c("strategy_d2_direct_grf", "d2: Direct GRF"))) {
      oe_v <- gn(st[[2]][[p_s[1]]]$oe)
      if (is.finite(oe_v)) d_rows[[length(d_rows) + 1L]] <- tibble(stratum = st[[1]], strategy = p_s[2], oe = oe_v)
    }
  }
  df_d <- bind_rows(d_rows) %>%
    mutate(stratum = factor(stratum, levels = c("Vol T1\n(Low)", "Vol T2\n(Mid)", "Vol T3\n(High)", "Centers\n>=1 KRT", "Centers\n0 KRT")))
  y_top_d <- max(1.3, max(df_d$oe, na.rm = TRUE) * 1.16)

  pd <- ggplot(df_d, aes(x = stratum, y = oe, color = strategy, shape = strategy)) +
    geom_hline(yintercept = 1.0, linetype = "dashed", color = "#444444", linewidth = 0.6) +
    geom_vline(xintercept = 3.5, linetype = "dashed", color = "#999999", linewidth = 0.6) +
    geom_point(position = position_dodge(width = 0.45), size = 3.2) +
    annotate("text", x = 2.0, y = y_top_d * 0.96, label = "Hospital volume tertiles", fontface = "bold", size = 2.8, color = "#333333") +
    annotate("text", x = 4.5, y = y_top_d * 0.96, label = "Event presence", fontface = "bold", size = 2.8, color = "#333333") +
    scale_color_manual(values = c("b: 9-var" = C1_COL, "c: 9-var+C3" = C3_COL, "d2: Direct GRF" = TEAL_COL)) +
    coord_cartesian(ylim = c(0, y_top_d)) +
    labs(title = "eICU center-level O:E calibration heterogeneity", x = NULL, y = "Observed : Expected ratio (O:E)") +
    theme_lancet(8.5) + theme(legend.position = "bottom")

  fig4 <- (pa | pb) / (pc | pd) +
    plot_annotation(tag_levels = "a") &
    theme(plot.tag = element_text(face = "bold", size = 12))
  save_dual(fig4, "Figure_4_48h_Pure_Frozen_Fair_Eval", 13.6, 9.4)
}

render_fig1()
render_fig2()
render_fig3()
render_fig4()
cat(sprintf("[eClinMed-Figures] Rendered Figures 1-4 (PDF + 300 dpi PNG) -> %s\n", OUTDIR))
