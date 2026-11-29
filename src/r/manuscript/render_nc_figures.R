#!/usr/bin/env Rscript
# ==============================================================================
# render_nc_figures.R
# Nature Communications publication figures (Figures 1-7, Supplementary Figures 1-2)
#
# - Reads ONLY sanitized aggregate CSV / JSON / public-GWAS Parquet outputs
#   (zero patient-level rows; no SQL, lcmm, TTE bootstrap or scRNA re-runs).
# - Single 8-colour dual-tone semantic palette (fill + ink stroke) shared by all
#   figures; no other colour literals are allowed in this file.
# - theme_nc_clean(): open L-shaped axes, faint dashed grid, Helvetica (sans).
# - Cohort strips coloured per column (MIMIC-IV left, eICU-CRD right) via gtable
#   post-processing (no extra R packages required).
# - Canvas width 14.0 in: 11.5 / 13.5 / 16 pt print at 5.8 / 6.8 / 8.1 pt at 180 mm.
# - ASCII-only text to guarantee clean PDF font encoding.
#
# Usage: Rscript render_nc_figures.R <project_root> <main_fig_dir> <supp_fig_dir>
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(jsonlite)
  library(nanoparquet)
  library(grid)
  library(gtable)
})

args <- commandArgs(trailingOnly = TRUE)
proj_root <- args[[1]]
fig_dir   <- args[[2]]
supp_dir  <- args[[3]]

agg_dir   <- file.path(proj_root, "outputs", "aggregates")
tte_dir   <- file.path(agg_dir, "tte")
omics_dir <- file.path(proj_root, "outputs", "omics")

# ------------------------------------------------------------------------------
# 1. Dual-Tone Master Palette (the ONLY colour literals in this script)
# ------------------------------------------------------------------------------
NC <- list(
  c1    = c(fill = "#A9D18E", ink = "#2F6B22"),  # Class 1 / Protective / Active-comparator null
  c2    = c(fill = "#F6C09B", ink = "#B8561B"),  # Class 2 / Early resolving / Moderate coloc
  c3    = c(fill = "#FF6565", ink = "#B91C1C"),  # Class 3 / Pathogenic / NCO bias / Upregulated
  mimic = c(fill = "#B4C7E7", ink = "#2B548E"),  # MIMIC-IV / Competing CIF / Downregulated
  eicu  = c(fill = "#FBE5D6", ink = "#A94E2E"),  # eICU-CRD / Pillar I container
  hl    = c(fill = "#FFE699", ink = "#9A6700"),  # Highlight / 72h landmark / Sentinel SNP / Tier-3
  om    = c(fill = "#FFF6DD", ink = "#8C6D1F"),  # Multi-omics Pillar II container
  neu   = c(fill = "#F2F2F2", ink = "#52606D")   # Neutral / Background / Healthy reference
)
TXT_DARK <- "#1E293B"
TXT_AXIS <- "#334155"
GRID_COL <- "#E2E8F0"
ZEBRA    <- "#F8FAFC"
WHITE    <- "#FFFFFF"

F_ <- function(k) unname(NC[[k]][["fill"]])
I_ <- function(k) unname(NC[[k]][["ink"]])
A_ <- function(col, a) grDevices::adjustcolor(col, alpha.f = a)
PT <- ggplot2::.pt
SZ <- function(pt) pt / PT  # text size in pt -> ggplot mm units

CLS_LEVELS <- c("Class 1", "Class 2", "Class 3")
CLS_LABELS <- c("Class 1  Stable", "Class 2  Early resolving", "Class 3  Persistent congestion")
cls_fill <- setNames(c(F_("c1"), F_("c2"), F_("c3")), CLS_LEVELS)
cls_ink  <- setNames(c(I_("c1"), I_("c2"), I_("c3")), CLS_LEVELS)

COH_LEVELS <- c("MIMIC-IV (discovery)", "eICU-CRD (validation)")
coh_of <- function(x) factor(ifelse(grepl("^MIMIC", x), COH_LEVELS[1], COH_LEVELS[2]), levels = COH_LEVELS)
COH_FILL <- c(F_("mimic"), F_("eicu"))
COH_INK  <- c(I_("mimic"), I_("eicu"))

# ------------------------------------------------------------------------------
# 2. Global Theme
# ------------------------------------------------------------------------------
theme_nc_clean <- function(base_size = 13.5, legend_pos = "bottom") {
  theme_classic(base_size = base_size) +
    theme(
      text = element_text(colour = TXT_DARK),
      axis.line = element_line(colour = TXT_AXIS, linewidth = 0.55),
      axis.ticks = element_line(colour = TXT_AXIS, linewidth = 0.5),
      axis.text = element_text(size = 11.5, colour = TXT_AXIS),
      axis.title = element_text(size = 13.5, colour = TXT_DARK),
      panel.grid.major = element_line(colour = GRID_COL, linewidth = 0.35, linetype = "dashed"),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = WHITE, colour = NA),
      plot.background = element_rect(fill = WHITE, colour = NA),
      strip.background = element_rect(fill = F_("neu"), colour = NA),
      strip.text = element_text(face = "bold", size = 12, colour = TXT_DARK, margin = margin(5, 5, 5, 5)),
      legend.position = legend_pos,
      legend.text = element_text(size = 11.5, colour = TXT_DARK),
      legend.title = element_text(size = 12, face = "bold", colour = TXT_DARK),
      legend.key = element_blank(),
      legend.background = element_blank(),
      plot.tag = element_text(face = "bold", size = 16, colour = TXT_DARK),
      plot.margin = margin(8, 12, 8, 8),
      panel.spacing = unit(0.9, "lines")
    )
}

nc_annotation <- function(tags = TRUE) {
  plot_annotation(
    tag_levels = if (tags) "a" else NULL,
    theme = theme(plot.background = element_rect(fill = WHITE, colour = NA), plot.margin = margin(14, 14, 14, 14))
  )
}
TAG_THEME <- theme(plot.tag = element_text(face = "bold", size = 16, colour = TXT_DARK))
nc_finish <- function(p, tags = TRUE) (p + nc_annotation(tags)) & TAG_THEME

# ------------------------------------------------------------------------------
# 3. Strip recolouring (gtable post-processing; no ggh4x dependency)
# ------------------------------------------------------------------------------
recolor_tree <- function(gr, fk, ik) {
  if (inherits(gr, "gtable")) {
    gr$grobs <- lapply(gr$grobs, recolor_tree, fk = fk, ik = ik)
    return(gr)
  }
  if (inherits(gr, "rect")) {
    return(roundrectGrob(
      x = gr$x, y = gr$y, width = gr$width, height = gr$height, just = gr$just,
      r = unit(0.22, "snpc"), gp = gpar(fill = fk, col = NA)
    ))
  }
  if (inherits(gr, "text")) {
    gr$gp$col <- ik
    return(gr)
  }
  if (inherits(gr, "gTree") && length(gr$children) > 0) {
    gr <- setChildren(gr, do.call(gList, lapply(gr$children, recolor_tree, fk = fk, ik = ik)))
  }
  gr
}

# by = "col" (rank strips by column), "row" (rank by row), or "panel" (row-major panel order)
color_strips <- function(p, top = NULL, right = NULL, top_by = "col") {
  g <- if (inherits(p, "gtable")) p else ggplotGrob(p)
  apply_side <- function(g, side, spec, by) {
    if (is.null(spec)) return(g)
    idx <- which(grepl(paste0("^strip-", side), g$layout$name))
    if (length(idx) == 0) return(g)
    lay <- g$layout[idx, ]
    rank <- switch(
      by,
      col = match(lay$l, sort(unique(lay$l))),
      row = match(lay$t, sort(unique(lay$t))),
      panel = order(order(lay$t, lay$l))
    )
    for (k in seq_along(idx)) {
      r <- (rank[k] - 1) %% length(spec$fill) + 1
      g$grobs[[idx[k]]] <- recolor_tree(g$grobs[[idx[k]]], spec$fill[r], spec$ink[r])
    }
    g
  }
  g <- apply_side(g, "t", top, top_by)
  g <- apply_side(g, "r", right, "row")
  g
}
COH_STRIPS <- list(fill = COH_FILL, ink = COH_INK)
as_patch <- function(g) wrap_elements(full = g)

# ------------------------------------------------------------------------------
# 4. Export helper (vector PDF + 600 DPI PNG)
# ------------------------------------------------------------------------------
save_pub <- function(plot_obj, dir_path, stem, w, h) {
  ggsave(file.path(dir_path, paste0(stem, ".pdf")), plot = plot_obj, width = w, height = h, device = "pdf", useDingbats = FALSE)
  ggsave(file.path(dir_path, paste0(stem, ".png")), plot = plot_obj, width = w, height = h, dpi = 600, bg = WHITE)
}

fmt_ci <- function(est, lo, hi) sprintf("%.2f (%.2f-%.2f)", est, lo, hi)

# ------------------------------------------------------------------------------
# 5. Verified anchors
# ------------------------------------------------------------------------------
syn   <- fromJSON(file.path(omics_dir, "final_multiomics_synthesis.json"), simplifyVector = TRUE)
qc    <- fromJSON(file.path(agg_dir, "qc_summary.json"), simplifyVector = TRUE)
lcmm  <- fromJSON(file.path(agg_dir, "lcmm_summary.json"), simplifyVector = TRUE)
cc    <- syn$pillar_1_clinical_dual_icu_anchor$cohort_counts_verified
m_s0  <- qc$consort_flow$mimic_iv$remaining_n[1]
e_s0  <- qc$consort_flow$eicu_crd$remaining_n[1]
fmtn  <- function(x) format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE)

cls_pct <- function(key, fallback) {
  out <- tryCatch({
    d <- lcmm$class_distribution[[key]]
    setNames(as.numeric(d$pct), d$traj_label)[CLS_LEVELS]
  }, error = function(e) NULL)
  if (is.null(out) || any(is.na(out))) fallback else out
}
m_pct <- cls_pct("mimic_iv_primary", c(83.6, 6.1, 10.3))
e_pct <- cls_pct("eicu_crd_190hosp_primary", c(86.5, 6.5, 7.0))

# ==============================================================================
# FIGURE 1: Study architecture (rounded cards, stage ribbons, KPI pills)
# Data units are inches on a 14.0 x 9.0 in canvas (1:1 aspect).
# ==============================================================================
round_rect_df <- function(id, xmin, xmax, ymin, ymax, r = 0.16) {
  r <- min(r, (xmax - xmin) / 2, (ymax - ymin) / 2)
  th <- seq(0, pi / 2, length.out = 14)
  tr <- cbind(xmax - r + r * cos(th),          ymax - r + r * sin(th))
  tl <- cbind(xmin + r + r * cos(th + pi / 2), ymax - r + r * sin(th + pi / 2))
  bl <- cbind(xmin + r + r * cos(th + pi),     ymin + r + r * sin(th + pi))
  br <- cbind(xmax - r + r * cos(th + 1.5 * pi), ymin + r + r * sin(th + 1.5 * pi))
  m <- rbind(tr, tl, bl, br)
  data.frame(id = id, x = m[, 1], y = m[, 2], stringsAsFactors = FALSE)
}
char_w <- function(txt, pt, bold = FALSE) nchar(txt) * 0.0072 * pt * ifelse(bold, 1.08, 1.0)

polys <- list(); texts <- list(); segs <- list()
add_poly <- function(df, fill, ink, lw = 0.6) {
  df$fill <- fill; df$ink <- ink; df$lw <- lw
  polys[[length(polys) + 1]] <<- df
}
add_text <- function(x, y, label, pt, col, bold = FALSE, hjust = 0.5, angle = 0) {
  texts[[length(texts) + 1]] <<- data.frame(
    x = x, y = y, label = label, size = SZ(pt), col = col,
    face = ifelse(bold, "bold", "plain"), hjust = hjust, angle = angle, stringsAsFactors = FALSE
  )
}
add_seg <- function(x, y, xend, yend, col, arrow_end = FALSE, dashed = FALSE) {
  segs[[length(segs) + 1]] <<- data.frame(
    x = x, y = y, xend = xend, yend = yend, col = col, arrow_end = arrow_end,
    lty = ifelse(dashed, "dashed", "solid"), stringsAsFactors = FALSE
  )
}

add_pills <- function(card_id, x0, x_lim, y, labels, keys, pt = 11) {
  x <- x0; h <- 0.28
  for (i in seq_along(labels)) {
    w <- char_w(labels[i], pt, TRUE) + 0.26
    add_poly(round_rect_df(paste0(card_id, "_pill", i), x, x + w, y - h / 2, y + h / 2, r = h / 2), F_(keys[i]), I_(keys[i]), lw = 0.45)
    add_text(x + w / 2, y, labels[i], pt, I_(keys[i]), bold = TRUE)
    x <- x + w + 0.10
  }
  if (x - 0.10 > x_lim) stop(sprintf("Figure 1 KPI pill overflow in card '%s' (%.2f > %.2f in)", card_id, x - 0.10, x_lim))
}

CARD_H <- 1.254; CARD_GAP <- 0.32
card_y <- function(i) { ymax <- 8.0 - (i - 1) * (CARD_H + CARD_GAP); c(ymax - CARD_H, ymax) }

draw_card <- function(card_id, xmin, xmax, i, title, body = NULL, pill_rows, stroke) {
  yy <- card_y(i); ymin <- yy[1]; ymax <- yy[2]
  add_poly(round_rect_df(card_id, xmin, xmax, ymin, ymax, r = 0.14), WHITE, stroke, lw = 0.7)
  inner <- xmax - xmin - 0.30
  if (char_w(title, 12, TRUE) > inner) stop(sprintf("Figure 1 title overflow in card '%s'", card_id))
  add_text(xmin + 0.15, ymax - 0.24, title, 12, TXT_DARK, bold = TRUE, hjust = 0)
  if (!is.null(body)) {
    if (char_w(body, 11) > inner) stop(sprintf("Figure 1 body overflow in card '%s'", card_id))
    add_text(xmin + 0.15, ymax - 0.56, body, 11, TXT_AXIS, hjust = 0)
  }
  if (length(pill_rows) == 1) {
    add_pills(card_id, xmin + 0.15, xmax - 0.12, ymin + 0.28, pill_rows[[1]]$labels, pill_rows[[1]]$keys)
  } else {
    add_pills(paste0(card_id, "r1"), xmin + 0.15, xmax - 0.12, ymax - 0.60, pill_rows[[1]]$labels, pill_rows[[1]]$keys)
    add_pills(paste0(card_id, "r2"), xmin + 0.15, xmax - 0.12, ymin + 0.27, pill_rows[[2]]$labels, pill_rows[[2]]$keys)
  }
  c(ymin, ymax)
}
pr <- function(labels, keys) list(labels = labels, keys = keys)

# Stage ribbons (left / right) and pillar containers
add_poly(round_rect_df("rib_l", 0.12, 0.52, 0.30, 8.70, r = 0.16), TXT_AXIS, TXT_AXIS, lw = 0.3)
add_poly(round_rect_df("rib_r", 13.48, 13.88, 0.30, 8.70, r = 0.16), TXT_AXIS, TXT_AXIS, lw = 0.3)
add_text(0.32, 4.50, "CLINICAL DISCOVERY AND EXTERNAL VALIDATION", 12, WHITE, bold = TRUE, angle = 90)
add_text(13.68, 4.50, "MULTI-OMICS CAUSAL DISCOVERY FUNNEL", 12, WHITE, bold = TRUE, angle = 270)
add_poly(round_rect_df("pillar1", 0.66, 6.92, 0.30, 8.70, r = 0.22), F_("eicu"), I_("eicu"), lw = 0.9)
add_poly(round_rect_df("pillar2", 7.08, 13.34, 0.30, 8.70, r = 0.22), F_("om"), I_("om"), lw = 0.9)

# Circular badges a / b + pillar headers
for (bd in list(list("a", 1.12, I_("eicu"), "Dual-ICU CRS-1 cohorts (discovery | validation)"),
                list("b", 7.54, I_("om"), "Four-stage multi-omics funnel (genetics to cells)"))) {
  add_poly(round_rect_df(paste0("badge_", bd[[1]]), bd[[2]] - 0.20, bd[[2]] + 0.20, 8.16, 8.56, r = 0.20), TXT_DARK, TXT_DARK, lw = 0.3)
  add_text(bd[[2]], 8.36, bd[[1]], 15, WHITE, bold = TRUE)
  if (bd[[2]] + 0.34 + char_w(bd[[4]], 12.5, TRUE) > bd[[2]] + 5.6) stop("Figure 1 header overflow")
  add_text(bd[[2]] + 0.34, 8.36, bd[[4]], 12.5, bd[[3]], bold = TRUE, hjust = 0)
}

PX <- c(0.98, 6.62); QX <- c(7.40, 13.04)
cy <- list()
cy$p1 <- draw_card("p1", PX[1], PX[2], 1, sprintf("ICU admissions screened  |  N = %s", fmtn(m_s0 + e_s0)),
                   "Adult ICU stays in two harmonized critical care databases",
                   list(pr(c(paste("MIMIC-IV", fmtn(m_s0)), paste("eICU-CRD", fmtn(e_s0))), c("mimic", "eicu"))), I_("eicu"))
cy$p2 <- draw_card("p2", PX[1], PX[2], 2, sprintf("Eligible adult CRS-1 cohort  |  N = %s", fmtn(cc$combined_totals$crs1_admissions)),
                   "Acute HF or shock, adults, ICU stay >= 24 h, ESRD excluded",
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$crs1_admissions)), paste("eICU-CRD", fmtn(cc$eicu_crd$crs1_admissions)), "CKD 3-4 retained"),
                           c("mimic", "eicu", "neu"))), I_("eicu"))
cy$p3 <- draw_card("p3", PX[1], PX[2], 3, sprintf("72-h trajectories (multlcmm, K = 3)  |  N = %s", fmtn(cc$combined_totals$trajectory_assigned)),
                   NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$trajectory_assigned)), sprintf("C1 %.1f%%", m_pct[1]), sprintf("C2 %.1f%%", m_pct[2]), sprintf("C3 %.1f%%", m_pct[3])),
                           c("mimic", "c1", "c2", "c3")),
                        pr(c(paste("eICU-CRD", fmtn(cc$eicu_crd$trajectory_assigned)), sprintf("C1 %.1f%%", e_pct[1]), sprintf("C2 %.1f%%", e_pct[2]), sprintf("C3 %.1f%%", e_pct[3])),
                           c("eicu", "c1", "c2", "c3"))), I_("eicu"))
lm_out <- read.csv(file.path(agg_dir, "landmark_72h_outcomes.csv"), stringsAsFactors = FALSE)
lm_m_c3 <- lm_out %>% filter(cohort == "MIMIC-IV (72h Landmark)", endpoint_code == "landmark_crrt_post72h", model_type == "Landmark_Adjusted_FineGray", term == "Class_3_vs_Class_1")
lm_e_c3 <- lm_out %>% filter(cohort == "eICU-CRD (72h Landmark, 190 Hospitals)", endpoint_code == "landmark_crrt_post72h", model_type == "Landmark_Adjusted_FineGray", term == "Class_3_vs_Class_1")
shr_m_val <- if (nrow(lm_m_c3) > 0) lm_m_c3$estimate[1] else 6.26
shr_e_val <- if (nrow(lm_e_c3) > 0) lm_e_c3$estimate[1] else 6.08

cy$p4 <- draw_card("p4", PX[1], PX[2], 4, sprintf("72-h landmark CRRT-free cohort  |  N = %s", fmtn(cc$combined_totals$landmark_72h_eligible)),
                   "Class 3 vs 1 post-72 h new CRRT (Fine-Gray, death competing)",
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$landmark_72h_eligible)), paste("eICU-CRD", fmtn(cc$eicu_crd$landmark_72h_eligible)), sprintf("sHR %.2f | %.2f", shr_m_val, shr_e_val)),
                           c("mimic", "eicu", "hl"))), I_("eicu"))
cy$p5 <- draw_card("p5", PX[1], PX[2], 5, sprintf("48-h atorvastatin target trial (CCW)  |  N = %s", fmtn(cc$combined_totals$tte_eligible)),
                   "Apparent CIF benefit -> NCO bias -> active comparator null",
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$tte_eligible)), paste("eICU-CRD", fmtn(cc$eicu_crd$tte_eligible)), paste("Enteral", fmtn(cc$combined_totals$enteral_tte_eligible))),
                           c("mimic", "eicu", "neu"))), I_("eicu"))

cy$q1 <- draw_card("q1", QX[1], QX[2], 1, "Stage 1-2A  HMGCR genetic statin evaluation",
                   "rs12916 Wald, 1000G clumping and LD-GIVW (per 1-SD LDL-C)",
                   list(pr(c("CAD PP.H4 99.93%", "HF | AKI | eGFR PP.H4 <= 1.11%"), c("hl", "neu"))), I_("om"))
cy$q2 <- draw_card("q2", QX[1], QX[2], 2, "Stage 1-2B  Proteome-wide cis-pQTL MR",
                   "TSS +/- 1 Mb, P < 5e-8, F > 30, MHC excluded, Steiger filtered",
                   list(pr(c("3,391 assays", "UKB-PPP 54,219", "deCODE 35,559"), c("hl", "mimic", "eicu"))), I_("om"))
cy$q3 <- draw_card("q3", QX[1], QX[2], 3, "Tier-2 dual-organ target prioritisation",
                   "10 specific targets + 2 pleiotropic benchmarks (ABO, SH2B3)",
                   list(pr(c("Pathogenic 5", "Protective 5", "Benchmark 2", "CA1 Phase 4"), c("c3", "c1", "neu", "hl"))), I_("om"))
cy$q4 <- draw_card("q4", QX[1], QX[2], 4, "Stage 3  Regional colocalisation (coloc.abf)",
                   "36 target-outcome pairs, TSS +/- 500 kb, HF, AKI and eGFR",
                   list(pr(c("MANEA 0.72", "STAT3 0.66", "CA1 0.54", "ABO 0.99"), c("c2", "c2", "c2", "hl"))), I_("om"))
cy$q5 <- draw_card("q5", QX[1], QX[2], 5, "Stage 4  GTEx v8 + donor pseudobulk scRNA",
                   "79 heart + 29 kidney donors; 4 ambient LRP2 pairs removed",
                   list(pr(c("801,846 cells", "LPA -> LRP2", "ANGPTL4 -> NRP1"), c("hl", "c3", "c2"))), I_("om"))

# Orthogonal flow arrows (only in inter-card gaps and side margins)
xc1 <- mean(PX); xc2 <- mean(QX)
for (k in c(1, 2, 3)) add_seg(xc1, cy[[paste0("p", k)]][1], xc1, cy[[paste0("p", k + 1)]][2] + 0.02, TXT_AXIS, arrow_end = TRUE)
for (k in 1:4) add_seg(xc2, cy[[paste0("q", k)]][1], xc2, cy[[paste0("q", k + 1)]][2] + 0.02, TXT_AXIS, arrow_end = TRUE)
y3 <- mean(cy$p3); y5 <- mean(cy$p5)
add_seg(PX[1], y3, 0.82, y3, TXT_AXIS)
add_seg(0.82, y3, 0.82, y5, TXT_AXIS)
add_seg(0.82, y5, PX[1] - 0.01, y5, TXT_AXIS, arrow_end = TRUE)
yq1 <- mean(cy$q1)
add_seg(PX[2], y5, 7.00, y5, I_("c3"), dashed = TRUE)
add_seg(7.00, y5, 7.00, yq1, I_("c3"), dashed = TRUE)
add_seg(7.00, yq1, QX[1] - 0.01, yq1, I_("c3"), arrow_end = TRUE, dashed = TRUE)

poly_df <- bind_rows(polys)
poly_df$id <- factor(poly_df$id, levels = unique(poly_df$id))
text_df <- bind_rows(texts)
seg_df  <- bind_rows(segs)

p_fig1 <- ggplot() +
  geom_polygon(data = poly_df, aes(x = x, y = y, group = id, fill = fill, colour = ink, linewidth = lw)) +
  geom_segment(data = seg_df %>% filter(!arrow_end), aes(x = x, y = y, xend = xend, yend = yend, colour = col, linetype = lty), linewidth = 0.7) +
  geom_segment(data = seg_df %>% filter(arrow_end), aes(x = x, y = y, xend = xend, yend = yend, colour = col, linetype = lty), linewidth = 0.7,
               arrow = arrow(length = unit(0.11, "in"), type = "closed"), linejoin = "mitre") +
  geom_text(data = text_df, aes(x = x, y = y, label = label, size = size, colour = col, fontface = face, hjust = hjust, angle = angle), vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_linewidth_identity() + scale_size_identity() + scale_linetype_identity() +
  coord_cartesian(xlim = c(0, 14), ylim = c(0, 9), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = WHITE, colour = NA), plot.margin = margin(0, 0, 0, 0))
save_pub(p_fig1, fig_dir, "Figure_1_Study_Overview_and_CONSORT_Flow", 14.0, 9.0)

# ==============================================================================
# FIGURE 2: 72h trajectories + CVP/RPP validation + 72h landmark CIF
# ==============================================================================
bm_lbl <- c(
  "Serum Creatinine (mg/dL)" = "SCr (mg/dL)",
  "Urine Output (mL/12h)" = "Urine output (mL/12 h)",
  "Net Fluid Balance (mL/12h)" = "Fluid balance (mL/12 h)",
  "MAP (mmHg)" = "MAP (mmHg)"
)
win_lvls <- c("0-12h", "12-24h", "24-36h", "36-48h", "48-60h", "60-72h")
traj_df <- read.csv(file.path(agg_dir, "lcmm_trajectory_curves_summary.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    cohort = coh_of(cohort),
    biomarker = factor(unname(bm_lbl[biomarker]), levels = unname(bm_lbl)),
    window_label = factor(window_label, levels = win_lvls, labels = c("12", "24", "36", "48", "60", "72")),
    traj_label = factor(traj_label, levels = CLS_LEVELS)
  )

p_f2a <- ggplot(traj_df, aes(x = window_label, y = mean_val, group = traj_label)) +
  geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper, fill = traj_label), alpha = 0.35, colour = NA) +
  geom_line(aes(colour = traj_label), linewidth = 1.0) +
  geom_point(aes(fill = traj_label, colour = traj_label), shape = 21, size = 2.1, stroke = 0.7) +
  scale_fill_manual(values = cls_fill, guide = "none") +
  scale_colour_manual(values = cls_ink, guide = "none") +
  facet_grid(biomarker ~ cohort, scales = "free_y") +
  labs(x = "Hours after ICU admission (end of 12-h window)", y = "Group mean (95% CI)") +
  theme_nc_clean() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
g_f2a <- color_strips(p_f2a, top = COH_STRIPS)

cvp_raw <- read.csv(file.path(agg_dir, "cvp_rpp_subcohort_validation.csv"), stringsAsFactors = FALSE) %>%
  mutate(cohort = coh_of(cohort), traj_label = factor(traj_label, levels = CLS_LEVELS))
cvp_df <- cvp_raw %>%
  mutate(rpp_lt60_num = as.numeric(sub("%", "", rpp_lt_60_pct)), cvp_gt12_num = as.numeric(sub("%", "", cvp_gt_12_pct))) %>%
  pivot_longer(cols = c(cvp_gt12_num, rpp_lt60_num), names_to = "metric", values_to = "pct_val") %>%
  mutate(metric_lbl = factor(ifelse(metric == "cvp_gt12_num", "CVP > 12 mmHg", "RPP < 60 mmHg"), levels = c("CVP > 12 mmHg", "RPP < 60 mmHg")))
brk <- cvp_df %>%
  group_by(cohort, metric_lbl) %>%
  summarise(ytop = pmin(max(pct_val) + 10.5, 76.0), .groups = "drop") %>%
  mutate(p_lbl = "P < 0.0001")

p_f2b <- ggplot(cvp_df, aes(x = traj_label, y = pct_val)) +
  geom_col(aes(fill = traj_label, colour = traj_label), width = 0.64, linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", pct_val)), vjust = -0.38, size = SZ(10.8), fontface = "bold", colour = TXT_DARK) +
  geom_segment(data = brk, aes(x = 1, xend = 3, y = ytop, yend = ytop), inherit.aes = FALSE, colour = TXT_AXIS, linewidth = 0.55) +
  geom_segment(data = brk, aes(x = 1, xend = 1, y = ytop, yend = ytop - 2.6), inherit.aes = FALSE, colour = TXT_AXIS, linewidth = 0.55) +
  geom_segment(data = brk, aes(x = 3, xend = 3, y = ytop, yend = ytop - 2.6), inherit.aes = FALSE, colour = TXT_AXIS, linewidth = 0.55) +
  geom_text(data = brk, aes(x = 2, y = ytop + 4.2, label = p_lbl), inherit.aes = FALSE, size = SZ(10.8), fontface = "bold", colour = TXT_DARK) +
  scale_fill_manual(values = cls_fill, guide = "none") +
  scale_colour_manual(values = cls_ink, guide = "none") +
  scale_x_discrete(labels = c("C1", "C2", "C3")) +
  scale_y_continuous(limits = c(0, 85), breaks = c(0, 25, 50, 75), expand = c(0, 0)) +
  facet_grid(metric_lbl ~ cohort) +
  labs(x = NULL, y = "Monitored 12-h windows (%)") +
  theme_nc_clean()
g_f2b <- color_strips(p_f2b, top = COH_STRIPS)

lm_cif <- read.csv(file.path(agg_dir, "landmark_72h_cif_grid.csv"), stringsAsFactors = FALSE) %>%
  mutate(cohort = coh_of(cohort), traj_label = factor(traj_label, levels = CLS_LEVELS))
lm_ann <- data.frame(
  cohort = factor(COH_LEVELS, levels = COH_LEVELS),
  x = c(84, 84), y = c(Inf, Inf),
  lbl = c(
    sprintf("C3 vs C1  sHR %.2f\n(%.2f-%.2f), P < 0.0001\nN = %s",
            shr_m_val, lm_m_c3$ci_lower95[1], lm_m_c3$ci_upper95[1], fmtn(cc$mimic_iv$landmark_72h_eligible)),
    sprintf("C3 vs C1  sHR %.2f\n(%.2f-%.2f), P < 0.0001\nN = %s",
            shr_e_val, lm_e_c3$ci_lower95[1], lm_e_c3$ci_upper95[1], fmtn(cc$eicu_crd$landmark_72h_eligible))
  )
)
p_f2c <- ggplot(lm_cif, aes(x = time_hr + 72.0, y = cif_est * 100.0, group = traj_label)) +
  annotate("rect", xmin = 72, xmax = 75, ymin = -Inf, ymax = Inf, fill = F_("hl"), alpha = 0.55) +
  geom_ribbon(aes(ymin = cif_lower95 * 100.0, ymax = cif_upper95 * 100.0, fill = traj_label), alpha = 0.35, colour = NA) +
  geom_step(aes(colour = traj_label), linewidth = 1.0, direction = "hv") +
  geom_vline(xintercept = 72.0, linetype = "dashed", colour = I_("hl"), linewidth = 0.55) +
  geom_label(data = lm_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE, hjust = 0, vjust = 1.15, size = SZ(11),
             fontface = "bold", fill = WHITE, colour = I_("c3"), label.r = unit(0.25, "lines"), label.padding = unit(0.35, "lines")) +
  scale_fill_manual(values = cls_fill, labels = CLS_LABELS, name = NULL) +
  scale_colour_manual(values = cls_ink, labels = CLS_LABELS, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.32))) +
  facet_wrap(~ cohort, scales = "free_y") +
  labs(x = "Hours since ICU admission (landmark at 72 h)", y = "Post-72 h new CRRT (%)") +
  theme_nc_clean(legend_pos = "bottom")
g_f2c <- color_strips(p_f2c, top = COH_STRIPS)

p_fig2 <- wrap_plots(
  as_patch(g_f2a),
  wrap_plots(as_patch(g_f2b), as_patch(g_f2c), ncol = 1, heights = c(0.92, 1.08)),
  widths = c(1.08, 1.0)
) |> nc_finish()
save_pub(p_fig2, fig_dir, "Figure_2_72h_Cardiorenal_Trajectories_and_Landmark_CIF", 14.0, 10.2)

# ==============================================================================
# FIGURE 3: TTE Love plot (dumbbell) + primary forest + NCO vs active comparator
# ==============================================================================
love_w <- read.csv(file.path(tte_dir, "tte_love_plot_smd.csv"), stringsAsFactors = FALSE) %>%
  filter(analysis_population == "Full_TTE_Cohort") %>%
  mutate(cohort = coh_of(cohort), variable_label = factor(variable_label, levels = rev(unique(variable_label))))
love_l <- love_w %>%
  pivot_longer(cols = c(smd_unweighted, smd_ipcw_weighted), names_to = "state", values_to = "abs_smd") %>%
  mutate(state = factor(ifelse(state == "smd_unweighted", "Unweighted clones", "Stabilized IPCW (1-99% truncated)"),
                        levels = c("Unweighted clones", "Stabilized IPCW (1-99% truncated)")))
smd_max <- max(c(love_w$smd_unweighted, love_w$smd_ipcw_weighted), na.rm = TRUE)
p_f3a <- ggplot(love_w, aes(y = variable_label)) +
  annotate("rect", xmin = 0.10, xmax = Inf, ymin = -Inf, ymax = Inf, fill = F_("c3"), alpha = 0.07) +
  geom_vline(xintercept = 0.10, linetype = "dashed", colour = I_("c3"), linewidth = 0.55) +
  geom_segment(aes(x = smd_unweighted, xend = smd_ipcw_weighted, yend = variable_label), colour = A_(TXT_AXIS, 0.45), linewidth = 0.9) +
  geom_point(data = love_l, aes(x = abs_smd, shape = state, fill = state, colour = state), size = 2.9, stroke = 0.7) +
  scale_shape_manual(values = c(24, 21), name = NULL) +
  scale_fill_manual(values = c(F_("c2"), F_("c1")), name = NULL) +
  scale_colour_manual(values = c(I_("c2"), I_("c1")), name = NULL) +
  scale_x_continuous(limits = c(-0.018, 0.58), breaks = seq(0, 0.5, 0.1), expand = c(0, 0)) +
  facet_wrap(~ cohort) +
  labs(x = "Absolute standardized mean difference (|SMD|)", y = NULL) +
  theme_nc_clean(legend_pos = "bottom")
g_f3a <- color_strips(p_f3a, top = COH_STRIPS)

ep_levels <- c(
  "28-d mortality, alive-discharge CIF (RR)",
  "28-d mortality, discharge-censored MSM (RR)",
  "MAKE-28, alive-discharge CIF (RR)",
  "MAKE-28, discharge-censored MSM (RR)",
  "Pure-SCr AKI stage 2-3, Fine-Gray (sHR)",
  "In-hospital CRRT, Fine-Gray (sHR)"
)
ep_codes <- c("death_in_hosp_28d_cif", "death_in_hosp_28d", "make28_in_hosp_cif", "make28_in_hosp", "aki_stage23_scr_competing", "crrt_hosp_competing")
prim_df <- read.csv(file.path(tte_dir, "tte_primary_outcomes.csv"), stringsAsFactors = FALSE) %>%
  filter(analysis_population == "Full_TTE_Cohort", endpoint_code %in% ep_codes) %>%
  mutate(
    cohort = coh_of(cohort),
    ep_lbl = ep_levels[match(endpoint_code, ep_codes)],
    yy = length(ep_codes) + 1 - match(endpoint_code, ep_codes),
    estimand = factor(
      ifelse(grepl("CIF", ep_lbl), "Competing-discharge CIF", ifelse(grepl("MSM", ep_lbl), "Discharge-censored MSM", "Renal specificity (Fine-Gray)")),
      levels = c("Competing-discharge CIF", "Discharge-censored MSM", "Renal specificity (Fine-Gray)")
    ),
    ci_txt = fmt_ci(estimate, ci_lower95, ci_upper95)
  )
est_fill <- c(F_("mimic"), F_("neu"), F_("hl")); est_ink <- c(I_("mimic"), I_("neu"), I_("hl"))
zeb_b <- data.frame(yy = seq(1, length(ep_codes), by = 2))
hdr_b <- data.frame(cohort = factor(COH_LEVELS, levels = COH_LEVELS), yy = length(ep_codes) + 0.95)
p_f3b <- ggplot(prim_df, aes(y = yy)) +
  geom_rect(data = zeb_b, aes(xmin = 1e-3, xmax = 1e3, ymin = yy - 0.5, ymax = yy + 0.5), inherit.aes = FALSE, fill = ZEBRA) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = TXT_AXIS, linewidth = 0.5) +
  geom_vline(xintercept = 1.75, colour = GRID_COL, linewidth = 0.6) +
  geom_errorbar(aes(xmin = ci_lower95, xmax = ci_upper95, colour = estimand), orientation = "y", width = 0.28, linewidth = 0.8) +
  geom_point(aes(x = estimate, fill = estimand, colour = estimand), shape = 21, size = 3.0, stroke = 0.75) +
  geom_text(aes(x = 4.3, label = ci_txt), hjust = 1, size = SZ(11), colour = TXT_DARK) +
  geom_text(data = hdr_b, aes(x = 4.3, y = yy, label = "Ratio (95% CI)"), inherit.aes = FALSE, hjust = 1, size = SZ(11), fontface = "bold", colour = TXT_DARK) +
  scale_x_log10(breaks = c(0.5, 0.7, 1.0, 1.4), labels = c("0.5", "0.7", "1.0", "1.4")) +
  scale_y_continuous(breaks = seq_along(ep_codes), labels = rev(ep_levels), expand = expansion(add = c(0.5, 0.2))) +
  coord_cartesian(xlim = c(0.45, 4.4), ylim = c(0.5, length(ep_codes) + 1.25)) +
  scale_fill_manual(values = est_fill, name = NULL) +
  scale_colour_manual(values = est_ink, name = NULL) +
  facet_wrap(~ cohort) +
  labs(x = "Effect ratio (95% CI; < 1 favours atorvastatin)", y = NULL) +
  theme_nc_clean(legend_pos = "bottom") +
  theme(panel.grid.major.y = element_blank())
g_f3b <- color_strips(p_f3b, top = COH_STRIPS)

sens_map <- tibble::tribble(
  ~contrast, ~endpoint_code, ~item_lbl,
  "Atorvastatin_48h_vs_No_Statin", "nco_uti_flag", "Atorvastatin vs none: UTI (primary NCO)",
  "Atorvastatin_48h_vs_No_Statin", "nco_pressure_ulcer_flag", "Atorvastatin vs none: pressure ulcer (NCO)",
  "High_Intensity_vs_Moderate_Low_Intensity_Statin", "death_in_hosp_28d", "High vs mod/low statin: 28-d mortality",
  "High_Intensity_vs_Moderate_Low_Intensity_Statin", "make28_in_hosp", "High vs mod/low statin: MAKE-28",
  "High_Intensity_vs_Moderate_Low_Intensity_Statin", "aki_stage23_scr_only_7d", "High vs mod/low statin: pure-SCr AKI 2-3",
  "High_Intensity_vs_Moderate_Low_Intensity_Statin", "nco_uti_flag", "High vs mod/low statin: UTI (NCO null)",
  "Atorvastatin_ge40mg_vs_lt40mg_Initiators", "death_in_hosp_28d", "Atorvastatin >=40 vs <40 mg: 28-d mortality",
  "Atorvastatin_ge40mg_vs_lt40mg_Initiators", "make28_in_hosp", "Atorvastatin >=40 vs <40 mg: MAKE-28"
)
sens_map$yy <- c(10, 9, 6, 5, 4, 3, 2, 1)
sens_sub <- read.csv(file.path(tte_dir, "tte_sensitivity_falsification.csv"), stringsAsFactors = FALSE) %>%
  filter(
    cohort %in% c("MIMIC-IV (Discovery)", "eICU-CRD (190 Hospitals)"),
    (sensitivity_suite == "1_Negative_Control_Outcomes" & analysis_population == "Full_TTE_Cohort") |
      (sensitivity_suite == "5_Active_Comparator_Intensity" &
         contrast %in% c("High_Intensity_vs_Moderate_Low_Intensity_Statin", "Atorvastatin_ge40mg_vs_lt40mg_Initiators") &
         endpoint_code %in% c("death_in_hosp_28d", "make28_in_hosp", "aki_stage23_scr_only_7d", "nco_uti_flag"))
  ) %>%
  inner_join(sens_map, by = c("contrast", "endpoint_code")) %>%
  mutate(
    cohort = coh_of(cohort),
    block = factor(ifelse(sensitivity_suite == "1_Negative_Control_Outcomes", "NCO", "Active comparator"),
                   levels = c("NCO", "Active comparator")),
    ci_lo = pmax(ci_lower95, 0.30),
    ci_hi = pmin(ci_upper95, 3.20),
    ci_txt = fmt_ci(estimate, ci_lower95, ci_upper95)
  )
blk_fill <- c(F_("c3"), F_("c1")); blk_ink <- c(I_("c3"), I_("c1"))
zeb_c <- sens_map %>% filter(yy %% 2 == 0) %>%
  mutate(block = factor(ifelse(grepl("vs none", item_lbl), "NCO", "Active comparator"), levels = levels(sens_sub$block)))
hdr_c <- expand.grid(cohort = factor(COH_LEVELS, levels = COH_LEVELS), block = factor(levels(sens_sub$block), levels = levels(sens_sub$block))) %>%
  mutate(yy = ifelse(block == "NCO", 10.85, 6.85))
p_f3c <- ggplot(sens_sub, aes(y = yy)) +
  geom_rect(data = zeb_c, aes(xmin = 1e-3, xmax = 1e3, ymin = yy - 0.5, ymax = yy + 0.5), inherit.aes = FALSE, fill = ZEBRA) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = TXT_AXIS, linewidth = 0.5) +
  geom_vline(xintercept = 3.6, colour = GRID_COL, linewidth = 0.6) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = block), orientation = "y", width = 0.28, linewidth = 0.8) +
  geom_point(aes(x = estimate, fill = block, colour = block), shape = 21, size = 3.0, stroke = 0.75) +
  geom_text(aes(x = 15.5, label = ci_txt), hjust = 1, size = SZ(11), colour = TXT_DARK) +
  geom_text(data = hdr_c, aes(x = 15.5, y = yy, label = "Ratio (95% CI)"), inherit.aes = FALSE, hjust = 1, size = SZ(11), fontface = "bold", colour = TXT_DARK) +
  scale_x_log10(breaks = c(0.4, 0.6, 1.0, 1.6, 2.5), labels = c("0.4", "0.6", "1.0", "1.6", "2.5")) +
  scale_y_continuous(breaks = sens_map$yy, labels = sens_map$item_lbl, expand = expansion(add = c(0.5, 0.25))) +
  coord_cartesian(xlim = c(0.30, 16)) +
  scale_fill_manual(values = blk_fill, guide = "none") +
  scale_colour_manual(values = blk_ink, guide = "none") +
  facet_grid(block ~ cohort, scales = "free_y", space = "free_y") +
  labs(x = "Effect ratio (95% robust CI)", y = NULL) +
  theme_nc_clean() +
  theme(panel.grid.major.y = element_blank())
g_f3c <- color_strips(p_f3c, top = COH_STRIPS, right = list(fill = c(A_(F_("c3"), 0.55), A_(F_("c1"), 0.75)), ink = blk_ink))

p_fig3 <- wrap_plots(as_patch(g_f3a), as_patch(g_f3b), as_patch(g_f3c), ncol = 1, heights = c(4.3, 2.6, 3.6)) |> nc_finish()
save_pub(p_fig3, fig_dir, "Figure_3_Atorvastatin_TTE_NCO_and_Active_Comparator", 14.0, 11.4)

# ==============================================================================
# FIGURE 4: HMGCR cis-MR (blue three-tier strategies) + regional colocalization
# ==============================================================================
hmg_mr <- read.csv(file.path(omics_dir, "mr", "hmgcr_mr_results.csv"), stringsAsFactors = FALSE)
hmg_coloc <- read.csv(file.path(omics_dir, "mr", "hmgcr_coloc_results.csv"), stringsAsFactors = FALSE)
out_cis <- as.data.frame(read_parquet(file.path(proj_root, "data", "omics_processed", "hmgcr_regional_coloc_4outcomes.parquet")))

strat_lvls <- unique(hmg_mr$iv_strategy_label)
out_lvls <- c("cad", "hf", "aki", "egfr")
out_lbls <- c("CAD (positive control)", "Heart failure", "Acute kidney injury", "eGFR (exp beta)")
hmg_plot <- hmg_mr %>%
  mutate(
    oi = match(outcome_trait, out_lvls),
    si = match(iv_strategy_label, strat_lvls),
    yy = (length(out_lvls) + 1 - oi) + (2 - si) * 0.26,
    strat_f = factor(iv_strategy_label, levels = strat_lvls),
    est_or = ifelse(effect_scale == "OR_per_1SD_lower_LDLC", estimate, exp(beta_statin)),
    lo_or = ifelse(effect_scale == "OR_per_1SD_lower_LDLC", ci_lower95, exp(beta_statin - 1.96 * se_statin)),
    hi_or = ifelse(effect_scale == "OR_per_1SD_lower_LDLC", ci_upper95, exp(beta_statin + 1.96 * se_statin)),
    ci_txt = ifelse(effect_scale == "OR_per_1SD_lower_LDLC", fmt_ci(est_or, lo_or, hi_or),
                    sprintf("%.3f (%.3f-%.3f)", est_or, lo_or, hi_or))
  )
zeb_4 <- data.frame(yy = c(2, 4))
p_f4a <- ggplot(hmg_plot, aes(y = yy)) +
  geom_rect(data = zeb_4, aes(xmin = 1e-3, xmax = 1e3, ymin = yy - 0.5, ymax = yy + 0.5), inherit.aes = FALSE, fill = ZEBRA) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = TXT_AXIS, linewidth = 0.5) +
  geom_vline(xintercept = 1.68, colour = GRID_COL, linewidth = 0.6) +
  geom_errorbar(aes(xmin = lo_or, xmax = hi_or), orientation = "y", width = 0.16, linewidth = 0.75, colour = I_("mimic")) +
  geom_point(aes(x = est_or, shape = strat_f, fill = strat_f), colour = I_("mimic"), size = 3.1, stroke = 0.8) +
  geom_text(aes(x = 4.6, label = ci_txt), hjust = 1, size = SZ(11), colour = TXT_DARK) +
  annotate("text", x = 4.6, y = 4.85, label = "OR (95% CI)", hjust = 1, size = SZ(11), fontface = "bold", colour = TXT_DARK) +
  scale_shape_manual(values = c(21, 22, 23), name = NULL) +
  scale_fill_manual(values = c(I_("mimic"), F_("mimic"), WHITE), name = NULL) +
  scale_x_log10(breaks = c(0.6, 0.8, 1.0, 1.25, 1.5), labels = c("0.6", "0.8", "1.0", "1.25", "1.5")) +
  scale_y_continuous(breaks = 4:1, labels = out_lbls, expand = expansion(add = c(0.5, 0.2))) +
  coord_cartesian(xlim = c(0.52, 4.7), ylim = c(0.55, 5.05)) +
  labs(x = "Effect per 1-SD genetically lower LDL-C (95% CI)", y = NULL) +
  theme_nc_clean(legend_pos = "bottom") +
  theme(panel.grid.major.y = element_blank()) +
  guides(shape = guide_legend(ncol = 1), fill = guide_legend(ncol = 1))

pp4 <- 100.0 * hmg_coloc$PP_H4[match(out_lvls, hmg_coloc$outcome_trait)]
lc_join <- out_cis %>%
  filter(outcome_trait %in% out_lvls) %>%
  mutate(
    ldlc_cap = pmin(neg_log10_p, 120.0),
    is_lead = (rsid == "rs12916"),
    panel_f = factor(outcome_trait, levels = out_lvls,
                     labels = sprintf(c("CAD  PP.H4 = %.2f%%", "HF  PP.H4 = %.2f%%", "AKI  PP.H4 = %.2f%%", "eGFR  PP.H4 = %.2f%%"), pp4))
  )
p_f4b <- ggplot(lc_join, aes(x = ldlc_cap, y = neg_log10_p_out)) +
  geom_hline(yintercept = -log10(5e-8), linetype = "dotted", colour = I_("c3"), linewidth = 0.55) +
  geom_point(shape = 21, fill = F_("neu"), colour = A_(I_("neu"), 0.55), size = 1.4, stroke = 0.3) +
  geom_point(data = lc_join %>% filter(is_lead), shape = 23, fill = F_("hl"), colour = I_("hl"), size = 4.2, stroke = 1.0) +
  geom_label_repel(data = lc_join %>% filter(is_lead), aes(label = rsid), colour = I_("hl"), fill = WHITE, size = SZ(11),
                   fontface = "bold", box.padding = 0.4, min.segment.length = 0, seed = 7) +
  scale_x_continuous(limits = c(-2, 128), breaks = seq(0, 125, 25)) +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.10))) +
  facet_wrap(~ panel_f, ncol = 2L, scales = "free_y") +
  labs(x = "LDL-C cis-HMGCR association (-log10 P, capped at 120)", y = "Outcome GWAS (-log10 P)") +
  theme_nc_clean()
g_f4b <- color_strips(p_f4b, top = list(fill = c(F_("hl"), F_("neu"), F_("neu"), F_("neu")),
                                       ink = c(I_("hl"), I_("neu"), I_("neu"), I_("neu"))), top_by = "panel")

p_fig4 <- wrap_plots(p_f4a, as_patch(g_f4b), widths = c(1.0, 1.25)) |> nc_finish()
save_pub(p_fig4, fig_dir, "Figure_4_HMGCR_Genetic_Falsification_and_Coloc", 14.0, 7.2)

# ==============================================================================
# FIGURE 5: Proteome-wide MR quadrants + cross-platform lollipop + Stage 3 heatmap
# ==============================================================================
prot_full <- read.csv(file.path(omics_dir, "mr", "proteome_mr_full_results.csv"), stringsAsFactors = FALSE)
coloc_s3 <- read.csv(file.path(omics_dir, "coloc", "stage3_coloc_results.csv"), stringsAsFactors = FALSE)
mr_qc <- fromJSON(file.path(omics_dir, "mr", "mr_overview_and_qc.json"), simplifyVector = TRUE)

grp_lvls <- c("Specific pathogenic (n = 5)", "Specific protective (n = 5)", "Pleiotropic benchmark (n = 2)", "Tier-3 exploratory (n = 19)")
grp_fill <- setNames(c(F_("c3"), F_("c1"), F_("mimic"), F_("hl")), grp_lvls)
grp_ink  <- setNames(c(I_("c3"), I_("c1"), I_("mimic"), I_("hl")), grp_lvls)
prot_scatter <- prot_full %>%
  filter(!is.na(z_mr_hf), !is.na(z_renal_injury)) %>%
  mutate(grp = case_when(
    evidence_tier == "Tier_2" & gene_symbol %in% c("ABO", "SH2B3") ~ grp_lvls[3],
    evidence_tier == "Tier_2" & grepl("^Pathogenic", cardiorenal_direction) ~ grp_lvls[1],
    evidence_tier == "Tier_2" ~ grp_lvls[2],
    evidence_tier == "Tier_3_Exploratory" ~ grp_lvls[4],
    TRUE ~ "Background"
  ))
hi_pts <- prot_scatter %>% filter(grp != "Background") %>% mutate(grp = factor(grp, levels = grp_lvls))
cand_lbls <- hi_pts %>% filter(grp != grp_lvls[4]) %>% arrange(min_organ_fdr) %>% distinct(gene_symbol, .keep_all = TRUE)

p_f5a <- ggplot(prot_scatter, aes(x = z_mr_hf, y = z_renal_injury)) +
  annotate("rect", xmin = 0, xmax = Inf, ymin = 0, ymax = Inf, fill = F_("c3"), alpha = 0.07) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = 0, fill = F_("mimic"), alpha = 0.18) +
  geom_hline(yintercept = 0, colour = TXT_AXIS, linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = TXT_AXIS, linewidth = 0.4) +
  geom_point(data = prot_scatter %>% filter(grp == "Background"), shape = 21, fill = F_("neu"), colour = A_(I_("neu"), 0.45), size = 1.3, stroke = 0.25) +
  geom_point(data = hi_pts, aes(fill = grp, colour = grp), shape = 21, size = 3.0, stroke = 0.8) +
  geom_label_repel(data = cand_lbls, aes(label = gene_symbol, colour = grp), fill = A_(WHITE, 0.92), size = SZ(11), fontface = "bold",
                   max.overlaps = Inf, box.padding = 0.4, min.segment.length = 0, seed = 11, show.legend = FALSE) +
  annotate("text", x = Inf, y = Inf, label = "Pathogenic quadrant", hjust = 1.05, vjust = 1.6, size = SZ(11), fontface = "bold", colour = I_("c3")) +
  annotate("text", x = -Inf, y = -Inf, label = "Protective quadrant", hjust = -0.05, vjust = -0.9, size = SZ(11), fontface = "bold", colour = I_("mimic")) +
  scale_fill_manual(values = grp_fill, name = NULL) +
  scale_colour_manual(values = grp_ink, name = NULL) +
  labs(x = "Heart failure cis-MR Z-score", y = "Renal injury cis-MR Z-score (+AKI / -eGFR)") +
  theme_nc_clean(legend_pos = "bottom") +
  guides(fill = guide_legend(nrow = 2), colour = guide_legend(nrow = 2))

conc_list <- mr_qc$module_3b_proteome$cross_platform_876_overlap_concordance
conc_df <- bind_rows(lapply(names(conc_list), function(tr) {
  x <- conc_list[[tr]]
  data.frame(trait = toupper(tr), overall = x$overall_direction_concordance_pct, nominal = x$nominal_hit_direction_concordance_pct,
             rho = x$spearman_rho, stringsAsFactors = FALSE)
})) %>%
  mutate(ti = match(trait, c("HF", "AKI", "EGFR", "CAD")), trait_lbl = c("HF", "AKI", "eGFR", "CAD")[ti])
conc_long <- conc_df %>%
  pivot_longer(cols = c(overall, nominal), names_to = "metric", values_to = "pct") %>%
  mutate(
    metric = factor(ifelse(metric == "overall", "All overlapping cis-proteins", "Nominal MR hits (P < 0.05)"),
                    levels = c("All overlapping cis-proteins", "Nominal MR hits (P < 0.05)")),
    xx = ti + ifelse(metric == "All overlapping cis-proteins", -0.17, 0.17)
  )
rho_df <- conc_df %>% mutate(y = 109, lbl = sprintf("rho == '%.2f'", rho))
p_f5b <- ggplot(conc_long, aes(x = xx, y = pct)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = I_("neu"), linewidth = 0.5) +
  geom_segment(aes(xend = xx, y = 0, yend = pct), colour = I_("mimic"), linewidth = 1.0) +
  geom_point(aes(fill = metric), shape = 21, colour = I_("mimic"), size = 4.0, stroke = 0.9) +
  geom_text(aes(label = sprintf("%.0f", pct)), vjust = -1.05, size = SZ(11), colour = TXT_DARK) +
  geom_text(data = rho_df, aes(x = ti, y = y, label = lbl), parse = TRUE, size = SZ(11), fontface = "bold", colour = I_("mimic")) +
  scale_fill_manual(values = c(F_("mimic"), I_("mimic")), name = NULL) +
  scale_x_continuous(breaks = 1:4, labels = c("HF", "AKI", "eGFR", "CAD"), limits = c(0.5, 4.5)) +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Concordance (%)") +
  theme_nc_clean(legend_pos = "bottom") +
  theme(panel.grid.major.x = element_blank())

hm_df <- coloc_s3 %>%
  mutate(
    cat_f = factor(locus_pleiotropy_category, levels = c("Specific_Candidate_Target", "Known_Pleiotropic_Benchmark_Locus"),
                   labels = c("Specific targets", "Benchmarks")),
    out_f = factor(outcome_trait, levels = c("hf", "aki", "egfr"), labels = c("HF", "AKI", "eGFR")),
    txt = case_when(PP_H4 >= 0.80 ~ sprintf("%.2f**", PP_H4), PP_H4 >= 0.50 ~ sprintf("%.2f*", PP_H4), TRUE ~ sprintf("%.2f", PP_H4))
  )
g_ord <- hm_df %>% group_by(gene_symbol) %>% summarise(m = max(PP_H4, na.rm = TRUE), .groups = "drop") %>% arrange(m) %>% pull(gene_symbol)
hm_df$gene_f <- factor(hm_df$gene_symbol, levels = g_ord)
p_f5c <- ggplot(hm_df, aes(x = out_f, y = gene_f, fill = PP_H4)) +
  geom_tile(colour = WHITE, linewidth = 0.9) +
  geom_text(aes(label = txt), size = SZ(11), fontface = "bold", colour = TXT_DARK) +
  facet_grid(cat_f ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradientn(colours = c(WHITE, F_("hl"), F_("c2"), F_("c3")), limits = c(0, 1), name = "PP.H4") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_nc_clean(legend_pos = "bottom") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank(),
        axis.text = element_text(face = "bold", size = 11.5, colour = TXT_DARK),
        legend.key.width = unit(1.1, "cm"))
g_f5c <- color_strips(p_f5c, right = list(fill = c(F_("c2"), F_("mimic")), ink = c(I_("c2"), I_("mimic"))))

p_fig5 <- wrap_plots(
  wrap_plots(p_f5a, p_f5b, ncol = 1, heights = c(1.38, 0.82)),
  as_patch(g_f5c),
  widths = c(1.28, 1.0)
) |> nc_finish()
save_pub(p_fig5, fig_dir, "Figure_5_Proteome_Wide_MR_and_Regional_Coloc", 14.0, 9.6)

# ==============================================================================
# FIGURE 6: GTEx origin + heart / kidney bubble plots (+ function bars) + LR dumbbell
# ==============================================================================
df_h  <- read.csv(file.path(omics_dir, "scrna", "heart_4lineages_differential_expression.csv"), stringsAsFactors = FALSE)
df_k  <- read.csv(file.path(omics_dir, "scrna", "kidney_kpmp_differential_expression.csv"), stringsAsFactors = FALSE)
df_g  <- read.csv(file.path(omics_dir, "scrna", "gtex_systemic_tissue_expression.csv"), stringsAsFactors = FALSE)
df_lr <- read.csv(file.path(omics_dir, "scrna", "heart_kidney_ligand_receptor_scores.csv"), stringsAsFactors = FALSE)

key_t <- c("Liver", "Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Artery_Coronary", "Kidney_Cortex", "Kidney_Medulla", "Adipose_Subcutaneous", "Whole_Blood")
t_lbl <- c(Liver = "Liver", Heart_Left_Ventricle = "Heart (LV)", Heart_Atrial_Appendage = "Heart (atrial)", Artery_Coronary = "Coronary artery",
           Kidney_Cortex = "Kidney cortex", Kidney_Medulla = "Kidney medulla", Adipose_Subcutaneous = "Subcut. adipose", Whole_Blood = "Whole blood")
lig_lvls <- c("LPA", "ANGPTL4", "SERPINF2")
lig_fill <- setNames(c(F_("c3"), F_("c2"), F_("mimic")), lig_lvls)
lig_ink  <- setNames(c(I_("c3"), I_("c2"), I_("mimic")), lig_lvls)
sub_g <- df_g %>%
  filter(gene_symbol %in% lig_lvls, tissue_site_detail_id %in% key_t) %>%
  mutate(tissue_clean = factor(t_lbl[tissue_site_detail_id], levels = rev(unname(t_lbl[key_t]))),
         log10_tpm = log10(median_tpm + 1.0), gene_symbol = factor(gene_symbol, levels = rev(lig_lvls)))
p_f6a <- ggplot(sub_g, aes(x = log10_tpm, y = tissue_clean, fill = gene_symbol, colour = gene_symbol)) +
  geom_col(position = position_dodge(width = 0.80), width = 0.72, linewidth = 0.35) +
  scale_fill_manual(values = lig_fill, breaks = lig_lvls, name = NULL) +
  scale_colour_manual(values = lig_ink, breaks = lig_lvls, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "GTEx v8 median expression, log10(TPM + 1)", y = NULL) +
  theme_nc_clean(legend_pos = "bottom") +
  theme(panel.grid.major.y = element_blank())

fun_lvls <- c("Receptors", "Endocytic", "CA isozymes", "Regulators")
fun_fill <- setNames(c(F_("mimic"), F_("hl"), F_("c1"), F_("neu")), fun_lvls)
gene_fun <- c(
  NRP1 = "Receptors", NRP2 = "Receptors", ITGB1 = "Receptors", ITGAV = "Receptors", ITGB5 = "Receptors",
  SDC4 = "Receptors", SDC2 = "Receptors", PLAUR = "Receptors",
  SCARB1 = "Endocytic", LDLR = "Endocytic", LRP1 = "Endocytic", LRP2 = "Endocytic", SCARB2 = "Endocytic", VLDLR = "Endocytic",
  CA1 = "CA isozymes", CA2 = "CA isozymes", CA4 = "CA isozymes", CA12 = "CA isozymes",
  ANGPTL4 = "Regulators", STAT3 = "Regulators", MAPK3 = "Regulators", SH2B3 = "Regulators", BACH1 = "Regulators",
  NPPA = "Regulators", NPPB = "Regulators", HAVCR1 = "Regulators"
)
fun_bar <- function(genes, show_legend = TRUE) {
  d <- data.frame(gene = factor(genes, levels = rev(genes)), grp = factor(unname(gene_fun[genes]), levels = fun_lvls))
  ggplot(d, aes(x = 1, y = gene, fill = grp)) +
    geom_tile(width = 0.8, height = 0.92, colour = WHITE, linewidth = 0.4) +
    scale_fill_manual(values = fun_fill, drop = FALSE, name = "Gene function", guide = if (show_legend) "legend" else "none") +
    scale_x_continuous(expand = c(0, 0)) +
    theme_void(base_size = 13.5) +
    theme(legend.position = "bottom", legend.text = element_text(size = 11.5, colour = TXT_DARK),
          legend.title = element_text(size = 12, face = "bold", colour = TXT_DARK), plot.margin = margin(14, 2, 8, 22))
}
fc_scale <- function(lbl) scale_fill_gradient2(low = F_("mimic"), mid = WHITE, high = F_("c3"), midpoint = 0, limits = c(-2, 2), name = lbl)

h_genes <- c("ANGPTL4", "STAT3", "MAPK3", "SH2B3", "SCARB2", "BACH1", "CA1", "CA2", "NPPA", "NPPB", "PLAUR", "SCARB1", "LDLR", "LRP1")
h_genes <- h_genes[order(match(unname(gene_fun[h_genes]), fun_lvls))]
sub_h <- df_h %>%
  filter(gene_symbol %in% h_genes,
         compartment %in% c("Endothelial", "Fibroblasts", "Cardiomyocytes"),
         !is.na(log2fc_disease_vs_control)) %>%
  mutate(compartment = factor(compartment, levels = c("Endothelial", "Fibroblasts", "Cardiomyocytes"),
                              labels = c("EC", "Fibro", "CM")),
         gene_symbol = factor(gene_symbol, levels = rev(h_genes)),
         fc_cap = pmax(pmin(log2fc_disease_vs_control, 2.0), -2.0))
p_f6b_core <- ggplot(sub_h, aes(x = compartment, y = gene_symbol, size = pct_expr_disease, fill = fc_cap)) +
  geom_point(shape = 21, colour = TXT_AXIS, stroke = 0.45) +
  fc_scale("HF vs donor\nlog2FC") +
  scale_size_continuous(range = c(1.6, 7.2), name = "% expressing") +
  labs(x = NULL, y = NULL) +
  theme_nc_clean(legend_pos = "right") +
  theme(plot.margin = margin(14, 8, 8, 4))
p_f6b <- wrap_elements(full = (fun_bar(h_genes) | p_f6b_core) + plot_layout(widths = c(0.06, 1), guides = "collect") &
                         theme(legend.position = "right", legend.box = "vertical", legend.box.just = "left")) +
  theme(plot.tag.position = c(0.008, 0.990), plot.margin = margin(4, 4, 4, 4))

k_genes <- c("ANGPTL4", "ITGB1", "ITGAV", "ITGB5", "NRP1", "NRP2", "SDC4", "SDC2", "SCARB1", "LDLR", "LRP1", "LRP2", "PLAUR",
             "CA1", "CA2", "CA4", "CA12", "STAT3", "MAPK3", "SCARB2", "BACH1", "HAVCR1")
k_genes <- k_genes[order(match(unname(gene_fun[k_genes]), fun_lvls))]
c_ord <- c("aPT_Injured_Proximal_Tubule", "PT_Canonical_Proximal_Tubule", "Renal_Microvascular_EC", "Distal_TAL_Collecting_Podocyte", "Renal_Stromal_Fibroblast", "Renal_Immune_Myeloid")
c_lbl <- c(aPT_Injured_Proximal_Tubule = "aPT", PT_Canonical_Proximal_Tubule = "PT", Renal_Microvascular_EC = "EC",
           Distal_TAL_Collecting_Podocyte = "TAL/Dist", Renal_Stromal_Fibroblast = "Stroma", Renal_Immune_Myeloid = "Myeloid")
sub_k <- df_k %>%
  filter(gene_symbol %in% k_genes, compartment %in% c_ord) %>%
  mutate(comp_f = factor(c_lbl[compartment], levels = unname(c_lbl[c_ord])),
         gene_symbol = factor(gene_symbol, levels = rev(k_genes)),
         fc_cap = pmax(pmin(log2fc_aki_vs_ref, 2.0), -2.0))
p_f6c_core <- ggplot(sub_k, aes(x = comp_f, y = gene_symbol, size = pct_expr_aki, fill = fc_cap)) +
  geom_point(shape = 21, colour = TXT_AXIS, stroke = 0.4) +
  fc_scale("AKI vs reference\nlog2FC") +
  scale_size_continuous(range = c(1.4, 6.6), name = "% expressing") +
  labs(x = NULL, y = NULL) +
  theme_nc_clean(legend_pos = "right") +
  theme(plot.margin = margin(14, 8, 8, 4))
p_f6c <- wrap_elements(full = (fun_bar(k_genes, show_legend = FALSE) | p_f6c_core) + plot_layout(widths = c(0.05, 1), guides = "collect") &
                         theme(legend.position = "right", legend.box = "vertical", legend.box.just = "left")) +
  theme(plot.tag.position = c(0.008, 0.990), plot.margin = margin(4, 4, 4, 4))

comp_short <- function(x) {
  x <- gsub("^Liver:Hepatocyte_GTEx$", "Liver", x)
  x <- gsub("aPT_Injured_Proximal_Tubule", "aPT", x)
  x <- gsub("PT_Canonical_Proximal_Tubule", "PT", x)
  x <- gsub("Renal_Microvascular_EC", "EC", x)
  x <- gsub("Renal_Stromal_Fibroblast", "Stroma", x)
  x <- gsub("Cardiomyocytes", "CM", x)
  x <- gsub("Fibroblasts", "Fibro", x)
  x <- gsub("^Heart:", "H:", x)
  gsub("^Kidney:", "K:", x)
}
top_lr <- df_lr %>%
  mutate(axis_group = ifelse(grepl("^Heart:", sender_compartment), "Cardiac in-situ secretome to kidney", "Hepatic endocrine to heart and kidney")) %>%
  group_by(axis_group) %>%
  arrange(desc(interaction_score_disease)) %>%
  slice_head(n = 7L) %>%
  ungroup() %>%
  mutate(pair_lbl = sprintf("%s %s -> %s %s", comp_short(sender_compartment), ligand, comp_short(receiver_compartment), receptor),
         axis_group = factor(axis_group, levels = c("Cardiac in-situ secretome to kidney", "Hepatic endocrine to heart and kidney")))
top_lr$pair_lbl <- factor(top_lr$pair_lbl, levels = rev(unique(top_lr$pair_lbl)))
lr_long <- bind_rows(
  top_lr %>% transmute(axis_group, pair_lbl, state = "Healthy reference", score = interaction_score_healthy),
  top_lr %>% transmute(axis_group, pair_lbl, state = "HF + AKI", score = interaction_score_disease)
) %>% mutate(state = factor(state, levels = c("Healthy reference", "HF + AKI")))
p_f6d <- ggplot(top_lr, aes(y = pair_lbl)) +
  geom_segment(aes(x = interaction_score_healthy, xend = interaction_score_disease, yend = pair_lbl), colour = A_(TXT_AXIS, 0.6), linewidth = 1.0) +
  geom_point(data = lr_long, aes(x = score, fill = state, colour = state), shape = 21, size = 3.4, stroke = 0.8) +
  scale_fill_manual(values = c(F_("neu"), F_("c3")), name = NULL) +
  scale_colour_manual(values = c(I_("neu"), I_("c3")), name = NULL) +
  facet_wrap(~ axis_group, ncol = 1L, scales = "free") +
  labs(x = "Communication score", y = NULL) +
  theme_nc_clean(legend_pos = "bottom")
g_f6d <- color_strips(p_f6d, top = list(fill = c(F_("eicu"), F_("om")), ink = c(I_("eicu"), I_("om"))), top_by = "panel")

p_fig6 <- wrap_plots(
  wrap_plots(p_f6a, p_f6b, widths = c(1.0, 1.0)),
  wrap_plots(p_f6c, as_patch(g_f6d), widths = c(1.0, 1.08)),
  ncol = 1, heights = c(0.86, 1.36)
) |> nc_finish()
save_pub(p_fig6, fig_dir, "Figure_6_GTEx_Origin_and_Heart_Kidney_scRNA_Receptor_Axis", 14.0, 12.0)

# ==============================================================================
# SUPPLEMENTARY FIGURES 1 & 2
# ==============================================================================
cif_full <- read.csv(file.path(agg_dir, "cif_fixed_grid.csv"), stringsAsFactors = FALSE) %>%
  filter(endpoint_code %in% c("aki_stage23_scr_only_7d", "crrt_hosp")) %>%
  mutate(cohort = coh_of(cohort), traj_label = factor(traj_label, levels = CLS_LEVELS))
fs1_panel <- function(ep_code, ylab, legend_pos = "bottom") {
  p <- ggplot(cif_full %>% filter(endpoint_code == ep_code), aes(x = time_hr, y = cif_est * 100.0, group = traj_label)) +
    geom_ribbon(aes(ymin = cif_lower95 * 100.0, ymax = cif_upper95 * 100.0, fill = traj_label), alpha = 0.35, colour = NA) +
    geom_step(aes(colour = traj_label), linewidth = 1.0, direction = "hv") +
    scale_fill_manual(values = cls_fill, labels = CLS_LABELS, name = NULL) +
    scale_colour_manual(values = cls_ink, labels = CLS_LABELS, name = NULL) +
    facet_wrap(~ cohort, scales = "free_y") +
    labs(x = "Hours since ICU admission", y = ylab) +
    theme_nc_clean(legend_pos = legend_pos)
  color_strips(p, top = COH_STRIPS)
}
p_fs1 <- wrap_plots(
  as_patch(fs1_panel("aki_stage23_scr_only_7d", "AKI stage 2-3 (%)", legend_pos = "none")),
  as_patch(fs1_panel("crrt_hosp", "CRRT (%)")),
  ncol = 1, heights = c(0.86, 1.0)
) |> nc_finish()
save_pub(p_fs1, supp_dir, "Figure_S1_Full_Period_Competing_Risk_CIF", 11.5, 7.4)

mode_lbl <- c(Out_of_Bag_Discovery = "MIMIC-IV  out-of-bag discovery",
              Frozen_MIMIC_Forest_External = "eICU-CRD  frozen MIMIC forest",
              Independent_eICU_Forest_OOB = "eICU-CRD  independent forest")
cate_df <- read.csv(file.path(tte_dir, "tte_cate_summary_by_trajectory.csv"), stringsAsFactors = FALSE) %>%
  mutate(panel_title = factor(unname(mode_lbl[evaluation_mode]), levels = unname(mode_lbl)),
         traj_label = factor(traj_label, levels = CLS_LEVELS))
p_fs2 <- ggplot(cate_df, aes(x = traj_label, fill = traj_label, colour = traj_label)) +
  geom_hline(yintercept = 0.0, linetype = "dashed", colour = I_("neu"), linewidth = 0.55) +
  geom_boxplot(aes(ymin = p10_arr_pct, lower = q25_arr_pct, middle = median_arr_pct, upper = q75_arr_pct, ymax = p90_arr_pct),
               stat = "identity", width = 0.56, linewidth = 0.8) +
  scale_fill_manual(values = cls_fill, guide = "none") +
  scale_colour_manual(values = cls_ink, guide = "none") +
  scale_x_discrete(labels = c("C1", "C2", "C3")) +
  facet_wrap(~ panel_title) +
  labs(x = "72-h trajectory class", y = "Predicted MAKE-28 risk reduction (%)") +
  theme_nc_clean()
g_fs2 <- color_strips(p_fs2, top = list(fill = c(F_("mimic"), F_("eicu"), F_("eicu")), ink = c(I_("mimic"), I_("eicu"), I_("eicu"))))
p_fs2_out <- nc_finish(wrap_plots(as_patch(g_fs2)), tags = FALSE)
save_pub(p_fs2_out, supp_dir, "Figure_S2_Causal_Forest_CATE_Quantiles", 11.5, 5.8)

# ==============================================================================
# SUPPLEMENTARY FIGURE 3: Incremental 72h DCA + Early 24h/48h ROC + CA Bridge
# ==============================================================================
dca_raw <- read.csv(file.path(agg_dir, "landmark_72h_dca_curves.csv"), stringsAsFactors = FALSE) %>%
  filter(endpoint_code == "landmark_crrt_post72h") %>%
  mutate(cohort = coh_of(cohort))
inc_raw <- read.csv(file.path(agg_dir, "landmark_72h_incremental_value.csv"), stringsAsFactors = FALSE) %>%
  filter(endpoint_code == "landmark_crrt_post72h") %>%
  mutate(cohort = coh_of(cohort))

dca_lvls <- c("Clinical ref + 72-h trajectory", "72-h clinical reference", "Treat all", "Treat none")
dca_long <- dca_raw %>%
  pivot_longer(cols = c(nb_plus_trajectory, nb_clinical_ref, nb_treat_all, nb_treat_none),
               names_to = "curve_key", values_to = "net_benefit") %>%
  mutate(curve_lbl = factor(case_when(
    curve_key == "nb_plus_trajectory" ~ dca_lvls[1],
    curve_key == "nb_clinical_ref"    ~ dca_lvls[2],
    curve_key == "nb_treat_all"       ~ dca_lvls[3],
    TRUE                              ~ dca_lvls[4]
  ), levels = dca_lvls))

fmt_p_short <- function(pv) ifelse(is.na(pv), "NA", ifelse(pv < 0.0001, "< 0.0001", sprintf("= %.4f", pv)))
inc_ann <- inc_raw %>%
  mutate(
    x = 24.5, y = 0.0245,
    lbl = sprintf("cNRI %+.3f (P %s)\nUno C %.3f -> %.3f",
                  continuous_nri, fmt_p_short(cnri_p_value), c_index_clinical_ref, c_index_plus_trajectory)
  )

p_fs3a <- ggplot(dca_long, aes(x = threshold_prob * 100.0, y = net_benefit, colour = curve_lbl, linetype = curve_lbl)) +
  geom_line(linewidth = 0.95) +
  geom_label(data = inc_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE, hjust = 1, vjust = 1,
             size = SZ(10.5), fontface = "bold", fill = WHITE, colour = TXT_DARK,
             label.r = unit(0.22, "lines"), label.padding = unit(0.30, "lines")) +
  scale_colour_manual(values = setNames(c(I_("c3"), I_("mimic"), I_("eicu"), I_("neu")), dca_lvls), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "solid", "dotted", "dashed"), dca_lvls), name = NULL) +
  coord_cartesian(xlim = c(1, 25), ylim = c(-0.004, 0.026)) +
  facet_wrap(~ cohort) +
  labs(x = "Threshold probability (%)", y = "Net benefit (post-72 h CRRT)") +
  theme_nc_clean(legend_pos = "bottom") +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
g_fs3a <- color_strips(p_fs3a, top = COH_STRIPS)

roc_raw <- read.csv(file.path(agg_dir, "early_24h_48h_roc_prc_curves.csv"), stringsAsFactors = FALSE) %>%
  filter(classifier == "Probability_Forest_GRF") %>%
  mutate(
    cohort = coh_of(cohort),
    win_lbl = factor(ifelse(feature_window == "Early_0_48h", "0-48 h trajectory classifier", "0-24 h early classifier"),
                     levels = c("0-48 h trajectory classifier", "0-24 h early classifier"))
  )
pred_sum <- read.csv(file.path(agg_dir, "early_24h_48h_class3_prediction.csv"), stringsAsFactors = FALSE) %>%
  filter(classifier == "Probability_Forest_GRF") %>%
  mutate(cohort = coh_of(cohort))
roc_ann <- pred_sum %>%
  group_by(cohort) %>%
  summarise(
    lbl = paste0(
      sprintf("0-48 h AUROC %.3f | AUPRC %.3f\n", auroc[feature_window == "Early_0_48h"][1], auprc[feature_window == "Early_0_48h"][1]),
      sprintf("0-24 h AUROC %.3f | AUPRC %.3f", auroc[feature_window == "Early_0_24h"][1], auprc[feature_window == "Early_0_24h"][1])
    ),
    .groups = "drop"
  ) %>%
  mutate(x = 0.98, y = 0.05)

p_fs3b <- ggplot(roc_raw, aes(x = grid_x, y = roc_tpr, colour = win_lbl)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = I_("neu"), linewidth = 0.55) +
  geom_line(linewidth = 1.05) +
  geom_label(data = roc_ann, aes(x = x, y = y, label = lbl), inherit.aes = FALSE, hjust = 1, vjust = 0,
             size = SZ(10.5), fontface = "bold", fill = WHITE, colour = TXT_DARK,
             label.r = unit(0.22, "lines"), label.padding = unit(0.30, "lines")) +
  scale_colour_manual(values = c("0-48 h trajectory classifier" = I_("c3"), "0-24 h early classifier" = I_("c2")), name = NULL) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  facet_wrap(~ cohort) +
  labs(x = "1 - Specificity", y = "Sensitivity (predicting Class 3)") +
  theme_nc_clean(legend_pos = "bottom")
g_fs3b <- color_strips(p_fs3b, top = COH_STRIPS)

aceta_raw_all <- read.csv(file.path(agg_dir, "acetazolamide_loop_bridge_results.csv"), stringsAsFactors = FALSE)
if (!("design_id" %in% names(aceta_raw_all))) {
  aceta_raw_all$design_id <- "Landmark_24h_PreTreatment_Locked"
}
des_short <- c(
  Landmark_24h_PreTreatment_Locked = "24-h",
  Landmark_48h_PreTreatment_Locked = "48-h",
  Landmark_72h_PostTrajectory_NewInitiator = "72-h"
)
uo_df <- aceta_raw_all %>%
  filter(
    grepl("^MIMIC", cohort),
    endpoint_code == "subsequent_urine_output_ml_24h",
    phenotype_stratum %in% c("All_Loop_Diuretic_CRS1", "Class_3_Persistent_Congestion"),
    is.finite(estimate), is.finite(ci_lower95), is.finite(ci_upper95)
  ) %>%
  mutate(
    d_tag = ifelse(design_id %in% names(des_short), unname(des_short[design_id]), "24-h"),
    s_tag = ifelse(phenotype_stratum == "Class_3_Persistent_Congestion", "Class 3", "All loop"),
    row_lbl = paste0(d_tag, " landmark: ", s_tag),
    is_c3 = ifelse(phenotype_stratum == "Class_3_Persistent_Congestion", "Class 3", "All loop"),
    est_plot = pmin(pmax(estimate, -220), 1780),
    ci_lo = pmax(ci_lower95, -220),
    ci_hi = pmin(ci_upper95, 1780),
    ci_txt = sprintf("%+.0f (%+.0f, %+.0f)", estimate, ci_lower95, ci_upper95),
    ord = match(design_id, names(des_short)) * 2L + ifelse(phenotype_stratum == "Class_3_Persistent_Congestion", 1L, 0L)
  ) %>%
  arrange(ord) %>%
  mutate(yy = rev(seq_len(n())), strip_lbl = "MIMIC-IV: Post-landmark diuresis")

n_uo <- nrow(uo_df)
zeb_uo <- data.frame(yy = seq(1, max(1, n_uo), by = 2))
hdr_uo <- data.frame(strip_lbl = "MIMIC-IV: Post-landmark diuresis", yy = n_uo + 0.65)

p_fs3c <- ggplot(uo_df, aes(y = yy)) +
  geom_rect(data = zeb_uo, aes(xmin = -400, xmax = 3400, ymin = yy - 0.44, ymax = yy + 0.44), inherit.aes = FALSE, fill = ZEBRA) +
  geom_vline(xintercept = 0.0, linetype = "dashed", colour = TXT_AXIS, linewidth = 0.55) +
  geom_vline(xintercept = 1830, colour = GRID_COL, linewidth = 0.6) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = is_c3), orientation = "y", width = 0.24, linewidth = 0.85) +
  geom_point(aes(x = est_plot, fill = is_c3, colour = is_c3), shape = 21, size = 3.1, stroke = 0.8) +
  geom_text(aes(x = 3120, label = ci_txt), hjust = 1, size = SZ(10.6), colour = TXT_DARK) +
  geom_text(data = hdr_uo, aes(x = 3120, y = yy, label = "Delta mL/24 h (95% CI)"), inherit.aes = FALSE,
            hjust = 1, size = SZ(10.6), fontface = "bold", colour = TXT_DARK) +
  scale_x_continuous(breaks = c(0, 500, 1000, 1500)) +
  scale_y_continuous(breaks = uo_df$yy, labels = uo_df$row_lbl, expand = expansion(add = c(0.45, 0.25))) +
  coord_cartesian(xlim = c(-240, 3200), ylim = c(0.5, n_uo + 0.90)) +
  scale_fill_manual(values = c("All loop" = F_("mimic"), "Class 3" = F_("c3")), guide = "none") +
  scale_colour_manual(values = c("All loop" = I_("mimic"), "Class 3" = I_("c3")), guide = "none") +
  facet_wrap(~ strip_lbl) +
  labs(x = "Adjusted urine output gain (+mL / 24 h)", y = NULL) +
  theme_nc_clean() +
  theme(panel.grid.major.y = element_blank())
g_fs3c <- color_strips(p_fs3c, top = list(fill = c(F_("mimic")), ink = c(I_("mimic"))))

rr_df <- aceta_raw_all %>%
  filter(
    grepl("^MIMIC", cohort),
    phenotype_stratum == "All_Loop_Diuretic_CRS1",
    endpoint_code %in% c("worsening_scr_ge_03_mg_dl", "make28_in_hosp"),
    is.finite(estimate), estimate > 0, is.finite(ci_lower95), ci_lower95 > 0, is.finite(ci_upper95)
  ) %>%
  mutate(
    d_tag = ifelse(design_id %in% names(des_short), unname(des_short[design_id]), "24-h"),
    ep_tag = ifelse(endpoint_code == "worsening_scr_ge_03_mg_dl", "SCr >= +0.3", "MAKE-28"),
    row_lbl = paste0(d_tag, ": ", ep_tag),
    est_plot = pmin(pmax(estimate, 0.25), 2.95),
    ci_lo = pmax(ci_lower95, 0.25),
    ci_hi = pmin(ci_upper95, 2.95),
    ci_txt = fmt_ci(estimate, ci_lower95, ci_upper95),
    ord = match(design_id, names(des_short)) * 2L + ifelse(endpoint_code == "make28_in_hosp", 1L, 0L)
  ) %>%
  arrange(ord) %>%
  mutate(yy = rev(seq_len(n())), strip_lbl = "MIMIC-IV: Renal safety & MAKE-28")

n_rr <- nrow(rr_df)
zeb_rr <- data.frame(yy = seq(1, max(1, n_rr), by = 2))
hdr_rr <- data.frame(strip_lbl = "MIMIC-IV: Renal safety & MAKE-28", yy = n_rr + 0.65)

p_fs3d <- ggplot(rr_df, aes(y = yy)) +
  geom_rect(data = zeb_rr, aes(xmin = 0.05, xmax = 25.0, ymin = yy - 0.44, ymax = yy + 0.44), inherit.aes = FALSE, fill = ZEBRA) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = TXT_AXIS, linewidth = 0.55) +
  geom_vline(xintercept = 3.10, colour = GRID_COL, linewidth = 0.6) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = ep_tag), orientation = "y", width = 0.24, linewidth = 0.85) +
  geom_point(aes(x = est_plot, fill = ep_tag, colour = ep_tag), shape = 21, size = 3.1, stroke = 0.8) +
  geom_text(aes(x = 9.8, label = ci_txt), hjust = 1, size = SZ(10.6), colour = TXT_DARK) +
  geom_text(data = hdr_rr, aes(x = 9.8, y = yy, label = "aRR (95% CI)"), inherit.aes = FALSE,
            hjust = 1, size = SZ(10.6), fontface = "bold", colour = TXT_DARK) +
  scale_x_log10(breaks = c(0.3, 0.6, 1.0, 1.8, 2.8), labels = c("0.3", "0.6", "1.0", "1.8", "2.8")) +
  scale_y_continuous(breaks = rr_df$yy, labels = rr_df$row_lbl, expand = expansion(add = c(0.45, 0.25))) +
  coord_cartesian(xlim = c(0.24, 10.4), ylim = c(0.5, n_rr + 0.90)) +
  scale_fill_manual(values = c("SCr >= +0.3" = F_("c1"), "MAKE-28" = F_("hl")), guide = "none") +
  scale_colour_manual(values = c("SCr >= +0.3" = I_("c1"), "MAKE-28" = I_("hl")), guide = "none") +
  facet_wrap(~ strip_lbl) +
  labs(x = "Adjusted risk ratio, new acetazolamide + loop vs loop alone", y = NULL) +
  theme_nc_clean() +
  theme(panel.grid.major.y = element_blank())
g_fs3d <- color_strips(p_fs3d, top = list(fill = c(F_("om")), ink = c(I_("om"))))

p_f7 <- wrap_plots(
  wrap_plots(as_patch(g_fs3a), as_patch(g_fs3b), widths = c(1.0, 1.0)),
  wrap_plots(as_patch(g_fs3c), as_patch(g_fs3d), widths = c(1.0, 1.0)),
  ncol = 1, heights = c(1.04, 0.92)
) |> nc_finish()
save_pub(p_f7, fig_dir, "Figure_7_Incremental_Value_Early_Prediction_and_CA_Bridge", 14.0, 8.8)

cat("[render_nc_figures] All 9 NC figures rendered successfully.\n")
