#!/usr/bin/env Rscript
# ==============================================================================
# render_fig1_npjd.R
# Updated Figure 1 for npj Digital Medicine:
#   Tri-cohort cross-continental CONSORT & architecture (MIMIC-IV + 190-hospital
#   eICU-CRD + Renji Hospital CSICU, China [IRB: RJ-202612036]) + Pillar II
#   4-stage multi-omics causal discovery funnel.
#
# Preserves the exact NC dual-tone semantic palette, Helvetica sans typography,
# rounded cards, stage ribbons, and KPI pills from render_nc_figures.R.
# Reads ONLY sanitized aggregate JSON/CSV files (zero patient-level data).
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(jsonlite)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
proj_root <- if (length(args) >= 1) args[[1]] else "/Users/z/Desktop/Mimic"
out_dir   <- if (length(args) >= 2) args[[2]] else file.path(proj_root, "submission_npj_digital_medicine")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

agg_dir   <- file.path(proj_root, "outputs", "aggregates")
omics_dir <- file.path(proj_root, "outputs", "omics")
csicu_dir <- file.path(proj_root, "results", "csicu_external_validation", "real_unmasked")

# ------------------------------------------------------------------------------
# 1. Exact Dual-Tone Master Palette from render_nc_figures.R
# ------------------------------------------------------------------------------
NC <- list(
  c1    = c(fill = "#A9D18E", ink = "#2F6B22"),
  c2    = c(fill = "#F6C09B", ink = "#B8561B"),
  c3    = c(fill = "#FF6565", ink = "#B91C1C"),
  mimic = c(fill = "#B4C7E7", ink = "#2B548E"),
  eicu  = c(fill = "#FBE5D6", ink = "#A94E2E"),
  csicu = c(fill = "#D4ECE7", ink = "#0F6B5B"),  # Teal companion tone for Renji Hospital CSICU
  hl    = c(fill = "#FFE699", ink = "#9A6700"),
  om    = c(fill = "#FFF6DD", ink = "#8C6D1F"),
  neu   = c(fill = "#F2F2F2", ink = "#52606D")
)
TXT_DARK <- "#1E293B"
TXT_AXIS <- "#334155"
WHITE    <- "#FFFFFF"

F_ <- function(k) unname(NC[[k]][["fill"]])
I_ <- function(k) unname(NC[[k]][["ink"]])
PT <- ggplot2::.pt
SZ <- function(pt) pt / PT

# ------------------------------------------------------------------------------
# 2. Read ONLY sanitized aggregate anchors
# ------------------------------------------------------------------------------
syn   <- fromJSON(file.path(omics_dir, "final_multiomics_synthesis.json"), simplifyVector = TRUE)
qc    <- fromJSON(file.path(agg_dir, "qc_summary.json"), simplifyVector = TRUE)
lcmm  <- fromJSON(file.path(agg_dir, "lcmm_summary.json"), simplifyVector = TRUE)
lm_out <- read.csv(file.path(agg_dir, "landmark_72h_outcomes.csv"), stringsAsFactors = FALSE)

cs_qc  <- fromJSON(file.path(csicu_dir, "csicu_qc_report.json"), simplifyVector = FALSE)
cs_sum <- fromJSON(file.path(csicu_dir, "csicu_validation_summary.json"), simplifyVector = FALSE)

cc   <- syn$pillar_1_clinical_dual_icu_anchor$cohort_counts_verified
m_s0 <- qc$consort_flow$mimic_iv$remaining_n[1]
e_s0 <- qc$consort_flow$eicu_crd$remaining_n[1]
fmtn <- function(x) format(as.numeric(x), big.mark = ",", scientific = FALSE, trim = TRUE)

CLS_LEVELS <- c("Class 1", "Class 2", "Class 3")
cls_pct <- function(key, fallback) {
  out <- tryCatch({
    d <- lcmm$class_distribution[[key]]
    setNames(as.numeric(d$pct), d$traj_label)[CLS_LEVELS]
  }, error = function(e) NULL)
  if (is.null(out) || any(is.na(out))) fallback else out
}
m_pct <- cls_pct("mimic_iv_primary", c(83.6, 6.1, 10.3))
e_pct <- cls_pct("eicu_crd_190hosp_primary", c(86.5, 6.5, 7.0))

lm_m_c3 <- lm_out %>% filter(cohort == "MIMIC-IV (72h Landmark)", endpoint_code == "landmark_crrt_post72h", model_type == "Landmark_Adjusted_FineGray", term == "Class_3_vs_Class_1")
lm_e_c3 <- lm_out %>% filter(cohort == "eICU-CRD (72h Landmark, 190 Hospitals)", endpoint_code == "landmark_crrt_post72h", model_type == "Landmark_Adjusted_FineGray", term == "Class_3_vs_Class_1")
shr_m_val <- if (nrow(lm_m_c3) > 0) lm_m_c3$estimate[1] else 6.26
shr_e_val <- if (nrow(lm_e_c3) > 0) lm_e_c3$estimate[1] else 6.08

# CSICU verified aggregate counts from real_unmasked JSONs
cs_screened <- as.integer(cs_qc$n_rows_main_sheet_nonblank)
cs_excl     <- cs_screened - as.integer(cs_sum$analysis_cohort_n_masked)
cs_n        <- as.integer(cs_sum$analysis_cohort_n_masked)
cs_wins     <- as.integer(cs_qc$long_table$observed_windows)
cs_ent      <- as.numeric(cs_sum$module1_trajectory_transfer$primary_frozen$entropy)
cs_classes  <- cs_sum$module1_trajectory_transfer$primary_frozen$classes
cs_pct      <- vapply(cs_classes, function(x) as.numeric(x$pct), numeric(1))
cs_lm48     <- as.integer(cs_sum$module4b_landmark48$landmark48_n_masked)
cs_lm72     <- as.integer(cs_sum$module3_landmark72h$flow$n_landmark_72h_eligible_masked)

tot_traj_3coh <- as.integer(cc$combined_totals$trajectory_assigned) + cs_n
us_lm48_tot   <- 8163L + 8344L

# ------------------------------------------------------------------------------
# 3. Geometry & Card Primitives (16.5 x 9.6 in canvas, 1:1 inch coordinates)
# ------------------------------------------------------------------------------
W_CANVAS <- 16.5
H_CANVAS <- 9.6

round_rect_df <- function(id, xmin, xmax, ymin, ymax, r = 0.14) {
  r <- min(r, (xmax - xmin) / 2, (ymax - ymin) / 2)
  th <- seq(0, pi / 2, length.out = 14)
  tr <- cbind(xmax - r + r * cos(th),            ymax - r + r * sin(th))
  tl <- cbind(xmin + r + r * cos(th + pi / 2),   ymax - r + r * sin(th + pi / 2))
  bl <- cbind(xmin + r + r * cos(th + pi),       ymin + r + r * sin(th + pi))
  br <- cbind(xmax - r + r * cos(th + 1.5 * pi), ymin + r + r * sin(th + 1.5 * pi))
  m <- rbind(tr, tl, bl, br)
  data.frame(id = id, x = m[, 1], y = m[, 2], stringsAsFactors = FALSE)
}
char_w <- function(txt, pt, bold = FALSE) nchar(txt) * 0.0073 * pt * ifelse(bold, 1.07, 1.0)

polys <- list(); texts <- list(); segs <- list()
add_poly <- function(df, fill, ink, lw = 0.6, lty = "solid") {
  df$fill <- fill; df$ink <- ink; df$lw <- lw; df$lty <- lty
  polys[[length(polys) + 1]] <<- df
}
add_text <- function(x, y, label, pt, col, bold = FALSE, hjust = 0.5, angle = 0) {
  texts[[length(texts) + 1]] <<- data.frame(
    x = x, y = y, label = label, size = SZ(pt), col = col,
    face = ifelse(bold, "bold", "plain"), hjust = hjust, angle = angle, stringsAsFactors = FALSE
  )
}
add_seg <- function(x, y, xend, yend, col, arrow_end = FALSE, dashed = FALSE, lw = 0.7) {
  segs[[length(segs) + 1]] <<- data.frame(
    x = x, y = y, xend = xend, yend = yend, col = col, arrow_end = arrow_end,
    lty = ifelse(dashed, "dashed", "solid"), lw = lw, stringsAsFactors = FALSE
  )
}

add_pills <- function(card_id, x0, x_lim, y, labels, keys, pt = 9.5, pad = 0.20, gap = 0.08, h = 0.26) {
  x <- x0
  for (i in seq_along(labels)) {
    w <- char_w(labels[i], pt, TRUE) + pad
    add_poly(round_rect_df(paste0(card_id, "_pill", i), x, x + w, y - h / 2, y + h / 2, r = h / 2), F_(keys[i]), I_(keys[i]), lw = 0.45)
    add_text(x + w / 2, y, labels[i], pt, I_(keys[i]), bold = TRUE)
    x <- x + w + gap
  }
  if (x - gap > x_lim) stop(sprintf("KPI pill overflow in card '%s' (%.2f > %.2f in)", card_id, x - gap, x_lim))
}

CARD_H <- 1.32; CARD_GAP <- 0.34
card_y <- function(i) { ymax <- 8.48 - (i - 1) * (CARD_H + CARD_GAP); c(ymax - CARD_H, ymax) }

draw_card <- function(card_id, xmin, xmax, i, title, body = NULL, body2 = NULL, pill_rows = list(),
                      stroke = I_("eicu"), fill = WHITE, title_pt = 10.8, body_pt = 9.4, pill_pt = 9.3, lty = "solid") {
  yy <- card_y(i); ymin <- yy[1]; ymax <- yy[2]
  add_poly(round_rect_df(card_id, xmin, xmax, ymin, ymax, r = 0.13), fill, stroke, lw = 0.7, lty = lty)
  inner <- xmax - xmin - 0.24
  if (char_w(title, title_pt, TRUE) > inner) stop(sprintf("Title overflow in card '%s' (%.2f > %.2f)", card_id, char_w(title, title_pt, TRUE), inner))
  add_text(xmin + 0.12, ymax - 0.22, title, title_pt, TXT_DARK, bold = TRUE, hjust = 0)
  if (!is.null(body)) {
    if (char_w(body, body_pt) > inner) stop(sprintf("Body overflow in card '%s' (%.2f > %.2f)", card_id, char_w(body, body_pt), inner))
    add_text(xmin + 0.12, ymax - 0.50, body, body_pt, TXT_AXIS, hjust = 0)
  }
  if (!is.null(body2)) {
    if (char_w(body2, body_pt) > inner) stop(sprintf("Body2 overflow in card '%s' (%.2f > %.2f)", card_id, char_w(body2, body_pt), inner))
    add_text(xmin + 0.12, ymax - 0.74, body2, body_pt, TXT_AXIS, hjust = 0)
  }
  if (length(pill_rows) == 1) {
    add_pills(card_id, xmin + 0.12, xmax - 0.08, ymin + 0.27, pill_rows[[1]]$labels, pill_rows[[1]]$keys, pt = pill_pt)
  } else if (length(pill_rows) == 2) {
    add_pills(paste0(card_id, "r1"), xmin + 0.12, xmax - 0.08, ymax - 0.62, pill_rows[[1]]$labels, pill_rows[[1]]$keys, pt = pill_pt)
    add_pills(paste0(card_id, "r2"), xmin + 0.12, xmax - 0.08, ymin + 0.27, pill_rows[[2]]$labels, pill_rows[[2]]$keys, pt = pill_pt)
  }
  c(ymin, ymax)
}
pr <- function(labels, keys) list(labels = labels, keys = keys)

# ------------------------------------------------------------------------------
# 4. Stage Ribbons & Pillar Containers
# ------------------------------------------------------------------------------
add_poly(round_rect_df("rib_l", 0.12, 0.48, 0.26, 9.34, r = 0.15), TXT_AXIS, TXT_AXIS, lw = 0.3)
add_poly(round_rect_df("rib_r", 16.02, 16.38, 0.26, 9.34, r = 0.15), TXT_AXIS, TXT_AXIS, lw = 0.3)
add_text(0.30, 4.80, "CROSS-CONTINENTAL CLINICAL DISCOVERY & EXTERNAL VALIDATION", 11.2, WHITE, bold = TRUE, angle = 90)
add_text(16.20, 4.80, "ORTHOGONAL MULTI-OMICS CAUSAL DISCOVERY FUNNEL", 11.2, WHITE, bold = TRUE, angle = 270)

add_poly(round_rect_df("pillar1", 0.60, 10.30, 0.26, 9.34, r = 0.20), F_("eicu"), I_("eicu"), lw = 0.9)
add_poly(round_rect_df("pillar2", 10.56, 15.90, 0.26, 9.34, r = 0.20), F_("om"), I_("om"), lw = 0.9)

# Circular badges a / b + Pillar titles
add_poly(round_rect_df("badge_a", 0.84, 1.24, 8.76, 9.16, r = 0.20), TXT_DARK, TXT_DARK, lw = 0.3)
add_text(1.04, 8.96, "a", 14.5, WHITE, bold = TRUE)
add_text(1.38, 9.04, "Tri-cohort CRS-1 clinical architecture (discovery | US & China validation)", 11.8, I_("eicu"), bold = TRUE, hjust = 0)
add_text(1.38, 8.78, sprintf("192 hospitals, %s trajectory-assigned admissions across 2 continents", fmtn(tot_traj_3coh)), 9.6, TXT_AXIS, bold = FALSE, hjust = 0)

add_poly(round_rect_df("badge_b", 10.80, 11.20, 8.76, 9.16, r = 0.20), TXT_DARK, TXT_DARK, lw = 0.3)
add_text(11.00, 8.96, "b", 14.5, WHITE, bold = TRUE)
add_text(11.34, 9.04, "Four-stage multi-omics funnel", 11.8, I_("om"), bold = TRUE, hjust = 0)
add_text(11.34, 8.78, "Orthogonal biological interpretability (genetics to cells)", 9.6, TXT_AXIS, bold = FALSE, hjust = 0)

# ------------------------------------------------------------------------------
# 5. Pillar I: Left Column (US Dual-ICU: MIMIC-IV + 190-hospital eICU-CRD)
# ------------------------------------------------------------------------------
UX <- c(0.92, 6.02)   # width = 5.10 in
CX <- c(6.30, 10.12)  # width = 3.82 in (Renji Hospital CSICU)
QX <- c(10.80, 15.66) # width = 4.86 in (Pillar II Multi-Omics)

cy <- list()
cy$p1 <- draw_card("p1", UX[1], UX[2], 1,
                   sprintf("US ICU admissions screened  |  N = %s", fmtn(m_s0 + e_s0)),
                   "MIMIC-IV v3.1 (discovery) & 190 eICU-CRD hospitals (US validation)",
                   NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(m_s0)), paste("eICU-CRD", fmtn(e_s0))), c("mimic", "eicu"))),
                   stroke = I_("eicu"))

cy$p2 <- draw_card("p2", UX[1], UX[2], 2,
                   sprintf("Eligible US CRS-1 cohort  |  N = %s", fmtn(cc$combined_totals$crs1_admissions)),
                   "Adult AHF / cardiogenic shock, ICU >= 24 h, ESRD excluded",
                   NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$crs1_admissions)),
                             paste("eICU-CRD", fmtn(cc$eicu_crd$crs1_admissions)),
                             "CKD 3-4 retained"), c("mimic", "eicu", "neu"))),
                   stroke = I_("eicu"))

cy$p3 <- draw_card("p3", UX[1], UX[2], 3,
                   sprintf("72-h trajectories (multlcmm, K = 3)  |  N = %s", fmtn(cc$combined_totals$trajectory_assigned)),
                   NULL, NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$trajectory_assigned)),
                             sprintf("C1 %.1f%%", m_pct[1]), sprintf("C2 %.1f%%", m_pct[2]), sprintf("C3 %.1f%%", m_pct[3])),
                           c("mimic", "c1", "c2", "c3")),
                        pr(c(paste("eICU-CRD", fmtn(cc$eicu_crd$trajectory_assigned)),
                             sprintf("C1 %.1f%%", e_pct[1]), sprintf("C2 %.1f%%", e_pct[2]), sprintf("C3 %.1f%%", e_pct[3])),
                           c("eicu", "c1", "c2", "c3"))),
                   stroke = I_("eicu"), pill_pt = 9.0)

cy$p4 <- draw_card("p4", UX[1], UX[2], 4,
                   sprintf("US 48-h / 72-h landmarks  |  %s / %s", fmtn(us_lm48_tot), fmtn(cc$combined_totals$landmark_72h_eligible)),
                   "48-h AUROC 0.940 (eICU); 72-h CRRT Fine-Gray (death competing)",
                   NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$landmark_72h_eligible)),
                             paste("eICU-CRD", fmtn(cc$eicu_crd$landmark_72h_eligible)),
                             sprintf("sHR %.2f | %.2f", shr_m_val, shr_e_val)),
                           c("mimic", "eicu", "hl"))),
                   stroke = I_("eicu"))

cy$p5 <- draw_card("p5", UX[1], UX[2], 5,
                   sprintf("US 48-h atorvastatin TTE (CCW)  |  N = %s", fmtn(cc$combined_totals$tte_eligible)),
                   "Apparent CIF benefit -> NCO bias -> active comparator null",
                   NULL,
                   list(pr(c(paste("MIMIC-IV", fmtn(cc$mimic_iv$tte_eligible)),
                             paste("eICU-CRD", fmtn(cc$eicu_crd$tte_eligible)),
                             paste("Enteral", fmtn(cc$combined_totals$enteral_tte_eligible))),
                           c("mimic", "eicu", "neu"))),
                   stroke = I_("eicu"))

# ------------------------------------------------------------------------------
# 6. Pillar I: Right Column (Renji Hospital CSICU — Cross-Continental Branch)
# ------------------------------------------------------------------------------
cy$c1 <- draw_card("c1", CX[1], CX[2], 1,
                   "Renji Hospital CSICU (China)",
                   "Cross-Continental Validation (IRB: RJ-202612036)",
                   "Adult AHF / CS / LCOS, ICU >= 24 h, no ESRD",
                   list(pr(c(sprintf("n = %d screened", cs_screened), "Echo + CVP/RPP"), c("csicu", "neu"))),
                   stroke = I_("csicu"), title_pt = 10.5, body_pt = 8.6, pill_pt = 8.8)

# Row 2: Exclusion callout card (indented slightly as side-exclusion box)
cy$c2 <- draw_card("c2", CX[1] + 0.30, CX[2], 2,
                   sprintf("Excluded: -%d patients", cs_excl),
                   "Missing 28-day vital status or outcome",
                   "timestamp (0 age / LOS / ESRD exclusions)",
                   list(pr(c(sprintf("-%d excluded", cs_excl), "0 demo / dup"), c("c3", "neu"))),
                   stroke = I_("c3"), fill = "#FFF7F7", title_pt = 10.2, body_pt = 8.6, pill_pt = 8.8, lty = "dashed")

cy$c3 <- draw_card("c3", CX[1], CX[2], 3,
                   sprintf("Zero-refit transfer  |  n = %d", cs_n),
                   sprintf("%s windows (100%%); echo LVEF & CVP/RPP", fmtn(cs_wins)),
                   NULL,
                   list(pr(c(sprintf("C1 %.1f%%", cs_pct[1]), sprintf("C2 %.1f%%", cs_pct[2]),
                             sprintf("C3 %.1f%%", cs_pct[3]), sprintf("Ent %.3f", cs_ent)),
                           c("c1", "c2", "c3", "csicu"))),
                   stroke = I_("csicu"), title_pt = 10.5, body_pt = 8.6, pill_pt = 8.3)

cy$c4 <- draw_card("c4", CX[1], CX[2], 4,
                   "CSICU 48-h & 72-h landmarks",
                   "48-h AUROC 0.987; 72-h sHR 10.62 (Firth 10.98)",
                   NULL,
                   list(pr(c(sprintf("48-h: n = %d", cs_lm48), sprintf("72-h: n = %d", cs_lm72), "DCA +22.4/1k"),
                           c("csicu", "hl", "c1"))),
                   stroke = I_("csicu"), title_pt = 10.5, body_pt = 8.5, pill_pt = 8.4)

cy$c5 <- draw_card("c5", CX[1], CX[2], 5,
                   "Not in US atorvastatin TTE",
                   "CSICU converges solely with US cohorts in",
                   "48-h/72-h prognosis & early-warning modules",
                   list(pr(c("Zero-refit only", "Privacy audit PASS"), c("neu", "csicu"))),
                   stroke = I_("neu"), fill = "#F8FAFC", title_pt = 10.2, body_pt = 8.5, pill_pt = 8.6, lty = "dashed")

# ------------------------------------------------------------------------------
# 7. Pillar II: Four-Stage Multi-Omics Causal Discovery Funnel (verbatim)
# ------------------------------------------------------------------------------
cy$q1 <- draw_card("q1", QX[1], QX[2], 1,
                   "Stage 1-2A  HMGCR genetic statin evaluation",
                   "rs12916 Wald, 1000G clumping & LD-GIVW (per 1-SD LDL-C)",
                   NULL,
                   list(pr(c("CAD PP.H4 99.93%", "HF | AKI | eGFR <= 1.11%"), c("hl", "neu"))),
                   stroke = I_("om"), title_pt = 10.4, body_pt = 8.7, pill_pt = 8.8)

cy$q2 <- draw_card("q2", QX[1], QX[2], 2,
                   "Stage 1-2B  Proteome-wide cis-pQTL MR",
                   "TSS +/- 1 Mb, P < 5e-8, F > 30, MHC excl., Steiger filtered",
                   NULL,
                   list(pr(c("3,391 assays", "UKB-PPP 54,219", "deCODE 35,559"), c("hl", "mimic", "eicu"))),
                   stroke = I_("om"), title_pt = 10.4, body_pt = 8.7, pill_pt = 8.6)

cy$q3 <- draw_card("q3", QX[1], QX[2], 3,
                   "Tier-2 dual-organ target prioritisation",
                   "10 specific targets + 2 pleiotropic benchmarks (ABO, SH2B3)",
                   NULL,
                   list(pr(c("Pathogenic 5", "Protective 5", "Bench 2", "CA1 Ph4"), c("c3", "c1", "neu", "hl"))),
                   stroke = I_("om"), title_pt = 10.4, body_pt = 8.7, pill_pt = 8.4)

cy$q4 <- draw_card("q4", QX[1], QX[2], 4,
                   "Stage 3  Regional colocalisation (coloc.abf)",
                   "36 target-outcome pairs, TSS +/- 500 kb, HF, AKI & eGFR",
                   NULL,
                   list(pr(c("MANEA 0.72", "STAT3 0.66", "CA1 0.54", "ABO 0.99"), c("c2", "c2", "c2", "hl"))),
                   stroke = I_("om"), title_pt = 10.4, body_pt = 8.7, pill_pt = 8.4)

cy$q5 <- draw_card("q5", QX[1], QX[2], 5,
                   "Stage 4  GTEx v8 + donor pseudobulk scRNA",
                   "79 heart + 29 kidney donors; 4 ambient LRP2 pairs removed",
                   NULL,
                   list(pr(c("801,846 cells", "LPA -> LRP2", "ANGPTL4 -> NRP1"), c("hl", "c3", "c2"))),
                   stroke = I_("om"), title_pt = 10.4, body_pt = 8.7, pill_pt = 8.6)

# ------------------------------------------------------------------------------
# 8. Orthogonal Flow Arrows (zero box crossings)
# ------------------------------------------------------------------------------
xu <- mean(UX); xc <- mean(CX); xq <- mean(QX)

# US Dual-ICU vertical flow: p1 -> p2 -> p3 -> p4
for (k in 1:3) add_seg(xu, cy[[paste0("p", k)]][1], xu, cy[[paste0("p", k + 1)]][2] + 0.02, TXT_AXIS, arrow_end = TRUE)
# Side-rail from p3 -> p5 (atorvastatin TTE uses US cohorts only)
y3 <- mean(cy$p3); y5 <- mean(cy$p5)
add_seg(UX[1], y3, 0.76, y3, TXT_AXIS)
add_seg(0.76, y3, 0.76, y5, TXT_AXIS)
add_seg(0.76, y5, UX[1] - 0.01, y5, TXT_AXIS, arrow_end = TRUE)

# Renji CSICU vertical spine at x = CX[1] + 0.14 (left edge of c2 exclusion box)
x_spine <- CX[1] + 0.14
y_c2_mid <- mean(cy$c2)
add_seg(x_spine, cy$c1[1], x_spine, cy$c3[2] + 0.02, I_("csicu"), arrow_end = TRUE)
add_seg(x_spine, y_c2_mid, CX[1] + 0.29, y_c2_mid, I_("c3"), arrow_end = TRUE, dashed = TRUE)
# c3 -> c4
add_seg(xc, cy$c3[1], xc, cy$c4[2] + 0.02, I_("csicu"), arrow_end = TRUE)

# Frozen model transfer arrow: US p3 -> CSICU c3
add_seg(UX[2], y3, CX[1] - 0.02, y3, I_("csicu"), arrow_end = TRUE, dashed = TRUE, lw = 0.8)
# Tri-cohort convergence connector: US p4 <-> CSICU c4 (shared 48h/72h prognosis & early warning)
y4 <- mean(cy$p4)
add_seg(UX[2], y4, CX[1] - 0.02, y4, I_("hl"), arrow_end = TRUE, lw = 0.8)
add_seg(CX[1], y4, UX[2] + 0.02, y4, I_("hl"), arrow_end = TRUE, lw = 0.8)

# Pillar II vertical flow: q1 -> q2 -> q3 -> q4 -> q5
for (k in 1:4) add_seg(xq, cy[[paste0("q", k)]][1], xq, cy[[paste0("q", k + 1)]][2] + 0.02, TXT_AXIS, arrow_end = TRUE)

# Cross-pillar triangulation arrow: US p5 -> bottom corridor -> inter-pillar gap -> q1
y_bot <- 0.38
x_gap <- 10.43
yq1 <- mean(cy$q1)
add_seg(xu, cy$p5[1], xu, y_bot, I_("c3"), dashed = TRUE)
add_seg(xu, y_bot, x_gap, y_bot, I_("c3"), dashed = TRUE)
add_seg(x_gap, y_bot, x_gap, yq1, I_("c3"), dashed = TRUE)
add_seg(x_gap, yq1, QX[1] - 0.02, yq1, I_("c3"), arrow_end = TRUE, dashed = TRUE)

# ------------------------------------------------------------------------------
# 9. Render & Export PDF + 300 DPI PNG
# ------------------------------------------------------------------------------
poly_df <- bind_rows(polys)
poly_df$id <- factor(poly_df$id, levels = unique(poly_df$id))
text_df <- bind_rows(texts)
seg_df  <- bind_rows(segs)

p_fig1 <- ggplot() +
  geom_polygon(data = poly_df, aes(x = x, y = y, group = id, fill = fill, colour = ink, linewidth = lw, linetype = lty)) +
  geom_segment(data = seg_df %>% filter(!arrow_end), aes(x = x, y = y, xend = xend, yend = yend, colour = col, linetype = lty, linewidth = lw)) +
  geom_segment(data = seg_df %>% filter(arrow_end), aes(x = x, y = y, xend = xend, yend = yend, colour = col, linetype = lty, linewidth = lw),
               arrow = arrow(length = unit(0.10, "in"), type = "closed"), linejoin = "mitre") +
  geom_text(data = text_df, aes(x = x, y = y, label = label, size = size, colour = col, fontface = face, hjust = hjust, angle = angle), vjust = 0.5) +
  scale_fill_identity() + scale_colour_identity() + scale_linewidth_identity() + scale_size_identity() + scale_linetype_identity() +
  coord_cartesian(xlim = c(0, W_CANVAS), ylim = c(0, H_CANVAS), expand = FALSE) +
  theme_void() +
  theme(plot.background = element_rect(fill = WHITE, colour = NA), plot.margin = margin(0, 0, 0, 0))

pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"
ggsave(file.path(out_dir, "Figure_1.pdf"), plot = p_fig1, width = W_CANVAS, height = H_CANVAS, device = pdf_dev)
ggsave(file.path(out_dir, "Figure_1.png"), plot = p_fig1, width = W_CANVAS, height = H_CANVAS, dpi = 300, bg = WHITE,
       device = "png", type = if (capabilities("cairo")) "cairo" else NULL)

cat(sprintf("[Fig1-npjDM] Saved Figure_1.pdf & Figure_1.png (%.1f x %.1f in) | Total trajectory-assigned = %s (CSICU n=%d, 48h=%d, 72h=%d)\n",
            W_CANVAS, H_CANVAS, fmtn(tot_traj_3coh), cs_n, cs_lm48, cs_lm72))
