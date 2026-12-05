## =============================================================================
## Manuscript figures 1-5  (total bilirubin / blood-culture / hepatocyte modules)
##   usage: Rscript 20261205_figures_cca.R <figdata_dir> <out_dir>
##
##   Reproduces the five figures of the submitted manuscript:
##     fig1() -> Figure1_study_design.pdf         (manuscript Fig. 1, study design)
##     fig2() -> Figure2_bilirubin.pdf            (manuscript Fig. 2, panels a and b)
##     fig3() -> Figure3_erythrocyte_indices.pdf  (manuscript Fig. 3, panels a and b)
##     fig4() -> Figure4_hepatocyte_systems.pdf   (manuscript Fig. 4, heatmap)
##     fig5() -> Figure5_two_arm_model.pdf        (manuscript Fig. 5, two-arm model)
##
##   Inputs: the six plotting-input CSV in <figdata_dir> (pass 05_Figures_Docs).
##     fig2A_bilirubin_mimic3_ascii.csv, fig2B_strat_points_ascii.csv,
##     fig2B_strat_summary_ascii.csv, fig3A_iron_forest_ascii.csv,
##     fig3B_iron_dose_ascii.csv, fig5_hepatocyte_ascii.csv
##   Both directories must be ASCII-only paths: R on Windows cannot resolve
##   non-ASCII paths in ggsave()/read.csv() under a C locale.
##
##   Relationship to 20261009_manuscript_figures.R: that script belongs to the
##   earlier submission round and its fig1() draws the three-layer triangulation
##   schematic (clinical + genetic + transcriptomic), which the present manuscript
##   no longer contains. Every figure for the current manuscript is produced here.
##
##   Figure geometry is fixed at 17 cm width and the thinnest stroke is 0.48 mm
##   (1.02 pt). Label sizes run from about 5.7 pt for the in-panel "n=" annotations
##   to 9 pt for panel titles; check them against the target journal's minimum type
##   size before resubmitting at a different figure width.
## =============================================================================
suppressMessages({library(ggplot2); library(dplyr); library(patchwork); library(scales)})

args <- commandArgs(trailingOnly = TRUE)
DIR <- args[1]; OUT <- args[2]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
G <- function(f) read.csv(file.path(DIR, f), stringsAsFactors = FALSE,
                          fileEncoding = "UTF-8-BOM", check.names = FALSE)

LW <- 0.48   # mm -> 1.02 pt, minimum visible line width

th <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA),
        line = element_line(linewidth = LW),
        panel.grid.major = element_line(linewidth = LW),
        panel.border = element_rect(colour = "grey20", fill = NA, linewidth = LW),
        axis.ticks = element_line(linewidth = LW),
        axis.line = element_line(linewidth = LW),
        legend.ticks = element_line(colour = "white", linewidth = LW),
        strip.background = element_rect(fill = "grey94", colour = NA, linewidth = LW),
        strip.text = element_text(face = "bold", size = 8),
        legend.key.size = unit(0.35, "cm"),
        plot.tag = element_text(face = "bold", size = 11),
        plot.title = element_text(size = 9, face = "bold"))
th_void <- th + theme(axis.title = element_blank(), axis.text = element_blank(),
                      axis.ticks = element_blank(), axis.line = element_blank(),
                      panel.grid.major = element_blank(),
                      panel.grid.minor = element_blank(),
                      panel.border = element_blank())

save_fig <- function(p, name, w = 17, h) {
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, units = "cm", device = cairo_pdf)
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, units = "cm", dpi = 300)
  tiff(file.path(OUT, paste0(name, ".tif")), width = w, height = h, units = "cm", res = 600,
       compression = "lzw", type = "cairo"); print(p); dev.off()
  cat(sprintf("  saved %-32s %.0f x %.0f cm\n", name, w, h))
}

## ------------------------------------------------------------------ Figure 1
fig1 <- function() {
  LSUB <- 1.464
  sub_lines <- function(xc, yc, sub, parse = NULL, size = 2.30, colour = "grey20") {
    v <- strsplit(sub, "\n", fixed = TRUE)[[1]]
    n <- length(v); if (is.null(parse)) parse <- rep(FALSE, n)
    off <- (n - 1)/2
    lapply(seq_len(n), function(k)
      annotate("text", x = xc, y = yc + (off - (k - 1)) * LSUB,
               label = v[k], size = size, colour = colour, parse = parse[k]))
  }
  box <- function(x, y, w, h, lab, sub, fill, sub_parse = NULL) c(list(
    annotate("rect", xmin = x, xmax = x + w, ymin = y, ymax = y + h, fill = fill, colour = "grey35", linewidth = LW),
    annotate("text", x = x + w/2, y = y + h*0.70, label = lab, size = 2.9, fontface = "bold")),
    sub_lines(x + w/2, y + h*0.30, sub, sub_parse))
  ar <- function(x, y0, y1) annotate("segment", x = x, y = y0, xend = x, yend = y1,
                                     arrow = arrow(length = unit(0.12, "cm")), linewidth = LW, colour = "grey45")
  p <- ggplot() + xlim(0, 100) + ylim(0, 64) +
    annotate("text", x = 50, y = 62, size = 3.4, fontface = "bold",
             label = "Two neonatal cohorts and one hepatocyte module") +
    box(1.5, 46, 21.5, 12, "Cohort 1", "MIMIC-IV v1.0\n17,244 NICU / SCN\nadmissions\n1582 paired episodes", "#D6E4F0") +
    box(25.5, 46, 21.5, 12, "Cohort 2", "MIMIC-III v1.4\n7940 NICU\nadmissions\n8255 culture episodes", "#D6E4F0") +
    box(49.5, 46, 21.5, 12, "Stratum of interest", "Coagulase-negative\nstaphylococci as the sole\nisolate", "#F5EBDC") +
    box(73.5, 46, 25, 12, "Hepatocyte module", "6 human hepatocyte systems (GEO)\nIL-6 / LPS / BMAL1 knockdown\n93 genes, 5 datasets", "#DCEBDC") +
    ar(12.25, 45.7, 40) + ar(36.25, 45.7, 40) + ar(60.25, 45.7, 40) + ar(86, 45.7, 40) +
    box(1.5, 28, 22, 11.5, "1. Direction", "In paired episodes, does a\npositive culture accompany a\nfall in total bilirubin?", "#F4F8FC") +
    box(26, 28, 22, 11.5, "2. Robustness", "Does the fall survive adjustment\nfor phototherapy, transfusion\nand interval length?", "#F4F8FC") +
    box(50.5, 28, 22, 11.5, "3. Specificity", "Is the fall confined to\ndefinite pathogens, i.e.\nspecific to infection?", "#F4F8FC") +
    box(75.5, 28, 23, 11.5, "4. Mechanism", "Does IL-6 suppress hepatic\nUGT1A1 in vitro (which would\nraise, not lower, bilirubin)?", "#F6FAF6") +
    annotate("text", x = 50, y = 22.5, size = 3.05, fontface = "bold", label = "Two opposing arms of one pathway") +
    annotate("text", x = 50, y = 18.4, size = 2.45, label = "IL-6 up  ->  hepatic UGT1A1 down   (would raise bilirubin)") +
    annotate("text", x = 50, y = 14.9, size = 2.45, label = "IL-6 up  ->  hepcidin (HAMP) up  ->  iron restriction  ->  less erythropoietic haem turnover   (would lower bilirubin)") +
    annotate("text", x = 50, y = 10.1, size = 3.0, fontface = "bold", colour = "#8C1D18",
             label = "bold('Net effect ')*bolditalic('in vivo')*bold(': the erythropoietic arm predominates  ->  bilirubin falls')", parse = TRUE) +
    annotate("rect", xmin = 3, xmax = 97, ymin = 1.6, ymax = 6.6, fill = "#F2F2F2", colour = "grey55", linewidth = LW) +
    annotate("text", x = 50, y = 4.1, size = 2.3, colour = "grey25",
             label = "Prespecified in both cohorts: phototherapy  \u00b7  red-cell transfusion  \u00b7  CoNS-only cultures as an intermediate-probability stratum") +
    theme_void() + th_void
  save_fig(p, "Figure1_study_design", 17, 16)
}

## ------------------------------------------------------------------ Figure 2
fig2 <- function() {
  ## panel a: forest plot, eight prespecified contrasts (MIMIC-III)
  a <- G("fig2A_bilirubin_mimic3_ascii.csv")
  lev <- c("CoNS only vs negative", "Unadjusted", "No phototherapy in window",
           "+ phototherapy in window", "+ interval and baseline value", "Definite pathogen vs negative")
  a$lab <- factor(a$label_en, levels = lev[lev %in% a$label_en])
  pA <- ggplot(a, aes(x = b, y = lab)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = LW) +
    geom_pointrange(aes(xmin = lo, xmax = hi), linewidth = LW, size = 0.28, colour = "#2166AC") +
    geom_text(aes(x = -Inf, label = sprintf("n=%d (%d pos.)", n, ncase)), hjust = -0.04, size = 2.05, colour = "grey30") +
    labs(x = "Change in total bilirubin, mg/dL (positive minus negative culture, 72 h)", y = NULL, tag = "a",
         title = "MIMIC-III: within-subject change in bilirubin around each blood culture") +
    coord_cartesian(xlim = c(-4.50, 0.45)) + th

  ## panel b: MIMIC-IV, stratified by baseline bilirubin tertile
  pts <- G("fig2B_strat_points_ascii.csv")
  sm  <- G("fig2B_strat_summary_ascii.csv")
  ord <- c("Low (0.2-3.6)", "Middle (3.7-7.9)", "High (8.0-28.4)")
  pts$stratum <- factor(ord[match(pts$tert, c("T1","T2","T3"))], levels = ord)
  sm$stratum  <- factor(sm$stratum_en, levels = ord)
  stopifnot(!any(is.na(pts$stratum)), !any(is.na(sm$stratum)))
  pts$group <- factor(pts$group, levels = c("Culture-negative", "Culture-positive"))
  sm$group  <- factor(sm$group,  levels = c("Culture-negative", "Culture-positive"))
  pB <- ggplot() +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55", linewidth = LW) +
    geom_point(data = pts, aes(x = stratum, y = delta, colour = group),
               position = position_jitterdodge(jitter.width = 0.28, dodge.width = 0.60, seed = 11),
               size = 0.40, alpha = 0.17, stroke = 0, show.legend = TRUE) +
    geom_pointrange(data = sm, aes(x = stratum, y = mean, ymin = lo, ymax = hi, colour = group),
                    position = position_dodge(width = 0.60), linewidth = LW*2.2,
                    shape = 15, size = 0.62, show.legend = FALSE) +
    scale_colour_manual(values = c("Culture-negative" = "#4D4D4D", "Culture-positive" = "#B2182B"), name = NULL) +
    coord_cartesian(ylim = c(-10, 5)) +
    labs(x = "Baseline total bilirubin before the culture (mg/dL)", y = "Within-subject change (mg/dL)",
         tag = "b",
         title = "MIMIC-IV: within-subject change by baseline-bilirubin tertile\n(adjusted -0.40 mg/dL, 95% CI -0.72 to -0.08)") +
    th + theme(legend.position = c(0.22, 0.90),
               legend.background = element_rect(fill = "white", colour = NA),
               legend.key.size = unit(0.30, "cm"))
  save_fig(pA / pB + plot_layout(heights = c(1, 1.12)), "Figure2_bilirubin", 17, 13.5)
}

## ------------------------------------------------------------------ Figure 3 (erythrocyte indices)
fig3 <- function() {
  x <- G("fig3A_iron_forest_ascii.csv")
  x <- x[!is.na(x$model_en) & !is.na(x$exposure_en), ]
  x <- x[x$exposure_en != "CoNS only", ]   # panel a shows two exposure definitions only
  ## fig3A_iron_forest_ascii.csv is written by the table builder, which labels the four
  ## models "Main (all)" / "(1) adjusted for transfusion" / "(2) never transfused only" /
  ## "(3) pre-transfusion measurements only". Earlier copies of the CSV carried the
  ## shorter labels used below. Both spellings are mapped onto one vocabulary so that
  ## the figure does not silently lose rows (they would become NA) if either copy is used.
  map_model <- c("Main (all)" = "Main analysis",
                 "Main analysis" = "Main analysis",
                 "(1) adjusted for transfusion" = "+ adjusted for transfusion",
                 "+ adjusted for transfusion" = "+ adjusted for transfusion",
                 "(2) never transfused only" = "Never transfused only",
                 "Never transfused only" = "Never transfused only",
                 "(3) pre-transfusion measurements only" = "Pre-transfusion only",
                 "Pre-transfusion only" = "Pre-transfusion only")
  x$model_en <- ifelse(x$model_en %in% names(map_model), map_model[x$model_en], x$model_en)
  stopifnot(all(x$model_en %in% names(map_model)))
  x$model_en <- unname(map_model[x$model_en])
  x$outcome_base <- factor(x$outcome_base, levels = c("MCV", "MCH", "RDW", "HCT"))
  x$lab <- paste0(x$model_en, "   [", x$exposure_en, "]")
  ord <- c("Pre-transfusion only   [Definite pathogen]", "Never transfused only   [Definite pathogen]",
           "+ adjusted for transfusion   [Definite pathogen]", "Main analysis   [Definite pathogen]",
           "Pre-transfusion only   [Any positive culture]", "Never transfused only   [Any positive culture]",
           "+ adjusted for transfusion   [Any positive culture]", "Main analysis   [Any positive culture]")
  pA <- ggplot(x, aes(x = b, y = factor(lab, levels = ord))) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = LW) +
    geom_pointrange(aes(xmin = lo, xmax = hi, colour = exposure_en), linewidth = LW, size = 0.3) +
    scale_colour_manual(values = c("Definite pathogen" = "#B2182B", "Any positive culture" = "#4393C3"), name = NULL) +
    facet_wrap(~outcome_base, scales = "free_x", nrow = 2) +
    labs(x = "Adjusted difference (original units)", y = NULL, tag = "a",
         title = "MIMIC-III: erythrocyte indices by culture status,\nwith the three prespecified analyses for transfusion") +
    th + theme(legend.position = "top")
  d <- G("fig3B_iron_dose_ascii.csv")
  d$outcome <- factor(toupper(d$outcome), levels = c("MCV", "MCH", "RDW", "HCT"))
  d$lab <- ifelse(d$n_pos == 0, "0", ifelse(d$n_pos == 1, "1", "2+"))
  pB <- ggplot(d, aes(x = factor(lab, levels = c("0", "1", "2+")), y = mean, group = outcome)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, linewidth = LW, colour = "#B2182B") +
    geom_line(linewidth = LW, colour = "#B2182B") + geom_point(size = 1.2, colour = "#B2182B", stroke = 0.85) +
    geom_text(aes(label = paste0("n=", n)), vjust = -1.6, size = 2.0, colour = "grey30") +
    facet_wrap(~outcome, scales = "free_y", nrow = 1) +
    labs(x = "Number of positive blood cultures", y = "Mean value (95% CI)", tag = "b",
         title = "Monotonic dose-response across the number of positive cultures") + th
  save_fig(pA / pB + plot_layout(heights = c(1.35, 1)), "Figure3_erythrocyte_indices", 17, 19)
}

## ------------------------------------------------------------------ Figure 4 (hepatocyte heatmap)
fig4 <- function() {
  d <- G("fig5_hepatocyte_ascii.csv")
  keep <- c("UGT1A1", "UGT1A6", "UGT1A9", "HAMP", "CYP3A4", "CYP1A2", "ALB", "NR1D1", "CRP", "SOCS3")
  d <- d[d$gene %in% keep, ]
  d$gene <- factor(d$gene, levels = rev(keep))
  ord <- c("GSE202045\nPrimary hepatocytes\nIL-6", "GSE202045\nHepG2\nIL-6",
           "GSE230325\ndHepaRG\nLPS", "GSE218243\nPrimary hepatocytes\nBMAL1 knockdown",
           "GSE275342\nHep3B\nIL-6", "GSE275342\nHuh7\nIL-6")
  d$dataset_en <- factor(d$dataset_en, levels = ord[ord %in% d$dataset_en])
  p <- ggplot(d, aes(x = dataset_en, y = gene)) +
    geom_tile(aes(fill = log2FC), colour = "white", linewidth = LW) +
    geom_text(aes(label = sprintf("%+.2f", log2FC), colour = abs(log2FC) > 3.2), size = 2.0) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey15"), guide = "none") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-3.2, 3.2), oob = squish, name = "log2FC") +
    labs(x = NULL, y = NULL,
         title = "Direction of UGT1A1, HAMP and reference genes across independent human hepatocyte systems") +
    th + theme(axis.text.x = element_text(size = 6.6))
  save_fig(p, "Figure4_hepatocyte_systems", 17, 10)
}

## ------------------------------------------------------------------ Figure 5 (two-arm model)
fig5 <- function() {
  p <- ggplot() + xlim(0, 100) + ylim(0, 60) +
    annotate("text", x = 50, y = 58, size = 3.4, fontface = "bold", label = "Proposed two-arm model of IL-6 effects on bilirubin") +
    annotate("rect", xmin = 35, xmax = 65, ymin = 49, ymax = 53.5, fill = "#F0F0F0", colour = "grey40", linewidth = LW) +
    annotate("text", x = 50, y = 51.2, size = 2.9, fontface = "bold", label = "IL-6 signalling") +
    annotate("segment", x = 35, y = 51.2, xend = 20, yend = 42, arrow = arrow(length = unit(0.13, "cm")), linewidth = LW, colour = "#2166AC") +
    annotate("rect", xmin = 2, xmax = 31, ymin = 33.5, ymax = 42, fill = "#E8F0F8", colour = "#2166AC", linewidth = LW) +
    annotate("text", x = 16.5, y = 39.9, size = 2.6, fontface = "bold", colour = "#10467F", parse = TRUE, label = "bold('Hepatic arm (')*bolditalic('in vitro')*bold(')')") +
    annotate("text", x = 16.5, y = 36.3, size = 2.3, colour = "grey20", label = "UGT1A1 down (-1.54 to -0.09 in\n5 of 6 systems; absent in Hep3B)") +
    annotate("segment", x = 16.5, y = 33.2, xend = 16.5, yend = 27.5, arrow = arrow(length = unit(0.13, "cm")), linewidth = LW, colour = "#2166AC") +
    annotate("rect", xmin = 2, xmax = 31, ymin = 19.5, ymax = 27.5, fill = "#F7FAFD", colour = "#2166AC", linewidth = LW) +
    annotate("text", x = 16.5, y = 25.4, size = 2.6, fontface = "bold", colour = "#10467F", label = "Would predict bilirubin UP") +
    annotate("text", x = 16.5, y = 22.0, size = 2.2, colour = "grey30", parse = TRUE, label = "'Not observed '*italic('in vivo')") +
    annotate("segment", x = 65, y = 51.2, xend = 80, yend = 42, arrow = arrow(length = unit(0.13, "cm")), linewidth = LW, colour = "#B2182B") +
    annotate("rect", xmin = 69, xmax = 98, ymin = 33.5, ymax = 42, fill = "#FBE9EA", colour = "#B2182B", linewidth = LW) +
    annotate("text", x = 83.5, y = 39.9, size = 2.6, fontface = "bold", colour = "#8C1D18", parse = TRUE, label = "bold('Systemic arm (')*bolditalic('in vivo')*bold(')')") +
    annotate("text", x = 83.5, y = 36.3, size = 2.3, colour = "grey20", label = "HAMP up -> iron restriction ->\nMCV/MCH down, RDW up") +
    annotate("segment", x = 83.5, y = 33.2, xend = 83.5, yend = 27.5, arrow = arrow(length = unit(0.13, "cm")), linewidth = LW, colour = "#B2182B") +
    annotate("rect", xmin = 69, xmax = 98, ymin = 19.5, ymax = 27.5, fill = "#FDF5F5", colour = "#B2182B", linewidth = LW) +
    annotate("text", x = 83.5, y = 25.4, size = 2.6, fontface = "bold", colour = "#8C1D18", label = "Observed: bilirubin DOWN") +
    annotate("text", x = 83.5, y = 22.0, size = 2.2, colour = "grey30", label = "MIMIC-IV -0.355 log units;\nMIMIC-III -1.07 mg/dL") +
    annotate("text", x = 50, y = 14.2, size = 2.5, fontface = "bold", label = "Supporting evidence") +
    annotate("text", x = 50, y = 10.6, size = 2.25, colour = "grey20", label = "Clinical: culture-proven infection -> lower bilirubin (MIMIC-IV and MIMIC-III) and lower MCV/MCH, robust to transfusion adjustment") +
    annotate("text", x = 50, y = 6.6, size = 2.25, colour = "grey20", label = "Transcriptomic: IL-6 suppresses UGT1A1 in primary human hepatocytes and dHepaRG (the hepatic arm, opposite direction)") +
    theme_void() + th_void
  save_fig(p, "Figure5_two_arm_model", 17, 16)
}

cat("Figures -> ", OUT, "\n", sep = "")
fig1(); fig2(); fig3(); fig4(); fig5()
cat("done\n")
