#!/usr/bin/env Rscript
# Supplementary performance figure, in the style of the main Figure 3 (MAIN_TOOLS, COL_MAIN,
# plab_main from plot_palette.R), read from the table the PR sweep writes.
# The confusion counts of the default calls are drawn by plot_confusion_default.R.
#
#   plots/perf_restricted.pdf  restricted universe, where each tool is scored only over the
#                              units it could test: a) precision against recall at
#                              transcript_strict, transcript_tolerant and gene; b) partial ROC at
#                              transcript_tolerant and gene. Same sweeps as the main figure:
#                              padj from 0.001, MAJIQ over its posterior probability grid.
#
# Nothing is recomputed. Regenerate the table first with
#   STRANDED=1 Rscript scripts/pr_curves_three_levels_gtrule.R
# if the results have changed.
#
# Usage: Rscript scripts/plot_supp_performance.R
B <- "/mnt/data1/home/mirahan/GrASE_simulation"
source(file.path(B, "scripts/plot_palette.R"))
tab <- read.table(file.path(B, "results/eval_metricfair/pr_three_levels.GT_rule.txt"),
                  header = TRUE, sep = "\t", stringsAsFactors = FALSE)
TOOLS <- MAIN_TOOLS; COLS <- COL_MAIN; LAB <- plab_main
## the main sweep's curve trim: padj from 0.001, MAJIQ keeps its whole probability grid
trim <- function(d) d[!grepl("^MAJIQ", d$tool) & d$thr >= 0.001 | grepl("^MAJIQ", d$tool), ]
sel <- function(lv, U) {
  d <- tab[tab$level == lv & tab$universe == U & tab$category == "ALL" & tab$tool %in% TOOLS, ]
  d <- trim(d); d$TPR <- d$TP / d$n_pos; d$FPR <- d$FP / d$n_neg; d }
curves <- function(d, x, y) for (t in on_top(intersect(TOOLS, d$tool))) {
  z <- d[d$tool == t, ]; z <- z[order(z[[x]]), ]
  lines(z[[x]], z[[y]], col = COLS[t], lwd = 2); points(z[[x]], z[[y]], col = COLS[t], pch = 16, cex = 0.8) }
tag <- function(s) mtext(s, side = 3, line = 1.6, at = grconvertX(0.02, "nfc", "user"), adj = 0, font = 2, cex = 1.1)

## --- restricted universe: PR (a) and partial ROC (b) -------------------------
pdf(file.path(B, "plots/perf_restricted.pdf"), width = 11, height = 8.4)
layout(matrix(c(1, 1, 2, 2, 3, 3,
                4, 4, 4, 5, 5, 5,
                6, 6, 6, 6, 6, 6), 3, byrow = TRUE), heights = c(1, 1, 0.22))
par(mar = c(4.2, 4.4, 3, 1))
for (i in 1:3) {
  lv <- c("transcript_strict", "transcript_tolerant", "gene")[i]
  d <- sel(lv, "restricted")
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "Recall", ylab = "Precision", main = lv, las = 1)
  abline(0, 1, col = "grey80", lty = 3)
  curves(d, "recall", "precision")
  if (i == 1) tag("a.")
}
for (i in 1:2) {
  lv <- c("transcript_tolerant", "gene")[i]
  d <- sel(lv, "restricted")
  plot(NA, xlim = c(0, max(d$FPR) * 1.06), ylim = c(0, max(d$TPR) * 1.08), xaxs = "i", yaxs = "i",
       xlab = "FPR", ylab = "TPR", main = lv, las = 1)
  grid(col = "grey92", lty = 1)
  curves(d, "FPR", "TPR")
  if (i == 1) tag("b.")
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", legend = LAB(TOOLS), col = COLS[TOOLS], lwd = 2, pch = 16, ncol = 6, bty = "n",
       cex = 0.9, x.intersp = 0.6, text.width = 1.08 * max(strwidth(LAB(TOOLS), cex = 0.9)))
invisible(dev.off())
cat("wrote plots/perf_restricted.pdf\n")
