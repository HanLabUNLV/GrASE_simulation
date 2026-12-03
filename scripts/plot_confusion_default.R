#!/usr/bin/env Rscript
# Confusion counts of the default calls, full universe, all simulated genes: TP, FN and FP for each
# tool at transcript_strict, transcript_tolerant and gene. One call set per tool, no sweep:
# padj < 0.01 for GrASE (its default call rule), DEXSeq and rMATS; posterior probability >= 0.95
# for MAJIQ.
#
# Reads the default-call tables:
#   results/eval_metricfair/transcript_level_table.txt  TP, FP_strict, FP_tolerant (benchmark_tables.R)
#   results/eval_metricfair/transcript_level_metrics.txt  n_manip_tx, the positives (transcript_level_metrics.R)
#   results/eval_metricfair/gene_level_table.full.txt    category ALL: TP, FP, FN (gene_level_table.py)
# FN at the transcript levels is n_manip_tx - TP.
#
# Usage: Rscript scripts/plot_confusion_default.R
# Out:   plots/confusion_full.pdf
B <- "/mnt/data1/home/mirahan/GrASE_simulation"
E <- file.path(B, "results/eval_metricfair")
rd <- function(f) read.table(file.path(E, f), header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                             check.names = FALSE, quote = "")
tx <- rd("transcript_level_table.txt")
npos_tx <- unique(rd("transcript_level_metrics.txt")[, c("category", "n_manip_tx")])
npos_tx <- as.integer(npos_tx$n_manip_tx[npos_tx$category == "ALL"])
stopifnot(length(npos_tx) == 1)
ge <- rd("gene_level_table.full.txt"); ge <- ge[ge$category == "ALL", ]

## label in the figure, row in the transcript table, row in the gene table
TOOLS <- data.frame(
  lab  = c("GrASE (default)", "DEXSeq", "MAJIQ_C0.10", "MAJIQ_C0.20", "rMATS", "rMATS_dpsi0.1", "rMATS_dpsi0.2"),
  tx   = c("GrASE (default)", "DEXSeq", "MAJIQ_C0.10", "MAJIQ_C0.20", "rMATS", "rMATS_dpsi0.1", "rMATS_dpsi0.2"),
  gene = c("GrASE_merged_default", "DEXSeq", "MAJIQ_C0.10", "MAJIQ_C0.20", "rMATS", "rMATS_dpsi0.1", "rMATS_dpsi0.2"),
  stringsAsFactors = FALSE)
stopifnot(all(TOOLS$tx %in% tx$tool), all(TOOLS$gene %in% ge$tool))
t_ <- tx[match(TOOLS$tx, tx$tool), ]; g_ <- ge[match(TOOLS$gene, ge$tool), ]
M <- list(
  transcript_strict   = rbind(TP = t_$TP, FN = npos_tx - t_$TP, FP = t_$FP_strict),
  transcript_tolerant = rbind(TP = t_$TP, FN = npos_tx - t_$TP, FP = t_$FP_tolerant),
  gene                = rbind(TP = g_$TP, FN = g_$FN, FP = g_$FP))

BARCOL <- c(TP = "#1d9e75", FN = "#888780", FP = "#e24b4a")
pdf(file.path(B, "plots/confusion_full.pdf"), width = 11, height = 3.4)
layout(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), heights = c(1, 0.12))
par(mar = c(4, 8.5, 3, 3.2))
for (lv in names(M)) {
  m <- M[[lv]]; colnames(m) <- TOOLS$lab
  m <- m[, rev(seq_len(ncol(m))), drop = FALSE]                     # first tool at the top
  bp <- barplot(m, horiz = TRUE, las = 1, col = BARCOL, border = "white", cex.names = 0.8,
                xlab = "count", main = lv, xlim = c(0, max(colSums(m)) * 1.18))
  text(colSums(m), bp, labels = format(colSums(m), big.mark = ","), pos = 4, cex = 0.7, xpd = NA)
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", legend = c("TP", "FN", "FP"), fill = BARCOL, border = NA, ncol = 3, bty = "n", cex = 0.9)
invisible(dev.off())
cat("wrote plots/confusion_full.pdf\n")
for (lv in names(M)) cat(lv, ":", paste(sprintf("%s TP %d FP %d", TOOLS$lab, M[[lv]]["TP", ], M[[lv]]["FP", ]), collapse = "; "), "\n")
