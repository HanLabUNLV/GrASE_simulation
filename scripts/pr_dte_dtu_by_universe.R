#!/usr/bin/env Rscript
#
# PR curves laid out as DTE and DTU ROWS, one figure per universe.
#
# The sweep's own figures (plots/pr_three_levels.GT_rule_{DTE,DTU}.png) put the
# two universes in rows and split the categories across separate FILES, which
# makes the DTE-vs-DTU contrast -- the comparison the results text actually
# makes -- impossible to see without flipping between images. This transposes
# that: rows are DTE and DTU, columns are the four evaluation levels, and the
# universe becomes the file split.
#
# Reads the table the sweep already wrote, so it does NOT recompute anything
# and cannot drift from the published numbers. Regenerate the table first with
#   STRANDED=1 Rscript scripts/pr_curves_three_levels_gtrule.R
# if the underlying results have changed.
#
# Usage: Rscript scripts/pr_dte_dtu_by_universe.R
BASE <- "/mnt/data1/home/mirahan/GrASE_simulation"
TAB  <- file.path(BASE, "results/eval_metricfair/pr_three_levels.GT_rule.txt")
stopifnot(file.exists(TAB))
tab <- read.table(TAB, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

LEVELS <- c("unit","transcript_strict","transcript_tolerant","gene")

## Styling from plot_palette.R, the same as the main figures (pr_curves_three_levels_gtrule.R):
## the main copy draws MAIN_TOOLS (the |effect_size| sweep, default on top) in COL_MAIN with plab_main();
## the .supp copy adds the nested BH and delta_pi curves, in COL with plab().
source(file.path(BASE, "scripts/plot_palette.R"))       # COL, COL_MAIN, MAIN_TOOLS, plab, plab_main, on_top
SUPP_TOOLS <- setdiff(names(COL), c("GrASE", "GrASE_dpi0.1", "GrASE_dpi0.2",
                                    "GrASE_internal", "GrASE_merged_internal"))
SETS <- list(main = list(tools = MAIN_TOOLS, col = COL_MAIN, lab = plab_main, suf = ""),
             supp = list(tools = SUPP_TOOLS, col = COL, lab = plab, suf = ".supp"))
LVLAB <- c(unit = "Unit", transcript_strict = "transcript_strict",
           transcript_tolerant = "transcript_tolerant", gene = "Gene")

## Two figure families in the same style: the DTE/DTU contrast as two rows,
## and ALL on its own as a single row. Same columns, same colours, same axes.
FAMS <- list(list(tag = "pr_dte_dtu", cats = c("DTE", "DTU")),
             list(tag = "pr_all",     cats = "ALL"))

for (S in SETS) for (fam in FAMS) {
 CATS <- fam$cats
 for (uni in c("full", "restricted")) {
  W <- 4.0 * length(LEVELS); H <- if (length(CATS) == 2) 8.2 else 5.0
for (dev_i in 1:1) {
    f <- file.path(BASE, sprintf("plots/%s.%s%s.%s", fam$tag, uni, S$suf,
                                 if (dev_i == 1) "pdf" else "png"))
    if (dev_i == 1) pdf(f, width = W, height = H)
    else png(f, width = W, height = H, units = "in", res = 300)
    ## rows = category, columns = level. oma reserves the title strip at the
    ## top and the legend strip at the bottom.
    par(mfrow = c(length(CATS), length(LEVELS)), mar = c(4.2, 4.4, 3.2, 1),
        oma = c(if (length(CATS) == 2) 4.2 else 5.6, 1.2, 3.0, 0))

    for (categ in CATS) {
      for (lv in LEVELS) {
        d <- tab[tab$level == lv & tab$universe == uni & tab$category == categ, ]
        d <- d[d$tool %in% S$tools, ]
        ## Match pr_curves_three_levels_gtrule.R: start at padj 0.001 (1e-4 trimmed,
        ## MAJIQ keeps its probability grid); UNIT is a within-GrASE view.
        d <- d[!grepl("^MAJIQ", d$tool) & d$thr >= 0.001 | grepl("^MAJIQ", d$tool), ]
        if (lv == "unit") d <- d[grepl("^GrASE", d$tool), ]
        plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "Recall",
             ylab = "Precision", main = sprintf("%s -- %s", categ,
             ifelse(is.na(LVLAB[lv]), lv, LVLAB[lv])))
        if (!nrow(d)) { text(0.5, 0.5, "no data", col = "grey60"); next }
        for (tl in on_top(unique(d$tool))) {
          x <- d[d$tool == tl, ]; x <- x[order(x$recall), ]
          lines(x$recall, x$precision, col = S$col[[tl]], lwd = 2)
          points(x$recall, x$precision, col = S$col[[tl]], pch = 19, cex = 0.55)
        }
      }
    }

    ## one shared legend for all eight panels
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
    plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
    tl_in <- intersect(S$tools, unique(tab$tool))
    legend("bottom", legend = S$lab(tl_in), col = unname(S$col[tl_in]),
           lwd = 2, pch = 19, pt.cex = 0.6, horiz = FALSE, ncol = 5,
           bty = "n", cex = 0.78,
           inset = c(0, if (length(CATS) == 2) 0.005 else 0.03))
    mtext(sprintf("Precision-recall by evaluation level, %s universe (GT_rule)", uni),
          side = 3, line = 1.0, outer = TRUE, cex = 1.0, font = 2)
    invisible(dev.off())
  }
  cat(sprintf("wrote plots/%s.%s%s.pdf\n", fam$tag, uni, S$suf))
 }
}
