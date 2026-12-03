#!/bin/bash
# Copy every figure PDF to the shared folder with an SVG made from it.
#
#   PDF  the file the plotting script writes.
#   SVG  for Word and PowerPoint, which insert SVG as true vector (PowerPoint
#        cannot import EPS). pdftocairo converts it from the PDF.
#
# No PNG or EPS copies are made.
#
# Both formats go to one flat folder shared with the DICE figures
# (~/GrASE/scripts/DICE/98_case_figures.sh) and the supplementary tables.
#
# Usage: bash scripts/87_figs_export.sh
set -eu
cd /mnt/data1/home/mirahan/GrASE_simulation
OUT=/mnt/data1/home/mirahan/DICE/GrASE_figures_tables
mkdir -p $OUT

export_one () {
  local pdf="$1" base
  base=$(basename "${pdf%.pdf}")
  cp -p "$pdf" "$OUT/$base.pdf"
  pdftocairo -svg "$pdf" "$OUT/$base.svg"
  printf "  %-40s svg %s\n" "$base" "$(stat -c %s "$OUT/$base.svg" | numfmt --to=iec)"
}

echo "=== main panels ==="
for f in plots/pr_three_levels.GT_rule*.pdf \
         plots/confusion_full.pdf plots/perf_restricted.pdf \
         plots/pr_models.GT_rule.*.pdf plots/delta_sweep.GT_rule.*.pdf \
         plots/roc_partial.GT_rule.*.pdf \
         plots/pr_dte_dtu.*.pdf plots/roc_dte_dtu.*.pdf \
         plots/cross/01_pr_curves*.pdf plots/cross/06_confusion_counts_padj0.01.pdf \
         plots/dte_fp_example_*.pdf; do
  [ -f "$f" ] && export_one "$f"
done

echo "=== supplementary dispersion and effect-size panels ==="
for f in scripts/plots/model_comparison/internalp1.pdf \
         scripts/plots/model_comparison/internalp2.pdf \
         scripts/plots/model_comparison/internalp7.pdf; do
  [ -f "$f" ] && export_one "$f"
done

echo "=== AIF1 splicing graph and transcript structure (Figure 1) ==="
# Written by ~/GrASE/Rpkg/scripts/plot_aif1_fig1.R (grase style_and_plot / plottx).
for f in figs/ENSG00000204472.13.pdf figs/ENSG00000204472.13.tx.pdf; do
  [ -f "$f" ] && export_one "$f" \
    || echo "  MISSING $f -- run Rscript ~/GrASE/Rpkg/scripts/plot_aif1_fig1.R"
done

## The DICE gene case-study panels are written to $OUT by ~/GrASE/scripts/DICE/98_case_figures.sh.

echo "=== hand-built SVG figures (graphical abstract, toy graph, subgraph) ==="
# These are written as SVG directly, not through a plotting device, so the
# source is copied as is and cairosvg renders the PDF from it.
CPY=/mnt/data1/home/mirahan/miniconda3/envs/pdf/bin/python
for f in figs/graphical_abstract.svg figs/toy_grase_graph.svg figs/aif1_subgraph_R14.svg; do
  [ -f "$f" ] || continue
  b=$(basename "${f%.svg}")
  "$CPY" -c "import cairosvg; cairosvg.svg2pdf(url='$f', write_to='$OUT/$b.pdf')"
  cp -f "$f" "$OUT/$b.svg"
  printf "  %-46s svg (source)\n" "$b"
done

echo
echo "in $OUT -- pdf: $(ls -1 $OUT/*.pdf | wc -l)   svg: $(ls -1 $OUT/*.svg | wc -l)"
echo "Not covered: Figure 2 (the algorithm pseudocode), which is not script-drawn."
