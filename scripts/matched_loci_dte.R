#!/usr/bin/env Rscript
#
# scripts/matched_loci_dte.R
#
# Matched-loci detectability check for DTE: do the exon-bin tools (GrASE, DEXSeq) detect the SAME loci
# that rMATS detects as DTE true positives? Each rMATS DTE true positive (SE, A3SS, A5SS; junction GT,
# stranded runs) is placed on the DEXSeq exonic parts its inclusion-specific region overlaps (the skipped
# exon for SE, the extension for A3SS/A5SS), and the exon-bin tools are asked whether they called a part
# there. Ported 2026-11-23 to the stranded layout: rMATS stranded_{plus,minus}/post (events keyed by
# strand run), results/sim_junction_gt.stranded.txt, the stranded merged GrASE results (`significant`, the
# current call rule), the stranded DEXSeq run; the event-to-part map is computed from coordinates and the
# per-gene DEXSeq GFFs instead of the old map_rmats files.
#
# Reported, GrASE-first:
#   1. Confound: rMATS DTE-positive events whose mapped parts are exon-GT-negative -- excluded.
#   2. On exon-GT-positive loci: GrASE detected vs missed; DEXSeq cross-check; loci missed by both.
#   3. Why GrASE misses: exon nature (shared/unique), exon-level |log2fold| and coverage.
#
# Output: <out_dir>/matched_loci_dte_per_locus.txt, <out_dir>/matched_loci_dte_summary.txt
# Usage:  Rscript scripts/matched_loci_dte.R [sim_dir] [out_dir] [padj]

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
sim_dir <- if (length(args) >= 1) args[1] else "/mnt/data1/home/mirahan/GrASE_simulation"
out_dir <- if (length(args) >= 2) args[2] else file.path(sim_dir, "results/matched_loci_dte")
thr     <- if (length(args) >= 3) as.numeric(args[3]) else 0.01

rm_dirs     <- c(plus = "rMATS/stranded_plus/post", minus = "rMATS/stranded_minus/post")
gt_file     <- file.path(sim_dir, "results/sim_junction_gt.stranded.txt")
exon_gt_dir <- file.path(sim_dir, "results/sim_exon_info")
gff_dir     <- file.path(sim_dir, "dexseq.gff")
dexseq_file <- file.path(sim_dir, "DEXSeq/dexseq_group1_group2_stranded/all.group1_group2.dxd_filteredbyCountMultiExon.txt")
grase_files <- file.path(sim_dir, c(
  "bipartition.merged.stranded.test.EBapprox/test_bipartition.merged_betabinom_EBapprox.annotated.txt",
  "bipartition.merged.TSSTTS.stranded.test.EBapprox/test_bipartition.merged_betabinom_EBapprox.annotated.txt"))
etypes <- c("SE", "A3SS", "A5SS")   # RI has no inclusion-specific exonic part of its own
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
csv_mean <- function(x) { v <- suppressWarnings(as.numeric(strsplit(x, ",")[[1]]))
  if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE) }
parseE <- function(s) if (is.na(s) || s %in% c("", "NA")) character(0) else regmatches(s, gregexpr("E[0-9]+", s))[[1]]

## junction GT: testable DTE positives, keyed by strand run
jgt <- fread(gt_file)
jgt <- jgt[!(n_inc_tx == 0 | n_skip_tx == 0) & sim_type == "DTE" & gt_positive %in% c(TRUE, "TRUE") & event_type %in% etypes]
jgt[, uid := paste(strand_run, event_type, ID, sep = ":")]

## DEXSeq per-part results
cat("Loading DEXSeq exon results...\n")
dx <- fread(dexseq_file, select = c("groupID", "featureID", "exonBaseMean", "padj", "log2fold_group2_group1"))
setnames(dx, c("gene", "part", "baseMean", "padj", "lfc"))
dx[, key := paste(gene, part, sep = ":")]
DXp <- setNames(dx$padj, dx$key); DXl <- setNames(dx$lfc, dx$key); DXb <- setNames(dx$baseMean, dx$key)

## GrASE called parts per gene: distinct sets of called sides
cat("Loading GrASE calls...\n")
g <- rbindlist(lapply(grase_files, fread, select = c("gene", "comparison", "setdiff1", "setdiff2", "significant")))
g <- g[significant %in% TRUE]
g[, parts := ifelse(grepl("diff1", comparison), setdiff1, setdiff2)]
grase_det <- lapply(split(g$parts, g$gene), function(v) unique(unlist(lapply(v, parseE))))

## exonic parts of a gene from its DEXSeq GFF
gff_parts <- function(gene) {
  f <- file.path(gff_dir, paste0(gene, ".dexseq.gff"))
  if (!file.exists(f)) return(NULL)
  x <- fread(f, header = FALSE, sep = "\t")[V3 == "exonic_part"]
  data.table(part = sub('.*exonic_part_number "([0-9]+)".*', "E\\1", x$V9), s = x$V4, e = x$V5)
}

## rMATS DTE true positives (gated FDR), with the inclusion-specific region
cat("Identifying rMATS DTE true positives...\n")
tp <- rbindlist(lapply(names(rm_dirs), function(rk) rbindlist(lapply(etypes, function(et) {
  d <- fread(file.path(sim_dir, rm_dirs[[rk]], paste0(et, ".MATS.JCEC.txt")), quote = "")
  setnames(d, make.unique(names(d))); d[, GeneID := gsub('"', "", GeneID)]
  a1 <- sapply(d$IJC_SAMPLE_1, csv_mean) + sapply(d$SJC_SAMPLE_1, csv_mean)
  a2 <- sapply(d$IJC_SAMPLE_2, csv_mean) + sapply(d$SJC_SAMPLE_2, csv_mean)
  p1 <- sapply(d$IncLevel1, csv_mean); p2 <- sapply(d$IncLevel2, csv_mean)
  pass <- !is.na(a1) & a1 >= 10 & !is.na(a2) & a2 >= 10 & !is.na(p1) & p1 >= 0.05 & p1 <= 0.95 & !is.na(p2) & p2 >= 0.05 & p2 <= 0.95
  if (et == "SE") { rs <- d$exonStart_0base + 1; re <- d$exonEnd }
  else { up <- d$longExonStart_0base < d$shortES
         rs <- ifelse(up, d$longExonStart_0base + 1, d$shortEE + 1); re <- ifelse(up, d$shortES, d$longExonEnd) }
  x <- data.table(event_type = et, uid = paste(rk, et, d$ID, sep = ":"), GeneID = d$GeneID, FDR = d$FDR, pass = pass, rs = rs, re = re)
  x[uid %in% jgt$uid & pass & !is.na(FDR) & FDR < thr]
}))))
map_parts <- function(gn, s, e) {   # parts overlapping [s, e], joined with "+"
  p <- gff_parts(gn); if (is.null(p)) return(NA_character_)
  h <- p$part[p$s <= e & p$e >= s]
  if (length(h)) paste(h, collapse = "+") else NA_character_
}
tp[, DexseqFragment := mapply(map_parts, GeneID, rs, re)]

## exon GT nature of the mapped parts
meta <- list()
for (gn in unique(tp$GeneID)) {
  fp <- file.path(exon_gt_dir, paste0(gn, ".exonic_parts_fc.txt"))
  if (file.exists(fp)) meta[[gn]] <- fread(fp)
}
classify <- function(gene, frag) {
  if (is.na(frag)) return(c("unmapped", NA, NA, NA, NA))
  fr <- strsplit(frag, "+", fixed = TRUE)[[1]]; keys <- paste(gene, fr, sep = ":")
  padjs <- DXp[keys]; lfcs <- DXl[keys]; bms <- DXb[keys]
  gdet <- any(fr %in% grase_det[[gene]])
  lvl <- NA; m <- meta[[gene]]
  if (!is.null(m)) { mm <- m[exonic_part %in% fr]; if (nrow(mm)) lvl <- paste(unique(mm$dte_gt_level), collapse = ";") }
  dxcl <- if (all(is.na(padjs) & !(keys %in% names(DXp)))) "not_in"
          else if (any(!is.na(padjs) & padjs < thr)) "detected"
          else if (all(is.na(padjs))) "NA" else "missed"
  bestlfc <- if (all(is.na(lfcs))) NA else lfcs[which.max(abs(lfcs))]
  bm <- if (all(is.na(bms))) NA else max(bms, na.rm = TRUE)
  c(dxcl, as.character(gdet), bestlfc, bm, lvl)
}
o <- t(mapply(classify, tp$GeneID, tp$DexseqFragment))
tp[, `:=`(dexseq = o[, 1], grase = o[, 2], dexseq_lfc = as.numeric(o[, 3]), dexseq_baseMean = as.numeric(o[, 4]),
          exon_gt_level = o[, 5])]
tp[, exon_pos := grepl("shared|unique", exon_gt_level)]
fwrite(tp, file.path(out_dir, "matched_loci_dte_per_locus.txt"), sep = "\t")

## summary (GrASE-first)
sink(file.path(out_dir, "matched_loci_dte_summary.txt"), split = TRUE)
cat(sprintf("rMATS DTE true-positive loci (%s, gated FDR < %g): %d; not mapped to an exonic part: %d\n",
            paste(etypes, collapse = "/"), thr, nrow(tp), sum(is.na(tp$DexseqFragment))))
cat(sprintf("\nConfound -- mapped parts are exon-GT-negative (GTs attribute signal differently): %d (%.0f%%)\n",
            sum(!tp$exon_pos), 100 * mean(!tp$exon_pos)))
pos <- tp[exon_pos == TRUE]
cat(sprintf("\n=== Clean comparison: %d loci where the mapped part is exon-GT-positive ===\n", nrow(pos)))
cat(sprintf("1) GrASE detects %d/%d (%.0f%%), misses %d\n", sum(pos$grase == "TRUE"), nrow(pos),
            100 * mean(pos$grase == "TRUE"), sum(pos$grase == "FALSE")))
gm <- pos[grase == "FALSE"]
cat(sprintf("2) DEXSeq cross-check on the %d GrASE-missed: DEXSeq detects %d, also misses %d\n",
            nrow(gm), sum(gm$dexseq == "detected"), sum(gm$dexseq != "detected")))
cat(sprintf("   -> missed by BOTH GrASE and DEXSeq but caught by rMATS: %d (%.0f%% of %d)\n",
            sum(gm$dexseq != "detected"), 100 * sum(gm$dexseq != "detected") / nrow(pos), nrow(pos)))
cat("\n3) Why GrASE misses -- exon nature among GrASE-missed:\n")
print(table(gm$exon_gt_level))
cat(sprintf("   exon |log2fold|: GrASE-missed median=%.2f | GrASE-detected median=%.2f\n",
            median(abs(gm$dexseq_lfc), na.rm = TRUE), median(abs(pos[grase == "TRUE"]$dexseq_lfc), na.rm = TRUE)))
cat(sprintf("   exon coverage (baseMean): GrASE-missed median=%.1f | GrASE-detected median=%.1f\n",
            median(gm$dexseq_baseMean, na.rm = TRUE), median(pos[grase == "TRUE"]$dexseq_baseMean, na.rm = TRUE)))
sink()
cat(sprintf("\nWrote: %s\n", file.path(out_dir, "matched_loci_dte_per_locus.txt")))
