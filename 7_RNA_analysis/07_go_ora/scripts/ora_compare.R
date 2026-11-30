#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: Dot plot of the filtered GO terms of all haplotypes side by side.
# Author:  Malte Mader
# Input:   1 out_dir         output directory (must exist)
#          2 show_category   number of terms per haplotype
#          3.. rds files     <hap>_go_ora_filtered.rds of step 03, named by
#                            the haplotype in the file name
# Output:  <out_dir>/all_haplotypes_go_ora_dotplot.pdf/.png
#          <out_dir>/all_haplotypes_go_ora_filtered.tsv   filtered terms of
#            all haplotypes, long format
# Steps:   1. read the filtered results; haplotypes without any term are
#             listed in the log and left out of the plot
#          2. merge_result() and dot plot (needs at least two haplotypes
#             with terms; otherwise only the table is written)
# Note:    Gene IDs are haplotype-specific (g100 of fh1 and g100 of mh1 are
#          different genes); only the GO term IDs are compared.
# Tools:   R 4.5.0, clusterProfiler, data.table, ggplot2, stringr
# Modules: R/4.5.0
# Usage:   Rscript ora_compare.R <out_dir> 20 fh1_go_ora_filtered.rds ...
#          (normally via scripts/ora_compare.sh)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: ora_compare.R <out_dir> <show_category> <rds> ...")
out_dir <- args[1]; show_category <- as.integer(args[2]); rds_files <- args[-(1:2)]
if (!dir.exists(out_dir)) stop("output directory missing: ", out_dir)

results <- lapply(rds_files, readRDS)
names(results) <- sub("_go_ora_filtered\\.rds$", "", basename(rds_files))

long <- rbindlist(lapply(names(results), function(h)
  if (nrow(results[[h]]@result) > 0) data.table(haplotype = h, results[[h]]@result)), fill = TRUE)
fwrite(long, file.path(out_dir, "all_haplotypes_go_ora_filtered.tsv"), sep = "\t", quote = FALSE)

with_terms <- Filter(function(x) nrow(x@result) > 0, results)
empty <- setdiff(names(results), names(with_terms))
if (length(empty) > 0) message("no terms pass the filter: ", paste(empty, collapse = ", "))

if (length(with_terms) >= 2) {
  merged <- merge_result(with_terms)
  p <- dotplot(merged, showCategory = show_category) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40)) +
    theme(axis.text.y = element_text(size = 6, lineheight = 0.85))
  for (ext in c("pdf", "png"))
    ggsave(file.path(out_dir, paste0("all_haplotypes_go_ora_dotplot.", ext)), p,
           width = 14, height = 14, dpi = 300)
} else {
  message("fewer than two haplotypes with terms - no comparison plot")
}
