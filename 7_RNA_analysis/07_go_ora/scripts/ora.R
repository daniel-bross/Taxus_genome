#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: GO over-representation analysis (ORA) of the haplotype-specific
#          genes of ONE haplotype against all GO-annotated genes of the same
#          haplotype, on gene level.
# Author:  Malte Mader
# Input:   1 hap             haplotype (fh1 | fh2 | mh1 | mh2)
#          2 unique_genes    haplotype-specific genes, one ID per line
#          3 term2gene       TERM2GENE table of step 02 (go_id, gene_id)
#          4 terms           TERM2NAME table of step 02 (go_id, go_term, category)
#          5 out_dir         output directory (must exist)
#          6 params.tsv      key/value from ora.sh; this script appends the
#                            gene counts and the package versions
# Output:  <out_dir>/<hap>_go_ora_all.tsv        all tested terms
#          <out_dir>/<hap>_go_ora_filtered.tsv   terms passing the filter
#          <out_dir>/<hap>_go_ora_all.rds        enrichResult, all terms
#          <out_dir>/<hap>_go_ora_filtered.rds   enrichResult, filtered terms
#                                                (input of step 04)
#          <out_dir>/<hap>_go_ora_dotplot.pdf/.png    if >= 1 term passes
#          <out_dir>/<hap>_go_ora_emapplot.pdf/.png   if >= 2 terms pass
# Steps:   1. read gene list and GO tables; universe = all genes in TERM2GENE
#          2. enricher() (hypergeometric test, Benjamini-Hochberg)
#          3. filter: p.adjust < ORA_PADJ, Count >= ORA_MIN_COUNT and,
#             if set, FoldEnrichment >= ORA_MIN_FOLD_ENRICHMENT
#          4. tables, objects and plots
# Note:    Count = number of DISTINCT haplotype-specific genes annotated to
#          the term (gene level). Haplotype-specific genes without any GO
#          annotation are not part of the universe and drop out of the test;
#          their number is written to the parameter table.
# Tools:   R 4.5.0, clusterProfiler, enrichplot, data.table, ggplot2, stringr
# Modules: R/4.5.0
# Usage:   Rscript ora.R fh1 <unique_genes.txt> <term2gene.tsv.gz> \
#            <terms.tsv> <out_dir> <params.tsv>
#          (normally via scripts/ora.sh <hap>)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6)
  stop("Usage: ora.R <hap> <unique_genes.txt> <term2gene.tsv.gz> <terms.tsv> <out_dir> <params.tsv>")
hap <- args[1]; genes_txt <- args[2]; term2gene_tsv <- args[3]
terms_tsv <- args[4]; out_dir <- args[5]; params_tsv <- args[6]
for (f in c(genes_txt, term2gene_tsv, terms_tsv, params_tsv)) if (!file.exists(f)) stop("input missing: ", f)
if (!dir.exists(out_dir)) stop("output directory missing: ", out_dir)

params <- fread(params_tsv, sep = "\t", colClasses = "character")
param <- function(k) {
  v <- params$value[params$key == k]
  if (length(v) != 1) stop("parameter missing in ", params_tsv, ": ", k)
  v
}
padj_cutoff   <- as.numeric(param("ORA_PADJ"))
min_count     <- as.integer(param("ORA_MIN_COUNT"))
min_fe        <- param("ORA_MIN_FOLD_ENRICHMENT")
min_fe        <- if (is.na(min_fe) || min_fe == "") NULL else as.numeric(min_fe)
min_gs_size   <- as.integer(param("ORA_MIN_GS_SIZE"))
max_gs_size   <- as.integer(param("ORA_MAX_GS_SIZE"))
show_category <- as.integer(param("ORA_SHOW_CATEGORY"))

# --- 1. Inputs ----------------------------------------------------------------
genes <- unique(trimws(readLines(genes_txt)))
genes <- genes[nzchar(genes)]
if (!all(grepl("^g[0-9]+$", genes))) stop("gene IDs in ", genes_txt, " do not match g<N>")

term2gene <- fread(term2gene_tsv, sep = "\t", colClasses = "character")
terms     <- fread(terms_tsv, sep = "\t", colClasses = "character", quote = "")
universe  <- unique(term2gene$gene_id)
n_in_universe <- sum(genes %in% universe)

message(sprintf("[%s] %d haplotype-specific genes, %d of them GO-annotated; universe %d genes",
                hap, length(genes), n_in_universe, length(universe)))

# --- 2. ORA -------------------------------------------------------------------
# pvalueCutoff/qvalueCutoff = 1: enricher() keeps every tested term in the
# object; the filter is applied explicitly in step 3.
ora <- enricher(genes,
                TERM2GENE     = term2gene[, .(go_id, gene_id)],
                TERM2NAME     = terms[, .(go_id, go_term)],
                universe      = universe,
                pAdjustMethod = "BH",
                pvalueCutoff  = 1,
                qvalueCutoff  = 1,
                minGSSize     = min_gs_size,
                maxGSSize     = max_gs_size)
if (is.null(ora)) stop("enricher() returned no result for ", hap)

res <- as.data.table(ora@result)
res[, category := terms$category[match(ID, terms$go_id)]]
setcolorder(res, c("ID", "Description", "category"))
fwrite(res, file.path(out_dir, paste0(hap, "_go_ora_all.tsv")), sep = "\t", quote = FALSE)
saveRDS(ora, file.path(out_dir, paste0(hap, "_go_ora_all.rds")))

# --- 3. Filter ----------------------------------------------------------------
keep <- ora@result$p.adjust < padj_cutoff & ora@result$Count >= min_count
if (!is.null(min_fe)) keep <- keep & ora@result$FoldEnrichment >= min_fe
ora_f <- ora
ora_f@result <- ora@result[keep, ]
ora_f@pvalueCutoff <- 1   # plots show exactly the filtered terms
ora_f@qvalueCutoff <- 1

fwrite(res[keep], file.path(out_dir, paste0(hap, "_go_ora_filtered.tsv")), sep = "\t", quote = FALSE)
saveRDS(ora_f, file.path(out_dir, paste0(hap, "_go_ora_filtered.rds")))

n_tested <- nrow(ora@result); n_pass <- sum(keep)
message(sprintf("[%s] %d terms tested, %d pass the filter", hap, n_tested, n_pass))

# --- 4. Plots -----------------------------------------------------------------
save_plot <- function(p, stem, width, height) {
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = width, height = height)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = width, height = height, dpi = 300)
}

if (n_pass >= 1) {
  p_dot <- dotplot(ora_f, showCategory = show_category) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 40)) +
    theme(axis.text.y = element_text(size = 6, lineheight = 0.85))
  save_plot(p_dot, paste0(hap, "_go_ora_dotplot"), 10, 8)
}
# The enrichment map needs at least two terms. With few terms that share no
# genes it can still fail; that only skips the plot.
if (n_pass >= 2) {
  tryCatch({
    p_emap <- emapplot(pairwise_termsim(ora_f))
    save_plot(p_emap, paste0(hap, "_go_ora_emapplot"), 12, 10)
  }, error = function(e) message("[", hap, "] emapplot skipped: ", conditionMessage(e)))
}

# --- Parameter table: counts and versions -------------------------------------
# data.table(key = ...) would set the table key, hence the renaming.
pkgs <- c("clusterProfiler", "enrichplot", "data.table", "ggplot2")
extra <- data.table(
  k = c("n_unique_genes", "n_unique_genes_go_annotated", "n_universe",
        "n_terms_tested", "n_terms_pass", "R", paste0("pkg_", pkgs)),
  v = c(length(genes), n_in_universe, length(universe), n_tested, n_pass,
        paste(R.version$major, R.version$minor, sep = "."),
        sapply(pkgs, function(p) as.character(packageVersion(p)))))
setnames(extra, c("key", "value"))
fwrite(rbind(params, extra), params_tsv, sep = "\t", quote = FALSE)
