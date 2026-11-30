# ---------------------------------------------------------------------------
# Purpose: Adds the functional annotation to the DESeq2 results, sorts them
#          and writes the DEG tables (padj < 0.05 and |log2FC| > 1.0 / 1.5).
# Author:  Malte Mader
# Input:   args[1] results_dir  03_deseq2/ with TaxGen_DGE_data_Female_vs_Male.tsv
#                               (01_deseq2.R)
#          args[2] anno_file    functional annotation (EnTAP,
#                               <hap>_annotated_without_contam.tsv)
# Output:  in results_dir:
#          TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv       all genes
#          TaxGen_DGE_data_anno_filtered_15_Female_vs_Male.tsv  |LFC| > 1.5
#          TaxGen_DGE_data_anno_filtered_10_Female_vs_Male.tsv  |LFC| > 1.0
#          (columns gene_id, log2FoldChange, lfcSE, padj,
#          SeqSearch_Description; sorted by padj, then by decreasing |LFC|)
# Steps:   1. collapse the transcript-level annotation to gene level
#          2. merge with the DESeq2 results, sort, filter
# Tools:   R 4.5.0, data.table, dplyr
# Usage:   Rscript 02_merge_deg_with_anno.R <results_dir> <anno_file>
#          (called by 03_deseq2.cmd)
# ---------------------------------------------------------------------------

library(data.table)
library(dplyr)

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "deseq2_functions.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 02_merge_deg_with_anno.R <results_dir> <anno_file>")
}

#set input and output dirs and files
resultsdir <- paste0(sub("/+$", "", args[1]), "/")
anno_file <- args[2]

anno_data <- fread(anno_file)
colnames(anno_data)[1] <- "gene_id"
anno_data <- anno_data %>% select(gene_id, SeqSearch_Description)

deg_file <- paste0(resultsdir, "TaxGen_DGE_data_Female_vs_Male.tsv")
deg_data <- fread(deg_file)
stopifnot("gene_id" %in% colnames(deg_data))

#the annotation is on transcript level (g1.t1), the DEG table on gene level
anno <- anno_data %>% mutate(genebase = sub("\\..*$", "", gene_id))
anno_collapsed <- anno %>% group_by(genebase) %>% summarise(SeqSearch_Description = paste(SeqSearch_Description, collapse = "|"), .groups = "drop")
colnames(anno_collapsed)[1] <- "gene_id"
anno_collapsed <- as.data.frame(anno_collapsed)

data <- merge(deg_data, anno_collapsed, by="gene_id", all.x=TRUE)
data <- data %>% select(gene_id, log2FoldChange, lfcSE, padj, SeqSearch_Description)

data_sorted <- data %>% arrange(padj, desc(abs(log2FoldChange)))

data_filtered_15 <- data_sorted %>% dplyr::filter(((log2FoldChange > 1.5 | log2FoldChange < -1.5) & padj < 0.05))
data_filtered_10 <- data_sorted %>% dplyr::filter(((log2FoldChange > 1.0 | log2FoldChange < -1.0) & padj < 0.05))

print(paste0("DEGs padj<0.05 & |lfc|>1.5: ", nrow(data_filtered_15)))
print(paste0("DEGs padj<0.05 & |lfc|>1.0: ", nrow(data_filtered_10)))

save_data_to_table(data = data_sorted,
                   resultsdir,
                   description = "TaxGen_DGE_data_anno_sorted_",
                   "Female_vs_Male")

save_data_to_table(data = data_filtered_15,
                   resultsdir,
                   description = "TaxGen_DGE_data_anno_filtered_15_",
                   "Female_vs_Male")

save_data_to_table(data = data_filtered_10,
                   resultsdir,
                   description = "TaxGen_DGE_data_anno_filtered_10_",
                   "Female_vs_Male")
