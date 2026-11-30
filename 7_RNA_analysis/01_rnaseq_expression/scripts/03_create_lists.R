# ---------------------------------------------------------------------------
# Purpose: Adds the genomic coordinates (GTF gene records) to the DEG tables
#          of 02_merge_deg_with_anno.R.
# Author:  Malte Mader
# Input:   args[1] results_dir  03_deseq2/ with
#                               TaxGen_DGE_data_anno_filtered_{10,15}_Female_vs_Male.tsv
#          args[2] gtf_file     gene models (<hap>_tsebra_combined_renamed.gtf)
# Output:  in results_dir:
#          list10.txt, list15.txt  gene_id, Seqname, Start, End, Strand +
#                                  the columns of the DEG table, sorted by
#                                  padj, then by decreasing |LFC|
#          create_lists_sessionInfo.txt
# Steps:   1. gene records of the GTF
#          2. per cutoff: join with the DEG table; abort if a DEG has no
#             gene record
# Tools:   R 4.5.0, data.table, dplyr
# Usage:   Rscript 03_create_lists.R <results_dir> <gtf_file>
#          (called by 03_deseq2.cmd)
# ---------------------------------------------------------------------------

library(data.table)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 03_create_lists.R <results_dir> <gtf_file>")
}

#set input and output dirs and files
resultsdir <- paste0(sub("/+$", "", args[1]), "/")
GTF_file <- args[2]

#load gene models
gtf_data <- fread(GTF_file)
colnames(gtf_data) <- c("Seqname", "Source", "Feature", "Start", "End", "Score", "Strand", "Frame", "Attributes")

gtf_data <- gtf_data %>% filter(Feature == "gene")

make_list <- function(cutoff_tag, out_file) {
  deg_file <- paste0(resultsdir, "TaxGen_DGE_data_anno_filtered_", cutoff_tag, "_Female_vs_Male.tsv")
  deg_data <- fread(deg_file)
  stopifnot("gene_id" %in% colnames(deg_data))

  #gene records of the TSEBRA GTF carry the plain gene id as attribute
  gtf_deg <- gtf_data %>% filter(Attributes %in% deg_data$gene_id)
  gtf_deg <- gtf_deg %>% select(Attributes, Seqname, Start, End, Strand)
  colnames(gtf_deg)[1] <- "gene_id"

  lost <- setdiff(deg_data$gene_id, gtf_deg$gene_id)
  if (length(lost) > 0) {
    stop("no GTF coordinates for: ", paste(lost, collapse=", "))
  }

  lst <- merge(gtf_deg, deg_data, by="gene_id")
  lst <- lst %>% arrange(padj, desc(abs(log2FoldChange)))

  write.table(lst, file=paste0(resultsdir, out_file), sep="\t",
              row.names=FALSE, col.names=TRUE, quote=TRUE)
  print(paste0(out_file, ": ", nrow(lst), " genes"))
  invisible(lst)
}

make_list("10", "list10.txt")
make_list("15", "list15.txt")

writeLines(capture.output(sessionInfo()), paste0(resultsdir,"create_lists_sessionInfo.txt"))
