# ---------------------------------------------------------------------------
# Purpose: Differential gene expression female vs. male (DESeq2) for one
#          haplotype assembly and one run, from the STAR gene counts.
# Author:  Malte Mader
# Input:   args[1] counts_dir     STAR output directory (01_mapping/) with
#                                 <sample>/<sample>_ReadsPerGene.out.tab
#          args[2] results_dir    output directory (03_deseq2/)
#          args[3] sample_sheet   metadata/rna_sample_sheet.tsv
#                                 (individual_id rna_sample_id sex June July)
#          args[4] sample_filter  "none" (run1: all individuals) or the name
#                                 of a harvest column (run2: "July"); only
#                                 individuals with a 1 in that column are used
# Output:  in results_dir:
#          TaxGen_DGE_data_Female_vs_Male.tsv          DESeq2 results (MLE),
#                                                      sorted by padj
#          TaxGen_summary_Female_vs_Male.txt           DEG summary
#          TaxGen_count_data_Female_Male.tsv           raw counts (all genes)
#          TaxGen_vst_matrix_Female_vs_Male.tsv        vst matrix (filtered genes)
#          TaxGen_vsd_Female_vs_Male.rds               vst object
#          TaxGen_pca_loadings_vst_Female_vs_Male.tsv  PCA loadings
#          TaxGen_DGE_*.png/.pdf                       MA, PCA, sample distance
#                                                      and volcano plots
#          sessionInfo.txt
# Steps:   1. sample sheet (optionally filtered by harvest)
#          2. gene counts: column 4 of ReadsPerGene.out.tab, STAR header
#             lines removed, sample names -> rna_sample_id
#          3. prevalence filter, DESeq2 (~ sex, female vs. male)
#          4. results (MLE), apeglm shrinkage for the MA plot only, vst
#          5. tables and plots
# Tools:   R 4.5.0, DESeq2, apeglm, PCAtools, EnhancedVolcano, pheatmap,
#          data.table, dplyr (versions: README.md)
# Usage:   Rscript 01_deseq2.R <counts_dir> <results_dir> <sample_sheet> <none|July>
#          (called by 03_deseq2.cmd)
# ---------------------------------------------------------------------------

library(data.table)
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "deseq2_functions.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 01_deseq2.R <counts_dir> <results_dir> <sample_sheet> <none|harvest column>")
}

#set input and output dirs and files
countsdir <- paste0(sub("/+$", "", args[1]), "/")
resultsdir <- paste0(sub("/+$", "", args[2]), "/")
pheno_file <- args[3]
sample_filter <- args[4]

#load phenotype data
pheno_data <- as.data.frame(fread(pheno_file))
sample_sheet <- pheno_data
if (sample_filter != "none") {
  stopifnot(sample_filter %in% colnames(pheno_data))
  pheno_data <- pheno_data %>% filter(.data[[sample_filter]] == 1)
}
pheno_data <- pheno_data %>% select(-June,-July)
colnames(pheno_data) <- c("individual_id", "rna_sample_id", "sex")
rownames(pheno_data) <- pheno_data$rna_sample_id
pheno_data$sex <- as.factor(pheno_data$sex)

#a gene is tested if it is detected (count > 0) in at least this fraction of
#the samples of at least one of the two groups
min_detected_fraction <- 0.7

#read count data
print("Read count data")
files <- list.files(countsdir, "_ReadsPerGene\\.out\\.tab$", full.names = T, recursive = T)
countData <- data.frame(fread(files[1]))[c(1,4)] #4th col: reverse-stranded library (Novogene). 3rd col for forward-stranded libraries (e.g. Azenta)
for(i in 2:length(files)) {
        countData <- cbind(countData, data.frame(fread(files[i]))[4])
}
#STAR writes 4 header lines: N_unmapped, N_multimapping, N_noFeature, N_ambiguous
countData <- countData[c(5:nrow(countData)),]
colnames(countData) <- c("GeneID", basename(files))
colnames(countData) <- gsub("_ReadsPerGene.out.tab", "", colnames(countData))

#STAR output names are <rna_sample_id>_<library number> (e.g. BK_11_2,
#BK_92_3); strip the library number to get the rna_sample_id of the sample
#sheet (BK_11, BK_92)
sample_ids <- sub("_[0-9]+$", "", colnames(countData)[-1])
stopifnot(!any(duplicated(sample_ids)))
stopifnot(all(sample_ids %in% sample_sheet[[2]]))
colnames(countData)[-1] <- sample_ids

rownames(countData) <- countData$GeneID
countData <- countData[,c(2:ncol(countData))]
countData <- countData[, rownames(pheno_data)]

stopifnot(!any(duplicated(colnames(countData))))
stopifnot(identical(colnames(countData), pheno_data$rna_sample_id))
stopifnot(ncol(countData) == nrow(pheno_data))

pheno_data$sex <- relevel(pheno_data$sex, ref = "male")

print("Create results dir")
dir.create(resultsdir, showWarnings = FALSE, recursive = TRUE)

design = ~ sex
contrast = c("sex","female","male")
coefficient = "sex_female_vs_male"

ddsMatrix <- DESeqDataSetFromMatrix(countData=countData,
                                    colData=pheno_data,
                                    design=design)
stopifnot(identical(as.character(colData(ddsMatrix)$sex), as.character(pheno_data$sex)))
detected <- counts(ddsMatrix) > 0
frac_by_group <- sapply(levels(pheno_data$sex), function(g) {
  rowMeans(detected[, pheno_data$sex == g, drop=FALSE])
})
keep <- apply(frac_by_group, 1, max) >= min_detected_fraction
print(paste0("Prevalence filter: ", sum(keep), " of ", length(keep),
             " genes kept (detected in >= ", min_detected_fraction,
             " of the samples of at least one group), ",
             sum(!keep), " removed"))
ddsMatrix <- ddsMatrix[keep,]

dds <- DESeq(ddsMatrix)
res <- results(dds, contrast=contrast, alpha=0.05)
print(coefficient)
print(resultsNames(dds))
resLFC <- lfcShrink(dds, coef=coefficient, type="apeglm", res=res)
vsd <- vst(dds)

#vst matrix of the prevalence-filtered genes, exported for downstream analyses
save_data_to_table(data = assay(vsd),
                   resultsdir,
                   description = "TaxGen_vst_matrix_",
                   "Female_vs_Male")

save_to_object(data = vsd,
               description = "TaxGen_vsd_",
               resultsdir,
               "Female_vs_Male")

#the only place where the shrunken log2 fold changes are used
make_maplot(resLFC,
            resultsdir,
            comparison="female_vs_male",
            20,
            10,
            ylim=c(-10,10),
            alpha=0.05)

pca_data_vsd <- make_pca_data(vsd, pheno_data, nof_genes=500)

pcs_to_plot <- list(c("PC1","PC2"),
                    c("PC1","PC3"),
                    c("PC1","PC4"),
                    c("PC1","PC5"),
                    c("PC2","PC3"),
                    c("PC2","PC4"),
                    c("PC3","PC4"),
                    c("PC4","PC5"))

make_pca_plots(pca_data_vsd[[1]],
               resultsdir,
               "vst",
               pcs_to_plot,
               showLoadings=FALSE,
               contrast[1],
               comparison="female_vs_male",
               width=10,
               height=10)

make_pairs_plot(pca_data_vsd[[1]],
                resultsdir,
                "vst",
                contrast[1],
                comparison="female_vs_male",
                width=10,
                height=10)

make_loadings_plot(pca_data_vsd[[1]],
                   resultsdir,
                   "vst",
                   comparison="female_vs_male",
                   width=10,
                   height=10)

make_sampledist_plot(vsd,
                     resultsdir,
                     "vst",
                     comparison="female_vs_male",
                     width=10,
                     height=10)

make_volcano_plot(res,
                  resultsdir,
                  comparison="female_vs_male_co15",
                  pCutoff=0.05,
                  FCcutoff=1.5,
                  width=10,
                  height=10)

make_volcano_plot(res,
                  resultsdir,
                  comparison="female_vs_male_co10",
                  pCutoff=0.05,
                  FCcutoff=1.0,
                  width=10,
                  height=10)

save_data_to_table(data = countData,
                   resultsdir,
                   description = "TaxGen_count_data_",
                   "Female_Male")

save_data_to_table(data = pca_data_vsd[[1]]$loadings,
                   resultsdir,
                   description = "TaxGen_pca_loadings_vst_",
                   "Female_vs_Male")

#tables, filters and gene lists use the unshrunken MLE log2 fold changes of
#res. Reason: with extreme dispersion the apeglm line search can get stuck
#and return the prior mean 0 without DESeq2 reporting non-convergence, so
#affected genes would silently drop out of the DEG lists. The inflated LFCs
#of weakly expressed genes, the usual reason for shrinkage, are already
#prevented by the prevalence filter above (no gene genome-wide reaches
#|LFC| > 10). The MA plot stays shrunken because it is only a visualisation.
res_order <- res[order(res$padj),]
mcols(res_order, use.names=TRUE)
save_data_to_table(data = res_order,
                   resultsdir,
                   description = "TaxGen_DGE_data_",
                   "Female_vs_Male")

save_deg_summary_to_file(data = res,
                         resultsdir,
                         "Female_vs_Male",
                         lfc_type="unshrunken (MLE)")

writeLines(capture.output(sessionInfo()), paste0(resultsdir,"sessionInfo.txt"))
