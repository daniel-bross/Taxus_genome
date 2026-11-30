# ---------------------------------------------------------------------------
# Purpose: Helper functions of 01_deseq2.R and 02_merge_deg_with_anno.R:
#          plots (MA, PCA, sample distance, volcano), table/RDS export and
#          the DEG summary.
# Author:  Malte Mader
# Input:   none (function definitions; loads the required packages)
# Output:  none
# Tools:   R 4.5.0, DESeq2, apeglm, PCAtools, EnhancedVolcano, pheatmap,
#          ggplot2, data.table, dplyr (versions: README.md)
# Usage:   source("deseq2_functions.R")
# ---------------------------------------------------------------------------

library(data.table)
library(DESeq2)
library(apeglm)
library(ggplot2)
library(ggrepel)
library(cowplot)
library(ggplotify)
library(EnhancedVolcano)
library(pheatmap)
library(RColorBrewer)
library(dplyr)
library(PCAtools)

make_read_count_boxplots <- function(count_data,
                                     resultsdir,
                                     datatype,
                                     assembly_version,
                                     width=10,
                                     height=10) {

boxplot_file_name <- paste(resultsdir,
			   assembly_version,
			   "_read_counts_",
			   datatype)
boxplot_file_png <- paste0(boxplot_file_name, ".png")
boxplot_file_pdf <- paste0(boxplot_file_name, ".pdf")

boxplot_title <- paste0("Boxplot of read counts ",
                         datatype,
                         " (",
                         assembly_version,
                         ")")

p <- ggplot(stack(count_data), aes(x=col, y=value))
p <- p + geom_boxplot()
p <- p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
p <- p + ggtitle(boxplot_title)

pdf(boxplot_file_pdf, width=width, height=height)
print(p)
dev.off()

}

make_maplot <- function(res_data,
                        resultsdir,
                        comparison="Case_vs_Control",
                        width,
                        height,
                        ylim=c(-10,10), 
                        alpha=0.05) {

  maplot_file_name <- paste0(resultsdir,
                             "TaxGen_DGE_MA-plot_",
                             comparison)
  maplot_file_png <- paste0(maplot_file_name, ".png")
  maplot_file_pdf <- paste0(maplot_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  #only this plot uses shrunken values; tables, filters and gene lists use
  #the unshrunken MLE
  maplot_title <- paste0("MA-plot, shrunken log2 fold changes (tables use MLE) -- ",
                         comparison_title)

  png(maplot_file_png, width=width, height=height, units="in", res=600)
  DESeq2::plotMA(res_data, alpha=alpha, ylim=ylim, main=maplot_title)
  dev.off()

  pdf(maplot_file_pdf, width=width, height=height)
  DESeq2::plotMA(res_data, alpha=alpha, ylim=ylim, main=maplot_title)
  dev.off() 
}


get_top_rowvar_genes <- function(data, nof_genes = 500){
  mat <- assay(data)
  rv <- MatrixGenerics::rowVars(assay(data), useNames = TRUE)
  select <- order(rv, decreasing=TRUE)[seq_len(min(nof_genes, length(rv)))]
  select_mat <- mat[select,]
  return(select_mat)
}

make_pca_data <- function(data, pheno_data, nof_genes = NULL) {

  mat <- NULL
  if (!is.null(nof_genes)){
    mat <- get_top_rowvar_genes(data, nof_genes)
  } else {
    mat <- assay(data)
  }

  metadata <- as.data.frame(pheno_data)
  rownames(metadata) <- metadata$rna_sample_id
  stopifnot(identical(rownames(metadata), colnames(mat)))

  pca <- PCAtools::pca(mat, metadata=metadata)

  return(list(pca, mat))

}

make_pca_plots <- function(pca_data,
                           resultsdir,
                           datatype,
                           plotPCs=list(c("PC1","PC2")),
                           showLoadings=FALSE,
                           contrast,
                           comparison="Case_vs_Control",
                           width=10,
                           height=10) {

  #scree plot
  pca_screeplot_file_name <- paste0(resultsdir,
                                    "TaxGen_DGE_PCA_scree_",
                                    datatype,
                                    "_",
                                    comparison)
  pca_screeplot_file_png <- paste0(pca_screeplot_file_name, ".png")
  pca_screeplot_file_pdf <- paste0(pca_screeplot_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  pca_screeplot_title <- paste0("SCREE plot ",
                                comparison_title)
  pca_screeplot_subtitle <- paste0(datatype, " transformation")

  png(pca_screeplot_file_png, width=width, height=height, units="in", res=600)
  print(PCAtools::screeplot(pca_data, title=pca_screeplot_title, subtitle=pca_screeplot_subtitle))
  dev.off()

  pdf(pca_screeplot_file_pdf, width=width, height=height)
  print(PCAtools::screeplot(pca_data, title=pca_screeplot_title, subtitle=pca_screeplot_subtitle))
  dev.off()

  #score plot or biplot
  plot_type <- "scoreplot"
  if(showLoadings) {
    plot_type <- "biplot"
  }
 
  for(pcs in plotPCs) { 
    pca_plot_file_name <- paste0(resultsdir,
                                 "TaxGen_DGE_PCA_",
                                 pcs[1], "_", pcs[2], "_", 
                                 plot_type,
                                 "_",
                                 datatype,
                                 "_",
                                 comparison)
    pca_plot_file_png <- paste0(pca_plot_file_name, ".png")
    pca_plot_file_pdf <- paste0(pca_plot_file_name, ".pdf")
    pca_plot_title <- paste0("PCA ",
                             pcs[1], " & ", pcs[2], " ",
                             plot_type,
                             " ",
                             comparison_title)
    pca_plot_subtitle <- paste0(datatype, " transformation") 
  
    png(pca_plot_file_png, width=width, height=height, units="in", res=600)
    print(PCAtools::biplot(pca_data,
                           x=pcs[1],
                           y=pcs[2],
                           showLoadings=showLoadings,
                           colby=contrast,
                           legendPosition="right",
                           title=pca_plot_title,
                           subtitle=pca_plot_subtitle))
    dev.off()

    pdf(pca_plot_file_pdf, width=width, height=height)
    print(PCAtools::biplot(pca_data,
                           x=pcs[1],
                           y=pcs[2],
                           showLoadings=showLoadings,
                           colby=contrast,
                           legendPosition="right",
                           title=pca_plot_title,
                           subtitle=pca_plot_subtitle))
    dev.off()
  }
}

make_pairs_plot <- function(pca_data,
                            resultsdir,
                            datatype,
                            contrast,
                            comparison="Case_Control",
                            width=10,
                            height=10) {

  pca_pairsplot_file_name <- paste0(resultsdir,
                                    "TaxGen_DGE_PCA_pairsplot_",
                                    datatype,
                                    "_",
                                    comparison)
  pca_pairsplot_file_png <- paste0(pca_pairsplot_file_name, ".png")
  pca_pairsplot_file_pdf <- paste0(pca_pairsplot_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  pca_pairsplot_title <- paste0("PCA pairsplot ",
                                comparison_title)

  png(pca_pairsplot_file_png, width=width, height=height, units="in", res=600)
  print(pairsplot(pca_data,
                  colby=contrast,
                  title=pca_pairsplot_title))
  dev.off()

  pdf(pca_pairsplot_file_pdf, width=width, height=height)
  print(pairsplot(pca_data,
                  colby=contrast,
                  title=pca_pairsplot_title))
  dev.off() 
}

make_loadings_plot <- function(pca_data,
                               resultsdir,
                               datatype,
                               comparison="Case_Control",
                               width=10,
                               height=10) {

  pca_loadings_file_name <- paste0(resultsdir,
                                   "TaxGen_DGE_PCA_loadings_",
                                   datatype,
                                   "_",
                                   comparison)
  pca_loadings_file_png <- paste0(pca_loadings_file_name, ".png")
  pca_loadings_file_pdf <- paste0(pca_loadings_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  pca_loadings_title <- paste0("PCA loadings plot ",
                               comparison_title)
  pca_loadings_subtitle <- paste0(datatype, " transformation")

  png(pca_loadings_file_png, width=width, height=height, units="in", res=600)
  print(plotloadings(pca_data,
                     title=pca_loadings_title,
                     subtitle=pca_loadings_subtitle))
  dev.off()

  pdf(pca_loadings_file_pdf, width=width, height=height)
  print(plotloadings(pca_data,
                     title=pca_loadings_title,
                     subtitle=pca_loadings_subtitle))
  dev.off()
}

make_sampledist_plot <- function(res_data,
                                 resultsdir,
                                 datatype,
                                 comparison="Case_Control",
                                 width=10,
                                 height=10) {

  sampledist_file_name <- paste0(resultsdir,
                                 "TaxGen_DGE_sampledist_",
                                 datatype,
                                 "_",
                                 comparison)
  sampledist_file_png <- paste0(sampledist_file_name, ".png")
  sampledist_file_pdf <- paste0(sampledist_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  sampledist_title <- paste0("Sample distance heatmap ",
                             comparison_title)

  sampleDists <- dist(t(assay(res_data)))
  sampleDistMatrix <- as.matrix(sampleDists)
  colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)

  png(sampledist_file_png, width=width, height=height, units="in", res=600)
  pheatmap(sampleDistMatrix,
           clustering_distance_rows=sampleDists,
           clustering_distance_cols=sampleDists,
           col=colors,
           main=sampledist_title)
  dev.off()

  pdf(sampledist_file_pdf, width=width, height=height)
  pheatmap(sampleDistMatrix,
           clustering_distance_rows=sampleDists,
           clustering_distance_cols=sampleDists,
           col=colors,
           main=sampledist_title)
  dev.off()
}

make_volcano_plot <- function(res_data,
                              resultsdir,
                              comparison="Case_Control",
                              pCutoff=0.05,
                              FCcutoff=1.5,
                              width=10,
                              height=10) {

  volcano_plot_file_name <- paste0(resultsdir,
                            "TaxGen_DGE_VolcanoPlot_",
                            comparison)
  volcano_plot_file_png <- paste0(volcano_plot_file_name, ".png")
  volcano_plot_file_pdf <- paste0(volcano_plot_file_name, ".pdf")
  comparison_title <- gsub("_", " ", comparison)
  volcano_plot_title <- paste0("Volcano plot ",
                               comparison_title)

  p = EnhancedVolcano(res_data,
                      lab = rownames(res_data),
                      x = 'log2FoldChange',
                      y = 'padj',
                      pCutoff = pCutoff,
                      FCcutoff = FCcutoff,
		      ylab = bquote(~-Log[10] ~ italic(padj)),
                      title=volcano_plot_title,
                      subtitle="")
  
  png(volcano_plot_file_png, width=width, height=height, units="in", res=300)
  print(p)
  dev.off()

  pdf(volcano_plot_file_pdf, width=width, height=height)
  print(p)
  dev.off()
}

save_data_to_table <- function(data,
                               resultsdir,
                               description,
                               comparison,
			       id_column="gene_id",
                               ext=".tsv") {
  tsvfile <- paste0(resultsdir,
                    description,
                    comparison,
                    ext)
  df <- as.data.frame(data)
  auto_rownames <- identical(rownames(df), as.character(seq_len(nrow(df))))
  if (!is.null(rownames(df)) && !auto_rownames) {
    ids <- data.frame(rownames(df), stringsAsFactors=FALSE)
    colnames(ids) <- id_column
    df <- cbind(ids, df)
  }
  rownames(df) <- NULL

  write.table(df, file=tsvfile, sep="\t", row.names=FALSE, col.names=TRUE, quote=TRUE)

  invisible(tsvfile)

}

save_deg_summary_to_file <- function(data,
                                     resultsdir,
                                     comparison,
				     alpha=0.05,
                                     lfc_cutoff=1,
                                     lfc_type="shrunken (apeglm)") {
  no_up <- sum(data$padj < alpha & data$log2FoldChange > lfc_cutoff, na.rm=TRUE)
  up <- paste0("DEGs with padj < ", alpha, " & lfc > ", lfc_cutoff, ": ", no_up)
  no_down <-  sum(data$padj < alpha & data$log2FoldChange < -lfc_cutoff, na.rm=TRUE)
  down <- paste0("DEGs with padj < ", alpha, " & lfc < -", lfc_cutoff, ": ", no_down)

  sum_file <- paste0(resultsdir,
                     "TaxGen_summary_",
                     comparison,
		     ".txt")
  sink(sum_file)
  summary(data, alpha=alpha)
  cat("\n")
  cat(paste0("log2FoldChange type: ", lfc_type))
  cat("\n")
  cat(up)
  cat("\n")
  cat(down)
  cat("\n")
  sink()
}

save_to_object <- function(data,
                           description,
                           resultsdir,
                           comparison) {
  rdsfile <- paste0(resultsdir,
                    description,
                    comparison,
                    ".rds")
  saveRDS(data, file = rdsfile)
}
