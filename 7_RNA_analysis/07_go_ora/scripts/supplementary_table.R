#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: Supplementary Table 3: all GTF rows (gene, transcript, exon, CDS,
#          ...) of the haplotype-specific genes of all haplotypes in one
#          table, contigs renamed to the assembly labels of the publication.
# Author:  Malte Mader
# Input:   1 out_dir      output directory (must exist)
#          2 params.tsv   key/value from supplementary_table.sh (S3_*); this
#                         script appends counts and package versions
#          3.. haplotypes "<hap>|<label>|<contig_prefix>|<gene list>|<gtf>"
#                         in table order
# Output:  <out_dir>/supplementary_table_s3.tsv
#          <out_dir>/supplementary_table_s3_excel.txt
#          <out_dir>/supplementary_table_s3_counts.tsv
#          <out_dir>/supplementary_table_s3_removed_genes.tsv (S3_OLD_TABLE)
# Steps:   1. per haplotype: parse the gene ID of every GTF row (gene rows:
#             bare ID "g309", transcript rows "g309.t1", all other rows
#             'gene_id "g309"') and keep the rows whose gene ID is in the
#             gene list (exact comparison of whole IDs, no substring match)
#          2. check: exactly one gene row per listed gene
#          3. rename the contig prefix (B236-h1 -> Tb_female-h1, ...);
#             contigs without the prefix (e.g. h1tg002190l) are kept
#          4. optional (S3_OLD_TABLE): the new table must equal the old table
#             restricted to the haplotype-specific genes; removed genes are
#             listed and classified as prefix matches (ID starts with the ID
#             of a haplotype-specific gene of the same haplotype)
#          5. write the table twice: GTF values unchanged, and in the layout
#             of the Excel text export of the earlier table (CRLF, score with
#             decimal comma and without trailing zeros, attribute column in
#             double quotes with inner quotes doubled)
# Tools:   R 4.5.0, data.table
# Modules: R/4.5.0
# Usage:   Rscript supplementary_table.R <out_dir> <params.tsv> "fh1|Tb_female-h1|B236-h1|<list>|<gtf>" ...
#          (normally via scripts/supplementary_table.sh)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: supplementary_table.R <out_dir> <params.tsv> <hap|label|prefix|list|gtf> ...")
out_dir <- args[1]; params_tsv <- args[2]; hap_args <- args[-(1:2)]
if (!dir.exists(out_dir)) stop("output directory missing: ", out_dir)

params <- read.delim(params_tsv, colClasses = "character", na.strings = character(0))
param <- function(k) {
  v <- params$value[params$key == k]
  if (length(v) != 1) stop("parameter missing in ", params_tsv, ": ", k)
  v
}
title     <- param("S3_TITLE")
old_table <- param("S3_OLD_TABLE")

haps <- rbindlist(lapply(strsplit(hap_args, "|", fixed = TRUE), function(p) {
  if (length(p) != 5) stop("haplotype argument must have 5 fields: ", paste(p, collapse = "|"))
  data.table(hap = p[1], label = p[2], prefix = p[3], list = p[4], gtf = p[5])
}))

gtf_columns <- c("assembly/chromosome", "source", "type", "start", "end",
                 "score", "strand", "frame", "attribute")

gtf_gene_id <- function(type, attribute) {
  id <- ifelse(type == "gene", attribute,
        ifelse(type == "transcript", sub("\\.t\\d+$", "", attribute),
               sub('^.*gene_id "([^"]+)".*$', "\\1", attribute)))
  bad <- !grepl("^g\\d+$", id)
  if (any(bad)) stop("gene ID not parseable in ", sum(bad), " rows, e.g.: ",
                     paste(head(attribute[bad], 3), collapse = " | "))
  id
}
gene_order <- function(ids) order(as.integer(sub("^g", "", ids)))

# --- 1.-3. Rows of the haplotype-specific genes ----------------------------------
tables <- list(); counts <- list(); genes <- list()
for (i in seq_len(nrow(haps))) {
  h <- haps[i]
  gene_list <- readLines(h$list)
  if (anyDuplicated(gene_list) || !all(grepl("^g\\d+$", gene_list))) {
    stop(h$list, ": duplicated or malformed gene IDs")
  }
  gtf <- fread(h$gtf, sep = "\t", header = FALSE, quote = "", colClasses = "character")
  if (ncol(gtf) != 9L) stop(h$gtf, ": expected 9 columns, found ", ncol(gtf))
  setnames(gtf, gtf_columns)
  sel <- gtf[gtf_gene_id(type, attribute) %in% gene_list]

  gene_rows <- sel[type == "gene", attribute]
  if (anyDuplicated(gene_rows) || !setequal(gene_rows, gene_list)) {
    stop(h$hap, ": ", length(unique(gene_rows)), " GTF gene rows for ",
         length(gene_list), " listed genes")
  }
  sel[, `assembly/chromosome` := sub(paste0("^", h$prefix, "(?=-|$)"), h$label,
                                     `assembly/chromosome`, perl = TRUE)]
  tables[[h$hap]] <- sel
  genes[[h$hap]]  <- data.table(hap = h$hap, gene_id = gene_list)
  counts[[h$hap]] <- data.table(haplotype = h$hap, assembly = h$label,
                                n_genes = length(gene_list),
                                n_transcripts = sum(sel$type == "transcript"),
                                n_rows = nrow(sel))
  message(h$hap, ": ", length(gene_list), " genes, ", nrow(sel), " GTF rows")
}
new_table <- rbindlist(tables)
counts    <- rbindlist(counts)
genes     <- rbindlist(genes)

# --- 4. Optional cross-check against the earlier table -----------------------------
if (nzchar(old_table)) {
  old_lines <- sub("\r$", "", readLines(old_table))[-(1:2)]
  old <- as.data.table(do.call(rbind, strsplit(old_lines, "\t", fixed = TRUE)))
  if (ncol(old) != 9L) stop(old_table, ": expected 9 columns")
  setnames(old, gtf_columns)
  quoted <- grepl('^".*"$', old$attribute)
  old$attribute[quoted] <- gsub('""', '"', substr(old$attribute[quoted], 2,
                                                  nchar(old$attribute[quoted]) - 1), fixed = TRUE)
  old[, score := sub(",", ".", score, fixed = TRUE)]
  old_id <- gtf_gene_id(old$type, old$attribute)

  # haplotype of an old row: assembly label; contigs without label via the
  # contig names of the new table
  old_hap <- rep(NA_character_, nrow(old))
  for (i in seq_len(nrow(haps))) {
    old_hap[startsWith(old$`assembly/chromosome`, haps$label[i])] <- haps$hap[i]
  }
  contig_hap <- unique(rbindlist(lapply(names(tables), function(h)
    data.table(contig = tables[[h]]$`assembly/chromosome`, hap = h))))
  miss <- is.na(old_hap)
  old_hap[miss] <- contig_hap$hap[match(old$`assembly/chromosome`[miss], contig_hap$contig)]
  if (anyNA(old_hap)) stop(old_table, ": haplotype of ", sum(is.na(old_hap)), " rows unknown")

  keep <- paste(old_hap, old_id) %in% paste(genes$hap, genes$gene_id)
  kept <- old[keep]
  same <- nrow(kept) == nrow(new_table) &&
    all(kept[, !"score"] == new_table[, !"score"]) &&
    identical(kept$score == ".", new_table$score == ".") &&
    isTRUE(all.equal(suppressWarnings(as.numeric(kept$score)),
                     suppressWarnings(as.numeric(new_table$score))))
  if (!same) stop("new table is not the old table restricted to the haplotype-specific genes")

  removed <- unique(data.table(hap = old_hap[!keep], gene_id = old_id[!keep]))
  removed[, prefix_match := mapply(function(h, id) {
    ok <- genes$gene_id[genes$hap == h]
    any(startsWith(id, ok) & nchar(id) > nchar(ok))
  }, hap, gene_id)]
  removed <- removed[order(match(hap, haps$hap), as.integer(sub("^g", "", gene_id)))]
  fwrite(removed, file.path(out_dir, "supplementary_table_s3_removed_genes.tsv"), sep = "\t")

  old_counts <- unique(data.table(hap = old_hap, gene_id = old_id))[, .(n_genes_old_table = .N), by = hap]
  rem_counts <- removed[, .(n_genes_removed = .N, n_removed_prefix_matches = sum(prefix_match)), by = hap]
  counts <- merge(counts, old_counts, by.x = "haplotype", by.y = "hap", all.x = TRUE, sort = FALSE)
  counts <- merge(counts, rem_counts, by.x = "haplotype", by.y = "hap", all.x = TRUE, sort = FALSE)
  for (col in c("n_genes_removed", "n_removed_prefix_matches")) set(counts, which(is.na(counts[[col]])), col, 0L)
  message("cross-check passed: new table = old table without ", nrow(removed),
          " genes (", sum(removed$prefix_match), " prefix matches)")
}
counts <- counts[match(haps$hap, haplotype)]

# --- 5. Output ---------------------------------------------------------------------
title_line  <- paste(c(title, rep("", length(gtf_columns) - 1L)), collapse = "\t")
header_line <- paste(gtf_columns, collapse = "\t")

writeLines(c(title_line, header_line, do.call(paste, c(new_table, sep = "\t"))),
           file.path(out_dir, "supplementary_table_s3.tsv"))

excel <- copy(new_table)
num <- grepl("^-?\\d+(\\.\\d+)?$", excel$score)
excel$score[num] <- sub(".", ",", sub("\\.$", "", sub("(\\.\\d*?)0+$", "\\1", excel$score[num])), fixed = TRUE)
q <- grepl('"', excel$attribute, fixed = TRUE)
excel$attribute[q] <- paste0('"', gsub('"', '""', excel$attribute[q], fixed = TRUE), '"')
con <- file(file.path(out_dir, "supplementary_table_s3_excel.txt"), open = "wb")
writeLines(c(title_line, header_line, do.call(paste, c(excel, sep = "\t"))), con, sep = "\r\n")
close(con)

fwrite(counts, file.path(out_dir, "supplementary_table_s3_counts.tsv"), sep = "\t")

params <- rbind(params, data.frame(
  key   = c(paste0("n_genes_", counts$haplotype), "n_rows_total",
            "R_version", "data.table_version"),
  value = c(counts$n_genes, nrow(new_table),
            paste(R.version$major, R.version$minor, sep = "."),
            as.character(packageVersion("data.table")))))
write.table(params, params_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
print(counts)
