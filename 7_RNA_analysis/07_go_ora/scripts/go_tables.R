#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: Build the gene-level GO tables of ONE haplotype for
#          clusterProfiler::enricher() from the EnTAP GO annotation.
# Author:  Malte Mader
# Input:   1 go_tsv       EnTAP GO annotation, one row per transcript and GO
#                         term (query_sequence, go_id, go_term, category)
#          2 term2gene    output: TERM2GENE table (go_id, gene_id), .tsv.gz
#          3 terms        output: TERM2NAME table (go_id, go_term, category)
# Output:  term2gene: one row per GO term and gene
#          terms:     one row per GO term
# Steps:   1. read the annotation, check columns and transcript IDs
#             (g<N>.t<M>)
#          2. transcript -> gene (strip ".t<M>"), drop duplicate
#             term-gene pairs: every gene counts once per term, regardless
#             of its number of isoforms
#          3. one name and category per GO term; abort if a term has more
#             than one
# Tools:   R 4.5.0, data.table
# Modules: R/4.5.0
# Usage:   Rscript go_tables.R <go_tsv> <term2gene.tsv.gz> <terms.tsv>
#          (normally via scripts/go_tables.sh <hap>)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3)
  stop("Usage: go_tables.R <go_tsv> <term2gene.tsv.gz> <terms.tsv>")
go_tsv <- args[1]; term2gene_out <- args[2]; terms_out <- args[3]
if (!file.exists(go_tsv)) stop("input missing: ", go_tsv)

go <- fread(go_tsv, sep = "\t", header = TRUE, quote = "", colClasses = "character")
needed <- c("query_sequence", "go_id", "go_term", "category")
missing <- setdiff(needed, names(go))
if (length(missing) > 0) stop("columns missing in ", go_tsv, ": ", paste(missing, collapse = ", "))

bad_ids <- go[!grepl("^g[0-9]+\\.t[0-9]+$", query_sequence), unique(query_sequence)]
if (length(bad_ids) > 0)
  stop(length(bad_ids), " transcript IDs do not match g<N>.t<M>, e.g. ", bad_ids[1])

go[, gene_id := sub("\\.t[0-9]+$", "", query_sequence)]

term2gene <- unique(go[, .(go_id, gene_id)])
setorder(term2gene, go_id, gene_id)

terms <- unique(go[, .(go_id, go_term, category)])
dup_terms <- terms[duplicated(go_id), unique(go_id)]
if (length(dup_terms) > 0)
  stop(length(dup_terms), " GO terms have more than one name or category, e.g. ", dup_terms[1])
setorder(terms, go_id)

fwrite(term2gene, term2gene_out, sep = "\t")
fwrite(terms, terms_out, sep = "\t", quote = FALSE)

message(sprintf("%d transcripts -> %d genes; %d GO terms; %d term-gene pairs (%d term-transcript rows)",
                uniqueN(go$query_sequence), uniqueN(go$gene_id), nrow(terms),
                nrow(term2gene), nrow(unique(go[, .(go_id, query_sequence)]))))
