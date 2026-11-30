#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the GO over-representation pipeline
#          (GO terms enriched among the haplotype-specific genes) for ONE
#          haplotype. Sourced by every worker and wrapper of this pipeline.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  shell variables only (no files)
# Steps:   1. read config/haplotypes.sh (sets REF_SRC_DIR, RESULTS_ROOT,
#             CORE_GENES_DIR, R_LIBS_USER_DIR)
#          2. set the own paths, parameters and modules
# Tools:   none
# Modules: none (module names are only defined)
# Usage:   source 00_config.sh fh1
#
# Environment: the ORA_* parameters below can be set before sourcing and
#          then take precedence over the defaults. The values actually used
#          are written to the parameter table of step 03
#          (<hap>_go_ora_params.tsv).
# ---------------------------------------------------------------------------
HAP="${1:-}"
GO_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
GO_REPO_ROOT="$(cd "${GO_HOME}/.." && pwd)"

# --- 1. Haplotype configuration ----------------------------------------------
# An unknown haplotype makes haplotypes.sh return 1, which is passed on.
source "${GO_REPO_ROOT}/config/haplotypes.sh" "${HAP}" || { return 1 2>/dev/null || exit 1; }

# --- 2. This pipeline --------------------------------------------------------
PROJECT_HOME="${GO_HOME}"
PROJECT_DATA="${RESULTS_ROOT}/07_go_ora"
OUT_BASE=${PROJECT_DATA}/${HAP}
UNIQUE_DIR=${OUT_BASE}/01_unique_genes    # step 01: re-derived gene list
GO_TABLE_DIR=${OUT_BASE}/02_go_tables     # step 02: TERM2GENE / TERM2NAME
ORA_DIR=${OUT_BASE}/03_ora                # step 03: ORA tables and plots
COMPARE_DIR=${PROJECT_DATA}/04_compare    # step 04: all haplotypes together
EMAP_DIR=${PROJECT_DATA}/05_emap_figure   # step 05: combined enrichment maps
S3_DIR=${PROJECT_DATA}/06_supplementary_table  # step 06: Supplementary Table 3

# Haplotype-specific genes: genes of this haplotype that liftoff could not
# map to any of the three other assemblies. The list is part of the
# repository (data/), step 01 re-derives it from CORE_GENES_DIR and checks
# that both are identical.
UNIQUE_GENES_TXT=${GO_HOME}/data/${HAP}_unique_genes.txt

# Haplotype IDs used by the liftoff runs (f1 f2 m1 m2 instead of fh1 ...).
case "${HAP}" in
  fh1) LIFTOFF_ID=f1 ;;
  fh2) LIFTOFF_ID=f2 ;;
  mh1) LIFTOFF_ID=m1 ;;
  mh2) LIFTOFF_ID=m2 ;;
esac
LIFTOFF_ALL_IDS="f1 f2 m1 m2"
# Suffix of the liftoff result directories: liftoff defaults, i.e. minimum
# alignment coverage (-a) and sequence identity (-s) of 0.5, run with
# -exclude_partial.
LIFTOFF_RUN_SUFFIX="${LIFTOFF_RUN_SUFFIX:-0.5}"

# GO annotation of the gene models (EnTAP, contaminants removed), one row per
# transcript and GO term: query_sequence, go_id, go_term, category.
GO_TSV_SRC="${REF_SRC_DIR}/${HAP}_annotated_without_contam_gene_ontology_terms.tsv"
GO_TERM2GENE_TSV=${GO_TABLE_DIR}/${HAP}_go_term2gene.tsv.gz
GO_TERMS_TSV=${GO_TABLE_DIR}/${HAP}_go_terms.tsv

# ORA parameters (clusterProfiler::enricher). The universe is every gene of
# the haplotype with at least one GO annotation; the analysis runs on gene
# level (all isoforms of a gene count once per term).
ORA_PADJ="${ORA_PADJ:-0.05}"                 # Benjamini-Hochberg adjusted p value <
ORA_MIN_COUNT="${ORA_MIN_COUNT:-1}"          # haplotype-specific genes in the term >=
ORA_MIN_FOLD_ENRICHMENT="${ORA_MIN_FOLD_ENRICHMENT:-}"  # empty = no filter
ORA_MIN_GS_SIZE="${ORA_MIN_GS_SIZE:-10}"     # term size in the universe (enricher default)
ORA_MAX_GS_SIZE="${ORA_MAX_GS_SIZE:-500}"    # term size in the universe (enricher default)
ORA_SHOW_CATEGORY="${ORA_SHOW_CATEGORY:-20}" # terms per dot plot

# Combined enrichment-map figure (step 05): one panel per haplotype with at
# least two filtered terms. Nodes = the EMAP_SHOW_CATEGORY terms with the
# smallest p.adjust; edges = Jaccard similarity of their gene sets
# (enrichplot::pairwise_termsim) >= EMAP_MIN_SIMILARITY, as in emapplot().
EMAP_SHOW_CATEGORY="${EMAP_SHOW_CATEGORY:-15}"
EMAP_MIN_SIMILARITY="${EMAP_MIN_SIMILARITY:-0.2}"
EMAP_LABEL_WIDTH="${EMAP_LABEL_WIDTH:-22}"   # characters per label line
EMAP_SEED="${EMAP_SEED:-1}"                  # label placement (ggrepel)
EMAP_WIDTH_MM="${EMAP_WIDTH_MM:-180}"        # double column, as 06_figure
EMAP_HEIGHT_MM="${EMAP_HEIGHT_MM:-95}"
EMAP_DPI="${EMAP_DPI:-600}"
# Same font as the publication figure (06_figure); the script stops if
# fontconfig does not return it instead of silently falling back.
EMAP_FONT_FAMILY="${EMAP_FONT_FAMILY:-DejaVu Sans}"

# Supplementary Table 3 (step 06): all GTF rows (GTF_SRC of
# config/haplotypes.sh) of the haplotype-specific genes, contigs renamed to
# ASSEMBLY_LABEL. S3_TITLE is the first line of the table. S3_OLD_TABLE
# (optional) is an earlier version of the table in the same layout; if set,
# step 06 checks that the new table equals the old one restricted to the
# haplotype-specific genes and lists the removed genes (documents the
# correction of the grep -f prefix matches, see README).
S3_TITLE="${S3_TITLE:-Supplementary Table 3. Haplotype-specific genes}"
S3_OLD_TABLE="${S3_OLD_TABLE:-}"

# Paths INSIDE the repository are logged in the form "<repo>/..." so that
# the parameter table does not depend on where the repository is checked out.
go_repo_rel() {
  case "$1" in
    "${GO_REPO_ROOT}"/*) printf '<repo>/%s' "${1#"${GO_REPO_ROOT}"/}" ;;
    *)                   printf '%s' "$1" ;;
  esac
}

# Modules. R packages (clusterProfiler, enrichplot, data.table, ggplot2,
# stringr) are taken from R_LIBS_USER_DIR (config/paths.sh).
MOD_R=R/4.5.0
