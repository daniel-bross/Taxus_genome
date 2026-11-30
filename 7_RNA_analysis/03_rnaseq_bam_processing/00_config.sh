#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the RNA-seq BAM processing pipeline for
#          the four target regions of one haplotype assembly: AGL11 and the
#          two MADS-box transcription factor 23 paralogs (candidates) and an
#          alpha-1,2-mannosyltransferase (negative control).
#          Also sourced by the downstream configurations of
#          04_ase_allele_counts and 06_figure.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  shell variables only, no files
# Usage:   source 00_config.sh fh1
# Modules: none (module names are only defined here)
# ---------------------------------------------------------------------------

HAP="${1:-}"

# PROJECT_HOME is derived from the location of this file, so the pipeline
# works unchanged in any checkout.
PROJECT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Site-specific paths (config/paths.sh) and haplotype-specific reference
# files and gene IDs (config/haplotypes.sh). Aborts on an unknown haplotype.
source "${PROJECT_HOME}/../config/haplotypes.sh" "${HAP}" || { return 1 2>/dev/null || exit 1; }

PROJECT_DATA=${RESULTS_ROOT}/03_rnaseq_bam_processing

# Expected values for the sanity checks:
#   EXPECT_AGL11, EXPECT_MADS, EXPECT_CTRL  gene IDs that target_regions.sh
#     must resolve from the DGE table (abort on mismatch);
#   EXPECT_DICT_SQ  number of contigs in the .fai, i.e. the expected number
#     of @SQ lines in the sequence dictionary.
EXPECT_AGL11="${GENE_AGL11}"
EXPECT_MADS="${GENE_MADS}"
EXPECT_CTRL="${GENE_CTRL}"
case "${HAP}" in
  fh1) EXPECT_DICT_SQ=408 ;;
  fh2) EXPECT_DICT_SQ=266 ;;
  mh1) EXPECT_DICT_SQ=100 ;;
  mh2) EXPECT_DICT_SQ=87 ;;
esac

# --- Inputs (read only) -----------------------------------------------------
SRC_FASTA=${REF_FASTA_SRC}
SRC_GTF=${GTF_SRC}
# Unfiltered DGE result table of this haplotype (~21,000 genes, pipeline 01,
# June harvest). It is the only source used to resolve the target genes.
# Deliberately the unfiltered table: the negative control is by definition
# not differentially expressed and is missing from every filtered table.
DEG_TABLE=${EXPR_RESULTS}/${HAP_DIR}/run1/03_deseq2/TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv
# STAR mappings: ${MAP_SRC_DIR}/<run>/01_mapping/<sample>/<sample>_Aligned.sortedByCoord.out.bam
MAP_SRC_DIR=${MAPPING_ROOT}/${HAP_DIR}
SAMPLE_SHEET=${TAXPUB_METADATA}/rna_sample_sheet.tsv
META_RUN1=${TAXPUB_METADATA}/rna_run1/output_names.txt
META_RUN2=${TAXPUB_METADATA}/rna_run2/output_names.txt

# --- Outputs ----------------------------------------------------------------
DATA_DIR=${PROJECT_HOME}/data
OUT_BASE=${PROJECT_DATA}/${HAP}
REF_DIR=${OUT_BASE}/01_ref
REF=${REF_DIR}/${HAP}.fa
SUBSET_DIR=${OUT_BASE}/03_subset
MKDUP_DIR=${OUT_BASE}/04_markdup
MERGED_DIR=${OUT_BASE}/05_merged
SPLITN_DIR=${OUT_BASE}/06_splitncigar
TARGETS_BED=${DATA_DIR}/${HAP}_targets.bed
EXONS_BED=${DATA_DIR}/${HAP}_exons.bed
GENES_TSV=${DATA_DIR}/${HAP}_genes.tsv

# --- Parameters -------------------------------------------------------------
PAD=1000            # flank added on each side of the gene locus, in bp

# JVM heap for GATK and Picard. The BAMs are reduced to the four target
# regions (0.6-0.7 Mb per haplotype) before any Java tool runs, so 4g is
# ample; it also stays below the 7 GiB memory limit that the login node
# imposes on all interactive sessions together (exceeding it kills the JVM
# without a stack trace and leaves an empty output file).
JAVA_MEM=4g

# --- Modules ----------------------------------------------------------------
MOD_SAMTOOLS=samtools/1.22.1
MOD_PICARD=picard/3.1.0
MOD_GATK=GATK/4.4.0.0
# Derived from MOD_PICARD so that the module version and the JAR that is
# actually called (java -jar ${PICARD_JAR}) cannot diverge.
PICARD_JAR=${PICARD_JAR_BASE}/${MOD_PICARD}/picard.jar
