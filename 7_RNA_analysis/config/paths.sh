#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Site-specific paths for the whole repository. This is the ONLY
#          file that has to be edited to run the pipelines on another
#          system. Every pipeline configuration (<pipeline>/00_config.sh)
#          sources it.
# Author:  Malte Mader
# Input:   none
# Output:  shell variables only
# Usage:   source config/paths.sh      (done by every 00_config.sh)
#
# Every variable can be overridden from the environment, e.g.
#   RESULTS_ROOT=/scratch/taxus bash 06_figure/scripts/figure_haplotype.sh fh1
# ---------------------------------------------------------------------------

# Repository root, derived from the location of this file.
TAXPUB_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TAXPUB_METADATA="${TAXPUB_ROOT}/metadata"

# Root of the input data (raw reads, DNA-seq BAMs, assemblies, liftoff
# results). The defaults below assume the layout
#   ${INPUT_ROOT}/rnaseq_raw/<run>/01.RawData/
#   ${INPUT_ROOT}/dnaseq_bams/<hap>/
#   ${INPUT_ROOT}/references/<hap>/
#   ${INPUT_ROOT}/liftoff/
# Every single directory can also be set individually (see below).
INPUT_ROOT="${INPUT_ROOT:-${TAXPUB_ROOT}/input}"

# --- Output -----------------------------------------------------------------
# All results are written below RESULTS_ROOT, one sub-directory per pipeline
# (same name as the pipeline directory in this repository).
RESULTS_ROOT="${RESULTS_ROOT:-${TAXPUB_ROOT}/results}"

# Results of pipeline 01 (RNA-seq expression). Layout:
#   ${EXPR_RESULTS}/star_index/<hap>/
#   ${EXPR_RESULTS}/<HapDir>/<run>/03_deseq2/
# with HapDir = FemaleHap1 | FemaleHap2 | MaleHap1 | MaleHap2 (see
# config/haplotypes.sh) and run = run1 (June) | run2 (July).
EXPR_RESULTS="${EXPR_RESULTS:-${RESULTS_ROOT}/01_rnaseq_expression}"

# STAR mappings (pipeline 01). Defaults to the results of pipeline 01; can be
# pointed to an existing set of mappings so that the downstream pipelines can
# be re-run without re-mapping. Layout below this directory:
#   <HapDir>/<run>/01_mapping/<sample>/<sample>_Aligned.sortedByCoord.out.bam
#   <HapDir>/<run>/01_mapping/<sample>/<sample>_ReadsPerGene.out.tab
MAPPING_ROOT="${MAPPING_ROOT:-${EXPR_RESULTS}}"

# --- Raw data ---------------------------------------------------------------
# RNA-seq reads as delivered by the sequencing provider (run1 = June harvest,
# run2 = July harvest). Directory that contains one sub-directory per sample
# ("01.RawData" of the delivery).
RNA_RAW_RUN1="${RNA_RAW_RUN1:-${INPUT_ROOT}/rnaseq_raw/run1/01.RawData}"
RNA_RAW_RUN2="${RNA_RAW_RUN2:-${INPUT_ROOT}/rnaseq_raw/run2/01.RawData}"
# Directory with one uniformly named symlink per FASTQ file
# (<FASTQ_ROOT>/run1/*.fastq.gz, <FASTQ_ROOT>/run2/*.fastq.gz), created by
# 01_rnaseq_expression/00_prepare_fastq.sh.
FASTQ_ROOT="${FASTQ_ROOT:-${RESULTS_ROOT}/fastq}"

# Whole-genome DNA-seq: duplicate-marked BAM files (bwa-mem2 + MarkDuplicates),
# one per individual and haplotype assembly, named <library>_MKDUP.bam with a
# .csi index. These were produced by a separate read-mapping pipeline and are
# an input to this repository.
DNA_BAM_DIR_FH1="${DNA_BAM_DIR_FH1:-${INPUT_ROOT}/dnaseq_bams/fh1}"
DNA_BAM_DIR_FH2="${DNA_BAM_DIR_FH2:-${INPUT_ROOT}/dnaseq_bams/fh2}"
DNA_BAM_DIR_MH1="${DNA_BAM_DIR_MH1:-${INPUT_ROOT}/dnaseq_bams/mh1}"
DNA_BAM_DIR_MH2="${DNA_BAM_DIR_MH2:-${INPUT_ROOT}/dnaseq_bams/mh2}"

# --- Reference assemblies and annotation -----------------------------------
# One directory per haplotype assembly containing the genome FASTA
# (vpTaxBacc_<individual>_hap<n>.fa), the gene models
# (<hap>_tsebra_combined_renamed.gtf) and the functional annotation
# (<hap>_annotated_without_contam.tsv) with its GO terms
# (<hap>_annotated_without_contam_gene_ontology_terms.tsv). File names:
# config/haplotypes.sh.
REF_DIR_FH1="${REF_DIR_FH1:-${INPUT_ROOT}/references/fh1}"
REF_DIR_FH2="${REF_DIR_FH2:-${INPUT_ROOT}/references/fh2}"
REF_DIR_MH1="${REF_DIR_MH1:-${INPUT_ROOT}/references/mh1}"
REF_DIR_MH2="${REF_DIR_MH2:-${INPUT_ROOT}/references/mh2}"

# --- Gene liftover between the haplotypes (pipeline 07) ---------------------
# liftoff of the gene models of every haplotype onto the three other
# assemblies. Layout below this directory (<x>, <y> = f1 | f2 | m1 | m2):
#   <x>_annotation_list_genes.renamed.txt              all genes of <x>
#   <x>_vs_<y>.0.5/<x>_vs_<y>_mapped.genes.list.txt    genes of <x> mapped to <y>
# Only needed to re-derive the haplotype-specific gene lists that are stored
# in 07_go_ora/data/ (step 01 of 07_go_ora).
CORE_GENES_DIR="${CORE_GENES_DIR:-${INPUT_ROOT}/liftoff}"

# --- Software ---------------------------------------------------------------
# Software is loaded through the lmod module system (module names and versions
# are set in the pipeline configurations). R packages are installed in a
# user library (empty = R's default library paths); Picard is called as
# ${PICARD_JAR_BASE}/picard/<version>/picard.jar (see
# 03_rnaseq_bam_processing/00_config.sh).
R_LIBS_USER_DIR="${R_LIBS_USER_DIR:-${R_LIBS_USER:-}}"
PICARD_JAR_BASE="${PICARD_JAR_BASE:-/path/to/software}"
