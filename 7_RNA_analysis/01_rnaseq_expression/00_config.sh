#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Configuration of the RNA-seq expression pipeline (STAR mapping,
#          DESeq2 female vs. male) for one haplotype assembly
#          and one sequencing run.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = run (run1 = June harvest | run2 = July harvest); optional,
#               only needed by the run-specific steps (mapping, DESeq2)
# Output:  shell variables only
# Tools:   none
# Modules: none (module names are defined here, loaded by the workers)
# Usage:   source 00_config.sh fh1 run1
#          source 00_config.sh fh1          (STAR index only)
# ---------------------------------------------------------------------------

HAP="${1:-}"
RUN="${2:-}"

# Pipeline directory = directory of this file.
PIPELINE_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Reference files (REF_FASTA_SRC, GTF_SRC, ANNO_TSV_SRC), HAP_DIR and all
# site-specific paths (EXPR_RESULTS, MAPPING_ROOT, FASTQ_ROOT, ...).
source "${PIPELINE_HOME}/../config/haplotypes.sh" "${HAP}" || { return 1 2>/dev/null || exit 1; }

# --- Software ----------------------------------------------------------------
MOD_STAR=STAR/2.7.11a
MOD_SAMTOOLS=samtools/1.22.1
MOD_R=R/4.5.0

# --- STAR --------------------------------------------------------------------
STAR_THREADS=10
# Read length of the libraries (2 x 150 bp), used as --sjdbOverhang.
READLENGTH=150
# Genome index of this haplotype (01_star_index.cmd).
STAR_INDEX_DIR="${EXPR_RESULTS}/star_index/${HAP}/"
STAR_INDEX_TMP="${EXPR_RESULTS}/star_index/tmp_${HAP}/"

# --- Sample sheet --------------------------------------------------------------
# Columns: individual_id rna_sample_id sex June July (June/July = 1 if the
# individual was sampled in that harvest).
SAMPLE_SHEET="${TAXPUB_METADATA}/rna_sample_sheet.tsv"

# --- Run-specific settings ---------------------------------------------------
if [ -n "${RUN}" ]; then
  case "${RUN}" in
    # run1 (June): all individuals of the sample sheet are used.
    run1) DESEQ2_SAMPLE_FILTER=none ;;
    # run2 (July): only individuals with July == 1 (BK_27 and BK_30 were not
    # sampled in July).
    run2) DESEQ2_SAMPLE_FILTER=July ;;
    *)    echo "ERROR: unknown run '${RUN}' (expected run1 | run2)" >&2
          return 1 2>/dev/null || exit 1 ;;
  esac

  # Per-sample input lists (one line per sample, same order in all files):
  #   fastq_R1.txt / fastq_R2.txt  comma-separated FASTQ file names
  #   readgroups.txt               STAR --outSAMattrRGline value
  #   output_names.txt             sample name (STAR output prefix)
  RUN_META_DIR="${TAXPUB_METADATA}/rna_${RUN}/"
  FASTQ_DIR="${FASTQ_ROOT}/${RUN}/"

  MAPPING_DIR="${MAPPING_ROOT}/${HAP_DIR}/${RUN}/01_mapping/"
  DESEQ2_DIR="${EXPR_RESULTS}/${HAP_DIR}/${RUN}/03_deseq2/"
  N_SAMPLES=$(wc -l < "${RUN_META_DIR}output_names.txt")
fi
