#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --job-name=03_deseq2
#SBATCH --output 03_deseq2-%J.out
#SBATCH --error 03_deseq2-%J.err
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for the DESeq2 analysis (female vs. male) of one
#          haplotype assembly and one run: runs scripts/01_deseq2.R,
#          scripts/02_merge_deg_with_anno.R and scripts/03_create_lists.R.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = run (run1 = June | run2 = July)
#          ${MAPPING_ROOT}/<HapDir>/<run>/01_mapping/*/*_ReadsPerGene.out.tab
#          metadata/rna_sample_sheet.tsv
#          ${ANNO_TSV_SRC}, ${GTF_SRC} (config/haplotypes.sh)
# Output:  ${EXPR_RESULTS}/<HapDir>/<run>/03_deseq2/ (see the R scripts);
#          Slurm logs 03_deseq2-<jobid>.out/.err in the submit directory
# Steps:   1. check the arguments
#          2. determine the directory of this wrapper via scontrol (Slurm
#             runs a copy of the script from its spool directory)
#          3. DESeq2 -> annotation -> gene lists with coordinates
# Tools:   scontrol, R 4.5.0 (packages from ${R_LIBS_USER_DIR})
# Modules: R/4.5.0
# Usage:   sbatch 03_deseq2.cmd fh1 run1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?Haplotype missing: sbatch 03_deseq2.cmd <fh1|fh2|mh1|mh2> <run1|run2>}"
RUN="${2:?Run missing: sbatch 03_deseq2.cmd <fh1|fh2|mh1|mh2> <run1|run2>}"

if [ -n "${SLURM_JOB_ID:-}" ]; then
  # "|| true": with set -e/pipefail an unreachable slurmctld would otherwise
  # end the script before the fallback is used.
  SUBMITTED=$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | tr ' ' '\n' | sed -n 's/^Command=//p' | head -1) || true
  if [ -n "${SUBMITTED}" ] && [ -e "${SUBMITTED}" ]; then
    SCRIPTDIR="$(cd "$(dirname "${SUBMITTED}")" && pwd)"
  else
    SCRIPTDIR="${SLURM_SUBMIT_DIR:-.}"
  fi
else
  SCRIPTDIR="$(cd "$(dirname "$0")" && pwd)"
fi

# 00_config.sh and the lmod "module" function are not written for "set -u".
set +u
source "${SCRIPTDIR}/00_config.sh" "${HAP}" "${RUN}"

module purge
module load ${MOD_R}
export R_LIBS_USER="${R_LIBS_USER_DIR}"

if [ ! -d "${MAPPING_DIR}" ]; then
  echo "ERROR: mapping directory ${MAPPING_DIR} does not exist" >&2
  exit 1
fi

date
Rscript "${SCRIPTDIR}/scripts/01_deseq2.R" "${MAPPING_DIR}" "${DESEQ2_DIR}" "${SAMPLE_SHEET}" "${DESEQ2_SAMPLE_FILTER}"
Rscript "${SCRIPTDIR}/scripts/02_merge_deg_with_anno.R" "${DESEQ2_DIR}" "${ANNO_TSV_SRC}"
Rscript "${SCRIPTDIR}/scripts/03_create_lists.R" "${DESEQ2_DIR}" "${GTF_SRC}"
date

module purge
