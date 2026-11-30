#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=120GB
#SBATCH --job-name=01_star_mapping
#SBATCH --output 01_star_mapping-%J.out
#SBATCH --error 01_star_mapping-%J.err
# ---------------------------------------------------------------------------
# Purpose: Slurm array wrapper for scripts/star_mapping_multifile.sh: maps
#          the RNA-seq reads of one sample (array task = line number in
#          metadata/rna_<run>/output_names.txt) to one haplotype assembly.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = run (run1 | run2)
#          --array = 1-<number of samples> (run1: 23, run2: 21), must be
#          given on the sbatch command line (see Usage)
# Output:  see scripts/star_mapping_multifile.sh; Slurm logs
#          01_star_mapping-<jobid>.out/.err in the submit directory
# Steps:   1. check the arguments and the array task id
#          2. determine the directory of this wrapper via scontrol (Slurm
#             runs a copy of the script from its spool directory)
#          3. run the worker for sample ${SLURM_ARRAY_TASK_ID}
# Tools:   scontrol
# Modules: none in the wrapper (STAR/2.7.11a and samtools/1.22.1 are loaded
#          by the worker)
# Usage:   sbatch --array=1-$(wc -l < ../metadata/rna_run1/output_names.txt) 02_star_mapping.cmd fh1 run1
#          sbatch --array=1-$(wc -l < ../metadata/rna_run2/output_names.txt) 02_star_mapping.cmd fh1 run2
#          (run from within 01_rnaseq_expression/)
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?Haplotype missing: sbatch --array=1-<n> 02_star_mapping.cmd <fh1|fh2|mh1|mh2> <run1|run2>}"
RUN="${2:?Run missing: sbatch --array=1-<n> 02_star_mapping.cmd <fh1|fh2|mh1|mh2> <run1|run2>}"
if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
  echo "ERROR: no array task id; submit with sbatch --array=1-<number of samples>" >&2
  exit 1
fi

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

"${SCRIPTDIR}/scripts/star_mapping_multifile.sh" "${HAP}" "${RUN}" "${SLURM_ARRAY_TASK_ID}"
