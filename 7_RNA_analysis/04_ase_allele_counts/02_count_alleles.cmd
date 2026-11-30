#!/bin/bash
#SBATCH --job-name=ase02_count
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --array=1-10
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 02 (allele counting), array over the
#          individuals in data/individuals.tsv (index = line - 1). The array
#          range 1-10 must match EXPECT_N_IND; the worker checks the index
#          against the table and aborts otherwise.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2), SLURM_ARRAY_TASK_ID =
#          individual index; all file inputs see scripts/count_alleles.sh
# Output:  see scripts/count_alleles.sh
# Steps:   1. check the haplotype argument and the array index
#          2. determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script in its spool directory, "$0" is useless there)
#          3. call the worker with the index
# Tools:   scontrol (job path), sed; the analysis tools are loaded by the
#          worker
# Modules: none (count_alleles.sh loads bcftools/1.22 and samtools/1.22.1
#          itself)
# Usage:   sbatch 02_count_alleles.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype missing: sbatch 02_count_alleles.cmd <fh1|fh2|mh1|mh2>}"
IDX="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID missing - this wrapper is an array job}"

# Under Slurm SCRIPTDIR must NOT be derived from "$0": Slurm copies the
# script to the slurmd spool directory and runs the copy. scontrol
# knows the path the script was submitted from; SLURM_SUBMIT_DIR is only the
# fallback.
if [ -n "${SLURM_JOB_ID:-}" ]; then
  # "|| true": a failing command substitution would end the script under
  # "set -e"/"pipefail" (e.g. slurmctld not reachable) and the fallback below
  # would never be reached.
  SUBMITTED=$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | tr ' ' '\n' | sed -n 's/^Command=//p' | head -1) || true
  if [ -n "${SUBMITTED}" ] && [ -e "${SUBMITTED}" ]; then
    SCRIPTDIR="$(cd "$(dirname "${SUBMITTED}")" && pwd)"
  else
    SCRIPTDIR="${SLURM_SUBMIT_DIR:-.}"
  fi
else
  SCRIPTDIR="$(cd "$(dirname "$0")" && pwd)"
fi
if [ ! -r "${SCRIPTDIR}/00_config.sh" ]; then
  echo "ERROR: '${SCRIPTDIR}' contains no 00_config.sh (under Slurm \$0 points to the spool directory)." >&2
  exit 1
fi

"${SCRIPTDIR}/scripts/count_alleles.sh" "${HAP}" "${IDX}"
