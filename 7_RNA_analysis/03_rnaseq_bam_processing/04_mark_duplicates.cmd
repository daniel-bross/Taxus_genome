#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=12GB
#SBATCH --job-name=04_mark_duplicates
#SBATCH --output 04_mark_duplicates-%J.out
#SBATCH --error 04_mark_duplicates-%J.err
#SBATCH --array 1-44
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for scripts/mark_duplicates.sh: marks PCR and optical
#          duplicates in one run BAM per array task.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          SLURM_ARRAY_TASK_ID (1..44) = line number in data/subset_units.tsv
# Output:  see scripts/mark_duplicates.sh; Slurm log files
#          04_mark_duplicates-<jobid>.out/.err
#          in the submit directory
# Steps:   1. Determine SCRIPTDIR (directory of this wrapper) via scontrol
#          2. Call the worker; its exit code is the exit code of the job
# Tools:   scontrol; Picard 3.1.0, samtools 1.22.1 (in the worker)
# Modules: none (loaded by the worker)
# Usage:   sbatch 04_mark_duplicates.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?ERROR: haplotype missing. Usage: sbatch 04_mark_duplicates.cmd <fh1|fh2|mh1|mh2>}"

# Under Slurm, "$0" points to a copy of this script in the spool directory.
# scontrol knows the path under which the script was submitted;
# SLURM_SUBMIT_DIR is only the fallback.
if [ -n "${SLURM_JOB_ID:-}" ]; then
  # "|| true": with pipefail, an unreachable slurmctld would otherwise end
  # the script before the fallback is reached.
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
  echo "ERROR: '${SCRIPTDIR}' contains no 00_config.sh (submit from the pipeline directory)." >&2
  exit 1
fi

# Last command: its exit code becomes the exit code of the job.
"${SCRIPTDIR}/scripts/mark_duplicates.sh" "${HAP}" "${SLURM_ARRAY_TASK_ID}"
