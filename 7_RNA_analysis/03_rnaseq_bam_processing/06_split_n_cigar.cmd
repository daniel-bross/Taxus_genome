#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --mem=20GB
#SBATCH --job-name=06_split_n_cigar
#SBATCH --output 06_split_n_cigar-%J.out
#SBATCH --error 06_split_n_cigar-%J.err
#SBATCH --array 1-23
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for scripts/split_n_cigar.sh: runs SplitNCigarReads
#          for one individual per array task.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          SLURM_ARRAY_TASK_ID (1..23) = line number in data/samples_individuals.txt
# Output:  see scripts/split_n_cigar.sh; Slurm log files
#          06_split_n_cigar-<jobid>.out/.err
#          in the submit directory
# Steps:   1. Determine SCRIPTDIR (directory of this wrapper) via scontrol
#          2. Call the worker; its exit code is the exit code of the job
# Tools:   scontrol; GATK 4.4.0.0, samtools 1.22.1 (in the worker)
# Modules: none (loaded by the worker)
# Usage:   sbatch 06_split_n_cigar.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?ERROR: haplotype missing. Usage: sbatch 06_split_n_cigar.cmd <fh1|fh2|mh1|mh2>}"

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
"${SCRIPTDIR}/scripts/split_n_cigar.sh" "${HAP}" "${SLURM_ARRAY_TASK_ID}"
