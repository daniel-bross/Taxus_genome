#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4GB
#SBATCH --job-name=05_merge_samples
#SBATCH --output 05_merge_samples-%J.out
#SBATCH --error 05_merge_samples-%J.err
#SBATCH --array 1-23
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for scripts/merge_samples.sh: merges the run BAMs
#          (June and July harvest) of one individual per array task.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          SLURM_ARRAY_TASK_ID (1..23) = line number in data/samples_individuals.txt
# Output:  see scripts/merge_samples.sh; Slurm log files
#          05_merge_samples-<jobid>.out/.err
#          in the submit directory
# Steps:   1. Determine SCRIPTDIR (directory of this wrapper) via scontrol
#          2. Call the worker; its exit code is the exit code of the job
# Tools:   scontrol; samtools 1.22.1 (in the worker)
# Modules: none (loaded by the worker)
# Usage:   sbatch 05_merge_samples.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?ERROR: haplotype missing. Usage: sbatch 05_merge_samples.cmd <fh1|fh2|mh1|mh2>}"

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
"${SCRIPTDIR}/scripts/merge_samples.sh" "${HAP}" "${SLURM_ARRAY_TASK_ID}"
