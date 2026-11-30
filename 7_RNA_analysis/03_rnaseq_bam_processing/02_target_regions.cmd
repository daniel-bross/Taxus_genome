#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=2GB
#SBATCH --job-name=02_target_regions
#SBATCH --output 02_target_regions-%J.out
#SBATCH --error 02_target_regions-%J.err
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for scripts/target_regions.sh: derives the target
#          regions (gene-locus BED, exon BED, summary table) of one haplotype.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  see scripts/target_regions.sh; Slurm log files
#          02_target_regions-<jobid>.out/.err
#          in the submit directory
# Steps:   1. Determine SCRIPTDIR (directory of this wrapper) via scontrol
#          2. Call the worker; its exit code is the exit code of the job
# Tools:   scontrol; awk, sort (in the worker)
# Modules: none (loaded by the worker)
# Usage:   sbatch 02_target_regions.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?ERROR: haplotype missing. Usage: sbatch 02_target_regions.cmd <fh1|fh2|mh1|mh2>}"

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
"${SCRIPTDIR}/scripts/target_regions.sh" "${HAP}"
