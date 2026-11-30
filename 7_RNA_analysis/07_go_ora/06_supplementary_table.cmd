#!/bin/bash
#SBATCH --job-name=go06_s3
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 06 (Supplementary Table 3: GTF rows of the
#          haplotype-specific genes of all four haplotypes).
# Author:  Malte Mader
# Input:   none; all file inputs see scripts/supplementary_table.sh
# Output:  see scripts/supplementary_table.sh
# Steps:   1. determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script in its spool directory, "$0" is useless there)
#          2. call the worker
# Tools:   scontrol (job path), sed
# Modules: none (supplementary_table.sh loads R/4.5.0 itself)
# Usage:   sbatch 06_supplementary_table.cmd
# ---------------------------------------------------------------------------
set -euo pipefail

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

"${SCRIPTDIR}/scripts/supplementary_table.sh"
