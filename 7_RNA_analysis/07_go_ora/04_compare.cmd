#!/bin/bash
#SBATCH --job-name=go04_compare
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 04 (dot plot of the filtered GO terms of
#          all four haplotypes); run after step 03 for fh1 fh2 mh1 mh2.
# Author:  Malte Mader
# Input:   none; all file inputs see scripts/ora_compare.sh
# Output:  see scripts/ora_compare.sh
# Steps:   1. determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script in its spool directory, "$0" is useless there)
#          2. call the worker
# Tools:   scontrol (job path), sed
# Modules: none (ora_compare.sh loads R/4.5.0 itself)
# Usage:   sbatch 04_compare.cmd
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

"${SCRIPTDIR}/scripts/ora_compare.sh"
