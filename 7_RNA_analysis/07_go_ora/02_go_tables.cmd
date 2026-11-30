#!/bin/bash
#SBATCH --job-name=go02_tables
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 02 (gene-level GO tables TERM2GENE/TERM2NAME).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2); all file inputs see
#          scripts/go_tables.sh
# Output:  see scripts/go_tables.sh
# Steps:   1. check the haplotype argument
#          2. determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script in its spool directory, "$0" is useless there)
#          3. call the worker
# Tools:   scontrol (job path), sed
# Modules: none (go_tables.sh loads R/4.5.0 itself)
# Usage:   sbatch 02_go_tables.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype missing: sbatch 02_go_tables.cmd <fh1|fh2|mh1|mh2>}"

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

"${SCRIPTDIR}/scripts/go_tables.sh" "${HAP}"
