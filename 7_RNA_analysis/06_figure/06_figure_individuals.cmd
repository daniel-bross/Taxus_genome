#!/bin/bash
#SBATCH --job-name=pub06_individuals
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper: per-individual figure of one haplotype (one block per gene).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2); file inputs see
#          scripts/figure_individuals.sh
# Output:  see scripts/figure_individuals.sh
# Steps:   1. Check the haplotype argument
#          2. Determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script from its spool directory, so "$0" cannot be used there)
#          3. Call the worker
# Tools:   scontrol, sed
# Modules: none in the wrapper (the worker loads R/4.5.0)
# Usage:   sbatch 06_figure/06_figure_individuals.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype missing: sbatch 06_figure/06_figure_individuals.cmd <fh1|fh2|mh1|mh2>}"

if [ -n "${SLURM_JOB_ID:-}" ]; then
  # "|| true": under set -e/pipefail an unreachable slurmctld would otherwise
  # terminate the script before the fallback applies.
  SUBMITTED=$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | tr ' ' '\n' | sed -n 's/^Command=//p' | head -1) || true
  if [ -n "${SUBMITTED}" ] && [ -e "${SUBMITTED}" ]; then
    SCRIPTDIR="$(cd "$(dirname "${SUBMITTED}")" && pwd)"
  else
    SCRIPTDIR="${SLURM_SUBMIT_DIR:-.}/06_figure"
  fi
else
  SCRIPTDIR="$(cd "$(dirname "$0")" && pwd)"
fi
[ -r "${SCRIPTDIR}/00_config.sh" ] || { echo "ERROR: '${SCRIPTDIR}' contains no 00_config.sh" >&2; exit 1; }

bash "${SCRIPTDIR}/scripts/figure_individuals.sh" "${HAP}"
