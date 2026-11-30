#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=330GB
#SBATCH --job-name=01_star_index
#SBATCH --output 01_star_index-%J.out
#SBATCH --error 01_star_index-%J.err
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for scripts/star_create_index.sh: builds the STAR
#          genome index of one haplotype assembly.
#          Needs about 330 GB RAM (large conifer genome). On our cluster it
#          was run on a high-memory partition; add
#          "--partition=<high-memory partition>" to sbatch if the default
#          partition offers less memory.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  see scripts/star_create_index.sh; Slurm logs
#          01_star_index-<jobid>.out/.err in the submit directory
# Steps:   1. check the haplotype argument
#          2. determine the directory of this wrapper via scontrol (Slurm
#             runs a copy of the script from its spool directory, "$0" does
#             not point to the repository there)
#          3. run the worker
# Tools:   scontrol
# Modules: none in the wrapper (STAR/2.7.11a is loaded by the worker)
# Usage:   sbatch 01_star_index.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?Haplotype missing: sbatch 01_star_index.cmd <fh1|fh2|mh1|mh2>}"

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

"${SCRIPTDIR}/scripts/star_create_index.sh" "${HAP}"
