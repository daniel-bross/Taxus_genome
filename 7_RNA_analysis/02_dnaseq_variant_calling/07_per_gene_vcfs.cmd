#!/bin/bash
#SBATCH --job-name=dna07_pergene
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 07 (per-gene VCFs and variant annotation table with paralog flag).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  see scripts/per_gene_vcfs.sh
# Usage:   sbatch 07_per_gene_vcfs.cmd fh1      (submit from this directory)
# ---------------------------------------------------------------------------
set -euo pipefail

HAP="${1:?haplotype missing: sbatch 07_per_gene_vcfs.cmd <fh1|fh2|mh1|mh2>}"

# Under Slurm, SCRIPTDIR must NOT be derived from "$0": Slurm copies the
# submitted script to its spool directory and runs that copy, so "dirname $0"
# would point there. scontrol reports the path the script was submitted
# from; SLURM_SUBMIT_DIR is only the fallback (correct only when submitted
# from this directory).
if [ -n "${SLURM_JOB_ID:-}" ]; then
  SUBMITTED=$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null | tr ' ' '\n' | sed -n 's/^Command=//p' | head -1)
  if [ -n "${SUBMITTED}" ] && [ -e "${SUBMITTED}" ]; then
    SCRIPTDIR="$(cd "$(dirname "${SUBMITTED}")" && pwd)"
  else
    SCRIPTDIR="${SLURM_SUBMIT_DIR:-.}"
  fi
else
  SCRIPTDIR="$(cd "$(dirname "$0")" && pwd)"
fi
# Fail loudly instead of silently using a wrong directory.
if [ ! -r "${SCRIPTDIR}/00_config.sh" ]; then
  echo "ERROR: '${SCRIPTDIR}' does not contain 00_config.sh." >&2
  echo "Under Slurm, \$0 points to the spool directory; see comment above." >&2
  exit 1
fi

"${SCRIPTDIR}/scripts/per_gene_vcfs.sh" "${HAP}"
