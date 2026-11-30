#!/bin/bash
#SBATCH --job-name=pub03_rna
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper: pyrophosphatase step 03 (RNA subset, MarkDuplicates, merge, SplitNCigarReads, allele counting).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2); file inputs see
#          scripts/ppa_rna.sh
# Output:  see scripts/ppa_rna.sh
# Steps:   1. Check the haplotype argument
#          2. Determine SCRIPTDIR via scontrol (Slurm runs a copy of the
#             script from its spool directory, so "$0" cannot be used there)
#          3. Call the worker
# Tools:   scontrol, sed
# Modules: none in the wrapper (the worker loads samtools/1.22.1, picard/3.1.0, GATK/4.4.0.0, bcftools/1.22, htslib/1.22.1)
# Usage:   sbatch 06_figure/03_ppa_rna.cmd fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype missing: sbatch 06_figure/03_ppa_rna.cmd <fh1|fh2|mh1|mh2>}"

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

bash "${SCRIPTDIR}/scripts/ppa_rna.sh" "${HAP}"
