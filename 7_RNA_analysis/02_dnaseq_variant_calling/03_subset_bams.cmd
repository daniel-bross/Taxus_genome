#!/bin/bash
#SBATCH --job-name=dna03_subset
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --array=1-10
# ---------------------------------------------------------------------------
# Purpose: Slurm wrapper for step 03 (subset BAMs to the target loci), one
#          array task per individual.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  see scripts/subset_bams.sh
# Usage:   sbatch 03_subset_bams.cmd fh1      (submit from this directory)
# Note:    --array=1-10 corresponds to the 10 individuals in data/samples.tsv.
#          The check below aborts if the two diverge.
# ---------------------------------------------------------------------------
set -euo pipefail

HAP="${1:?haplotype missing: sbatch 03_subset_bams.cmd <fh1|fh2|mh1|mh2>}"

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

N=$(tail -n +2 "${SCRIPTDIR}/data/samples.tsv" | grep -c . || true)

# The check must work in BOTH directions. "index > N" only catches too many
# tasks. The more dangerous case is the opposite: if samples.tsv grows and
# --array stays at 1-10, the additional individuals are silently never
# processed.
if [ -n "${SLURM_ARRAY_TASK_MAX:-}" ] && [ "${SLURM_ARRAY_TASK_MAX}" -ne "${N}" ]; then
  echo "ERROR: --array ends at ${SLURM_ARRAY_TASK_MAX}, but samples.tsv has ${N} individuals." >&2
  echo "Adjust --array in this .cmd file to samples.tsv." >&2
  exit 1
fi
if [ "${SLURM_ARRAY_TASK_ID:-1}" -gt "${N}" ]; then
  echo "ERROR: array index ${SLURM_ARRAY_TASK_ID} > ${N} individuals in samples.tsv." >&2
  echo "Adjust --array in this .cmd file to samples.tsv." >&2
  exit 1
fi

"${SCRIPTDIR}/scripts/subset_bams.sh" "${HAP}" "${SLURM_ARRAY_TASK_ID:-1}"
