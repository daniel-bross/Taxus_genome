#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Runs steps 01-03 and 05-07 for one haplotype sequentially,
#          without Slurm. There is no step 04 (numbering kept so that the
#          result sub-directories keep their names).
#          A lock directory (mkdir is atomic on POSIX file systems) rejects a
#          second concurrent run of this script for the SAME haplotype. It
#          does not protect against a .cmd job started in parallel for the
#          same haplotype: the wrappers call the workers directly.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  none of its own -- see the individual workers in scripts/
# Steps:   01 prepare_reference.sh, 02 target_regions.sh, 03 subset_bams.sh
#          (all individuals), 05 call_variants.sh, 06 filter_variants.sh,
#          07 per_gene_vcfs.sh
# Modules: none (loaded by the workers)
# Usage:   ./run_haplotype.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ "${BAM_AVAILABLE}" != "yes" ]; then
  echo "ERROR: BAM_AVAILABLE=${BAM_AVAILABLE} for ${HAP} -- no source BAMs configured." >&2
  echo "Expected source according to 00_config.sh: ${BAM_SRC_DIR}" >&2
  echo "If the BAMs are available, set DNA_BAM_SRC_DIR (config/paths.sh) and BAM_AVAILABLE (00_config.sh)." >&2
  exit 1
fi

mkdir -p "${OUT_BASE}"
LOCK="${OUT_BASE}/.run.lock"
if ! mkdir "${LOCK}" 2>/dev/null; then
  echo "ERROR: ${LOCK} exists -- is a run for ${HAP} already in progress?" >&2
  echo "If not (e.g. after a node failure), remove it manually." >&2
  exit 1
fi
trap 'rmdir "${LOCK}" 2>/dev/null || true' EXIT

N=$(tail -n +2 "${SAMPLES_TSV}" | grep -c . || true)
W="${SCRIPTDIR}/scripts"

echo "=== ${HAP}: step 01 reference ===";            "${W}/prepare_reference.sh" "${HAP}"
echo "=== ${HAP}: step 02 target regions ===";       "${W}/target_regions.sh"    "${HAP}"
echo "=== ${HAP}: step 03 subset (${N}) ===";        "${W}/subset_bams.sh"       "${HAP}"

echo "=== ${HAP}: step 05 calling ===";              "${W}/call_variants.sh"     "${HAP}"
echo "=== ${HAP}: step 06 filtering ===";            "${W}/filter_variants.sh"   "${HAP}"
echo "=== ${HAP}: step 07 per-gene VCFs ===";        "${W}/per_gene_vcfs.sh"     "${HAP}"

echo "=== ${HAP}: steps 01-07 finished ==="
