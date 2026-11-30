#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Run steps 01 and 02 for one haplotype directly one after the
#          other (without Slurm).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2); the file inputs are
#          listed in the headers of the individual workers
# Output:  see the individual workers; additionally the lock directory
#          ${OUT_BASE}/.run.lock for the duration of the run
# Steps:   1. read 00_config.sh with the haplotype (checks the name)
#          2. create the lock directory; if it already exists, a run for this
#             haplotype is in progress -> abort. The EXIT trap removes it.
#          3. call the workers sites.sh and count_alleles.sh (all
#             individuals) directly; "set -e" aborts on the first error
# Tools:   bash, mkdir (lock directory); the analysis tools are loaded by
#          the workers
# Modules: none (loaded by the workers)
# Usage:   ./run_haplotype.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
mkdir -p "${OUT_BASE}"
LOCK="${OUT_BASE}/.run.lock"
if ! mkdir "${LOCK}" 2>/dev/null; then
  echo "ERROR: ${LOCK} exists - is a run for ${HAP} in progress? Otherwise remove it by hand." >&2; exit 1
fi
trap 'rmdir "${LOCK}" 2>/dev/null || true' EXIT
W="${SCRIPTDIR}/scripts"
echo "=== ${HAP}: step 01 site list ===";       "${W}/sites.sh"         "${HAP}"
echo "=== ${HAP}: step 02 allele counts ===";   "${W}/count_alleles.sh" "${HAP}"
echo "=== ${HAP}: steps 01-02 done ==="
