#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Sequential driver that runs steps 01 to 06 of the pipeline for
#          one haplotype without Slurm. With 0.6-0.7 Mb of target regions a
#          complete haplotype runs in reasonable time on a single node; the
#          .cmd wrappers of the individual steps remain available for the
#          cluster.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          data/subset_units.tsv (44 lines), data/samples_individuals.txt
#          (23 lines) - the loop limits are derived from these files, not
#          hard-coded
# Output:  result tree below ${PROJECT_DATA}/<hap>/ (01_ref .. 06_splitncigar)
#          and data/<hap>_{targets.bed,exons.bed,genes.tsv}
# Steps:   00 check/set the lock (see below), 01 prepare the reference,
#          02 target regions, 03 subset BAMs per unit (44x), 04 mark
#          duplicates (44x), 05 merge per individual (23x), 06
#          SplitNCigarReads (23x). Each step calls the worker from scripts/;
#          "set -e" stops the driver at the first failing worker.
#          Lock: ${OUT_BASE}/.run.lock is created with "mkdir" (atomic on
#          POSIX file systems) before any step runs and removed in the EXIT
#          trap. It only prevents a second concurrent run of this driver for
#          the same haplotype; the .cmd wrappers call the workers directly
#          and bypass it.
# Tools:   none (calls the workers, which load their own modules)
# Modules: none
# Usage:   ./run_haplotype.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
HAP="${1:-}"
source "${SCRIPTDIR}/00_config.sh" "${HAP}" || exit 1

# --- Lock: only one run per haplotype at a time ------------------------------
mkdir -p "${OUT_BASE}"
LOCK="${OUT_BASE}/.run.lock"
if ! mkdir "${LOCK}" 2>/dev/null; then
  echo "ERROR: a run for ${HAP} is already in progress (${LOCK}). After a crash remove the directory by hand." >&2
  exit 1
fi
trap 'rmdir "${LOCK}" 2>/dev/null || true' EXIT

# Loop limits from the data files: 44 subset units, 23 individuals.
N_UNITS=$(wc -l < "${DATA_DIR}/subset_units.tsv")
N_IND=$(wc -l < "${DATA_DIR}/samples_individuals.txt")

echo "===== Pipeline ${HAP} ====="; date

"${SCRIPTDIR}/scripts/prepare_reference.sh" "${HAP}"
"${SCRIPTDIR}/scripts/target_regions.sh"    "${HAP}"

for i in $(seq 1 "${N_UNITS}"); do "${SCRIPTDIR}/scripts/subset_bams.sh"     "${HAP}" "$i" >/dev/null; done
echo "03 Subset: ${N_UNITS} BAMs"
for i in $(seq 1 "${N_UNITS}"); do "${SCRIPTDIR}/scripts/mark_duplicates.sh" "${HAP}" "$i" >/dev/null; done
echo "04 MarkDuplicates: ${N_UNITS} BAMs"
for i in $(seq 1 "${N_IND}");   do "${SCRIPTDIR}/scripts/merge_samples.sh"   "${HAP}" "$i" >/dev/null; done
echo "05 Merge: ${N_IND} samples"
for i in $(seq 1 "${N_IND}");   do "${SCRIPTDIR}/scripts/split_n_cigar.sh"   "${HAP}" "$i" >/dev/null; done
echo "06 SplitNCigarReads: ${N_IND} samples"

echo "===== Pipeline ${HAP} finished ====="; date
