#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Merges the duplicate-marked run BAMs of one individual into one
#          BAM. run1 (June harvest) and run2 (July harvest) come from the
#          same plant and share its genotype; merging doubles the depth.
#          BK_27 and BK_30 only have run1 - samtools merge also accepts a
#          single input file (exit code 0, read count unchanged), so no
#          special case is needed, but the input list must be built
#          correctly for both cases (see Steps 1).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = line number in data/samples_individuals.txt (1..23)
#          ${MKDUP_DIR}/<name>.markdup.bam with CSI (step 04)
# Output:  ${MERGED_DIR}/<individual>.merged.bam with CSI index
# Steps:   1. Read the individual from line ${ID} of samples_individuals.txt
#             and collect all lines of subset_units.tsv for it in run order
#             (run1 before run2) - one or two run BAMs
#          2. samtools merge -c -p to a temporary file; "-c" combines
#             identical @RG/@PG entries instead of renaming them - the ID
#             values are lane/run-specific and do not collide.
#             A single run BAM can already carry SEVERAL @RG lines (several
#             sequencing lanes per run, e.g. BK_11_2.markdup.bam with 2 and
#             BK_42_5.markdup.bam with 3), so the expected number of @RG
#             lines is the sum over all input files, not the number of files.
#          3. CSI index of the temporary file; all checks on that file
#             (header readable, exactly one SM value equal to the individual,
#             read count = sum of the input read counts, number of @RG lines
#             = sum over the inputs, duplicate flag 1024 present)
#          4. Only when all checks pass: rename the temporary file and its
#             index atomically to the final names.
# Tools:   samtools 1.22.1 (merge -c -p, index -c, view)
# Modules: samtools/1.22.1
# Usage:   scripts/merge_samples.sh fh1 1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
ID="${2:-}"
if [ -z "${ID}" ]; then echo "ERROR: line number missing. Usage: $0 <hap> <n>" >&2; exit 1; fi

module purge
module load "${MOD_SAMTOOLS}"

UNITS="${DATA_DIR}/subset_units.tsv"
INDS="${DATA_DIR}/samples_individuals.txt"
if [ ! -s "${UNITS}" ]; then echo "ERROR: ${UNITS} missing" >&2; exit 1; fi
if [ ! -s "${INDS}" ]; then echo "ERROR: ${INDS} missing" >&2; exit 1; fi

IND=$(sed -n "${ID}p" "${INDS}")
if [ -z "${IND}" ]; then echo "ERROR: line ${ID} does not exist in ${INDS}" >&2; exit 1; fi

# Collect all run BAMs of this individual, sorted by run (run1 before run2),
# so that the input list is stable regardless of the line order in
# subset_units.tsv. Covers the one-run case (BK_27, BK_30) and the two-run
# case alike.
INPUTS=()
EXPECTED=0
EXPECTED_RG=0
while IFS=$'\t' read -r RUN NAME I2; do
  if [ "${I2}" = "${IND}" ]; then
    B="${MKDUP_DIR}/${NAME}.markdup.bam"
    if [ ! -s "${B}" ]; then echo "ERROR: ${B} missing - run 04_mark_duplicates first" >&2; exit 1; fi
    INPUTS+=("${B}")
    # Command substitution into its own variable first: a command
    # substitution nested directly in "$(( ))" is not covered by "set -e",
    # a failing samtools call would go unnoticed.
    C=$(samtools view -c "${B}")
    EXPECTED=$(( EXPECTED + C ))
    R=$(samtools view -H "${B}" | grep -c '^@RG' || true)
    EXPECTED_RG=$(( EXPECTED_RG + R ))
  fi
done < <(sort -k3,3 -k1,1 "${UNITS}")

N_INPUTS="${#INPUTS[@]}"
if [ "${N_INPUTS}" -eq 0 ]; then
  echo "ERROR: no run BAMs found for individual ${IND} in ${UNITS}" >&2; exit 1
fi

mkdir -p "${MERGED_DIR}"
OUT_BAM="${MERGED_DIR}/${IND}.merged.bam"
OUT_CSI="${OUT_BAM}.csi"
# "$$" (PID): concurrent runs for the same individual cannot collide.
OUT_TMP="${OUT_BAM}.tmp.$$"
OUT_TMP_CSI="${OUT_TMP}.csi"
# Clean up on error as well (set -e jumps straight to the EXIT trap).
trap 'rm -f "${OUT_TMP}" "${OUT_TMP_CSI}"' EXIT

date
echo "Merge ${IND} from ${N_INPUTS} run BAM(s): ${INPUTS[*]}"

# "-c" combines identical @RG/@PG entries instead of renaming them, "-p"
# keeps @PG IDs collision-free. With a single input file, samtools merge is
# a plain copy with unchanged read count.
time samtools merge -f -c -p -o "${OUT_TMP}" "${INPUTS[@]}"

# --- Checks (on the temporary file, before the final mv) --------------------
if [ ! -s "${OUT_TMP}" ]; then
  echo "ERROR: ${OUT_TMP} was not written or is empty" >&2; exit 1
fi
if ! samtools view -H "${OUT_TMP}" >/dev/null 2>&1; then
  echo "ERROR: header of ${OUT_TMP} not readable" >&2; exit 1
fi

samtools index -c "${OUT_TMP}"
if [ ! -s "${OUT_TMP_CSI}" ]; then echo "ERROR: ${OUT_TMP_CSI} missing" >&2; exit 1; fi

RG=$(samtools view -H "${OUT_TMP}" | grep '^@RG' || true)

# Exactly one SM value across all @RG lines, and it is the individual.
SM=$(printf '%s\n' "${RG}" | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u)
N_SM=$(printf '%s\n' "${SM}" | grep -c . || true)
if [ "${N_SM}" -ne 1 ] || [ "${SM}" != "${IND}" ]; then
  echo "ERROR: ${N_SM} SM values ('${SM}') in the merged BAM, expected exactly one SM='${IND}'" >&2
  exit 1
fi

# The read count must equal the sum of the input read counts.
GOT=$(samtools view -c "${OUT_TMP}")
if [ "${GOT}" -ne "${EXPECTED}" ]; then
  echo "ERROR: ${GOT} reads in the merged BAM, expected ${EXPECTED} (sum over ${N_INPUTS} input BAM(s))" >&2
  exit 1
fi

# The number of @RG lines must equal the sum over all input BAMs: "-c" only
# combines IDENTICAL @RG entries. A lost or duplicated line means read groups
# were wrongly combined or duplicated. This also covers the LB tags, which
# sit on these @RG lines.
N_RG=$(printf '%s\n' "${RG}" | grep -c . || true)
if [ "${N_RG}" -ne "${EXPECTED_RG}" ]; then
  echo "ERROR: ${N_RG} @RG lines in the merged BAM, expected ${EXPECTED_RG} (sum over ${N_INPUTS} input BAM(s))" >&2
  exit 1
fi

# Duplicate flags (1024) must have survived the merge - MarkDuplicates
# (step 04) flagged at least one read per run.
N_DUP=$(samtools view -c -f 1024 "${OUT_TMP}")
if [ "${N_DUP}" -eq 0 ]; then
  echo "ERROR: no duplicate flags in the merged BAM - duplicate marking was lost" >&2
  exit 1
fi

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${OUT_TMP}" "${OUT_BAM}"
mv -f "${OUT_TMP_CSI}" "${OUT_CSI}"

echo "${IND}: ${GOT} reads from ${N_INPUTS} run BAM(s), SM=${SM}, ${N_DUP} marked as duplicates, ${N_RG} @RG line(s)"
date

module purge
