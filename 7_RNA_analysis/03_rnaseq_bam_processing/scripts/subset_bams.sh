#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Reduces one STAR BAM to the target loci and harmonises the SM tag
#          to the individual, so that run1 (June) and run2 (July) of the same
#          plant are later treated as one sample.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = line number in data/subset_units.tsv (1..44)
#          ${MAP_SRC_DIR}/<run>/01_mapping/<name>/<name>_Aligned.sortedByCoord.out.bam
#          (+ .csi), ${TARGETS_BED}
# Output:  ${SUBSET_DIR}/<name>.subset.bam with CSI index
# Steps:   1. Read the line of subset_units.tsv (run, name, individual)
#          2. samtools view -M -L on targets.bed (multi-region iterator:
#             faster than plain -L and writes reads that overlap several
#             intervals only once)
#          3. Read the header, set SM to the individual, reheader into a
#             temporary file
#          4. CSI index of the temporary file; all checks on that file
#          5. Only when all checks pass: rename the temporary file and its
#             index atomically (mv within the same file system) to the final
#             names. An interrupted run or a failed check thus never leaves a
#             truncated or unchecked file at the final name. "$$" (PID) is
#             part of every temporary name so that concurrent runs for the
#             same unit cannot collide.
# Tools:   samtools 1.22.1
# Modules: samtools/1.22.1
# Usage:   scripts/subset_bams.sh fh1 1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
ID="${2:-}"
if [ -z "${ID}" ]; then echo "ERROR: line number missing. Usage: $0 <hap> <n>" >&2; exit 1; fi

module purge
module load "${MOD_SAMTOOLS}"

UNITS="${DATA_DIR}/subset_units.tsv"
if [ ! -s "${UNITS}" ]; then echo "ERROR: ${UNITS} missing" >&2; exit 1; fi
if [ ! -s "${TARGETS_BED}" ]; then echo "ERROR: ${TARGETS_BED} missing - run 02_target_regions first" >&2; exit 1; fi

LINE=$(sed -n "${ID}p" "${UNITS}")
if [ -z "${LINE}" ]; then echo "ERROR: line ${ID} does not exist in ${UNITS}" >&2; exit 1; fi
RUN=$(echo "${LINE}" | cut -f1)
NAME=$(echo "${LINE}" | cut -f2)
IND=$(echo "${LINE}" | cut -f3)

IN_BAM="${MAP_SRC_DIR}/${RUN}/01_mapping/${NAME}/${NAME}_Aligned.sortedByCoord.out.bam"
if [ ! -s "${IN_BAM}" ]; then echo "ERROR: source BAM missing: ${IN_BAM}" >&2; exit 1; fi
if [ ! -s "${IN_BAM}.csi" ]; then echo "ERROR: CSI index of the source BAM missing: ${IN_BAM}.csi" >&2; exit 1; fi

mkdir -p "${SUBSET_DIR}"
OUT_BAM="${SUBSET_DIR}/${NAME}.subset.bam"
OUT_CSI="${OUT_BAM}.csi"
TMP_BAM="${SUBSET_DIR}/${NAME}.tmp.bam.$$"
TMP_HDR="${SUBSET_DIR}/${NAME}.hdr.sam.$$"
OUT_TMP="${OUT_BAM}.tmp.$$"
OUT_TMP_CSI="${OUT_TMP}.csi"
# Clean up on error as well (set -e jumps straight to the EXIT trap).
trap 'rm -f "${TMP_BAM}" "${TMP_HDR}" "${OUT_TMP}" "${OUT_TMP_CSI}"' EXIT

date
echo "Subset ${NAME} (${RUN}, individual ${IND}) to ${TARGETS_BED}"

time samtools view -b -M -L "${TARGETS_BED}" -o "${TMP_BAM}" "${IN_BAM}"

# Set SM to the individual. The expression only touches '\tSM:BK_<n>_<m>';
# ID and LB stay run-specific so that MarkDuplicates in the next step works
# per library.
samtools view -H "${TMP_BAM}" | sed -E 's/(\tSM:BK_[0-9]+)_[0-9]+/\1/g' > "${TMP_HDR}"
samtools reheader "${TMP_HDR}" "${TMP_BAM}" > "${OUT_TMP}"

samtools index -c "${OUT_TMP}"

# --- Checks (on the temporary file, before the final mv) --------------------
if [ ! -s "${OUT_TMP}" ]; then echo "ERROR: ${OUT_TMP} is empty" >&2; exit 1; fi
if [ ! -s "${OUT_TMP_CSI}" ]; then echo "ERROR: ${OUT_TMP_CSI} missing" >&2; exit 1; fi
if ! samtools view -H "${OUT_TMP}" >/dev/null 2>&1; then
  echo "ERROR: header of ${OUT_TMP} not readable" >&2; exit 1
fi
# "|| true": without it, pipefail would abort without the ERROR message
# below if grep found no @RG line.
SM=$(samtools view -H "${OUT_TMP}" | grep '^@RG' | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u || true)
if [ "${SM}" != "${IND}" ]; then
  echo "ERROR: SM is '${SM}', expected '${IND}'" >&2; exit 1
fi
# $'\t' (ANSI-C quoting): GNU grep does not interpret a literal "\t" inside
# double quotes as a tab. "|| true": grep -c exits with 1 on zero matches.
LB_OK=$(samtools view -H "${OUT_TMP}" | grep -c $'\t'"LB:${NAME}\." || true)
if [ "${LB_OK}" -lt 1 ]; then
  echo "ERROR: LB tag changed or missing (expected prefix LB:${NAME}.)" >&2; exit 1
fi
N=$(samtools view -c "${OUT_TMP}")
if [ "${N}" -eq 0 ]; then echo "ERROR: ${OUT_TMP} contains no reads" >&2; exit 1; fi

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${OUT_TMP}" "${OUT_BAM}"
mv -f "${OUT_TMP_CSI}" "${OUT_CSI}"

echo "${NAME}: ${N} reads, SM=${SM}"
date

module purge
