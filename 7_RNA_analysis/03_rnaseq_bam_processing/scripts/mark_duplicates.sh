#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Marks PCR and optical duplicates per run BAM, i.e. per library.
#          The LB tag distinguishes run1 and run2 of the same individual;
#          Picard uses it for duplicate detection. Known trade-off: duplicate
#          marking only sees the subset reduced to the target loci, not the
#          whole genome.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = line number in data/subset_units.tsv (1..44)
#          ${SUBSET_DIR}/<name>.subset.bam (step 03)
# Output:  ${MKDUP_DIR}/<name>.markdup.bam with CSI index,
#          ${MKDUP_DIR}/<name>.dup_metrics.txt
# Steps:   1. Read the line of subset_units.tsv (run, name, individual)
#          2. Picard MarkDuplicates to a temporary file, CREATE_INDEX=false
#          3. CSI index of the temporary file; all checks on that file
#             (header readable, read count unchanged, SM correct, LB prefix
#             "<name>." preserved - LB is what makes MarkDuplicates
#             library-aware)
#          4. Only when all checks pass: rename the temporary file and its
#             index atomically to the final names. The metrics file is
#             written directly to its final name (side information only).
# Tools:   Picard 3.1.0 (MarkDuplicates), samtools 1.22.1
# Note:    CREATE_INDEX=false is mandatory. htsjdk would otherwise write a
#          BAI, which fails on these references (11 contigs longer than
#          512 Mb, the longest 1054 Mb) and leaves a 0-byte output BAM.
#          Indexing is done exclusively with samtools index -c (CSI).
#          The JVM heap is taken from ${JAVA_MEM} (00_config.sh).
# Modules: picard/3.1.0, samtools/1.22.1
# Usage:   scripts/mark_duplicates.sh fh1 1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
ID="${2:-}"
if [ -z "${ID}" ]; then echo "ERROR: line number missing. Usage: $0 <hap> <n>" >&2; exit 1; fi

module purge
module load "${MOD_PICARD}"
module load "${MOD_SAMTOOLS}"

UNITS="${DATA_DIR}/subset_units.tsv"
if [ ! -s "${UNITS}" ]; then echo "ERROR: ${UNITS} missing" >&2; exit 1; fi

LINE=$(sed -n "${ID}p" "${UNITS}")
if [ -z "${LINE}" ]; then echo "ERROR: line ${ID} does not exist in ${UNITS}" >&2; exit 1; fi
NAME=$(echo "${LINE}" | cut -f2)
IND=$(echo "${LINE}" | cut -f3)

IN_BAM="${SUBSET_DIR}/${NAME}.subset.bam"
if [ ! -s "${IN_BAM}" ]; then echo "ERROR: ${IN_BAM} missing - run 03_subset_bams first" >&2; exit 1; fi

mkdir -p "${MKDUP_DIR}"
OUT_BAM="${MKDUP_DIR}/${NAME}.markdup.bam"
OUT_CSI="${OUT_BAM}.csi"
METRICS="${MKDUP_DIR}/${NAME}.dup_metrics.txt"
# "$$" (PID) in every temporary name/directory: concurrent runs for the same
# unit cannot collide.
OUT_TMP="${OUT_BAM}.tmp.$$"
OUT_TMP_CSI="${OUT_TMP}.csi"
TMP_DIR_JAVA="${OUT_BASE}/tmp_markdup_${NAME}.$$"
mkdir -p "${TMP_DIR_JAVA}"
# Clean up on error as well (set -e jumps straight to the EXIT trap).
trap 'rm -rf "${TMP_DIR_JAVA}"; rm -f "${OUT_TMP}" "${OUT_TMP_CSI}"' EXIT

date
echo "MarkDuplicates ${NAME} (individual ${IND})"

time java -Xmx"${JAVA_MEM}" -jar "${PICARD_JAR}" MarkDuplicates \
  I="${IN_BAM}" \
  O="${OUT_TMP}" \
  M="${METRICS}" \
  CREATE_INDEX=false \
  TMP_DIR="${TMP_DIR_JAVA}"

# --- Checks (on the temporary file, before the final mv) --------------------
if [ ! -s "${OUT_TMP}" ]; then
  echo "ERROR: ${OUT_TMP} was not written or is empty" >&2; exit 1
fi
if ! samtools view -H "${OUT_TMP}" >/dev/null 2>&1; then
  echo "ERROR: header of ${OUT_TMP} not readable" >&2; exit 1
fi

samtools index -c "${OUT_TMP}"
if [ ! -s "${OUT_TMP_CSI}" ]; then echo "ERROR: ${OUT_TMP_CSI} missing" >&2; exit 1; fi

# The read count must be identical before and after MarkDuplicates: reads are
# only flagged (1024), not removed.
N_IN=$(samtools view -c "${IN_BAM}")
N_OUT=$(samtools view -c "${OUT_TMP}")
if [ "${N_IN}" -ne "${N_OUT}" ]; then
  echo "ERROR: ${N_IN} reads before, ${N_OUT} after MarkDuplicates - no reads may be lost" >&2
  exit 1
fi

# SM must not have changed compared with the subset.
SM=$(samtools view -H "${OUT_TMP}" | grep '^@RG' | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u || true)
if [ "${SM}" != "${IND}" ]; then
  echo "ERROR: SM is '${SM}', expected '${IND}'" >&2; exit 1
fi

# LB must still be run-specific (prefix "<name>."). If the tag were lost or
# runs merged via LB, Picard would deduplicate across libraries without any
# visible effect on read count, SM or duplicate fraction.
# "|| true": grep -c exits with 1 on zero matches.
LB_OK=$(samtools view -H "${OUT_TMP}" | grep -c $'\t'"LB:${NAME}\." || true)
if [ "${LB_OK}" -lt 1 ]; then
  echo "ERROR: LB tag missing or changed (expected prefix LB:${NAME}.)" >&2; exit 1
fi

N_DUP=$(samtools view -c -f 1024 "${OUT_TMP}")

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${OUT_TMP}" "${OUT_BAM}"
mv -f "${OUT_TMP_CSI}" "${OUT_CSI}"

# Fraction computed with awk (bc is not guaranteed on every node).
FRAC=$(awk -v d="${N_DUP}" -v n="${N_OUT}" 'BEGIN { if (n > 0) printf "%.4f", d/n; else print "NA" }')
echo "${NAME}: ${N_OUT} reads, ${N_DUP} marked as duplicates (fraction ${FRAC})"
date

module purge
