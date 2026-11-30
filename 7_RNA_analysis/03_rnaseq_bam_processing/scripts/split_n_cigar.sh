#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Splits reads at N CIGAR operators (SplitNCigarReads) and clips
#          overhangs that reach into introns. This reduces false-positive
#          allele calls at exon boundaries.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = line number in data/samples_individuals.txt (1..23)
#          ${MERGED_DIR}/<individual>.merged.bam with CSI (step 05)
#          ${REF} with ${REF}.fai and ${REF_DIR}/<hap>.dict (step 01)
#          ${TARGETS_BED} (step 02)
# Output:  ${SPLITN_DIR}/<individual>.SR.bam with CSI index
# Steps:   1. Read the individual from line ${ID} of samples_individuals.txt
#          2. gatk SplitNCigarReads on the merged BAM, restricted to the
#             target intervals (-L ${TARGETS_BED}), with
#             --process-secondary-alignments true (see Note), output to a
#             temporary file, --create-output-bam-index false and
#             --create-output-bam-md5 false
#          3. CSI index of the temporary file; all checks on that file (not
#             empty, header readable, no N left in any CIGAR - checked
#             exhaustively over all reads -, read count not decreased, SM
#             unchanged)
#          4. Only when all checks pass: rename the temporary file and its
#             index atomically to the final names.
# Tools:   GATK 4.4.0.0 (SplitNCigarReads), samtools 1.22.1
# Note:    --create-output-bam-index false and --create-output-bam-md5 false
#          are mandatory. htsjdk reads CSI but cannot write it; on these
#          references (11 contigs longer than 512 Mb, the longest 1054 Mb)
#          an accidentally enabled BAI produces a 0-byte BAM without a useful
#          error message. Indexing is done exclusively with samtools index -c.
#          The JVM heap is taken from ${JAVA_MEM} (00_config.sh).
#          Unlike steps 04 and 05, the read count may INCREASE here, because
#          spliced reads are split into several records; a decrease would be
#          a loss of reads and is an error.
#          --process-secondary-alignments true is required: with the GATK
#          default (false), secondary alignments (SAM flag 0x100) keep their
#          N in the CIGAR (observed for BK_11 on fh1: 27 of 13,956 reads,
#          all secondary alignments).
# Modules: GATK/4.4.0.0, samtools/1.22.1
# Usage:   scripts/split_n_cigar.sh fh1 1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
ID="${2:-}"
if [ -z "${ID}" ]; then echo "ERROR: line number missing. Usage: $0 <hap> <n>" >&2; exit 1; fi

module purge
module load "${MOD_GATK}"
module load "${MOD_SAMTOOLS}"

INDS="${DATA_DIR}/samples_individuals.txt"
if [ ! -s "${INDS}" ]; then echo "ERROR: ${INDS} missing" >&2; exit 1; fi

IND=$(sed -n "${ID}p" "${INDS}")
if [ -z "${IND}" ]; then echo "ERROR: line ${ID} does not exist in ${INDS}" >&2; exit 1; fi

IN_BAM="${MERGED_DIR}/${IND}.merged.bam"
if [ ! -s "${IN_BAM}" ]; then echo "ERROR: ${IN_BAM} missing - run 05_merge_samples first" >&2; exit 1; fi
if [ ! -s "${REF}" ] && [ ! -L "${REF}" ]; then echo "ERROR: ${REF} missing - run 01_prepare_reference first" >&2; exit 1; fi
if [ ! -s "${REF_DIR}/${HAP}.dict" ]; then echo "ERROR: ${REF_DIR}/${HAP}.dict missing - run 01_prepare_reference first" >&2; exit 1; fi
if [ ! -s "${TARGETS_BED}" ]; then echo "ERROR: ${TARGETS_BED} missing - run 02_target_regions first" >&2; exit 1; fi

mkdir -p "${SPLITN_DIR}"
OUT_BAM="${SPLITN_DIR}/${IND}.SR.bam"
OUT_CSI="${OUT_BAM}.csi"
# "$$" (PID): concurrent runs for the same individual cannot collide.
OUT_TMP="${OUT_BAM}.tmp.$$"
OUT_TMP_CSI="${OUT_TMP}.csi"
TMP_DIR_JAVA="${OUT_BASE}/tmp_splitn_${IND}.$$"
mkdir -p "${TMP_DIR_JAVA}"
# Clean up on error as well (set -e jumps straight to the EXIT trap).
trap 'rm -rf "${TMP_DIR_JAVA}"; rm -f "${OUT_TMP}" "${OUT_TMP_CSI}"' EXIT

date
echo "SplitNCigarReads ${IND}"

# -L restricts the run to the four target intervals, consistent with the
# subsetting in step 03. For --process-secondary-alignments see Note above.
time gatk --java-options "-Xmx${JAVA_MEM}" SplitNCigarReads \
  -R "${REF}" \
  -I "${IN_BAM}" \
  -O "${OUT_TMP}" \
  -L "${TARGETS_BED}" \
  --process-secondary-alignments true \
  --create-output-bam-index false \
  --create-output-bam-md5 false \
  --tmp-dir "${TMP_DIR_JAVA}"

# --- Checks (on the temporary file, before the final mv) --------------------
if [ ! -s "${OUT_TMP}" ]; then
  echo "ERROR: ${OUT_TMP} was not written or is EMPTY." >&2
  echo "Check whether --create-output-bam-index was accidentally set to true - on these references that produces a 0-byte BAM." >&2
  exit 1
fi
if ! samtools view -H "${OUT_TMP}" >/dev/null 2>&1; then
  echo "ERROR: header of ${OUT_TMP} not readable" >&2; exit 1
fi

samtools index -c "${OUT_TMP}"
if [ ! -s "${OUT_TMP_CSI}" ]; then echo "ERROR: ${OUT_TMP_CSI} missing" >&2; exit 1; fi

# After splitting, NO read may carry an N in its CIGAR - counted over all
# reads, not a sample.
N_REST=$(samtools view "${OUT_TMP}" | awk -F'\t' '$6 ~ /N/' | wc -l)
if [ "${N_REST}" -ne 0 ]; then
  echo "ERROR: ${N_REST} reads still carry an N in the CIGAR after splitting" >&2
  exit 1
fi

# The read count must NOT decrease (it typically increases, see Note).
N_IN=$(samtools view -c "${IN_BAM}")
N_OUT=$(samtools view -c "${OUT_TMP}")
if [ "${N_OUT}" -lt "${N_IN}" ]; then
  echo "ERROR: ${N_OUT} reads after splitting, ${N_IN} before - no reads may be lost" >&2
  exit 1
fi

# SM must not have changed compared with the merged BAM - downstream steps
# group by SM.
SM=$(samtools view -H "${OUT_TMP}" | grep '^@RG' | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u || true)
if [ "${SM}" != "${IND}" ]; then
  echo "ERROR: SM is '${SM}', expected '${IND}'" >&2; exit 1
fi

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${OUT_TMP}" "${OUT_BAM}"
mv -f "${OUT_TMP_CSI}" "${OUT_CSI}"

echo "${IND}: ${N_OUT} reads after splitting (${N_IN} before), SM=${SM}"
date

module purge
