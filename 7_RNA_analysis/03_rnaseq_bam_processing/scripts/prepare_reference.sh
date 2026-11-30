#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Prepares the reference of one haplotype for GATK: symlink to the
#          source FASTA, copy of the .fai and the sequence dictionary (none
#          of the four assemblies ships with one).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          ${SRC_FASTA} and its .fai index
# Output:  ${REF_DIR}/<hap>.fa (symlink), <hap>.fa.fai, <hap>.dict
# Steps:   1. Create the output directory, symlink the source FASTA
#          2. Copy the .fai to a temporary name, check it (same number of
#             lines as the source), rename it atomically to the final name.
#             The .fai is taken from next to ${SRC_FASTA}; if it is missing
#             there, from next to the file the symlink ${SRC_FASTA} resolves
#             to; if it is missing there as well, it is built with
#             samtools faidx.
#          3. gatk CreateSequenceDictionary to a temporary file
#          4. Check the temporary file (not empty, @SQ count equals the .fai
#             line count and EXPECT_DICT_SQ)
#          5. Only then rename it atomically (mv within the same file
#             system) to the final name. "$$" (PID) is part of every
#             temporary name so that two concurrent runs for the same
#             haplotype cannot collide.
# Tools:   GATK 4.4.0.0 (CreateSequenceDictionary); samtools 1.22.1 (faidx,
#          only if no .fai exists)
# Modules: GATK/4.4.0.0 (samtools/1.22.1 only if the .fai has to be built)
# Usage:   scripts/prepare_reference.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

module purge
module load "${MOD_GATK}"

if [ ! -r "${SRC_FASTA}" ]; then echo "ERROR: not readable: ${SRC_FASTA}" >&2; exit 1; fi

# Index of the source FASTA (see Steps 2 in the header).
FAI_SRC=""
if [ -r "${SRC_FASTA}.fai" ]; then
  FAI_SRC="${SRC_FASTA}.fai"
elif [ -r "$(readlink -f "${SRC_FASTA}").fai" ]; then
  FAI_SRC="$(readlink -f "${SRC_FASTA}").fai"
fi

mkdir -p "${REF_DIR}"

# Symlink instead of a copy: the FASTA is ~10 GB and owned by another user.
# GATK follows the symlink; the .fai is copied because it is small and has to
# sit next to the reference.
ln -sfn "${SRC_FASTA}" "${REF}"

DICT="${REF_DIR}/${HAP}.dict"
FAI_TMP="${REF}.fai.tmp.$$"
DICT_TMP="${DICT}.tmp.$$"
# CreateSequenceDictionary refuses to overwrite an existing file (e.g. a
# leftover of an aborted run with the same PID).
rm -f "${DICT_TMP}"
# Clean up on error as well (set -e jumps straight to the EXIT trap).
trap 'rm -f "${FAI_TMP}" "${DICT_TMP}"' EXIT

if [ -n "${FAI_SRC}" ]; then
  cp -f "${FAI_SRC}" "${FAI_TMP}"
  if [ ! -s "${FAI_TMP}" ]; then
    echo "ERROR: ${FAI_TMP} was not written or is empty" >&2; exit 1
  fi
  N_FAI_SRC=$(wc -l < "${FAI_SRC}")
  N_FAI_TMP=$(wc -l < "${FAI_TMP}")
  if [ "${N_FAI_SRC}" -ne "${N_FAI_TMP}" ]; then
    echo "ERROR: .fai copy has ${N_FAI_TMP} lines, source (${FAI_SRC}) has ${N_FAI_SRC}" >&2
    exit 1
  fi
else
  echo "Note: no .fai found for ${SRC_FASTA}, building it with samtools faidx (several minutes for ~10 Gbp)"
  module load "${MOD_SAMTOOLS}"
  # --fai-idx writes only to the given path, never next to the source FASTA.
  samtools faidx --fai-idx "${FAI_TMP}" "${SRC_FASTA}"
  if [ ! -s "${FAI_TMP}" ]; then
    echo "ERROR: samtools faidx did not create ${FAI_TMP}" >&2; exit 1
  fi
fi
mv -f "${FAI_TMP}" "${REF}.fai"

date
echo "Creating sequence dictionary for ${HAP} ..."
time gatk --java-options "-Xmx${JAVA_MEM}" CreateSequenceDictionary -R "${REF}" -O "${DICT_TMP}"

# --- Checks (on the temporary file, before the final mv) --------------------
if [ ! -s "${DICT_TMP}" ]; then
  echo "ERROR: ${DICT_TMP} was not written or is empty" >&2; exit 1
fi
N_SQ=$(grep -c '^@SQ' "${DICT_TMP}" || true)
N_FAI=$(wc -l < "${REF}.fai")
if [ "${N_SQ}" -ne "${N_FAI}" ]; then
  echo "ERROR: dictionary has ${N_SQ} @SQ lines, .fai has ${N_FAI} contigs" >&2; exit 1
fi
if [ "${N_SQ}" -ne "${EXPECT_DICT_SQ}" ]; then
  echo "ERROR: ${N_SQ} contigs, expected ${EXPECT_DICT_SQ} for ${HAP}" >&2; exit 1
fi

# --- All checks passed: rename atomically to the final name -----------------
mv -f "${DICT_TMP}" "${DICT}"

echo "Sequence dictionary for ${HAP}: ${N_SQ} contigs"
date

module purge
