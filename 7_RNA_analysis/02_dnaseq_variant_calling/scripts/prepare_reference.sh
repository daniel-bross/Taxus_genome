#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Provides the reference of one haplotype: symlink to the assembly
#          and .fai. No sequence dictionary -- GATK and Picard are not used
#          in this pipeline.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          SRC_FASTA from 00_config.sh
# Output:  ${REF} (symlink), ${REF}.fai
# Steps:   1. check the source
#          2. set the symlink atomically (ln -sfn to a temporary name + mv)
#          3. provide the .fai: link an existing .fai of the source,
#             otherwise create it
#          4. check the number of contigs against EXPECT_N_CONTIGS
# Tools:   samtools
# Modules: samtools/1.22.1
# Usage:   scripts/prepare_reference.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

module purge
module load "${MOD_SAMTOOLS}"

if [ ! -r "${SRC_FASTA}" ]; then
  echo "ERROR: reference not readable: ${SRC_FASTA}" >&2; exit 1
fi

mkdir -p "${REF_DIR}"

# "ln -sf" onto an existing symlink is not atomic, "mv" on the same file
# system is. An aborted run therefore never leaves a half-finished state.
LNK_TMP="${REF}.tmp.$$"
trap 'rm -f "${LNK_TMP}" "${REF}.fai.tmp.$$"' EXIT
ln -sfn "${SRC_FASTA}" "${LNK_TMP}"
mv -Tf "${LNK_TMP}" "${REF}"

# Linking an existing .fai of the source instead of recomputing it saves
# noticeable time for a 10 Gbp assembly.
if [ -r "${SRC_FASTA}.fai" ]; then
  ln -sfn "${SRC_FASTA}.fai" "${REF}.fai.tmp.$$"
  mv -Tf "${REF}.fai.tmp.$$" "${REF}.fai"
else
  echo "Note: ${SRC_FASTA}.fai missing, creating it (takes a few minutes for ~10 Gbp)"
  # Two pitfalls of a plain "samtools faidx ${REF}":
  #
  # 1. It writes directly to the FINAL name. For a 10 Gbp assembly this takes
  #    minutes; an abort (walltime, scancel, node failure) would leave a
  #    truncated .fai at the final name. It passes every "[ -s ]" test, and a
  #    later step silently returns no data for the missing contigs.
  # 2. ${REF}.fai may be a symlink into the foreign source directory left by
  #    an earlier run -- possibly a dangling one. Writing to it follows the
  #    symlink and would create the file in another user's directory.
  #
  # --fai-idx writes exclusively to the given path; rm -f removes a possible
  # old symlink before the rename.
  rm -f "${REF}.fai"
  samtools faidx --fai-idx "${REF}.fai.tmp.$$" "${REF}"
  if [ ! -s "${REF}.fai.tmp.$$" ]; then
    echo "ERROR: samtools faidx did not create an index" >&2; exit 1
  fi
  mv -Tf "${REF}.fai.tmp.$$" "${REF}.fai"
fi

N=$(grep -c . "${REF}.fai" || true)
if [ "${N}" -ne "${EXPECT_N_CONTIGS}" ]; then
  echo "ERROR: ${N} contigs in the .fai, expected ${EXPECT_N_CONTIGS}" >&2
  echo "If the assembly was replaced, adjust EXPECT_N_CONTIGS in 00_config.sh." >&2
  exit 1
fi

echo "Reference ${HAP}: ${N} contigs, ${REF}"
