#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Prepares the RNA-seq reads of one sequencing run: creates one
#          uniformly named symlink per raw FASTQ file in ${FASTQ_ROOT}/<run>/
#          and (re)generates the per-sample input lists of the STAR mapping.
#          The lists of the published analysis are part of the repository
#          (metadata/rna_run1/, metadata/rna_run2/); regenerating them must
#          give identical files.
# Author:  Malte Mader
# Input:   $1 = run (run1 = June harvest | run2 = July harvest)
#          $2 = output directory for the lists (optional,
#               default: metadata/rna_<run>/)
#          raw reads: ${RNA_RAW_RUN1} / ${RNA_RAW_RUN2} (config/paths.sh)
# Output:  ${FASTQ_ROOT}/<run>/<name>.fastq.gz   symlinks to <name>.fq.gz
#          <out dir>/raw_file_list.txt, fastq_R1.txt, fastq_R2.txt,
#          readgroups.txt, output_names.txt (see scripts/prepare_fastq.py)
# Steps:   1. list the raw *.fq.gz files of the delivery
#          2. create the symlinks (name = first 7 underscore-separated fields
#             of the raw file name + .fastq.gz)
#          3. write the per-sample lists (read groups use the run id from the
#             first header line of each R1 file)
# Tools:   Python 3
# Usage:   bash 00_prepare_fastq.sh run1
#          bash 00_prepare_fastq.sh run2 /tmp/check_meta   (compare with
#                                                            metadata/rna_run2/)
#          Light-weight (reads only the first line of each FASTQ file), can
#          run on a login node.
# ---------------------------------------------------------------------------

set -euo pipefail

RUN="${1:?Usage: bash 00_prepare_fastq.sh <run1|run2> [output dir for the lists]}"
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTDIR}/../config/paths.sh"

case "${RUN}" in
  run1) RAW_DIR="${RNA_RAW_RUN1}" ;;
  run2) RAW_DIR="${RNA_RAW_RUN2}" ;;
  *)    echo "ERROR: unknown run '${RUN}' (expected run1 | run2)" >&2; exit 1 ;;
esac

META_OUT="${2:-${TAXPUB_METADATA}/rna_${RUN}}"

if [ ! -d "${RAW_DIR}" ]; then
  echo "ERROR: raw data directory ${RAW_DIR} does not exist" >&2
  exit 1
fi

python3 "${SCRIPTDIR}/scripts/prepare_fastq.py" \
  --raw-dir "${RAW_DIR}" \
  --fastq-dir "${FASTQ_ROOT}/${RUN}" \
  --meta-dir "${META_OUT}"
