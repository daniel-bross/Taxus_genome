#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for step 06: Supplementary Table 3, all GTF rows of the
#          haplotype-specific genes of the four haplotypes in one table.
#          Collects the per-haplotype inputs and calls supplementary_table.R.
# Author:  Malte Mader
# Input:   data/<hap>_unique_genes.txt (UNIQUE_GENES_TXT) for fh1 fh2 mh1 mh2
#          gene models GTF_SRC of config/haplotypes.sh
#          optional: S3_OLD_TABLE (earlier version of the table, cross-check)
# Output:  <PROJECT_DATA>/06_supplementary_table/
#            supplementary_table_s3.tsv        GTF values unchanged, LF
#            supplementary_table_s3_excel.txt  layout of the Excel text export
#                                              (CRLF, decimal comma, quoted
#                                              attribute column)
#            supplementary_table_s3_counts.tsv genes, transcripts, rows per
#                                              haplotype (+ old table, if set)
#            supplementary_table_s3_removed_genes.tsv  genes of S3_OLD_TABLE
#                                              that are not haplotype-specific
#                                              (only with S3_OLD_TABLE)
#            supplementary_table_s3_params.tsv
# Steps:   1. read 00_config.sh (fh1, only for the paths and S3_*)
#          2. per haplotype: gene list, GTF, ASSEMBLY_LABEL, CONTIG_PREFIX
#          3. load modules, write the parameter table, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/supplementary_table.sh
#          With cross-check against the earlier table:
#            S3_OLD_TABLE=/path/to/6_supplementary_tables_2026_10_14_s3.txt \
#              bash scripts/supplementary_table.sh
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" fh1 || exit 1

HAPS=()
for H in fh1 fh2 mh1 mh2; do
  ENTRY="$(source "${SCRIPTDIR}/00_config.sh" "${H}" \
           && echo "${H}|${ASSEMBLY_LABEL}|${CONTIG_PREFIX}|${UNIQUE_GENES_TXT}|${GTF_SRC}")"
  IFS='|' read -r _ _ _ LIST GTF <<< "${ENTRY}"
  for F in "${LIST}" "${GTF}"; do
    [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
  done
  HAPS+=("${ENTRY}")
done
if [ -n "${S3_OLD_TABLE}" ] && [ ! -s "${S3_OLD_TABLE}" ]; then
  echo "ERROR: S3_OLD_TABLE set but missing: ${S3_OLD_TABLE}" >&2; exit 1
fi

mkdir -p "${S3_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

PARAMS="${S3_DIR}/supplementary_table_s3_params.tsv"
{
  printf 'key\tvalue\n'
  for k in S3_TITLE S3_OLD_TABLE MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  for E in "${HAPS[@]}"; do
    IFS='|' read -r H _ _ LIST GTF <<< "${E}"
    printf 'UNIQUE_GENES_TXT_%s\t%s\n' "${H}" "$(go_repo_rel "${LIST}")"
    printf 'GTF_SRC_%s\t%s\n' "${H}" "${GTF}"
  done
  printf 'OUT_DIR\t%s\n' "${S3_DIR}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/supplementary_table.R" "${S3_DIR}" "${PARAMS}" "${HAPS[@]}"
echo "done: ${S3_DIR}"
