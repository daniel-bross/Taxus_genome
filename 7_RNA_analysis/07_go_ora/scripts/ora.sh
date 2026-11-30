#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for step 03: GO over-representation analysis of the
#          haplotype-specific genes of ONE haplotype. Loads the modules,
#          writes the parameter table and calls ora.R.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          data/<hap>_unique_genes.txt (UNIQUE_GENES_TXT)
#          GO tables of step 02 (GO_TERM2GENE_TSV, GO_TERMS_TSV)
# Output:  <PROJECT_DATA>/<hap>/03_ora/
#            <hap>_go_ora_params.tsv
#            <hap>_go_ora_all.tsv / .rds, <hap>_go_ora_filtered.tsv / .rds
#            <hap>_go_ora_dotplot.pdf/.png, <hap>_go_ora_emapplot.pdf/.png
# Steps:   1. read 00_config.sh (sets ORA_*, modules, R_LIBS)
#          2. load modules, write the parameter table, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/ora.sh fh1
#          Override parameters (example: stricter filter):
#            ORA_PADJ=0.01 ORA_MIN_COUNT=5 bash scripts/ora.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

HAP="${1:-}"
if [ -z "${HAP}" ]; then echo "Usage: ora.sh <hap>" >&2; exit 1; fi
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" "${HAP}"

for F in "${UNIQUE_GENES_TXT}" "${GO_TERM2GENE_TSV}" "${GO_TERMS_TSV}"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F} (step 02 run?)" >&2; exit 1; }
done

mkdir -p "${ORA_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

PARAMS="${ORA_DIR}/${HAP}_go_ora_params.tsv"
{
  printf 'key\tvalue\n'
  for k in HAP ORA_PADJ ORA_MIN_COUNT ORA_MIN_FOLD_ENRICHMENT ORA_MIN_GS_SIZE \
           ORA_MAX_GS_SIZE ORA_SHOW_CATEGORY MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  printf 'UNIQUE_GENES_TXT\t%s\n' "$(go_repo_rel "${UNIQUE_GENES_TXT}")"
  printf 'GO_TSV_SRC\t%s\n' "${GO_TSV_SRC}"
  printf 'GO_REPO_ROOT\t%s\n' "${GO_REPO_ROOT}"
  printf 'OUT_DIR\t%s\n' "${ORA_DIR}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/ora.R" "${HAP}" "${UNIQUE_GENES_TXT}" \
  "${GO_TERM2GENE_TSV}" "${GO_TERMS_TSV}" "${ORA_DIR}" "${PARAMS}"
echo "[${HAP}] done: ${ORA_DIR}"
