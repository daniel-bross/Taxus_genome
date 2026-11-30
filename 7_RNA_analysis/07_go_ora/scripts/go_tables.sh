#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for step 02: gene-level GO tables (TERM2GENE, TERM2NAME)
#          of ONE haplotype. Loads the modules and calls go_tables.R.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          GO annotation of the gene models (GO_TSV_SRC, see 00_config.sh)
# Output:  <PROJECT_DATA>/<hap>/02_go_tables/
#            <hap>_go_term2gene.tsv.gz   go_id, gene_id
#            <hap>_go_terms.tsv          go_id, go_term, category
# Steps:   1. read 00_config.sh
#          2. load modules, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/go_tables.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

HAP="${1:-}"
if [ -z "${HAP}" ]; then echo "Usage: go_tables.sh <hap>" >&2; exit 1; fi
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" "${HAP}"

[ -s "${GO_TSV_SRC}" ] || { echo "ERROR: GO annotation missing: ${GO_TSV_SRC}" >&2; exit 1; }

mkdir -p "${GO_TABLE_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

Rscript "${SCRIPTDIR}/scripts/go_tables.R" "${GO_TSV_SRC}" "${GO_TERM2GENE_TSV}" "${GO_TERMS_TSV}"
echo "[${HAP}] done: ${GO_TABLE_DIR}"
