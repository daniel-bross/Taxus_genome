#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for step 04: comparison of the filtered GO terms of all
#          four haplotypes. Calls ora_compare.R.
# Author:  Malte Mader
# Input:   <PROJECT_DATA>/<hap>/03_ora/<hap>_go_ora_filtered.rds for
#          fh1 fh2 mh1 mh2 (step 03)
# Output:  <PROJECT_DATA>/04_compare/
#            all_haplotypes_go_ora_dotplot.pdf/.png
#            all_haplotypes_go_ora_filtered.tsv
# Steps:   1. read 00_config.sh (fh1, only for the paths)
#          2. all four rds files must exist, otherwise stop
#          3. load modules, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/ora_compare.sh   (after step 03 for all four haplotypes)
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" fh1 || exit 1

RDS=()
for H in fh1 fh2 mh1 mh2; do
  F="${PROJECT_DATA}/${H}/03_ora/${H}_go_ora_filtered.rds"
  [ -s "${F}" ] || { echo "ERROR: ${F} missing (03_ora ${H})" >&2; exit 1; }
  RDS+=("${F}")
done

mkdir -p "${COMPARE_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

Rscript "${SCRIPTDIR}/scripts/ora_compare.R" "${COMPARE_DIR}" "${ORA_SHOW_CATEGORY}" "${RDS[@]}"
echo "done: ${COMPARE_DIR}"
