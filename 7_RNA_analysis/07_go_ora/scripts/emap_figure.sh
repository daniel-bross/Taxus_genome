#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for step 05: combined enrichment-map figure of the
#          filtered GO terms of all haplotypes (one column per haplotype).
#          Writes the parameter table and calls emap_figure.R.
# Author:  Malte Mader
# Input:   <PROJECT_DATA>/<hap>/03_ora/<hap>_go_ora_filtered.rds for
#          fh1 fh2 mh1 mh2 (step 03)
# Output:  <PROJECT_DATA>/05_emap_figure/
#            go_emap_figure.pdf / .png
#            go_emap_figure_nodes.tsv, go_emap_figure_edges.tsv
#            go_emap_figure_params.tsv
# Fonts:   FONTCONFIG_FILE=06_figure/fonts/fonts.conf (italic DejaVu face),
#          as in 06_figure/scripts/figure_haplotype.sh
# Steps:   1. read 00_config.sh (fh1, only for the paths and EMAP_*)
#          2. all four rds files must exist, otherwise stop; panel titles =
#             ASSEMBLY_LABEL of config/haplotypes.sh
#          3. load modules, write the parameter table, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/emap_figure.sh   (after step 03 for all four haplotypes)
#          Override parameters (example: more terms per panel):
#            EMAP_SHOW_CATEGORY=20 bash scripts/emap_figure.sh
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" fh1 || exit 1

PANELS=()
for H in fh1 fh2 mh1 mh2; do
  F="${PROJECT_DATA}/${H}/03_ora/${H}_go_ora_filtered.rds"
  [ -s "${F}" ] || { echo "ERROR: ${F} missing (03_ora ${H})" >&2; exit 1; }
  LABEL="$(source "${GO_REPO_ROOT}/config/haplotypes.sh" "${H}" && echo "${ASSEMBLY_LABEL}")"
  PANELS+=("${H}|${LABEL}|${F}")
done

mkdir -p "${EMAP_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"
# Italic DejaVu face of 06_figure (italic P in the colour legend; missing on
# the compute nodes, see 06_figure/fonts/fonts.conf). Must be set before R
# starts, fontconfig reads its configuration only once.
export FONTCONFIG_FILE="${GO_REPO_ROOT}/06_figure/fonts/fonts.conf"

PARAMS="${EMAP_DIR}/go_emap_figure_params.tsv"
{
  printf 'key\tvalue\n'
  for k in EMAP_SHOW_CATEGORY EMAP_MIN_SIMILARITY EMAP_LABEL_WIDTH EMAP_SEED \
           EMAP_WIDTH_MM EMAP_HEIGHT_MM EMAP_DPI EMAP_FONT_FAMILY ORA_PADJ MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  printf 'GO_REPO_ROOT\t%s\n' "${GO_REPO_ROOT}"
  printf 'OUT_DIR\t%s\n' "${EMAP_DIR}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/emap_figure.R" "${EMAP_DIR}" "${PARAMS}" "${PANELS[@]}"
echo "done: ${EMAP_DIR}"
