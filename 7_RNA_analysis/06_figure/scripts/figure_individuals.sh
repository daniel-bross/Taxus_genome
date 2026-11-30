#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for the per-individual figures of one haplotype: load
#          modules, write the parameter table, call figure_individuals.R.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          paired exonic SNPs of the allele-fraction pipeline (hetDNA_cov10)
#          and - for fh1/mh1 - of the pyrophosphatase side pipeline (step 04),
#          exons and gene spans, INDIVIDUALS_TSV of 04_ase_allele_counts
# Output:  ${FIG_IND_DIR}/<hap>_individuals.pdf / .png and the TSVs of
#          figure_individuals.R
# Steps:   1. Read the configuration
#          2. For haplotypes with a pyrophosphatase model the result of step
#             04 must exist (otherwise the pyrophosphatase block would be
#             silently missing)
#          3. Write the parameter table, Rscript
# Tools:   Rscript
# Font:    FONTCONFIG_FILE=fonts/fonts.conf as in figure_haplotype.sh, so
#          that fig_font() finds the same font set on the compute nodes
# Modules: R/4.5.0
# Usage:   bash 06_figure/scripts/figure_individuals.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ -n "${GENE_PPA}" ] && [ ! -s "${PAIRED_TSV_PPA}" ]; then
  echo "ERROR: ${PAIRED_TSV_PPA} missing - run the pyrophosphatase steps 01-04 first." >&2
  exit 1
fi
[ -s "${PAIRED_TSV_4GENES}" ] || { echo "ERROR: ${PAIRED_TSV_4GENES} missing (allele-fraction pipeline step 04)" >&2; exit 1; }
[ -s "${INDIVIDUALS_TSV}" ] || { echo "ERROR: ${INDIVIDUALS_TSV} missing (04_ase_allele_counts)" >&2; exit 1; }

module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"
export FONTCONFIG_FILE="${SCRIPTDIR}/fonts/fonts.conf"
mkdir -p "${FIG_IND_DIR}"

PARAMS="${FIG_IND_DIR}/${HAP}_individuals_params_base.tsv"
if [ -n "${GENE_PPA}" ]; then
  EXONS_PPA="${PPA_REGION_DIR}/exons.bed"; GENES_PPA="${PPA_REGION_DIR}/genes.tsv"; PT_PPA="${PAIRED_TSV_PPA}"
else
  EXONS_PPA=""; GENES_PPA=""; PT_PPA=""
fi
{
  printf 'key\tvalue\n'
  for k in HAP GENE_AGL11 GENE_MADS GENE_PPA PAIRED_TSV_4GENES INDIVIDUALS_TSV FIG_IND_DIR \
           FIG_WIDTH_MM FIG_IND_HEIGHT_MM FIG_IND_FIXED_MM FIG_IND_ROWS FIG_DPI FIG_FONT_FAMILY FIG_EXON_PAD FIG_AXIS_DIGITS \
           FIG_TICK_MIN_FRAC FIG_IND_EXON_MIN_FRAC FIG_IND_GAP_MIN_FRAC MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  printf 'PAIRED_TSV_PPA\t%s\n' "${PT_PPA}"
  printf 'EXONS_4GENES\t%s\n' "${DNA_EXONS_BED_SRC}"
  printf 'GENES_4GENES\t%s\n' "${DNA_GENES_TSV_SRC}"
  printf 'EXONS_PPA\t%s\n' "${EXONS_PPA}"
  printf 'GENES_PPA\t%s\n' "${GENES_PPA}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/figure_individuals.R" "${PARAMS}"
echo "[${HAP}] done: ${FIG_IND_DIR}/${HAP}_*.pdf"
