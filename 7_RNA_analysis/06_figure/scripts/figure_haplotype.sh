#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for the publication figure of one haplotype: load modules,
#          write the parameter table, call figure_haplotype.R.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          DESeq2 results of run1 (June) and run2 (July),
#          metadata/rna_sample_sheet.tsv, paired exonic SNPs of the
#          allele-fraction pipeline (hetDNA_cov10) and - for fh1/mh1 - of the
#          pyrophosphatase side pipeline (step 04)
# Output:  ${FIG_DIR}/<hap>_figure.pdf / .png and the TSVs of figure_haplotype.R
# Steps:   1. Read the configuration
#          2. For haplotypes with a pyrophosphatase gene model the result of
#             step 04 must exist (otherwise stop - a figure with an empty
#             panel h could not be told apart from "no SNPs")
#          3. Write the parameter table, Rscript
# Tools:   Rscript
# Fonts:   FONTCONFIG_FILE=fonts/fonts.conf - adds the italic DejaVu face,
#          which is missing on the compute nodes
# Modules: R/4.5.0
# Usage:   bash 06_figure/scripts/figure_haplotype.sh fh1
#          other font: FIG_FONT_FAMILY="Liberation Sans" bash ... fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ -n "${GENE_PPA}" ] && [ ! -s "${PAIRED_TSV_PPA}" ]; then
  echo "ERROR: ${PAIRED_TSV_PPA} missing - run the pyrophosphatase steps 01-04 first." >&2
  exit 1
fi
[ -s "${PAIRED_TSV_4GENES}" ] || { echo "ERROR: ${PAIRED_TSV_4GENES} missing (allele-fraction pipeline step 04)" >&2; exit 1; }

module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"
# Italic DejaVu face shipped with this repository (missing on the compute
# nodes, see fonts/fonts.conf); must be set before R starts, fontconfig reads
# its configuration only once.
export FONTCONFIG_FILE="${SCRIPTDIR}/fonts/fonts.conf"
mkdir -p "${FIG_DIR}"

PARAMS="${FIG_DIR}/${HAP}_figure_params_base.tsv"
if [ -n "${GENE_PPA}" ]; then
  EXONS_PPA="${PPA_REGION_DIR}/exons.bed"; GENES_PPA="${PPA_REGION_DIR}/genes.tsv"; PT_PPA="${PAIRED_TSV_PPA}"
else
  EXONS_PPA=""; GENES_PPA=""; PT_PPA=""
fi
{
  printf 'key\tvalue\n'
  for k in HAP GENE_AGL11 GENE_MADS GENE_PPA DESEQ_JUNE_DIR DESEQ_JULY_DIR RNA_SAMPLE_SHEET \
           PAIRED_TSV_4GENES FIG_DIR FIG_PADJ FIG_LFC FIG_WIDTH_MM FIG_HEIGHT_MM FIG_DPI \
           FIG_FONT_FAMILY FIG_EXON_PAD FIG_AXIS_DIGITS FIG_TICK_MIN_FRAC FIG_ROW1_WEIGHT FIG_ROW2_WEIGHT FIG_AF_SEX MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  printf 'PAIRED_TSV_PPA\t%s\n' "${PT_PPA}"
  printf 'EXONS_4GENES\t%s\n' "${DNA_EXONS_BED_SRC}"
  printf 'GENES_4GENES\t%s\n' "${DNA_GENES_TSV_SRC}"
  printf 'EXONS_PPA\t%s\n' "${EXONS_PPA}"
  printf 'GENES_PPA\t%s\n' "${GENES_PPA}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/figure_haplotype.R" "${PARAMS}"
echo "[${HAP}] done: ${FIG_DIR}/${HAP}_figure.pdf"
