#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Worker for the paired exon allele-frequency figure. Loads the
#          modules, creates the output directory, writes the parameter table
#          and calls af_paired_exon.R for ONE haplotype.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          long table of step 01 of this pipeline (AF_LONG_TSV)
# Output:  <PROJECT_DATA>/<hap>/03_paired_exon/
#            <hap>_paired_exon_params_base.tsv
#            <hap>_paired_exon_<variant>.png / .pdf
#            <hap>_paired_exon_<variant>_plotted.tsv / _filter.tsv / _params.tsv
#          With the defaults below <variant> = hetDNA_cov10 (the variant used
#          by the publication figure).
# Steps:   1. read 00_config.sh (sets AF_LONG_TSV, modules, R_LIBS)
#          2. missing long table: skip cleanly (exit 0) instead of aborting -
#             for haplotypes without DNA side (marker DATA_PENDING)
#          3. load modules, write the parameter table, call Rscript
# Tools:   Rscript
# Modules: R/4.5.0 (MOD_R of 00_config.sh)
# Usage:   bash scripts/af_paired_exon.sh fh1
#          Override parameters (example: no genotype filter):
#            PE_DNA_GT= bash scripts/af_paired_exon.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

HAP="${1:-}"
if [ -z "${HAP}" ]; then echo "Usage: af_paired_exon.sh <hap>" >&2; exit 1; fi
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" "${HAP}"

# Own parameters.
# Threshold on ad_ref + ad_alt, the SAME for both data types. 10 is above
# SITE_MIN_DP = 8 of the ASE site list, so for the DNA side the figure is
# stricter than the site list it builds on. For the RNA side it is
# deliberately lower than the depth of 20 reads used for site-level calls,
# so that thinly covered genes (AGL11) still have points.
PE_MIN_COV="${PE_MIN_COV:-10}"
PE_MIN_N_BOX="${PE_MIN_N_BOX:-3}"       # box only for MORE than 3 points
PE_DUPMODE="${PE_DUPMODE:-${AF_DUPMODE}}"
PE_ROLES="${PE_ROLES:-test,calib}"      # role filter of the ASE pipeline;
                                        # independent of PE_DNA_GT
# Only SNPs heterozygous in the DNA. With homozygous DNA only one allele is
# present in the genome; the RNA allele frequency then measures the noise
# floor and sticks to 0 or 1. Empty = all genotypes; the output files carry
# the variant ("hetDNA"/"allGT") in their names and do not overwrite each
# other.
PE_DNA_GT="${PE_DNA_GT-0/1}"
PE_ROLE_ORDER="${PE_ROLE_ORDER:-${AF_ROLE_ORDER}}"
PE_FONT_FAMILY="${PE_FONT_FAMILY:-${AF_FONT_FAMILY}}"

OUT_DIR="${OUT_BASE}/03_paired_exon"

if [ ! -s "${AF_LONG_TSV}" ]; then
  echo "[${HAP}] long table missing (${AF_LONG_TSV}) - skipped." >&2
  mkdir -p "${OUT_DIR}"
  printf 'haplotype\t%s\ndate\t%s\nreason\tAF_LONG_TSV missing (step 01 of the allele-fraction pipeline not run)\n' \
    "${HAP}" "$(date +%F)" > "${OUT_DIR}/DATA_PENDING"
  exit 0
fi

mkdir -p "${OUT_DIR}"
module purge && module load "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

PARAMS="${OUT_DIR}/${HAP}_paired_exon_params_base.tsv"
{
  printf 'key\tvalue\n'
  for k in HAP PE_MIN_COV PE_MIN_N_BOX PE_DUPMODE PE_ROLES PE_DNA_GT PE_ROLE_ORDER \
           PE_FONT_FAMILY MOD_R R_LIBS_USER_DIR; do
    printf '%s\t%s\n' "$k" "${!k}"
  done
  printf 'AF_LONG_TSV\t%s\n' "${AF_LONG_TSV}"
  printf 'INDIVIDUALS_TSV\t%s\n' "$(af_repo_rel "${INDIVIDUALS_TSV}")"
  printf 'AF_REPO_ROOT\t%s\n' "${AF_REPO_ROOT}"
  printf 'OUT_DIR\t%s\n' "${OUT_DIR}"
} > "${PARAMS}"

Rscript "${SCRIPTDIR}/scripts/af_paired_exon.R" "${HAP}" "${AF_LONG_TSV}" \
  "${OUT_DIR}" "${INDIVIDUALS_TSV}" "${PARAMS}"
echo "[${HAP}] done: ${OUT_DIR}"
