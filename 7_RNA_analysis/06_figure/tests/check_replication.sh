#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Shows that the pyrophosphatase side pipeline (steps 01-04) gives
#          the same numbers as the main chain
#          02_dnaseq_variant_calling -> 03_rnaseq_bam_processing ->
#          04_ase_allele_counts -> 05_allele_fraction. To this end it runs
#          the side pipeline on a gene that the main chain has already
#          analysed, into a scratch directory, and compares the paired
#          exonic SNPs row by row.
# Author:  Malte Mader
# Input:   $1 = haplotype, $2 = gene ID of one of the four target genes
#          (e.g. g1446, the mannosyltransferase of fh1), $3 = scratch directory
# Output:  stdout: row counts and result; exit 0 = identical, 1 = difference
# Steps:   1. Steps 01-04 with GENE_PPA_OVERRIDE and PUB_DATA_OVERRIDE
#          2. Extract the compared columns from both plotted.tsv (without
#             gene_role, x and n_grp - they depend on the label and on the
#             gene set of the facet), sort, diff
# Tools:   awk, sort, diff
# Modules: none (the steps load their modules themselves)
# Usage:   bash 06_figure/tests/check_replication.sh fh1 g1446 /path/to/scratch
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype}"; GENE="${2:?gene ID}"; SCR="${3:?scratch directory}"
PUB="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export GENE_PPA_OVERRIDE="${GENE}" PUB_DATA_OVERRIDE="${SCR}" PPA_ROLE_OVERRIDE="Replicate"
for S in ppa_regions ppa_dna ppa_rna ppa_paired; do
  bash "${PUB}/scripts/${S}.sh" "${HAP}" > "${SCR}/${HAP}_${S}.log" 2>&1 \
    || { echo "ERROR in ${S}, see ${SCR}/${HAP}_${S}.log" >&2; exit 1; }
done
source "${PUB}/00_config.sh" "${HAP}"
cols='BEGIN{FS=OFS="\t"} NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}
      $c["gene"]==g {print $c["datatype"],$c["dna_id"],$c["contig"],$c["pos"],$c["ref"],$c["alt"],$c["gt"],$c["dp"],$c["ad_ref"],$c["ad_alt"],$c["cov"],$c["af"]}'
awk -v g="${GENE}" "${cols}" "${PAIRED_TSV_4GENES}" | sort > "${SCR}/${HAP}_${GENE}_original.tsv"
awk -v g="${GENE}" "${cols}" "${PAIRED_TSV_PPA}"    | sort > "${SCR}/${HAP}_${GENE}_replicate.tsv"
N1=$(wc -l < "${SCR}/${HAP}_${GENE}_original.tsv"); N2=$(wc -l < "${SCR}/${HAP}_${GENE}_replicate.tsv")
echo "[${HAP}] ${GENE}: main chain ${N1} rows, side pipeline ${N2} rows"
[ "${N1}" -gt 0 ] || { echo "ERROR: the main chain has no row for ${GENE}" >&2; exit 1; }
if diff "${SCR}/${HAP}_${GENE}_original.tsv" "${SCR}/${HAP}_${GENE}_replicate.tsv"; then
  echo "[${HAP}] ${GENE}: IDENTICAL"
else
  echo "[${HAP}] ${GENE}: DIFFERENT" >&2; exit 1
fi
