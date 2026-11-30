#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 01 of the pyrophosphatase side pipeline: derive target
#          regions, exons, gene span and nested gene models for GENE_PPA of
#          one haplotype from the GTF, in exactly the formats written by
#          target_regions.sh (DNA-seq/RNA-seq pipelines) and sites.sh (ASE
#          pipeline).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          GTF of the reference (SRC_GTF_ANNO), .fai of the DNA reference
# Output:  ${PPA_REGION_DIR}/
#            dna_targets.bed   gene locus +- DNA_PAD (10 kb), 0-based half-open
#            rna_targets.bed   gene locus +- RNA_PAD_BP (1 kb), 0-based half-open
#            exons.bed         exons of all transcripts, 0-based half-open,
#                              column 4 = transcript
#            genes.tsv         gene contig start end strand span role product
#                              (1-based inclusive, with header)
#            nested_genes.tsv  other gene models in rna_targets (+- NESTED_PAD)
#          For haplotypes without a gene model (fh2, mh2) only the marker
#          ${PPA_PENDING_MARKER}; exit 0.
# Steps:   1. Read the configuration; without GENE_PPA write the marker, stop
#          2. Aggregate the gene span over all transcripts (as
#             target_regions.sh), cross-check against the gene line
#          3. Write the padded target regions, clipped at the contig end
#          4. Exons and nested gene models as in sites.sh
# Tools:   awk, sort
# Modules: none
# Usage:   bash 06_figure/scripts/ppa_regions.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

mkdir -p "${PPA_BASE}"
if [ -z "${GENE_PPA}" ]; then
  printf 'haplotype\t%s\ndate\t%s\nreason\tno gene model of pyrophosphatase 4 in this haplotype assembly\n' \
    "${HAP}" "$(date +%F)" > "${PPA_PENDING_MARKER}"
  echo "[${HAP}] no gene model of pyrophosphatase 4 - skipped."
  exit 0
fi
rm -f "${PPA_PENDING_MARKER}"

for F in "${SRC_GTF_ANNO}" "${DNA_REF}.fai"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
done
mkdir -p "${PPA_REGION_DIR}"
trap 'rm -f "${PPA_REGION_DIR}"/*.tmp.$$' EXIT
G="${GENE_PPA}"

# index($9, g".")==1: the transcript ID must start with "<gene>." (g7677 does
# not match g76770) - identical to target_regions.sh.
SPAN=$(awk -F'\t' -v g="${G}" '
  BEGIN { min="" }
  $3=="transcript" && index($9, g ".")==1 {
    if (min=="" || $4+0 < min) min=$4+0
    if ($5+0 > max) max=$5+0
    c=$1; s=$7
  }
  END { if (min=="") exit 1; printf "%s %d %d %s", c, min, max, s }' "${SRC_GTF_ANNO}") \
  || { echo "ERROR: no transcripts for ${G} in ${SRC_GTF_ANNO}" >&2; exit 1; }
set -- ${SPAN}
CONTIG=$1; START=$2; END=$3; STRAND=$4

GLINE=$(awk -F'\t' -v g="${G}" '$3=="gene" && $9==g { printf "%s %s %s %s", $1, $4, $5, $7 }' "${SRC_GTF_ANNO}")
if [ -n "${GLINE}" ] && [ "${GLINE}" != "${CONTIG} ${START} ${END} ${STRAND}" ]; then
  echo "ERROR: gene line (${GLINE}) differs from the transcript aggregation (${SPAN})" >&2; exit 1
fi
CLEN=$(awk -F'\t' -v c="${CONTIG}" '$1==c { print $2; exit }' "${DNA_REF}.fai")
[ -n "${CLEN}" ] || { echo "ERROR: contig ${CONTIG} missing in the .fai" >&2; exit 1; }

# GTF 1-based inclusive -> BED 0-based half-open: start-1.
write_target() {   # $1 = pad, $2 = output file
  local BS=$(( START - 1 - $1 )); local BE=$(( END + $1 ))
  [ "${BS}" -lt 0 ] && BS=0
  [ "${BE}" -gt "${CLEN}" ] && BE=${CLEN}
  printf '%s\t%d\t%d\t%s\n' "${CONTIG}" "${BS}" "${BE}" "${G}" > "$2.tmp.$$"
  mv -f "$2.tmp.$$" "$2"
}
write_target "${DNA_PAD}"    "${PPA_REGION_DIR}/dna_targets.bed"
write_target "${RNA_PAD_BP}" "${PPA_REGION_DIR}/rna_targets.bed"

PROD="soluble inorganic pyrophosphatase 4"
{ printf 'gene\tcontig\tstart\tend\tstrand\tspan\trole\tproduct\n'
  printf '%s\t%s\t%d\t%d\t%s\t%d\t%s\t%s\n' "${G}" "${CONTIG}" "${START}" "${END}" "${STRAND}" \
    "$(( END - START + 1 ))" "candidate" "${PROD}"
} > "${PPA_REGION_DIR}/genes.tsv.tmp.$$"
mv -f "${PPA_REGION_DIR}/genes.tsv.tmp.$$" "${PPA_REGION_DIR}/genes.tsv"

awk -F'\t' -v OFS='\t' -v g="${G}" '
  $3=="exon" {
    tx=$9; sub(/^.*transcript_id "/, "", tx); sub(/".*$/, "", tx)
    gg=tx; sub(/\..*$/, "", gg)
    if (gg==g) print $1, $4-1, $5, tx
  }' "${SRC_GTF_ANNO}" | sort -k1,1 -k2,2n -u > "${PPA_REGION_DIR}/exons.bed.tmp.$$"
[ -s "${PPA_REGION_DIR}/exons.bed.tmp.$$" ] || { echo "ERROR: no exons for ${G}" >&2; exit 1; }
mv -f "${PPA_REGION_DIR}/exons.bed.tmp.$$" "${PPA_REGION_DIR}/exons.bed"

# Nested gene models: same awk rule as sites.sh of the ASE pipeline.
{
  printf 'target_gene\tcontig\tstart\tend\tnested_gene\n'
  while IFS=$'\t' read -r C S E TG; do
    awk -F'\t' -v OFS='\t' -v c="${C}" -v s="${S}" -v e="${E}" -v g="${TG}" -v pad="${NESTED_PAD}" '
      $1 == c && $3 == "gene" && $5 > s && $4 <= e {
        id = $9; sub(/;.*/, "", id); gsub(/gene_id|"| /, "", id)
        if (id != g) print g, $1, ($4 - pad < 1 ? 1 : $4 - pad), $5 + pad, id
      }' "${SRC_GTF_ANNO}"
  done < "${PPA_REGION_DIR}/rna_targets.bed"
} > "${PPA_REGION_DIR}/nested_genes.tsv.tmp.$$"
mv -f "${PPA_REGION_DIR}/nested_genes.tsv.tmp.$$" "${PPA_REGION_DIR}/nested_genes.tsv"

echo "[${HAP}] ${G} ${CONTIG}:${START}-${END} (${STRAND}), $(wc -l < "${PPA_REGION_DIR}/exons.bed") exons, $(( $(wc -l < "${PPA_REGION_DIR}/nested_genes.tsv") - 1 )) nested gene models"
