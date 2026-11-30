#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 01 of the ASE pipeline: site list per individual from the
#          DNA-seq SNP VCF. Heterozygous SNPs (role test) with filter flags,
#          homozygous SNPs as calibration sites (role calib), stratum per
#          site (exon/flank/intron/nested_gene), position lists for bcftools.
# Author:  Malte Mader
# Input:   $1 = haplotype; DNA-seq: <hap>_snps.vcf.gz (+.csi),
#          <hap>_variant_annotation.tsv; RNA-seq: targets.bed, exons.bed,
#          genes.tsv, GTF, SplitNCigarReads BAMs; data/individuals.tsv
# Output:  ${SITES_DIR}/<hap>_nested_genes.tsv (always),
#          ${SITES_DIR}/DNA_PENDING (only with DNA_AVAILABLE=no, then stop),
#          ${SITES_DIR}/<hap>_<dna_id>_{sites,mpileup,alleles}.tsv,
#          ${SITES_DIR}/<hap>_sites_filterlog.tsv
# Steps:   1. nested gene models per target region from the GTF (+- NESTED_PAD)
#          2. check DNA_AVAILABLE; if no, write the marker and exit 0
#          3. check inputs and individuals (VCF header, BAMs)
#          4. per individual bcftools query -> sites_classify.awk -> raw table;
#             an empty query stream or an empty raw table is an ERROR, exit 1
#          5. positions at which any individual is test/pass=1
#          6. per individual: calib only at these positions; sites.tsv,
#             mpileup.tsv, alleles.tsv (pass=1 only); extend the filter log
# Tools:   bcftools query, awk, sort
# Modules: bcftools/1.22
# Usage:   scripts/sites.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
module purge && module load "${MOD_BCFTOOLS}"
AWK_PROG="${SCRIPTDIR}/scripts/sites_classify.awk"
mkdir -p "${SITES_DIR}"
# Set up the clean-up of intermediate files before the first tmp write
VCF_SAMPLES="${SITES_DIR}/.vcf_samples.$$"
trap 'rm -f "${VCF_SAMPLES}" "${SITES_DIR}"/.*.$$ "${SITES_DIR}"/*.tmp.$$' EXIT

for F in "${RNA_TARGETS_BED}" "${RNA_EXONS_BED}" "${RNA_GENES_TSV}" "${RNA_GTF}" "${INDIVIDUALS_TSV}" "${AWK_PROG}"; do
  [ -s "${F}" ] || { echo "ERROR: input missing or empty: ${F}" >&2; exit 1; }
done

# --- 1. Nested gene models (independent of the DNA side) --------------------
# The GTF is 1-based inclusive, targets.bed 0-based half-open. A gene
# overlaps the region if gene_end > bed_start and gene_start <= bed_end.
NESTED="${SITES_DIR}/${HAP}_nested_genes.tsv"
{
  printf 'target_gene\tcontig\tstart\tend\tnested_gene\n'
  while IFS=$'\t' read -r C S E G; do
    awk -F'\t' -v OFS='\t' -v c="${C}" -v s="${S}" -v e="${E}" -v g="${G}" -v pad="${NESTED_PAD}" '
      $1 == c && $3 == "gene" && $5 > s && $4 <= e {
        id = $9; sub(/;.*/, "", id); gsub(/gene_id|"| /, "", id)
        if (id != g) print g, $1, ($4 - pad < 1 ? 1 : $4 - pad), $5 + pad, id
      }' "${RNA_GTF}"
  done < "${RNA_TARGETS_BED}"
} > "${NESTED}.tmp.$$" && mv "${NESTED}.tmp.$$" "${NESTED}"
echo "sites.sh ${HAP}: $(tail -n +2 "${NESTED}" | grep -c . || true) nested gene models"

# --- 2. DNA side available? -------------------------------------------------
if [ "${DNA_AVAILABLE}" != "yes" ]; then
  printf 'haplotype\t%s\ndate\t%s\nreason\tDNA-seq pipeline not run for %s (BAM_AVAILABLE=%s); DNA_AVAILABLE=no in 00_config.sh\n' \
    "${HAP}" "$(date +%F)" "${HAP}" "${DNA_BAM_AVAILABLE}" > "${DNA_PENDING_MARKER}.tmp.$$"
  mv "${DNA_PENDING_MARKER}.tmp.$$" "${DNA_PENDING_MARKER}"
  echo "sites.sh ${HAP}: DNA pending, marker written: ${DNA_PENDING_MARKER}"
  exit 0
fi
rm -f "${DNA_PENDING_MARKER}"

# --- 3. Inputs and individuals ----------------------------------------------
for F in "${DNA_SNPS_VCF}" "${DNA_SNPS_VCF}.csi" "${DNA_ANNO_TSV}"; do
  [ -s "${F}" ] || { echo "ERROR: DNA-seq input missing: ${F}" >&2; exit 1; }
done
NIND=$(tail -n +2 "${INDIVIDUALS_TSV}" | grep -c . || true)
[ "${NIND}" -eq "${EXPECT_N_IND}" ] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT_N_IND}" >&2; exit 1; }
bcftools query -l "${DNA_SNPS_VCF}" > "${VCF_SAMPLES}"
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  grep -qx "${DNA_ID}" "${VCF_SAMPLES}" || { echo "ERROR: ${DNA_ID} missing in the VCF header" >&2; exit 1; }
  [ -s "${RNA_BAM_DIR}/${RNA_ID}.SR.bam" ] || { echo "ERROR: BAM missing: ${RNA_BAM_DIR}/${RNA_ID}.SR.bam" >&2; exit 1; }
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# --- 4. Raw tables per individual --------------------------------------------
HDR=$(printf 'gene\tcontig\tpos\tref\talt\trole\tgt\tdna_dp\tdna_ad_ref\tdna_ad_alt\tdna_gq\tdna_ab\tparalog\tstratum\tf_gq\tf_dp\tf_ad\tf_ab\tf_paralog\tpass\tabsent_allele')
LOG="${SITES_DIR}/${HAP}_sites_filterlog.tsv"
printf 'dna_id\tcriterion\tn\n' > "${LOG}.tmp.$$"
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  RAW="${SITES_DIR}/.${HAP}_${DNA_ID}_raw.$$"
  # -T with a .bed file: bcftools recognises BED by the suffix and converts
  # the 0-based coordinates itself
  bcftools query -s "${DNA_ID}" -T "${RNA_TARGETS_BED}" \
      -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%DP\t%AD\t%GQ]\n' "${DNA_SNPS_VCF}" \
    | awk -f "${AWK_PROG}" -v min_gq="${SITE_MIN_GQ}" -v min_dp="${SITE_MIN_DP}" -v min_ad="${SITE_MIN_AD}" \
          -v ab_min="${SITE_AB_MIN}" -v ab_max="${SITE_AB_MAX}" -v dna_id="${DNA_ID}" -v logfile="${LOG}.tmp.$$" \
          "${DNA_ANNO_TSV}" "${RNA_EXONS_BED}" "${RNA_GENES_TSV}" "${RNA_TARGETS_BED}" "${NESTED}" - > "${RAW}"
  # An empty query stream (e.g. contig names do not match the BED) or an
  # empty raw table is an error, not a result full of zeros
  NROWS=$(awk -F'\t' -v d="${DNA_ID}" '$1==d && $2=="n_rows" {print $3}' "${LOG}.tmp.$$")
  if [ -z "${NROWS}" ] || [ "${NROWS}" -eq 0 ] || [ ! -s "${RAW}" ]; then
    echo "ERROR: ${DNA_ID}: bcftools query returned ${NROWS:-0} records, raw table $(grep -c . "${RAW}" || true) lines (contig names? target regions? sample name?)" >&2
    exit 1
  fi
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# --- 5. Positions with at least one test/pass=1 ------------------------------
HETPASS="${SITES_DIR}/.hetpass.$$"
cat "${SITES_DIR}"/.${HAP}_*_raw.$$ | awk -F'\t' '$6=="test" && $20==1 {print $2":"$3":"$4":"$5}' | sort -u > "${HETPASS}"

# --- 6. Final tables ---------------------------------------------------------
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  RAW="${SITES_DIR}/.${HAP}_${DNA_ID}_raw.$$"
  OUT="${SITES_DIR}/${HAP}_${DNA_ID}_sites.tsv"
  { echo "${HDR}"
    awk -F'\t' -v OFS='\t' 'NR==FNR { hp[$1]=1; next }
         $6=="test" { print; next }
         $6=="calib" && (($2":"$3":"$4":"$5) in hp) { print }' "${HETPASS}" "${RAW}"
  } > "${OUT}.tmp.$$" && mv "${OUT}.tmp.$$" "${OUT}"
  NCAL=$(awk -F'\t' 'NR>1 && $6=="calib"' "${OUT}" | grep -c . || true)
  printf '%s\tn_calib_final\t%d\n' "${DNA_ID}" "${NCAL}" >> "${LOG}.tmp.$$"
  MP="${SITES_DIR}/${HAP}_${DNA_ID}_mpileup.tsv"; AL="${SITES_DIR}/${HAP}_${DNA_ID}_alleles.tsv"
  awk -F'\t' -v OFS='\t' 'NR>1 && $20==1 {print $2, $3, $4","$5}' "${OUT}" | sort -k1,1 -k2,2n > "${AL}.tmp.$$"
  cut -f1,2 "${AL}.tmp.$$" > "${MP}.tmp.$$"
  mv "${AL}.tmp.$$" "${AL}"; mv "${MP}.tmp.$$" "${MP}"
  echo "sites.sh ${HAP} ${DNA_ID}: $(awk -F'\t' 'NR>1 && $6=="test" && $20==1' "${OUT}" | grep -c . || true) test sites, ${NCAL} calib sites"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")
# Filter log: criteria per individual in a fixed order
{ head -1 "${LOG}.tmp.$$"; tail -n +2 "${LOG}.tmp.$$" | sort -s -k1,1; } > "${LOG}.sorted.$$" && mv "${LOG}.sorted.$$" "${LOG}"
rm -f "${LOG}.tmp.$$"
echo "sites.sh ${HAP}: done"
