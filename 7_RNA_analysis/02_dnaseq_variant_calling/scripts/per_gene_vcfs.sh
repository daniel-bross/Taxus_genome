#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Splits the filtered VCFs by target gene and writes an annotation
#          table per variant (type, position, exon overlap, number of called
#          individuals, number of heterozygotes, depth and paralog flag).
# Author:  Malte Mader
# Input:   $1 = haplotype; filtered VCFs of step 06, data/<hap>_targets.bed,
#          data/<hap>_exons.bed, data/samples.tsv
# Output:  ${GENEVCF_DIR}/<gene>_{snps,indels}.vcf.gz (+ .csi),
#          ${GENEVCF_DIR}/${HAP}_variant_annotation.tsv with the columns
#          gene type contig pos ref alt qual n_called n_het dp paralog
#          in_exon transcript
# Steps:   1. median depth (INFO/DP) of the haplotype over the WHOLE filtered
#             VCF (SNPs + indels), the reference of the paralog flag,
#             measured
#          2. per gene and type cut out with bcftools view -r, index
#          3. per variant determine n_called, n_het, dp and apply the
#             paralog flag (00_config.sh: PARALOG_MIN_HET_FRAC,
#             PARALOG_DP_FACTOR, PARALOG_MIN_CALLED_FRAC)
#          4. exon overlap per variant (BED 0-based half-open versus VCF
#             1-based -- the conversion is explicit in the awk code)
#          5. write the table atomically
# Tools:   bcftools, awk
# Modules: bcftools/1.22, htslib/1.22.1
# Usage:   scripts/per_gene_vcfs.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ "${BAM_AVAILABLE}" != "yes" ]; then
  echo "ERROR: BAM_AVAILABLE=${BAM_AVAILABLE} for ${HAP} -- no source BAMs configured." >&2
  echo "Expected source according to 00_config.sh: ${BAM_SRC_DIR}" >&2
  echo "If the BAMs are available, set DNA_BAM_SRC_DIR (config/paths.sh) and BAM_AVAILABLE (00_config.sh)." >&2
  exit 1
fi

module purge
module load "${MOD_BCFTOOLS}"
module load "${MOD_HTSLIB}"

for F in "${TARGETS_BED}" "${EXONS_BED}" "${SAMPLES_TSV}" \
         "${FILTVCF_DIR}/${HAP}_filtered.vcf.gz" \
         "${FILTVCF_DIR}/${HAP}_snps.vcf.gz" "${FILTVCF_DIR}/${HAP}_indels.vcf.gz"; do
  if [ ! -r "${F}" ]; then echo "ERROR: not readable: ${F}" >&2; exit 1; fi
done

mkdir -p "${GENEVCF_DIR}"
ANNO="${GENEVCF_DIR}/${HAP}_variant_annotation.tsv"
ANNO_TMP="${ANNO}.tmp.$$"
ROWS=$(mktemp)
# The trap also removes the per-gene temporary VCFs of the loop below
# ("<gene>_<type>.vcf.gz.tmp.<pid>").
trap 'rm -f "${ANNO_TMP}" "${ROWS}" "${GENEVCF_DIR}"/*.vcf.gz.tmp.$$' EXIT

# --- 0. Number of individuals, derived from samples.tsv (never hard-coded).
# Denominator of PARALOG_MIN_CALLED_FRAC: the fraction refers to ALL
# individuals, not to the called ones -- otherwise it would be trivially met.
NIND=$(tail -n +2 "${SAMPLES_TSV}" | grep -c . || true)
if [ "${NIND}" -lt 1 ]; then echo "ERROR: ${SAMPLES_TSV} contains no individuals" >&2; exit 1; fi

# --- 1. Median depth of the haplotype -------------------------------------------
# From the WHOLE filtered VCF (SNPs + indels together, before splitting by
# gene). "sort -n" + middle position instead of an external statistics tool.
MEDIAN_DP=$(bcftools query -f '%INFO/DP\n' "${FILTVCF_DIR}/${HAP}_filtered.vcf.gz" \
  | sort -n | awk '{a[NR]=$1} END{
      if (NR==0) print 0
      else if (NR%2==1) print a[(NR+1)/2]
      else print (a[NR/2]+a[NR/2+1])/2
    }')
if [ -z "${MEDIAN_DP}" ] || awk -v m="${MEDIAN_DP}" 'BEGIN{exit !(m<=0)}'; then
  echo "ERROR: median depth for ${HAP} could not be determined (${MEDIAN_DP})" >&2
  exit 1
fi
echo "${HAP}: median INFO/DP over ${FILTVCF_DIR}/${HAP}_filtered.vcf.gz = ${MEDIAN_DP}"

# --- 2./3. Cut out per gene and type, annotate -----------------------------------
while IFS=$'\t' read -r CONTIG BSTART BEND GENE; do
  # BED is 0-based and half-open, the bcftools region is 1-based and
  # inclusive: [BSTART, BEND) becomes BSTART+1..BEND.
  REGION="${CONTIG}:$(( BSTART + 1 ))-${BEND}"
  for T in snps indels; do
    SRC="${FILTVCF_DIR}/${HAP}_${T}.vcf.gz"
    OUT="${GENEVCF_DIR}/${GENE}_${T}.vcf.gz"
    TMP="${OUT}.tmp.$$"
    bcftools view -r "${REGION}" -Oz -o "${TMP}" "${SRC}"
    mv -f "${TMP}" "${OUT}"
    bcftools index -c "${OUT}"

    # n_called: genotypes that are NOT ./. -- a missing genotype means "not
    # callable", not "homozygous reference".
    # n_het: genotypes with two different alleles among the called ones.
    # Variants are biallelic after bcftools norm -m -any (step 05); the split
    # pattern covers both "/" and "|".
    # dp: INFO/DP of the variant -- basis of the paralog flag.
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t[%GT\t]\n' "${OUT}" \
      | awk -F'\t' -v OFS='\t' -v g="${GENE}" -v t="${T}" \
            -v minhet="${PARALOG_MIN_HET_FRAC}" -v dpfac="${PARALOG_DP_FACTOR}" \
            -v mincf="${PARALOG_MIN_CALLED_FRAC}" -v med="${MEDIAN_DP}" -v nind="${NIND}" '{
          dp = $6
          nc = 0; nh = 0
          for (i = 7; i <= NF; i++) {
            gt = $i
            if (gt == "") continue
            if (gt == "./." || gt == "." || gt == ".|.") continue
            nc++
            split(gt, al, /[\/|]/)
            if (al[1] != al[2]) nh++
          }
          # Paralog flag: flagged, not removed. All three conditions must
          # hold (see 00_config.sh).
          par = 0
          if (nc > 0) {
            hf = nh / nc
            cf = nc / nind
            if (hf >= minhet && dp >= dpfac * med && cf >= mincf) par = 1
          }
          print g, t, $1, $2, $3, $4, $5, nc, nh, dp, par
        }' >> "${ROWS}"
  done
done < "${TARGETS_BED}"

# --- 4. Exon overlap ---------------------------------------------------------------
# exons.bed: contig, start0, end, transcript. A variant at the 1-based
# position P lies in the exon if start0 <= P-1 < end.
{
  printf 'gene\ttype\tcontig\tpos\tref\talt\tqual\tn_called\tn_het\tdp\tparalog\tin_exon\ttranscript\n'
  awk -F'\t' -v OFS='\t' '
    NR==FNR { n++; ec[n]=$1; es[n]=$2; ee[n]=$3; et[n]=$4; next }
    {
      inex = 0; tx = "-"
      p0 = $4 - 1                      # VCF 1-based -> BED 0-based
      for (i = 1; i <= n; i++)
        if ($3 == ec[i] && p0 >= es[i] && p0 < ee[i]) { inex = 1; tx = et[i]; break }
      print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, inex, tx
    }' "${EXONS_BED}" "${ROWS}"
} > "${ANNO_TMP}"

# --- 5. Check and move atomically ---------------------------------------------------
NROW=$(tail -n +2 "${ANNO_TMP}" | grep -c . || true)
if [ "${NROW}" -lt 1 ]; then echo "ERROR: annotation table would be empty" >&2; exit 1; fi

# The key (contig,pos,ref,alt) must be unique -- downstream steps join
# genotypes on it. After "norm -m -any", several rows can share a position
# (SNP and indel, or split ALT alleles).
DUPK=$(tail -n +2 "${ANNO_TMP}" | awk -F'\t' '{print $3"\t"$4"\t"$5"\t"$6}' | sort | uniq -d | grep -c . || true)
if [ "${DUPK}" -gt 0 ]; then
  echo "ERROR: ${DUPK} duplicate keys (contig/pos/ref/alt) in the annotation table" >&2
  exit 1
fi

mv -f "${ANNO_TMP}" "${ANNO}"

NEX=$(awk -F'\t' 'NR>1 && $12==1' "${ANNO}" | grep -c . || true)
NPAR=$(awk -F'\t' 'NR>1 && $11==1' "${ANNO}" | grep -c . || true)
echo "${HAP}: ${NROW} variants annotated, ${NEX} in exons, ${NPAR} paralog-suspect -> ${ANNO}"
