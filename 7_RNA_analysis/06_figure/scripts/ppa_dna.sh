#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 02 of the pyrophosphatase side pipeline: call, filter and
#          annotate (paralogy) the DNA variants of the pyrophosphatase region
#          and write the site lists of the ASE pipeline. Every stage repeats
#          the commands and parameters of the source pipeline for a single
#          target region:
#            subset_bams.sh / call_variants.sh / filter_variants.sh /
#            per_gene_vcfs.sh   (02_dnaseq_variant_calling)
#            sites.sh + sites_classify.awk   (04_ase_allele_counts)
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | mh1; fh2/mh2 are skipped)
#          original DNA BAMs (DNA_BAM_SRC_DIR/<lib>_MKDUP.bam + .csi),
#          samples.tsv of the DNA-seq pipeline, step 01 (01_regions/)
# Output:  ${PPA_DNA_DIR}/
#            bam/<ind>.bam(.csi)          subset per individual, SM = individual
#            <hap>_raw.vcf.gz             mpileup | call | norm
#            <hap>_filtered.vcf.gz        QUAL, setGT DP, F_MISSING
#            <hap>_snps.vcf.gz            SNPs only
#            <hap>_variant_annotation.tsv paralogy flag (format of per_gene_vcfs.sh)
#            sites/<hap>_<dna_id>_sites.tsv / _alleles.tsv / _mpileup.tsv
#            sites/<hap>_sites_filterlog.tsv
# Steps:   1. Configuration; without a gene model stop (exit 0)
#          2. Per individual: samtools view -M -L on the target region,
#             rewrite the SM tag to the individual (DS/SM check as in
#             subset_bams.sh), index
#          3. bcftools mpileup | call -m -v | norm -m -any
#          4. Remove QUAL < MIN_QUAL, set genotypes with DP < MIN_DP to ./.,
#             F_MISSING filter, SNP subset
#          5. Paralogy: >= 90 % het AND INFO/DP >= 1.5 x median AND
#             >= 80 % called. The median is taken from the filtered VCF of
#             the DNA-seq pipeline (its four target regions) so that the
#             criterion is the same for all genes.
#          6. sites_classify.awk of the ASE pipeline per individual (query
#             over rna_targets.bed as in sites.sh), then calib only at sites
#             that passed as test in at least one individual
# Tools:   samtools 1.22.1, bcftools 1.22, htslib 1.22.1, awk
# Modules: samtools/1.22.1, bcftools/1.22, htslib/1.22.1
# Usage:   bash 06_figure/scripts/ppa_dna.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ -z "${GENE_PPA}" ]; then echo "[${HAP}] no gene model - skipped."; exit 0; fi
[ "${DNA_BAM_AVAILABLE}" = "yes" ] || { echo "ERROR: BAM_AVAILABLE=${DNA_BAM_AVAILABLE} for ${HAP}" >&2; exit 1; }

module purge
module load "${MOD_SAMTOOLS}" "${MOD_BCFTOOLS}" "${MOD_HTSLIB}"

TGT_DNA="${PPA_REGION_DIR}/dna_targets.bed"
TGT_RNA="${PPA_REGION_DIR}/rna_targets.bed"
EXONS="${PPA_REGION_DIR}/exons.bed"
GENES="${PPA_REGION_DIR}/genes.tsv"
NESTED="${PPA_REGION_DIR}/nested_genes.tsv"
AWK_SITES="${AWK_SITES_CLASSIFY}"
for F in "${TGT_DNA}" "${TGT_RNA}" "${EXONS}" "${GENES}" "${NESTED}" "${DNA_SAMPLES_TSV}" \
         "${DNA_REF}" "${DNA_REF}.fai" "${DNA_FILTERED_ALL_VCF}" "${AWK_SITES}" "${INDIVIDUALS_TSV}"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
done

BAMDIR="${PPA_DNA_DIR}/bam"; SITEDIR="${PPA_DNA_DIR}/sites"
mkdir -p "${BAMDIR}" "${SITEDIR}"
trap 'rm -f "${PPA_DNA_DIR}"/*.tmp.$$ "${BAMDIR}"/*.$$ "${SITEDIR}"/.*.$$ "${SITEDIR}"/*.tmp.$$' EXIT

# --- 2. Subset BAMs --------------------------------------------------------
# The @RG lines of some source BAMs are separated by spaces instead of tabs;
# norm_rg is taken from subset_bams.sh.
norm_rg() { awk -F'\t' -v OFS='\t' '/^@RG/{gsub(/[ \t]+/, "\t")} {print}'; }
BAM_LIST="${PPA_DNA_DIR}/bam_list.txt"
: > "${BAM_LIST}.tmp.$$"
while IFS=$'\t' read -r IND LIB SEX EXPSM; do
  SRC="${DNA_BAM_SRC_DIR}/${LIB}_MKDUP.bam"
  [ -r "${SRC}" ] && [ -r "${SRC}.csi" ] || { echo "ERROR: source BAM/CSI missing: ${SRC}" >&2; exit 1; }
  OUT="${BAMDIR}/${IND}.bam"; RAW="${OUT}.raw.$$"; HDR="${OUT}.hdr.$$"; TMP="${OUT}.new.$$"
  samtools view -@ "${DNA_THREADS}" -b -M -L "${TGT_DNA}" -o "${RAW}" "${SRC}"
  DS=$(samtools view -H "${RAW}" | norm_rg | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i ~ /^DS:/) print substr($i,4)}' | sort -u)
  SM_OLD=$(samtools view -H "${RAW}" | norm_rg | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i ~ /^SM:/) print substr($i,4)}' | sort -u)
  [ "${DS}" = "${IND}" ]     || { echo "ERROR: ${LIB}: DS '${DS}' instead of '${IND}'" >&2; exit 1; }
  [ "${SM_OLD}" = "${EXPSM}" ] || { echo "ERROR: ${LIB}: SM '${SM_OLD}' instead of '${EXPSM}'" >&2; exit 1; }
  samtools view -H "${RAW}" | norm_rg \
    | awk -F'\t' -v OFS='\t' -v sm="${IND}" '/^@RG/ { for (i=1; i<=NF; i++) if ($i ~ /^SM:/) $i = "SM:" sm } { print }' > "${HDR}"
  samtools reheader "${HDR}" "${RAW}" > "${TMP}"
  N_RAW=$(samtools view -c "${RAW}"); N_NEW=$(samtools view -c "${TMP}")
  [ "${N_RAW}" -eq "${N_NEW}" ] || { echo "ERROR: ${IND}: read count after reheader ${N_NEW} instead of ${N_RAW}" >&2; exit 1; }
  [ "${N_NEW}" -ge 1 ] || { echo "ERROR: ${IND}: no reads in the target region" >&2; exit 1; }
  mv -f "${TMP}" "${OUT}"; rm -f "${RAW}" "${HDR}"
  samtools index -c "${OUT}"
  printf '%s\n' "${OUT}" >> "${BAM_LIST}.tmp.$$"
  echo "[${HAP}] ${IND} (${LIB}): ${N_NEW} reads"
done < <(tail -n +2 "${DNA_SAMPLES_TSV}")
mv -f "${BAM_LIST}.tmp.$$" "${BAM_LIST}"

# --- 3. Calling ------------------------------------------------------------
RAWVCF="${PPA_DNA_DIR}/${HAP}_raw.vcf.gz"
bcftools mpileup --fasta-ref "${DNA_REF}" --bam-list "${BAM_LIST}" --regions-file "${TGT_DNA}" \
    --min-MQ "${DNA_MIN_MQ}" --min-BQ "${DNA_MIN_BQ}" \
    --max-depth "${DNA_MAX_DEPTH}" --max-idepth "${DNA_MAX_DEPTH}" \
    --annotate FORMAT/AD,FORMAT/DP,FORMAT/SP,INFO/AD --threads "${DNA_THREADS}" -Ou \
  | bcftools call --multiallelic-caller --variants-only --format-fields GQ -Ou \
  | bcftools norm --fasta-ref "${DNA_REF}" --multiallelics -any --rm-dup exact -Oz -o "${RAWVCF}.tmp.$$"
GOT=$(bcftools query -l "${RAWVCF}.tmp.$$" | tr '\n' ' ' | sed 's/ *$//')
WANT=$(awk -F'\t' 'NR>1{printf "%s ", $1}' "${DNA_SAMPLES_TSV}" | sed 's/ *$//')
[ "${GOT}" = "${WANT}" ] || { echo "ERROR: sample columns '${GOT}' instead of '${WANT}'" >&2; exit 1; }
mv -f "${RAWVCF}.tmp.$$" "${RAWVCF}"; bcftools index -c -f "${RAWVCF}"
NV=$(bcftools view -H "${RAWVCF}" | grep -c . || true)
echo "[${HAP}] ${NV} raw variants"
[ "${NV}" -ge 1 ] || { echo "ERROR: no variants called" >&2; exit 1; }

# --- 4. Filters ------------------------------------------------------------
ALL="${PPA_DNA_DIR}/${HAP}_filtered.vcf.gz"; SNP="${PPA_DNA_DIR}/${HAP}_snps.vcf.gz"
bcftools filter -e "QUAL < ${DNA_MIN_QUAL}" -Ou "${RAWVCF}" \
  | bcftools +setGT -Ou -- -t q -n . -i "FMT/DP < ${DNA_MIN_DP}" \
  | bcftools view -e "F_MISSING >= ${DNA_MAX_FMISSING}" -Oz -o "${ALL}.tmp.$$"
mv -f "${ALL}.tmp.$$" "${ALL}"; bcftools index -c -f "${ALL}"
bcftools view -v snps -Oz -o "${SNP}.tmp.$$" "${ALL}"
mv -f "${SNP}.tmp.$$" "${SNP}"; bcftools index -c -f "${SNP}"
NS=$(bcftools view -H "${SNP}" | grep -c . || true)
echo "[${HAP}] ${NS} SNPs after filtering"
[ "${NS}" -ge 1 ] || { echo "ERROR: no SNPs after filtering" >&2; exit 1; }

# --- 5. Paralogy annotation --------------------------------------------------
MEDIAN_DP=$(bcftools query -f '%INFO/DP\n' "${DNA_FILTERED_ALL_VCF}" | sort -n | awk '{a[NR]=$1} END{
    if (NR==0) print 0; else if (NR%2==1) print a[(NR+1)/2]; else print (a[NR/2]+a[NR/2+1])/2 }')
awk -v m="${MEDIAN_DP}" 'BEGIN{exit !(m>0)}' || { echo "ERROR: median DP cannot be determined" >&2; exit 1; }
NIND_DNA=$(tail -n +2 "${DNA_SAMPLES_TSV}" | grep -c .)
ANNO="${PPA_DNA_DIR}/${HAP}_variant_annotation.tsv"
{
  printf 'gene\ttype\tcontig\tpos\tref\talt\tqual\tn_called\tn_het\tdp\tparalog\tin_exon\ttranscript\n'
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\t[%GT\t]\n' "${SNP}" \
    | awk -F'\t' -v OFS='\t' -v g="${GENE_PPA}" -v minhet="${PARALOG_MIN_HET_FRAC}" -v dpfac="${PARALOG_DP_FACTOR}" \
          -v mincf="${PARALOG_MIN_CALLED_FRAC}" -v med="${MEDIAN_DP}" -v nind="${NIND_DNA}" '{
        nc = 0; nh = 0
        for (i = 7; i <= NF; i++) {
          gt = $i
          if (gt == "" || gt == "./." || gt == "." || gt == ".|.") continue
          nc++; split(gt, al, /[\/|]/); if (al[1] != al[2]) nh++
        }
        par = 0
        if (nc > 0 && nh / nc >= minhet && $6 >= dpfac * med && nc / nind >= mincf) par = 1
        print g, "snps", $1, $2, $3, $4, $5, nc, nh, $6, par
      }' \
    | awk -F'\t' -v OFS='\t' 'NR==FNR { n++; ec[n]=$1; es[n]=$2; ee[n]=$3; et[n]=$4; next }
        { inex = 0; tx = "-"; p0 = $4 - 1                 # VCF 1-based -> BED 0-based
          for (i = 1; i <= n; i++) if ($3 == ec[i] && p0 >= es[i] && p0 < ee[i]) { inex = 1; tx = et[i]; break }
          print $0, inex, tx }' "${EXONS}" -
} > "${ANNO}.tmp.$$"
mv -f "${ANNO}.tmp.$$" "${ANNO}"
echo "[${HAP}] median INFO/DP (DNA-seq, four target regions) = ${MEDIAN_DP}; paralogy suspects: $(awk -F'\t' 'NR>1 && $11==1' "${ANNO}" | grep -c . || true)"

# --- 6. Sites as in sites.sh -------------------------------------------------
LOG="${SITEDIR}/${HAP}_sites_filterlog.tsv"
printf 'dna_id\tcriterion\tn\n' > "${LOG}.tmp.$$"
HDR=$(printf 'gene\tcontig\tpos\tref\talt\trole\tgt\tdna_dp\tdna_ad_ref\tdna_ad_alt\tdna_gq\tdna_ab\tparalog\tstratum\tf_gq\tf_dp\tf_ad\tf_ab\tf_paralog\tpass\tabsent_allele')
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  bcftools query -s "${DNA_ID}" -T "${TGT_RNA}" \
      -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%DP\t%AD\t%GQ]\n' "${SNP}" \
    | awk -f "${AWK_SITES}" -v min_gq="${SITE_MIN_GQ}" -v min_dp="${SITE_MIN_DP}" -v min_ad="${SITE_MIN_AD}" \
          -v ab_min="${SITE_AB_MIN}" -v ab_max="${SITE_AB_MAX}" -v dna_id="${DNA_ID}" -v logfile="${LOG}.tmp.$$" \
          "${ANNO}" "${EXONS}" "${GENES}" "${TGT_RNA}" "${NESTED}" - > "${SITEDIR}/.${DNA_ID}_raw.$$"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# calib only at positions that passed as test in at least one individual
# (sites.sh, HETPASS).
HETPASS="${SITEDIR}/.hetpass.$$"
cat "${SITEDIR}"/.*_raw.$$ | awk -F'\t' '$6=="test" && $20==1 {print $2":"$3":"$4":"$5}' | sort -u > "${HETPASS}"
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  RAW="${SITEDIR}/.${DNA_ID}_raw.$$"
  OUT="${SITEDIR}/${HAP}_${DNA_ID}_sites.tsv"
  { echo "${HDR}"
    awk -F'\t' -v OFS='\t' 'NR==FNR { hp[$1]=1; next }
         $6=="test" { print; next }
         $6=="calib" && (($2":"$3":"$4":"$5) in hp) { print }' "${HETPASS}" "${RAW}"
  } > "${OUT}.tmp.$$" && mv -f "${OUT}.tmp.$$" "${OUT}"
  AL="${SITEDIR}/${HAP}_${DNA_ID}_alleles.tsv"; MP="${SITEDIR}/${HAP}_${DNA_ID}_mpileup.tsv"
  awk -F'\t' -v OFS='\t' 'NR>1 && $20==1 {print $2, $3, $4","$5}' "${OUT}" | sort -k1,1 -k2,2n > "${AL}.tmp.$$"
  cut -f1,2 "${AL}.tmp.$$" > "${MP}.tmp.$$"
  mv -f "${AL}.tmp.$$" "${AL}"; mv -f "${MP}.tmp.$$" "${MP}"
  echo "[${HAP}] ${DNA_ID}: $(awk -F'\t' 'NR>1 && $6=="test" && $20==1' "${OUT}" | grep -c . || true) test sites passed, of which exon: $(awk -F'\t' 'NR>1 && $6=="test" && $20==1 && $14=="exon"' "${OUT}" | grep -c . || true)"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")
{ head -1 "${LOG}.tmp.$$"; tail -n +2 "${LOG}.tmp.$$" | sort -s -k1,1; } > "${LOG}"
echo "[${HAP}] done: ${PPA_DNA_DIR}"
