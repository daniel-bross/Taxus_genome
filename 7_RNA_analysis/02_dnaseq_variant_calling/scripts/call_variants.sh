#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Joint variant calling (SNPs and indels) over all individuals of
#          one haplotype with BCFtools, on the subset BAMs. No indel
#          realignment is done before calling; bcftools mpileup applies BAQ,
#          a weaker correction of base qualities near indels.
# Author:  Malte Mader
# Input:   $1 = haplotype
#          ${SUBSET_DIR}/<individual>.bam (step 03), ${REF},
#          data/<hap>_targets.bed, data/samples.tsv
# Output:  ${BAM_LIST}, ${RAWVCF_DIR}/${HAP}_raw.vcf.gz (+ .csi),
#          ${RAWVCF_DIR}/${HAP}_raw.stats.txt
# Steps:   1. write the BAM list in the order of samples.tsv
#          2. mpileup | call | norm in one pipe
#          3. check, rename atomically, index, write statistics
# Tools:   bcftools
# Modules: bcftools/1.22, htslib/1.22.1
# Usage:   scripts/call_variants.sh fh1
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

for F in "${REF}" "${REF}.fai" "${TARGETS_BED}" "${SAMPLES_TSV}"; do
  if [ ! -r "${F}" ]; then echo "ERROR: not readable: ${F}" >&2; exit 1; fi
done

mkdir -p "${RAWVCF_DIR}" "${DATA_DIR}"

# --- 1. BAM list ----------------------------------------------------------------
# The order determines the order of the sample columns in the VCF. Deriving
# it from samples.tsv (instead of a glob) makes it reproducible and
# checkable against the sample list.
LIST_TMP="${BAM_LIST}.tmp.$$"
trap 'rm -f "${LIST_TMP}" "${RAWVCF_DIR}/${HAP}_raw.vcf.gz.tmp.$$"' EXIT
: > "${LIST_TMP}"
while IFS=$'\t' read -r IND LIB SEX EXPSM; do
  B="${SUBSET_DIR}/${IND}.bam"
  if [ ! -s "${B}" ]; then echo "ERROR: subset BAM missing: ${B}" >&2; exit 1; fi
  if [ ! -s "${B}.csi" ]; then echo "ERROR: CSI index missing: ${B}.csi" >&2; exit 1; fi
  printf '%s\n' "${B}" >> "${LIST_TMP}"
done < <(tail -n +2 "${SAMPLES_TSV}")
mv -f "${LIST_TMP}" "${BAM_LIST}"

N_BAM=$(grep -c . "${BAM_LIST}" || true)
echo "Calling ${HAP}: ${N_BAM} individuals, targets ${TARGETS_BED}"

# --- 2. Calling -----------------------------------------------------------------
#  * NO -I: that would suppress indel calling, and indels are part of the
#    question.
#  * BAQ stays active (default).
#  * Ploidy stays diploid. Assuming ploidy 1 at the target would presuppose
#    the result: a hemizygous locus shows itself by the ABSENCE of
#    heterozygous genotypes.
#  * norm -m -any -d exact: without normalisation, indels are not comparable
#    between haplotypes.
VCF_OUT="${RAWVCF_DIR}/${HAP}_raw.vcf.gz"
VCF_TMP="${VCF_OUT}.tmp.$$"

bcftools mpileup \
    --fasta-ref "${REF}" \
    --bam-list "${BAM_LIST}" \
    --regions-file "${TARGETS_BED}" \
    --min-MQ "${MIN_MQ}" \
    --min-BQ "${MIN_BQ}" \
    --max-depth "${MAX_DEPTH}" \
    --max-idepth "${MAX_DEPTH}" \
    --annotate FORMAT/AD,FORMAT/DP,FORMAT/SP,INFO/AD \
    --threads "${THREADS}" \
    -Ou \
  | bcftools call --multiallelic-caller --variants-only --format-fields GQ -Ou \
  | bcftools norm --fasta-ref "${REF}" --multiallelics -any --rm-dup exact \
    -Oz -o "${VCF_TMP}"

# --- 3. Checks BEFORE the final mv ----------------------------------------------
NV=$(bcftools view -H "${VCF_TMP}" | grep -c . || true)
if [ "${NV}" -lt 1 ]; then echo "ERROR: no variants called" >&2; exit 1; fi
GOT=$(bcftools query -l "${VCF_TMP}" | tr '\n' ' ' | sed 's/ *$//')
WANT=$(awk -F'\t' 'NR>1{printf "%s ", $1}' "${SAMPLES_TSV}" | sed 's/ *$//')
if [ "${GOT}" != "${WANT}" ]; then
  echo "ERROR: sample columns '${GOT}' differ from samples.tsv '${WANT}'" >&2; exit 1
fi

mv -f "${VCF_TMP}" "${VCF_OUT}"
bcftools index -c "${VCF_OUT}"
bcftools stats "${VCF_OUT}" > "${RAWVCF_DIR}/${HAP}_raw.stats.txt"

NS=$(bcftools view -H -v snps   "${VCF_OUT}" | grep -c . || true)
NI=$(bcftools view -H -v indels "${VCF_OUT}" | grep -c . || true)
echo "${HAP}: ${NV} variants (${NS} SNPs, ${NI} indels) -> ${VCF_OUT}"
