#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Filters the raw VCF and splits it into SNPs and indels.
# Author:  Malte Mader
# Input:   $1 = haplotype; ${RAWVCF_DIR}/${HAP}_raw.vcf.gz (step 05)
# Output:  ${FILTVCF_DIR}/${HAP}_filtered.vcf.gz, _snps.vcf.gz, _indels.vcf.gz,
#          each with .csi and .stats.txt
# Steps:   1. QUAL filter
#          2. per-sample setGT: genotypes with DP < MIN_DP set to ./.
#          3. drop variants without a single called genotype
#          4. only THEN split into SNPs and indels
#          The order matters: splitting first and filtering afterwards would
#          compute F_MISSING differently per subset.
# Tools:   bcftools (plugin +setGT)
# Modules: bcftools/1.22, htslib/1.22.1
# Usage:   scripts/filter_variants.sh fh1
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

RAW="${RAWVCF_DIR}/${HAP}_raw.vcf.gz"
if [ ! -s "${RAW}" ]; then echo "ERROR: raw VCF missing: ${RAW}" >&2; exit 1; fi

mkdir -p "${FILTVCF_DIR}"
ALL="${FILTVCF_DIR}/${HAP}_filtered.vcf.gz"
SNP="${FILTVCF_DIR}/${HAP}_snps.vcf.gz"
IDL="${FILTVCF_DIR}/${HAP}_indels.vcf.gz"
ALL_TMP="${ALL}.tmp.$$"; SNP_TMP="${SNP}.tmp.$$"; IDL_TMP="${IDL}.tmp.$$"
trap 'rm -f "${ALL_TMP}" "${SNP_TMP}" "${IDL_TMP}"' EXIT

# --- 1.-3. ----------------------------------------------------------------------
# +setGT -t q -n . -i "FMT/DP < N": per sample, not via hard-coded sample
# indices.
#
# F_MISSING >= MAX_FMISSING (not >): with MAX_FMISSING=1.0 exactly the
# variants without any called genotype are removed. A stricter value would be
# wrong here -- with 5 versus 5 individuals, "only one sex callable" is at
# 0.5, and a lower threshold would discard exactly the hemizygous loci.
#
# No depth filter (MAX_DEPTH/INFO-DP) at this point: the signal of collapsed
# paralogs (sites with about twice the read depth) is flagged in step 07,
# not discarded here.
bcftools filter -e "QUAL < ${MIN_QUAL}" -Ou "${RAW}" \
  | bcftools +setGT -Ou -- -t q -n . -i "FMT/DP < ${MIN_DP}" \
  | bcftools view -e "F_MISSING >= ${MAX_FMISSING}" -Oz -o "${ALL_TMP}"

NA=$(bcftools view -H "${ALL_TMP}" | grep -c . || true)
if [ "${NA}" -lt 1 ]; then echo "ERROR: nothing left after filtering" >&2; exit 1; fi

# --- 4. Split -------------------------------------------------------------------
bcftools view -v snps   -Oz -o "${SNP_TMP}" "${ALL_TMP}"
bcftools view -v indels -Oz -o "${IDL_TMP}" "${ALL_TMP}"

NS=$(bcftools view -H "${SNP_TMP}" | grep -c . || true)
NI=$(bcftools view -H "${IDL_TMP}" | grep -c . || true)
SUM=$(( NS + NI ))
if [ "${SUM}" -ne "${NA}" ]; then
  echo "ERROR: SNPs (${NS}) + indels (${NI}) = ${SUM}, expected ${NA}." >&2
  echo "The split is incomplete -- probably other variant types (MNPs," >&2
  echo "substitutions) are still in the VCF." >&2
  exit 1
fi

mv -f "${ALL_TMP}" "${ALL}"; mv -f "${SNP_TMP}" "${SNP}"; mv -f "${IDL_TMP}" "${IDL}"
for F in "${ALL}" "${SNP}" "${IDL}"; do
  bcftools index -c "${F}"
  bcftools stats "${F}" > "${F%.vcf.gz}.stats.txt"
done

echo "${HAP}: ${NA} variants after filtering (${NS} SNPs, ${NI} indels)"
