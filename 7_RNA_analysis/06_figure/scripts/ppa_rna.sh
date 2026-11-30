#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 03 of the pyrophosphatase side pipeline: count RNA alleles at
#          the DNA sites of step 02. The BAM preprocessing repeats the
#          RNA-seq pipeline for a single target region, the counting is
#          count_alleles.sh of the ASE pipeline:
#            subset_bams.sh -> mark_duplicates.sh -> merge_samples.sh ->
#            split_n_cigar.sh   (03_rnaseq_bam_processing)
#            count_alleles.sh   (04_ase_allele_counts)
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | mh1; fh2/mh2 are skipped)
#          STAR BAMs of both runs (RNA_MAP_SRC_DIR/<run>/01_mapping/...),
#          subset_units.tsv of the RNA-seq pipeline, individuals.tsv of the
#          ASE pipeline, step 01 (rna_targets.bed) and 02 (alleles.tsv)
# Output:  ${PPA_RNA_DIR}/
#            bam/<unit>.subset.bam, <unit>.markdup.bam, <rna_id>.merged.bam,
#            bam/<rna_id>.SR.bam (+ .csi)
#            counts/<hap>_<dna_id>_counts.tsv   format of count_alleles.sh
#            counts/<hap>_<dna_id>_<nodup|withdup>.vcf.gz
# Steps:   1. Configuration; without a gene model stop (exit 0)
#          2. Per individual of individuals.tsv (10, not all 23 RNA samples:
#             only these have DNA data): subset all units of both runs
#             (-M -L), shorten SM to BK_<n>, Picard MarkDuplicates per unit,
#             samtools merge, GATK SplitNCigarReads
#          3. bcftools mpileup at the sites of alleles.tsv, once without
#             (nodup) and once with duplicates (withdup), map AD to REF/ALT
#             of the DNA site - code of count_alleles.sh
# Tools:   samtools 1.22.1, Picard 3.1.0, GATK 4.4.0.0, bcftools 1.22
# Modules: samtools/1.22.1, picard/3.1.0, GATK/4.4.0.0, bcftools/1.22, htslib/1.22.1
# Usage:   bash 06_figure/scripts/ppa_rna.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ -z "${GENE_PPA}" ]; then echo "[${HAP}] no gene model - skipped."; exit 0; fi

module purge
module load "${MOD_SAMTOOLS}" "${MOD_BCFTOOLS}" "${MOD_HTSLIB}" "${MOD_PICARD_RNA}" "${MOD_GATK_RNA}"

TGT_RNA="${PPA_REGION_DIR}/rna_targets.bed"
SITEDIR="${PPA_DNA_DIR}/sites"
for F in "${TGT_RNA}" "${RNA_UNITS_TSV}" "${INDIVIDUALS_TSV}" "${RNA_REF_FA}" "${RNA_REF_DICT}" "${RNA_PICARD_JAR}"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
done
BAMDIR="${PPA_RNA_DIR}/bam"; CNTDIR="${PPA_RNA_DIR}/counts"
mkdir -p "${BAMDIR}" "${CNTDIR}"
trap 'rm -rf "${BAMDIR}"/*.$$ "${PPA_RNA_DIR}"/tmp_java.$$ "${CNTDIR}"/*.tmp.$$' EXIT
JTMP="${PPA_RNA_DIR}/tmp_java.$$"; mkdir -p "${JTMP}"

# --- 2. BAM preprocessing per individual ----------------------------------
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  MERGE_IN=()
  while IFS=$'\t' read -r RUN NAME IND; do
    [ "${IND}" = "${RNA_ID}" ] || continue
    IN_BAM="${RNA_MAP_SRC_DIR}/${RUN}/01_mapping/${NAME}/${NAME}_Aligned.sortedByCoord.out.bam"
    [ -s "${IN_BAM}" ] && [ -s "${IN_BAM}.csi" ] || { echo "ERROR: source BAM/CSI missing: ${IN_BAM}" >&2; exit 1; }
    SUB="${BAMDIR}/${NAME}.subset.bam"; MKD="${BAMDIR}/${NAME}.markdup.bam"
    samtools view -b -M -L "${TGT_RNA}" -o "${SUB}.raw.$$" "${IN_BAM}"
    # BK_34_6 -> BK_34: same rule as subset_bams.sh of the RNA-seq pipeline.
    samtools view -H "${SUB}.raw.$$" | sed -E 's/(\tSM:BK_[0-9]+)_[0-9]+/\1/g' > "${SUB}.hdr.$$"
    samtools reheader "${SUB}.hdr.$$" "${SUB}.raw.$$" > "${SUB}.new.$$"
    mv -f "${SUB}.new.$$" "${SUB}"; rm -f "${SUB}.raw.$$" "${SUB}.hdr.$$"
    samtools index -c "${SUB}"
    java -Xmx"${RNA_JAVA_MEM}" -jar "${RNA_PICARD_JAR}" MarkDuplicates \
      I="${SUB}" O="${MKD}.new.$$" M="${BAMDIR}/${NAME}.dup_metrics.txt" \
      CREATE_INDEX=false TMP_DIR="${JTMP}" QUIET=true VERBOSITY=WARNING \
      2> "${BAMDIR}/${NAME}.markdup.log"
    [ "$(samtools view -c "${SUB}")" -eq "$(samtools view -c "${MKD}.new.$$")" ] \
      || { echo "ERROR: ${NAME}: MarkDuplicates changed the read count" >&2; exit 1; }
    mv -f "${MKD}.new.$$" "${MKD}"; samtools index -c "${MKD}"
    MERGE_IN+=("${MKD}")
  done < <(sort -k3,3 -k1,1 "${RNA_UNITS_TSV}")
  [ "${#MERGE_IN[@]}" -ge 1 ] || { echo "ERROR: no units for ${RNA_ID}" >&2; exit 1; }

  MRG="${BAMDIR}/${RNA_ID}.merged.bam"; SR="${BAMDIR}/${RNA_ID}.SR.bam"
  samtools merge -f -c -p -o "${MRG}.new.$$" "${MERGE_IN[@]}"
  mv -f "${MRG}.new.$$" "${MRG}"; samtools index -c "${MRG}"
  SM=$(samtools view -H "${MRG}" | grep '^@RG' | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u)
  [ "${SM}" = "${RNA_ID}" ] || { echo "ERROR: ${MRG}: SM '${SM}' instead of '${RNA_ID}'" >&2; exit 1; }

  gatk --java-options "-Xmx${RNA_JAVA_MEM}" SplitNCigarReads -R "${RNA_REF_FA}" -I "${MRG}" \
    -O "${SR}.new.$$" -L "${TGT_RNA}" --process-secondary-alignments true \
    --create-output-bam-index false --create-output-bam-md5 false --tmp-dir "${JTMP}" \
    --verbosity WARNING 2> "${BAMDIR}/${RNA_ID}.splitn.log"
  N_REST=$(samtools view "${SR}.new.$$" | awk -F'\t' '$6 ~ /N/' | wc -l)
  [ "${N_REST}" -eq 0 ] || { echo "ERROR: ${RNA_ID}: ${N_REST} reads with N in the CIGAR after SplitNCigarReads" >&2; exit 1; }
  mv -f "${SR}.new.$$" "${SR}"; samtools index -c "${SR}"
  echo "[${HAP}] ${RNA_ID}: ${#MERGE_IN[@]} units, $(samtools view -c "${SR}") reads after SplitNCigarReads"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# --- 3. Allele counting (count_alleles.sh) ---------------------------------
HDR=$(printf 'contig\tpos\tref\talt\tdupmode\tdp\tad_ref\tad_alt\tad_other\tmeasured')
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  MP="${SITEDIR}/${HAP}_${DNA_ID}_mpileup.tsv"; AL="${SITEDIR}/${HAP}_${DNA_ID}_alleles.tsv"
  BAM="${BAMDIR}/${RNA_ID}.SR.bam"
  OUT="${CNTDIR}/${HAP}_${DNA_ID}_counts.tsv"
  [ -e "${MP}" ] && [ -e "${AL}" ] || { echo "ERROR: sites missing for ${DNA_ID} (has step 02 run?)" >&2; exit 1; }
  echo "${HDR}" > "${OUT}.tmp.$$"
  if [ ! -s "${AL}" ]; then
    mv -f "${OUT}.tmp.$$" "${OUT}"; echo "[${HAP}] ${DNA_ID}: no sites"; continue
  fi
  for MODE in nodup withdup; do
    FF=()
    # The mpileup default is --ff UNMAP,SECONDARY,QCFAIL,DUP; withdup only
    # removes DUP from it.
    [ "${MODE}" = "withdup" ] && FF=(--ff UNMAP,SECONDARY,QCFAIL)
    VCF="${CNTDIR}/${HAP}_${DNA_ID}_${MODE}.vcf.gz"
    bcftools mpileup -f "${RNA_REF_FA}" -T "${MP}" -q "${RNA_MIN_MQ}" -Q "${RNA_MIN_BQ}" -I -B -d "${RNA_MAX_DEPTH}" \
        -a FORMAT/AD,FORMAT/DP ${FF[@]+"${FF[@]}"} -Oz -o "${VCF}.tmp.$$" "${BAM}" \
        2> "${CNTDIR}/${HAP}_${DNA_ID}_${MODE}.mpileup.log"
    mv -f "${VCF}.tmp.$$" "${VCF}"; bcftools index -c -f "${VCF}"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%DP\t%AD]\n' "${VCF}" \
      | awk -F'\t' -v OFS='\t' -v mode="${MODE}" '
          NR == FNR { k = $1 ":" $2; split($3, x, ","); ref[k] = x[1]; alt[k] = x[2]; n++; kc[n] = $1; kp[n] = $2; next }
          {
            k = $1 ":" $2; if (!(k in ref)) next
            if (toupper($3) != toupper(ref[k])) {
              printf "ERROR: %s: REF %s in the VCF, %s in alleles.tsv\n", k, $3, ref[k] > "/dev/stderr"; err = 1; exit 2
            }
            nalt = split($4, al, ","); split($6, ad, ",")
            ar = (ad[1] == "." || ad[1] == "") ? 0 : ad[1] + 0
            aa = 0; ao = 0
            for (i = 1; i <= nalt; i++) {
              v = (ad[i + 1] == "." || ad[i + 1] == "") ? 0 : ad[i + 1] + 0
              if (al[i] == alt[k]) aa += v
              else if (al[i] != "<*>") ao += v
            }
            seen[k] = 1
            dp = ($5 == "." || $5 == "") ? 0 : $5 + 0
            print $1, $2, ref[k], alt[k], mode, dp, ar, aa, ao, 1
          }
          END {
            if (err) exit 2
            for (i = 1; i <= n; i++) { k = kc[i] ":" kp[i]; if (!(k in seen)) print kc[i], kp[i], ref[k], alt[k], mode, 0, 0, 0, 0, 0 }
          }' "${AL}" - >> "${OUT}.tmp.$$"
  done
  mv -f "${OUT}.tmp.$$" "${OUT}"
  echo "[${HAP}] ${DNA_ID}: $(( $(wc -l < "${OUT}") - 1 )) count rows (both modes)"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")
echo "[${HAP}] done: ${PPA_RNA_DIR}"
