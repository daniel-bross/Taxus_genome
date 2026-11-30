#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 02 of the ASE pipeline: count the allele reads at the DNA
#          sites of one individual in its RNA-seq BAM, twice: duplicates
#          excluded (default) and included. Counts are taken directly from
#          bcftools mpileup (FORMAT/AD), without bcftools call.
# Author:  Malte Mader
# Input:   $1 = haplotype, $2 = array index (optional; without index all
#          individuals); site files of step 01 (<hap>_<dna_id>_mpileup.tsv
#          = contig pos, <hap>_<dna_id>_alleles.tsv = contig pos ref,alt);
#          RNA-seq BAM <rna_id>.SR.bam (+.csi) of the RNA-seq BAM processing
#          pipeline (SplitNCigarReads step)
# Output:  ${COUNTS_DIR}/<hap>_<dna_id>_{nodup,withdup}.vcf.gz (+.csi),
#          ${COUNTS_DIR}/<hap>_<dna_id>_{nodup,withdup}.mpileup.log,
#          ${COUNTS_DIR}/<hap>_<dna_id>_counts.tsv (10 columns: contig pos ref
#          alt dupmode dp ad_ref ad_alt ad_other measured),
#          <hap>_<dna_id>_counts.note if the site list or the mpileup stream
#          is empty
# Steps:   per individual:
#          1. check site files and BAM; mpileup.tsv and alleles.tsv must have
#             the same length; @RG SM of the BAM must be exactly the rna_id
#          2. empty site list -> header line plus note only
#          3. per mode: bcftools mpileup -B -T <contig pos> -a AD,DP -> VCF
#             (withdup: DUP not filtered). If nodup yields no record, the BAM
#             is empty at the sites -> header line plus note, no withdup
#          4. bcftools query -> flat table. ad_alt is the AD entry of the
#             allele in alleles.tsv, ad_other the sum of the other ALT
#             alleles without <*>; sites without a record get dp=0 and
#             measured=0
#          5. move table and both VCFs from .tmp to the final names only
#             after the individual is complete, then CSI index. The EXIT trap
#             removes only the three named intermediate files of the current
#             individual, never via a glob - the array tasks share COUNTS_DIR
# Tools:   bcftools mpileup/view/query/index, samtools view -H, awk
# Modules: bcftools/1.22, samtools/1.22.1
# Usage:   scripts/count_alleles.sh fh1        (all individuals)
#          scripts/count_alleles.sh fh1 3      (only line 4 of the table)
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
IDX="${2:-}"
module purge && module load "${MOD_BCFTOOLS}" "${MOD_SAMTOOLS}"
mkdir -p "${COUNTS_DIR}"
# Clean up only the own, named intermediate files of the current
# individual; no glob over *.tmp.$$ in the shared output directory. Ten
# array tasks share COUNTS_DIR and can have the same PID on different nodes -
# a glob would delete the intermediate files of another running task. The
# variables are reset per individual.
OUT_TMP=""; VCF_ND_TMP=""; VCF_WD_TMP=""
trap 'rm -f ${OUT_TMP:+"${OUT_TMP}"} ${VCF_ND_TMP:+"${VCF_ND_TMP}"} ${VCF_WD_TMP:+"${VCF_WD_TMP}"}' EXIT

# Two different reasons to stop, two different messages (both exit 0).
if [ "${DNA_AVAILABLE}" != "yes" ]; then
  echo "count_alleles.sh ${HAP}: DNA pending (DNA_AVAILABLE=${DNA_AVAILABLE}), nothing to do"; exit 0
elif [ -e "${DNA_PENDING_MARKER}" ]; then
  echo "count_alleles.sh ${HAP}: DNA_AVAILABLE=yes, but the marker ${DNA_PENDING_MARKER} still exists - step 01 has not been re-run for ${HAP}; nothing to do"; exit 0
fi
for F in "${RNA_REF}" "${RNA_REF}.fai" "${INDIVIDUALS_TSV}"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
done
NIND=$(tail -n +2 "${INDIVIDUALS_TSV}" | grep -c . || true)
[ "${NIND}" -eq "${EXPECT_N_IND}" ] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT_N_IND}" >&2; exit 1; }
if [ -n "${IDX}" ]; then
  [[ "${IDX}" =~ ^[0-9]+$ ]] && [ "${IDX}" -ge 1 ] && [ "${IDX}" -le "${NIND}" ] \
    || { echo "ERROR: index '${IDX}' outside 1..${NIND}" >&2; exit 1; }
  ROWS=$(sed -n "$((IDX + 1))p" "${INDIVIDUALS_TSV}")
else
  ROWS=$(tail -n +2 "${INDIVIDUALS_TSV}")
fi
HDR=$(printf 'contig\tpos\tref\talt\tdupmode\tdp\tad_ref\tad_alt\tad_other\tmeasured')

while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  [ -n "${DNA_ID}" ] || continue
  MP="${SITES_DIR}/${HAP}_${DNA_ID}_mpileup.tsv"; AL="${SITES_DIR}/${HAP}_${DNA_ID}_alleles.tsv"
  BAM="${RNA_BAM_DIR}/${RNA_ID}.SR.bam"
  OUT="${COUNTS_DIR}/${HAP}_${DNA_ID}_counts.tsv"; NOTE="${COUNTS_DIR}/${HAP}_${DNA_ID}_counts.note"
  VCF_ND="${COUNTS_DIR}/${HAP}_${DNA_ID}_nodup.vcf.gz"; VCF_WD="${COUNTS_DIR}/${HAP}_${DNA_ID}_withdup.vcf.gz"
  # Intermediate names of this individual; exactly these are removed by the EXIT trap
  OUT_TMP="${OUT}.tmp.$$"; VCF_ND_TMP="${VCF_ND}.tmp.$$"; VCF_WD_TMP="${VCF_WD}.tmp.$$"
  for F in "${MP}" "${AL}" "${BAM}" "${BAM}.csi"; do
    [ -e "${F}" ] || { echo "ERROR: ${F} missing (step 01 run?)" >&2; exit 1; }
  done
  # Identity: the BAM must carry exactly the sample rna_id (all @RG SM values)
  SM=$(samtools view -H "${BAM}" | grep '^@RG' | sed -n 's/.*\tSM:\([^\t]*\).*/\1/p' | sort -u)
  [ "${SM}" = "${RNA_ID}" ] || { echo "ERROR: ${BAM}: SM '${SM}' instead of '${RNA_ID}'" >&2; exit 1; }
  # The table is built from alleles.tsv; both site files must carry the same
  # positions, otherwise the counting basis is inconsistent
  NSITES=$(grep -c . "${AL}" || true)
  NMP=$(grep -c . "${MP}" || true)
  [ "${NSITES}" -eq "${NMP}" ] || { echo "ERROR: ${DNA_ID}: ${NMP} lines in mpileup.tsv, ${NSITES} in alleles.tsv" >&2; exit 1; }
  rm -f "${NOTE}"
  if [ "${NSITES}" -eq 0 ]; then
    echo "${HDR}" > "${OUT_TMP}" && mv "${OUT_TMP}" "${OUT}"
    rm -f "${VCF_ND}" "${VCF_ND}.csi" "${VCF_WD}" "${VCF_WD}.csi"
    echo "no sites with pass=1 in step 01" > "${NOTE}"
    echo "count_alleles.sh ${HAP} ${DNA_ID}: no sites, note written"; continue
  fi

  echo "${HDR}" > "${OUT_TMP}"
  NREC_ND=0; NREC_WD=0; EMPTY=0
  for MODE in nodup withdup; do
    # Default filter of mpileup: UNMAP,SECONDARY,QCFAIL,DUP. For withdup DUP
    # is removed from the list, nothing else is changed.
    FF=()
    [ "${MODE}" = "withdup" ] && FF=(--ff UNMAP,SECONDARY,QCFAIL)
    VCF="${COUNTS_DIR}/${HAP}_${DNA_ID}_${MODE}.vcf.gz"; VCF_TMP="${VCF}.tmp.$$"
    # -B: BAQ off. A deliberate setting with a price, not a neutral
    # correction: bases next to indels with uncertain alignment are counted.
    # Reason: the sites are DNA-validated SNPs, reads are counted here, no
    # variants are called; BAQ serves to suppress false calls next to indels.
    # The partial BAQ of bcftools only applies from --min-ireads 2 gapped
    # reads and therefore depends on the pileup depth: with BAQ, 19 of 388502
    # sites had withdup < nodup, because only the duplicates triggered BAQ.
    # With -B the depth is monotonic between the modes.
    # No bcftools call: call -C alleles drops the ALT allele together with its
    # AD entry for genotype 0/0, ad_alt would become 0 exactly when the minor
    # fraction is small.
    bcftools mpileup -f "${RNA_REF}" -T "${MP}" -q "${RNA_MIN_MQ}" -Q "${RNA_MIN_BQ}" -I -B -d "${RNA_MAX_DEPTH}" \
        -a FORMAT/AD,FORMAT/DP ${FF[@]+"${FF[@]}"} -Oz -o "${VCF_TMP}" "${BAM}" \
        2> "${COUNTS_DIR}/${HAP}_${DNA_ID}_${MODE}.mpileup.log"
    NREC=$(bcftools view -H "${VCF_TMP}" | grep -c . || true)
    if [ "${MODE}" = "nodup" ]; then NREC_ND="${NREC}"; else NREC_WD="${NREC}"; fi
    if [ "${MODE}" = "nodup" ] && [ "${NREC}" -eq 0 ]; then
      # Empty stream: no read passes MQ/BQ at any site. The empty nodup VCF
      # is kept as evidence, withdup is skipped.
      mv "${OUT_TMP}" "${OUT}"
      mv "${VCF_TMP}" "${VCF}"; bcftools index -c -f "${VCF}"
      rm -f "${VCF_WD}" "${VCF_WD}.csi"
      echo "no reads at the sites (MQ/BQ filter)" > "${NOTE}"
      EMPTY=1; break
    fi
    # Flat table. REF/ALT of the table come from alleles.tsv. The record
    # carries ALT as a list (e.g. A,<*> or A,T,<*> or only <*>) and AD with
    # one entry each in REF,ALT order. ad_alt is the entry of the known
    # allele (0 if it does not occur), ad_other the sum of all other ALT
    # alleles except <*>. A different REF means the reference was swapped.
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%DP\t%AD]\n' "${VCF_TMP}" \
      | awk -F'\t' -v OFS='\t' -v mode="${MODE}" '
          NR == FNR { k = $1 ":" $2; split($3, x, ","); ref[k] = x[1]; alt[k] = x[2]; n++; kc[n] = $1; kp[n] = $2; next }
          {
            k = $1 ":" $2; if (!(k in ref)) next
            if (toupper($3) != toupper(ref[k])) {
              printf "ERROR: %s: REF %s in the VCF, %s in alleles.tsv (reference swapped?)\n", k, $3, ref[k] > "/dev/stderr"
              err = 1; exit 2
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
          }
        ' "${AL}" - >> "${OUT_TMP}"
  done
  if [ "${EMPTY}" -eq 1 ]; then
    echo "count_alleles.sh ${HAP} ${DNA_ID}: ${NSITES} sites, 0 records in nodup, note written"; continue
  fi
  # Only now the individual is complete: table and both VCFs together to the
  # final names, index on the final names
  mv "${OUT_TMP}" "${OUT}"
  mv "${VCF_ND_TMP}" "${VCF_ND}"; mv "${VCF_WD_TMP}" "${VCF_WD}"
  bcftools index -c -f "${VCF_ND}"; bcftools index -c -f "${VCF_WD}"
  echo "count_alleles.sh ${HAP} ${DNA_ID}: ${NSITES} sites, ${NREC_ND} records nodup, ${NREC_WD} records withdup"
done <<< "${ROWS}"
echo "count_alleles.sh ${HAP}: done"
