#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 04 of the pyrophosphatase side pipeline: build the long table
#          in the format of af_table.sh and run af_paired_exon.R of the
#          allele-fraction pipeline on it UNCHANGED. Pyrophosphatase 4 is
#          therefore subject to exactly the filters of the paired exon
#          figure (stratum exon, nodup, DNA genotype 0/1, af defined,
#          ad_ref+ad_alt >= PE_MIN_COV, site in DNA AND RNA), and the output
#          has the same format as that of the other four genes.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | mh1; fh2/mh2 are skipped)
#          steps 01-03 of this side pipeline
# Output:  ${PPA_TABLE_DIR}/<hap>_af_long.tsv, <hap>_af_filterlog_raw.tsv
#          ${PPA_PAIRED_DIR}/<hap>_paired_exon_<variant>_plotted.tsv
#            (+ _filter.tsv, _params.tsv, .png/.pdf as a control figure)
# Steps:   1. DNA part: bcftools query per individual over rna_targets.bed
#             (as af_table.sh), classified with af_classify.awk of the
#             allele-fraction pipeline
#          2. RNA part: join counts.tsv x sites.tsv on contig:pos:ref:alt;
#             awk program copied from af_table.sh (it is inline there, hence
#             a copy here - keep both in sync)
#          3. Write the parameter table as af_paired_exon.sh does, call the
#             R script
# Tools:   bcftools 1.22, awk, R 4.5.0 (ggplot2, ragg, systemfonts)
# Modules: bcftools/1.22, R/4.5.0
# Usage:   bash 06_figure/scripts/ppa_paired.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

if [ -z "${GENE_PPA}" ]; then echo "[${HAP}] no gene model - skipped."; exit 0; fi

module purge
module load "${MOD_BCFTOOLS}" "${MOD_R}"
export R_LIBS_USER="${R_LIBS_USER_DIR}"

AWK_AF="${AWK_AF_CLASSIFY}"
R_PAIRED="${R_AF_PAIRED_EXON}"
SNP="${PPA_DNA_DIR}/${HAP}_snps.vcf.gz"
SITEDIR="${PPA_DNA_DIR}/sites"; CNTDIR="${PPA_RNA_DIR}/counts"
TGT_RNA="${PPA_REGION_DIR}/rna_targets.bed"
for F in "${AWK_AF}" "${R_PAIRED}" "${SNP}" "${TGT_RNA}" "${PPA_REGION_DIR}/exons.bed" \
         "${PPA_REGION_DIR}/genes.tsv" "${PPA_REGION_DIR}/nested_genes.tsv"; do
  [ -s "${F}" ] || { echo "ERROR: input missing: ${F}" >&2; exit 1; }
done
mkdir -p "${PPA_TABLE_DIR}" "${PPA_PAIRED_DIR}"
trap 'rm -f "${PPA_TABLE_DIR}"/.*.$$ "${PPA_TABLE_DIR}"/*.tmp.$$' EXIT

ROLE_MAP="${GENE_PPA}=${PPA_ROLE}"
LONG="${PPA_TABLE_DIR}/${HAP}_af_long.tsv"
RAWLOG="${PPA_TABLE_DIR}/${HAP}_af_filterlog_raw.tsv"
: > "${RAWLOG}.tmp.$$"
printf 'datatype\tdna_id\trna_id\tsex\tgene\tgene_role\tstratum\trole\tdupmode\tcontig\tpos\tref\talt\tgt\tdp\tad_ref\tad_alt\tad_other\tn_use\taf\n' \
  > "${LONG}.tmp.$$"

# --- 1. DNA ---------------------------------------------------------------
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  bcftools query -s "${DNA_ID}" -T "${TGT_RNA}" \
      -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%DP\t%AD\t%GQ]\n' "${SNP}" \
    | awk -f "${AWK_AF}" -v dna_id="${DNA_ID}" -v rna_id="${RNA_ID}" -v sex="${SEX}" \
          -v role_map="${ROLE_MAP}" -v logfile="${RAWLOG}.tmp.$$" \
          "${PPA_REGION_DIR}/exons.bed" "${PPA_REGION_DIR}/genes.tsv" "${TGT_RNA}" \
          "${PPA_REGION_DIR}/nested_genes.tsv" - >> "${LONG}.tmp.$$"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# --- 2. RNA (program copied from af_table.sh) -------------------------------
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  C="${CNTDIR}/${HAP}_${DNA_ID}_counts.tsv"; S="${SITEDIR}/${HAP}_${DNA_ID}_sites.tsv"
  [ -e "${C}" ] && [ -e "${S}" ] || { echo "ERROR: counts/sites missing for ${DNA_ID}" >&2; exit 1; }
  awk -F'\t' -v OFS='\t' -v dna_id="${DNA_ID}" -v rna_id="${RNA_ID}" -v sex="${SEX}" \
      -v role_map="${ROLE_MAP}" -v modes="${AF_DUPMODES_ALL}" '
    BEGIN {
      nrm = split(role_map, rm, ";")
      for (i = 1; i <= nrm; i++) { p = index(rm[i], "="); if (p > 0) grole[substr(rm[i], 1, p - 1)] = substr(rm[i], p + 1) }
      nmo = split(modes, mo, "[ ,]+"); for (i = 1; i <= nmo; i++) if (mo[i] != "") known[mo[i]] = 1
    }
    FNR == NR {
      if (FNR == 1) next
      k = $2 ":" $3 ":" $4 ":" $5
      if (k in s_gene) { print "ERROR: " dna_id ": duplicate site key " k > "/dev/stderr"; exit 2 }
      s_gene[k] = $1; s_role[k] = $6; s_gt[k] = $7; s_str[k] = $14
      next
    }
    FNR == 1 { next }
    {
      m = $5
      if (!(m in known)) { print "ERROR: unknown dupmode " m > "/dev/stderr"; exit 2 }
      k = $1 ":" $2 ":" $3 ":" $4
      if (!(k in s_gene)) { print "ERROR: " dna_id ": count without site " k > "/dev/stderr"; exit 2 }
      if (s_str[k] == "nested_gene") next
      adr = $7 + 0; ada = $8 + 0; ado = $9 + 0; nuse = adr + ada
      if ($10 + 0 == 0) af = "NA"
      else af = (nuse > 0) ? sprintf("%.6f", ada / nuse) : "NA"
      grl = (s_gene[k] in grole) ? grole[s_gene[k]] : "NA"
      print "RNA", dna_id, rna_id, sex, s_gene[k], grl, s_str[k], s_role[k], $5,
            $1, $2, $3, $4, s_gt[k], $6, adr, ada, ado, nuse, af
    }' "${S}" "${C}" >> "${LONG}.tmp.$$"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")
mv -f "${LONG}.tmp.$$" "${LONG}"; mv -f "${RAWLOG}.tmp.$$" "${RAWLOG}"
echo "[${HAP}] long table: $(awk -F'\t' 'NR>1 && $1=="DNA"' "${LONG}" | grep -c . || true) DNA rows, $(awk -F'\t' 'NR>1 && $1=="RNA"' "${LONG}" | grep -c . || true) RNA rows"

# --- 3. af_paired_exon.R with the settings of af_paired_exon.sh -------------
PARAMS="${PPA_PAIRED_DIR}/${HAP}_paired_exon_params_base.tsv"
{
  printf 'key\tvalue\n'
  printf 'HAP\t%s\n' "${HAP}"
  printf 'PE_MIN_COV\t%s\n' "${PE_MIN_COV_PUB}"
  printf 'PE_MIN_N_BOX\t3\n'
  printf 'PE_DUPMODE\t%s\n' "${AF_DUPMODE}"
  printf 'PE_ROLES\ttest,calib\n'
  printf 'PE_DNA_GT\t0/1\n'
  printf 'PE_ROLE_ORDER\t%s\n' "${PPA_ROLE}"
  printf 'PE_FONT_FAMILY\t%s\n' "${AF_FONT_FAMILY}"
  printf 'MOD_R\t%s\n' "${MOD_R}"
  printf 'R_LIBS_USER_DIR\t%s\n' "${R_LIBS_USER_DIR}"
  printf 'AF_LONG_TSV\t%s\n' "${LONG}"
  printf 'INDIVIDUALS_TSV\t%s\n' "${INDIVIDUALS_TSV}"
  printf 'OUT_DIR\t%s\n' "${PPA_PAIRED_DIR}"
} > "${PARAMS}"
# af_paired_exon.R stops when no paired SNP is left. For pyrophosphatase 4
# this is a possible result (short gene model) and not an error: write an
# empty table with header instead. The patterns below are the two stop()
# messages of af_paired_exon.R for this case.
OUT_TSV="${PPA_PAIRED_DIR}/${HAP}_paired_exon_${PE_VARIANT}_plotted.tsv"
if ! Rscript "${R_PAIRED}" "${HAP}" "${LONG}" "${PPA_PAIRED_DIR}" "${INDIVIDUALS_TSV}" "${PARAMS}" \
     2> "${PPA_PAIRED_DIR}/af_paired_exon.log"; then
  if grep -q -E "no rows left after the filters|no SNP is present in both DNA and RNA" "${PPA_PAIRED_DIR}/af_paired_exon.log"; then
    printf 'datatype\tdna_id\trna_id\tsex\tgene\tgene_role\tstratum\trole\tdupmode\tcontig\tpos\tref\talt\tgt\tdp\tad_ref\tad_alt\tcov\taf\tsnp\tx\tn_grp\n' > "${OUT_TSV}"
    echo "[${HAP}] no paired exonic SNP after the filters - empty table written."
  else
    cat "${PPA_PAIRED_DIR}/af_paired_exon.log" >&2; exit 1
  fi
fi
echo "[${HAP}] paired exonic SNPs: $(awk -F'\t' 'NR>1 && $1=="DNA"' "${OUT_TSV}" | grep -c . || true) rows -> ${OUT_TSV}"
