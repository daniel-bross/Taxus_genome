#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Combine the counts of paired exonic SNPs per gene x sex of the four
#          figure runs into ONE table.
# Author:  Malte Mader
# Input:   ${FIG_DIR}/<hap>_figure_af_snp_counts.tsv for fh1 fh2 mh1 mh2
#          (written by figure_haplotype.R, step 05)
# Output:  ${FIG_DIR}/exon_snp_counts_by_sex.tsv  long format, one row per
#            haplotype x gene x sex
#          ${FIG_DIR}/exon_snp_counts_by_sex.md   table "positions /
#            individual x SNP / individuals" per haplotype; bold = shown in g-j
# Steps:   1. Read the configuration (fh1) for FIG_DIR
#          2. All four files must exist, otherwise stop
#          3. Concatenate the TSVs, build the Markdown table with awk.
#             Haplotypes without a pyrophosphatase gene model (empty gene ID)
#             are shown as "no model"
# Tools:   awk
# Modules: none
# Usage:   bash 06_figure/scripts/snp_count_table.sh   (after 05_figure for all four haplotypes)
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" fh1 || exit 1
HAPS="fh1 fh2 mh1 mh2"
for H in ${HAPS}; do
  [ -s "${FIG_DIR}/${H}_figure_af_snp_counts.tsv" ] || { echo "ERROR: ${FIG_DIR}/${H}_figure_af_snp_counts.tsv missing (05_figure ${H})" >&2; exit 1; }
done
TSV="${FIG_DIR}/exon_snp_counts_by_sex.tsv"; MD="${FIG_DIR}/exon_snp_counts_by_sex.md"

{ printf 'haplotype\t'; head -1 "${FIG_DIR}/fh1_figure_af_snp_counts.tsv"
  for H in ${HAPS}; do tail -n +2 "${FIG_DIR}/${H}_figure_af_snp_counts.tsv" | sed "s/^/${H}\t/"; done
} > "${TSV}.tmp.$$" && mv -f "${TSV}.tmp.$$" "${TSV}"

awk -F'\t' -v haps="${HAPS}" -v today="$(date +%F)" -v fsex="${FIG_AF_SEX}" '
  BEGIN { nh = split(haps, H, " ") }
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
  {
    k = $c["label"] SUBSEP $c["sex"]
    if (!(k in seen)) { seen[k] = 1; n++; order[n] = k; lab[n] = $c["label"]; sx[n] = $c["sex"] }
    v = ($c["gene"] == "") ? "no model" : $c["n_positions"] " / " $c["n_individual_snp"] " / " $c["n_individuals"]
    shown[k] = shown[k] || ($c["shown"] == "TRUE")
    if ($c["shown"] == "TRUE" && $c["gene"] != "") v = "**" v "**"
    cell[k, $c["haplotype"]] = v
  }
  END {
    print "# Paired exonic SNPs per gene and sex"
    print ""
    print "Generated " today ". Values: **positions / individual x SNP / individuals**, counted"
    print "after all filters of the paired exon figure (stratum exon, DNA genotype"
    print "0/1, ad_ref + ad_alt >= 10 in DNA and RNA, measured in DNA and RNA of the same"
    print "individual, RNA mode nodup). **Bold** = shown in panels g-j"
    print "(`FIG_AF_SEX` = " fsex ")."
    print ""
    printf "| Gene | Sex |"; for (j = 1; j <= nh; j++) printf " %s |", H[j]; print ""
    printf "|---|---|";      for (j = 1; j <= nh; j++) printf "---|";      print ""
    for (i = 1; i <= n; i++) {
      k = order[i]; s = shown[k] ? "**" sx[i] "**" : sx[i]
      printf "| %s | %s |", lab[i], s
      for (j = 1; j <= nh; j++) printf " %s |", cell[k, H[j]]
      print ""
    }
    print ""
    print "Source: `" "<hap>_figure_af_snp_counts.tsv" "`; long format: `exon_snp_counts_by_sex.tsv`."
  }' "${TSV}" > "${MD}.tmp.$$" && mv -f "${MD}.tmp.$$" "${MD}"
echo "written: ${TSV}"; echo "written: ${MD}"
