#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Shows that the per-individual figures (step 06) show the same
#          SNPs from which the main figure (step 05) forms the means of g-j.
#          Checked from the written tables, independent of the R code:
#            a) per gene x sex: positions, individual x SNP and individuals
#               from <hap>_individuals_af.tsv (DNA rows) equal
#               <hap>_figure_af_snp_counts.tsv
#            b) per gene x position x data type: mean over the individuals of
#               the sex shown in g-j equals af in <hap>_figure_af.tsv
#               (tolerance 1e-9), with the same number of individuals (n_ind)
#            c) <hap>_individuals.pdf/.png present; pyrophosphatase rows in
#               the af table only if the haplotype has a gene model
# Author:  Malte Mader
# Input:   $1 = haplotype; outputs of steps 05 and 06 of this haplotype
# Output:  stdout: result per check; exit 0 = all equal, 1 = difference
# Steps:   awk aggregation of both sides, sort, diff
# Tools:   awk, sort, join, diff
# Modules: none
# Usage:   bash 06_figure/tests/check_individuals.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
HAP="${1:?haplotype}"
PUB="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${PUB}/00_config.sh" "${HAP}"
IND="${FIG_IND_DIR}/${HAP}_individuals_af.tsv"
CNT="${FIG_DIR}/${HAP}_figure_af_snp_counts.tsv"
AFM="${FIG_DIR}/${HAP}_figure_af.tsv"
for f in "${IND}" "${CNT}" "${AFM}"; do [ -s "$f" ] || { echo "ERROR: $f missing" >&2; exit 1; }; done
rc=0
TMP="$(mktemp -d)"; trap 'rm -rf "${TMP}"' EXIT
hdr='BEGIN{FS=OFS="\t"} NR==1{for(i=1;i<=NF;i++) c[$i]=i; next}'

# a) Counts per gene x sex. Genes without a model (empty ID) and cells with
#    0 SNPs exist only in CNT; they are skipped there because the
#    per-individual table contains only plotted rows.
awk "${hdr}"' $c["gene"]!="" && $c["n_individual_snp"]>0 {print $c["gene"], $c["sex"], $c["n_positions"], $c["n_individual_snp"], $c["n_individuals"]}' \
  "${CNT}" | sort > "${TMP}/a_soll"
awk "${hdr}"' $c["datatype"]=="DNA" { k=$c["gene"] OFS $c["sex"]; n[k]++
       if(!((k,$c["pos"]) in P)){P[k,$c["pos"]]=1; np[k]++}
       if(!((k,$c["dna_id"]) in I)){I[k,$c["dna_id"]]=1; ni[k]++} }
     END{for(k in n) print k, np[k], n[k], ni[k]}' "${IND}" | sort > "${TMP}/a_ist"
if diff "${TMP}/a_soll" "${TMP}/a_ist" > "${TMP}/a_diff"; then
  echo "[${HAP}] a) SNP counts per gene x sex: equal ($(wc -l < "${TMP}/a_soll") cells)"
else echo "[${HAP}] a) SNP counts DIFFER:"; cat "${TMP}/a_diff"; rc=1; fi

# b) Means of the sex shown (shown == TRUE in CNT).
awk "${hdr}"' FNR==1 && NR>1 {for(i=1;i<=NF;i++) c[$i]=i; next}
     FILENAME==ARGV[1] { if($c["shown"]=="TRUE") show[$c["gene"]]=$c["sex"]; next }
     $c["sex"]==show[$c["gene"]] { k=$c["gene"] OFS $c["pos"] OFS $c["datatype"]; s[k]+=$c["af"]; n[k]++ }
     END{for(k in s) printf "%s\t%.12f\t%d\n", k, s[k]/n[k], n[k]}' "${CNT}" "${IND}" | sort > "${TMP}/b_ist"
awk "${hdr}"' {printf "%s\t%s\t%s\t%.12f\t%d\n", $c["gene"], $c["pos"], $c["datatype"], $c["af"], $c["n_ind"]}' \
  "${AFM}" | sort > "${TMP}/b_soll"
if join -t $'\t' <(awk 'BEGIN{FS=OFS="\t"}{print $1"|"$2"|"$3,$4,$5}' "${TMP}/b_soll" | sort) \
                 <(awk 'BEGIN{FS=OFS="\t"}{print $1"|"$2"|"$3,$4,$5}' "${TMP}/b_ist" | sort) -a1 -a2 -e NA -o 0,1.2,1.3,2.2,2.3 \
   | awk 'BEGIN{FS="\t"} $2=="NA"||$4=="NA"||$3!=$5||($2-$4)>1e-9||($4-$2)>1e-9 {print; bad=1} END{exit bad}' > "${TMP}/b_diff"; then
  echo "[${HAP}] b) mean of the sex shown = g-j: equal ($(wc -l < "${TMP}/b_soll") points)"
else echo "[${HAP}] b) means DIFFER (key, expected af, expected n, observed af, observed n):"; cat "${TMP}/b_diff"; rc=1; fi

# c) Files and pyrophosphatase block
for ext in pdf png; do
  [ -s "${FIG_IND_DIR}/${HAP}_individuals.${ext}" ] || { echo "[${HAP}] c) missing: ${HAP}_individuals.${ext}"; rc=1; }
done
n_ppa=$(awk -F'\t' 'NR>1 && $1=="Pyrophosphatase 4"' "${IND}" | wc -l)
if [ -z "${GENE_PPA}" ] && [ "${n_ppa}" -gt 0 ]; then
  echo "[${HAP}] c) pyrophosphatase rows despite missing gene model"; rc=1
elif [ -n "${GENE_PPA}" ] && [ "${n_ppa}" -eq 0 ]; then
  echo "[${HAP}] c) pyrophosphatase block missing"; rc=1
fi
[ "${rc}" -eq 0 ] && echo "[${HAP}] c) figure complete"
exit "${rc}"
