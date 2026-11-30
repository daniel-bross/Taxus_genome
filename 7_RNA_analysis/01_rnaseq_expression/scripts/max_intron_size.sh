#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Determines the maximum (and typical) intron length of each
#          haplotype assembly from the TSEBRA gene models. The maximum is
#          the basis for the STAR options --alignIntronMax and
#          --alignMatesGapMax (600000, above the longest annotated intron of
#          all four assemblies, 386,452 bp). The result of the published
#          analysis is data/intron_stats.tsv.
#          The GTFs contain explicit "intron" records (AUGUSTUS/GeneMark),
#          so end - start + 1 of each intron record is its length.
# Author:  Malte Mader
# Input:   ${GTF_SRC} of mh1, mh2, fh1, fh2 (config/haplotypes.sh)
#          $1 = output file (optional, default ${EXPR_RESULTS}/intron_stats.tsv)
# Output:  TSV: haplotype, gtf, n_introns, max_intron, mean_intron,
#          median_intron, q99_intron
# Steps:   awk over the intron records of each GTF
# Tools:   GNU awk (asort)
# Usage:   bash scripts/max_intron_size.sh [output file]   (light-weight)
# ---------------------------------------------------------------------------

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTDIR}/../../config/paths.sh"

OUTFILE="${1:-${EXPR_RESULTS}/intron_stats.tsv}"
mkdir -p "$(dirname "${OUTFILE}")"

printf "haplotype\tgtf\tn_introns\tmax_intron\tmean_intron\tmedian_intron\tq99_intron\n" > ${OUTFILE}

# Haplotype labels as in data/intron_stats.tsv.
for HAP in mh1 mh2 fh1 fh2; do
  case "${HAP}" in
    mh1) LABEL=malehap1 ;; mh2) LABEL=malehap2 ;;
    fh1) LABEL=femalehap1 ;; fh2) LABEL=femalehap2 ;;
  esac
  GTF=$(source "${SCRIPTDIR}/../../config/haplotypes.sh" "${HAP}" && echo "${GTF_SRC}")

  if [ ! -f "${GTF}" ]; then
    echo "WARNING: no GTF found for ${HAP} (${GTF}) - skipped"
    continue
  fi

  awk -F'\t' -v hap="${LABEL}" -v gtf="$(basename $(readlink -f ${GTF}))" '
    $3 == "intron" { len[n++] = $5 - $4 + 1; sum += $5 - $4 + 1 }
    END {
      if (n == 0) { printf "%s\t%s\t0\tNA\tNA\tNA\tNA\n", hap, gtf; exit }
      asort(len)
      printf "%s\t%s\t%d\t%d\t%.0f\t%d\t%d\n", \
             hap, gtf, n, len[n], sum/n, len[int(n*0.5)], len[int(n*0.99)]
    }' "${GTF}" >> ${OUTFILE}
done

column -t ${OUTFILE}
echo
echo "written to: ${OUTFILE}"
