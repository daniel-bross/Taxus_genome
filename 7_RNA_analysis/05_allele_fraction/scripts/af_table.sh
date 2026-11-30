#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Step 01 of the allele-fraction pipeline: one long table per
#          haplotype with the allele frequency of every SNP, separately for
#          DNA and RNA, over all individuals. Apart from the documented
#          discards the table is unfiltered, so that downstream steps can be
#          re-parameterised without a new extraction.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          DNA-seq: <hap>_snps.vcf.gz (+ .csi) of 06_filtered_vcf
#          RNA-seq: <hap>_targets.bed, <hap>_exons.bed, <hap>_genes.tsv
#          ASE:     <hap>_nested_genes.tsv (01_sites), per individual
#                   <hap>_<dna_id>_sites.tsv (01_sites) and
#                   <hap>_<dna_id>_counts.tsv (02_counts)
#          data/individuals.tsv of the ASE pipeline (dna_id rna_id sex)
# Output:  ${TABLE_DIR}/<hap>_af_long.tsv    (20 columns, see below)
#          ${TABLE_DIR}/<hap>_af_filterlog.tsv  (datatype criterion n; the
#            RNA criteria carry the suffix of the duplicate mode, because
#            counts.tsv holds one row per site and mode - only the four
#            counters of the row balance are given as sum "_both_modes")
#          ${TABLE_DIR}/DATA_PENDING         (only if the DNA side is
#                                             missing, then exit 0)
# Steps:   1. check inputs and individuals; if the DNA side is missing,
#             write the marker and exit 0
#          2. check the sample names against "bcftools query -l"
#          3. DNA part: per individual bcftools query -T targets.bed ->
#             af_classify.awk; an empty query stream or an empty raw table is
#             an ERROR (contig name space, sample name, target regions)
#          4. RNA part: only if a non-empty counts.tsv exists for ALL
#             individuals. Join counts.tsv x sites.tsv on
#             contig:pos:ref:alt; a count record without a site row is an
#             ERROR
#          5. sum the filter log over the individuals, check the row balance
#             (sum of discards + kept rows = n_rows), n_outside_target = 0
#             and the minimum number of DNA rows per target gene (both
#             directions of the coordinate counter-check)
#          6. move table and filter log atomically into place
# Columns of the long table:
#          datatype dna_id rna_id sex gene gene_role stratum role dupmode
#          contig pos ref alt gt dp ad_ref ad_alt ad_other n_use af
#          - datatype: DNA | RNA
#          - dupmode:  DNA always NA; RNA nodup | withdup
#          - role:     DNA from the genotype (test = heterozygous,
#                      calib = homozygous); RNA from sites.tsv
#          - gt:       always the DNA genotype (the site is defined by the
#                      DNA), also in the RNA rows
#          - dp:       DNA = FORMAT/DP; RNA = depth from counts.tsv
#          - n_use:    ad_ref + ad_alt (ad_other is NOT included)
#          - af:       ad_alt / n_use, NA if n_use = 0
# Tools:   bcftools query, awk, sort, wc
# Modules: bcftools/1.22 (MOD_BCFTOOLS of 00_config.sh)
# Usage:   scripts/af_table.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
AWK_PROG="${SCRIPTDIR}/scripts/af_classify.awk"
mkdir -p "${TABLE_DIR}"
# Set up the clean-up of intermediate files before the first tmp write
trap 'rm -f "${TABLE_DIR}"/.*.$$ "${TABLE_DIR}"/*.tmp.$$' EXIT

[ -s "${INDIVIDUALS_TSV}" ] || { echo "ERROR: ${INDIVIDUALS_TSV} missing" >&2; exit 1; }
NIND=$(tail -n +2 "${INDIVIDUALS_TSV}" | grep -c . || true)
[ "${NIND}" -eq "${EXPECT_N_IND}" ] || { echo "ERROR: ${NIND} individuals, expected ${EXPECT_N_IND}" >&2; exit 1; }

# --- 1. DNA side available? -------------------------------------------------
# Three independent indicators: the switch in 00_config.sh of the ASE
# pipeline, its marker of step 01 and the VCF itself. If one is missing there
# are neither DNA nor RNA rows: the RNA counting runs at exactly the
# positions that come from the DNA VCF.
PENDING_REASON=""
if [ "${DNA_AVAILABLE}" != "yes" ]; then
  PENDING_REASON="DNA_AVAILABLE=${DNA_AVAILABLE} in 00_config.sh of the ASE pipeline"
elif [ -e "${ASE_DNA_PENDING_MARKER}" ]; then
  PENDING_REASON="marker of the ASE pipeline present: ${ASE_DNA_PENDING_MARKER}"
elif [ ! -s "${DNA_SNPS_VCF}" ]; then
  PENDING_REASON="DNA-seq SNP VCF missing or empty: ${DNA_SNPS_VCF}"
fi
if [ -n "${PENDING_REASON}" ]; then
  printf 'haplotype\t%s\ndate\t%s\nreason\t%s\nnote\t%s\n' \
    "${HAP}" "$(date +%F)" "${PENDING_REASON}" \
    "without the DNA side there is no RNA counting either (02_counts empty); neither table nor figure" \
    > "${DATA_PENDING_MARKER}.tmp.$$"
  mv "${DATA_PENDING_MARKER}.tmp.$$" "${DATA_PENDING_MARKER}"
  echo "af_table.sh ${HAP}: data pending (${PENDING_REASON}), marker written: ${DATA_PENDING_MARKER}"
  exit 0
fi
rm -f "${DATA_PENDING_MARKER}"

module purge && module load "${MOD_BCFTOOLS}"

# --- 2. Inputs and sample names ---------------------------------------------
for F in "${RNA_TARGETS_BED}" "${RNA_EXONS_BED}" "${RNA_GENES_TSV}" "${ASE_NESTED_TSV}" "${AWK_PROG}" \
         "${DNA_SNPS_VCF}" "${DNA_SNPS_VCF}.csi"; do
  [ -s "${F}" ] || { echo "ERROR: input missing or empty: ${F}" >&2; exit 1; }
done
VCF_SAMPLES="${TABLE_DIR}/.vcf_samples.$$"
bcftools query -l "${DNA_SNPS_VCF}" > "${VCF_SAMPLES}"
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  # -F: the sample name is a string, not a regular expression.
  grep -qxF "${DNA_ID}" "${VCF_SAMPLES}" \
    || { echo "ERROR: ${DNA_ID} missing in the VCF header of ${DNA_SNPS_VCF}" >&2; exit 1; }
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# Gene roles: GENE_MADS holds two IDs, the first becomes (a), the second (b).
# The role names contain blanks, hence the semicolon as separator.
read -r MADS_A MADS_B <<< "${GENE_MADS}"
[ -n "${MADS_A}" ] && [ -n "${MADS_B}" ] \
  || { echo "ERROR: GENE_MADS must hold exactly two gene IDs: '${GENE_MADS}'" >&2; exit 1; }
ROLE_MAP="${GENE_AGL11}=AGL11;${MADS_A}=MADS-23 (a);${MADS_B}=MADS-23 (b);${GENE_CTRL}=Mannosyltransferase"

HDR=$(printf 'datatype\tdna_id\trna_id\tsex\tgene\tgene_role\tstratum\trole\tdupmode\tcontig\tpos\tref\talt\tgt\tdp\tad_ref\tad_alt\tad_other\tn_use\taf')
RAWLOG="${TABLE_DIR}/.${HAP}_log_raw.$$"
: > "${RAWLOG}"
BODY="${TABLE_DIR}/.${HAP}_body.$$"
: > "${BODY}"

# --- 3. DNA part -------------------------------------------------------------
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  Q="${TABLE_DIR}/.${HAP}_${DNA_ID}_query.$$"
  # -T with a .bed file: bcftools recognises BED by the suffix and converts
  # the 0-based half-open intervals to 1-based positions itself.
  bcftools query -s "${DNA_ID}" -T "${RNA_TARGETS_BED}" \
      -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%DP\t%AD\t%GQ]\n' "${DNA_SNPS_VCF}" > "${Q}"
  NQ=$(grep -c . "${Q}" || true)
  if [ "${NQ}" -eq 0 ]; then
    echo "ERROR: ${DNA_ID}: bcftools query returned 0 records (contig names? target regions? sample name?)" >&2
    exit 1
  fi
  OUT_IND="${TABLE_DIR}/.${HAP}_${DNA_ID}_dna.$$"
  awk -f "${AWK_PROG}" -v dna_id="${DNA_ID}" -v rna_id="${RNA_ID}" -v sex="${SEX}" \
      -v role_map="${ROLE_MAP}" -v logfile="${RAWLOG}" \
      "${RNA_EXONS_BED}" "${RNA_GENES_TSV}" "${RNA_TARGETS_BED}" "${ASE_NESTED_TSV}" "${Q}" > "${OUT_IND}"
  if [ ! -s "${OUT_IND}" ]; then
    echo "ERROR: ${DNA_ID}: ${NQ} query records, but empty raw table (target regions? gene IDs?)" >&2
    exit 1
  fi
  cat "${OUT_IND}" >> "${BODY}"
  rm -f "${Q}" "${OUT_IND}"
  echo "af_table.sh ${HAP} ${DNA_ID}: DNA ${NQ} records queried"
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

# --- 4. RNA part -------------------------------------------------------------
# Only if a non-empty count table exists for ALL individuals; a subset would
# not give a comparable figure.
RNA_OK=yes
RNA_MISSING=""
while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
  C="${ASE_COUNTS_DIR}/${HAP}_${DNA_ID}_counts.tsv"
  S="${ASE_SITES_DIR}/${HAP}_${DNA_ID}_sites.tsv"
  if [ ! -s "${C}" ] || [ ! -s "${S}" ]; then RNA_OK=no; RNA_MISSING="${RNA_MISSING} ${DNA_ID}"; fi
done < <(tail -n +2 "${INDIVIDUALS_TSV}")

if [ "${RNA_OK}" = "yes" ]; then
  while IFS=$'\t' read -r DNA_ID RNA_ID SEX; do
    C="${ASE_COUNTS_DIR}/${HAP}_${DNA_ID}_counts.tsv"
    S="${ASE_SITES_DIR}/${HAP}_${DNA_ID}_sites.tsv"
    awk -F'\t' -v OFS='\t' -v dna_id="${DNA_ID}" -v rna_id="${RNA_ID}" -v sex="${SEX}" \
        -v role_map="${ROLE_MAP}" -v logfile="${RAWLOG}" -v modes="${AF_DUPMODES_ALL}" '
      BEGIN {
        nrm = split(role_map, rm, ";")
        for (i = 1; i <= nrm; i++) {
          if (rm[i] == "") continue
          p = index(rm[i], "=")
          if (p > 0) grole[substr(rm[i], 1, p - 1)] = substr(rm[i], p + 1)
        }
        # Known duplicate modes. All RNA counters are split by mode:
        # counts.tsv holds ONE row per site and mode, a sum over both would
        # be twice the number of sites.
        nmo = split(modes, mo, "[ ,]+")
        for (i = 1; i <= nmo; i++) if (mo[i] != "") known[mo[i]] = 1
      }
      # File 1: sites.tsv (ASE step 01). Key contig:pos:ref:alt.
      # Both sides are 1-based (VCF position), there is NO coordinate
      # conversion - the stratum comes ready-made from ASE step 01.
      FNR == NR {
        if (FNR == 1) next
        k = $2 ":" $3 ":" $4 ":" $5
        if (k in s_gene) { print "ERROR: " dna_id ": duplicate site key " k > "/dev/stderr"; exit 2 }
        s_gene[k] = $1; s_role[k] = $6; s_gt[k] = $7; s_str[k] = $14
        next
      }
      # File 2: counts.tsv (ASE step 02), columns
      # contig pos ref alt dupmode dp ad_ref ad_alt ad_other measured
      FNR == 1 { next }
      {
        m = $5
        if (!(m in known)) {
          printf "ERROR: %s: unknown dupmode \"%s\" in the count table (expected: %s)\n", dna_id, m, modes > "/dev/stderr"
          bad = 1; exit 2
        }
        n_rows[m]++; n_rows_all++
        k = $1 ":" $2 ":" $3 ":" $4
        if (!(k in s_gene)) { n_nomatch++; next }
        if (s_str[k] == "nested_gene") { n_nested[m]++; n_nested_all++; next }
        adr = $7 + 0; ada = $8 + 0; ado = $9 + 0
        nuse = adr + ada
        # measured = 0 means: no counting at this site (ASE step 02 fills it
        # with dp = 0). The row stays in the table, but af is undefined - not 0.
        if ($10 + 0 == 0) { n_unmeasured[m]++; af = "NA" }
        else af = (nuse > 0) ? sprintf("%.6f", ada / nuse) : "NA"
        if (af == "NA") n_af_undef[m]++
        n_kept[m]++; n_kept_all++
        n_stratum[s_str[k], m]++
        n_role[s_role[k], m]++
        grl = (s_gene[k] in grole) ? grole[s_gene[k]] : "NA"
        print "RNA", dna_id, rna_id, sex, s_gene[k], grl, s_str[k], s_role[k], $5,
              $1, $2, $3, $4, s_gt[k], $6, adr, ada, ado, nuse, af
      }
      END {
        if (bad) exit 2
        if (n_nomatch > 0) {
          printf "ERROR: %s: %d count records without a matching site row (same source expected)\n", dna_id, n_nomatch > "/dev/stderr"
          exit 2
        }
        # Only the four counters of the row balance are given as sum over
        # both modes (suffix "_both_modes"); everything else is per mode.
        printf "RNA\tn_rows_both_modes\t%d\n", n_rows_all >> logfile
        printf "RNA\tn_no_site_match_both_modes\t%d\n", n_nomatch >> logfile
        printf "RNA\tn_nested_gene_both_modes\t%d\n", n_nested_all >> logfile
        printf "RNA\tn_kept_both_modes\t%d\n", n_kept_all >> logfile
        for (i = 1; i <= nmo; i++) {
          m = mo[i]
          if (m == "") continue
          printf "RNA\tn_rows_%s\t%d\n", m, n_rows[m] >> logfile
          printf "RNA\tn_nested_gene_%s\t%d\n", m, n_nested[m] >> logfile
          printf "RNA\tn_kept_%s\t%d\n", m, n_kept[m] >> logfile
          printf "RNA\tn_unmeasured_%s\t%d\n", m, n_unmeasured[m] >> logfile
          printf "RNA\tn_af_undefined_%s\t%d\n", m, n_af_undef[m] >> logfile
          printf "RNA\tn_stratum_exon_%s\t%d\n", m, n_stratum["exon", m] >> logfile
          printf "RNA\tn_stratum_flank_%s\t%d\n", m, n_stratum["flank", m] >> logfile
          printf "RNA\tn_stratum_intron_%s\t%d\n", m, n_stratum["intron", m] >> logfile
          printf "RNA\tn_role_test_%s\t%d\n", m, n_role["test", m] >> logfile
          printf "RNA\tn_role_calib_%s\t%d\n", m, n_role["calib", m] >> logfile
        }
      }' "${S}" "${C}" >> "${BODY}"
    echo "af_table.sh ${HAP} ${DNA_ID}: RNA counts joined"
  done < <(tail -n +2 "${INDIVIDUALS_TSV}")
else
  echo "af_table.sh ${HAP}: no RNA rows - count or site table missing for:${RNA_MISSING}" >&2
fi

# --- 5. Filter log and row balance -------------------------------------------
LOG_SUM="${TABLE_DIR}/.${HAP}_log_sum.$$"
# Fixed order of the criteria; awk sums over the individuals. The RNA
# criteria carry the suffix of the duplicate mode - counts.tsv holds one row
# per site and mode. Only the four counters of the row balance are given as
# the explicitly named sum "_both_modes".
DNA_CRIT="n_rows n_missing_gt n_outside_target n_nested_gene n_other_gt n_multiallelic_pos n_multiallelic_rows n_kept n_af_undefined n_stratum_exon n_stratum_flank n_stratum_intron n_role_test n_role_calib"
RNA_CRIT="n_rows_both_modes n_no_site_match_both_modes n_nested_gene_both_modes n_kept_both_modes"
for M in ${AF_DUPMODES_ALL}; do
  for C in n_rows n_nested_gene n_kept n_unmeasured n_af_undefined n_stratum_exon n_stratum_flank n_stratum_intron n_role_test n_role_calib; do
    RNA_CRIT="${RNA_CRIT} ${C}_${M}"
  done
done
{
  printf 'datatype\tcriterion\tn\n'
  awk -F'\t' -v OFS='\t' -v dna_crit="${DNA_CRIT}" -v rna_crit="${RNA_CRIT}" '
    { sum[$1 "\t" $2] += $3 }
    END {
      nd = split("DNA RNA", dts, " ")
      split(dna_crit, dc, " "); split(rna_crit, rc, " ")
      for (d = 1; d <= nd; d++) {
        nc = (dts[d] == "DNA") ? split(dna_crit, crit, " ") : split(rna_crit, crit, " ")
        for (c = 1; c <= nc; c++) {
          k = dts[d] "\t" crit[c]
          if (k in sum) print dts[d], crit[c], sum[k]
        }
      }
    }' "${RAWLOG}"
} > "${LOG_SUM}"

# Row balance: every input row is counted exactly once. If the equation does
# not hold, a counter was served twice or not at all - this would not be
# visible otherwise, because the table still looks plausible.
get() { awk -F'\t' -v d="$1" -v c="$2" '$1==d && $2==c {print $3; f=1} END{if(!f) print 0}' "${LOG_SUM}"; }
D_ROWS=$(get DNA n_rows)
D_SUM=$(( $(get DNA n_missing_gt) + $(get DNA n_outside_target) + $(get DNA n_nested_gene) \
        + $(get DNA n_other_gt) + $(get DNA n_multiallelic_rows) + $(get DNA n_kept) ))
[ "${D_ROWS}" -eq "${D_SUM}" ] \
  || { echo "ERROR: DNA row balance: n_rows=${D_ROWS}, sum of the counters=${D_SUM}" >&2; exit 1; }
# n_outside_target must be 0: "bcftools query -T targets.bed" already
# restricts the query to the target regions, and af_classify.awk checks the
# same intervals with the rule start < pos <= end. A value > 0 means that
# bcftools and awk interpret the coordinate base of the BED file
# differently; that is a defect, not a property of the data, hence abort.
# NOTE what this counter does NOT show: it only increases if awk is STRICTER
# than bcftools. If the awk rule were too lenient (ts[i] <= pos instead of <)
# it would stay 0. The counter-check in the other direction is the minimum
# number of rows per target gene further below.
D_OUT=$(get DNA n_outside_target)
[ "${D_OUT}" -eq 0 ] \
  || { echo "ERROR: ${D_OUT} DNA rows outside every target region although -T ${RNA_TARGETS_BED} was set (bcftools and af_classify.awk interpret the coordinate base of the BED file differently)" >&2; exit 1; }
D_KEPT=$(get DNA n_kept)
D_BODY=$(awk -F'\t' '$1=="DNA"' "${BODY}" | grep -c . || true)
[ "${D_KEPT}" -eq "${D_BODY}" ] \
  || { echo "ERROR: DNA: n_kept=${D_KEPT}, but ${D_BODY} rows in the table" >&2; exit 1; }
if [ "${RNA_OK}" = "yes" ]; then
  R_ROWS=$(get RNA n_rows_both_modes)
  R_SUM=$(( $(get RNA n_nested_gene_both_modes) + $(get RNA n_kept_both_modes) + $(get RNA n_no_site_match_both_modes) ))
  [ "${R_ROWS}" -eq "${R_SUM}" ] \
    || { echo "ERROR: RNA row balance: n_rows_both_modes=${R_ROWS}, sum of the counters=${R_SUM}" >&2; exit 1; }
  # Additionally per mode: a shift between the modes would not show in the
  # sum, but it does in the split.
  for M in ${AF_DUPMODES_ALL}; do
    RM_ROWS=$(get RNA "n_rows_${M}")
    RM_SUM=$(( $(get RNA "n_nested_gene_${M}") + $(get RNA "n_kept_${M}") ))
    [ "${RM_ROWS}" -eq "${RM_SUM}" ] \
      || { echo "ERROR: RNA row balance (${M}): n_rows=${RM_ROWS}, sum=${RM_SUM}" >&2; exit 1; }
  done
  R_KEPT=$(get RNA n_kept_both_modes)
  R_BODY=$(awk -F'\t' '$1=="RNA"' "${BODY}" | grep -c . || true)
  [ "${R_KEPT}" -eq "${R_BODY}" ] \
    || { echo "ERROR: RNA: n_kept=${R_KEPT}, but ${R_BODY} rows in the table" >&2; exit 1; }
fi

# Every row needs a gene role; "NA" would mean that targets.bed holds a gene
# that is not a target gene in 00_config.sh.
N_NOROLE=$(awk -F'\t' '$6=="NA"' "${BODY}" | grep -c . || true)
[ "${N_NOROLE}" -eq 0 ] \
  || { echo "ERROR: ${N_NOROLE} rows without gene role (gene of targets.bed not in GENE_AGL11/GENE_MADS/GENE_CTRL)" >&2; exit 1; }

# Second counter-check of coordinates and name space, in the direction that
# n_outside_target does NOT cover: EVERY target gene must have received DNA
# rows. If the contig name of one of four target regions were wrong,
# "bcftools query -T" would still return data for the other three, NQ would
# be > 0 and n_outside_target 0 - the affected gene would vanish silently.
# Hence abort, not warning.
for G in ${GENE_AGL11} ${GENE_MADS} ${GENE_CTRL}; do
  NG=$(awk -F'\t' -v g="${G}" '$1=="DNA" && $5==g' "${BODY}" | grep -c . || true)
  [ "${NG}" -ge "${AF_MIN_ROWS_GENE}" ] \
    || { echo "ERROR: target gene ${G} has only ${NG} DNA rows (expected at least ${AF_MIN_ROWS_GENE}); check contig name or target region in ${RNA_TARGETS_BED}" >&2; exit 1; }
done

# --- 6. Store the results atomically ----------------------------------------
{ echo "${HDR}"; cat "${BODY}"; } > "${AF_LONG_TSV}.tmp.$$" && mv "${AF_LONG_TSV}.tmp.$$" "${AF_LONG_TSV}"
mv "${LOG_SUM}" "${AF_FILTERLOG_TSV}"
rm -f "${RAWLOG}" "${BODY}" "${VCF_SAMPLES}"
echo "af_table.sh ${HAP}: ${AF_LONG_TSV} ($(( $(grep -c . "${AF_LONG_TSV}") - 1 )) rows: DNA ${D_KEPT}, RNA ${R_KEPT:-0})"
