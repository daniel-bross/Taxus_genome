#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Creates the haplotype-independent sample lists of the pipeline.
#          All array sizes and loop limits are derived from these files.
# Author:  Malte Mader
# Input:   metadata/rna_run1/output_names.txt, metadata/rna_run2/output_names.txt
#          (one STAR output name per line), metadata/rna_sample_sheet.tsv
#          (header line, then individual_id, rna_sample_id, sex, June, July)
# Output:  data/subset_units.tsv        44 lines  run<TAB>output_name<TAB>individual
#          data/samples_individuals.txt 23 lines  individual
#          data/sample_sex.tsv          23 lines  individual<TAB>male|female
#          ("individual" is the RNA sample ID BK_<n>, shared by both runs)
# Steps:   1. subset_units.tsv from the two run metadata files
#          2. samples_individuals.txt as the unique list of individuals
#          3. sample_sex.tsv by joining with the sample sheet
#          All three results are written to temporary names (<file>.tmp),
#          checked there (consistent line counts) and only then renamed
#          atomically (mv within the same file system) to their final names.
# Tools:   awk, sort, cut, join (standard Unix tools)
# Modules: none
# Usage:   scripts/make_sample_lists.sh
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# The haplotype is irrelevant here; fh1 is only used to obtain the shared
# input paths from the configuration.
source "${SCRIPTDIR}/00_config.sh" fh1

mkdir -p "${DATA_DIR}"

for f in "${META_RUN1}" "${META_RUN2}" "${SAMPLE_SHEET}"; do
  if [ ! -f "${f}" ]; then echo "ERROR: input file missing: ${f}" >&2; exit 1; fi
done

UNITS="${DATA_DIR}/subset_units.tsv"
IND="${DATA_DIR}/samples_individuals.txt"
SEX="${DATA_DIR}/sample_sex.tsv"
UNITS_TMP="${UNITS}.tmp"
IND_TMP="${IND}.tmp"
SEX_TMP="${SEX}.tmp"
SEXALL_TMP="${DATA_DIR}/.sex_all.tmp"
# Clean up on error as well: nothing unvalidated is left at a final name.
trap 'rm -f "${UNITS_TMP}" "${IND_TMP}" "${SEX_TMP}" "${SEXALL_TMP}"' EXIT

# subset_units.tsv: one line per BAM, i.e. per run and library. The
# individual is the first two "_"-separated fields of the output name
# (BK_11_2 -> BK_11).
{
  awk -v OFS='\t' '{ split($1,a,"_"); print "run1", $1, a[1]"_"a[2] }' "${META_RUN1}"
  awk -v OFS='\t' '{ split($1,a,"_"); print "run2", $1, a[1]"_"a[2] }' "${META_RUN2}"
} > "${UNITS_TMP}"

# samples_individuals.txt: one line per plant
cut -f3 "${UNITS_TMP}" | sort -u > "${IND_TMP}"

# sample_sex.tsv: sex from the sample sheet (column 2 = rna_sample_id,
# column 3 = sex), restricted to the individuals that were sequenced. The
# header line is skipped by position (NR>1), not by name.
awk -F'\t' -v OFS='\t' 'NR>1 && $2!="" { print $2, $3 }' "${SAMPLE_SHEET}" | sort > "${SEXALL_TMP}"
join -t$'\t' "${IND_TMP}" "${SEXALL_TMP}" > "${SEX_TMP}"
rm -f "${SEXALL_TMP}"

# --- Checks (on the temporary files, before the final mv) -------------------
n_units=$(wc -l < "${UNITS_TMP}")
n_ind=$(wc -l < "${IND_TMP}")
n_sex=$(wc -l < "${SEX_TMP}")

if [ "${n_ind}" -ne "${n_sex}" ]; then
  echo "ERROR: ${n_ind} individuals, but only ${n_sex} with a sex assignment" >&2
  exit 1
fi

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${UNITS_TMP}" "${UNITS}"
mv -f "${IND_TMP}" "${IND}"
mv -f "${SEX_TMP}" "${SEX}"

echo "subset_units.tsv: ${n_units}  samples_individuals.txt: ${n_ind}  sample_sex.tsv: ${n_sex}"
