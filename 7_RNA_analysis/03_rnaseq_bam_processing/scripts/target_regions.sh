#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Derives the four target regions of the pipeline reproducibly
#          from the unfiltered DGE table of the haplotype: AGL11 and the two
#          MADS-box transcription factor 23 paralogs (candidates) and an
#          alpha-1,2-mannosyltransferase (negative control).
#          Writes the gene-locus BED (with flanks), the exon BED and a
#          summary table.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          DGE table (${DEG_TABLE}), GTF (${SRC_GTF}), ${REF}.fai (step 01)
# Output:  data/<hap>_targets.bed, data/<hap>_exons.bed, data/<hap>_genes.tsv
# Steps:   1. Resolve the gene IDs and compare them with the expected values
#             (abort on mismatch)
#          2. Gene span per gene, aggregated over all transcripts
#          3. Cross-check against the "gene" line of the GTF, if present
#          4. Add PAD bp flanks, clip at the contig ends
#          5. Write the exon ranges of all transcripts of the target genes
#          The three results are written to temporary names, checked there
#          and only then renamed atomically (mv within the same file system)
#          to their final names.
# Tools:   awk, sort (no gawk extensions)
# Modules: none
# Usage:   scripts/target_regions.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

for f in "${DEG_TABLE}" "${SRC_GTF}"; do
  if [ ! -r "${f}" ]; then echo "ERROR: not readable: ${f}" >&2; exit 1; fi
done
# Contig lengths: the .fai copied (or built) by step 01.
FAI="${REF}.fai"
if [ ! -r "${FAI}" ]; then echo "ERROR: not readable: ${FAI} - run 01_prepare_reference first" >&2; exit 1; fi

mkdir -p "${DATA_DIR}"

# --- 1. Resolve the gene IDs -----------------------------------------------
# The only source is the unfiltered DGE table of the haplotype:
#   column 1 = gene_id, column 5 = SeqSearch_Description.
# Both columns are quoted in the file ("g33788"); the quotes are removed
# before comparing. gsub() on $0 makes awk re-split the line with FS (tab),
# so the field numbers stay valid.
#
# AGL11 is selected by NAME, the other genes by RefSeq ACCESSION, on purpose:
# AGL11 carries XP_047962899 in mh1 but XP_042031789 in the other three
# haplotypes, whereas the name "AGL11" is stable across all four and hits
# exactly one of ~21,000 genes. Conversely, the description "MADS-box
# transcription factor 23" hits 8 to 10 genes per haplotype in the
# unfiltered table, so MADS-23 (and the mannosyltransferase) are selected by
# accession.
deg_ids () {  # $1 = pattern for SeqSearch_Description (column 5)
  awk -F'\t' -v pat="$1" 'NR>1 { gsub(/"/, ""); if ($5 ~ pat) print $1 }' "${DEG_TABLE}" | sort -u
}
AGL11=$(deg_ids 'AGL11')
MADS=$(deg_ids 'XP_057841514')
CTRL=$(deg_ids 'XP_057818641')

n_agl=$(printf '%s\n' ${AGL11} | grep -c . || true)
n_mads=$(printf '%s\n' ${MADS} | grep -c . || true)
n_ctrl=$(printf '%s\n' ${CTRL} | grep -c . || true)
if [ "${n_agl}" -ne 1 ]; then
  echo "ERROR: ${n_agl} AGL11 genes resolved (expected 1): ${AGL11}" >&2; exit 1
fi
if [ "${n_mads}" -ne 2 ]; then
  echo "ERROR: ${n_mads} MADS-23 genes resolved (expected 2): ${MADS}" >&2; exit 1
fi
if [ "${n_ctrl}" -ne 1 ]; then
  echo "ERROR: ${n_ctrl} control genes resolved (expected 1): ${CTRL}" >&2; exit 1
fi

GOT=$(printf '%s\n' ${AGL11} ${MADS} ${CTRL} | sort | tr '\n' ' ' | sed 's/ *$//')
WANT=$(printf '%s\n' ${EXPECT_AGL11} ${EXPECT_MADS} ${EXPECT_CTRL} | sort | tr '\n' ' ' | sed 's/ *$//')
if [ "${GOT}" != "${WANT}" ]; then
  echo "ERROR: resolved genes '${GOT}' differ from the expected genes '${WANT}'" >&2
  echo "If the DGE analysis was updated, adjust GENE_AGL11/GENE_MADS/GENE_CTRL in config/haplotypes.sh." >&2
  exit 1
fi
echo "Target genes ${HAP}: ${GOT}"

ALL_GENES="${AGL11} ${MADS} ${CTRL}"

# --- 2.-4. Gene spans, cross-check, flanks, clipping ------------------------
# TMP_BED/TMP_TSV collect the per-gene lines; TARGETS_TMP/GENES_TMP/EXONS_TMP
# are the temporary names of the three results ("$$" = PID, see header).
TMP_BED=$(mktemp); TMP_TSV=$(mktemp)
TARGETS_TMP="${TARGETS_BED}.tmp.$$"
GENES_TMP="${GENES_TSV}.tmp.$$"
EXONS_TMP="${EXONS_BED}.tmp.$$"
trap 'rm -f "${TMP_BED}" "${TMP_TSV}" "${TARGETS_TMP}" "${GENES_TMP}" "${EXONS_TMP}"' EXIT

for G in ${ALL_GENES}; do
  # Aggregate over all transcripts. index($9, g".")==1 requires the
  # transcript ID to start with "<gene>.", so g1446 does not match g14460.
  SPAN=$(awk -F'\t' -v g="${G}" '
    BEGIN { min="" }
    $3=="transcript" && index($9, g ".")==1 {
      if (min=="" || $4+0 < min) min=$4+0
      if ($5+0 > max) max=$5+0
      c=$1; s=$7
    }
    END { if (min=="") exit 1; printf "%s %d %d %s", c, min, max, s }' "${SRC_GTF}") \
    || { echo "ERROR: no transcripts for ${G} in ${SRC_GTF}" >&2; exit 1; }

  set -- ${SPAN}
  CONTIG=$1; START=$2; END=$3; STRAND=$4

  # Cross-check against the gene line, if present.
  GLINE=$(awk -F'\t' -v g="${G}" '$3=="gene" && $9==g { printf "%s %s %s %s", $1, $4, $5, $7 }' "${SRC_GTF}")
  if [ -n "${GLINE}" ] && [ "${GLINE}" != "${CONTIG} ${START} ${END} ${STRAND}" ]; then
    echo "ERROR: gene line (${GLINE}) differs from the transcript aggregation (${CONTIG} ${START} ${END} ${STRAND}) for ${G}" >&2
    exit 1
  fi

  CLEN=$(awk -F'\t' -v c="${CONTIG}" '$1==c { print $2; exit }' "${FAI}")
  if [ -z "${CLEN}" ]; then
    echo "ERROR: contig ${CONTIG} not found in the .fai" >&2; exit 1
  fi

  # GTF is 1-based and inclusive, BED 0-based and half-open.
  BSTART=$(( START - 1 - PAD ))
  if [ "${BSTART}" -lt 0 ]; then BSTART=0; fi
  BEND=$(( END + PAD ))
  if [ "${BEND}" -gt "${CLEN}" ]; then BEND=${CLEN}; fi

  printf '%s\t%d\t%d\t%s\n' "${CONTIG}" "${BSTART}" "${BEND}" "${G}" >> "${TMP_BED}"

  # Description from the same source as the gene ID (exact match on the gene
  # ID). "NA" is how the DGE table writes a missing annotation.
  PROD=$(awk -F'\t' -v g="${G}" 'NR>1 { gsub(/"/, ""); if ($1==g) { print $5; exit } }' "${DEG_TABLE}")
  if [ -z "${PROD}" ] || [ "${PROD}" = "NA" ]; then PROD="(no description)"; fi
  printf '%s\t%s\t%d\t%d\t%s\t%d\t%s\n' \
    "${G}" "${CONTIG}" "${START}" "${END}" "${STRAND}" "$(( END - START + 1 ))" "${PROD}" >> "${TMP_TSV}"
done

sort -k1,1 -k2,2n "${TMP_BED}" > "${TARGETS_TMP}"
{ printf 'gene\tcontig\tstart\tend\tstrand\tspan\tproduct\n'; sort -k1,1 "${TMP_TSV}"; } > "${GENES_TMP}"

# --- 5. Exon ranges ----------------------------------------------------------
# Exon lines carry 'transcript_id "g1446.t1"; gene_id "g1446";' in column 9.
# Parsed without the gawk extension match(str, re, arr).
awk -F'\t' -v OFS='\t' -v genes="${ALL_GENES}" '
  BEGIN { n=split(genes, G, " "); for (i=1; i<=n; i++) want[G[i]]=1 }
  $3=="exon" {
    tx=$9
    sub(/^.*transcript_id "/, "", tx)
    sub(/".*$/, "", tx)
    g=tx; sub(/\..*$/, "", g)
    if (g in want) print $1, $4-1, $5, tx
  }' "${SRC_GTF}" | sort -k1,1 -k2,2n -u > "${EXONS_TMP}"

# --- Checks (on the temporary files, before the final mv) -------------------
if [ ! -s "${TARGETS_TMP}" ]; then
  echo "ERROR: ${TARGETS_TMP} is empty" >&2; exit 1
fi
if [ ! -s "${GENES_TMP}" ]; then
  echo "ERROR: ${GENES_TMP} is empty" >&2; exit 1
fi
if [ ! -s "${EXONS_TMP}" ]; then
  echo "ERROR: ${EXONS_TMP} is empty" >&2; exit 1
fi

# --- All checks passed: rename atomically to the final names ---------------
mv -f "${TARGETS_TMP}" "${TARGETS_BED}"
mv -f "${GENES_TMP}" "${GENES_TSV}"
mv -f "${EXONS_TMP}" "${EXONS_BED}"

echo "targets.bed: $(wc -l < "${TARGETS_BED}") regions, $(awk -F'\t' '{s+=$3-$2} END{print s}' "${TARGETS_BED}") bp"
echo "exons.bed:   $(wc -l < "${EXONS_BED}") exons from $(cut -f4 "${EXONS_BED}" | sort -u | wc -l) transcripts"
