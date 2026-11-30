#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Derives the target regions reproducibly from ONE source: the
#          unfiltered DEG table of the expression analysis (pipeline 01).
#          Four genes -- AGL11 (candidate), two MADS-box TF 23 paralogs
#          (candidates) and an alpha-1,2-mannosyltransferase (negative
#          control). Writes a gene-locus BED (with flanks), an exon BED and
#          a gene overview.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          DEG_TABLE, SRC_GTF, ${REF}.fai (step 01)
# Output:  data/<hap>_targets.bed  contig, start0, end, gene (locus +- PAD,
#                                  clipped at contig ends)
#          data/<hap>_exons.bed    contig, start0, end, transcript
#          data/<hap>_genes.tsv    gene contig start end strand span role
#                                  product (1-based; role = candidate |
#                                  control)
# Steps:   1. resolve gene IDs and check them against the expected values
#             (abort on mismatch)
#          2. aggregate the gene span over all transcripts
#          3. cross-check against the GTF gene line, where present
#          4. add flanks of PAD bp, clip at contig ends
#          5. write the exon ranges of all transcripts of the target genes
#          The three results are first written to temporary names
#          (<file>.tmp.<pid>), checked there and only then renamed
#          atomically (mv on the same file system) to the final names.
# Tools:   awk, sort (no gawk extensions)
# Modules: none
# Usage:   scripts/target_regions.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1

# Contig lengths are taken from the .fai provided by step 01 (identical to
# the .fai of the source assembly).
FAI="${REF}.fai"
for f in "${DEG_TABLE}" "${SRC_GTF}" "${FAI}"; do
  if [ ! -r "${f}" ]; then echo "ERROR: not readable: ${f}" >&2; exit 1; fi
done

mkdir -p "${DATA_DIR}"

# --- 1. Resolve gene IDs ----------------------------------------------------
# DEG table: column 1 = gene_id, column 5 = SeqSearch_Description. BOTH are
# quoted (R quotes character columns when writing), numeric columns are not.
# The quotes must be removed, otherwise the IDs carry them and the GTF search
# silently finds nothing.
deg_ids() {
  awk -F'\t' -v re="$1" 'NR>1 && $5 ~ re { gsub(/"/, "", $1); print $1 }' "${DEG_TABLE}" | sort -u
}

# AGL11 is selected by NAME, the other two by RefSeq accession. AGL11 carries
# XP_047962899 in mh1 and XP_042031789 in the other three haplotypes; the
# name is stable across all four haplotypes and unique (one hit among about
# 21,000 genes). Conversely, free text does NOT work for MADS-23: "MADS-box
# transcription factor 23" matches 8 to 10 genes per haplotype in the
# unfiltered table. Hence the accession there.
AGL11=$(deg_ids 'AGL11')
MADS=$(deg_ids 'XP_057841514')
CTRL=$(deg_ids 'XP_057818641')

n_agl=$(printf '%s\n' ${AGL11} | grep -c . || true)
n_mads=$(printf '%s\n' ${MADS} | grep -c . || true)
n_ctrl=$(printf '%s\n' ${CTRL} | grep -c . || true)
if [ "${n_agl}"  -ne 1 ]; then echo "ERROR: ${n_agl} AGL11 genes resolved (expected 1): ${AGL11}" >&2; exit 1; fi
if [ "${n_mads}" -ne 2 ]; then echo "ERROR: ${n_mads} MADS-23 genes resolved (expected 2): ${MADS}" >&2; exit 1; fi
if [ "${n_ctrl}" -ne 1 ]; then echo "ERROR: ${n_ctrl} control genes resolved (expected 1): ${CTRL}" >&2; exit 1; fi

GOT=$(printf '%s\n' ${AGL11} ${MADS} ${CTRL} | sort | tr '\n' ' ' | sed 's/ *$//')
WANT=$(printf '%s\n' ${EXPECT_AGL11} ${EXPECT_MADS} ${EXPECT_CTRL} | sort | tr '\n' ' ' | sed 's/ *$//')
if [ "${GOT}" != "${WANT}" ]; then
  echo "ERROR: resolved genes '${GOT}' differ from the expected values '${WANT}'" >&2
  echo "If the annotation was updated, adjust GENE_AGL11/GENE_MADS/GENE_CTRL in config/haplotypes.sh." >&2
  exit 1
fi
echo "Target genes ${HAP}: ${GOT}"

ALL_GENES="${AGL11} ${MADS} ${CTRL}"

# --- 2.-4. Gene spans, cross-check, flanks, clipping ------------------------
TMP_BED=$(mktemp); TMP_TSV=$(mktemp)
# Temporary names of the three FINAL results; "$$" (PID) keeps two
# concurrent runs for the same haplotype from colliding.
TARGETS_TMP="${TARGETS_BED}.tmp.$$"
GENES_TMP="${GENES_TSV}.tmp.$$"
EXONS_TMP="${EXONS_BED}.tmp.$$"
# Clean up on error as well: nothing unvalidated is ever left at a final
# name, the mv's below happen only AFTER all checks.
trap 'rm -f "${TMP_BED}" "${TMP_TSV}" "${TARGETS_TMP}" "${GENES_TMP}" "${EXONS_TMP}"' EXIT

for G in ${ALL_GENES}; do
  # Aggregation over all transcripts. index($9, g".")==1 requires the
  # transcript ID to start with "<gene>."; so g1446 does not match g14460.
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
    echo "ERROR: gene line (${GLINE}) differs for ${G} from the transcript aggregation (${CONTIG} ${START} ${END} ${STRAND})" >&2
    exit 1
  fi

  CLEN=$(awk -F'\t' -v c="${CONTIG}" '$1==c { print $2; exit }' "${FAI}")
  if [ -z "${CLEN}" ]; then
    echo "ERROR: contig ${CONTIG} not in the .fai" >&2; exit 1
  fi

  # GTF is 1-based and inclusive, BED 0-based and half-open.
  BSTART=$(( START - 1 - PAD ))
  if [ "${BSTART}" -lt 0 ]; then BSTART=0; fi
  BEND=$(( END + PAD ))
  if [ "${BEND}" -gt "${CLEN}" ]; then BEND=${CLEN}; fi

  printf '%s\t%d\t%d\t%s\n' "${CONTIG}" "${BSTART}" "${BEND}" "${G}" >> "${TMP_BED}"

  # Product description from column 5 of the same DEG table.
  PROD=$(awk -F'\t' -v g="${G}" '
    NR>1 { id=$1; gsub(/"/, "", id)
           if (id==g) { d=$5; gsub(/"/, "", d); print d; exit } }' "${DEG_TABLE}")
  if [ -z "${PROD}" ]; then PROD="(no description)"; fi

  # Fix the role here once instead of guessing it later from the free-text
  # product description.
  if [ "${G}" = "${CTRL}" ]; then ROLE=control; else ROLE=candidate; fi

  printf '%s\t%s\t%d\t%d\t%s\t%d\t%s\t%s\n' \
    "${G}" "${CONTIG}" "${START}" "${END}" "${STRAND}" "$(( END - START + 1 ))" "${ROLE}" "${PROD}" >> "${TMP_TSV}"
done

sort -k1,1 -k2,2n "${TMP_BED}" > "${TARGETS_TMP}"

# --- Overlap check ------------------------------------------------------------
# If two regions overlapped, a read would count for two genes and the
# per-gene evaluation would no longer be unambiguous.
OVL=$(awk -F'\t' '{ if ($1==pc && $2 < pe) printf "%s / %s\n", pl, $0; pc=$1; pe=$3; pl=$0 }' "${TARGETS_TMP}")
if [ -n "${OVL}" ]; then
  echo "ERROR: target regions overlap at PAD=${PAD}:" >&2
  echo "${OVL}" >&2
  echo "Either reduce PAD or adapt the per-gene evaluation." >&2
  exit 1
fi

{ printf 'gene\tcontig\tstart\tend\tstrand\tspan\trole\tproduct\n'; sort -k1,1 "${TMP_TSV}"; } > "${GENES_TMP}"

# --- 5. Exon ranges -------------------------------------------------------------
# Exon lines carry 'transcript_id "g1446.t1"; gene_id "g1446";' in column 9.
# Solved without the gawk extension match(str, re, arr).
awk -F'\t' -v OFS='\t' -v genes="${ALL_GENES}" '
  BEGIN { n=split(genes, G, " "); for (i=1; i<=n; i++) want[G[i]]=1 }
  $3=="exon" {
    tx=$9
    sub(/^.*transcript_id "/, "", tx)
    sub(/".*$/, "", tx)
    g=tx; sub(/\..*$/, "", g)
    if (g in want) print $1, $4-1, $5, tx
  }' "${SRC_GTF}" | sort -k1,1 -k2,2n -u > "${EXONS_TMP}"

# --- Result checks (on the temporary files, BEFORE the final mv's) -------------
if [ ! -s "${TARGETS_TMP}" ]; then
  echo "ERROR: ${TARGETS_TMP} is empty" >&2; exit 1
fi
if [ ! -s "${GENES_TMP}" ]; then
  echo "ERROR: ${GENES_TMP} is empty" >&2; exit 1
fi
if [ ! -s "${EXONS_TMP}" ]; then
  echo "ERROR: ${EXONS_TMP} is empty" >&2; exit 1
fi

# --- All checks passed: rename atomically to the final names -------------------
mv -f "${TARGETS_TMP}" "${TARGETS_BED}"
mv -f "${GENES_TMP}" "${GENES_TSV}"
mv -f "${EXONS_TMP}" "${EXONS_BED}"

echo "targets.bed: $(wc -l < "${TARGETS_BED}") regions, $(awk -F'\t' '{s+=$3-$2} END{print s}' "${TARGETS_BED}") bp"
echo "exons.bed:   $(wc -l < "${EXONS_BED}") exons from $(cut -f4 "${EXONS_BED}" | sort -u | wc -l) transcripts"
echo "Target size per gene:"
awk -F'\t' '{ printf "  %-8s %12d bp\n", $4, $3-$2 }' "${TARGETS_BED}"
