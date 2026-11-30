#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Re-derive the haplotype-specific genes of ONE haplotype from the
#          liftoff results and check that they are identical to the list
#          stored in the repository (data/<hap>_unique_genes.txt).
#          A gene is haplotype-specific if liftoff could not map it to ANY
#          of the three other haplotype assemblies.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          ${CORE_GENES_DIR}/<x>_annotation_list_genes.renamed.txt
#          ${CORE_GENES_DIR}/<x>_vs_<y>.0.5/<x>_vs_<y>_mapped.genes.list.txt
#            for the three other haplotypes <y>
# Output:  <PROJECT_DATA>/<hap>/01_unique_genes/
#            <hap>_unique_genes.txt   one gene ID per line (g<N>), sorted
#            <hap>_unique_genes_counts.tsv
# Steps:   1. read 00_config.sh
#          2. all genes of the haplotype minus the union of the genes mapped
#             to the three other assemblies (exact match of whole lines)
#          3. rename gene_<N> -> g<N> (IDs of the GTF and the GO annotation)
#          4. compare with data/<hap>_unique_genes.txt; abort on a difference
# Note:    The comparison is on whole IDs (comm). A substring match (e.g.
#          "grep -f" without -w) would also select g1520-g1529 for g152.
# Tools:   sort, comm, sed
# Modules: none
# Usage:   bash scripts/unique_genes.sh fh1
# ---------------------------------------------------------------------------
set -euo pipefail
export LC_ALL=C

HAP="${1:-}"
if [ -z "${HAP}" ]; then echo "Usage: unique_genes.sh <hap>" >&2; exit 1; fi
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # pipeline directory
source "${SCRIPTDIR}/00_config.sh" "${HAP}"

ALL_TXT="${CORE_GENES_DIR}/${LIFTOFF_ID}_annotation_list_genes.renamed.txt"
[ -s "${ALL_TXT}" ] || { echo "ERROR: gene list missing: ${ALL_TXT}" >&2; exit 1; }

MAPPED=()
for Y in ${LIFTOFF_ALL_IDS}; do
  [ "${Y}" = "${LIFTOFF_ID}" ] && continue
  F="${CORE_GENES_DIR}/${LIFTOFF_ID}_vs_${Y}.${LIFTOFF_RUN_SUFFIX}/${LIFTOFF_ID}_vs_${Y}_mapped.genes.list.txt"
  [ -s "${F}" ] || { echo "ERROR: liftoff gene list missing: ${F}" >&2; exit 1; }
  MAPPED+=("${F}")
done
[ "${#MAPPED[@]}" -eq 3 ] || { echo "ERROR: expected 3 liftoff comparisons, found ${#MAPPED[@]}" >&2; exit 1; }

mkdir -p "${UNIQUE_DIR}"
TMP="$(mktemp -d)"; trap 'rm -rf "${TMP}"' EXIT

sort -u "${ALL_TXT}" > "${TMP}/all"
sort -u "${MAPPED[@]}" > "${TMP}/mapped"

# Every mapped gene must be a gene of this haplotype; otherwise the lists do
# not belong together.
N_FOREIGN=$(comm -13 "${TMP}/all" "${TMP}/mapped" | wc -l)
[ "${N_FOREIGN}" -eq 0 ] || { echo "ERROR: ${N_FOREIGN} mapped gene IDs are not in ${ALL_TXT}" >&2; exit 1; }

OUT_TXT="${UNIQUE_DIR}/${HAP}_unique_genes.txt"
comm -23 "${TMP}/all" "${TMP}/mapped" | sed 's/^gene_/g/' | sort -V > "${OUT_TXT}"

N_ALL=$(wc -l < "${TMP}/all"); N_MAPPED=$(wc -l < "${TMP}/mapped"); N_UNIQUE=$(wc -l < "${OUT_TXT}")
{
  printf 'haplotype\tn_genes\tn_mapped_to_any_other\tn_unique\n'
  printf '%s\t%s\t%s\t%s\n' "${HAP}" "${N_ALL}" "${N_MAPPED}" "${N_UNIQUE}"
} > "${UNIQUE_DIR}/${HAP}_unique_genes_counts.tsv"

if ! cmp -s "${OUT_TXT}" "${UNIQUE_GENES_TXT}"; then
  echo "ERROR: re-derived list ${OUT_TXT} differs from $(go_repo_rel "${UNIQUE_GENES_TXT}")" >&2
  exit 1
fi
echo "[${HAP}] ${N_UNIQUE} haplotype-specific genes of ${N_ALL}; identical to $(go_repo_rel "${UNIQUE_GENES_TXT}")"
