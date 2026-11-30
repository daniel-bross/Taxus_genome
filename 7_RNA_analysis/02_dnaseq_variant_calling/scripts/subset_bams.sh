#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Reduces the large duplicate-marked whole-genome BAMs (85-105 GB)
#          to the target loci and sets SM to the individual ID.
# Author:  Malte Mader
# Input:   $1 = haplotype, $2 = row index in samples.tsv (optional; without
#          it all individuals are processed one after the other)
#          ${BAM_SRC_DIR}/<lib>_MKDUP.bam (+ .csi), data/samples.tsv,
#          data/<hap>_targets.bed
# Output:  ${SUBSET_DIR}/<individual>.bam + .bam.csi
# Steps:   1. read the row from samples.tsv
#          2. extract the reads of the target regions (multi-region iterator
#             over the CSI index -- a full pass over a 90 GB BAM would be a
#             hundred times more expensive)
#          3. rewrite the header: SM -> individual ID
#          4. cross-check DS and SM of the header against samples.tsv
#          5. rename atomically, then index with samtools index -c (CSI)
# Source BAMs: bwa-mem2 2.2.1 alignments against the respective haplotype
#          assembly, duplicate-marked with Picard/GATK MarkDuplicates. The
#          mh1 BAMs were delivered separately from those of fh1, fh2 and mh2
#          and were duplicate-marked with MarkDuplicates 3.4.0, the other
#          three with 3.1.0 (@PG lines of the source BAMs; aligner and
#          samtools versions are identical). bcftools mpileup excludes
#          DUP-flagged reads by default, so duplicate marking affects which
#          reads enter variant calling. The difference applies equally to
#          all ten mh1 individuals.
# Tools:   samtools
# Modules: samtools/1.22.1
# Usage:   scripts/subset_bams.sh fh1 3
#          scripts/subset_bams.sh fh1        (all individuals)
# ---------------------------------------------------------------------------
set -euo pipefail

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPTDIR}/00_config.sh" "${1:-}" || exit 1
IDX="${2:-}"

if [ "${BAM_AVAILABLE}" != "yes" ]; then
  echo "ERROR: BAM_AVAILABLE=${BAM_AVAILABLE} for ${HAP} -- no source BAMs configured." >&2
  echo "Expected source according to 00_config.sh: ${BAM_SRC_DIR}" >&2
  echo "If the BAMs are available, set DNA_BAM_SRC_DIR (config/paths.sh) and BAM_AVAILABLE (00_config.sh)." >&2
  exit 1
fi

module purge
module load "${MOD_SAMTOOLS}"

for F in "${SAMPLES_TSV}" "${TARGETS_BED}" "${REF}.fai"; do
  if [ ! -r "${F}" ]; then echo "ERROR: not readable: ${F}" >&2; exit 1; fi
done

mkdir -p "${SUBSET_DIR}"

# In the fh1 source BAMs the @RG lines are separated by single spaces instead
# of tabs from the CN tag onwards (consistent over all 10 libraries); fh2,
# mh1 and mh2 are tab-separated. With a strict awk -F'\t', DS: and SM: would
# end up inside the CN field for fh1 and not be found by /^SM:/ or /^DS:/ --
# the cross-check would run empty instead of failing, and the SM rewrite
# would silently keep the old sequencing ID.
#
# Remedy: runs of spaces/tabs INSIDE @RG lines are normalised to exactly one
# tab before any field splitting. All other lines, in particular @PG with its
# space-containing CL: field, are left untouched. On @RG lines that are
# already tab-separated the normalisation is a no-op.
norm_rg() {
  awk -F'\t' -v OFS='\t' '/^@RG/{gsub(/[ \t]+/, "\t")} {print}'
}

N_TOTAL=$(tail -n +2 "${SAMPLES_TSV}" | grep -c . || true)
if [ -n "${IDX}" ]; then
  if [ "${IDX}" -lt 1 ] || [ "${IDX}" -gt "${N_TOTAL}" ]; then
    echo "ERROR: index ${IDX} outside 1..${N_TOTAL}" >&2; exit 1
  fi
  RANGE="${IDX}"
else
  RANGE=$(seq 1 "${N_TOTAL}")
fi

for I in ${RANGE}; do
  LINE=$(tail -n +2 "${SAMPLES_TSV}" | sed -n "${I}p")
  IND=$(printf '%s' "${LINE}" | cut -f1)
  LIB=$(printf '%s' "${LINE}" | cut -f2)
  EXPSM=$(printf '%s' "${LINE}" | cut -f4)

  SRC="${BAM_SRC_DIR}/${LIB}_MKDUP.bam"
  if [ ! -r "${SRC}" ]; then echo "ERROR: source BAM not readable: ${SRC}" >&2; exit 1; fi
  if [ ! -r "${SRC}.csi" ]; then
    echo "ERROR: CSI index missing: ${SRC}.csi -- without it, subsetting would" >&2
    echo "be a full pass over 90 GB instead of an index lookup." >&2
    exit 1
  fi

  OUT="${SUBSET_DIR}/${IND}.bam"
  TMP_BAM="${OUT}.tmp.$$"
  TMP_HDR="${OUT}.hdr.$$"
  RAW_BAM="${OUT}.raw.$$"
  trap 'rm -f "${TMP_BAM}" "${TMP_HDR}" "${RAW_BAM}"' EXIT

  # --- 2. Extract -------------------------------------------------------------
  # -M uses the multi-region iterator over the CSI index. Without -M,
  # samtools reads the file linearly.
  samtools view -@ "${THREADS}" -b -M -L "${TARGETS_BED}" -o "${RAW_BAM}" "${SRC}"

  # --- 3./4. Rewrite and cross-check the header -------------------------------
  # DS is the BAM's own statement of which individual it comes from.
  DS=$(samtools view -H "${RAW_BAM}" | norm_rg | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i ~ /^DS:/) print substr($i,4)}' | sort -u)
  SM_OLD=$(samtools view -H "${RAW_BAM}" | norm_rg | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i ~ /^SM:/) print substr($i,4)}' | sort -u)
  NDS=$(printf '%s\n' "${DS}" | grep -c . || true)
  if [ "${NDS}" -ne 1 ]; then
    echo "ERROR: ${LIB}: ${NDS} different DS values in the header, 1 expected" >&2; exit 1
  fi
  if [ "${DS}" != "${IND}" ]; then
    echo "ERROR: ${LIB}: DS in the BAM header is '${DS}', samples.tsv says '${IND}'." >&2
    echo "One of the two sources is wrong. Do not continue -- the genotypes" >&2
    echo "would be assigned to the wrong individual and possibly the wrong sex." >&2
    exit 1
  fi
  if [ "${SM_OLD}" != "${EXPSM}" ]; then
    echo "ERROR: ${LIB}: SM in the BAM is '${SM_OLD}', samples.tsv expects '${EXPSM}'" >&2
    exit 1
  fi

  # -F'\t' is mandatory here: with the default awk separator, @PG lines would
  # be split at their SPACES and rejoined with tabs -- silently corrupting
  # the header. norm_rg normalises only @RG lines.
  samtools view -H "${RAW_BAM}" \
    | norm_rg \
    | awk -F'\t' -v OFS='\t' -v sm="${IND}" '
        /^@RG/ { for (i=1; i<=NF; i++) if ($i ~ /^SM:/) $i = "SM:" sm }
        { print }' > "${TMP_HDR}"
  samtools reheader "${TMP_HDR}" "${RAW_BAM}" > "${TMP_BAM}"

  # --- Checks BEFORE the final mv ---------------------------------------------
  N_RAW=$(samtools view -c "${RAW_BAM}")
  N_NEW=$(samtools view -c "${TMP_BAM}")
  if [ "${N_NEW}" -ne "${N_RAW}" ]; then
    echo "ERROR: ${IND}: read count after reheader ${N_NEW}, before ${N_RAW}" >&2; exit 1
  fi
  if [ "${N_NEW}" -lt 1 ]; then
    echo "ERROR: ${IND}: no reads in the target regions" >&2; exit 1
  fi
  SM_NEW=$(samtools view -H "${TMP_BAM}" | awk -F'\t' '/^@RG/{for(i=1;i<=NF;i++) if($i ~ /^SM:/) print substr($i,4)}' | sort -u)
  if [ "${SM_NEW}" != "${IND}" ]; then
    echo "ERROR: ${IND}: SM after reheader '${SM_NEW}'" >&2; exit 1
  fi

  mv -f "${TMP_BAM}" "${OUT}"
  rm -f "${RAW_BAM}" "${TMP_HDR}"

  # CSI only: contigs of these assemblies reach 1.05 Gbp, a BAI can only
  # address up to 2^29 = 536,870,912 bp (AGL11 lies beyond that).
  samtools index -c "${OUT}"

  echo "${IND} (${LIB}): ${N_NEW} reads -> ${OUT}"
done
