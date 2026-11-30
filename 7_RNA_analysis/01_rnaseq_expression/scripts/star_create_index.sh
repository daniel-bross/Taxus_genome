#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Builds the STAR genome index of one haplotype assembly, including
#          the splice junctions of the gene models (GTF).
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          ${REF_FASTA_SRC}  genome FASTA       (config/haplotypes.sh)
#          ${GTF_SRC}        gene models (GTF)  (config/haplotypes.sh)
# Output:  ${EXPR_RESULTS}/star_index/<hap>/   STAR genome index (+ Log.out)
# Steps:   STAR --runMode genomeGenerate (--sjdbOverhang 150,
#          --genomeSAindexNbases 13)
# Tools:   STAR 2.7.11a
# Modules: STAR/2.7.11a
# Usage:   sbatch 01_star_index.cmd fh1   (needs ~330 GB RAM)
# ---------------------------------------------------------------------------

source "$(dirname "${BASH_SOURCE[0]}")/../00_config.sh" "$1" || exit 1

module purge
module load ${MOD_STAR}

REF=${REF_FASTA_SRC}
ANNO_FILE=${GTF_SRC}
OUTPUTDIR=${STAR_INDEX_DIR}
# Must not exist before the run (STAR creates and removes it).
TMP=${STAR_INDEX_TMP}

if [ ! -f "${REF}" ] || [ ! -f "${ANNO_FILE}" ]; then
  echo "ERROR: reference ${REF} or annotation ${ANNO_FILE} does not exist" >&2
  exit 1
fi

mkdir -p ${OUTPUTDIR}
# STAR writes Log.out into the working directory; keep it with the index.
cd ${OUTPUTDIR}

THREADS=${STAR_THREADS}

lscpu
printf "\n"
date
printf "\n"

time STAR --runMode genomeGenerate --genomeDir ${OUTPUTDIR} --genomeFastaFiles ${REF} --sjdbGTFfile ${ANNO_FILE} --sjdbOverhang ${READLENGTH} --genomeSAindexNbases 13 --outTmpDir ${TMP} --runThreadN ${THREADS}

printf "\n"
date

module purge
