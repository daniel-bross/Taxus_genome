#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Maps the paired-end RNA-seq reads of one sample (all lanes and
#          flowcells together, one read group per lane) to one haplotype
#          assembly with STAR (two-pass mode) and counts reads per gene.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#          $2 = run (run1 | run2)
#          $3 = sample index (line number in the lists of metadata/rna_<run>/)
#          metadata/rna_<run>/{fastq_R1,fastq_R2,readgroups,output_names}.txt
#          ${FASTQ_ROOT}/<run>/*.fastq.gz      (00_prepare_fastq.sh)
#          ${EXPR_RESULTS}/star_index/<hap>/   (01_star_index.cmd)
# Output:  ${MAPPING_ROOT}/<HapDir>/<run>/01_mapping/<sample>/<sample>_*
#            _Aligned.sortedByCoord.out.bam (+ .csi index)
#            _ReadsPerGene.out.tab  (STAR GeneCounts; input of DESeq2)
#            _Log.final.out, _Log.out, _Log.progress.out, _SJ.out.tab,
#            _STARgenome/, _STARpass1/
# Steps:   1. read the FASTQ files, read groups and sample name of the sample
#          2. STAR mapping: --alignIntronMax/--alignMatesGapMax 600000 (the
#             longest annotated intron is 386,452 bp, see data/intron_stats.tsv),
#             two-pass mode, coordinate-sorted BAM, --quantMode GeneCounts
#          3. CSI index of the BAM (contigs longer than 512 Mbp)
# Tools:   STAR 2.7.11a, samtools 1.22.1
# Modules: STAR/2.7.11a, samtools/1.22.1
# Usage:   sbatch --array=1-23 02_star_mapping.cmd fh1 run1
# ---------------------------------------------------------------------------

source "$(dirname "${BASH_SOURCE[0]}")/../00_config.sh" "$1" "$2" || exit 1

module purge
module load ${MOD_STAR}
module load ${MOD_SAMTOOLS}

ID=$3
METADIR=${RUN_META_DIR}
INPUTDIR=${FASTQ_DIR}
REF=${STAR_INDEX_DIR}
OUTPUTDIR=${MAPPING_DIR}
TMP=${OUTPUTDIR}tmp

if [ ! -d ${INPUTDIR} ]; then
  echo "ERROR: directory ${INPUTDIR} does not exist" >&2
  exit 1
fi

mkdir -p ${OUTPUTDIR}

THREADS=${STAR_THREADS}

# The FASTQ lists hold file names only; prefix every comma-separated name
# with the FASTQ directory.
add_fastq_dir() {
  sed -n "${ID}p" "$1" | awk -v d="${INPUTDIR}" -F',' '{ s = d $1; for (i = 2; i <= NF; i++) s = s "," d $i; print s }'
}

INPUT_R1=$(add_fastq_dir ${METADIR}fastq_R1.txt)
INPUT_R2=$(add_fastq_dir ${METADIR}fastq_R2.txt)
READGROUPS=$(sed -n "${ID}p" ${METADIR}readgroups.txt)
OUTPUT=$(sed -n "${ID}p" ${METADIR}output_names.txt)

if [ -z "${OUTPUT}" ]; then
  echo "ERROR: no sample in line ${ID} of ${METADIR}output_names.txt" >&2
  exit 1
fi

lscpu
printf "\n"
date
printf "\n"

echo "processing ${OUTPUT}"

# ${READGROUPS} is intentionally unquoted: STAR expects the read group fields
# and the " , " separators between read groups as separate arguments.
time STAR --genomeDir ${REF} --readFilesIn ${INPUT_R1} ${INPUT_R2} --readFilesCommand zcat --alignIntronMax 600000 --alignMatesGapMax 600000 --outFileNamePrefix ${OUTPUTDIR}${OUTPUT}/${OUTPUT}_ --outSAMtype BAM SortedByCoordinate --outSAMattrRGline ${READGROUPS} --outSAMstrandField intronMotif --twopassMode Basic --quantMode GeneCounts --outTmpDir ${TMP}_${OUTPUT} --runThreadN ${THREADS}; rm -r ${TMP}_${OUTPUT}; samtools index -c ${OUTPUTDIR}${OUTPUT}/${OUTPUT}_Aligned.sortedByCoord.out.bam

printf "\n"
date

module purge
