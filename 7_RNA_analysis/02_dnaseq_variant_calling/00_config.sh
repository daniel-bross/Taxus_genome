#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the targeted DNA-seq variant calling for
#          AGL11, the two MADS-box transcription factor 23 paralogs and an
#          alpha-1,2-mannosyltransferase as negative control.
#          Downstream pipelines source this file as well
#          (04_ase_allele_counts, 06_figure) and read some of its variables;
#          see the comments marked "read downstream".
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  shell variables only, no files
# Modules: none (variable definitions only)
# Usage:   source 00_config.sh fh1
# ---------------------------------------------------------------------------

HAP="${1:-}"

# PROJECT_HOME is derived from the location of this file (not hard-coded).
PROJECT_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# Haplotype-specific reference files, gene IDs and DNA BAM directory
# (also sources config/paths.sh).
source "${PROJECT_HOME}/../config/haplotypes.sh" "${HAP}" \
  || { echo "Usage: source 00_config.sh <fh1|fh2|mh1|mh2>" >&2; return 1 2>/dev/null || exit 1; }

PROJECT_DATA=${RESULTS_ROOT}/02_dnaseq_variant_calling   # read downstream

# EXPECT_* are the expected values of the sanity checks in
# prepare_reference.sh (EXPECT_N_CONTIGS = number of contigs in the .fai)
# and target_regions.sh (gene IDs resolved from the DEG table).
#
# BAM_AVAILABLE is a generic guard: every BAM-dependent worker aborts with an
# explanatory message instead of failing on missing input files if it is not
# "yes" for a haplotype (read downstream).
case "${HAP}" in
  fh1) EXPECT_N_CONTIGS=408; BAM_AVAILABLE=yes ;;
  fh2) EXPECT_N_CONTIGS=266; BAM_AVAILABLE=yes ;;
  mh1) EXPECT_N_CONTIGS=100; BAM_AVAILABLE=yes ;;
  mh2) EXPECT_N_CONTIGS=87;  BAM_AVAILABLE=yes ;;
esac
EXPECT_AGL11="${GENE_AGL11}"   # read downstream
EXPECT_MADS="${GENE_MADS}"     # read downstream
EXPECT_CTRL="${GENE_CTRL}"     # read downstream

# --- Sources (read only) ----------------------------------------------------
SRC_FASTA=${REF_FASTA_SRC}
SRC_GTF=${GTF_SRC}             # read downstream
# Duplicate-marked whole-genome BAMs <lib>_MKDUP.bam (+ .csi). The mh1 BAMs
# were delivered separately from the other three haplotypes and were
# duplicate-marked with a different MarkDuplicates version (see
# scripts/subset_bams.sh and README.md).
BAM_SRC_DIR=${DNA_BAM_SRC_DIR} # read downstream
# Single gene source of the pipeline: the unfiltered DEG table of the
# expression analysis (pipeline 01, run1), about 21,000 genes. It also
# contains the negative control, which by definition is missing from the
# filtered DEG lists.
DEG_TABLE=${EXPR_RESULTS}/${HAP_DIR}/run1/03_deseq2/TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv

# --- Outputs ----------------------------------------------------------------
DATA_DIR=${PROJECT_HOME}/data
OUT_BASE=${PROJECT_DATA}/${HAP}
REF_DIR=${OUT_BASE}/01_ref
REF=${REF_DIR}/${HAP}.fa                 # read downstream
SUBSET_DIR=${OUT_BASE}/03_subset
RAWVCF_DIR=${OUT_BASE}/05_raw_vcf
FILTVCF_DIR=${OUT_BASE}/06_filtered_vcf  # read downstream
GENEVCF_DIR=${OUT_BASE}/07_per_gene_vcf  # read downstream
SAMPLES_TSV=${DATA_DIR}/samples.tsv      # read downstream
TARGETS_BED=${DATA_DIR}/${HAP}_targets.bed
EXONS_BED=${DATA_DIR}/${HAP}_exons.bed   # read downstream
GENES_TSV=${DATA_DIR}/${HAP}_genes.tsv   # read downstream
BAM_LIST=${DATA_DIR}/${HAP}_bam_list.txt

# --- Parameters -------------------------------------------------------------
# Derived from the measured data (about 13x effective coverage), not taken
# over from the RNA-seq pipeline. All read downstream (06_figure calls the
# pyrophosphatase locus with exactly these values).
PAD=10000           # flank per side around the gene locus, in bp
MIN_MQ=20           # mpileup -q: minimum mapping quality. Much stricter than
                    # for RNA-seq (5): Taxus is highly repetitive, and
                    # collapsed paralogs produce false heterozygosity -- the
                    # confounder that would overturn a hemizygosity call.
MIN_BQ=20           # mpileup -Q: minimum base quality
MAX_DEPTH=1000      # mpileup -d and -L. Ample at 13x; also caps collapsed
                    # repeats.
MIN_QUAL=20         # minimum QUAL of a variant

# A variant is flagged as paralog-suspect if ALL three conditions hold:
# enough called individuals, practically only heterozygotes, and clearly
# elevated read depth. None of them is informative on its own -- a highly
# polymorphic locus can carry many heterozygotes, and single positions can be
# covered more deeply by chance. Together they are the signature of two gene
# copies collapsed onto one reference locus (applied in step 07).
PARALOG_MIN_HET_FRAC=0.9     # fraction of heterozygotes among called genotypes
PARALOG_DP_FACTOR=1.5        # multiple of the median depth of the haplotype
PARALOG_MIN_CALLED_FRAC=0.8  # minimum fraction of called individuals among
                             # ALL individuals (not only the called ones):
                             # setGT can leave uniformly heterozygous sites
                             # with few remaining genotypes when exactly the
                             # homozygous low-depth calls fall below MIN_DP.

# Genotypes with fewer reads are set to ./. DELIBERATELY NOT HIGHER: a
# hemizygous locus carries half the coverage, i.e. about 6.5x instead of 13x.
# A threshold of 8 or 10 would systematically remove exactly the regions of
# interest.
MIN_DP=5

# Maximum fraction of missing genotypes per variant. 1.0 means that only
# sites without ANY called genotype are removed. Deliberately not a hard
# filter, for the same reason as MIN_DP.
MAX_FMISSING=1.0

THREADS=4           # samtools view -@ and bcftools --threads

# --- Modules ----------------------------------------------------------------
MOD_SAMTOOLS=samtools/1.22.1
MOD_BCFTOOLS=bcftools/1.22
MOD_HTSLIB=htslib/1.22.1
MOD_R=R/4.5.0       # not used by this pipeline; kept because downstream
                    # configurations source this file
