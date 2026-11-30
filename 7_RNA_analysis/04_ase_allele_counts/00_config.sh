#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the ASE allele-count pipeline (allele-
#          specific read counts at the target genes) for ONE haplotype.
#          Sourced by every worker and wrapper of this pipeline and by the
#          downstream configuration 05_allele_fraction/00_config.sh.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  shell variables only (no files)
# Steps:   1. read config/haplotypes.sh (reference files, gene IDs, paths)
#          2. read the DNA-seq configuration, keep the needed values as DNA_*
#          3. read the RNA-seq configuration, keep the needed values as RNA_*
#          4. set the own paths, parameters and modules LAST, because both
#             upstream configurations set variables of the same name
#             (PROJECT_HOME, PROJECT_DATA, OUT_BASE, REF, TARGETS_BED, ...)
#             that have to be overwritten here
# Tools:   none
# Modules: none (module names are only defined)
# Usage:   source 00_config.sh fh1
# ---------------------------------------------------------------------------
HAP="${1:-}"
ASE_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${ASE_HOME}/../config/haplotypes.sh" "${HAP}" || { return 1 2>/dev/null || exit 1; }
DNA_CFG="${TAXPUB_ROOT}/02_dnaseq_variant_calling/00_config.sh"
RNA_CFG="${TAXPUB_ROOT}/03_rnaseq_bam_processing/00_config.sh"
for C in "${DNA_CFG}" "${RNA_CFG}"; do
  if [ ! -r "${C}" ]; then
    echo "ERROR: upstream configuration missing: ${C}" >&2
    return 1 2>/dev/null || exit 1
  fi
done

# --- 1. DNA-seq configuration (read only) -----------------------------------
# "source file arg" sets $1 inside the file; an unknown haplotype makes the
# upstream configuration return 1, which is passed on.
source "${DNA_CFG}" "${HAP}" || { return 1 2>/dev/null || exit 1; }
DNA_SNPS_VCF="${FILTVCF_DIR}/${HAP}_snps.vcf.gz"
DNA_ANNO_TSV="${GENEVCF_DIR}/${HAP}_variant_annotation.tsv"
DNA_BAM_AVAILABLE="${BAM_AVAILABLE}"
DNA_EXPECT_AGL11="${EXPECT_AGL11}"; DNA_EXPECT_MADS="${EXPECT_MADS}"; DNA_EXPECT_CTRL="${EXPECT_CTRL}"

# --- 2. RNA-seq configuration (read only) -----------------------------------
source "${RNA_CFG}" "${HAP}" || { return 1 2>/dev/null || exit 1; }
RNA_REF="${REF}"
RNA_BAM_DIR="${SPLITN_DIR}"          # duplicate-marked, SplitNCigarReads BAMs per sample
RNA_TARGETS_BED="${TARGETS_BED}"     # gene locus +- RNA-seq PAD, 0-based half-open, column 4 = gene
RNA_EXONS_BED="${EXONS_BED}"         # column 4 = transcript (<gene>.t<n>)
RNA_GENES_TSV="${GENES_TSV}"         # gene contig start end strand span product, 1-based
RNA_GTF="${SRC_GTF}"

# --- 3. This pipeline --------------------------------------------------------
PROJECT_HOME="${ASE_HOME}"
PROJECT_DATA="${RESULTS_ROOT}/04_ase_allele_counts"
DATA_DIR=${PROJECT_HOME}/data
INDIVIDUALS_TSV=${DATA_DIR}/individuals.tsv
OUT_BASE=${PROJECT_DATA}/${HAP}
SITES_DIR=${OUT_BASE}/01_sites
COUNTS_DIR=${OUT_BASE}/02_counts
DNA_PENDING_MARKER=${SITES_DIR}/DNA_PENDING

# DNA side per haplotype. The DNA-seq results exist for all four haplotypes.
# With DNA_AVAILABLE=no, step 01 writes the marker DNA_PENDING instead of the
# site lists and step 02 stops with exit 0 (generic switch for a haplotype
# without DNA data).
case "${HAP}" in
  fh1|fh2|mh1|mh2) DNA_AVAILABLE=yes ;;
esac

# Target genes as defined in the DNA-seq configuration.
GENE_AGL11="${DNA_EXPECT_AGL11}"
GENE_MADS="${DNA_EXPECT_MADS}"
GENE_CTRL="${DNA_EXPECT_CTRL}"

# Step 01: site criteria
EXPECT_N_IND=10
SITE_MIN_GQ=20      # genotype quality: 1 % error probability; a false
                    # heterozygote in the DNA would look like MAE in the RNA
SITE_MIN_DP=8       # DNA depth; the bottleneck at ~13x coverage
SITE_MIN_AD=2       # reads per allele in the DNA
SITE_AB_MIN=0.3     # DNA allele balance; 0.25/0.33 point to paralog divergence
SITE_AB_MAX=0.7
NESTED_PAD=1000     # window around nested gene models (stratum nested_gene)

# Step 02: RNA read counting
RNA_MIN_MQ=20       # STAR: 255 unique, 0-3 multi-mapped -> 20 means unique
RNA_MIN_BQ=20
RNA_MAX_DEPTH=10000

# Modules, identical to the upstream pipelines
MOD_BCFTOOLS=bcftools/1.22
MOD_SAMTOOLS=samtools/1.22.1
