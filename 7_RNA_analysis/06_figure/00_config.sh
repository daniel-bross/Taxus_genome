#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the per-haplotype publication figure
#          (volcano plots June/July, read counts, ALT allele fractions of
#          exonic SNPs), of the per-individual figures (step 06) and of the
#          side pipeline that calls pyrophosphatase 4.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  none (variable definitions only, read with "source")
# Steps:   1. Read the DNA-seq configuration (02_dnaseq_variant_calling) and
#             save its calling parameters under the prefix DNA_*. The RNA-seq
#             configuration later overwrites variables with the same name
#             (PAD, MIN_MQ, MIN_DP, REF, ...), hence the copy BEFORE the next
#             source.
#          2. Read the RNA-seq configuration (03_rnaseq_bam_processing) and
#             save its parameters (RNA_*).
#          3. Read the configuration of the allele-fraction pipeline
#             (05_allele_fraction). It reads the ASE configuration
#             (04_ase_allele_counts) and through it the DNA and RNA
#             configurations again; the copies saved in 1./2. are not
#             affected.
#          4. Set the paths and parameters of this pipeline.
#          All filter and calling parameters are taken from the source
#          pipelines and are NOT set here: pyrophosphatase 4 is processed
#          exactly like the four genes analysed there.
# Modules: none (variable definitions only)
# Usage:   source 06_figure/00_config.sh fh1
# ---------------------------------------------------------------------------

HAP="${1:-}"
PUB_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PUB_REPO_ROOT="$(cd "${PUB_HOME}/.." && pwd)"
source "${PUB_REPO_ROOT}/config/haplotypes.sh" "${HAP}" || { return 1 2>/dev/null || exit 1; }

# --- 1. DNA-seq side --------------------------------------------------------
source "${PUB_REPO_ROOT}/02_dnaseq_variant_calling/00_config.sh" "${HAP}" \
  || { return 1 2>/dev/null || exit 1; }
DNA_BAM_SRC_DIR="${BAM_SRC_DIR}"
DNA_BAM_AVAILABLE="${BAM_AVAILABLE}"
DNA_REF="${REF}"
DNA_SAMPLES_TSV="${SAMPLES_TSV}"
DNA_PAD="${PAD}"
DNA_MIN_MQ="${MIN_MQ}"
DNA_MIN_BQ="${MIN_BQ}"
DNA_MAX_DEPTH="${MAX_DEPTH}"
DNA_MIN_QUAL="${MIN_QUAL}"
DNA_MIN_DP="${MIN_DP}"
DNA_MAX_FMISSING="${MAX_FMISSING}"
DNA_THREADS="${THREADS}"
# Reference for the median depth of the paralogy criterion: the filtered VCF
# of the DNA-seq pipeline over its four target regions. Pyrophosphatase 4 is
# tested against the SAME median as the other genes; otherwise "1.5 x median
# depth" would mean something different for each gene.
DNA_FILTERED_ALL_VCF="${FILTVCF_DIR}/${HAP}_filtered.vcf.gz"
DNA_EXONS_BED_SRC="${EXONS_BED}"   # exons of the four genes (gene model track, panels g, i, j)
DNA_GENES_TSV_SRC="${GENES_TSV}"   # strand of the four genes
SRC_GTF_ANNO="${SRC_GTF}"

# --- 2. RNA-seq side --------------------------------------------------------
source "${PUB_REPO_ROOT}/03_rnaseq_bam_processing/00_config.sh" "${HAP}" \
  || { return 1 2>/dev/null || exit 1; }
RNA_REF_FA="${REF}"
RNA_REF_DICT="${REF_DIR}/${HAP}.dict"
RNA_MAP_SRC_DIR="${MAP_SRC_DIR}"
RNA_UNITS_TSV="${DATA_DIR}/subset_units.tsv"
RNA_PAD_BP="${PAD}"
RNA_JAVA_MEM="${JAVA_MEM}"
RNA_PICARD_JAR="${PICARD_JAR}"
MOD_PICARD_RNA="${MOD_PICARD}"
MOD_GATK_RNA="${MOD_GATK}"

# --- 3. Allele-fraction pipeline (reads ASE, DNA and RNA again) -------------
source "${PUB_REPO_ROOT}/05_allele_fraction/00_config.sh" "${HAP}" \
  || { return 1 2>/dev/null || exit 1; }
AF_PAIRED_DIR="${OUT_BASE}/03_paired_exon"   # step 04 of the allele-fraction pipeline

# Programs of the upstream pipelines that the side pipeline reuses unchanged.
AWK_SITES_CLASSIFY="${PUB_REPO_ROOT}/04_ase_allele_counts/scripts/sites_classify.awk"
AWK_AF_CLASSIFY="${PUB_REPO_ROOT}/05_allele_fraction/scripts/af_classify.awk"
R_AF_PAIRED_EXON="${PUB_REPO_ROOT}/05_allele_fraction/scripts/af_paired_exon.R"

# --- 4. Own paths -----------------------------------------------------------
# PUB_DATA_OVERRIDE / GENE_PPA_OVERRIDE / PPA_ROLE_OVERRIDE are only used by
# the replication test (tests/check_replication.sh), which runs the side
# pipeline on an already analysed gene into a scratch directory.
PUB_DATA=${PUB_DATA_OVERRIDE:-${RESULTS_ROOT}/06_figure}
PPA_BASE=${PUB_DATA}/pyrophosphatase/${HAP}
PPA_REGION_DIR=${PPA_BASE}/01_regions
PPA_DNA_DIR=${PPA_BASE}/02_dna
PPA_RNA_DIR=${PPA_BASE}/03_rna
PPA_TABLE_DIR=${PPA_BASE}/04_table
PPA_PAIRED_DIR=${PPA_BASE}/05_paired_exon
PPA_PENDING_MARKER=${PPA_BASE}/NO_GENE_MODEL
FIG_DIR=${PUB_DATA}/figures

# Pyrophosphatase 4 ("soluble inorganic pyrophosphatase 4"): GENE_PPA comes
# from config/haplotypes.sh. Only fh1 and mh1 carry a gene model; empty = no
# gene model in this haplotype.
PPA_ROLE="${PPA_ROLE_OVERRIDE:-Pyrophosphatase 4}"
GENE_PPA="${GENE_PPA_OVERRIDE-${GENE_PPA}}"

# June = run1 (23 samples), July = run2 (21 samples; BK_27 and BK_30 are
# missing, column July of metadata/rna_sample_sheet.tsv).
DESEQ_JUNE_DIR=${EXPR_RESULTS}/${HAP_DIR}/run1/03_deseq2
DESEQ_JULY_DIR=${EXPR_RESULTS}/${HAP_DIR}/run2/03_deseq2
RNA_SAMPLE_SHEET=${TAXPUB_METADATA}/rna_sample_sheet.tsv

# Paired exonic SNPs of the allele-fraction pipeline, variant hetDNA_cov10
# (PE_MIN_COV=10). The same filters apply to pyrophosphatase 4 because the
# same R script is run on it.
PE_MIN_COV_PUB=10
PE_VARIANT=hetDNA_cov10
PAIRED_TSV_4GENES=${AF_PAIRED_DIR}/${HAP}_paired_exon_${PE_VARIANT}_plotted.tsv
PAIRED_TSV_PPA=${PPA_PAIRED_DIR}/${HAP}_paired_exon_${PE_VARIANT}_plotted.tsv

# --- Figure -----------------------------------------------------------------
FIG_PADJ=0.05          # significance threshold of the volcano plots
FIG_LFC=1              # |log2FC| threshold of the volcano plots
FIG_WIDTH_MM=180       # double column width
FIG_HEIGHT_MM=187.4    # total height; with the row weights below, the plot
                       # area of c-f equals the AF plot area of g-j
FIG_ROW1_WEIGHT=0.992  # row weight a-b; plot area ~1228 px at 600 dpi
FIG_ROW2_WEIGHT=0.64   # row weight c-f; plot area = AF plot area of g-j
FIG_DPI=600
FIG_FONT_FAMILY="${FIG_FONT_FAMILY:-${AF_FONT_FAMILY}}"   # DejaVu Sans, as in the allele-fraction pipeline
# Sex whose paired exonic SNPs are shown in g-j. Pyrophosphatase 4 is
# female-expressed; there is no paired exonic SNP in males.
FIG_AF_SEX="${FIG_AF_SEX:-AGL11=male;MADS23-1=female;MADS23-2=female;Pyrophosphatase 4=female}"
FIG_EXON_PAD=15        # bp shown left/right of every exon
FIG_TICK_MIN_FRAC=0.26 # minimum distance of labelled axis ticks in g-j, fraction of the axis width
FIG_AXIS_DIGITS=4      # decimal places (Mb) of the g-j axes, identical for all panels

# --- Per-individual figures (step 06) ---------------------------------------
# One figure per gene: ALT allele fractions of every individual in
# INDIVIDUALS_TSV (04_ase_allele_counts), females on top, males below.
# Width, resolution, font and exon axis as above.
FIG_IND_DIR=${FIG_DIR}/individuals
# One figure per haplotype, one block per gene with the rows listed in
# FIG_IND_ROWS ("gene=sex[,sex];..."). AGL11 has no paired SNP in females in
# any haplotype, pyrophosphatase 4 none in males; the script stops if a sex
# that is not shown does have SNPs.
FIG_IND_ROWS="${FIG_IND_ROWS:-AGL11=male;Pyrophosphatase 4=female;MADS23-1=female,male;MADS23-2=female,male}"
# Height with all four blocks (fh1, mh1). Without the pyrophosphatase block
# (fh2, mh2) only the part above FIG_IND_FIXED_MM (title, legend, margins) is
# reduced proportionally, so that the panels keep their height.
FIG_IND_HEIGHT_MM=235
FIG_IND_FIXED_MM=30
# Minimum widths on the exon axis (fraction of the axis width). Smaller than
# in g-j (0.14 / 0.06) because across both sexes up to six exons share one
# axis (MADS23-1 in fh1, mh1, mh2); with 0.14 there is no solution.
FIG_IND_EXON_MIN_FRAC=0.11
FIG_IND_GAP_MIN_FRAC=0.04

# --- Modules ----------------------------------------------------------------
# Same versions as the source pipelines; Picard and GATK come from the
# RNA-seq configuration (picard/3.1.0, GATK/4.4.0.0). R packages are taken
# from R_LIBS_USER_DIR (config/paths.sh).
MOD_SAMTOOLS=samtools/1.22.1
MOD_BCFTOOLS=bcftools/1.22
MOD_HTSLIB=htslib/1.22.1
MOD_R=R/4.5.0
