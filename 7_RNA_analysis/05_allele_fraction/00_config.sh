#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Central configuration of the allele-fraction pipeline (allele
#          frequencies of the SNPs at the target genes, DNA and RNA) for ONE
#          haplotype. Sourced by every worker and wrapper of this pipeline
#          and by 06_figure/00_config.sh.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
# Output:  shell variables only (no files)
# Steps:   1. read the configuration of the ASE allele-count pipeline; it
#             reads the DNA-seq and RNA-seq configurations itself and thereby
#             provides DNA_SNPS_VCF, RNA_TARGETS_BED, RNA_EXONS_BED,
#             RNA_GENES_TSV, INDIVIDUALS_TSV, the target genes and the site
#             thresholds.
#          2. keep the values of the ASE pipeline that this pipeline needs
#             as INPUT under ASE_* names - step 3 overwrites PROJECT_HOME,
#             PROJECT_DATA and OUT_BASE.
#          3. set the own paths, parameters and modules (LAST).
# Tools:   none
# Modules: none (module names are only defined)
# Usage:   source 00_config.sh fh1
#
# Environment: the AF_* parameters below can be set before sourcing and
#          then take precedence over the defaults:
#            AF_DUPMODE, AF_DUPMODES_ALL, AF_MIN_ROWS_GENE, AF_ROLE_ORDER,
#            AF_FONT_FAMILY
#          The values actually used are written to the parameter table of
#          step 04 (<hap>_paired_exon_<variant>_params.tsv).
# ---------------------------------------------------------------------------
HAP="${1:-}"
AF_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
AF_REPO_ROOT="$(cd "${AF_HOME}/.." && pwd)"
ASE_CFG="${AF_REPO_ROOT}/04_ase_allele_counts/00_config.sh"
if [ ! -r "${ASE_CFG}" ]; then
  echo "ERROR: upstream configuration missing: ${ASE_CFG}" >&2
  return 1 2>/dev/null || exit 1
fi

# --- 1. ASE configuration (read only) ---------------------------------------
# "source file arg" sets $1 inside the file; an unknown haplotype makes the
# upstream configuration return 1, which is passed on.
source "${ASE_CFG}" "${HAP}" || { return 1 2>/dev/null || exit 1; }

# --- 2. Inputs from the ASE pipeline ----------------------------------------
# After sourcing, SITES_DIR, COUNTS_DIR and DNA_PENDING_MARKER point to the
# ASE results. They are renamed explicitly so that they stay recognisable as
# inputs of another pipeline after step 3 redefines PROJECT_DATA/OUT_BASE.
ASE_PROJECT_DATA="${PROJECT_DATA}"
ASE_SITES_DIR="${SITES_DIR}"                   # 01_sites of the ASE pipeline
ASE_COUNTS_DIR="${COUNTS_DIR}"                 # 02_counts of the ASE pipeline
ASE_DNA_PENDING_MARKER="${DNA_PENDING_MARKER}" # marker "DNA pending" (ASE step 01)
ASE_NESTED_TSV="${ASE_SITES_DIR}/${HAP}_nested_genes.tsv"  # 1-based incl. NESTED_PAD

# --- 3. This pipeline --------------------------------------------------------
PROJECT_HOME="${AF_HOME}"
PROJECT_DATA="${RESULTS_ROOT}/05_allele_fraction"
OUT_BASE=${PROJECT_DATA}/${HAP}
TABLE_DIR=${OUT_BASE}/01_table            # step 01: long table + filter log
DATA_PENDING_MARKER=${TABLE_DIR}/DATA_PENDING
AF_LONG_TSV=${TABLE_DIR}/${HAP}_af_long.tsv
AF_FILTERLOG_TSV=${TABLE_DIR}/${HAP}_af_filterlog.tsv

AF_DUPMODE="${AF_DUPMODE:-nodup}"              # RNA only; withdup is in the table as well

# Duplicate modes of the ASE counting (step 02 there). counts.tsv holds ONE
# row per site and mode; af_table.sh splits the RNA counters by mode and
# aborts if an unknown mode appears.
AF_DUPMODES_ALL="${AF_DUPMODES_ALL:-nodup withdup}"

# Minimum number of DNA rows per target gene in the long table. This is NOT
# a statistical bound but the counter-check to n_outside_target: if the
# contig name of ONE target region in targets.bed were wrong,
# "bcftools query -T" would still return data for the other three,
# n_outside_target would stay 0 and the affected gene would vanish silently.
# The smallest observed value is 23656 rows per gene and haplotype, so the
# bound is far below any real value.
AF_MIN_ROWS_GENE="${AF_MIN_ROWS_GENE:-100}"

# Font family of ALL text elements of the figures. Fixed, NOT left to the
# node: without a fixed family ggplot2 uses the generic family of the device,
# which fontconfig resolves differently on different nodes, and the PNGs are
# then not byte-identical between nodes. "DejaVu Sans" is installed as the
# same file on login and compute nodes. Before drawing, the scripts check
# that fontconfig really returns the requested family (af_paired_exon.R: the
# regular face, the only face it uses); if not, the run aborts instead of
# silently falling back to another font.
AF_FONT_FAMILY="${AF_FONT_FAMILY:-DejaVu Sans}"

# Target genes and their roles. The role is the stable label: the gene IDs
# are haplotype-specific (AGL11 = g34939 in fh1, g39147 in fh2). GENE_MADS
# holds exactly two IDs; the first becomes "MADS-23 (a)", the second
# "MADS-23 (b)".
AF_ROLE_ORDER="${AF_ROLE_ORDER:-AGL11,MADS-23 (a),MADS-23 (b),Mannosyltransferase}"

# Paths INSIDE the repository are logged (parameter table of step 04) in the
# form "<repo>/..."; the actual root of the run is logged next to it as
# AF_REPO_ROOT. This keeps the logged file identity independent of where the
# repository is checked out. Paths outside the repository (everything below
# RESULTS_ROOT) are logged unchanged.
af_repo_rel() {
  case "$1" in
    "${AF_REPO_ROOT}"/*) printf '<repo>/%s' "${1#"${AF_REPO_ROOT}"/}" ;;
    "${AF_REPO_ROOT}")   printf '<repo>' ;;
    *)                   printf '%s' "$1" ;;
  esac
}

# Modules, identical to the ASE and upstream pipelines. R packages (ggplot2,
# ragg, systemfonts) are taken from R_LIBS_USER_DIR (config/paths.sh).
MOD_BCFTOOLS=bcftools/1.22
MOD_R=R/4.5.0
