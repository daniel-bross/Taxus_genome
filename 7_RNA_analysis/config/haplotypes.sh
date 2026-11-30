#!/bin/bash
# ---------------------------------------------------------------------------
# Purpose: Haplotype-specific settings shared by all pipelines: reference
#          files, display names and the haplotype-specific gene IDs of the
#          genes shown in the figure.
# Author:  Malte Mader
# Input:   $1 = haplotype (fh1 | fh2 | mh1 | mh2)
#            fh1/fh2 = haplotype 1/2 of the female assembly (individual B23-6)
#            mh1/mh2 = haplotype 1/2 of the male assembly   (individual B34-6)
# Output:  shell variables only
# Usage:   source config/haplotypes.sh fh1   (done by every 00_config.sh)
#
# Variables set:
#   HAP_DIR          directory name used for the expression results
#   ASSEMBLY         base name of the genome FASTA
#   ASSEMBLY_LABEL   display name of the assembly in the figure
#   CONTIG_PREFIX    prefix of all contig names of the assembly
#   REF_SRC_DIR      directory with FASTA, GTF and functional annotation
#   REF_FASTA_SRC    genome FASTA
#   GTF_SRC          gene models (TSEBRA, renamed)
#   ANNO_TSV_SRC     functional annotation (EnTAP, contaminants removed)
#   DNA_BAM_SRC_DIR  duplicate-marked whole-genome DNA-seq BAMs
#   GENE_AGL11       AGAMOUS-like 11
#   GENE_MADS        the two MADS-box transcription factor 23 paralogs,
#                    "MADS23-1 MADS23-2" (in this order)
#   GENE_CTRL        alpha-1,2-mannosyltransferase (negative control of the
#                    variant-calling pipelines, not shown in the figure)
#   GENE_PPA         soluble inorganic pyrophosphatase 4; empty if the
#                    haplotype has no gene model for it
# ---------------------------------------------------------------------------

TAXPUB_HAP="${1:-}"
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/paths.sh"

case "${TAXPUB_HAP}" in
  fh1) HAP_DIR=FemaleHap1; ASSEMBLY=vpTaxBacc_B23-6_hap1; ASSEMBLY_LABEL=Tb_female-h1; CONTIG_PREFIX=B236-h1
       REF_SRC_DIR="${REF_DIR_FH1}"; DNA_BAM_SRC_DIR="${DNA_BAM_DIR_FH1}"
       GENE_AGL11=g34939; GENE_MADS="g8053 g8054"; GENE_CTRL=g1446; GENE_PPA=g7677 ;;
  fh2) HAP_DIR=FemaleHap2; ASSEMBLY=vpTaxBacc_B23-6_hap2; ASSEMBLY_LABEL=Tb_female-h2; CONTIG_PREFIX=B236-h2
       REF_SRC_DIR="${REF_DIR_FH2}"; DNA_BAM_SRC_DIR="${DNA_BAM_DIR_FH2}"
       GENE_AGL11=g39147; GENE_MADS="g8929 g8937"; GENE_CTRL=g1607; GENE_PPA="" ;;
  mh1) HAP_DIR=MaleHap1;   ASSEMBLY=vpTaxBacc_B34-6_hap1; ASSEMBLY_LABEL=Tb_male-h1;   CONTIG_PREFIX=B346-h1
       REF_SRC_DIR="${REF_DIR_MH1}"; DNA_BAM_SRC_DIR="${DNA_BAM_DIR_MH1}"
       GENE_AGL11=g33788; GENE_MADS="g7748 g7749"; GENE_CTRL=g1389; GENE_PPA=g7420 ;;
  mh2) HAP_DIR=MaleHap2;   ASSEMBLY=vpTaxBacc_B34-6_hap2; ASSEMBLY_LABEL=Tb_male-h2;   CONTIG_PREFIX=B346-h2
       REF_SRC_DIR="${REF_DIR_MH2}"; DNA_BAM_SRC_DIR="${DNA_BAM_DIR_MH2}"
       GENE_AGL11=g35956; GENE_MADS="g8131 g8132"; GENE_CTRL=g1463; GENE_PPA="" ;;
  *)   echo "ERROR: haplotype missing or unknown: '${TAXPUB_HAP}' (expected fh1 | fh2 | mh1 | mh2)" >&2
       return 1 2>/dev/null || exit 1 ;;
esac

REF_FASTA_SRC="${REF_SRC_DIR}/${ASSEMBLY}.fa"
GTF_SRC="${REF_SRC_DIR}/${TAXPUB_HAP}_tsebra_combined_renamed.gtf"
ANNO_TSV_SRC="${REF_SRC_DIR}/${TAXPUB_HAP}_annotated_without_contam.tsv"
