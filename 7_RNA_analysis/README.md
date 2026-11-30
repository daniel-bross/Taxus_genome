# Taxus_Publication — supplemental code

Code to reproduce the per-haplotype figure of sex-biased gene expression and
allele-specific expression in *Taxus baccata*, from raw RNA-seq reads and
duplicate-marked whole-genome DNA-seq alignments to the final figure.

One figure is produced for each of the four haplotype assemblies:

| Haplotype | Assembly | Label in the figure |
|---|---|---|
| `fh1` | vpTaxBacc_B23-6_hap1 (female individual, haplotype 1) | Tb_female-h1 |
| `fh2` | vpTaxBacc_B23-6_hap2 (female individual, haplotype 2) | Tb_female-h2 |
| `mh1` | vpTaxBacc_B34-6_hap1 (male individual, haplotype 1) | Tb_male-h1 |
| `mh2` | vpTaxBacc_B34-6_hap2 (male individual, haplotype 2) | Tb_male-h2 |

Figure panels: **a, b** volcano plots female vs male (June and July harvest);
**c–f** normalised read counts of AGL11, soluble inorganic pyrophosphatase 4,
MADS23-1 and MADS23-2; **g–j** mean ALT allele fraction of exonic SNPs in DNA
and RNA of the same individuals. Supplementary figures (step 06 of
`06_figure`) show these ALT allele fractions per individual, one figure per
haplotype. Details: [`06_figure/README.md`](06_figure/README.md).

## Pipelines

| Directory | Content | Main outputs used downstream |
|---|---|---|
| [`01_rnaseq_expression/`](01_rnaseq_expression/README.md) | FASTQ preparation, STAR index and mapping, DESeq2 female vs male per haplotype and harvest | STAR BAMs and gene counts; DESeq2 tables and `vsd` object (panels a–f); annotated DEG table (target-gene resolution) |
| [`02_dnaseq_variant_calling/`](02_dnaseq_variant_calling/README.md) | Targeted variant calling (bcftools) in whole-genome DNA-seq of 10 individuals at the target loci | filtered SNP VCF, variant annotation, paralog flags |
| [`03_rnaseq_bam_processing/`](03_rnaseq_bam_processing/README.md) | Target-locus subsets of the STAR BAMs, MarkDuplicates, merge of both harvests per individual, SplitNCigarReads | split RNA BAMs per individual, target/exon/gene tables |
| [`04_ase_allele_counts/`](04_ase_allele_counts/README.md) | Per-individual site list from the DNA genotypes and RNA allele counts at these sites | `sites.tsv`, `counts.tsv` per individual |
| [`05_allele_fraction/`](05_allele_fraction/README.md) | Long table of DNA and RNA allele fractions; paired exonic SNPs (heterozygous in DNA, depth ≥ 10 in DNA and RNA) | `<hap>_paired_exon_hetDNA_cov10_plotted.tsv` (panels g, i, j) |
| [`06_figure/`](06_figure/README.md) | Side pipeline repeating steps 02–05 for pyrophosphatase 4 (panel h), the figure itself and the per-individual supplementary figures | `<hap>_figure.pdf/.png`, `individuals/<hap>_individuals.pdf/.png` and the plotted data as TSV |
| [`07_go_ora/`](07_go_ora/README.md) | GO over-representation analysis of the haplotype-specific genes (genes liftoff could not map to any other haplotype); independent of 01–06 | `<hap>_go_ora_all.tsv`, `<hap>_go_ora_filtered.tsv`, dot plots, combined enrichment-map figure `go_emap_figure.pdf/.png`, Supplementary Table 3 (`supplementary_table_s3.tsv`) |

Data flow:

```
raw RNA-seq reads ──> 01 STAR mapping ──> 01 DESeq2 ─────────────────────────────┐ (a–f)
                          │                  │ target genes                       │
                          │                  v                                    v
                          └──────────> 03 RNA BAM processing ──> 04 ASE counts ──> 05 allele fractions ──> 06 figure
                                             ^                      ^                                    ^ (g–j)
DNA-seq BAMs (external) ──> 02 DNA variant calling ─────────────────┘                                    │
                                             └── 06 pyrophosphatase side pipeline (02–05 for one gene) ──┘
```

## Inputs not contained in this repository

- RNA-seq reads (paired-end, 150 bp, reverse-stranded libraries): 23 samples
  harvested in June (`run1`) and 21 samples of the same trees harvested in July
  (`run2`). Sample sheet: [`metadata/rna_sample_sheet.tsv`](metadata/rna_sample_sheet.tsv),
  file lists and read groups: `metadata/rna_run1/`, `metadata/rna_run2/`.
- Haplotype-resolved genome assemblies with gene models (TSEBRA) and functional
  annotation (EnTAP) of the female (B23-6) and male (B34-6) individual.
- Whole-genome DNA-seq of 10 individuals (5 female, 5 male), mapped to each
  of the four haplotype assemblies with bwa-mem2 and duplicate-marked with
  Picard MarkDuplicates (`<library>_MKDUP.bam`). Sample table:
  [`02_dnaseq_variant_calling/data/samples.tsv`](02_dnaseq_variant_calling/data/samples.tsv);
  link between DNA and RNA sample IDs:
  [`04_ase_allele_counts/data/individuals.tsv`](04_ase_allele_counts/data/individuals.tsv).
- GO terms of the functional annotation (EnTAP) of each assembly
  (pipeline 07). The haplotype-specific gene lists derived from the liftoff
  results between the four assemblies are stored in
  [`07_go_ora/data/`](07_go_ora/data); the liftoff results themselves are
  only needed to re-derive them.

## Configuration

All site-specific paths are set in [`config/paths.sh`](config/paths.sh)
(results root, raw reads, assemblies, DNA BAMs, R library, Picard JAR). Every
variable can also be overridden from the environment. Haplotype-specific file
names and the gene IDs of the figure genes are in
[`config/haplotypes.sh`](config/haplotypes.sh). Each pipeline has its own
`00_config.sh` with the analysis parameters; downstream configurations source
the upstream ones, so a parameter is defined in exactly one place.

Results are written to `${RESULTS_ROOT}/<pipeline directory>/…`. Setting
`MAPPING_ROOT` to an existing set of STAR mappings re-runs everything
downstream of the mapping without re-mapping.

## Running the whole analysis

The pipelines are written for a Slurm cluster with the lmod module system.
Every step has a Slurm wrapper (`NN_<step>.cmd`) that calls a worker script
in `scripts/`; the workers can also be run directly with `bash`. Wrappers can
be submitted from any directory (Slurm logs are written to the submit
directory). Order of execution, per haplotype `H` in `fh1 fh2 mh1 mh2`:

```bash
R=~/projects/TaxGen/Taxus_Publication   # repository root

# 01 RNA-seq expression (see 01_rnaseq_expression/README.md for details)
bash $R/01_rnaseq_expression/00_prepare_fastq.sh run1
bash $R/01_rnaseq_expression/00_prepare_fastq.sh run2
sbatch $R/01_rnaseq_expression/01_star_index.cmd $H              # ~330 GB RAM
sbatch --array=1-23 $R/01_rnaseq_expression/02_star_mapping.cmd $H run1
sbatch --array=1-21 $R/01_rnaseq_expression/02_star_mapping.cmd $H run2
sbatch $R/01_rnaseq_expression/03_deseq2.cmd $H run1
sbatch $R/01_rnaseq_expression/03_deseq2.cmd $H run2

# 02 DNA-seq variant calling
for S in 01_prepare_reference 02_target_regions 03_subset_bams 05_call_variants 06_filter_variants 07_per_gene_vcfs; do
  sbatch $R/02_dnaseq_variant_calling/$S.cmd $H; done            # one after the other

# 03 RNA-seq BAM processing
bash $R/03_rnaseq_bam_processing/scripts/make_sample_lists.sh    # once
for S in 01_prepare_reference 02_target_regions 03_subset_bams 04_mark_duplicates 05_merge_samples 06_split_n_cigar; do
  sbatch $R/03_rnaseq_bam_processing/$S.cmd $H; done             # one after the other

# 04 allele counts, 05 allele fractions
sbatch $R/04_ase_allele_counts/01_sites.cmd $H
sbatch $R/04_ase_allele_counts/02_count_alleles.cmd $H
sbatch $R/05_allele_fraction/01_af_table.cmd $H
sbatch $R/05_allele_fraction/04_paired_exon.cmd $H

# 06 pyrophosphatase side pipeline and figure
for S in 01_ppa_regions 02_ppa_dna 03_ppa_rna 04_ppa_paired 05_figure 06_figure_individuals; do
  sbatch $R/06_figure/$S.cmd $H; done                            # one after the other
bash $R/06_figure/scripts/snp_count_table.sh                     # after 05 for all four haplotypes

# 07 GO over-representation analysis of the haplotype-specific genes
for S in 01_unique_genes 02_go_tables 03_ora; do
  sbatch $R/07_go_ora/$S.cmd $H; done                            # 03 after 02
sbatch $R/07_go_ora/04_compare.cmd                               # after 03 for all four haplotypes
sbatch $R/07_go_ora/05_emap_figure.cmd                           # after 03 for all four haplotypes
sbatch $R/07_go_ora/06_supplementary_table.cmd                   # once, all four haplotypes
```

Steps of one haplotype have to run one after the other (use
`sbatch --dependency=afterok:<jobid>`); the four haplotypes are independent.
The pipeline READMEs list the dependencies of each step, `run_haplotype.sh`
in 02–04 runs all steps of one haplotype sequentially without Slurm.

## Reproducibility

The code in this repository was re-run end to end from the STAR mappings
onwards (DESeq2 in pipeline 01 and all steps of pipelines 02–06, all four
haplotypes, submitted through the Slurm wrappers) and compared file by file
with the results the figure was originally made from:

- DESeq2 result tables, annotated/filtered DEG tables, gene lists and count
  tables of all 8 haplotype × harvest combinations: byte-identical.
- Target-region tables, BAM records (DNA subsets; RNA subsets, MarkDuplicates,
  merged and SplitNCigarReads BAMs), VCF records and variant annotation:
  identical.
- Site lists and allele counts (pipeline 04), allele-fraction tables and
  paired exonic SNPs (pipeline 05), pyrophosphatase side pipeline: identical
  values.
- Figure PNGs of all four haplotypes and the plotted figure data
  (`<hap>_figure_counts.tsv`, `_af.tsv`, `_windows.tsv`,
  `_af_snp_counts.tsv`): byte-identical.

Remaining differences are expected and do not affect any value: absolute
paths and dates in file headers, logs and parameter tables, PDF creation
dates, log/filter keys translated to English (e.g. stratum `flank`,
`nested_gene`), the English axis titles of the diagnostic plots of pipeline
05, and the PCA/loading plots of pipeline 01, whose label placement (ggrepel)
is not seeded. The FASTQ metadata lists regenerated by
`00_prepare_fastq.sh` are identical to the files in `metadata/`. STAR index
and mapping were not repeated; their commands are unchanged.

Pipeline 07 was added later. Its ORA results (all tested terms, all four
haplotypes) agree with an independent run of the original analysis code on
the same gene lists: identical gene counts and p values up to floating-point
precision (|difference| < 1e-15).

## Software

Loaded as lmod modules (versions fixed in the configurations):

| Tool | Version | Used in |
|---|---|---|
| STAR | 2.7.11a | 01 |
| samtools | 1.22.1 | 01–04, 06 |
| bcftools / htslib | 1.22 / 1.22.1 | 02, 04–06 |
| Picard | 3.1.0 | 03, 06 |
| GATK | 4.4.0.0 | 03, 06 |
| R | 4.5.0 | 01, 05–07 |

R packages (R 4.5.0, Bioconductor 3.21): DESeq2, apeglm, PCAtools,
EnhancedVolcano, pheatmap, data.table, dplyr, ggplot2, ggrepel, cowplot,
ggplotify, RColorBrewer, patchwork, scales, ragg, systemfonts,
SummarizedExperiment, clusterProfiler, enrichplot, stringr. Exact versions:
`01_rnaseq_expression/README.md`, `06_figure/README.md` and
`07_go_ora/README.md`.

## Author

Malte Mader
