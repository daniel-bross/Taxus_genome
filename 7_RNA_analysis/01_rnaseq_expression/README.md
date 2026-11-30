# 01_rnaseq_expression: RNA-seq mapping and differential expression

This pipeline maps the RNA-seq reads of the *Taxus baccata* individuals to
each of the four haplotype assemblies with STAR and tests for differential
gene expression between female and male individuals with DESeq2. It runs
separately for each haplotype and each sequencing run:

| run    | harvest | samples | note                                         |
|--------|---------|---------|----------------------------------------------|
| `run1` | June    | 23      | all individuals of the sample sheet          |
| `run2` | July    | 21      | BK_27 and BK_30 were not sampled in July     |

Haplotypes: `fh1`, `fh2` (female assembly, individual B23-6, haplotypes 1/2)
and `mh1`, `mh2` (male assembly, individual B34-6, haplotypes 1/2); see
`config/haplotypes.sh`.

The STAR BAM files are also the input of `03_rnaseq_bam_processing`, the
DESeq2 results (`03_deseq2/`) are used by `06_figure`.

## Steps

| step | script | resources | output |
|------|--------|-----------|--------|
| 0 | `00_prepare_fastq.sh <run>` | login node | `${FASTQ_ROOT}/<run>/*.fastq.gz` (symlinks), input lists |
| 1 | `01_star_index.cmd <hap>` | 10 CPUs, **330 GB RAM** | `${EXPR_RESULTS}/star_index/<hap>/` |
| 2 | `02_star_mapping.cmd <hap> <run>` | Slurm array, 10 CPUs, 120 GB per sample | `${MAPPING_ROOT}/<HapDir>/<run>/01_mapping/` |
| 3 | `03_deseq2.cmd <hap> <run>` | 1 CPU, 16 GB | `${EXPR_RESULTS}/<HapDir>/<run>/03_deseq2/` |

`<HapDir>` = `FemaleHap1`, `FemaleHap2`, `MaleHap1`, `MaleHap2` (for
`fh1`, `fh2`, `mh1`, `mh2`). All paths are set in `config/paths.sh`;
`00_config.sh <hap> [<run>]` derives the per-haplotype/per-run settings.

## Running the pipeline

All commands are run from within `01_rnaseq_expression/`. The Slurm wrappers
write their logs (`<job name>-<job id>.out/.err`) into the submit directory.

### 0. FASTQ symlinks and input lists

```bash
bash 00_prepare_fastq.sh run1
bash 00_prepare_fastq.sh run2
```

Creates one symlink per raw FASTQ file in `${FASTQ_ROOT}/run1/` and
`${FASTQ_ROOT}/run2/` (raw reads: `${RNA_RAW_RUN1}`, `${RNA_RAW_RUN2}`). The
link name is the raw file name (`<name>.fq.gz`) reduced to its first seven
underscore-separated fields plus `.fastq.gz`, e.g.
`BK_11_2_EKRN260032595-1A_23HHVJLT4_L3_1.fastq.gz`.

The script also (re)writes the per-sample input lists of the mapping step in
`metadata/rna_<run>/` (one line per sample, all files in the same sorted
sample order):

| file | content |
|------|---------|
| `raw_file_list.txt` | all raw FASTQ files (`01.RawData/<sample>/<name>`, without `.fq.gz`) |
| `fastq_R1.txt`, `fastq_R2.txt` | comma-separated FASTQ file names of the sample (all lanes/flowcells); the mapping step prefixes `${FASTQ_ROOT}/<run>/` |
| `readgroups.txt` | STAR `--outSAMattrRGline` value: one read group per lane, `ID:<sample>.<run id>.<flowcell>.<lane> SM:<sample> LB:<sample>.<library> PL:ILLUMINA PU:<flowcell>.<lane>`, separated by ` , ` (run id from the first FASTQ header) |
| `output_names.txt` | sample name = STAR output prefix (e.g. `BK_11_2`) |

The lists of the published analysis are part of the repository. To check
them without overwriting, write them to another directory and compare:

```bash
bash 00_prepare_fastq.sh run1 /tmp/meta_run1 && diff -r /tmp/meta_run1 ../metadata/rna_run1
```

### 1. STAR genome index (once per haplotype)

```bash
sbatch 01_star_index.cmd fh1
sbatch 01_star_index.cmd fh2
sbatch 01_star_index.cmd mh1
sbatch 01_star_index.cmd mh2
```

Index building needs about 330 GB RAM. It was run on the high-memory
partition of our cluster; add `--partition=<partition>` to
`sbatch` if the default partition has less memory per node.
Parameters: `--sjdbGTFfile <hap>_tsebra_combined_renamed.gtf`,
`--sjdbOverhang 150`, `--genomeSAindexNbases 13`.

### 2. STAR mapping (Slurm array, one task per sample)

The array size is the number of samples of the run (`output_names.txt`):

```bash
for HAP in fh1 fh2 mh1 mh2; do
  sbatch --array=1-$(wc -l < ../metadata/rna_run1/output_names.txt) 02_star_mapping.cmd ${HAP} run1   # 1-23
  sbatch --array=1-$(wc -l < ../metadata/rna_run2/output_names.txt) 02_star_mapping.cmd ${HAP} run2   # 1-21
done
```

STAR options: `--readFilesCommand zcat --alignIntronMax 600000
--alignMatesGapMax 600000 --outSAMtype BAM SortedByCoordinate
--outSAMattrRGline <read groups> --outSAMstrandField intronMotif
--twopassMode Basic --quantMode GeneCounts`. The BAM files get a CSI index
(`samtools index -c`) because the chromosomes are longer than 512 Mbp.

Why 600,000 bp for `--alignIntronMax`/`--alignMatesGapMax`: the conifer
gene models contain very long introns. `scripts/max_intron_size.sh` derives
the intron length distribution from the GTFs; the result
(`data/intron_stats.tsv`) is:

| haplotype  | gtf | n_introns | max_intron | mean_intron | median_intron | q99_intron |
|------------|-----|-----------|------------|-------------|---------------|------------|
| malehap1   | mh1_tsebra_combined_renamed.gtf | 159554 | 386452 | 7325 | 242 | 72251 |
| malehap2   | mh2_tsebra_combined_renamed.gtf | 161520 | 345888 | 7301 | 241 | 72360 |
| femalehap1 | fh1_tsebra_combined_renamed.gtf | 164583 | 345832 | 7241 | 237 | 71843 |
| femalehap2 | fh2_tsebra_combined_renamed.gtf | 160651 | 345884 | 7413 | 242 | 72797 |

The longest annotated intron (386,452 bp, mh1) is below 600,000 bp.

Output per sample: `01_mapping/<sample>/<sample>_Aligned.sortedByCoord.out.bam`
(+ `.csi`), `<sample>_ReadsPerGene.out.tab`, `<sample>_Log.final.out`,
`<sample>_Log.out`, `<sample>_Log.progress.out`, `<sample>_SJ.out.tab`.

### 3. DESeq2 female vs. male

```bash
for HAP in fh1 fh2 mh1 mh2; do
  for RUN in run1 run2; do
    sbatch 03_deseq2.cmd ${HAP} ${RUN}
  done
done
```

The wrapper loads `R/4.5.0`, sets `R_LIBS_USER=${R_LIBS_USER_DIR}` and runs:

1. `scripts/01_deseq2.R <01_mapping dir> <03_deseq2 dir> <sample sheet> <none|July>`
   - gene counts: column 4 of `ReadsPerGene.out.tab` (= counts for a
     **reverse-stranded** library, as delivered by Novogene; column 3 would
     be used for forward-stranded libraries); the four STAR summary lines
     (`N_unmapped`, `N_multimapping`, `N_noFeature`, `N_ambiguous`) are
     removed;
   - sample names: STAR output names `<rna_sample_id>_<library number>`
     (e.g. `BK_11_2`, `BK_92_3`) are reduced to the `rna_sample_id` of
     `metadata/rna_sample_sheet.tsv` (`BK_11`, `BK_92`); the script aborts if
     an ID is duplicated or not in the sample sheet;
   - samples: run1 all rows of the sample sheet, run2 only rows with
     `July == 1`;
   - prevalence filter: a gene is tested if it is detected (count > 0) in at
     least 70 % of the samples of at least one sex;
   - design `~ sex`, contrast female vs. male (reference level male),
     `alpha = 0.05`;
   - all tables, filters and gene lists use the unshrunken (MLE) log2 fold
     changes; apeglm shrinkage is used only for the MA plot;
   - variance-stabilising transformation (`vst`) for PCA, sample distances
     and the exported vst matrix.
2. `scripts/02_merge_deg_with_anno.R <03_deseq2 dir> <annotation tsv>` adds
   the EnTAP annotation (`SeqSearch_Description`, transcripts collapsed to
   genes) and writes the DEG tables (padj < 0.05, |log2FC| > 1.0 / 1.5).
3. `scripts/03_create_lists.R <03_deseq2 dir> <gtf>` adds the gene
   coordinates.

Output (`${EXPR_RESULTS}/<HapDir>/<run>/03_deseq2/`):

| file | content |
|------|---------|
| `TaxGen_DGE_data_Female_vs_Male.tsv` | DESeq2 results of all tested genes (MLE), sorted by padj |
| `TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv` | gene_id, log2FoldChange, lfcSE, padj, SeqSearch_Description; sorted by padj, then by decreasing abs(log2FC) |
| `TaxGen_DGE_data_anno_filtered_10_Female_vs_Male.tsv`, `..._filtered_15_...` | DEGs with padj < 0.05 and abs(log2FC) > 1.0 / 1.5 |
| `list10.txt`, `list15.txt` | the DEG tables with Seqname, Start, End, Strand |
| `TaxGen_summary_Female_vs_Male.txt` | DESeq2 summary and DEG counts |
| `TaxGen_count_data_Female_Male.tsv` | raw gene counts (all genes, before the prevalence filter) |
| `TaxGen_vst_matrix_Female_vs_Male.tsv` | vst matrix of the tested genes, exported for downstream analyses |
| `TaxGen_vsd_Female_vs_Male.rds` | vst object (DESeqTransform; colData: individual_id, rna_sample_id, sex, sizeFactor, replaceable) |
| `TaxGen_pca_loadings_vst_Female_vs_Male.tsv` | PCA loadings (500 most variable genes) |
| `TaxGen_DGE_*.png/.pdf` | MA plot, PCA scree/score/pairs/loadings plots, sample distance heatmap, volcano plots (abs(log2FC) cutoffs 1.0 and 1.5) |
| `sessionInfo.txt`, `create_lists_sessionInfo.txt` | R session information |

The PCA score and loadings plots are not bit-identical between runs: the
point labels are placed by ggrepel with a random seed. All tables are
reproducible.

## Inputs

| input | source |
|-------|--------|
| raw RNA-seq reads (paired-end, 2 x 150 bp, two lanes/flowcells per sample) | `${RNA_RAW_RUN1}`, `${RNA_RAW_RUN2}` (`config/paths.sh`) |
| genome FASTA, gene models (GTF), functional annotation | `${REF_FASTA_SRC}`, `${GTF_SRC}`, `${ANNO_TSV_SRC}` (`config/haplotypes.sh`) |
| sample sheet | `metadata/rna_sample_sheet.tsv` (individual_id, rna_sample_id, sex, June, July) |
| per-sample input lists | `metadata/rna_run1/`, `metadata/rna_run2/` |

## Files

```
00_config.sh                  configuration (<hap> [<run>])
00_prepare_fastq.sh           FASTQ symlinks and input lists
01_star_index.cmd             Slurm: STAR genome index
02_star_mapping.cmd           Slurm array: STAR mapping
03_deseq2.cmd                 Slurm: DESeq2, annotation, gene lists
scripts/prepare_fastq.py      worker of 00_prepare_fastq.sh
scripts/max_intron_size.sh    intron length statistics (-> data/intron_stats.tsv)
scripts/star_create_index.sh  worker of 01_star_index.cmd
scripts/star_mapping_multifile.sh  worker of 02_star_mapping.cmd
scripts/01_deseq2.R           DESeq2
scripts/02_merge_deg_with_anno.R   annotation and DEG tables
scripts/03_create_lists.R     DEG lists with coordinates
scripts/deseq2_functions.R    plot and export functions
data/intron_stats.tsv         intron length statistics of the four assemblies
```

## Software

lmod modules: `STAR/2.7.11a`, `samtools/1.22.1`, `R/4.5.0`. Python 3 (standard library)
for `00_prepare_fastq.sh`.

R 4.5.0 packages (from `sessionInfo.txt` of the published analysis):
DESeq2 1.48.2, apeglm 1.30.0, SummarizedExperiment 1.38.1, PCAtools 2.20.0,
EnhancedVolcano 1.26.0, pheatmap 1.0.13, RColorBrewer 1.1-3, ggplot2 4.0.3,
ggrepel 0.9.6, cowplot 1.2.0, ggplotify 0.1.2, dplyr 1.2.1,
data.table 1.18.4, Biobase 2.70.0, BiocGenerics 0.56.0, GenomicRanges 1.60.0,
IRanges 2.42.0, S4Vectors 0.46.0, MatrixGenerics 1.20.0, matrixStats 1.5.0.
