# 06_figure - per-haplotype publication figure (panels a-j)

One figure per haplotype assembly (fh1, fh2, mh1, mh2): differential
expression between females and males, normalized read counts of four genes and
the ALT allele fraction of their exonic SNPs in DNA and RNA. The directory also
contains a small side pipeline that processes soluble inorganic
pyrophosphatase 4 with the commands of pipelines 02-05 (see below), and
step 06, which draws supplementary figures with the ALT allele fractions per
individual (section "Per-individual figures").

Format: 180 x 187.4 mm (double column), PDF (cairo) and PNG (600 dpi, ragg).

## Panels and data sources

| Panel | Content | Source |
|---|---|---|
| a | volcano plot female vs male, June (run1, 23 samples) | `${EXPR_RESULTS}/<HapDir>/run1/03_deseq2/TaxGen_DGE_data_Female_vs_Male.tsv` (pipeline 01) |
| b | volcano plot female vs male, July (run2, 21 samples) | `${EXPR_RESULTS}/<HapDir>/run2/03_deseq2/...` |
| c-f | normalized read counts of AGL11, pyrophosphatase 4, MADS23-1, MADS23-2 (in this order); x = month, fill = sex | `TaxGen_count_data_Female_Male.tsv` and `sizeFactor` of `TaxGen_vsd_Female_vs_Male.rds` (pipeline 01), sex from `metadata/rna_sample_sheet.tsv` |
| g-j | mean ALT allele fraction of exonic SNPs, DNA (x) and RNA (o), gene model below; genes in the same order as c-f | g, i, j: step 04 of `05_allele_fraction` (variant `hetDNA_cov10`); h: side pipeline of this directory |

Gene IDs (haplotype-specific, from `config/haplotypes.sh`):

| Label | fh1 | fh2 | mh1 | mh2 |
|---|---|---|---|---|
| AGL11 | g34939 | g39147 | g33788 | g35956 |
| MADS23-1 (= "MADS-23 (a)" of `05_allele_fraction`) | g8053 | g8929 | g7748 | g8131 |
| MADS23-2 (= "MADS-23 (b)") | g8054 | g8937 | g7749 | g8132 |
| Pyrophosphatase 4 | g7677 | - | g7420 | - |

Pyrophosphatase 4 has a gene model only in fh1 and mh1. In fh2 and mh2,
panels d and h state "no gene model in this haplotype".

### Methods

- **a, b (volcano plots).** Unshrunken maximum-likelihood log2 fold change
  (female/male) of DESeq2 against -log10(*P*adj). Genes with padj < 0.05
  **and** |log2FC| > 1 are coloured (`FIG_PADJ`, `FIG_LFC`). Both panels share
  the axis limits. The four target genes are ringed and labelled (ggrepel,
  fixed seed). The number of significant genes per month is written to
  `<hap>_figure_params.tsv` (`n_sig_june`, `n_sig_july`).
- **c-f (read counts).** Raw counts divided by the DESeq2 size factor of the
  respective run. The size factors are taken from the stored `vsd` object,
  i.e. they are exactly those DESeq2 used after its prevalence filter;
  re-estimating them on the unfiltered count table would give different
  factors. Linear y axis with its own upper limit per panel (the panels are
  therefore not on a common scale). Points are individual samples.
- **g-j (ALT allele fraction).** Paired exonic SNPs filtered as in step 04
  of `05_allele_fraction`, variant `hetDNA_cov10`: stratum `exon`, RNA counts
  without duplicates (`nodup`), DNA genotype `0/1`, allele fraction defined,
  `ad_ref + ad_alt >= 10` in **both** DNA and RNA, and the SNP measured in
  DNA **and** RNA of the same individual. On the RNA side, sites are further
  restricted to DNA sites that pass the site filters of `04_ase_allele_counts`
  (GQ >= 20, DP >= 8, AD >= 2 per allele, allele balance 0.3-0.7, not
  suspected to be paralogous).
  Plotted is `af = ad_alt / (ad_ref + ad_alt)` per individual (a read
  fraction within one individual, not a population allele frequency),
  averaged over individuals per gene and position (`n_ind` in
  `<hap>_figure_af.tsv`). A vertical segment connects the DNA and RNA mean of
  the same position.
  **One sex per gene** (`FIG_AF_SEX`): AGL11 = males; MADS23-1, MADS23-2 and
  pyrophosphatase 4 = females. Symbols and segments carry the sex colour.
  The counts per gene, sex and haplotype before this selection are in
  `<hap>_figure_af_snp_counts.tsv` and, combined over the four haplotypes, in
  `exon_snp_counts_by_sex.{tsv,md}`.
- **Compressed exon axis (g-j).** Only exons that contain at least one SNP are
  shown, each with +-15 bp (`FIG_EXON_PAD`), placed side by side; `//` marks
  omitted sequence. Exons of all transcripts are merged into one model and
  numbered in transcription direction (E1 = 5' exon), the arrow points
  5' -> 3'. Every exon box has a minimum width of 0.14 of the axis width
  (`EXON_MIN_FRAC`) so that its number fits inside; narrower exons are
  stretched within their window (the factor is `display_scale` in
  `<hap>_figure_windows.tsv`, 1 = to scale), the flanks stay 1:1 and SNP
  positions remain correct relative to the exon boundaries. The axis width
  that satisfies the minimum widths is solved exactly with `uniroot`. As a
  consequence, MADS23-1 with five exons (fh2, mh1, mh2) is drawn
  schematically. Tick labels give the window centre in Mb with 4 decimals
  (`FIG_AXIS_DIGITS`); the axis title gives the contig with the display name
  of the assembly (e.g. `Tb_female-h1-9` for contig `B236-h1-9`); the TSVs
  keep the original contig names.

### Reading notes (for the figure legend or methods)

1. The allele fraction is that of the **ALT allele relative to the
   respective reference**. The same SNP can lie at 1 in h1 and at 0 in h2 and
   still be the same observation; the four figures are not comparable point
   by point.
2. **How the means in g-j are computed.** Every point is an *unweighted*
   mean over individuals, per gene, SNP position and data type (DNA or RNA).
   Three stages:
   - *Value per individual and SNP:* af = ad_alt / (ad_ref + ad_alt). Reads
     with a third allele (`ad_other`) do not count. DNA: from the DNA-seq
     variant calling of the same individual. RNA: counted with
     `bcftools mpileup` in the individual's RNA BAM (`04_ase_allele_counts`),
     without PCR duplicates (`nodup`), June and July merged (note 3).
   - *Filters* (`af_paired_exon.R`, variant `hetDNA_cov10`, details above
     under "g-j"): exon; ASE role `test` or `calib`; DNA genotype
     heterozygous `0/1`, also for the RNA row, which carries the DNA
     genotype of the same site (with homozygous DNA the RNA only measures
     noise); af defined; `ad_ref + ad_alt >= 10` separately for DNA and
     RNA; the SNP must pass all filters in DNA **and** RNA of the same
     individual.
   - *Mean* (`figure_haplotype.R`): one sex per gene (`FIG_AF_SEX`: AGL11
     males, the others females), then
     `aggregate(af ~ gene + pos + datatype, FUN = mean)`, i.e. the
     arithmetic mean of the individuals' af values. The number of
     individuals per point is `n_ind` in `<hap>_figure_af.tsv`. The DNA mean
     (x) and the RNA mean (o) of the same position are drawn and joined by a
     segment.

   Worked example fh1, AGL11, position 769,346,230, males:

   | Individual | DNA ref/alt | DNA af | RNA ref/alt | RNA af |
   |---|---|---|---|---|
   | TXBAC_7_1 / BK_34 | 4 / 6 | 0.600 | 26 / 37 | 0.587 |
   | TXBAC_9_1 / BK_31 | 6 / 7 | 0.538 | 6 / 19 | 0.760 |
   | **Mean (point in g)** | | **0.569** | | **0.674** |

   `fh1_figure_af.tsv` lists 0.569231 and 0.673651 with `n_ind` = 2.

   Consequences for reading:
   - *Unweighted:* every individual counts equally, regardless of its read
     count. In the example TXBAC_9_1 with 25 RNA reads contributes as much
     as TXBAC_7_1 with 63. Pooling the reads would give 56/88 = 0.636
     instead of 0.674 for the RNA.
   - *Different numbers of individuals per point:* only individuals that
     are heterozygous at exactly this position and have enough reads count.
     A point can rest on a single individual.
   - *The mean mixes individuals:* a mean near 0.5 can arise from opposite
     individual values. The per-individual figures (step 06) show the
     individual values; they are also in
     `figures/individuals/<hap>_individuals_af.tsv` and in the
     `*_plotted.tsv` files of `05_allele_fraction` and of the side pipeline.
3. The RNA of panels g-j is **June and July merged** per individual
   (`03_rnaseq_bam_processing`), unlike a-f.
4. The **depth threshold of 10 applies to DNA and RNA alike**.
5. Pyrophosphatase 4 is female-expressed; paired exonic SNPs therefore exist
   almost only in females (fh1: 10 individual x SNP pairs from 4 females;
   mh1: 11 from 4 females).

### Font

All text is set in `DejaVu Sans` (`FIG_FONT_FAMILY`, same as
`05_allele_fraction`). The italic *P* of panels a/b needs
`DejaVuSans-Oblique.ttf`, which is not installed on all compute nodes; it is
shipped in `fonts/` (DejaVu 2.37, license in `fonts/DejaVu-LICENSE.txt`) and
made available through `FONTCONFIG_FILE=fonts/fonts.conf`, which includes the
system configuration and adds `fonts/` (relative to the file, so the
repository can be moved). `figure_haplotype.R` stops if fontconfig does not
return the regular and the italic face of the requested family. The font
files used are written to `<hap>_figure_params.tsv`. Gene names are not
italicised.

## Per-individual figures (supplement, step 06)

Panels g-j show per position the **mean** over the individuals of the
selected sex. Step 06 shows the same SNPs **per individual, not averaged**:
**one figure per haplotype**, PDF (cairo) and PNG (600 dpi), 180 mm wide,
font and colours as in the main figure.

- **Blocks:** one block per gene in the order of c-f/g-j, with a block title
  "gene (ID)". The rows per block are set by `FIG_IND_ROWS`:

  | Block | Rows |
  |---|---|
  | AGL11 | males |
  | Pyrophosphatase 4 | females (missing in fh2/mh2, no gene model) |
  | MADS23-1 | females, males |
  | MADS23-2 | females, males |

  AGL11 has no paired SNP in females in any haplotype, pyrophosphatase 4 none
  in males, so the omitted rows lose no data. The script checks this: if a
  sex that is not shown does have SNPs, it stops. A missing pyrophosphatase
  block is named in the subtitle.
- **Rows:** 5 panels per row, one per individual, in the order of
  `INDIVIDUALS_TSV` (`04_ase_allele_counts/data/individuals.tsv`). The y
  title of the first column names the sex of the row; "ALT allele fraction"
  is in the overall title. Panel title: DNA ID / RNA ID (e.g. "TXBAC_7_1 /
  BK_34").
- **Panel content:** every paired exonic SNP of the individual, DNA (x) and
  RNA (o) joined by a segment, coloured by sex. The filters are those of g-j
  (`hetDNA_cov10`), only without selecting a sex. Individuals without a
  paired SNP show "no paired exonic SNP".
- **Common x axis per gene:** shown are the exons that carry a SNP in *any*
  of the 10 individuals, so the same position sits at the same place in
  every panel of a block. Because both sexes count here, more exons can
  appear than in g-j: six for MADS23-1 in fh1, mh1 and mh2. Axis numbers only
  in the last row of a block, below it the gene model per column, the contig
  title only below the middle one.
- **Minimum widths:** with the values of g-j (exon 0.14, gap 0.06 of the axis
  width) six exons do not fit on one axis and `af_axis()` stops. Step 06
  therefore uses `FIG_IND_EXON_MIN_FRAC` = 0.11 and `FIG_IND_GAP_MIN_FRAC` =
  0.04, and the legend sits at the bottom instead of the right so that the
  panels get wider. Checked on the 600 dpi PNG: the exon numbers fit into the
  boxes; the "//" sit close to the box borders without covering them.
- **Height:** `FIG_IND_HEIGHT_MM` = 235 applies to all four blocks (fh1,
  mh1). Without the pyrophosphatase block (fh2, mh2) only the part above
  `FIG_IND_FIXED_MM` = 30 (title, legend, margins) is reduced in proportion
  to the row weights, to 196.5 mm. Measured on the 600 dpi PNG (length of the
  y axis lines of the first column): the plot area of every panel is 16.3 mm
  high in all four figures.

**Shared code.** Font, theme, colours, the target genes with their panel
order, the exon axis and the gene model live in `scripts/figure_common.R`,
which `figure_haplotype.R` and `figure_individuals.R` both source. Factoring
it out did not change the main figure: for all four haplotypes the PNG and
`_af`, `_windows`, `_counts` and `_af_snp_counts` are byte-identical to the
output before the change.

**Check against the main figure** (`tests/check_individuals.sh <hap>`), computed
from the written tables, independent of the R code: (a) positions, individual
x SNP and individuals per gene x sex in `<hap>_individuals_af.tsv` equal
`<hap>_figure_af_snp_counts.tsv`; (b) the mean over the individuals of the
sex shown equals af in `<hap>_figure_af.tsv` (tolerance 1e-9), including
`n_ind`; (c) `<hap>_individuals.pdf/.png` exist, and pyrophosphatase rows
are in the table exactly when the haplotype has a gene model.
Passes for all four haplotypes (fh1: 6 cells / 50 points, fh2: 5 / 36,
mh1: 6 / 52, mh2: 5 / 54).

## Pyrophosphatase 4 side pipeline

The variant-calling pipelines 02-05 cover only AGL11, the two MADS23
paralogs and the mannosyltransferase control. For panel h, pyrophosphatase 4
is processed here without modifying those pipelines or their results: every
step repeats their commands and parameters for one target region, and the
classification programs are reused by path, unchanged:
`04_ase_allele_counts/scripts/sites_classify.awk`,
`05_allele_fraction/scripts/af_classify.awk` and
`05_allele_fraction/scripts/af_paired_exon.R`. All parameters are read from
the configurations of pipelines 02, 03, 04 and 05 (`00_config.sh`); none is
set anew.

| Step | Wrapper | Worker | Corresponds to | Output |
|---|---|---|---|---|
| 01 | `01_ppa_regions.cmd` | `scripts/ppa_regions.sh` | `target_regions.sh` (02/03), nested-gene part of `sites.sh` (04) | `01_regions/` |
| 02 | `02_ppa_dna.cmd` | `scripts/ppa_dna.sh` | 02: `subset_bams` -> `call_variants` -> `filter_variants` -> `per_gene_vcfs`; 04: `sites.sh` | `02_dna/` |
| 03 | `03_ppa_rna.cmd` | `scripts/ppa_rna.sh` | 03: `subset_bams` -> `mark_duplicates` -> `merge_samples` -> `split_n_cigar`; 04: `count_alleles.sh` | `03_rna/` |
| 04 | `04_ppa_paired.cmd` | `scripts/ppa_paired.sh` | 05: `af_table.sh` + `af_paired_exon.R` | `04_table/`, `05_paired_exon/` |
| 05 | `05_figure.cmd` | `scripts/figure_haplotype.sh` -> `scripts/figure_haplotype.R` | - | `figures/` |

Details:

- **Median depth of the paralogy criterion** is taken from the filtered VCF
  of `02_dnaseq_variant_calling` over its four target regions, not from the
  pyrophosphatase region, so that "INFO/DP >= 1.5 x median" is the same
  criterion for all five genes.
- **RNA only for the 10 individuals with DNA data**
  (`04_ase_allele_counts/data/individuals.tsv`), as in the ASE pipeline.
- The RNA awk program of `ppa_paired.sh` is a copy of the inline program of
  `05_allele_fraction/scripts/af_table.sh`; keep both in sync (the
  replication test would reveal a difference).
- If no paired SNP is left after the filters, step 04 writes an empty table
  with header (`af_paired_exon.R` itself stops in this case) and panel h
  states "no paired exonic SNP".
- For fh2 and mh2, step 01 writes `pyrophosphatase/<hap>/NO_GENE_MODEL` and
  steps 01-04 exit with 0. Step 05 stops for fh1/mh1 if the result of step
  04 is missing, because an empty panel h could not be told apart from
  "no SNPs".

### Replication test

`tests/check_replication.sh <hap> <gene> <scratch_dir>` runs steps 01-04 on a
gene that the main chain has already analysed (e.g. the mannosyltransferase
g1446 of fh1) into an existing scratch directory and compares the paired
exonic SNPs row by row with the output of `05_allele_fraction` (data type,
individual, position, REF/ALT, genotype, depth, ad_ref, ad_alt, cov, af; not
compared: gene label and plot coordinate). Exit 0 = identical.

```bash
mkdir -p /path/to/scratch
bash 06_figure/tests/check_replication.sh fh1 g1446 /path/to/scratch
```

## Usage

Prerequisites: pipelines 01 (DESeq2 results of both runs), 02, 03, 04 and 05
(step 04, paired exonic SNPs) have been run for the haplotype.

```bash
cd Taxus_Publication

# Slurm, one chain per haplotype
for H in fh1 fh2 mh1 mh2; do
  J1=$(sbatch --parsable 06_figure/01_ppa_regions.cmd $H)
  J2=$(sbatch --parsable --dependency=afterok:$J1 06_figure/02_ppa_dna.cmd $H)
  J3=$(sbatch --parsable --dependency=afterok:$J2 06_figure/03_ppa_rna.cmd $H)
  J4=$(sbatch --parsable --dependency=afterok:$J3 06_figure/04_ppa_paired.cmd $H)
  sbatch --dependency=afterok:$J4 06_figure/05_figure.cmd $H
  sbatch --dependency=afterok:$J4 06_figure/06_figure_individuals.cmd $H
done

# Check step 06 against step 05 (after both)
bash 06_figure/tests/check_individuals.sh fh1

# SNP count table over the four haplotypes (after step 05 for all four)
bash 06_figure/scripts/snp_count_table.sh

# Workers can also be called directly
bash 06_figure/scripts/figure_haplotype.sh fh1
bash 06_figure/scripts/figure_individuals.sh fh1
```

Other font: `FIG_FONT_FAMILY="Liberation Sans" bash 06_figure/scripts/figure_haplotype.sh fh1`
(check that the regular and the italic face exist on the node).

## Output

Below `${RESULTS_ROOT}/06_figure/` (`PUB_DATA`, see `00_config.sh`):

```
pyrophosphatase/<hap>/01_regions/      dna_targets.bed, rna_targets.bed, exons.bed, genes.tsv, nested_genes.tsv
pyrophosphatase/<hap>/02_dna/          subset BAMs, <hap>_raw/_filtered/_snps.vcf.gz,
                                       <hap>_variant_annotation.tsv, sites/
pyrophosphatase/<hap>/03_rna/          bam/ (subset, markdup, merged, SplitNCigarReads), counts/
pyrophosphatase/<hap>/04_table/        <hap>_af_long.tsv, <hap>_af_filterlog_raw.tsv
pyrophosphatase/<hap>/05_paired_exon/  <hap>_paired_exon_hetDNA_cov10_plotted.tsv (+ _filter, _params, control figure)
pyrophosphatase/<hap>/NO_GENE_MODEL    fh2, mh2 only
figures/<hap>_figure.pdf / .png        the figure
figures/<hap>_figure_counts.tsv        normalized counts (c-f)
figures/<hap>_figure_af.tsv            plotted AF means (g-j)
figures/<hap>_figure_windows.tsv       exon windows shown (g-j), incl. display_scale
figures/<hap>_figure_af_snp_counts.tsv paired exonic SNPs per gene x sex
figures/<hap>_figure_params.tsv        parameters, software versions, font files
figures/<hap>_figure_params_base.tsv   parameter table passed to R
figures/exon_snp_counts_by_sex.tsv/.md written by scripts/snp_count_table.sh
figures/individuals/<hap>_individuals.pdf/.png  per-individual figure (step 06)
figures/individuals/<hap>_individuals_af.tsv     every plotted value (incl. ad_ref, ad_alt, cov)
figures/individuals/<hap>_individuals_windows.tsv exon windows shown
figures/individuals/<hap>_individuals_params.tsv parameters, software versions, font files
```

`exon_snp_counts_by_sex.{tsv,md}` are written to the `figures/` output
directory (not into the repository).

## Software

| Module | Version | Used for |
|---|---|---|
| `samtools` | 1.22.1 | subsets, reheader, merge, index |
| `bcftools` / `htslib` | 1.22 / 1.22.1 | mpileup, call, norm, filter, query |
| `picard` | 3.1.0 | MarkDuplicates (RNA) |
| `GATK` | 4.4.0.0 | SplitNCigarReads (RNA) |
| `R` | 4.5.0 | figure, `af_paired_exon.R` |

R packages from `R_LIBS_USER_DIR` (`config/paths.sh`; the workers set
`R_LIBS_USER`): ggplot2, patchwork, ggrepel, scales, SummarizedExperiment
(for `colData` of the vsd object; loads DESeq2), ragg, systemfonts.

## Files

```
06_figure/
  00_config.sh            configuration (reads 02, 03 and 05, which reads 04)
  01_ppa_regions.cmd ... 06_figure_individuals.cmd   Slurm wrappers
  scripts/                workers (ppa_*.sh, figure_haplotype.sh/.R, figure_individuals.sh/.R,
                          figure_common.R = shared building blocks of 05 and 06, snp_count_table.sh)
  fonts/                  DejaVuSans-Oblique.ttf, fonts.conf, license
  tests/check_replication.sh, tests/check_individuals.sh
```
