# 05_allele_fraction - allele frequencies of the SNPs at the target genes

Builds one long table per haplotype with the allele frequency of every SNP
of the target regions, separately for DNA and RNA and for every individual,
and draws from it the paired exon figure (DNA vs RNA per individual). The
paired exon SNPs (`03_paired_exon/<hap>_paired_exon_hetDNA_cov10_plotted.tsv`)
are the input of panels g-j of the publication figure (`06_figure`); the
figure pipeline also calls `scripts/af_classify.awk` and
`scripts/af_paired_exon.R` for the pyrophosphatase gene.

The figures are descriptive; they are not a statistical test.

## Prerequisites

1. `04_ase_allele_counts` has been run for the haplotype (steps 01 and 02).
   This pipeline reads from there:
   - `01_sites/<hap>_nested_genes.tsv` (nested gene models, stratum
     `nested_gene`),
   - `01_sites/<hap>_<dna_id>_sites.tsv` (gene, stratum, role, DNA genotype),
   - `02_counts/<hap>_<dna_id>_counts.tsv` (RNA allele counts),
   - `data/individuals.tsv`.
2. `02_dnaseq_variant_calling` has produced the filtered SNP VCF
   `06_filtered_vcf/<hap>_snps.vcf.gz` (+ `.csi`).
3. `03_rnaseq_bam_processing` provides `targets.bed`, `exons.bed` and
   `genes.tsv`.
4. R packages `ggplot2`, `ragg` and `systemfonts` in `R_LIBS_USER_DIR`
   (`config/paths.sh`); `af_paired_exon.sh` sets `R_LIBS_USER` itself.

Configuration: `00_config.sh <hap>` sources
`../04_ase_allele_counts/00_config.sh` (which sources the DNA-seq and RNA-seq
configurations). Results are written to
`${RESULTS_ROOT}/05_allele_fraction/<hap>/`.

## Steps

| Step | Wrapper | Worker | Output |
|---|---|---|---|
| 01 | `01_af_table.cmd` | `scripts/af_table.sh` -> `scripts/af_classify.awk` | `01_table/` |
| 04 | `04_paired_exon.cmd` | `scripts/af_paired_exon.sh` -> `scripts/af_paired_exon.R` | `03_paired_exon/` |

Step 04 needs only the long table of step 01 (the step numbers and the
output directory `03_paired_exon` are those of the original analysis; the
boxplot and report steps 02/03 are not part of this repository).

```bash
cd 05_allele_fraction
for H in fh1 fh2 mh1 mh2; do
  J=$(sbatch --parsable 01_af_table.cmd "$H")
  sbatch --dependency=afterok:${J} 04_paired_exon.cmd "$H"
done

# or directly:
for H in fh1 fh2 mh1 mh2; do bash scripts/af_table.sh "$H"; bash scripts/af_paired_exon.sh "$H"; done
```

Software (lmod): `bcftools/1.22` (step 01), `R/4.5.0` (step 04).

### 01 - Long table (`af_table.sh <hap>`)

Writes `01_table/<hap>_af_long.tsv`, one row per site, individual and (for
RNA) duplicate mode, unfiltered except for the discards listed below.

Columns:

```
datatype dna_id rna_id sex gene gene_role stratum role dupmode
contig pos ref alt gt dp ad_ref ad_alt ad_other n_use af
```

- `datatype`: `DNA` | `RNA`
- `gene_role`: `AGL11`, `MADS-23 (a)`, `MADS-23 (b)`, `Mannosyltransferase`
  (the first ID of `GENE_MADS` becomes (a), the second (b))
- `stratum`: `exon` | `flank` | `intron` (rules as in
  `04_ase_allele_counts`; `nested_gene` sites are discarded and counted)
- `dupmode`: DNA always `NA`; RNA `nodup` | `withdup` (both modes are in the
  table)
- `role`: DNA from the genotype (`test` = heterozygous, `calib` =
  homozygous); RNA from `sites.tsv` of the ASE pipeline
- `gt`: always the **DNA** genotype, also in the RNA rows
- `dp`: DNA `FORMAT/DP`, RNA the depth from `counts.tsv`
- `n_use = ad_ref + ad_alt`; `af = ad_alt / n_use`, `NA` if `n_use = 0`
  (`ad_other` is not in the denominator)

DNA part: `bcftools query -s <dna_id> -T targets.bed` on the filtered SNP
VCF, then `af_classify.awk`. Unlike the ASE site list, **no** GQ/DP/AD/AB
filter is applied: the DNA rows contain all SNPs (heterozygous and
homozygous). Missing genotypes (`./.`) and multiallelic positions are
discarded and counted. An empty query stream or an empty raw table is an
error.

RNA part: only if a non-empty `counts.tsv` *and* `sites.tsv` exist for
**all** individuals. Join on `contig:pos:ref:alt`; a count record without a
site row is an error. The RNA side is therefore restricted to the sites with
`pass=1` of the ASE site list, while the DNA side is unfiltered.

`01_table/<hap>_af_filterlog.tsv` (`datatype criterion n`, summed over the
individuals). The RNA criteria carry the suffix of the duplicate mode
(`n_stratum_exon_nodup`, ...); only the four counters of the row balance are
given as the sum `_both_modes`. The script checks the row balance

```
n_rows = n_missing_gt + n_outside_target + n_nested_gene
       + n_other_gt + n_multiallelic_rows + n_kept
```

(for RNA over `_both_modes` and per mode), requires `n_outside_target = 0`
and at least `AF_MIN_ROWS_GENE` (100) DNA rows per target gene, and aborts
otherwise. Together the last two checks guard against a mismatch of
coordinate base or contig names between `targets.bed` and the VCF.

If the DNA side of a haplotype is missing (`DNA_AVAILABLE=no`, marker
`DNA_PENDING` of the ASE pipeline, or no SNP VCF), the step writes
`01_table/DATA_PENDING` and exits with 0.

### 04 - Paired exon figure (`af_paired_exon.sh <hap>`)

Answers "what becomes of a single SNP between genome and transcript". Writes
`03_paired_exon/<hap>_paired_exon_<variant>.png` / `.pdf`, the plotted rows
(`_plotted.tsv`), the filter balance (`_filter.tsv`, columns
`step datatype n`), the parameters (`_params.tsv`) and the input parameter
table `<hap>_paired_exon_params_base.tsv`. `<variant>` combines genotype
filter and coverage threshold; the wrapper runs the defaults, i.e. the
variant **`hetDNA_cov10`** used by the publication figure.

Filters, in this order:

| Step | Criterion | Parameter (default) |
|---|---|---|
| 01 | stratum `exon` | fixed |
| 02 | RNA: one duplicate mode only | `PE_DUPMODE` (`nodup`, from `AF_DUPMODE`) |
| 03 | role of the ASE pipeline | `PE_ROLES` (`test,calib`) |
| 03b | DNA genotype heterozygous | `PE_DNA_GT` (`0/1`; empty = all genotypes, variant `allGT`) |
| 04 | `af` defined | fixed |
| 05 | `ad_ref + ad_alt >=` threshold, same for DNA and RNA | `PE_MIN_COV` (10) |
| 06 | SNP present in DNA *and* RNA (inner join on individual + gene + contig + pos) | fixed |

The gene is part of the join key because the two MADS-23 gene models
overlap; a SNP in both belongs to both facets. The genotype filter acts on
both data types, since the RNA rows carry the DNA genotype: with homozygous
DNA only one allele is present in the genome, and the RNA allele frequency
of such sites measures the noise floor (0 or 1), not the expression.

Figure: x axis = individuals grouped by sex, DNA left and RNA right per
individual; y axis = `ad_alt / (ad_ref + ad_alt)`; columns = the four target
genes (`AF_ROLE_ORDER`); a line connects the DNA and RNA point of one SNP; a
box is drawn only for more than `PE_MIN_N_BOX` (3) points.

**The y axis is not comparable between haplotypes.** `af` is the frequency
of the ALT allele, which is defined relative to the haplotype reference; the
same SNP can appear mirrored (af 1 vs 0) on h1 and h2 references.

### Font

All text uses the font family `AF_FONT_FAMILY` (default `DejaVu Sans`),
fixed so that the output does not depend on the fontconfig setup of the
node. `af_paired_exon.R` checks that the requested family is really found
and aborts instead of silently falling back to another font.

## Configuration variables used downstream

`06_figure` sources `00_config.sh` of this pipeline and reads among others
`OUT_BASE`, `AF_HOME`, `AF_DUPMODE`, `AF_DUPMODES_ALL`, `AF_FONT_FAMILY`,
`INDIVIDUALS_TSV`, `NESTED_PAD`, `SITE_*` and `RNA_MIN_*`.

## Limitations

- Descriptive only; neighbouring SNPs of a gene are linked, the number of
  points is not a number of independent observations.
- Allele frequencies are measured against a haplotype-specific reference;
  reads of the non-reference allele map worse, an excess at `af = 0` can be
  mapping bias.
- Missing DNA genotypes were set upstream for low DNA depth; a real
  hemizygous loss shows the same pattern (no reads, `./.`, row discarded).
  The table is therefore not a tool to detect hemizygosity.
