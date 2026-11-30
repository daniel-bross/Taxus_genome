# 04_ase_allele_counts - allele-specific read counts at the target genes

For every individual with both DNA-seq and RNA-seq data, this pipeline
classifies the DNA SNPs of the target regions and then counts the RNA reads
of each allele at those SNPs. Its outputs are inputs of
`05_allele_fraction` (allele-frequency long table and paired exon figure)
and of `06_figure`.

The target genes are AGL11, the two MADS-23 paralogs and the
alpha-1,2-mannosyltransferase used as negative control (gene IDs per
haplotype in `config/haplotypes.sh`).

## Prerequisites

1. `02_dnaseq_variant_calling` has been run for the haplotype. This
   pipeline reads the filtered SNP VCF `06_filtered_vcf/<hap>_snps.vcf.gz`
   (+ `.csi`) and the variant annotation
   `07_per_gene_vcf/<hap>_variant_annotation.tsv` (paralog flag).
2. `03_rnaseq_bam_processing` has been run for the haplotype. This pipeline
   reads the reference FASTA (+ `.fai`), the SplitNCigarReads BAMs
   `06_splitncigar/<rna_id>.SR.bam` (+ `.csi`), `targets.bed`, `exons.bed`,
   `genes.tsv` and the GTF.
3. `config/paths.sh` points to the right locations (`RESULTS_ROOT`, ...).

Configuration: `00_config.sh <hap>` sources `config/haplotypes.sh`,
`../02_dnaseq_variant_calling/00_config.sh` and
`../03_rnaseq_bam_processing/00_config.sh`. Results are written to
`${RESULTS_ROOT}/04_ase_allele_counts/<hap>/`.

## Steps

| Step | Wrapper | Worker | Array | Output |
|---|---|---|---|---|
| 01 | `01_sites.cmd` | `scripts/sites.sh` -> `scripts/sites_classify.awk` | - | `01_sites/` |
| 02 | `02_count_alleles.cmd` | `scripts/count_alleles.sh` | 1-10 | `02_counts/` |

```bash
cd 04_ase_allele_counts
for H in fh1 fh2 mh1 mh2; do
  J=$(sbatch --parsable 01_sites.cmd "$H")
  sbatch --dependency=afterok:${J} 02_count_alleles.cmd "$H"
done

# or without Slurm, one haplotype after the other:
./run_haplotype.sh fh1
```

Software (lmod): `bcftools/1.22`, `samtools/1.22.1`.

### 01 - Site list (one job per haplotype)

`sites.sh <hap>` extracts the SNPs of the target regions per individual with
`bcftools query -T targets.bed` and classifies them in
`sites_classify.awk`:

- **Role `test`**: heterozygous genotype (`0/1`). Each criterion is a
  separate 0/1 column (`f_gq f_dp f_ad f_ab f_paralog`); `pass` = all met.
  Sites with `pass=0` stay in the table and are counted in the filter log.
- **Role `calib`**: homozygous genotype (`0/0` or `1/1`), GQ and DP
  threshold, paralog flag 0, and at least one other individual is
  heterozygous with `pass=1` at the same SNP. Column `absent_allele` (ALT for
  `0/0`, REF for `1/1`).
- **`./.` is not `0/0`**: missing genotypes are discarded and counted.
- **Multiallelic positions** (more than one VCF record after
  `bcftools norm -m -any`) are discarded per individual and counted as
  `n_multiallelic_pos`. The genotype is not reconstructed.

Thresholds (`00_config.sh`): `SITE_MIN_GQ=20`, `SITE_MIN_DP=8`,
`SITE_MIN_AD=2`, DNA allele balance between `SITE_AB_MIN=0.3` and
`SITE_AB_MAX=0.7`, paralog flag 0.

**Strata** per site, checked in this order (first hit wins):

| Stratum | Criterion |
|---|---|
| `nested_gene` | inside another gene model nested in the target region, +- `NESTED_PAD` (1000 bp) |
| `exon` | otherwise: inside an exon interval of the target gene |
| `intron` | otherwise: inside the gene span |
| `flank` | otherwise (the target region is the gene locus +- `PAD` of the RNA-seq configuration) |

Coordinate bases: `targets.bed` and `exons.bed` are 0-based half-open, a
1-based VCF position `pos` hits an interval if `start < pos <= end`;
`genes.tsv` and `nested_genes.tsv` are 1-based inclusive.

Output per individual: `<hap>_<dna_id>_sites.tsv` (21 columns),
`<hap>_<dna_id>_mpileup.tsv` (`contig pos`), `<hap>_<dna_id>_alleles.tsv`
(`contig pos ref,alt`; only `pass=1`), plus per haplotype
`<hap>_sites_filterlog.tsv` (16 criteria per individual) and
`<hap>_nested_genes.tsv`.

### 02 - Allele counts (array 1-10 per haplotype)

`count_alleles.sh <hap> [index]` counts the RNA reads per site **directly
from `bcftools mpileup` (`FORMAT/AD`), without `bcftools call`**: no genotype
is estimated, reads are counted at given positions for given alleles.
Counting is done twice, without and with duplicates
(`dupmode` = `nodup` | `withdup`).

Filters: `-q RNA_MIN_MQ` (20; STAR assigns MAPQ 255 to unique and 0-3 to
multi-mapped reads), `-Q RNA_MIN_BQ` (20), depth cap `RNA_MAX_DEPTH`
(10000), `-I` skips indels, `-B` switches BAQ off (the sites are
DNA-validated SNPs; the partial BAQ of bcftools depends on the pileup depth
and would make the depth non-monotonic between the duplicate modes). Before
counting, the script checks that `mpileup.tsv` and `alleles.tsv` have the
same length and that all `@RG` `SM` values of the BAM are exactly the
`rna_id`.

Output: `<hap>_<dna_id>_counts.tsv` with 10 columns
`contig pos ref alt dupmode dp ad_ref ad_alt ad_other measured`
(`measured=0`: no mpileup record, filled with `dp=0`; `ad_other` = sum of
the other ALT alleles without `<*>`), the VCFs `_nodup.vcf.gz` /
`_withdup.vcf.gz` (+ `.csi`) and the mpileup logs. A `<hap>_<dna_id>_counts.note`
is written if the site list or the mpileup stream is empty.

The array index is `line in individuals.tsv - 1`. **The array range
`--array=1-10` must match `EXPECT_N_IND`**; the worker checks the index
against the table and aborts otherwise.

## Individuals

`data/individuals.tsv` (header `dna_id rna_id sex`) maps the 10 individuals
with DNA-seq and RNA-seq data to each other (5 male, 5 female). `dna_id` is
the sample name in the DNA VCF, `rna_id` the RNA-seq sample (BAM
`<rna_id>.SR.bam`).

## DNA_AVAILABLE switch

`DNA_AVAILABLE` (in `00_config.sh`) is `yes` for all four haplotypes. With
`DNA_AVAILABLE=no`, step 01 writes only `<hap>_nested_genes.tsv` and the
marker `01_sites/DNA_PENDING`, and step 02 exits with 0 without counting.

## Limitations

- Reference bias is not removed (no WASP filter).
- MADS-23 is a tandem pair; despite MQ >= 20 and the paralog flag, a residual
  risk of misassigned reads remains. Flank sites are treated as UTR of the
  target gene, which is not proven.
- At about 13x DNA coverage the GQ, DP and AD thresholds remove a large part
  of the sites.
