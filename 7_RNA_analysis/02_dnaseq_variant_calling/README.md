# 02 DNA-seq variant calling

Targeted joint variant calling (SNPs and indels) from whole-genome DNA-seq
data of 10 *Taxus baccata* individuals (5 male, 5 female) at four gene loci,
separately against each of the four haplotype assemblies (`fh1`, `fh2`,
`mh1`, `mh2`):

| Role | Gene | fh1 | fh2 | mh1 | mh2 |
|---|---|---|---|---|---|
| candidate | AGL11 (agamous-like MADS-box protein AGL11) | g34939 | g39147 | g33788 | g35956 |
| candidate | MADS-box transcription factor 23 (a) | g8053 | g8929 | g7748 | g8131 |
| candidate | MADS-box transcription factor 23 (b) | g8054 | g8937 | g7749 | g8132 |
| control | alpha-1,2-mannosyltransferase | g1446 | g1607 | g1389 | g1463 |

The gene IDs are resolved at run time from the unfiltered DEG table of
pipeline 01 (column 5 `SeqSearch_Description`: `AGL11` by name, the two
MADS-23 paralogs by accession `XP_057841514`, the control by accession
`XP_057818641`) and checked against the expected IDs in
`config/haplotypes.sh` (`GENE_AGL11`, `GENE_MADS`, `GENE_CTRL`); any mismatch
aborts. Each gene locus (union of all transcripts) is called with 10 kb
flanks on each side (`PAD`), clipped at contig ends.

The outputs used downstream are the filtered VCFs (`<hap>_filtered.vcf.gz`,
`<hap>_snps.vcf.gz`) and the per-variant annotation table
(`<hap>_variant_annotation.tsv`), read by `04_ase_allele_counts`,
`05_allele_fraction` and `06_figure`. `06_figure` also re-uses the calling
and filter parameters of this configuration and the median depth of
`<hap>_filtered.vcf.gz` for the paralog flag of the pyrophosphatase locus.

## Steps

| Step | Slurm wrapper | Worker (`scripts/`) | Array | Result |
|---|---|---|---|---|
| 01 | `01_prepare_reference.cmd` | `prepare_reference.sh` | - | reference symlink and `.fai` |
| 02 | `02_target_regions.cmd` | `target_regions.sh` | - | `data/<hap>_targets.bed`, `data/<hap>_exons.bed`, `data/<hap>_genes.tsv` |
| 03 | `03_subset_bams.cmd` | `subset_bams.sh` | 1-10 (one task per individual) | subset BAMs of the target loci, SM set to the individual ID, CSI index |
| 05 | `05_call_variants.cmd` | `call_variants.sh` | - | raw VCF (bcftools mpileup, call, norm) |
| 06 | `06_filter_variants.cmd` | `filter_variants.sh` | - | filtered VCF, split into SNPs and indels |
| 07 | `07_per_gene_vcfs.cmd` | `per_gene_vcfs.sh` | - | per-gene VCFs, variant annotation table with paralog flag |

There is no step 04; the step numbers are kept so that the result
sub-directories keep their names. Step 02 reads the `.fai` written by step
01, so step 01 has to run first.

### Running with Slurm

Submit from this directory, one haplotype at a time, each step after the
previous one has finished (or chain them with `--dependency=afterok`):

```bash
cd 02_dnaseq_variant_calling
for HAP in fh1 fh2 mh1 mh2; do
  j1=$(sbatch --parsable 01_prepare_reference.cmd "${HAP}")
  j2=$(sbatch --parsable --dependency=afterok:${j1} 02_target_regions.cmd "${HAP}")
  j3=$(sbatch --parsable --dependency=afterok:${j2} 03_subset_bams.cmd   "${HAP}")
  j5=$(sbatch --parsable --dependency=afterok:${j3} 05_call_variants.cmd "${HAP}")
  j6=$(sbatch --parsable --dependency=afterok:${j5} 06_filter_variants.cmd "${HAP}")
  sbatch --dependency=afterok:${j6} 07_per_gene_vcfs.cmd "${HAP}"
done
```

Resources (per job): step 01 and 02 1 CPU / 2 GB, step 03 4 CPUs / 4 GB per
array task, step 05 4 CPUs / 8 GB, steps 06 and 07 1 CPU / 4 GB. The
default partition is sufficient. `--array=1-10` in `03_subset_bams.cmd` must
match the number of individuals in `data/samples.tsv`; the wrapper aborts
otherwise.

### Running without Slurm

```bash
./run_haplotype.sh fh1    # steps 01-03, 05-07
./run_haplotype.sh fh2
./run_haplotype.sh mh1
./run_haplotype.sh mh2
```

`run_haplotype.sh` holds a lock directory (`<results>/<hap>/.run.lock`) for
the duration of the run and rejects a second concurrent run for the same
haplotype. It does not protect against `.cmd` jobs started in parallel for
the same haplotype.

## Inputs

All paths are set in `config/paths.sh` and `config/haplotypes.sh`.

- **Reference assembly** (`REF_FASTA_SRC`, used as `SRC_FASTA`) and **gene
  models** (`GTF_SRC`, used as `SRC_GTF`) per haplotype. If no `.fai` exists
  next to the FASTA, step 01 creates one with `samtools faidx` (takes a few
  minutes for ~10 Gbp). The number of contigs is checked against
  `EXPECT_N_CONTIGS` (fh1 408, fh2 266, mh1 100, mh2 87).
- **Duplicate-marked whole-genome DNA-seq BAMs** (`DNA_BAM_SRC_DIR`, used as
  `BAM_SRC_DIR`): `<lib>_MKDUP.bam` with a `.csi` index, one per individual
  and haplotype assembly (bwa-mem2 2.2.1 alignments, Picard/GATK
  MarkDuplicates). The mh1 BAMs were delivered separately from those of the
  other three haplotypes and were duplicate-marked with MarkDuplicates 3.4.0
  instead of 3.1.0 (aligner and samtools versions are identical). Because
  `bcftools mpileup` skips DUP-flagged reads by default, duplicate marking
  determines which reads enter the calling; the difference applies equally
  to all ten mh1 individuals.
- **DEG table of pipeline 01** (run1 = June harvest):
  `${EXPR_RESULTS}/<HapDir>/run1/03_deseq2/TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv`
  (`DEG_TABLE`). Only columns 1 (`gene_id`) and 5 (`SeqSearch_Description`)
  are used, to resolve the target genes and their product descriptions.
- **`data/samples.tsv`** (metadata, tab-separated, one row per individual;
  the row order defines the sample order in all VCFs):

  | Column | Content |
  |---|---|
  | `individual` | individual ID; equals the `DS` tag of the read groups in the source BAMs (checked in step 03) and becomes the sample name in the VCFs |
  | `lib` | DNA library ID; source BAM file name `<lib>_MKDUP.bam` |
  | `sex` | `male` or `female` |
  | `expect_sm` | `SM` tag (sequencing sample ID) in the source BAM header; checked in step 03 before SM is replaced by `individual` |

  It was compiled once from the sample sheet of the DNA-seq sample set
  (individual ID, sex, DNA library ID; rows without a DNA library dropped)
  and the read-group headers of the source BAMs (`SM`, cross-checked against
  `DS`). The sample sheet itself is not part of this repository.

`data/<hap>_targets.bed`, `data/<hap>_exons.bed` and `data/<hap>_genes.tsv`
are written by step 02 and are kept in the repository for reference.

## Outputs

Below `${RESULTS_ROOT}/02_dnaseq_variant_calling/<hap>/`:

| Directory | Files |
|---|---|
| `01_ref/` | `<hap>.fa` (symlink to the assembly), `<hap>.fa.fai` |
| `03_subset/` | `<individual>.bam`, `<individual>.bam.csi` |
| `05_raw_vcf/` | `<hap>_raw.vcf.gz` (+ `.csi`), `<hap>_raw.stats.txt` |
| `06_filtered_vcf/` | `<hap>_filtered.vcf.gz`, `<hap>_snps.vcf.gz`, `<hap>_indels.vcf.gz` (each + `.csi`, `.stats.txt`) |
| `07_per_gene_vcf/` | `<gene>_snps.vcf.gz`, `<gene>_indels.vcf.gz` (+ `.csi`), `<hap>_variant_annotation.tsv` |

In this directory (`data/`):

- `<hap>_targets.bed`: contig, start (0-based), end, gene; gene locus plus
  `PAD` on each side.
- `<hap>_exons.bed`: contig, start (0-based), end, transcript; all exons of
  all transcripts of the four genes.
- `<hap>_genes.tsv`: `gene contig start end strand span role product`
  (1-based, inclusive; `role` = `candidate` | `control`).
- `<hap>_bam_list.txt`: list of subset BAMs for `bcftools mpileup`, written
  by step 05 (absolute paths, not versioned).

`<hap>_variant_annotation.tsv` has one row per variant and the columns
`gene type contig pos ref alt qual n_called n_het dp paralog in_exon
transcript` (`type` = `snps` | `indels`; `n_called` = genotypes that are not
missing; `n_het` = heterozygous genotypes among them; `dp` = INFO/DP;
`paralog` = 0/1, see below; `in_exon` = 0/1 with the first overlapping
transcript in `transcript`, `-` otherwise).

## Parameters (`00_config.sh`)

| Parameter | Value | Meaning |
|---|---|---|
| `PAD` | 10000 | flank per side around each gene locus (bp) |
| `MIN_MQ` | 20 | `mpileup --min-MQ`; strict because collapsed paralogs in the highly repetitive genome produce false heterozygosity |
| `MIN_BQ` | 20 | `mpileup --min-BQ` |
| `MAX_DEPTH` | 1000 | `mpileup --max-depth` and `--max-idepth` |
| `MIN_QUAL` | 20 | variants with `QUAL < 20` are removed |
| `MIN_DP` | 5 | genotypes with `FORMAT/DP < 5` are set to missing (`+setGT`); not higher, because a hemizygous locus carries only about half of the ~13x coverage |
| `MAX_FMISSING` | 1.0 | variants with `F_MISSING >= 1.0` (no called genotype at all) are removed |
| `PARALOG_MIN_HET_FRAC` | 0.9 | paralog flag: `n_het / n_called >= 0.9` |
| `PARALOG_DP_FACTOR` | 1.5 | paralog flag: `dp >= 1.5 x` median INFO/DP of `<hap>_filtered.vcf.gz` |
| `PARALOG_MIN_CALLED_FRAC` | 0.8 | paralog flag: `n_called / (number of individuals) >= 0.8` |
| `THREADS` | 4 | `samtools view -@`, `bcftools mpileup --threads` |

Calling: `bcftools mpileup --annotate FORMAT/AD,FORMAT/DP,FORMAT/SP,INFO/AD`
(BAQ active, indels called) `| bcftools call --multiallelic-caller
--variants-only --format-fields GQ | bcftools norm --multiallelics -any
--rm-dup exact`, diploid. A variant is flagged as paralog-suspect
(`paralog = 1`) only if all three paralog conditions hold; flagged variants
are kept.

## Software

lmod modules (loaded by the workers): `samtools/1.22.1`, `bcftools/1.22`,
`htslib/1.22.1`. All VCF and BAM indices are CSI (`bcftools index -c`,
`samtools index -c`), because contigs exceed the BAI limit of 2^29 bp.
