# 03 RNA-seq BAM processing

Prepares the RNA-seq alignments of the four target regions for the allele
counting of `04_ase_allele_counts`: the STAR BAMs of pipeline 01 are reduced
to the target loci, duplicate-marked per library, merged per individual and
split at N CIGAR operators. The pipeline runs independently against each of
the four haplotype assemblies of *Taxus baccata*
(`fh1`, `fh2` = female haplotypes 1/2, `mh1`, `mh2` = male haplotypes 1/2).

RNA was sequenced from two harvests of the same 23 plants: run1 (June, 23
samples) and run2 (July, 21 samples; BK_27 and BK_30 are missing). Steps 03
and 04 process each run BAM separately (44 units, one library each, so that
duplicate marking is library-aware); **step 05 merges the June and July BAMs
of each individual into one BAM** (both harvests share the genotype of the
plant, merging doubles the depth). The SM tag is harmonised to the individual
(`BK_<n>`) in step 03 for this purpose.

## Target regions

The target genes are resolved at run time from the unfiltered DGE result
table of the haplotype
(`${EXPR_RESULTS}/<HapDir>/run1/03_deseq2/TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv`,
pipeline 01), column `SeqSearch_Description`:

| Role | Selector | Hits |
|---|---|---|
| candidate AGL11 | `AGL11` (name) | 1 |
| candidates MADS-23 (a), (b) | `XP_057841514` (accession) | 2 |
| negative control (alpha-1,2-mannosyltransferase) | `XP_057818641` (accession) | 1 |

AGL11 is selected by name because its best-hit accession differs between
haplotypes (`XP_047962899` in mh1, `XP_042031789` otherwise); the description
"MADS-box transcription factor 23" matches 8 to 10 genes per haplotype, so
MADS-23 is selected by accession. The resolved IDs are compared with
`GENE_AGL11`, `GENE_MADS`, `GENE_CTRL` from `config/haplotypes.sh`; any
mismatch aborts step 02.

| Gene | fh1 | fh2 | mh1 | mh2 |
|---|---|---|---|---|
| AGL11 | g34939 | g39147 | g33788 | g35956 |
| MADS-23 (a) | g8053 | g8929 | g7748 | g8131 |
| MADS-23 (b) | g8054 | g8937 | g7749 | g8132 |
| Mannosyltransferase | g1446 | g1607 | g1389 | g1463 |

Each region is the whole gene locus (all transcripts, including introns) plus
`PAD` = 1000 bp on each side, clipped at the contig ends: 623-732 kb per
haplotype.

## Steps

The haplotype is a script argument; every step runs once per haplotype. Each
`.cmd` wrapper calls exactly one worker in `scripts/`.

| No. | Slurm wrapper | Worker | Array | Result |
|---|---|---|---|---|
| (once) | - | `scripts/make_sample_lists.sh` | - | `data/subset_units.tsv`, `data/samples_individuals.txt`, `data/sample_sex.tsv` |
| 01 | `01_prepare_reference.cmd` | `prepare_reference.sh` | - | reference symlink, `.fai`, `.dict` |
| 02 | `02_target_regions.cmd` | `target_regions.sh` | - | `data/<hap>_targets.bed`, `_exons.bed`, `_genes.tsv` |
| 03 | `03_subset_bams.cmd` | `subset_bams.sh` | 1-44 | BAMs reduced to the target loci, SM = individual |
| 04 | `04_mark_duplicates.cmd` | `mark_duplicates.sh` | 1-44 | duplicates marked per run library |
| 05 | `05_merge_samples.cmd` | `merge_samples.sh` | 1-23 | one BAM per individual (June + July merged) |
| 06 | `06_split_n_cigar.cmd` | `split_n_cigar.sh` | 1-23 | N CIGARs split, intron overhangs clipped |

Each step needs the result of the previous step for the same haplotype
(step 02 reads the `.fai` written by step 01); the four haplotypes are
independent of each other. The array sizes 44 and 23 correspond to the line
counts of `data/subset_units.tsv` and `data/samples_individuals.txt`.

### Commands

From this directory (`03_rnaseq_bam_processing/`):

```bash
# once, haplotype-independent (the result is part of the repository)
scripts/make_sample_lists.sh

# Slurm: one step after the other, for all four haplotypes
for h in fh1 fh2 mh1 mh2; do sbatch 01_prepare_reference.cmd $h; done
for h in fh1 fh2 mh1 mh2; do sbatch 02_target_regions.cmd    $h; done
for h in fh1 fh2 mh1 mh2; do sbatch 03_subset_bams.cmd       $h; done
for h in fh1 fh2 mh1 mh2; do sbatch 04_mark_duplicates.cmd   $h; done
for h in fh1 fh2 mh1 mh2; do sbatch 05_merge_samples.cmd     $h; done
for h in fh1 fh2 mh1 mh2; do sbatch 06_split_n_cigar.cmd     $h; done

# without Slurm: steps 01-06 sequentially for one haplotype
./run_haplotype.sh fh1
./run_haplotype.sh fh2
./run_haplotype.sh mh1
./run_haplotype.sh mh2
```

The wrappers use the default partition. Slurm log files
(`<step>-<jobid>.out/.err`) are written to the submit directory.
`run_haplotype.sh` holds a lock directory `${OUT_BASE}/.run.lock` while it
runs; after a crash of the node it has to be removed by hand.

## Inputs

| Input | Source |
|---|---|
| genome FASTA and its `.fai` | `REF_FASTA_SRC` (`config/haplotypes.sh`). The `.fai` is taken from next to the FASTA, else from next to the file a symlinked FASTA points to, else built with `samtools faidx` |
| gene models (GTF) | `GTF_SRC` (`config/haplotypes.sh`) |
| DGE result table (June harvest) | `${EXPR_RESULTS}/<HapDir>/run1/03_deseq2/TaxGen_DGE_data_anno_sorted_Female_vs_Male.tsv` (pipeline 01) |
| STAR BAMs with CSI index | `${MAPPING_ROOT}/<HapDir>/run{1,2}/01_mapping/<sample>/<sample>_Aligned.sortedByCoord.out.bam` (pipeline 01) |
| STAR output names per run | `metadata/rna_run1/output_names.txt`, `metadata/rna_run2/output_names.txt` |
| sex per individual | `metadata/rna_sample_sheet.tsv` (columns `rna_sample_id`, `sex`) |

`<HapDir>` = `FemaleHap1 | FemaleHap2 | MaleHap1 | MaleHap2`. All paths are
set in `config/paths.sh` and `config/haplotypes.sh`.

## Outputs

Small tables in this directory (versioned, regenerated by the pipeline):

| File | Content |
|---|---|
| `data/subset_units.tsv` | 44 lines: run, STAR output name, individual |
| `data/samples_individuals.txt` | 23 individuals (`BK_<n>`) |
| `data/sample_sex.tsv` | 23 lines: individual, `male`/`female` |
| `data/<hap>_targets.bed` | 4 target regions (gene locus +- `PAD`), 0-based half-open, column 4 = gene |
| `data/<hap>_exons.bed` | exons of all transcripts of the target genes, column 4 = transcript |
| `data/<hap>_genes.tsv` | gene, contig, start, end, strand, span, product (1-based) |

Large files below `${RESULTS_ROOT}/03_rnaseq_bam_processing/<hap>/`:

| Directory | Content |
|---|---|
| `01_ref/` | `<hap>.fa` (symlink), `<hap>.fa.fai`, `<hap>.dict` |
| `03_subset/` | `<name>.subset.bam` (+ `.csi`), 44 |
| `04_markdup/` | `<name>.markdup.bam` (+ `.csi`), `<name>.dup_metrics.txt`, 44 |
| `05_merged/` | `<individual>.merged.bam` (+ `.csi`), 23 |
| `06_splitncigar/` | `<individual>.SR.bam` (+ `.csi`), 23 - input of `04_ase_allele_counts` |

`06_figure` re-uses `01_ref/`, `data/subset_units.tsv` and the settings
`MAP_SRC_DIR`, `PAD`, `JAVA_MEM`, `PICARD_JAR`, `MOD_PICARD`, `MOD_GATK` to
process the pyrophosphatase 4 region in the same way.

## Parameters (`00_config.sh`)

| Variable | Value | Meaning |
|---|---|---|
| `PAD` | 1000 | flank added on each side of the gene locus (bp) |
| `JAVA_MEM` | 4g | JVM heap of GATK and Picard |
| `EXPECT_AGL11`, `EXPECT_MADS`, `EXPECT_CTRL` | from `config/haplotypes.sh` | expected target genes (step 02 aborts on mismatch) |
| `EXPECT_DICT_SQ` | 408 / 266 / 100 / 87 | expected contigs in the sequence dictionary (fh1 / fh2 / mh1 / mh2) |

Fixed tool settings: `samtools view -M -L` (step 03), Picard MarkDuplicates
with default settings (step 04), `samtools merge -c -p` (step 05), GATK
SplitNCigarReads with `-L <targets.bed> --process-secondary-alignments true`
(step 06).

## Software

lmod modules, loaded by the workers with explicit versions:
`samtools/1.22.1`, `picard/3.1.0` (called as `java -jar ${PICARD_JAR}`, with
`PICARD_JAR` derived from the module name and `PICARD_JAR_BASE` in
`config/paths.sh`), `GATK/4.4.0.0`. Text processing uses standard awk, sort,
cut and join.

## Technical notes

- **CSI instead of BAI.** The assemblies contain 11 contigs longer than
  512 Mb (the longest 1054 Mb), beyond what a BAI index can address. GATK and
  Picard read CSI but cannot write it, and an enabled BAI output leaves a
  0-byte BAM. Therefore Picard runs with `CREATE_INDEX=false`, GATK with
  `--create-output-bam-index false --create-output-bam-md5 false`, and all
  indexing is done with `samtools index -c`.
- **Atomic outputs.** Every worker writes its result to a temporary name,
  checks it (read counts, SM/LB tags, @RG lines, no remaining N CIGARs, ...)
  and only then renames it to the final name, so an interrupted run never
  leaves a truncated file at the final name.
- **Duplicate marking on the subset.** MarkDuplicates only sees the reads of
  the target regions, not the whole genome.
