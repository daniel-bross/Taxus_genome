# Genotype analysis of Taxus genome assemblies using SNP data and CLAM
generates statistics for 10kb genomic windows:
- nucleotide diversity (pi)
- fixation index (Hudson's Fst, see https://github.com/cademirch/clam/issues/30)
- heterozgygosity (not used further)

input files expected in `data/` (prefixed with haplotype name):
- one filtered csi-indexed VCF file per assembly (`<assembly_name>_SNPs.vcf.gz`)
- subdirectories containing mapping .bam files, i.e., results from `4_WGS_read_processing\08_mark_duplicates.cmd` (`<assembly_name>_mappings/`)

1. Generate depth files (htslib/1.23.1, d4tools/0.3.11)

Run `01_get_d4_depth.cmd`

2. Generate callable loci file

Run `02_create_callables.cmd`

3. Calculate statistics

Run `03_calc_stats.cmd`

the results are stored in `results/stats/`