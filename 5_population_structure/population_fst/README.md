# Population structure analysis for natural populations based in Tb_female_h1

This pipeline generates statistics for the samples from autochthonous populations:
- nucleotide diversity (π)
- fixation index (Hudson's *F*<sub>ST</sub>, see https://github.com/cademirch/clam/issues/30)

0. prepare input files in `data/`:
- a csi-indexed VCF file with SNPs filtered for population structure analysis (`<assembly_name>_SNPs.vcf.gz`)
- subdirectory containing mapping .bam files, i.e., results from `4_WGS_read_processing\08_mark_duplicates.cmd` (`<assembly_name>_mappings/`)
- a text file containing population metadata (`popfile.tsv`, included in the repo)

1. Generate depth files (htslib/1.23.1, d4tools/0.3.11)

Run `sbatch 01_get_d4_depth.cmd`
Note: The depth file script produces the same files as `6_SDR\pi_fst_analysis\01_get_d4_depth.cmd`.

2. Generate zarr archive with callable loci (clam/1.1.4)

Run `02_create_callables.cmd`

3. Calculate statistics (clam/1.1.4)

Run `03_calc_stats.cmd`