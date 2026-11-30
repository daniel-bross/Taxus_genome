## qualitataive k-mer analysis of WGS data from Ginkgo biloba to detect sex-specific k-mers

1. preparations:
    - put the [BiTUGA repo](https://github.com/JMittelbach/BiTUGA/) in the working directory
    - collect fastq files in a subdiretory called `data/fastq/`
    - collect metadata in a [trait info file for BiTUGA](https://github.com/JMittelbach/BiTUGA/blob/main/trait_info_example.tsv) in `data/ginkgo_trait_info.tsv` (included in the repository)

2. Run BiTUGA pass I (see `01_bituga_build_db.cmd`)

3. Run BiTUGA pass II (see `02_bituga_filter.cmd`)

4.  Generate source data table for figures
```
mkdir -p results/summary
grep -H '^post_bias_' results/filter_*/results/statistics/kmer_candidates.txt | sed -e 's/:/\t/' -e 's/^results\/filter_//' -e 's/\/results\/statistics\/kmer_candidates.txt//' -e 's/post_bias_//' > results/summary/filter_series_biased_k-mer_counts.tsv
```
