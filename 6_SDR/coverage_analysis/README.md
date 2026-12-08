# Coverage analysis to find hemizygous regions in WGS mappings of 50 female and 50 male samples

0. prepare `data/` directory
- mapping files for each assembly in `data/${assembly}_mappings`
- phenotype data in a tsv file `sample_list.tsv` (included in repo)

1. `01_get_coverage.cmd` reads depth information for 100 bp windows across the entire genome

2. `02_parquet.cmd` converts depth information into parquet archives

3. `03_test_regions.cmd` analyzes windows
