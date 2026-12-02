# Generate population structure metrics

### 0. prepare `data/` directory
- weighted FST values `weighted_fst.tsv` (output from `population_fst/`, see `figure_source_data/fig_2`)
- sample coordinates `coordinates.txt` (included in repo, see `figure_source_data/fig_2`)
- sample info `fig2_sample_info.tsv` (included in repo, see `figure_source_data/fig_2`)
- a shapefile of the Taxus baccata distribution `Taxus_baccata_shp` (see `03.Map_plot.R`)


`01.Taxus.IBD.R` creates an identity-by-distance plot
`02.PCA_plot.R` createsa  PCA plot
`03.Map_plot.R` creates a distribution map
`04.patch.them.R` creates the combined Fig 2. Note that this script uses the R objects of the subfigures, so use this in the same R session.
