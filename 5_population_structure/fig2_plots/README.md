# Generate population structure metrics

### 0. prepare `data/` directory
- weighted FST values from `population_fst/` (`weighted_fst.tsv`)
- sample coordinates `coordinates.txt` (included in repo)
- sample info `fig2_sample_info.tsv` (included in repo)
- a shapefile of the Taxus baccata distribution `Taxus_baccata_shp` (see `03.Map_plot.R`)


`01.Taxus.IBD.R` creates identity-by-distance plots
`02.PCA_plot.R` creates PCA plots
`03.Map_plot.R` creates a distribution map
`04.patch.them.R` creates the combined Fig 2. Note that this script uses the R objects of the subfigures, so use this in the same R session.

