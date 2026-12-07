### plot Hi-C heatmaps in SV regions to validate inversion status on chr8 and chr3

Hi-C contact data was prepared as described in `note.md` for the three largest SVs found with SyRI

1. prepare `data/` directory:
- multi-cooler files of the chromosomes harboring the SVs (see `note.md`) (prepared with cooler 0.10.4)
- bed file containing coordinates of gaps in the assemblies (e.g., `B236-h1-8.gaps.bed`)
- coordinates of regions of interest (i.e., sensible zoom on the SV instead of plotting the whole chromosome) (e.g., `coords/B236-h1-8.bed`)
- bed file containing SV coordinates ("data/top3_largest_SVs.bed", output ofv the SyRI analysis)

2. Prepare plotting coordinates.
For chromosome 3 and 8, the SVs in SyRI are between haplotypes of the same sample.

```
awk -v OFS="\t" '{if(substr($1,1,4) == substr($4,1,4)){print $1, $2, $3, (substr($1,7,1) == 1)? "+" : "-"}}' data/top3_largest_SVs.bed > data/inversions.bed
```

For chr8, a second, smaller inversion is located directly adjacent to a large one.
It's coordinates were looked up in the complete SyRI table and manually added.
The direction (+ or -) is the opposite compared to the large inversion:
```
B236-h1-8   381082886   394641131   -
B236-h2-8   386891019   400195202   +
B346-h1-8   379632145   391121107   -
B346-h2-8   373254198   386785053   + 
```

3. `figure_hic.R` generates plots