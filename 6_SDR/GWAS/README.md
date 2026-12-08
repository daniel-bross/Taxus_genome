## GWAS to determine sex-associated SNPs in Taxus

0. prepare `data/` directory
- VCF files with SNPs that should be analyzed for SDR analyses (ending with `sdr.vcf.gz`)
- VCF file containing SNPs for population structure (ending with `popstruct.vcf.gz`)
- phenotype info (`phenotypes.fam`, included in the repo)

1. convert VCF to plink PED binary format
Run `01_convert_vcf.cmd`

2. PCA with filtered SNPs
Run `02_pca.cmd`

3. Build a relationship matrix
Run `03_build_relmat.cmd`

4. Fit the genotypes to a linear mixed model
Run `04_fit_lmm.cmd`

The results are stored in `results/lmm_results/`

5. PCA overview figure (Supplementary Fig. 5)
Run `pca_viz.cmd`

6. QQ plot (Supplementary Fig. 9)
```
HAP=<target haplotype>
bash gwas_qq_log.sh
```

Fig 4 script containing the 