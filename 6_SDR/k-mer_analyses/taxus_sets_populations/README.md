# qualitative k-mer analysis of sets to detect sex-enriched k-mers in population sets

1. preparations:
    - put the [BiTUGA repo](https://github.com/JMittelbach/BiTUGA/) in the working directory
    - collect fastq files in a subdiretory called `data/fastq/`
    - collect metadata in a [trait info file for BiTUGA](https://github.com/JMittelbach/BiTUGA/blob/main/trait_info_example.tsv) in `data/trait_info.tsv`
    
2. generate population sets and link all their short read files into separate numbered dirs in data/ (the order does not matter)
```
# Poland
L131056
L131057
L131058
L131059
L131060
L131061
L131062
L131063
L149236
L149237
L149238
L149239

# Eddigehausen
L149244
L149245
L149246
L149247
L149248
L149249
L149250
L149251
L149252
L149253

# Lengenberg
L149254
L149255
L149256
L149257
L149258
L149259
L149260
L149261
L149262
L149263

# Paterzell
L149264
L149265
L149266
L149267
L149268
L149269
L149270
L149271
L149272
L149273

# Gößweinstein
L149274
L149275
L149276
L149277
L149278
L149279
L149280
L149281
L149282
L149283

# Dermbach
L149284
L149285
L149286
L149287
L149288
L149289
L149290
L149291
L149292
L149293
```

3. Run BiTUGA pass I 
Run `01_bituga_build_db.cmd`

4. Run BiTUGA pass II
Run `02_bituga_filter.cmd`

5. Summarize results
Run `03_summarize_results.cmd`