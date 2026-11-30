# 07_go_ora - GO terms over-represented among haplotype-specific genes

For each haplotype assembly, tests which GO terms are over-represented among
the genes that occur only in this haplotype, i.e. genes that liftoff could
not map to any of the three other haplotype assemblies. The test is an
over-representation analysis (ORA, hypergeometric test,
`clusterProfiler::enricher()`) on gene level against all GO-annotated genes of
the same haplotype. There are no expression values involved, so a ranked
gene-set analysis (GSEA) is not possible.

The pipeline is independent of pipelines 01-06.

## Inputs

| Input | Location | Used in |
|---|---|---|
| Haplotype-specific genes, one ID (`g<N>`) per line | `data/<hap>_unique_genes.txt` (in this repository) | 01 (check), 03 |
| liftoff results between the four haplotypes | `CORE_GENES_DIR` (`config/paths.sh`) | 01 only |
| GO annotation of the gene models (EnTAP, contaminants removed): `query_sequence`, `go_id`, `go_term`, `category` | `<REF_SRC_DIR>/<hap>_annotated_without_contam_gene_ontology_terms.tsv` (`config/paths.sh`, `config/haplotypes.sh`) | 02 |

The gene lists in `data/` are the only data stored in the repository. Step 01
re-derives them from the liftoff results and aborts if they differ; it is
needed only to document and check their origin, steps 02-04 do not depend on
it.

### Haplotype-specific genes

liftoff was run for every pair of haplotypes with default thresholds
(alignment coverage `-a` and sequence identity `-s` of 0.5) and
`-exclude_partial`; results in `CORE_GENES_DIR/<x>_vs_<y>.0.5/`. A gene of
haplotype `<x>` is haplotype-specific if it is in
`<x>_annotation_list_genes.renamed.txt` but in none of the three lists
`<x>_vs_<y>_mapped.genes.list.txt`. IDs are compared as whole lines and
renamed from `gene_<N>` to `g<N>`, the ID of the gene models and the GO
annotation.

| Haplotype | Genes | Mapped to at least one other haplotype | Haplotype-specific |
|---|---|---|---|
| fh1 | 35060 | 34786 | 274 |
| fh2 | 39283 | 39055 | 228 |
| mh1 | 33907 | 33686 | 221 |
| mh2 | 36096 | 35908 | 188 |

Two earlier versions of these lists are **not** used:

- `genome_analyses/haplotype_specific_gene_list/unique_genes.gtf` selected the
  gene models with `grep -f <gene list>` without word boundaries, so the ID
  `g152` also selected `g1520`-`g1529` and `g15200`-`g15299`. It contains
  696 / 1764 / 540 / 228 genes (fh1 / fh2 / mh1 / mh2) instead of
  274 / 228 / 221 / 188; every additional gene is such a prefix match.
- `core_genes/m2_vs_f1.0.5/unique.genes.to.m2.0.5.threshold.txt` (374 genes)
  was derived from the comparisons with f1 and m1 only and lacks the one with
  f2. The lists of f1, f2 and m1 in the same directories are identical to
  `data/`.

## Steps

| Step | Wrapper | Worker | Output |
|---|---|---|---|
| 01 | `01_unique_genes.cmd <hap>` | `scripts/unique_genes.sh` | `<hap>/01_unique_genes/` |
| 02 | `02_go_tables.cmd <hap>` | `scripts/go_tables.sh` -> `scripts/go_tables.R` | `<hap>/02_go_tables/` |
| 03 | `03_ora.cmd <hap>` | `scripts/ora.sh` -> `scripts/ora.R` | `<hap>/03_ora/` |
| 04 | `04_compare.cmd` | `scripts/ora_compare.sh` -> `scripts/ora_compare.R` | `04_compare/` |
| 05 | `05_emap_figure.cmd` | `scripts/emap_figure.sh` -> `scripts/emap_figure.R` | `05_emap_figure/` |
| 06 | `06_supplementary_table.cmd` | `scripts/supplementary_table.sh` -> `scripts/supplementary_table.R` | `06_supplementary_table/` |

Results are written to `${RESULTS_ROOT}/07_go_ora/`. Step 03 needs step 02
of the same haplotype, steps 04 and 05 need step 03 of all four haplotypes.
Step 06 needs only `data/` and the gene models.

```bash
cd 07_go_ora
J=""
for H in fh1 fh2 mh1 mh2; do
  sbatch 01_unique_genes.cmd "$H"
  J2=$(sbatch --parsable 02_go_tables.cmd "$H")
  J3=$(sbatch --parsable --dependency=afterok:${J2} 03_ora.cmd "$H")
  J="${J:+${J}:}${J3}"
done
sbatch --dependency=afterok:${J} 04_compare.cmd
sbatch --dependency=afterok:${J} 05_emap_figure.cmd
sbatch 06_supplementary_table.cmd

# or directly:
for H in fh1 fh2 mh1 mh2; do
  bash scripts/unique_genes.sh "$H"; bash scripts/go_tables.sh "$H"; bash scripts/ora.sh "$H"
done
bash scripts/ora_compare.sh
bash scripts/emap_figure.sh
bash scripts/supplementary_table.sh
```

Software (lmod): `R/4.5.0` (steps 02-06). R packages from `R_LIBS_USER_DIR`:
clusterProfiler 4.16.0, enrichplot 1.28.4, data.table 1.18.4, ggplot2 4.0.3,
stringr 1.6.0; step 05 also ggrepel, patchwork 1.3.2, igraph, ragg 1.5.0 and
systemfonts (exact versions in `go_emap_figure_params.tsv`).

### 01 - Haplotype-specific genes (`unique_genes.sh <hap>`)

Derives the list as described above, writes
`<hap>_unique_genes.txt` and `<hap>_unique_genes_counts.tsv`
(`n_genes`, `n_mapped_to_any_other`, `n_unique`) and compares the list
byte by byte with `data/<hap>_unique_genes.txt`. Aborts if a mapped gene is
not in the gene list of the haplotype or if the two lists differ.

### 02 - GO tables (`go_tables.sh <hap>`)

Reduces the EnTAP GO annotation from transcript to gene level
(`g<N>.t<M>` -> `g<N>`) and removes duplicate term-gene pairs, so every gene
counts once per term regardless of its number of isoforms. Writes
`<hap>_go_term2gene.tsv.gz` (`go_id`, `gene_id`) and `<hap>_go_terms.tsv`
(`go_id`, `go_term`, `category`). Aborts if a transcript ID does not match
`g<N>.t<M>` or a GO term has more than one name or category.

| Haplotype | Annotated transcripts | Genes (= universe) | GO terms |
|---|---|---|---|
| fh1 | 18319 | 13882 | 11588 |
| fh2 | 17778 | 13610 | 11498 |
| mh1 | 17875 | 13737 | 11759 |
| mh2 | 18383 | 14128 | 11567 |

The three GO ontologies (biological process, molecular function, cellular
component) are tested together; the result tables carry the ontology in the
column `category`.

### 03 - ORA (`ora.sh <hap>`)

`enricher()` with gene list = `data/<hap>_unique_genes.txt`, universe = all
genes of `<hap>_go_term2gene.tsv.gz`, Benjamini-Hochberg correction and the
term size limits `ORA_MIN_GS_SIZE` / `ORA_MAX_GS_SIZE` (10 / 500 genes in the
universe, the `enricher()` defaults). Haplotype-specific genes without a GO
annotation are not in the universe and do not take part in the test.

A term passes the filter if

| Criterion | Parameter (default) |
|---|---|
| `p.adjust <` | `ORA_PADJ` (0.05) |
| `Count >=` (distinct haplotype-specific genes in the term) | `ORA_MIN_COUNT` (1) |
| `FoldEnrichment >=` (= GeneRatio / BgRatio) | `ORA_MIN_FOLD_ENRICHMENT` (empty = no filter) |

`GeneRatio` is not offered as a filter: its denominator is the number of
annotated haplotype-specific genes, which differs between the haplotypes, so
a fixed threshold would not mean the same in all four. Parameters can be set
in the environment, e.g. `ORA_PADJ=0.01 ORA_MIN_COUNT=5 bash scripts/ora.sh fh1`.

Output per haplotype:

- `<hap>_go_ora_all.tsv` / `.rds`: all tested terms
- `<hap>_go_ora_filtered.tsv` / `.rds`: terms passing the filter
- `<hap>_go_ora_dotplot.pdf/.png` (top `ORA_SHOW_CATEGORY` = 20 terms, if at
  least one term passes) and `<hap>_go_ora_emapplot.pdf/.png` (enrichment
  map, if at least two terms pass)
- `<hap>_go_ora_params.tsv`: parameters, gene counts
  (`n_unique_genes`, `n_unique_genes_go_annotated`, `n_universe`,
  `n_terms_tested`, `n_terms_pass`) and package versions

Results with the default filter:

| Haplotype | Haplotype-specific genes | of these GO-annotated | Terms tested | Terms with `p.adjust < 0.05` |
|---|---|---|---|---|
| fh1 | 274 | 123 | 963 | 19 |
| fh2 | 228 | 96 | 826 | 32 |
| mh1 | 221 | 91 | 923 | 0 |
| mh2 | 188 | 79 | 739 | 43 |

### 04 - Comparison (`ora_compare.sh`)

Dot plot of the filtered terms of all haplotypes side by side
(`clusterProfiler::merge_result()`) and the filtered terms of all haplotypes
in one long table (`all_haplotypes_go_ora_filtered.tsv`, column
`haplotype`). Haplotypes without any passing term are left out of the plot
and named in the log. Only GO term IDs are compared between haplotypes; gene
IDs are haplotype-specific (`g100` of fh1 and `g100` of mh1 are unrelated).

### 05 - Enrichment-map figure (`emap_figure.sh`)

One enrichment map per haplotype with at least two filtered terms, side by
side in one row (panels a, b, c, ...; currently a = fh1, b = fh2, c = mh2;
mh1 has no filtered term and gets no panel). Format 180 x 95 mm
(`EMAP_WIDTH_MM`, `EMAP_HEIGHT_MM`), PDF (cairo) and PNG (600 dpi, ragg),
font DejaVu Sans as in `06_figure` (incl. its italic face via
`06_figure/fonts/fonts.conf`).

| Element | Meaning | Parameter (default) |
|---|---|---|
| node | one of the terms with the smallest `p.adjust` (ties: p value, term ID) | `EMAP_SHOW_CATEGORY` (15) |
| node fill | −log10 `p.adjust`; one scale for all panels, from the filter threshold to the smallest `p.adjust` of all panels | |
| node size | `Count`; one scale for all panels | |
| edge | Jaccard index of the gene sets of two terms (haplotype-specific genes in the term, column `geneID`) ≥ threshold; width = index | `EMAP_MIN_SIMILARITY` (0.2) |
| layout | Kamada-Kawai (`igraph::layout_with_kk`), scaled to the panel | |
| labels | GO term names, wrapped after `EMAP_LABEL_WIDTH` (22) characters, placed with ggrepel | `EMAP_SEED` (1) |

Similarity, threshold and layout follow `enrichplot::emapplot()` (default of
`pairwise_termsim()`), but the network is drawn directly with ggplot2 so that
the scales are shared and the font is fixed. The panel subtitle states how
many of the filtered terms are shown. Also written: the plotted nodes with
their layout (`go_emap_figure_nodes.tsv`), the edges
(`go_emap_figure_edges.tsv`) and the parameters
(`go_emap_figure_params.tsv`).

Distances in the layout have no meaning beyond connectivity; edges only
reflect shared genes among the haplotype-specific genes, not the GO
hierarchy.

### 06 - Supplementary Table 3 (`supplementary_table.sh`)

All rows of the gene models (`GTF_SRC`, `config/haplotypes.sh`) of the
haplotype-specific genes in `data/`, haplotypes in the order fh1, fh2, mh1,
mh2, rows in GTF order. The gene ID of every row is parsed (gene rows: `g309`,
transcript rows: `g309.t1`, all other rows: `gene_id "g309"`) and compared as
a whole string; the step aborts unless every listed gene has exactly one gene
row. The contig prefix is replaced by the assembly label (`B236-h1-1` ->
`Tb_female-h1-1`); contigs without the prefix (`h1tg002190l`, fh1, gene
`g35056`) keep their name.

| Haplotype | Genes | Transcripts | Rows |
|---|---|---|---|
| fh1 | 274 | 382 | 5684 |
| fh2 | 228 | 321 | 5227 |
| mh1 | 221 | 302 | 5017 |
| mh2 | 188 | 278 | 4503 |

Two files with the same rows: `supplementary_table_s3.tsv` (GTF values
unchanged) and `supplementary_table_s3_excel.txt` in the layout of the Excel
text export of the earlier table (CRLF, score with decimal comma and without
trailing zeros, attribute column in double quotes). Title line: `S3_TITLE`.

The earlier version of the table (`6_supplementary_tables_2026_10_14_s3.txt`)
was a copy of `unique_genes.gtf` and therefore contained the `grep -f` prefix
matches (3228 instead of 911 genes, see above). With
`S3_OLD_TABLE=<old table> bash scripts/supplementary_table.sh` the step
checks that the new table is exactly the old table restricted to the
haplotype-specific genes, and writes the removed genes to
`supplementary_table_s3_removed_genes.tsv` (column `prefix_match`). For the
table of 2026-10-14: 422 / 1536 / 319 / 40 genes removed, all prefix matches;
`supplementary_table_s3_excel.txt` is byte-identical to the old file without
these rows.

## Limitations

- The test treats genes as independent. Haplotype-specific genes are often
  tandem copies of one gene family; such a cluster can produce a strongly
  significant term on its own (fh2: all 12 genes of "pectinesterase
  activity" are `g12656`-`g12676`). The `geneID` column of the result tables
  shows this.
- Fewer than half of the haplotype-specific genes have a GO annotation
  (79-123 per haplotype); the results describe only this part.
- "Haplotype-specific" depends on the liftoff thresholds (0.5); a gene
  present in a diverged copy in another haplotype can count as specific.
