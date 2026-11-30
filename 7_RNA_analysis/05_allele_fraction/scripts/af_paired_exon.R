#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: Paired allele-frequency figure for EXON SNPs: per individual the
#          DNA and the RNA distribution stand directly next to each other,
#          and every single SNP is connected between both by a line. Only
#          SNPs measured in DNA AND in RNA of the same individual are shown -
#          for every point the figure shows on the left what is in the
#          genome and on the right what of it arrives in the transcript.
#          Descriptive; it is not a statistical test.
# Author:  Malte Mader
# Input:   1 hap              haplotype (fh1 | fh2 | mh1 | mh2)
#          2 af_long.tsv      long table of step 01 of this pipeline
#          3 out_dir          output directory (must exist)
#          4 individuals.tsv  dna_id, rna_id, sex
#          5 params_base.tsv  key/value from af_paired_exon.sh
# Output:  <out_dir>/<hap>_paired_exon_<var>.png / .pdf
#          <out_dir>/<hap>_paired_exon_<var>_plotted.tsv  plotted rows
#          <out_dir>/<hap>_paired_exon_<var>_filter.tsv   filter balance per step
#          <out_dir>/<hap>_paired_exon_<var>_params.tsv   parameters + versions
#          <var> = "hetDNA"/"allGT" (depending on PE_DNA_GT) plus
#          "_cov<PE_MIN_COV>". Variants therefore do NOT overwrite each other.
# Steps:   1. read parameters, individuals and long table
#          2. stratum exon; RNA only in duplicate mode PE_DUPMODE; af
#             defined; ad_ref + ad_alt >= PE_MIN_COV (default 10) - the SAME
#             threshold for BOTH data types
#          2b. DNA genotype in PE_DNA_GT (default "0/1" = heterozygous)
#          3. SNP identity = individual + gene + contig + pos. Only identities
#             present in DNA AND RNA after step 2 remain (inner join).
#             Duplicate rows per identity are an abort reason, not a silent
#             "first one wins".
#          4. build x positions: individuals grouped by sex, two slots per
#             individual (DNA left, RNA right)
#          5. draw: connecting lines per SNP, points, and a box only where
#             there are MORE than PE_MIN_N_BOX points (default > 3)
# Coordinates: contig/pos are used only as KEYS, no arithmetic - the long
#          table holds 1-based VCF positions, both data types come from the
#          same site list of the ASE pipeline and hence from the same contig
#          name space. A break of the name space would show as an empty
#          join; step 3 then aborts.
# Ploidy:  PE_DNA_GT (default "0/1") keeps only SNPs that are HETEROZYGOUS in
#          the DNA genotype. The filter is on the genotype itself, not on the
#          role: "test"/"calib" of the ASE pipeline coincide with it (test =
#          0/1, calib = 0/0 or 1/1), but the role is a convention of that
#          pipeline and the genotype is the observation itself.
#          The filter acts on BOTH data types: the RNA rows of the long table
#          carry in gt the DNA genotype of the same site, not a genotype
#          called from the RNA. With homozygous DNA only one allele is
#          present in the genome; the RNA allele frequency of such sites
#          measures the noise floor, not the expression, and sticks to 0 or 1.
#          The genotype is normalised before the comparison ("|" -> "/",
#          alleles sorted) so that a phased or reversed genotype (0|1, 1/0)
#          does not drop out silently. "./." has already been removed in
#          step 01 and would not be heterozygous here anyway.
#          PE_DNA_GT="" draws all genotypes.
# Font:    PE_FONT_FAMILY (default "DejaVu Sans"); if it is missing on the
#          node, the script aborts instead of silently falling back to
#          another font (see AF_FONT_FAMILY in 00_config.sh).
# Tools:   R 4.5.0, ggplot2, ragg, systemfonts from R_LIBS_USER
# Modules: R/4.5.0
# Usage:   Rscript af_paired_exon.R fh1 <af_long.tsv> <out_dir> \
#            <individuals.tsv> <params_base.tsv>
#          (normally via scripts/af_paired_exon.sh <hap>)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5)
  stop("Usage: af_paired_exon.R <hap> <af_long.tsv> <out_dir> <individuals.tsv> <params_base.tsv>")
hap <- args[1]; long_tsv <- args[2]; out_dir <- args[3]; ind_tsv <- args[4]; params_base <- args[5]
for (f in c(long_tsv, ind_tsv, params_base)) if (!file.exists(f)) stop("input missing: ", f)
if (!dir.exists(out_dir)) stop("output directory missing: ", out_dir)

# Read everything as character; convert only the named columns to numbers.
# type.convert would read an allele column that holds only "T" as logical.
rd <- function(f, num = character(0)) {
  x <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE,
                  colClasses = "character", na.strings = c("NA", ""))
  for (k in num) {
    if (!k %in% names(x)) stop(sprintf("%s: column %s missing", basename(f), k))
    x[[k]] <- as.numeric(x[[k]])
  }
  x
}
wr <- function(df, name) {
  p <- file.path(out_dir, name)
  write.table(df, p, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  message(sprintf("[%s] written: %s (%d rows)", hap, p, nrow(df)))
}

# --- Parameters -------------------------------------------------------------
pb <- rd(params_base)
if (!all(c("key", "value") %in% names(pb))) stop("params_base needs the columns key and value")
P <- as.list(setNames(pb$value, pb$key))
need <- function(k) { v <- P[[k]]; if (is.null(v) || is.na(v) || !nzchar(v)) stop("parameter missing: ", k); trimws(v) }

min_cov    <- as.numeric(need("PE_MIN_COV"))     # threshold on ad_ref + ad_alt
min_n_box  <- as.numeric(need("PE_MIN_N_BOX"))   # box only for MORE points than this
dupmode    <- need("PE_DUPMODE")                 # RNA duplicate mode
roles      <- trimws(strsplit(need("PE_ROLES"), ",")[[1]])
# PE_DNA_GT may be empty (= no genotype filter), therefore not via need().
dna_gt_raw <- if (is.null(P[["PE_DNA_GT"]]) || is.na(P[["PE_DNA_GT"]])) "" else trimws(P[["PE_DNA_GT"]])
dna_gt     <- if (nzchar(dna_gt_raw)) trimws(strsplit(dna_gt_raw, ",")[[1]]) else character(0)
gene_order <- trimws(strsplit(need("PE_ROLE_ORDER"), ",")[[1]])
font_family_cfg <- need("PE_FONT_FAMILY")
if (!is.finite(min_cov) || min_cov < 0)   stop("PE_MIN_COV unusable: ", P[["PE_MIN_COV"]])
if (!is.finite(min_n_box) || min_n_box < 0) stop("PE_MIN_N_BOX unusable: ", P[["PE_MIN_N_BOX"]])

# --- Font -------------------------------------------------------------------
# systemfonts IS the font lookup of ragg. fontconfig answers every request
# with SOME font; therefore the returned name is checked against the
# requested one, otherwise the run would silently fall back to a substitute.
for (pkg in c("systemfonts", "ragg"))
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package ", pkg, " missing (R_LIBS_USER=", Sys.getenv("R_LIBS_USER"), ")")
node <- Sys.info()[["nodename"]]
fi <- systemfonts::font_info(family = font_family_cfg, bold = FALSE, italic = FALSE)
if (!identical(tolower(fi$family[1]), tolower(font_family_cfg)))
  stop(sprintf("font family '%s' missing on %s; fontconfig returns '%s' (%s). Abort instead of silent fallback.",
               font_family_cfg, node, fi$family[1], fi$path[1]))
if (!file.exists(fi$path[1])) stop("font file missing: ", fi$path[1])
font_family <- fi$family[1]
message(sprintf("[%s] font '%s' on %s: %s", hap, font_family, node, fi$path[1]))

# --- Individuals ------------------------------------------------------------
ind <- rd(ind_tsv)
for (k in c("dna_id", "rna_id", "sex")) if (!k %in% names(ind)) stop("individuals.tsv: column ", k, " missing")
if (anyDuplicated(ind$dna_id)) stop("individuals.tsv: dna_id not unique")
bad_sex <- setdiff(unique(ind$sex), c("female", "male"))
if (length(bad_sex)) stop("individuals.tsv: unknown sex: ", paste(bad_sex, collapse = ", "))

# --- Long table -------------------------------------------------------------
num_cols <- c("pos", "dp", "ad_ref", "ad_alt", "ad_other", "n_use", "af")
d <- rd(long_tsv, num = num_cols)
for (k in c("datatype", "dna_id", "sex", "gene", "gene_role", "stratum", "role",
            "dupmode", "contig"))
  if (!k %in% names(d)) stop("af_long: column ", k, " missing")

# Counter-check: n_use of the long table IS ad_ref + ad_alt. If that no
# longer holds, the threshold below measures something else than announced.
cov <- d$ad_ref + d$ad_alt
mismatch <- which(!is.na(d$n_use) & !is.na(cov) & d$n_use != cov)
if (length(mismatch))
  stop(sprintf("af_long: n_use differs from ad_ref+ad_alt in %d rows (first row %d)",
               length(mismatch), mismatch[1] + 1L))
d$cov <- cov

# Normalise the genotype: phased/unphased and allele order must not decide
# membership. 0|1, 1/0 and 0/1 are the same state.
gt_norm <- function(gt) {
  g <- gsub("|", "/", gt, fixed = TRUE)
  vapply(strsplit(g, "/", fixed = TRUE), function(a) {
    if (any(is.na(a)) || !length(a)) return(NA_character_)
    paste(sort(a), collapse = "/")
  }, character(1))
}
d$gt_norm <- gt_norm(d$gt)

fl <- data.frame(step = character(0), datatype = character(0), n = integer(0))
add <- function(step, x) {
  for (dt in c("DNA", "RNA"))
    fl <<- rbind(fl, data.frame(step = step, datatype = dt, n = sum(x$datatype == dt)))
}
add("00_long_table", d)

d <- d[d$stratum == "exon", ];                       add("01_stratum_exon", d)
d <- d[d$datatype == "DNA" | d$dupmode == dupmode, ]; add("02_dupmode", d)
d <- d[d$role %in% roles, ];                          add("03_role", d)
if (length(dna_gt)) {
  wanted <- unique(gt_norm(dna_gt))
  present <- unique(d$gt_norm)
  if (!any(wanted %in% present))
    stop(sprintf("PE_DNA_GT=%s matches no genotype of the table (present: %s)",
                 dna_gt_raw, paste(sort(present), collapse = ", ")))
  d <- d[!is.na(d$gt_norm) & d$gt_norm %in% wanted, ]
}
add("03b_dna_genotype", d)
d <- d[!is.na(d$af), ];                               add("04_af_defined", d)
d <- d[d$cov >= min_cov, ];                           add("05_cov_threshold", d)
if (!nrow(d)) stop("no rows left after the filters")

# --- Pairing DNA <-> RNA ----------------------------------------------------
# Key deliberately WITH gene: overlapping gene models (MADS-23 a/b) share
# positions, and then the SNP belongs to both facets.
d$snp <- paste(d$dna_id, d$gene, d$contig, d$pos, sep = "|")
for (dt in c("DNA", "RNA")) {
  dd <- d[d$datatype == dt, ]
  if (anyDuplicated(dd$snp))
    stop(sprintf("%s: key individual|gene|contig|pos not unique (e.g. %s)",
                 dt, dd$snp[anyDuplicated(dd$snp)]))
}
paired <- intersect(d$snp[d$datatype == "DNA"], d$snp[d$datatype == "RNA"])
d <- d[d$snp %in% paired, ];                          add("06_paired_dna_rna", d)
if (!nrow(d)) stop("no SNP is present in both DNA and RNA - check the contig name space")

# --- Axes -------------------------------------------------------------------
gene_map <- unique(d[, c("gene", "gene_role")])
unknown <- setdiff(gene_map$gene_role, gene_order)
if (length(unknown)) stop("gene role not in PE_ROLE_ORDER: ", paste(unknown, collapse = ", "))
d$gene_f <- factor(d$gene_role, levels = gene_order)

# Individuals: female first, then male, within a block by dna_id.
ind <- ind[order(factor(ind$sex, levels = c("female", "male")), ind$dna_id), ]
GAP <- 0.9   # gap between the sex blocks
ind$x <- seq_len(nrow(ind)) + (ind$sex == "male") * GAP
d$x_ind <- ind$x[match(d$dna_id, ind$dna_id)]
if (anyNA(d$x_ind)) stop("dna_id of the long table missing in individuals.tsv")

OFF <- 0.20  # offset of DNA/RNA from the centre of the individual
d$x <- d$x_ind + ifelse(d$datatype == "DNA", -OFF, OFF)
d$datatype_f <- factor(d$datatype, levels = c("DNA", "RNA"))

# --- Boxes and n labels -----------------------------------------------------
grp <- interaction(d$gene_f, d$dna_id, d$datatype_f, drop = TRUE)
n_by <- table(grp)
d$n_grp <- as.integer(n_by[as.character(grp)])
d_box <- d[d$n_grp > min_n_box, ]   # "more than 3 data points" -> strict >

# n label: ONE number per individual and gene, centred between the two
# slots. The pairing forces n(DNA) = n(RNA); two numbers would be the same
# number twice. The equality is checked - if it were violated, the inner
# join above would not have worked and the lines would lead nowhere.
cnt <- aggregate(list(n = d$snp),
                 by = list(gene_f = d$gene_f, dna_id = d$dna_id,
                           datatype = d$datatype, x_ind = d$x_ind),
                 FUN = length)
w <- reshape(cnt, idvar = c("gene_f", "dna_id", "x_ind"), timevar = "datatype",
             direction = "wide")
unbalanced <- w[is.na(w$n.DNA) | is.na(w$n.RNA) | w$n.DNA != w$n.RNA, ]
if (nrow(unbalanced))
  stop(sprintf("n(DNA) != n(RNA) in %d groups (e.g. %s / %s) - the join is not paired",
               nrow(unbalanced), unbalanced$dna_id[1], as.character(unbalanced$gene_f[1])))
lab <- data.frame(gene_f = w$gene_f, x = w$x_ind, n = w$n.DNA)

# Sex bands per panel: the blocks are the same in every panel.
blocks <- do.call(rbind, lapply(split(ind, ind$sex), function(b)
  data.frame(sex = b$sex[1], xmin = min(b$x) - 0.5, xmax = max(b$x) + 0.5)))
blocks$xmid <- (blocks$xmin + blocks$xmax) / 2

Y_LAB <- -0.075   # n label below the data axis
Y_SEX <-  1.09    # sex label above

col_dt <- c(DNA = "#0072B2", RNA = "#D55E00")

theme_set(theme_bw(base_size = 10, base_family = font_family))

p <- ggplot() +
  geom_rect(data = blocks[blocks$sex == "male", ],
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            fill = "grey55", alpha = 0.10, inherit.aes = FALSE) +
  geom_vline(xintercept = blocks$xmax[blocks$sex == "female"],
             colour = "grey55", linewidth = 0.3) +
  # Connecting line per SNP: DNA point -> RNA point of the same individual
  geom_line(data = d, aes(x = x, y = af, group = snp),
            colour = "grey35", linewidth = 0.25, alpha = 0.40) +
  geom_boxplot(data = d_box,
               aes(x = x, y = af, group = interaction(x, gene_f), colour = datatype_f),
               width = 0.30, outlier.shape = NA, fill = NA, linewidth = 0.45) +
  geom_point(data = d, aes(x = x, y = af, colour = datatype_f),
             size = 1.2, alpha = 0.70) +
  geom_text(data = lab, aes(x = x, y = Y_LAB, label = n), size = 2.1,
            family = font_family, colour = "grey30") +
  geom_text(data = blocks, aes(x = xmid, y = Y_SEX, label = sex), size = 3,
            family = font_family, colour = "grey25") +
  facet_grid(. ~ gene_f) +
  scale_colour_manual(values = col_dt, name = NULL) +
  scale_x_continuous(breaks = ind$x, labels = ind$dna_id,
                     expand = expansion(add = 0.55)) +
  scale_y_continuous(limits = c(Y_LAB - 0.03, Y_SEX + 0.04),
                     breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  labs(x = NULL, y = "Allele frequency (ad_alt / (ad_ref + ad_alt))",
       title = sprintf("%s - allele frequency of paired exon SNPs, DNA vs RNA", hap),
       subtitle = sprintf(paste0("only SNPs measured in DNA AND RNA of the same individual; ",
                                 "stratum exon; ad_ref+ad_alt >= %g; %s; RNA mode %s. ",
                                 "Line = one SNP. Box for more than %g points. Number below the axis = n per individual."),
                          min_cov,
                          if (length(dna_gt)) sprintf("DNA genotype %s (heterozygous)", paste(dna_gt, collapse = "/"))
                          else "all DNA genotypes",
                          dupmode, min_n_box)) +
  theme(legend.position = "top",
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.background = element_rect(fill = "grey92", colour = "grey60"),
        plot.subtitle = element_text(size = 7.5, colour = "grey25"))

# Variant label in the file name: versions that differ in the genotype
# filter OR the coverage threshold lie side by side and do not overwrite
# each other; both are therefore part of the name.
variant <- sprintf("%s_cov%g", if (length(dna_gt)) "hetDNA" else "allGT", min_cov)
png_file <- file.path(out_dir, sprintf("%s_paired_exon_%s.png", hap, variant))
pdf_file <- file.path(out_dir, sprintf("%s_paired_exon_%s.pdf", hap, variant))
ggsave(png_file, p, device = ragg::agg_png, width = 15, height = 6, units = "in",
       dpi = 200, bg = "white")
ggsave(pdf_file, p, device = cairo_pdf, width = 15, height = 6, units = "in", bg = "white")
message(sprintf("[%s] figure: %s", hap, png_file))

# --- Logs -------------------------------------------------------------------
out_cols <- c("datatype", "dna_id", "rna_id", "sex", "gene", "gene_role", "stratum",
              "role", "dupmode", "contig", "pos", "ref", "alt", "gt", "dp",
              "ad_ref", "ad_alt", "cov", "af", "snp", "x", "n_grp")
wr(d[order(d$gene_f, d$sex, d$dna_id, d$contig, d$pos, d$datatype), intersect(out_cols, names(d))],
   sprintf("%s_paired_exon_%s_plotted.tsv", hap, variant))
wr(fl, sprintf("%s_paired_exon_%s_filter.tsv", hap, variant))
wr(rbind(pb,
         data.frame(key = c("R_version", "ggplot2_version", "ragg_version",
                            "systemfonts_version", "node", "font_family_effective",
                            "font_file", "date", "n_snp_paired", "variant"),
                    value = c(R.version.string,
                              as.character(packageVersion("ggplot2")),
                              as.character(packageVersion("ragg")),
                              as.character(packageVersion("systemfonts")),
                              node, font_family, fi$path[1],
                              format(Sys.Date()), as.character(length(paired)),
                              variant))),
   sprintf("%s_paired_exon_%s_params.tsv", hap, variant))
