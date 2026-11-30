# ---------------------------------------------------------------------------
# Purpose: Publication figure for ONE haplotype (panels a-j):
#            a, b  volcano female vs male, June (run1) and July (run2)
#            c-f   normalized read counts per month (x) and sex (colour) for
#                  AGL11, Pyrophosphatase 4, MADS23-1, MADS23-2
#            g-j   ALT allele fraction of exonic SNPs (DNA and RNA, mean over
#                  individuals) on a compressed genomic axis, below it the
#                  gene model - only the exons that contain SNPs
# Author:  Malte Mader
# Input:   Rscript figure_haplotype.R <params.tsv>
#          params.tsv (key/value) is written by figure_haplotype.sh; it holds
#          all paths (DESeq2 tables, vsd objects, sample sheet, paired exonic
#          SNPs, exons, gene spans) and the figure parameters
# Output:  <FIG_DIR>/<hap>_figure.pdf / .png
#          <FIG_DIR>/<hap>_figure_counts.tsv    normalized counts (c-f)
#          <FIG_DIR>/<hap>_figure_af.tsv        plotted AF means (g-j)
#          <FIG_DIR>/<hap>_figure_windows.tsv   exon windows shown (g-j)
#          <FIG_DIR>/<hap>_figure_af_snp_counts.tsv  paired exonic SNPs per gene x sex
#          <FIG_DIR>/<hap>_figure_params.tsv    parameters + versions
# Steps:   1. Read parameters, check the font - regular and italic face
#             (stop instead of a silent fallback, as af_paired_exon.R)
#          2. a, b: DESeq2 result (unshrunken MLE log2 fold change),
#             -log10(padj); significant = padj < FIG_PADJ and |LFC| > FIG_LFC
#          3. c-f: raw counts / sizeFactor of the vsd object of the run.
#             These are exactly the size factors DESeq2 used (after the
#             prevalence filter); re-estimating them on the unfiltered count
#             table would give different factors. Linear y axis, upper limit
#             per panel.
#          4. g-j: paired exonic SNPs (af_paired_exon.R, variant
#             hetDNA_cov10) averaged over individuals per gene and position;
#             exons of all transcripts merged into one model, only exons with
#             a SNP shown, placed side by side ("//" = omitted sequence)
#          5. patchwork layout, PDF (cairo) and PNG (ragg)
#          Font, theme, colours, exon axis and gene model come from
#          figure_common.R (same directory), which figure_individuals.R
#          uses as well.
# Tools:   R 4.5.0; ggplot2, patchwork, ggrepel, SummarizedExperiment,
#          scales, ragg, systemfonts
# Modules: R/4.5.0 (R_LIBS_USER from R_LIBS_USER_DIR, config/paths.sh)
# Usage:   bash 06_figure/scripts/figure_haplotype.sh fh1
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
# Shared building blocks (font, theme, exon axis, gene model) sit next to
# this script; Rscript names its own path only in --file=.
src_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(src_dir, "figure_common.R"))
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: figure_haplotype.R <params.tsv>")
pb <- read.delim(args[1], colClasses = "character", na.strings = character(0))
P <- as.list(setNames(pb$value, pb$key))
need <- function(k) { v <- P[[k]]; if (is.null(v) || !nzchar(v)) stop("Parameter missing: ", k); v }
opt  <- function(k) { v <- P[[k]]; if (is.null(v)) "" else v }

hap      <- need("HAP")
out_dir  <- need("FIG_DIR")
padj_cut <- as.numeric(need("FIG_PADJ"))
lfc_cut  <- as.numeric(need("FIG_LFC"))
exon_pad <- as.numeric(need("FIG_EXON_PAD"))
axis_digits <- as.integer(need("FIG_AXIS_DIGITS"))
tick_min_frac <- as.numeric(need("FIG_TICK_MIN_FRAC"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
for (pkg in c("ggrepel", "SummarizedExperiment", "scales", "ragg", "systemfonts"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package missing: ", pkg)

# Target genes in panel order (figure_common.R).
genes <- target_genes(need("GENE_AGL11"), need("GENE_MADS"), opt("GENE_PPA"))
genes$label_f <- factor(genes$label, levels = genes$label)
# Sex whose SNPs are shown in g-j (FIG_AF_SEX, "label=sex;...").
sx <- strsplit(strsplit(need("FIG_AF_SEX"), ";")[[1]], "=")
sx <- setNames(trimws(sapply(sx, `[`, 2)), trimws(sapply(sx, `[`, 1)))
if (!setequal(names(sx), genes$label)) stop("FIG_AF_SEX must name exactly these genes: ", paste(genes$label, collapse = ", "))
if (!all(sx %in% c("female", "male"))) stop("FIG_AF_SEX: only female/male allowed")
genes$af_sex <- unname(sx[genes$label])

# --- 1. Font ---------------------------------------------------------------
# Check and constants (colours, theme, display names) in figure_common.R.
font <- fig_font(need("FIG_FONT_FAMILY"))
FONT <- font$family
theme_pub <- make_theme_pub(FONT)

# --- 2. Volcano ------------------------------------------------------------
read_res <- function(dir) {
  f <- file.path(dir, "TaxGen_DGE_data_Female_vs_Male.tsv")
  x <- read.delim(f, check.names = FALSE)
  x <- x[!is.na(x$padj) & !is.na(x$log2FoldChange), ]
  x$y <- -log10(x$padj)
  x$class <- ifelse(x$padj < padj_cut & x$log2FoldChange >  lfc_cut, "female",
             ifelse(x$padj < padj_cut & x$log2FoldChange < -lfc_cut, "male", "ns"))
  x$label <- genes$label[match(x$gene_id, genes$id)]
  x
}
res <- list(June = read_res(need("DESEQ_JUNE_DIR")), July = read_res(need("DESEQ_JULY_DIR")))
xlim_v <- c(-1, 1) * ceiling(max(abs(unlist(lapply(res, `[[`, "log2FoldChange")))))
ylim_v <- c(0, max(unlist(lapply(res, `[[`, "y"))) * 1.08)
xlim_p <- xlim_v * 1.04                        # visible range a, b
ylim_p <- c(0, ylim_v[2] * 1.02)

SIG_PT <- 2.4   # point size of significant genes; ring of the target genes equally large
volcano <- function(x, month, tag) {
  x <- x[order(x$class != "ns"), ]                       # significant genes on top
  lab <- x[!is.na(x$label), ]
  # Points the labels have to avoid: everything above half the significance
  # threshold (the dense ns cloud below is left out, otherwise ggrepel would
  # handle ~21 000 obstacles). Non-target points carry "".
  rep_d <- x[!is.na(x$label) | x$y > -log10(padj_cut) / 2, ]
  rep_d$rl <- ifelse(is.na(rep_d$label), "", rep_d$label)
  span_x <- diff(xlim_v); span_y <- diff(ylim_v)
  # Nudge direction: low-lying target genes (bottom quarter) far outwards
  # horizontally - nudged upwards, their segment would cross that of the
  # next higher gene; genes at the top edge downwards; all others obliquely
  # outwards and upwards.
  low <- rep_d$y < 0.25 * ylim_v[2]; top <- rep_d$y > 0.8 * ylim_v[2]
  rep_d$nx <- ifelse(rep_d$rl == "", 0, sign(rep_d$log2FoldChange) * ifelse(low, 0.20, 0.10) * span_x)
  rep_d$ny <- ifelse(rep_d$rl == "" | low, 0, ifelse(top, -1, 1) * 0.06 * span_y)
  ggplot(x, aes(log2FoldChange, y)) +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_point(aes(colour = class, size = class), alpha = 0.85, stroke = 0) +
    scale_size_manual(values = c(female = SIG_PT, male = SIG_PT, ns = 0.6), guide = "none") +
    geom_point(data = lab, shape = 21, size = SIG_PT, stroke = 0.35, colour = "black", fill = NA) +
    # Labels avoid all points above the significance line (not only the four
    # target genes) and are pushed outwards: male-biased genes to the upper
    # left, female-biased genes to the upper right.
    ggrepel::geom_text_repel(data = rep_d, aes(label = rl), size = (BASE - 1) / .pt, family = FONT,
                             nudge_x = rep_d$nx, nudge_y = rep_d$ny,
                             min.segment.length = 0, segment.size = 0.25, box.padding = 0.4,
                             point.padding = 0.25, point.size = SIG_PT, force = 3, force_pull = 0.5,
                             xlim = xlim_p, ylim = c(0.03 * ylim_p[2], ylim_p[2]),
                             max.overlaps = Inf, max.iter = 20000, seed = 1) +
    scale_colour_manual(name = NULL, values = col_sex, breaks = c("female", "male"),
                        labels = c("female-biased", "male-biased")) +
    guides(colour = guide_legend(override.aes = list(size = SIG_PT + 0.5))) +
    # Limits via coord_cartesian instead of scale limits: otherwise ggplot
    # drops a label pushed outwards as "outside the scale".
    scale_x_continuous(breaks = scales::breaks_pretty(5)) +
    coord_cartesian(xlim = xlim_p, ylim = ylim_p, expand = FALSE) +
    labs(x = expression(log[2]~fold~change~(female/male)), y = expression(-log[10]~italic(P)[adj]),
         # Title is the month only, legend without title. The assembly is in
         # the file name, the number of significant genes in
         # <hap>_figure_params.tsv.
         title = month, tag = tag) +
    theme_pub + theme(legend.position = "right")
}
p_a <- volcano(res$June, "June", "a")
p_b <- volcano(res$July, "July", "b")

# --- 3. Normalized counts --------------------------------------------------
sheet <- read.delim(need("RNA_SAMPLE_SHEET"), check.names = FALSE)
names(sheet)[1:3] <- c("individual_id", "rna_sample_id", "sex")
norm_counts <- function(dir, month) {
  cnt <- read.delim(file.path(dir, "TaxGen_count_data_Female_Male.tsv"), check.names = FALSE)
  vsd <- readRDS(file.path(dir, "TaxGen_vsd_Female_vs_Male.rds"))
  sf <- SummarizedExperiment::colData(vsd)$sizeFactor
  names(sf) <- colnames(vsd)
  if (is.null(sf) || anyNA(sf)) stop(dir, ": vsd without sizeFactor")
  smp <- setdiff(names(cnt), "gene_id")
  if (!setequal(smp, names(sf))) stop(dir, ": samples differ between count table and vsd")
  ids <- genes$id[nzchar(genes$id)]
  miss <- setdiff(ids, cnt$gene_id)
  if (length(miss)) stop(dir, ": gene(s) missing in the count table: ", paste(miss, collapse = ", "))
  sub <- cnt[match(ids, cnt$gene_id), ]
  do.call(rbind, lapply(seq_len(nrow(sub)), function(i) data.frame(
    gene_id = sub$gene_id[i], sample = smp, month = month,
    raw = as.numeric(sub[i, smp]), size_factor = unname(sf[smp]),
    norm = as.numeric(sub[i, smp]) / unname(sf[smp]))))
}
cnt <- rbind(norm_counts(need("DESEQ_JUNE_DIR"), "June"), norm_counts(need("DESEQ_JULY_DIR"), "July"))
cnt$sex <- sheet$sex[match(cnt$sample, sheet$rna_sample_id)]
if (anyNA(cnt$sex)) stop("Sample without sex in the sample sheet: ", paste(unique(cnt$sample[is.na(cnt$sex)]), collapse = ", "))
cnt$label <- genes$label[match(cnt$gene_id, genes$id)]
cnt$sex_f <- factor(cnt$sex, levels = c("female", "male"))
cnt$month_f <- factor(cnt$month, levels = c("June", "July"))

count_panel <- function(lbl, tag, legend = FALSE) {
  d <- cnt[cnt$label == lbl, ]
  if (!nrow(d)) return(empty_panel(lbl, "no gene model\nin this haplotype", tag, FONT))
  set.seed(20260923)
  # x = month, fill = sex (colours as in the volcano plots)
  ggplot(d, aes(month_f, norm, fill = sex_f)) +
    geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.3, alpha = 0.8,
                 position = position_dodge(width = 0.8)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.8, seed = 20260923),
               size = 1.1, stroke = 0, colour = "grey15", show.legend = FALSE) +
    scale_fill_manual(values = col_sex[c("female", "male")], labels = SEX_LAB) +
    # Linear axis with its own upper limit per panel. A common limit would
    # compress the MADS genes (~300) next to pyrophosphatase 4 (~1300).
    scale_y_continuous(limits = c(0, NA), breaks = scales::breaks_pretty(4),
                       labels = scales::label_number(big.mark = ","),
                       expand = expansion(mult = c(0.02, 0.06))) +
    labs(x = NULL, y = if (tag == "c") "Normalized read count" else NULL, title = lbl, tag = tag) +
    theme_pub + theme(legend.position = if (legend) "right" else "none",
                      axis.text.x = element_text(size = BASE + 1))
}
p_c <- count_panel(genes$label[1], "c", legend = TRUE)   # order as in genes
p_d <- count_panel(genes$label[2], "d")
p_e <- count_panel(genes$label[3], "e")
p_f <- count_panel(genes$label[4], "f")

# --- 4. ALT allele fraction of exonic SNPs -----------------------------------
# af = ad_alt / (ad_ref + ad_alt) per individual: a read fraction, not a
# population allele frequency, hence "ALT allele fraction"; "Mean" because it
# is averaged over individuals per position.
pe <- rbind(read_paired(need("PAIRED_TSV_4GENES")), read_paired(opt("PAIRED_TSV_PPA")))
if (!is.null(pe)) pe <- pe[pe$gene %in% genes$id[nzchar(genes$id)], ]   # without the mannosyltransferase
# Counts per gene and sex BEFORE selecting the sex: positions,
# individual x SNP and individuals (DNA rows only; RNA is identical when paired).
snp_counts <- do.call(rbind, lapply(seq_len(nrow(genes)), function(i) do.call(rbind, lapply(c("female", "male"), function(sv) {
  q <- if (is.null(pe)) data.frame() else pe[pe$gene == genes$id[i] & pe$sex == sv & pe$datatype == "DNA", ]
  data.frame(label = genes$label[i], gene = genes$id[i], sex = sv,
             shown = sv == genes$af_sex[i], n_positions = length(unique(q$pos)),
             n_individual_snp = nrow(q), n_individuals = length(unique(q$dna_id)))
}))))
# Only the sex selected per gene (FIG_AF_SEX).
if (!is.null(pe)) pe <- pe[pe$sex == genes$af_sex[match(pe$gene, genes$id)], ]
if (!is.null(pe) && !nrow(pe)) pe <- NULL
af <- if (is.null(pe)) data.frame() else
  aggregate(list(af = pe$af), by = list(gene = pe$gene, gene_role = pe$gene_role, contig = pe$contig,
                                        pos = pe$pos, datatype = pe$datatype),
            FUN = mean)
if (nrow(af)) {
  n_ind <- aggregate(list(n_ind = pe$dna_id), by = list(gene = pe$gene, pos = pe$pos, datatype = pe$datatype),
                     FUN = function(v) length(unique(v)))
  af <- merge(af, n_ind, by = c("gene", "pos", "datatype"))
}

exons  <- rbind(read_exons(need("EXONS_4GENES")), read_exons(opt("EXONS_PPA")))
gspans <- rbind(read_genes(need("GENES_4GENES"))[, c("gene", "contig", "start", "end", "strand")],
                read_genes(opt("GENES_PPA"))[, c("gene", "contig", "start", "end", "strand")])

win_all <- list(); af_all <- list()
af_panel <- function(g, tag, legend = FALSE, twin = FALSE) {
  lbl <- g$label
  if (!nzchar(g$id)) return(empty_panel(lbl, "no gene model\nin this haplotype", tag, FONT))
  d <- af[af$gene == g$id, ]
  if (!nrow(d)) return(empty_panel(lbl, sprintf("no paired exonic SNP\nin %ss", g$af_sex), tag, FONT))
  d$sex <- factor(g$af_sex, levels = c("female", "male"))
  gs <- gspans[gspans$gene == g$id, ]
  if (nrow(gs) != 1) stop("Gene span of ", g$id, " not unique")
  ex <- merge_exons(exons[exons$gene == g$id, ], gs$strand)
  # Exon per SNP position; a SNP outside every exon would contradict the
  # stratum "exon" of the source table.
  d$exon_no <- exon_of(d$pos, ex)
  if (anyNA(d$exon_no)) stop(g$id, ": SNP outside the merged exons: ", paste(d$pos[is.na(d$exon_no)], collapse = ", "))
  # Compressed axis over the exons with a SNP (figure_common.R).
  ax <- af_axis(ex[ex$exon_no %in% d$exon_no, ], exon_pad, axis_digits, tick_min_frac, g$id)
  w <- ax$w; xl <- ax$xl
  d$x <- ax$to_x(d$pos)
  win_all[[lbl]] <<- data.frame(gene = g$id, label = lbl, contig = gs$contig, strand = gs$strand,
                                exon_no = w$exon_no, exon_start = w$start, exon_end = w$end,
                                window_start = w$ws, window_end = w$we, display_scale = w$scale)
  af_all[[lbl]] <<- data.frame(label = lbl, d[, c("gene", "contig", "pos", "datatype", "af", "n_ind", "exon_no")])
  d$datatype <- factor(d$datatype, levels = c("DNA", "RNA"))

  # Vertical segment between the DNA and RNA mean of the same position. The
  # pairing in af_paired_exon.R guarantees both values per position; if one
  # is missing, the input is inconsistent.
  seg <- reshape(d[, c("pos", "x", "datatype", "af")], idvar = c("pos", "x"),
                 timevar = "datatype", direction = "wide")
  if (anyNA(seg$af.DNA) || anyNA(seg$af.RNA))
    stop(g$id, ": position without a DNA or RNA value: ",
         paste(seg$pos[is.na(seg$af.DNA) | is.na(seg$af.RNA)], collapse = ", "))
  p_top <- ggplot(d, aes(x, af)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_segment(data = seg, aes(x = x, xend = x, y = af.DNA, yend = af.RNA),
                 inherit.aes = FALSE, linewidth = 0.3, colour = col_sex[[g$af_sex]]) +
    geom_point(aes(colour = sex, shape = datatype), size = 1.3, stroke = 0.5, show.legend = TRUE) +
    # Colour = sex of the SNPs shown; both levels in the legend, even though
    # the legend panel g shows only one.
    scale_colour_manual(values = col_sex[c("female", "male")], limits = c("female", "male"), labels = SEX_LAB, drop = FALSE,
                        guide = guide_legend(order = 2, override.aes = list(shape = 15, size = 2.5))) +
    scale_shape_manual(values = shape_dt, guide = guide_legend(order = 1)) +
    scale_x_continuous(limits = xl, breaks = ax$breaks,
                       labels = ax$labels, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(add = 0.04)) +
    labs(x = NULL, y = if (tag == "g") "Mean ALT allele fraction" else NULL, title = lbl, tag = tag) +
    theme_pub + theme(legend.position = if (legend) "right" else "none",
                      axis.text.x = element_text(size = BASE - 0.5, angle = 30, hjust = 1))

  # Gene model: exons as boxes, gaps marked with "//", arrow at the 3' end.
  p_bot <- gene_model_plot(ax, gs$strand, sprintf("%s (Mb)", contig_label(gs$contig)), FONT)
  if (twin) {
    # Invisible twin for the legend column: same scales, title and axes
    # (transparent) and therefore the same plot area; the only layer are
    # invisible points that create the legend. The legend sits inside on the
    # left, vertically centred.
    tr <- element_text(colour = "transparent")
    p_top <- ggplot(d, aes(x, af)) +
      geom_point(aes(colour = sex, shape = datatype), alpha = 0, show.legend = TRUE) +
      scale_colour_manual(values = col_sex[c("female", "male")], limits = c("female", "male"), labels = SEX_LAB, drop = FALSE,
                          guide = guide_legend(order = 2, override.aes = list(shape = 15, size = 2.5, alpha = 1))) +
      scale_shape_manual(values = shape_dt, guide = guide_legend(order = 1, override.aes = list(alpha = 1, size = 1.3))) +
      scale_x_continuous(limits = xl, breaks = ax$breaks, labels = ax$labels, expand = c(0, 0)) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(add = 0.04)) +
      labs(x = NULL, y = NULL, title = lbl, tag = tag) +
      theme_pub + theme(plot.title = tr, plot.tag = tr, axis.text.x = element_text(colour = "transparent", size = BASE - 0.5, angle = 30, hjust = 1),
                        axis.text.y = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
                        legend.position = "inside", legend.position.inside = c(0, 0.5),
                        legend.justification = c(0, 0.5))
    p_bot <- ggplot() + labs(x = sprintf("%s (Mb)", contig_label(gs$contig))) +
      theme_void(base_size = BASE, base_family = FONT) +
      theme(axis.title.x = element_text(size = BASE, margin = margin(t = 1), colour = "transparent"),
            plot.margin = margin(0, 3, 2, 3))
  }
  p_top / p_bot + plot_layout(heights = AF_HEIGHTS)
}
p_g <- af_panel(genes[1, ], "g", legend = TRUE)
p_h <- af_panel(genes[2, ], "h")
p_i <- af_panel(genes[3, ], "i")
p_j <- af_panel(genes[4, ], "j")

# --- 5. Layout and output --------------------------------------------------
# One legend per row on the right in a column of equal width (guide_area), so
# that the panel columns of the three rows stay aligned. Row 1 has 2 panels
# on the width of 4, hence weights 2/2 against 1/1/1/1.
LEG_W <- 0.78
row1 <- (p_a | p_b | guide_area()) + plot_layout(widths = c(2, 2, LEG_W), guides = "collect") &
  theme(legend.justification = c(0, 0.5))
row2 <- (p_c | p_d | p_e | p_f | guide_area()) + plot_layout(widths = c(1, 1, 1, 1, LEG_W), guides = "collect") &
  theme(legend.justification = c(0, 0.5))
# In row 3 the gene model counts towards the row height, but the legend is to
# be vertically centred on the AF plot. Solution: the legend column is an
# invisible twin of panel g (AF plot over gene model, all layers and texts
# transparent), and the legend sits INSIDE its plot area, centred. patchwork
# aligns the plot areas of a row, so the centre is exactly that of the AF
# axes - without a measured correction.
if (inherits(p_g, "patchwork")) {
  leg_col <- af_panel(genes[1, ], "g", twin = TRUE)
  p_g <- af_panel(genes[1, ], "g", legend = FALSE)
  row3 <- wrap_plots(p_g, p_h, p_i, p_j, leg_col, nrow = 1) +
    plot_layout(widths = c(1, 1, 1, 1, LEG_W))
} else {   # panel g empty (no AGL11 SNP): as rows 1 and 2
  row3 <- wrap_plots(p_g, p_h, p_i, p_j, guide_area(), nrow = 1) +
    plot_layout(widths = c(1, 1, 1, 1, LEG_W), guides = "collect")
}
# Row weights a-b / c-f / g-j. The c-f weight is chosen such that the plot
# area of c-f is exactly as high as the AF plot area of g-j (without the gene
# model; measured on the PNG). Changing font sizes, titles or axes requires
# re-adjusting FIG_ROW1_WEIGHT, FIG_ROW2_WEIGHT and FIG_HEIGHT_MM.
ROW_HEIGHTS <- c(as.numeric(need("FIG_ROW1_WEIGHT")), as.numeric(need("FIG_ROW2_WEIGHT")), 1.05)
fig <- row1 / row2 / row3 + plot_layout(heights = ROW_HEIGHTS)

w_in <- as.numeric(need("FIG_WIDTH_MM")) / 25.4; h_in <- as.numeric(need("FIG_HEIGHT_MM")) / 25.4
pdf_f <- file.path(out_dir, sprintf("%s_figure.pdf", hap))
png_f <- file.path(out_dir, sprintf("%s_figure.png", hap))
ggsave(pdf_f, fig, device = cairo_pdf, width = w_in, height = h_in, units = "in", bg = "white")
ggsave(png_f, fig, device = ragg::agg_png, width = w_in, height = h_in, units = "in",
       dpi = as.numeric(need("FIG_DPI")), bg = "white")
message(sprintf("[%s] figure: %s", hap, pdf_f))

wr <- function(df, name) write.table(df, file.path(out_dir, sprintf("%s_figure_%s.tsv", hap, name)),
                                     sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
wr(cnt[, c("label", "gene_id", "sample", "sex", "month", "raw", "size_factor", "norm")], "counts")
wr(if (length(af_all)) do.call(rbind, af_all) else data.frame(), "af")
wr(snp_counts, "af_snp_counts")
wr(if (length(win_all)) do.call(rbind, win_all) else data.frame(), "windows")
wr(rbind(pb, data.frame(
  key = c("R_version", "ggplot2", "patchwork", "ggrepel", "node", "font_file", "font_file_italic", "date",
          "n_sig_june", "n_sig_july"),
  value = c(R.version.string, as.character(packageVersion("ggplot2")),
            as.character(packageVersion("patchwork")), as.character(packageVersion("ggrepel")),
            Sys.info()[["nodename"]], font$path, font$path_italic, format(Sys.Date()),
            sum(res$June$class != "ns"), sum(res$July$class != "ns")))), "params")
