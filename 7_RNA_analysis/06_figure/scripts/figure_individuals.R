# ---------------------------------------------------------------------------
# Purpose: Supplementary figure for ONE haplotype: the ALT allele fraction of
#          exonic SNPs (DNA and RNA) for EVERY individual separately, one
#          block per target gene - the means of panels g-j of the main
#          figure resolved per individual.
# Author:  Malte Mader
# Input:   Rscript figure_individuals.R <params.tsv>
#          params.tsv (key/value) is written by figure_individuals.sh; it
#          holds the paired exonic SNPs (allele-fraction pipeline and
#          pyrophosphatase side pipeline), exons, gene spans, the list of
#          individuals and the figure parameters
# Output:  <FIG_IND_DIR>/<hap>_individuals.pdf / .png
#          <FIG_IND_DIR>/<hap>_individuals_af.tsv       plotted SNPs
#          <FIG_IND_DIR>/<hap>_individuals_windows.tsv  exon windows shown
#          <FIG_IND_DIR>/<hap>_individuals_params.tsv   parameters + versions
# Steps:   1. Read parameters, check the font (figure_common.R)
#          2. Read the paired exonic SNPs (af_paired_exon.R, variant
#             hetDNA_cov10) of BOTH sexes - the same rows from which g-j
#             forms the means after selecting a sex, here not averaged
#          3. Per gene one common compressed axis over all exons that carry
#             a SNP in any individual, so that the same position sits at the
#             same place in every panel
#          4. One block per gene (order as in c-f/g-j): block title, one row
#             per sex listed in FIG_IND_ROWS with one panel per individual in
#             a fixed order (INDIVIDUALS_TSV), an empty panel with a note if
#             there is no paired SNP; the gene model below each column. If a
#             sex that is not shown has SNPs: stop.
#          5. One figure, PDF (cairo) and PNG (ragg); genes without a gene
#             model in the haplotype (pyrophosphatase 4 in fh2/mh2) are left
#             out as a block and the height is reduced proportionally
# Tools:   R 4.5.0; ggplot2, patchwork, scales, ragg, systemfonts
# Modules: R/4.5.0 (R_LIBS_USER from R_LIBS_USER_DIR, config/paths.sh)
# Usage:   bash 06_figure/scripts/figure_individuals.sh fh1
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
if (length(args) != 1) stop("Usage: figure_individuals.R <params.tsv>")
pb <- read.delim(args[1], colClasses = "character", na.strings = character(0))
P <- as.list(setNames(pb$value, pb$key))
need <- function(k) { v <- P[[k]]; if (is.null(v) || !nzchar(v)) stop("Parameter missing: ", k); v }
opt  <- function(k) { v <- P[[k]]; if (is.null(v)) "" else v }

hap      <- need("HAP")
out_dir  <- need("FIG_IND_DIR")
exon_pad <- as.numeric(need("FIG_EXON_PAD"))
axis_digits <- as.integer(need("FIG_AXIS_DIGITS"))
tick_min_frac <- as.numeric(need("FIG_TICK_MIN_FRAC"))
exon_min_frac <- as.numeric(need("FIG_IND_EXON_MIN_FRAC"))
gap_min_frac  <- as.numeric(need("FIG_IND_GAP_MIN_FRAC"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
for (pkg in c("scales", "ragg", "systemfonts"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package missing: ", pkg)

genes <- target_genes(need("GENE_AGL11"), need("GENE_MADS"), opt("GENE_PPA"))
# Rows per gene (FIG_IND_ROWS, "gene=sex[,sex];...").
rw <- strsplit(strsplit(need("FIG_IND_ROWS"), ";")[[1]], "=")
rows_of <- setNames(lapply(rw, function(x) trimws(strsplit(x[2], ",")[[1]])), trimws(sapply(rw, `[`, 1)))
if (!setequal(names(rows_of), genes$label)) stop("FIG_IND_ROWS must name exactly these genes: ", paste(genes$label, collapse = ", "))
if (!all(unlist(rows_of) %in% c("female", "male"))) stop("FIG_IND_ROWS: only female/male allowed")

# --- 1. Font ---------------------------------------------------------------
font <- fig_font(need("FIG_FONT_FAMILY"))
FONT <- font$family
theme_pub <- make_theme_pub(FONT)

# --- 2. Inputs ---------------------------------------------------------------
ind <- read.delim(need("INDIVIDUALS_TSV"), colClasses = "character")
if (!all(c("dna_id", "rna_id", "sex") %in% names(ind))) stop("INDIVIDUALS_TSV needs dna_id, rna_id, sex")
if (!all(ind$sex %in% c("female", "male"))) stop("INDIVIDUALS_TSV: sex must be female/male")
if (anyDuplicated(ind$dna_id)) stop("INDIVIDUALS_TSV: duplicated dna_id")
# Fixed order: females before males, within a sex in file order.
ind <- ind[order(ind$sex != "female", seq_len(nrow(ind))), ]
n_col <- max(table(ind$sex))

pe <- rbind(read_paired(need("PAIRED_TSV_4GENES")), read_paired(opt("PAIRED_TSV_PPA")))
if (is.null(pe)) stop("No paired exonic SNPs read")
pe <- pe[pe$gene %in% genes$id[nzchar(genes$id)], ]   # without the mannosyltransferase
# Individuals and sex must match the list of individuals; an unknown
# individual would find no panel and drop out silently.
unk <- setdiff(unique(pe$dna_id), ind$dna_id)
if (length(unk)) stop("Individual missing in INDIVIDUALS_TSV: ", paste(unk, collapse = ", "))
if (any(pe$sex != ind$sex[match(pe$dna_id, ind$dna_id)])) stop("Sex differs between paired table and INDIVIDUALS_TSV")
# Exactly one value per individual, position and data type (RNA is merged
# over June and July in af_paired_exon.R).
if (anyDuplicated(pe[, c("gene", "dna_id", "pos", "datatype")])) stop("Paired table: individual x position x data type duplicated")

exons  <- rbind(read_exons(need("EXONS_4GENES")), read_exons(opt("EXONS_PPA")))
gspans <- rbind(read_genes(need("GENES_4GENES"))[, c("gene", "contig", "start", "end", "strand")],
                read_genes(opt("GENES_PPA"))[, c("gene", "contig", "start", "end", "strand")])

# --- 3./4. One block per gene ----------------------------------------------------
DPI  <- as.numeric(need("FIG_DPI"))
af_all <- list(); win_all <- list()

ind_panel <- function(di, d, ax, lbl, first_col, bottom_row) {
  title <- sprintf("%s / %s", di$dna_id, di$rna_id)
  xl <- ax$xl
  base <- ggplot() +
    scale_x_continuous(limits = xl, breaks = ax$breaks, labels = ax$labels, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(add = 0.04)) +
    # Row label in the y title of the first column: only the sex of the row.
    # "ALT allele fraction" is in the overall title; a two-line title was
    # longer than the panels and ran into the neighbouring row.
    labs(x = NULL, y = if (first_col) SEX_LAB[[di$sex]] else NULL, title = title) +
    theme_pub + theme(plot.title = element_text(size = BASE, hjust = 0.5, margin = margin(b = 1)),
                      axis.title.y = element_text(size = BASE + 1, face = "bold"),
                      axis.text.x = if (bottom_row) element_text(size = BASE - 0.5, angle = 30, hjust = 1)
                                    else element_blank())
  if (!nrow(d))
    return(base + annotate("text", x = mean(xl), y = 0.5, label = "no paired\nexonic SNP",
                           size = (BASE - 0.5) / .pt, family = FONT, colour = "grey40", lineheight = 0.95))
  d$sex <- factor(di$sex, levels = c("female", "male"))
  d$datatype <- factor(d$datatype, levels = c("DNA", "RNA"))
  # Segment between the DNA and RNA value of the same position;
  # af_paired_exon.R guarantees both, if one is missing the input is
  # inconsistent.
  seg <- reshape(d[, c("pos", "x", "datatype", "af")], idvar = c("pos", "x"),
                 timevar = "datatype", direction = "wide")
  if (anyNA(seg$af.DNA) || anyNA(seg$af.RNA))
    stop(lbl, " ", di$dna_id, ": position without a DNA or RNA value")
  base +
    geom_hline(yintercept = 0.5, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_segment(data = seg, aes(x = x, xend = x, y = af.DNA, yend = af.RNA),
                 linewidth = 0.3, colour = col_sex[[di$sex]]) +
    # show.legend = TRUE: otherwise the colour of the other sex is missing
    # from the legend and patchwork does not merge the female and male legend.
    geom_point(data = d, aes(x, af, colour = sex, shape = datatype), size = 1.3, stroke = 0.5, show.legend = TRUE) +
    # Both levels in every legend so that patchwork merges them into one.
    scale_colour_manual(values = col_sex[c("female", "male")], limits = c("female", "male"), labels = SEX_LAB, drop = FALSE,
                        guide = guide_legend(order = 2, override.aes = list(shape = 15, size = 2.5))) +
    scale_shape_manual(values = shape_dt, limits = c("DNA", "RNA"), drop = FALSE, guide = guide_legend(order = 1))
}

# Block title as its own grid row: text in the first column, left-aligned and
# without clipping so that it may run across the empty neighbouring cells.
# Everything sits in ONE grid, so the columns of all rows stay aligned.
block_title <- function(txt)
  ggplot() + annotate("text", x = 0, y = 0.5, label = txt, hjust = 0, vjust = 0.5,
                      size = (BASE + 1.5) / .pt, family = FONT, fontface = "bold") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_size = BASE, base_family = FONT)

# Relative heights of the grid rows: block title, data row, gene model.
H_TITLE <- 0.45; H_ROW <- AF_HEIGHTS[1]; H_MODEL <- AF_HEIGHTS[2]
block_units <- function(n_rows) H_TITLE + n_rows * H_ROW + H_MODEL

cells <- list(); heights <- numeric(0); skipped <- character(0)
for (k in seq_len(nrow(genes))) {
  g <- genes[k, ]
  if (!nzchar(g$id)) { skipped <- c(skipped, g$label); message(sprintf("[%s] %s: no gene model, no block", hap, g$label)); next }
  d <- pe[pe$gene == g$id, ]
  if (!nrow(d)) stop(g$id, ": no paired exonic SNP in any individual")
  # A sex that is not shown must have no SNPs - otherwise data would be
  # missing silently.
  hidden <- setdiff(unique(d$sex), rows_of[[g$label]])
  if (length(hidden))
    stop(sprintf("%s: paired SNPs in %s, which FIG_IND_ROWS does not show", g$label, paste(hidden, collapse = ", ")))
  gs <- gspans[gspans$gene == g$id, ]
  if (nrow(gs) != 1) stop("Gene span of ", g$id, " not unique")
  ex <- merge_exons(exons[exons$gene == g$id, ], gs$strand)
  d$exon_no <- exon_of(d$pos, ex)
  if (anyNA(d$exon_no)) stop(g$id, ": SNP outside the merged exons: ", paste(d$pos[is.na(d$exon_no)], collapse = ", "))
  # Common axis per gene: all exons with a SNP in any individual. More exons
  # can therefore appear here than in g-j, where only the selected sex counts.
  ax <- af_axis(ex[ex$exon_no %in% d$exon_no, ], exon_pad, axis_digits, tick_min_frac, g$id,
                exon_min_frac, gap_min_frac)
  d$x <- ax$to_x(d$pos)

  cells[[length(cells) + 1]] <- block_title(sprintf("%s (%s)", g$label, g$id))
  for (j in seq_len(n_col - 1)) cells[[length(cells) + 1]] <- plot_spacer()
  heights <- c(heights, H_TITLE)
  sexes <- rows_of[[g$label]]
  for (sx in sexes) {
    ii <- ind[ind$sex == sx, ]
    for (j in seq_len(n_col)) {
      cells[[length(cells) + 1]] <- if (j > nrow(ii)) plot_spacer() else
        ind_panel(ii[j, ], d[d$dna_id == ii$dna_id[j], ], ax, g$label,
                  first_col = j == 1, bottom_row = sx == tail(sexes, 1))
    }
    heights <- c(heights, H_ROW)
  }
  # Gene model per column; the contig title only below the middle column,
  # the others keep it transparent for equal height.
  mid_col <- ceiling(n_col / 2)
  for (j in seq_len(n_col))
    cells[[length(cells) + 1]] <- gene_model_plot(ax, gs$strand, sprintf("%s (Mb)", contig_label(gs$contig)), FONT,
                                                  xlab_colour = if (j == mid_col) "black" else "transparent")
  heights <- c(heights, H_MODEL)

  af_all[[g$label]] <- data.frame(label = g$label, d[, c("gene", "dna_id", "rna_id", "sex", "contig", "pos", "exon_no",
                                                         "datatype", "ad_ref", "ad_alt", "cov", "af")])
  w <- ax$w
  win_all[[g$label]] <- data.frame(gene = g$id, label = g$label, contig = gs$contig, strand = gs$strand,
                                   exon_no = w$exon_no, exon_start = w$start, exon_end = w$end,
                                   window_start = w$ws, window_end = w$we, display_scale = w$scale)
}
if (!length(cells)) stop("no block to draw")

# Height: FIG_IND_HEIGHT_MM applies to all four blocks; if one is missing,
# only the part above FIG_IND_FIXED_MM (title, legend) is reduced
# proportionally.
units_full <- sum(sapply(genes$label, function(l) block_units(length(rows_of[[l]]))))
h_full <- as.numeric(need("FIG_IND_HEIGHT_MM")); h_fixed <- as.numeric(need("FIG_IND_FIXED_MM"))
h_mm <- h_fixed + (h_full - h_fixed) * sum(heights) / units_full
W_IN <- as.numeric(need("FIG_WIDTH_MM")) / 25.4; H_IN <- h_mm / 25.4

asm <- unique(sub("-[^-]+$", "", sapply(gspans$contig[gspans$gene %in% genes$id[nzchar(genes$id)]], contig_label)))
fig <- wrap_plots(cells, ncol = n_col, byrow = TRUE) +
  plot_layout(heights = heights, guides = "collect") +
  plot_annotation(title = sprintf("%s: ALT allele fraction per individual", paste(asm, collapse = ", ")),
                  subtitle = if (length(skipped)) sprintf("%s: no gene model in this haplotype", paste(skipped, collapse = ", ")),
                  theme = theme(plot.title = element_text(family = FONT, size = BASE + 2, hjust = 0.5),
                                plot.subtitle = element_text(family = FONT, size = BASE, hjust = 0.5, colour = "grey30"))) &
  # Legend at the bottom instead of the right: the panels get wider, which
  # the exon boxes need with six exons.
  theme(legend.position = "bottom", legend.box = "horizontal")

stem <- file.path(out_dir, sprintf("%s_individuals", hap))
ggsave(paste0(stem, ".pdf"), fig, device = cairo_pdf, width = W_IN, height = H_IN, units = "in", bg = "white")
ggsave(paste0(stem, ".png"), fig, device = ragg::agg_png, width = W_IN, height = H_IN, units = "in", dpi = DPI, bg = "white")
files <- paste0(stem, ".pdf")
message(sprintf("[%s] %s.pdf (%.1f mm high)", hap, stem, h_mm))

# --- 5. Tables -----------------------------------------------------------------
wr <- function(df, name) write.table(df, file.path(out_dir, sprintf("%s_individuals_%s.tsv", hap, name)),
                                     sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
af_tab <- do.call(rbind, af_all)
af_tab <- af_tab[order(match(af_tab$label, genes$label), af_tab$dna_id, af_tab$pos, af_tab$datatype), ]
wr(af_tab, "af")
wr(do.call(rbind, win_all), "windows")
wr(rbind(pb, data.frame(
  key = c("R_version", "ggplot2", "patchwork", "node", "font_file", "font_file_italic", "date", "figures", "height_mm"),
  value = c(R.version.string, as.character(packageVersion("ggplot2")), as.character(packageVersion("patchwork")),
            Sys.info()[["nodename"]], font$path, font$path_italic, format(Sys.Date()),
            paste(basename(files), collapse = ","), sprintf("%.1f", h_mm)))), "params")
