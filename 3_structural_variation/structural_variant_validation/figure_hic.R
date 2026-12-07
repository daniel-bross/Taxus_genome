#!/usr/bin/env Rscript
# Hi-C contact maps around the large inversions on Taxus baccata chromosomes 3
# and 8, one panel per haplotype, with inversion and assembly-gap tracks.
#
# Usage: Rscript figure_hic.R [data_dir] [output_dir]
#   writes chr3_panels.pdf and chr8_panels.pdf
#
# Input files in data_dir (<seq> = e.g. B236-h1-8):
#   <seq>.mcool         contact map
#   <seq>.gaps.bed      assembly gaps
#   coords/<seq>.bed    region of interest (min start - max end)
#   inversions.bed      chrom, start, end, strand

suppressPackageStartupMessages({
  library(HiCExperiment); library(InteractionSet); library(GenomicRanges)
  library(ggplot2); library(patchwork); library(scales)
})

args     <- commandArgs(trailingOnly = TRUE)
DATA_DIR <- if (length(args) >= 1) args[1] else "data"
OUT_DIR  <- if (length(args) >= 2) args[2] else "."

## ---- settings ----------------------------------------------------------------
CHROMS <- c(3, 8)
HAPS   <- c("B236-h1", "B236-h2", "B346-h1", "B346-h2")

TARGET_BINS <- 330                         # bins per window, sets the resolution
PADDING     <- 0.25                        # each side, fraction of the region
PANEL_WIDTH <- 4.2                         # inches; map height is half of it
GAP_HEIGHT  <- 0.2                         # inches
NCOL        <- 2
PALETTE <- colorRampPalette(c("#4FA3DB", "#8CC4EA", "#C9E3F5", "#F7F7F7",
                              "#F6C9C0", "#EE9383", "#E0604F"))(256)

inv_height  <- function(n) 0.12 + 0.2 * n  # inches, n inversions
panel_label <- function(seq)
  sub("^B346", "male", sub("^B236", "female", sub("-[^-]+$", "", seq)))

## ---- contact map -------------------------------------------------------------
## Contact counts as a dense upper-triangle matrix, at the available resolution
## closest to TARGET_BINS per window; bin pairs without contacts are 0.
read_contacts <- function(cf, seq, region) {
  available <- sort(as.integer(availableResolutions(cf)))
  pad <- round(diff(region) * PADDING)
  res <- available[which.min(abs(log((diff(region) + 2 * pad) / available / TARGET_BINS)))]
  from <- floor(max(0, region[1] - pad) / res) * res
  to   <- ceiling((region[2] + pad) / res) * res
  n    <- (to - from) / res

  hic <- suppressMessages(import(cf, focus = sprintf("%s:%d-%d", seq, from + 1, to),
                                 resolution = res))
  gi  <- interactions(hic)
  i <- (start(anchors(gi, type = "first"))  - 1 - from) %/% res + 1
  j <- (start(anchors(gi, type = "second")) - 1 - from) %/% res + 1
  keep <- i >= 1 & j >= 1 & i <= n & j <= n
  a <- pmin(i[keep], j[keep]); b <- pmax(i[keep], j[keep])
  m <- matrix(0, n, n)
  m[cbind(a, b)] <- scores(hic, "count")[keep]
  list(m = m, from = from, to = to, res = res, n = n)
}

## ---- panel -------------------------------------------------------------------
build_panel <- function(seq) {
  path   <- function(...) file.path(DATA_DIR, ...)
  coords <- read.table(path("coords", paste0(seq, ".bed")), stringsAsFactors = FALSE)
  h <- read_contacts(CoolFile(path(paste0(seq, ".mcool"))), seq,
                     c(min(coords[[2]]), max(coords[[3]])))
  from <- h$from; to <- h$to; res <- h$res; n <- h$n
  overlaps <- function(d) d[d$chrom == seq & d$end >= from & d$start <= to, ]

  # colour = rank of the contact count within the panel
  ut <- upper.tri(h$m, diag = TRUE)
  v  <- h$m[ut]
  fill <- h$m
  fill[ut] <- rank(v, ties.method = "average") / length(v)
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  probs_lab <- format(quantile(v, probs, type = 1, names = FALSE), big.mark = ",", trim = TRUE)

  # rotate by 45 degrees: x = midpoint, y = distance between the two loci
  grid <- expand.grid(x = from + (seq_len(4 * n) - 0.5) * res / 4,
                      y = (seq_len(2 * n) - 0.5) * res / 2)
  a <- floor((grid$x - grid$y / 2 - from) / res) + 1
  b <- floor((grid$x + grid$y / 2 - from) / res) + 1
  inside <- a >= 1 & b <= n
  grid$fill <- NA_real_
  grid$fill[inside] <- fill[cbind(a[inside], b[inside])]

  x_scale <- scale_x_continuous(limits = c(from, to), expand = c(0, 0),
                                labels = label_number(scale = 1e-6))
  track_title <- element_text(size = 7, angle = 0, vjust = 0.5, hjust = 1)

  p_hic <- ggplot(grid, aes(x, y, fill = fill)) +
    geom_raster(interpolate = FALSE) +
    scale_fill_gradientn(colours = PALETTE, limits = c(0, 1), breaks = probs,
                         labels = probs_lab, oob = squish, na.value = "white",
                         name = "contacts\n(percentile\nscale)") +
    x_scale +
    scale_y_continuous(limits = c(0, to - from), expand = c(0, 0),
                       labels = label_number(scale = 1e-6, suffix = " Mb", accuracy = 1)) +
    labs(title = panel_label(seq), x = NULL, y = "Distance") +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.key.height = unit(0.9, "cm"), legend.key.width = unit(0.25, "cm"),
          legend.title = element_text(size = 7),
          plot.title = element_text(face = "bold", size = 9),
          plot.margin = margin(4, 4, 0, 4))

  # inversions: one lane each, arrow = orientation, ticks = breakpoints
  inv <- read.table(path("inversions.bed"), fill = TRUE, stringsAsFactors = FALSE,
                    strip.white = TRUE, col.names = c("chrom", "start", "end", "strand"))
  inv <- overlaps(inv)
  inv <- inv[order(inv$start), ]
  n_inv <- nrow(inv)
  p_inv <- ggplot() + x_scale +
    scale_y_continuous(limits = c(0.4, max(n_inv, 1) + 0.75), expand = c(0, 0)) +
    labs(y = "Inversions") +
    theme_void(base_size = 8) +
    theme(panel.background = element_rect(fill = "grey98", colour = "grey80"),
          axis.title.y = track_title, plot.margin = margin(1, 4, 1, 4))
  if (n_inv) {
    inv$lane  <- rev(seq_len(n_inv))
    inv$x0    <- ifelse(inv$strand == "-", inv$end, inv$start)
    inv$x1    <- ifelse(inv$strand == "-", inv$start, inv$end)
    inv$label <- sprintf("INV%d  %.1f Mb  (%s)", seq_len(n_inv),
                         (inv$end - inv$start) / 1e6, inv$strand)
    p_inv <- p_inv +
      geom_segment(data = inv, aes(x = x0, xend = x1, y = lane, yend = lane),
                   arrow = arrow(length = unit(0.07, "inches"), type = "closed"),
                   linewidth = 0.7) +
      geom_segment(data = rbind(transform(inv, bp = start), transform(inv, bp = end)),
                   aes(x = bp, xend = bp, y = lane - 0.22, yend = lane + 0.22),
                   linewidth = 0.7) +
      geom_text(data = inv, aes(x = (start + end) / 2, y = lane + 0.4, label = label),
                size = 2.3, fontface = "bold")
  }

  # assembly gaps
  gaps <- read.table(path(paste0(seq, ".gaps.bed")), stringsAsFactors = FALSE)[, 1:3]
  names(gaps) <- c("chrom", "start", "end")
  gaps <- overlaps(gaps)
  p_gap <- ggplot() + x_scale +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(y = "Gaps", x = sprintf("Chromosome %s (Mb)", sub(".*-", "", seq))) +
    theme_classic(base_size = 8) +
    theme(panel.background = element_rect(fill = "grey95", colour = "grey80"),
          axis.line = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), axis.title.y = track_title,
          plot.margin = margin(1, 4, 2, 4))
  if (nrow(gaps))
    p_gap <- p_gap + geom_segment(data = gaps, aes(x = (start + end) / 2, xend = (start + end) / 2,
                                                   y = 0, yend = 1),
                                  colour = "firebrick", linewidth = 0.3)

  p_hic / p_inv / p_gap +
    plot_layout(widths = unit(PANEL_WIDTH, "in"),
                heights = unit(c(PANEL_WIDTH / 2, inv_height(max(n_inv, 1)), GAP_HEIGHT), "in"))
}

## ---- draw --------------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
row_height <- PANEL_WIDTH / 2 + inv_height(2) + GAP_HEIGHT + 0.75
for (chr in CHROMS) {
  panels <- lapply(paste0(HAPS, "-", chr), function(s) wrap_elements(full = build_panel(s)))
  ggsave(file.path(OUT_DIR, sprintf("chr%d_panels.pdf", chr)), wrap_plots(panels, ncol = NCOL),
         width = (PANEL_WIDTH + 1.6) * NCOL,
         height = row_height * ceiling(length(panels) / NCOL))
}
