#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Purpose: Combined enrichment-map figure: one network of the filtered GO
#          terms per haplotype, side by side (one column per haplotype,
#          panels a, b, c, ...). Colour and size scales are shared by all
#          panels.
# Author:  Malte Mader
# Input:   1 out_dir      output directory (must exist)
#          2 params.tsv   key/value from emap_figure.sh (EMAP_*, ORA_PADJ);
#                         this script appends counts and package versions
#          3.. panels     "<hap>|<label>|<filtered.rds>" in panel order;
#                         <filtered.rds> = <hap>_go_ora_filtered.rds of
#                         step 03. Haplotypes with fewer than two filtered
#                         terms get no panel (an enrichment map needs edges
#                         between terms) and are listed in the log.
# Output:  <out_dir>/go_emap_figure.pdf / .png
#          <out_dir>/go_emap_figure_nodes.tsv   plotted terms with layout
#          <out_dir>/go_emap_figure_edges.tsv   plotted edges (similarity)
# Steps:   1. per haplotype: the EMAP_SHOW_CATEGORY terms with the smallest
#             p.adjust (ties: smaller p value, then term ID)
#          2. similarity of two terms = Jaccard index of their gene sets
#             (haplotype-specific genes annotated to the term, column
#             geneID), the default of enrichplot::pairwise_termsim();
#             edge if similarity >= EMAP_MIN_SIMILARITY (emapplot default 0.2)
#          3. layout: Kamada-Kawai (igraph::layout_with_kk, as emapplot),
#             coordinates scaled to [0, 1] per panel
#          4. draw: node fill = -log10(p.adjust), node size = Count, edge
#             width = similarity; labels placed with ggrepel (fixed seed)
# Font:    EMAP_FONT_FAMILY (default "DejaVu Sans", as 06_figure) incl. its
#          italic face; stops if fontconfig does not return them.
# Tools:   R 4.5.0, ggplot2, ggrepel, patchwork, igraph, ragg, systemfonts,
#          clusterProfiler (to read the enrichResult objects)
# Modules: R/4.5.0
# Usage:   Rscript emap_figure.R <out_dir> <params.tsv> "fh1|Tb_female-h1|<rds>" ...
#          (normally via scripts/emap_figure.sh)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(igraph)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: emap_figure.R <out_dir> <params.tsv> <hap|label|rds> ...")
out_dir <- args[1]; params_tsv <- args[2]; panel_args <- args[-(1:2)]
if (!dir.exists(out_dir)) stop("output directory missing: ", out_dir)

params <- read.delim(params_tsv, colClasses = "character", na.strings = character(0))
param <- function(k) {
  v <- params$value[params$key == k]
  if (length(v) != 1) stop("parameter missing in ", params_tsv, ": ", k)
  v
}
show_category <- as.integer(param("EMAP_SHOW_CATEGORY"))
min_sim       <- as.numeric(param("EMAP_MIN_SIMILARITY"))
label_width   <- as.integer(param("EMAP_LABEL_WIDTH"))
seed          <- as.integer(param("EMAP_SEED"))
width_mm      <- as.numeric(param("EMAP_WIDTH_MM"))
height_mm     <- as.numeric(param("EMAP_HEIGHT_MM"))
dpi           <- as.numeric(param("EMAP_DPI"))
font          <- param("EMAP_FONT_FAMILY")
padj_cutoff   <- as.numeric(param("ORA_PADJ"))

fi <- systemfonts::font_info(family = font, bold = FALSE, italic = FALSE)
if (!identical(tolower(fi$family[1]), tolower(font)))
  stop(sprintf("Font '%s' missing on %s (fontconfig returns '%s'); stopping instead of a silent fallback.",
               font, Sys.info()[["nodename"]], fi$family[1]))
# Italic face for italic(P) in the colour legend; without FONTCONFIG_FILE
# (emap_figure.sh) the compute nodes silently return the upright face.
fi_it <- systemfonts::font_info(family = font, bold = FALSE, italic = TRUE)
if (!identical(tolower(fi_it$family[1]), tolower(font)) || !isTRUE(fi_it$italic[1]))
  stop(sprintf("Italic face of '%s' missing on %s (fontconfig returns %s); is FONTCONFIG_FILE set?",
               font, Sys.info()[["nodename"]], fi_it$path[1]))

BASE <- 7   # pt, as 06_figure

# --- 1.-3. Terms, similarity, layout per haplotype ---------------------------
panels <- list(); skipped <- character(0)
for (a in panel_args) {
  parts <- strsplit(a, "|", fixed = TRUE)[[1]]
  if (length(parts) != 3) stop("panel argument not of the form hap|label|rds: ", a)
  hap <- parts[1]; label <- parts[2]; rds <- parts[3]
  if (!file.exists(rds)) stop("input missing: ", rds)
  res <- readRDS(rds)@result
  if (nrow(res) < 2) { skipped <- c(skipped, hap); next }

  res  <- res[order(res$p.adjust, res$pvalue, res$ID), ]
  top  <- head(res, show_category)
  sets <- setNames(strsplit(top$geneID, "/", fixed = TRUE), top$ID)

  pairs <- t(combn(top$ID, 2))
  sim   <- apply(pairs, 1, function(p) {
    a <- sets[[p[1]]]; b <- sets[[p[2]]]
    length(intersect(a, b)) / length(union(a, b))
  })
  edges <- data.frame(from = pairs[, 1], to = pairs[, 2], similarity = sim)
  edges <- edges[edges$similarity >= min_sim, ]

  g  <- graph_from_data_frame(edges, directed = FALSE, vertices = data.frame(name = top$ID))
  set.seed(seed)
  xy <- layout_with_kk(g)
  rng <- function(v) if (diff(range(v)) > 0) (v - min(v)) / diff(range(v)) else v * 0 + 0.5
  nodes <- data.frame(haplotype = hap, ID = top$ID, Description = top$Description,
                      Count = top$Count, p.adjust = top$p.adjust,
                      x = rng(xy[, 1]), y = rng(xy[, 2]))
  edges$x    <- nodes$x[match(edges$from, nodes$ID)]
  edges$y    <- nodes$y[match(edges$from, nodes$ID)]
  edges$xend <- nodes$x[match(edges$to, nodes$ID)]
  edges$yend <- nodes$y[match(edges$to, nodes$ID)]
  if (nrow(edges) > 0) edges$haplotype <- hap

  panels[[hap]] <- list(label = label, nodes = nodes, edges = edges,
                        n_terms = nrow(res), n_shown = nrow(top))
}
if (length(skipped) > 0)
  message("no panel (fewer than two filtered terms): ", paste(skipped, collapse = ", "))
if (length(panels) == 0) stop("no haplotype with at least two filtered terms")

all_nodes <- do.call(rbind, lapply(panels, `[[`, "nodes"))
all_edges <- do.call(rbind, lapply(panels, function(p) if (nrow(p$edges)) p$edges))

# --- 4. Draw ------------------------------------------------------------------
# Shared scales: fill from the filter threshold to the most significant term
# of all panels, size from 1 to the largest Count of all panels.
fill_lim <- c(-log10(padj_cutoff), max(-log10(all_nodes$p.adjust)))
size_lim <- c(1, max(all_nodes$Count))

draw_panel <- function(p, tag) {
  nd <- p$nodes
  nd$wrapped <- vapply(nd$Description, function(s) paste(strwrap(s, label_width), collapse = "\n"), "")
  subtitle <- if (p$n_shown < p$n_terms) sprintf("top %d of %d terms", p$n_shown, p$n_terms)
              else sprintf("%d terms", p$n_terms)
  gg <- ggplot()
  if (nrow(p$edges) > 0)
    gg <- gg + geom_segment(data = p$edges, aes(x = x, y = y, xend = xend, yend = yend,
                                                linewidth = similarity), colour = "grey82")
  gg +
    geom_point(data = nd, aes(x = x, y = y, size = Count, fill = -log10(p.adjust)),
               shape = 21, colour = "grey15", stroke = 0.25) +
    geom_text_repel(data = nd, aes(x = x, y = y, label = wrapped), family = font,
                    size = (BASE - 1.5) / .pt, lineheight = 0.85, seed = seed,
                    box.padding = 0.18, point.padding = 0.12, min.segment.length = 0.15,
                    segment.size = 0.15, segment.colour = "grey40", max.overlaps = Inf,
                    force = 2, bg.colour = "white", bg.r = 0.12) +
    # viridis without its palest yellow end, so that the least significant
    # nodes stay visible on white
    scale_fill_viridis_c(name = expression("\u2212" * log[10] ~ italic(P)[adj]), option = "D",
                         direction = -1, begin = 0, end = 0.82, limits = fill_lim,
                         guide = guide_colourbar(title.position = "top", title.hjust = 0.5,
                                                 barwidth = unit(22, "mm"), barheight = unit(2.5, "mm"))) +
    scale_size_continuous(name = "Genes", range = c(1.2, 5), limits = size_lim,
                          breaks = scales::breaks_pretty(n = 4)) +
    scale_linewidth_continuous(name = "Similarity", range = c(0.1, 0.6), limits = c(min_sim, 1),
                               breaks = c(0.25, 0.5, 0.75, 1)) +
    scale_x_continuous(expand = expansion(mult = 0.12)) +
    scale_y_continuous(expand = expansion(mult = 0.08)) +
    coord_cartesian(clip = "off") +
    labs(title = p$label, subtitle = subtitle, tag = tag) +
    theme_void(base_size = BASE, base_family = font) +
    theme(plot.title = element_text(size = BASE + 1.5, hjust = 0.5, margin = margin(b = 1)),
          plot.subtitle = element_text(size = BASE - 0.5, hjust = 0.5, colour = "grey30",
                                       margin = margin(b = 2)),
          plot.tag = element_text(size = BASE + 3, face = "bold"),
          legend.title = element_text(size = BASE),
          legend.text = element_text(size = BASE - 0.5),
          legend.key.size = unit(3.2, "mm"),
          plot.margin = margin(2, 4, 2, 4))
}

plots <- mapply(draw_panel, panels, letters[seq_along(panels)], SIMPLIFY = FALSE)
fig <- wrap_plots(plots, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.margin = margin(0, 6, 0, 6))

w_in <- width_mm / 25.4; h_in <- height_mm / 25.4
ggsave(file.path(out_dir, "go_emap_figure.pdf"), fig, device = cairo_pdf,
       width = w_in, height = h_in, units = "in", bg = "white")
ggsave(file.path(out_dir, "go_emap_figure.png"), fig, device = ragg::agg_png,
       width = w_in, height = h_in, units = "in", dpi = dpi, bg = "white")

write.table(all_nodes, file.path(out_dir, "go_emap_figure_nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(if (is.null(all_edges)) data.frame() else all_edges[, c("haplotype", "from", "to", "similarity")],
            file.path(out_dir, "go_emap_figure_edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# --- Parameter table: panels and versions -------------------------------------
pkgs  <- c("clusterProfiler", "ggplot2", "ggrepel", "patchwork", "igraph", "ragg", "systemfonts")
extra <- data.frame(
  key   = c("panels", "panels_skipped", "font_file", "R", paste0("pkg_", pkgs)),
  value = c(paste(sprintf("%s=%s(%d/%d terms)", letters[seq_along(panels)], names(panels),
                          sapply(panels, `[[`, "n_shown"), sapply(panels, `[[`, "n_terms")), collapse = " "),
            paste(skipped, collapse = " "), fi$path[1],
            paste(R.version$major, R.version$minor, sep = "."),
            sapply(pkgs, function(p) as.character(packageVersion(p)))))
write.table(rbind(params, extra), params_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
message("panels: ", extra$value[1])
