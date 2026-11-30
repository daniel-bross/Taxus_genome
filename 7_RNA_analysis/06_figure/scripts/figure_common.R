# ---------------------------------------------------------------------------
# Purpose: Shared building blocks of the publication figures
#          (figure_haplotype.R: main figure a-j; figure_individuals.R: ALT
#          allele fractions per individual). Both use the same font, the same
#          colours and the same compressed exon axis, which is why they are
#          defined here exactly once.
# Author:  Malte Mader
# Input:   none - loaded with source()
# Output:  none - defines constants and functions:
#            target_genes()      target genes in panel order
#            fig_font()          check the font (regular + italic)
#            make_theme_pub()    ggplot theme
#            empty_panel()       empty panel with a note
#            contig_label()      contig with the display name of the assembly
#            read_paired(), read_exons(), read_genes()   read the inputs
#            merge_exons()       merge the exons of all transcripts
#            exon_of()           exon number of a position
#            af_axis()           compressed exon axis (windows, ticks)
#            gene_model_plot()   gene model below the AF axis
# Steps:   factored out of figure_haplotype.R without changing any
#          computation; the main figure is byte-identical afterwards
#          (README, section "Per-individual figures").
# Tools:   R 4.5.0; ggplot2, scales, systemfonts
# Modules: R/4.5.0 (loaded by the calling worker)
# Usage:   source(file.path(src_dir, "figure_common.R"))
# ---------------------------------------------------------------------------

BASE <- 7                               # pt, base font size
col_sex   <- c(female = "#C0392B", male = "#2C6FAD", ns = "grey78")
SEX_LAB   <- c(female = "females", male = "males")   # legend text c-j
shape_dt  <- c(DNA = 4, RNA = 1)        # x and o
# Display names of the assemblies in the axis titles of g-j. Labels only: the
# TSVs keep the original contig names so that they match the source data.
ASM_LAB <- c("B236-h1" = "Tb_female-h1", "B236-h2" = "Tb_female-h2",
             "B346-h1" = "Tb_male-h1",   "B346-h2" = "Tb_male-h2")
contig_label <- function(ct) {
  asm <- sub("-[^-]+$", "", ct)                         # "B236-h1-9" -> "B236-h1"
  if (!asm %in% names(ASM_LAB)) stop("No display name for contig ", ct, " (ASM_LAB)")
  paste0(ASM_LAB[[asm]], substring(ct, nchar(asm) + 1))
}
EXON_LAB_PT <- 5                        # pt, exon numbers in the gene model (g-j)
# Minimum width of an exon box as a fraction of the axis width. At ~27 mm
# plot width (g-j) 0.14 is about 3.8 mm - room for "E6" in 5 pt plus a
# visible margin.
EXON_MIN_FRAC <- 0.14
GAP_MIN_FRAC  <- 0.06                   # minimum width of the "//" gap, fraction of the axis
AF_HEIGHTS <- c(3, 1.1)                 # AF plot : gene model

# --- Target genes ------------------------------------------------------------
# Stable label -> haplotype-specific ID. MADS23-1/-2 are MADS-23 (a)/(b) of
# the allele-fraction pipeline (first/second ID in mads, space separated).
# The row order is the panel order in c-f and g-j and the order of the
# per-individual figures. ppa = "" without a gene model.
target_genes <- function(agl11, mads, ppa) {
  mads <- strsplit(mads, " ")[[1]]
  if (length(mads) != 2) stop("GENE_MADS needs exactly two IDs")
  data.frame(label   = c("AGL11", "Pyrophosphatase 4", "MADS23-1", "MADS23-2"),
             af_role = c("AGL11", "Pyrophosphatase 4", "MADS-23 (a)", "MADS-23 (b)"),
             id      = c(agl11, ppa, mads))
}

# --- Font --------------------------------------------------------------------
# Returns list(family, path, path_italic). Stops instead of a silent fallback
# (as af_paired_exon.R), for the regular and the italic face.
fig_font <- function(font_req) {
  fi <- systemfonts::font_info(family = font_req, bold = FALSE, italic = FALSE)
  if (!identical(tolower(fi$family[1]), tolower(font_req)))
    stop(sprintf("Font '%s' missing on %s (fontconfig returns '%s'); stopping instead of a silent fallback.",
                 font_req, Sys.info()[["nodename"]], fi$family[1]))
  # Italic face for italic(P) in a/b. On the compute nodes only fonts/fonts.conf
  # provides it (FONTCONFIG_FILE, worker script); if it is missing,
  # fontconfig silently returns the upright face - hence the same stop rule.
  fi_it <- systemfonts::font_info(family = font_req, bold = FALSE, italic = TRUE)
  if (!identical(tolower(fi_it$family[1]), tolower(font_req)) || !isTRUE(fi_it$italic[1]))
    stop(sprintf("Italic face of '%s' missing on %s (fontconfig returns %s); is FONTCONFIG_FILE set?",
                 font_req, Sys.info()[["nodename"]], fi_it$path[1]))
  list(family = fi$family[1], path = fi$path[1], path_italic = fi_it$path[1])
}

make_theme_pub <- function(font) {
  theme_classic(base_size = BASE, base_family = font) +
    theme(plot.title = element_text(size = BASE + 1.5, hjust = 0.5, margin = margin(b = 2)),
          plot.tag = element_text(size = BASE + 3, face = "bold"),
          axis.title = element_text(size = BASE + 1),
          axis.text = element_text(size = BASE, colour = "black"),
          axis.line = element_line(linewidth = 0.3),
          axis.ticks = element_line(linewidth = 0.3),
          legend.key.size = unit(3.2, "mm"),
          legend.text = element_text(size = BASE + 0.5),
          legend.title = element_blank(),
          legend.background = element_blank(),
          plot.margin = margin(2, 3, 2, 3))
}

empty_panel <- function(title, text, tag, font) {
  ggplot() + annotate("text", x = 0, y = 0, label = text, size = BASE / .pt * 0.95,
                      family = font, colour = "grey40", lineheight = 0.95) +
    labs(title = title, tag = tag) + theme_void(base_size = BASE, base_family = font) +
    theme(plot.title = element_text(size = BASE + 1.5, hjust = 0.5),
          plot.tag = element_text(size = BASE + 3, face = "bold"))
}

# --- Inputs ------------------------------------------------------------------
read_paired <- function(f) {
  if (!nzchar(f) || !file.exists(f)) return(NULL)
  x <- read.delim(f, check.names = FALSE, colClasses = "character")
  if (!nrow(x)) return(NULL)
  for (k in c("pos", "af", "cov")) x[[k]] <- as.numeric(x[[k]])
  x
}
read_exons <- function(f) {
  if (!nzchar(f) || !file.exists(f)) return(NULL)
  x <- read.delim(f, header = FALSE, col.names = c("contig", "start0", "end", "tx"))
  x$gene <- sub("\\.t[0-9]+$", "", x$tx)
  x$start <- x$start0 + 1                                # BED 0-based -> 1-based inclusive
  x
}
read_genes <- function(f) if (nzchar(f) && file.exists(f)) read.delim(f) else NULL

# Merge the exons of all transcripts into one model (merge overlapping
# intervals) and number them along the strand.
merge_exons <- function(e, strand) {
  e <- e[order(e$start), ]
  out <- list(); cs <- e$start[1]; ce <- e$end[1]
  for (i in seq_len(nrow(e))[-1]) {
    if (e$start[i] <= ce + 1) ce <- max(ce, e$end[i])
    else { out[[length(out) + 1]] <- c(cs, ce); cs <- e$start[i]; ce <- e$end[i] }
  }
  out[[length(out) + 1]] <- c(cs, ce)
  m <- data.frame(start = sapply(out, `[`, 1), end = sapply(out, `[`, 2))
  m$exon_no <- if (strand == "-") rev(seq_len(nrow(m))) else seq_len(nrow(m))
  m
}

# Exon number (exon_no) of each position in the merged exons ex; NA outside.
exon_of <- function(pos, ex)
  sapply(pos, function(p) { i <- which(ex$start <= p & p <= ex$end); if (length(i) == 1) ex$exon_no[i] else NA })

# --- Compressed exon axis ------------------------------------------------------
# w: the merged exons to show (start, end, exon_no). Each exon is shown
# +- exon_pad bp, the windows are placed side by side ("//" = omitted
# sequence). Returns list(w with drawing coordinates, gap, xl axis limits,
# to_x() genomic position -> axis, breaks, labels).
# exon_min_frac/gap_min_frac: minimum widths (default as in g-j); the
# per-individual figures need smaller ones because up to six exons share
# one axis there.
af_axis <- function(w, exon_pad, axis_digits, tick_min_frac, id,
                    exon_min_frac = EXON_MIN_FRAC, gap_min_frac = GAP_MIN_FRAC) {
  w <- w[order(w$start), ]
  w$ws <- w$start - exon_pad; w$we <- w$end + exon_pad
  w$elen <- w$end - w$start + 1
  # Minimum width of the exon boxes: an exon whose box would be narrower than
  # exon_min_frac of the axis width is stretched by the factor scale within
  # its window; the flanks (exon_pad) stay 1:1. SNPs in the exon therefore
  # stay at the correct place relative to the exon boundaries, only the scale
  # of this exon differs. The gap ("//") likewise gets a minimum fraction
  # gap_min_frac; otherwise the white "//" covers the box borders when five
  # windows are shown (MADS23-1). Both depend on the axis width T, which in
  # turn depends on them: T is the root of lay(T) - T (uniroot).
  lay <- function(T) {
    v <- w
    v$dlen <- pmax(v$elen, exon_min_frac * T)           # drawn exon width
    v$scale <- v$dlen / v$elen
    v$len <- v$dlen + 2 * exon_pad                      # drawn window width
    gp <- max(0.06 * sum(v$len), 12, gap_min_frac * T)  # gap between windows
    v$off <- c(0, cumsum(v$len + gp)[-nrow(v)])
    v$x0 <- v$off; v$x1 <- v$off + v$len
    list(w = v, gap = gp, xl = c(-gp * 0.3, max(v$x1) + gp * 0.3))
  }
  f <- function(T) diff(lay(T)$xl) - T
  T0 <- diff(lay(0)$xl)                                 # without minimum widths
  # No solution if minimum widths and gaps together take >= 1 of the axis
  # (f stays positive): stop instead of drawing a figure with a wrong scale.
  if (f(1e4 * T0) >= 0)
    stop(id, sprintf(": %d exons x EXON_MIN_FRAC + gaps do not fit on the axis - lower EXON_MIN_FRAC/GAP_MIN_FRAC", nrow(w)))
  L <- lay(uniroot(f, c(T0, 1e4 * T0), tol = 1e-9 * T0)$root)
  w <- L$w; gap <- L$gap; xl <- L$xl
  to_x <- function(p) {
    i <- findInterval(p, w$ws)
    r <- p - w$start[i]                                 # bp from exon start (<0: left flank)
    w$off[i] + exon_pad + ifelse(r < 0, r, ifelse(r <= w$elen[i], r * w$scale[i], w$dlen[i] + (r - w$elen[i])))
  }
  w$xs <- to_x(w$start); w$xe <- to_x(w$end + 1)
  # Axis labels: centre of each window in Mb.
  mid <- (w$start + w$end) / 2
  # Fixed number of decimal places for all panels (FIG_AXIS_DIGITS,
  # default 4 = 0.1 kb).
  dig <- axis_digits
  # If two windows are too close on the axis (neighbouring exons), only the
  # first one is labelled; the exon number in the gene model remains for all.
  bx <- (w$x0 + w$x1) / 2; keep <- logical(length(bx)); last <- -Inf
  # Minimum distance FIG_TICK_MIN_FRAC of the axis width, so that the rotated
  # four-decimal labels do not touch.
  for (i in seq_along(bx)) if (bx[i] - last >= tick_min_frac * diff(xl)) { keep[i] <- TRUE; last <- bx[i] }
  tick_lab <- formatC(mid[keep] / 1e6, format = "f", digits = dig)
  if (anyDuplicated(tick_lab))
    stop(id, ": axis labels not unique at ", dig, " decimal places - increase FIG_AXIS_DIGITS")
  list(w = w, gap = gap, xl = xl, to_x = to_x, breaks = bx[keep], labels = tick_lab)
}

# --- Gene model ----------------------------------------------------------------
# Exons as boxes, gaps marked with "//", arrow at the 3' end. ax = af_axis().
# xlab_colour "transparent" keeps the height without showing the axis title.
gene_model_plot <- function(ax, strand, xlab, font, xlab_colour = "black") {
  w <- ax$w; xl <- ax$xl
  brk <- if (nrow(w) > 1) data.frame(x = (w$x1[-nrow(w)] + w$x0[-1]) / 2) else data.frame(x = numeric(0))
  y0 <- 0; h <- 0.32
  ar_x <- if (strand == "-") c(xl[2], xl[1]) else c(xl[1], xl[2])   # arrow points 5' -> 3'
  ggplot() +
    geom_segment(aes(x = ar_x[1], xend = ar_x[2], y = y0, yend = y0), linewidth = 0.3,
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    # Draw "//" before the boxes: with five windows (MADS23-1) the gap is
    # narrower than the white "//", which would otherwise cut the box borders.
    geom_label(data = brk, aes(x = x, y = y0, label = "//"), size = (BASE - 0.5) / .pt, family = font,
               linewidth = 0, fill = "white", label.padding = unit(0.2, "mm")) +
    geom_rect(data = w, aes(xmin = xs, xmax = xe, ymin = y0 - h, ymax = y0 + h),
              fill = "white", colour = "black", linewidth = 0.3) +
    # Exon number centred in the box, uniformly EXON_LAB_PT; boxes that would
    # be too narrow are stretched to the minimum width.
    geom_text(data = w, aes(x = (xs + xe) / 2, y = y0, label = paste0("E", exon_no)),
              size = EXON_LAB_PT / .pt, family = font, vjust = 0.5) +
    scale_x_continuous(limits = xl, expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1, 0.5)) +
    labs(x = xlab) +
    theme_void(base_size = BASE, base_family = font) +
    theme(axis.title.x = element_text(size = BASE, margin = margin(t = 1), colour = xlab_colour),
          plot.margin = margin(0, 3, 2, 3))
}
