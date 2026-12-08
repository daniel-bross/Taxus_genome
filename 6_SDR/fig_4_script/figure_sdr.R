#!/usr/bin/env Rscript
# Genome-wide GWAS, FST, nucleotide diversity and chromosome quotient on both
# haplotypes of a Taxus baccata assembly, mirrored around their synteny.
#
# Usage: Rscript figure_sdr.R [female|male] [data_dir] [output.png]
#   female = B23-6 (default), male = B34-6
#
# Input files in data_dir:
#   <haplotype>/chroms.tsv            idx, chrom, label, len
#   <haplotype>/gwas_points.full.tsv  chrom, ps, p (thinned SNP set)
#   <haplotype>/gwas_meta.full.txt    key-value; n_total = number of SNPs tested
#   <haplotype>/fst_win.full.tsv      chrom, win, fst_mean (100 kb windows)
#   <haplotype>/pi_win.full.tsv       chrom, win, pop, pi (100 kb windows)
#   <haplotype>/cq_block.cq3.tsv      chrom, start, end, {female,male}_msum
#   <haplotype>/cov_meta.cq3.txt      key-value; hemi_group, noc_group
#   <haplotype>/best_windows.cq3.tsv  screen, chrom, start, mean_{female,male}
#   syri/<file>                       SyRI records, haplotype 1 = reference

suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(cowplot); library(ragg); library(grid)
})

args     <- commandArgs(trailingOnly = TRUE)
ASSEMBLY <- if (length(args) >= 1) args[1] else "female"
DATA_DIR <- if (length(args) >= 2) args[2] else "data"
OUT      <- if (length(args) >= 3) args[3] else sprintf("figure_sdr_%s.png", ASSEMBLY)

CONFIG <- list(
  female = list(haps = c("vpTaxBacc_B23-6_hap1", "vpTaxBacc_B23-6_hap2"),
                syri = "hap1_ref_hap2_qry.tsv"),
  male   = list(haps = c("vpTaxBacc_B34-6_hap1", "vpTaxBacc_B34-6_hap2"),
                syri = "B34-6_hap1_ref_hap2_qry.tsv"))
if (!ASSEMBLY %in% names(CONFIG)) stop("assembly must be 'female' or 'male'")
CFG <- CONFIG[[ASSEMBLY]]

## ---- settings ----------------------------------------------------------------
WIDTH    <- 180                # figure width (mm)
DPI      <- 600
ROW_UNIT <- 16                 # mm per unit of relative row height
PX       <- round(WIDTH / 25.4 * DPI)
X_EXPAND <- c(0.004, 0)

CHROM_GAP  <- 0.009            # gap between chromosomes, fraction of total length
GRID_MAJOR <- 0.5e9            # vertical grid (bp)
GRID_MINOR <- 0.1e9
PI_SPAN    <- 5e6              # rolling-mean span for pi (bp)
PI_WIN     <- 1e5              # pi window size (bp)
CQ_MAX     <- 2.2              # larger quotients are drawn at this value
MIN_SV     <- 1e5              # smallest rearrangement drawn (bp)
PT_GWAS    <- 0.55

FEMALE <- "#C0392B"; MALE <- "#2C6FAD"; BEST <- "#C0392B"
BAND   <- c("#52514e", "#a8a6a0")
INK    <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
AXIS   <- "#c3c2b7"; GRID <- "#e1e0d9"; GRID_LIGHT <- "#efeee9"
SURF   <- "#ffffff"; TILE <- "#EBEBEB"
COL_SYN <- "#d9d7d0"; COL_INV <- "#d9951a"; COL_REA <- "#2e8b57"; COL_BAR <- "#4a4945"

## ---- themes ------------------------------------------------------------------
base_theme <- theme_classic(base_size = 7) +
  theme(plot.background   = element_rect(fill = SURF, colour = NA),
        panel.background  = element_rect(fill = SURF, colour = NA),
        axis.line         = element_line(colour = AXIS, linewidth = 0.25),
        axis.ticks        = element_line(colour = AXIS, linewidth = 0.25),
        axis.text         = element_text(colour = INK2),
        axis.title        = element_text(colour = INK),
        axis.title.y      = element_text(margin = margin(r = 2), vjust = 0.5),
        plot.margin       = margin(2, 7, 1, 4),
        plot.title        = element_text(colour = INK, size = 7, face = "bold",
                                         hjust = 0, margin = margin(b = 1)),
        legend.background = element_blank(), legend.key = element_blank(),
        legend.text       = element_text(colour = INK2, size = 6),
        legend.title      = element_blank(), legend.key.size = unit(6, "pt"))

no_x <- theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
              axis.ticks.x = element_blank(), axis.line.x = element_blank())

chrom_axis <- list(
  labs(x = "Chromosome"),
  theme(axis.text.x  = element_text(colour = INK2, size = 6, margin = margin(t = 1.5)),
        axis.title.x = element_text(colour = INK, size = 7, margin = margin(t = 1))))

legend_topright <- theme(
  legend.position = "inside", legend.position.inside = c(0.994, 1.02),
  legend.justification = c(1, 1), legend.direction = "horizontal",
  legend.margin = margin(1, 2, 1, 2),
  legend.background = element_rect(fill = SURF, colour = NA))

## ---- input -------------------------------------------------------------------
read_meta <- function(file) {
  m <- fread(file, header = FALSE, sep = "\t", select = 1:2, col.names = c("k", "v"))
  setNames(as.character(m$v), m$k)
}

read_hap <- function(hap) {
  path <- function(f) file.path(DATA_DIR, hap, f)
  chroms <- fread(path("chroms.tsv"))
  setorder(chroms, idx)
  chroms[, len := as.numeric(len)]
  gap <- CHROM_GAP * sum(chroms$len)
  chroms[, offset := cumsum(shift(len, fill = 0)) + (seq_len(.N) - 1) * gap]
  glen <- sum(chroms$len) + (nrow(chroms) - 1) * gap
  setkey(chroms, chrom)
  cumx <- function(ch, pos) chroms[.(ch), offset] + as.numeric(pos)
  placed <- function(d) d[chrom %in% chroms$chrom]

  gwas <- placed(fread(path("gwas_points.full.tsv")))
  gwas[, `:=`(x = cumx(chrom, ps), y = -log10(p))]
  gwas[chroms, on = "chrom", band := factor(i.idx %% 2)]
  bonf <- -log10(0.05 / as.numeric(read_meta(path("gwas_meta.full.txt"))[["n_total"]]))

  fst <- placed(fread(path("fst_win.full.tsv"), na.strings = c("NA", "NaN")))
  fst <- fst[!is.na(fst_mean), .(chrom, win, fst = fst_mean, x = cumx(chrom, win))]

  pi <- placed(fread(path("pi_win.full.tsv")))
  pi[, x := cumx(chrom, win)]

  # Chromosome quotient: sex not required to carry every sequence of the
  # assembly / sex that is (M/F on a female, F/M on a male assembly).
  cov  <- read_meta(path("cov_meta.cq3.txt"))
  hemi <- cov[["hemi_group"]]; other <- cov[["noc_group"]]
  initial <- function(s) toupper(substr(s, 1, 1))
  cq <- placed(fread(path("cq_block.cq3.tsv")))
  cq[, `:=`(x = cumx(chrom, (start + end) / 2),
            q = pmin(get(paste0(other, "_msum")) / get(paste0(hemi, "_msum")), CQ_MAX))]
  best <- placed(fread(path("best_windows.cq3.tsv")))
  best[, `:=`(x = cumx(chrom, start),
              y = pmin(get(paste0("mean_", other)) / get(paste0("mean_", hemi)), CQ_MAX))]

  list(chroms = chroms, glen = glen, gwas = gwas, bonf = bonf, fst = fst, pi = pi,
       cq = cq, best = best, cq_label = paste0(initial(other), "/", initial(hemi)),
       sex_chrom = if (hemi == "male") c(lo = "Y", hi = "X") else c(lo = "W", hi = "Z"))
}

H <- lapply(CFG$haps, read_hap)

## y-ranges shared by both haplotypes
over_haps <- function(f) vapply(H, f, numeric(1))
YMAX_GWAS <- ceiling(max(over_haps(function(h) max(h$gwas$y, h$bonf))) * 100) / 100
YLIM_FST  <- c(min(over_haps(function(h) min(h$fst$fst))),
               max(over_haps(function(h) max(h$fst$fst))))
YMAX_PI   <- max(over_haps(function(h) quantile(h$pi$pi, 0.995, na.rm = TRUE)))

## ---- panel elements ----------------------------------------------------------
x_scale <- function(h)
  scale_x_continuous(limits = c(0, h$glen), expand = X_EXPAND,
                     breaks = h$chroms$offset + h$chroms$len / 2, labels = h$chroms$label)

y_breaks <- function(lo, hi) { b <- pretty(c(lo, hi), 3); b[b >= lo & b <= hi] }

## vertical grid, every GRID_MAJOR / GRID_MINOR bp from each chromosome start
v_grid <- function(h, col_major, col_minor, lw_minor) {
  at <- function(step) h$chroms[, .(pos = seq(0, len, by = step)), by = .(chrom, offset)]
  mj <- at(GRID_MAJOR)
  mn <- at(GRID_MINOR)[abs(pos / GRID_MAJOR - round(pos / GRID_MAJOR)) > 1e-9]
  list(geom_vline(xintercept = mn$offset + mn$pos, colour = col_minor, linewidth = lw_minor),
       geom_vline(xintercept = mj$offset + mj$pos, colour = col_major, linewidth = 0.2))
}

## grey chromosome tiles with a white grid, drawn beneath the data
tiles <- function(h, breaks) {
  o <- h$chroms[order(offset), .(x = offset, xend = offset + len)]
  seg <- o[rep(seq_len(.N), length(breaks))][, y := rep(breaks, each = nrow(o))]
  list(geom_rect(data = o, aes(xmin = x, xmax = xend, ymin = -Inf, ymax = Inf),
                 inherit.aes = FALSE, fill = TILE, colour = NA),
       geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = y),
                    inherit.aes = FALSE, colour = SURF, linewidth = 0.2),
       v_grid(h, SURF, SURF, 0.1))
}

## ---- GWAS --------------------------------------------------------------------
panel_gwas <- function(h) {
  # keep the top point per cell of a grid matched to the point size
  k  <- PT_GWAS / 0.30
  d  <- copy(h$gwas)
  d[, `:=`(cx = floor(x / (h$glen / PX * k)), cy = floor(y / (0.015 * k)))]
  d  <- d[d[, .I[which.max(y)], by = .(cx, cy)]$V1]
  ggplot(d, aes(x, y, colour = band)) +
    v_grid(h, GRID, GRID_LIGHT, 0.15) +
    geom_point(size = PT_GWAS, stroke = 0, shape = 16) +
    scale_colour_manual(values = BAND, guide = "none") +
    geom_hline(yintercept = h$bonf, colour = MUTED, linetype = "dashed", linewidth = 0.3) +
    x_scale(h) +
    scale_y_continuous(breaks = pretty(c(0, YMAX_GWAS), 3), limits = c(0, YMAX_GWAS),
                       expand = expansion(mult = c(0.02, 0.18))) +
    labs(title = "GWAS", y = expression(-log[10] * italic(P))) +
    base_theme + no_x
}

## ---- FST ---------------------------------------------------------------------
panel_fst <- function(h) {
  # mean and min-max range per pixel column
  w <- h$glen / PX
  d <- h$fst[, .(lo = min(fst), hi = max(fst), mu = mean(fst)),
             by = .(px = floor(x / w), chrom)][, x := (px + 0.5) * w]
  br <- y_breaks(YLIM_FST[1], YLIM_FST[2])
  ggplot(d) +
    tiles(h, br) +
    geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.2) +
    geom_linerange(aes(x = x, ymin = lo, ymax = hi), colour = INK,
                   linewidth = 0.18, alpha = 0.45) +
    geom_line(aes(x = x, y = mu, group = chrom), colour = INK, linewidth = 0.22) +
    x_scale(h) +
    scale_y_continuous(breaks = br, limits = YLIM_FST,
                       expand = expansion(mult = c(0.04, 0.10))) +
    labs(title = expression(bold(F)[bolditalic("ST")]), y = expression(F[italic("ST")])) +
    base_theme + no_x
}

## ---- nucleotide diversity ----------------------------------------------------
## Centred rolling mean over exactly PI_SPAN bp; NA where the span leaves the
## chromosome or fewer than half of its windows have data.
roll_mean <- function(win, y) {
  k <- as.integer(round(win / PI_WIN)); half <- as.integer(round(PI_SPAN / PI_WIN / 2))
  n <- max(k) + 1L
  v <- numeric(n); cnt <- integer(n); ok <- !is.na(y)
  v[k[ok] + 1L] <- y[ok]; cnt[k[ok] + 1L] <- 1L
  cv <- c(0, cumsum(v)); cc <- c(0L, cumsum(cnt))
  lo <- k - half; hi <- k + half - 1L
  out <- rep(NA_real_, length(k)); inside <- lo >= 0 & hi <= n - 1L
  m <- cc[hi[inside] + 2L] - cc[lo[inside] + 1L]
  out[inside] <- ifelse(m >= half, (cv[hi[inside] + 2L] - cv[lo[inside] + 1L]) / m, NA_real_)
  out
}

panel_pi <- function(h) {
  d <- copy(h$pi)
  setorder(d, pop, chrom, win)
  d[, pi_roll := roll_mean(win, pi), by = .(pop, chrom)]
  d[, pop := factor(pop, levels = c("female", "male"))]
  set.seed(1)
  shuffled <- d[sample(.N)]                # so neither sex is drawn over the other
  br <- y_breaks(0, YMAX_PI)
  ggplot(d, aes(colour = pop)) +
    tiles(h, br) +
    geom_point(data = shuffled, aes(x = x, y = pi), size = 0.3, stroke = 0,
               shape = 16, alpha = 0.15) +
    geom_line(aes(x = x, y = pi_roll, group = interaction(chrom, pop)),
              linewidth = 0.3, alpha = 0.85) +
    scale_colour_manual(values = c(female = FEMALE, male = MALE)) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, linewidth = 0.7, size = 0))) +
    x_scale(h) +
    scale_y_continuous(breaks = br, expand = expansion(mult = c(0.05, 0.12))) +
    coord_cartesian(ylim = c(0, YMAX_PI)) +
    labs(title = "Nucleotide diversity", y = expression(pi)) +
    base_theme + no_x + legend_topright
}

## ---- chromosome quotient -----------------------------------------------------
panel_cq <- function(h) {
  sc <- h$sex_chrom
  b  <- h$best
  # window labels are centred on their marker, or moved left of the line label
  text_w <- function(s) nchar(s) / (WIDTH * 0.83)
  lab    <- sprintf("best single %s window", b$screen)
  xmax   <- 1 - text_w("Z-hemizygous") - 0.012
  clash  <- b$x / h$glen + text_w(lab) / 2 > xmax
  below  <- b$y < 1
  ggplot(h$cq, aes(x = x, y = q)) +
    tiles(h, 0:2) +
    geom_hline(yintercept = 1, colour = MUTED, linetype = "dotted", linewidth = 0.25) +
    geom_point(size = 0.7, stroke = 0, shape = 16, colour = INK, alpha = 0.12) +
    geom_hline(yintercept = c(0, 2), colour = MUTED, linetype = "dashed", linewidth = 0.25) +
    annotate("text", x = h$glen, y = c(2, 0),
             label = sprintf("%s-hemizygous", c(sc[["hi"]], sc[["lo"]])),
             hjust = 1, vjust = c(-0.25, 1.25), size = 5.5 / .pt, colour = INK2) +
    geom_point(data = b, aes(x = x, y = y, shape = screen), inherit.aes = FALSE,
               colour = BEST, size = 1.9, stroke = 0.6) +
    scale_shape_manual(values = c(W = 6, Y = 6, Z = 2, X = 2), guide = "none") +
    annotate("text", x = ifelse(clash, xmax * h$glen, b$x), y = ifelse(below, 0, 2),
             label = lab, hjust = ifelse(clash, 1, 0.5),
             vjust = ifelse(below, 1.25, -0.25), size = 5.5 / .pt, colour = INK2) +
    x_scale(h) +
    scale_y_continuous(breaks = 0:2) +
    coord_cartesian(ylim = c(-0.55, 2.55), expand = FALSE, clip = "off") +
    labs(title = "Chromosome quotient", y = h$cq_label) +
    base_theme + no_x
}

## ---- synteny -----------------------------------------------------------------
panel_synteny <- function(h1, h2) {
  Y1 <- 0.68; Y2 <- 0.32; BAR <- 0.05      # ribbon ends and bar height
  CLASSES <- c("Syntenic", "Inversion", "Translocation / duplication")
  frac <- function(h, label, pos)
    (h$chroms$offset[match(label, as.character(h$chroms$label))] + as.numeric(pos)) / h$glen

  sy <- fread(file.path(DATA_DIR, "syri", CFG$syri))
  sy[, `:=`(rc = sub("^chr_", "", ref_chr), qc = sub("^chr_", "", qry_chr),
            len = pmax(ref_end - ref_start, abs(qry_end - qry_start)) + 1)]
  sy[, cls := fifelse(type == "SYN", CLASSES[1], fifelse(type == "INV", CLASSES[2], CLASSES[3]))]
  sy <- sy[type == "SYN" | len >= MIN_SV]

  # SyRI lists query coordinates in ascending order also for inverted blocks
  inv <- sy$type %in% c("INV", "INVTR", "INVDP")
  sy[, `:=`(x1 = frac(h1, rc, ref_start), x2 = frac(h1, rc, ref_end),
            b1 = frac(h2, qc, fifelse(inv, qry_end, qry_start)),
            b2 = frac(h2, qc, fifelse(inv, qry_start, qry_end)), id = .I)]
  tt <- seq(0, 1, length.out = 16); ss <- 3 * tt^2 - 2 * tt^3
  rib <- sy[, .(x = c(x1 + (b1 - x1) * ss, b2 + (x2 - b2) * ss),
                y = c(Y1 + (Y2 - Y1) * tt, Y2 + (Y1 - Y2) * tt)), by = .(id, cls)]
  rib[, cls := factor(cls, levels = CLASSES)]
  setorder(rib, cls, id)

  bars <- rbind(
    h1$chroms[, .(xmin = offset / h1$glen, xmax = (offset + len) / h1$glen,
                  ymin = Y1, ymax = Y1 + BAR, lab = label, ylab = Y1 + BAR + 0.08)],
    h2$chroms[, .(xmin = offset / h2$glen, xmax = (offset + len) / h2$glen,
                  ymin = Y2 - BAR, ymax = Y2, lab = label, ylab = Y2 - BAR - 0.08)])
  bar_layers <- lapply(seq_len(nrow(bars)), function(i)
    annotation_custom(roundrectGrob(r = unit(0.5, "mm"), gp = gpar(fill = COL_BAR, col = NA)),
                      xmin = bars$xmin[i], xmax = bars$xmax[i],
                      ymin = bars$ymin[i], ymax = bars$ymax[i]))

  ggplot() +
    geom_polygon(data = rib, aes(x, y, group = id, fill = cls), colour = NA, alpha = 0.85) +
    # outlined, as these are too narrow to be visible as a fill (width not to scale)
    geom_polygon(data = rib[cls == CLASSES[3]], aes(x, y, group = id),
                 fill = NA, colour = COL_REA, linewidth = 0.2) +
    bar_layers +
    geom_text(data = bars, aes(x = (xmin + xmax) / 2, y = ylab, label = lab),
              size = 6 / .pt, colour = INK2) +
    scale_fill_manual(values = setNames(c(COL_SYN, COL_INV, COL_REA), CLASSES)) +
    scale_x_continuous(limits = c(0, 1), expand = X_EXPAND, breaks = NULL) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0),
                       breaks = c(Y2 - BAR / 2, Y1 + BAR / 2), labels = c("Hap. 2", "Hap. 1")) +
    labs(title = "Synteny (SyRI)", y = NULL, x = NULL) +
    base_theme +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.994, 1),
          legend.justification = c(1, 0), legend.direction = "horizontal",
          legend.key.size = unit(5, "pt"), legend.margin = margin(0, 0, 1, 0))
}

## ---- assemble ----------------------------------------------------------------
panels <- list(panel_fst(H[[1]]), panel_pi(H[[1]]), panel_gwas(H[[1]]), panel_cq(H[[1]]),
               panel_synteny(H[[1]], H[[2]]),
               panel_cq(H[[2]]), panel_gwas(H[[2]]), panel_pi(H[[2]]),
               panel_fst(H[[2]]) + chrom_axis)
heights <- c(0.8, 0.8, 1.1, 0.9, 1.0, 0.9, 1.1, 0.8, 0.8 + 0.35)

## equal widths of the y-axis title and label columns
grobs <- lapply(panels, ggplotGrob)
ycols <- unique(grobs[[1]]$layout$l[grobs[[1]]$layout$name %in% c("ylab-l", "axis-l")])
for (j in ycols) {
  w <- do.call(unit.pmax, lapply(grobs, function(g) g$widths[j]))
  for (i in seq_along(grobs)) grobs[[i]]$widths[j] <- w
}
fig <- plot_grid(plotlist = grobs, ncol = 1, rel_heights = heights,
                 labels = letters[seq_along(grobs)], label_size = 8,
                 label_fontface = "bold", label_colour = INK,
                 label_x = 0, label_y = 1, hjust = -0.4, vjust = 1.35)

## haplotype brackets on the right edge, meeting in the middle of the synteny panel
SIDE   <- 0.035; PAD <- 0.012; MIDGAP <- 0.006
bottom <- 1 - cumsum(heights) / sum(heights)
ymid   <- bottom[5] + (bottom[4] - bottom[5]) * 0.41
spans  <- list(c(1 - PAD, ymid + MIDGAP), c(ymid - MIDGAP, PAD))
strip  <- ggdraw()
for (k in 1:2) {
  s <- spans[[k]]
  strip <- strip +
    draw_line(x = c(0.15, 0.3, 0.3, 0.15), y = c(s[1], s[1], s[2], s[2]),
              colour = INK, linewidth = 0.3) +
    draw_label(sprintf("Haplotype %d", k), x = 0.62, y = mean(s), angle = -90,
               size = 7, fontface = "bold", colour = INK)
}
fig <- plot_grid(fig, strip, nrow = 1, rel_widths = c(1 - SIDE, SIDE))

agg_png(OUT, width = WIDTH, height = sum(heights) * ROW_UNIT, units = "mm", res = DPI,
        background = SURF)
print(fig)
invisible(dev.off())
