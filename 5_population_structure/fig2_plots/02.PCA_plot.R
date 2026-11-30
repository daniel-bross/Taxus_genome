
library(ggplot2)

## =============================================================================
## 1. INPUT / OUTPUT  -- change file names and column names here
## =============================================================================
infile   <- "data/fig2_sample_info.tsv"
outstem  <- "Fig2_PCA_PC1_PC2"      # output files get .pdf / .png appended

col_x     <- "PC1"        # column holding PC1
col_y     <- "PC2"        # column holding PC2
col_color <- "Origin"     # column mapped to COLOUR (Germany/Poland/Unknown)
col_shape <- "pheno"      # column mapped to SHAPE  (female / male)

## Axis labels -----------------------------------------------------------------
## !! CHECK THESE !! The PC1/PC2 values in fig2_sample_info.tsv changed on
## 2026-08-13 (PC1 max went 0.2153 -> 0.2575, PC2 max 0.1022 -> 0.1647), so the
## percentages below are from the PREVIOUS run and are almost certainly stale.
## Re-read them from the eigenvalues of the current PCA before submitting.
lab_x <- "PC1 (3.21%)"
lab_y <- "PC2 (2.22%)"

## =============================================================================
## 2. FIGURE SIZE 
## =============================================================================

## 01, 02 and 03 must all use the same numbers - change all three together.
FIG_W <- 60       # panel width  in mm  (3 x 60 = 180 mm)
FIG_H <- 65       # panel height in mm
DPI   <- 600      # raster resolution for the PNG (journals: 300-600)


PANEL_ASPECT <- 1.09

## =============================================================================
## 3. TEXT SIZES  -- all font sizes in POINTS
## =============================================================================
## These match 01 and 03. Keep them in step across panels. They were dropped
## by ~1 pt from the old 105 mm layout: the type is physically the same size
## whatever the panel width, so at 60 mm it takes up proportionally more room.
FONT_FAMILY   <- "sans"   # "sans" = Helvetica/Arial-like; or "serif"
SIZE_BASE     <- 7        # global fallback size
SIZE_AXISTIT  <- 7        # "PC1 (3.21%)" / "PC2 (2.22%)"
SIZE_AXISTXT  <- 6        # numeric tick labels
SIZE_LEGTIT   <- 6.5      # legend headings ("Origin", "Sex")
SIZE_LEGTXT   <- 6        # legend entries (Germany, Poland, Unknown, ...)
SIZE_TAG      <- 8        # panel letter ("A", "B", ...) if used - see section 7

## =============================================================================
## 4. MARK SIZES  -- points, lines, spacing (mm / ggplot units)
## =============================================================================
PT_SIZE       <- 1.5      # point size (ggplot units ~ mm). Down from 1.7: the
                          #   points are physically unchanged by a smaller
                          #   panel, so they smear together at 60 mm
PT_STROKE     <- 0.2      # thickness of the point outline
PT_ALPHA      <- 0.85     # 1 = opaque; lower if points overlap a lot
PT_OUTLINE    <- "grey25" # outline colour of the filled points; matches the
                          #   map panel. "white" separates overlaps more
PT_KEY_BUMP   <- 0.7      # legend keys are drawn PT_SIZE + this, so the key
                          #   stays readable even though the data points shrank
LINE_AXIS     <- 0.25     # axis line / tick thickness (mm)
LINE_GRID     <- 0.15     # gridline thickness (mm); set to NA to drop the grid
TICK_LEN      <- 1.0      # tick mark length (pt)
N_BREAKS      <- 4        # tick labels per axis; the default 5-6 collide on a
                          #   40 mm-wide panel
LEG_KEY       <- 2.6      # legend key box size (mm)
LEG_SPACING   <- 1.0      # gap between the two legends (mm)

## Legend placement. Both legends sit INSIDE the panel, stacked in one box in
## the TOP-RIGHT corner. That corner is empty in this data: everything with
## PC1 > 0.1 is the Poland cluster, which sits at PC2 < -0.09, and everything
## with PC1 < -0.05 sits at PC2 < 0. Keeping the legend inside also stops it
## eating ~15 mm out of the column, which would shrink this panel relative to
## the map. Same three settings as 03.Map_plot.R.
LEG_INSIDE      <- TRUE            # FALSE = legend outside, on the right
LEG_INSIDE_POS  <- c(0.99, 0.99)   # x, y as fractions of the panel
LEG_INSIDE_JUST <- c(1, 1)         # which corner of the legend sits at POS
                                   #   c(1,1) = top-right, c(0,1) = top-left
LEG_INSIDE_BG   <- 0.7             # opacity of the white box behind it; 0 = none
PLOT_MARGIN   <- c(1, 1, 1, 1)   # t, r, b, l outer margin in mm - trim to 0
                                 #   when assembling panels to kill white space

## =============================================================================
## 5. COLOURS AND SHAPES  -- change the palette / symbols here
## =============================================================================
## IDENTICAL to PAL_ORIGIN in 03.Map_plot.R - Paul Tol's "high contrast"
## qualitative scheme: colour-blind safe and still distinguishable in greyscale
## print. Keep the two scripts in sync or the panels will disagree.
PAL_ORIGIN <- c("Germany" = "#004488",   # deep blue
                "Poland"  = "#BB5566",   # muted red
                "Unknown" = "#DDAA33")   # ochre / gold
## The order above is also the LEGEND order.

## Filled plotting symbols: 21 = circle, 22 = square, 24 = triangle up,
## 23 = diamond, 25 = triangle down. Must be 21-25 to keep the fill aesthetic.
SHP_SEX <- c("female" = 21,
             "male"   = 24)

## Which raw value(s) in the Origin column mean "not known". The sheet already
## says "Unknown"; "other" is kept here so older copies of the file still work.
ORIGIN_UNKNOWN_FROM <- c("other", "Unknown")

## Draw order - groups listed later sit on top. Unknown first so the named
## populations are never buried under it.
ORIGIN_DRAW_ORDER <- c("Unknown", "Germany", "Poland")

## Legend headings ------------------------------------------------------------
LEG_TITLE_COLOR <- "Origin"
LEG_TITLE_SHAPE <- "Sex"

## =============================================================================
## 6. READ AND PREPARE DATA  (nothing to tune below unless noted)
## =============================================================================
## ENCODING: the current fig2_sample_info.tsv is plain ASCII, so UTF-8 reads it
## correctly. Earlier copies were ISO-8859-1 - if you restore the accented site
## names, export as UTF-8 and this line keeps working. (If you re-export as
## latin1 instead, change fileEncoding or the read silently truncates at the
## first accented character.)
d <- read.delim(infile, sep = "\t", header = TRUE,
                stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(nrow(d) > 0, all(c(col_x, col_y, col_color, col_shape) %in% names(d)))

## fold any legacy "other" label into "Unknown"
d[[col_color]][d[[col_color]] %in% ORIGIN_UNKNOWN_FROM] <- "Unknown"

## fix the plotting order of the legend entries (edit the levels to reorder)
d[[col_color]] <- factor(d[[col_color]], levels = names(PAL_ORIGIN))
d[[col_shape]] <- factor(d[[col_shape]], levels = names(SHP_SEX))

stopifnot(!anyNA(d[[col_color]]), !anyNA(d[[col_shape]]))  # catches typos above

## draw order only - this does NOT change the legend order, which follows the
## factor levels set above
d <- d[order(match(as.character(d[[col_color]]), ORIGIN_DRAW_ORDER)), ]

message("Plotting ", nrow(d), " individual(s).")
print(table(d[[col_color]], d[[col_shape]]))

## =============================================================================
## 7. THE PLOT
## =============================================================================
p_pca <- ggplot(d, aes(x = .data[[col_x]], y = .data[[col_y]],
                       fill = .data[[col_color]], shape = .data[[col_shape]])) +
  ## reference lines at the origin - delete these two lines if not wanted
  geom_hline(yintercept = 0, colour = "grey85", linewidth = LINE_GRID) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = LINE_GRID) +
  geom_point(size   = PT_SIZE,
             stroke = PT_STROKE,
             alpha  = PT_ALPHA,
             colour = PT_OUTLINE) +
  scale_fill_manual(values = PAL_ORIGIN, name = LEG_TITLE_COLOR) +
  scale_shape_manual(values = SHP_SEX,   name = LEG_TITLE_SHAPE) +
  ## make the Origin legend show a circle filled with the origin colour, and
  ## the Sex legend show grey symbols (so the two legends stay readable)
  guides(
    fill  = guide_legend(order = 1, title.position = "top",
                         override.aes = list(shape = 21,
                                             size = PT_SIZE + PT_KEY_BUMP,
                                             alpha = 1)),
    shape = guide_legend(order = 2, title.position = "top",
                         override.aes = list(fill = "grey60",
                                             size = PT_SIZE + PT_KEY_BUMP,
                                             alpha = 1))
  ) +
  labs(x = lab_x, y = lab_y) +
  ## panel letter for a multi-panel figure: uncomment the next line, or let
  ## patchwork's plot_annotation(tag_levels = "A") letter all three at once
  # labs(tag = "B") +
  ## expand the panel slightly so no point sits on the frame; n.breaks keeps
  ## the tick labels from colliding on a 40 mm-wide panel
  scale_x_continuous(expand = expansion(mult = 0.06), n.breaks = N_BREAKS) +
  scale_y_continuous(expand = expansion(mult = 0.06), n.breaks = N_BREAKS) +
  theme_bw(base_size = SIZE_BASE, base_family = FONT_FAMILY) +
  theme(
    ## ---- panel / axes -------------------------------------------------------
    panel.border     = element_rect(colour = "black", linewidth = LINE_AXIS,
                                    fill = NA),
    panel.grid.major = element_line(colour = "grey92", linewidth = LINE_GRID),
    panel.grid.minor = element_blank(),   # remove for a denser grid
    axis.line        = element_blank(),
    axis.ticks       = element_line(colour = "black", linewidth = LINE_AXIS),
    axis.ticks.length = unit(TICK_LEN, "pt"),
    axis.title       = element_text(size = SIZE_AXISTIT, colour = "black"),
    axis.text        = element_text(size = SIZE_AXISTXT, colour = "black"),
    ## ---- panel shape --------------------------------------------------------
    aspect.ratio     = PANEL_ASPECT,   # NA = fill the column; see section 2
    ## ---- legend -------------------------------------------------------------
    ## legend.position is NOT set here - it comes from `leg_theme` below, which
    ## handles the inside/outside choice made in section 4
    legend.direction  = "vertical",
    legend.box        = "vertical",     # the two legends stacked in one box
    legend.title      = element_text(size = SIZE_LEGTIT, colour = "black"),
    legend.text       = element_text(size = SIZE_LEGTXT, colour = "black"),
    legend.key.size   = unit(LEG_KEY, "mm"),
    legend.spacing.x  = unit(LEG_SPACING, "mm"),
    legend.spacing.y  = unit(LEG_SPACING, "mm"),
    legend.margin     = margin(1, 1, 1, 1),
    legend.key        = element_blank(),
    ## ---- outer frame --------------------------------------------------------
    plot.tag        = element_text(size = SIZE_TAG, face = "bold"),
    plot.margin     = unit(PLOT_MARGIN, "mm")
  )

## ggplot2 3.5.0 renamed the inside-legend arguments; this works either way.
## Identical helper to the one in 03.Map_plot.R.
leg_theme <- if (!LEG_INSIDE) {
  theme(legend.position = "right", legend.background = element_blank())
} else {
  inside <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside", legend.position.inside = LEG_INSIDE_POS)
  } else {
    theme(legend.position = LEG_INSIDE_POS)
  }
  inside +
    theme(legend.justification = LEG_INSIDE_JUST,
          ## a faint white box so the keys stay readable over any stray points
          legend.background = if (LEG_INSIDE_BG > 0)
            element_rect(fill = alpha("white", LEG_INSIDE_BG), colour = NA)
          else element_blank())
}
p_pca <- p_pca + leg_theme



## =============================================================================
## 8. SAVE  -- units are mm, so the file is exactly FIG_W x FIG_H on paper
## =============================================================================

ggsave(paste0(outstem, ".pdf"), p_pca, width = FIG_W, height = FIG_H,
       units = "mm", device = cairo_pdf)          # vector: use this for submission
ggsave(paste0(outstem, ".png"), p_pca, width = FIG_W, height = FIG_H,
       units = "mm", dpi = DPI, bg = "white")     # raster: for quick checking

