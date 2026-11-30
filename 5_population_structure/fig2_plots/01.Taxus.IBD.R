pkgs <- c("dplyr", "tidyr", "geosphere", "vegan", "cowplot", "ggplot2")
missing <- pkgs[!pkgs %in% installed.packages()[, "Package"]]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")

library(dplyr)
library(tidyr)
library(geosphere)
library(vegan)
library(cowplot)
library(ggplot2)

FST_FILE <- "data/weighted_fst.tsv"
COORDS   <- "data/coordinates.txt"
OUT_DIR  <- "ibd_plot"

###############################################################################

###############################################################################

## ---- figure size ------------------------------------------------------------
FIG_W <- 60       # panel width  in mm  (3 x 60 = 180 mm)
FIG_H <- 65       # panel height in mm
DPI   <- 600      # PNG resolution

PANEL_ASPECT <- 1.09

## ---- text sizes, in POINTS --------------------------------------------------
FONT_FAMILY  <- "sans"
SIZE_BASE    <- 7        # global fallback
SIZE_AXISTIT <- 7        # "Geographical Distance (km)" / F_ST
SIZE_AXISTXT <- 6        # numeric tick labels
SIZE_ANNOT   <- 6        # "Mantel's r = ..." (converted to mm with /.pt below)
SIZE_TAG     <- 8        # panel letter ("A") if used - see section 6

## ---- mark sizes -------------------------------------------------------------
PT_SIZE    <- 1.2        # point size (ggplot units ~ mm)
PT_STROKE  <- 0.25       # point outline thickness
PT_ALPHA   <- 0.7
PT_FILL    <- "#708090"  # slate grey fill
PT_OUTLINE <- "black"
LINE_FIT   <- 0.5        # regression line thickness (mm)
LINE_AXIS  <- 0.25       # panel border / tick thickness (mm)
TICK_LEN   <- 1.0        # tick length (pt)
N_BREAKS   <- 4          # tick labels per axis; 5-6 collide on a 40 mm axis
PLOT_MARGIN <- c(1, 1, 1, 1)   # t, r, b, l in mm

# ---- 1. Load pairwise Fst ----
# weighted_fst.tsv is UTF-8 encoded, tab-separated, with pop1/pop2/fst columns
# (population NAMES rather than numeric IDs like the original script expected).
# The header row happens to be space-separated instead of tab-separated, which
# confuses read.table()'s automatic header handling, so we drop it manually via
# readLines() instead of using header=TRUE/skip=1.
fst_lines <- readLines(FST_FILE, encoding = "UTF-8")
Encoding(fst_lines) <- "UTF-8"
fst <- read.table(text = fst_lines[-1], sep = "\t",
                  col.names = c("Population1", "Population2", "Pairwise_fst"),
                  stringsAsFactors = FALSE)

# ---- 2. Build symmetric pairwise matrix ----
pops <- sort(unique(c(fst$Population1, fst$Population2)))
n    <- length(pops)
cat("Populations in Fst results:", n, "\n")

fst_matrix <- matrix(0, nrow = n, ncol = n,
                     dimnames = list(pops, pops))

for (i in seq_len(nrow(fst))) {
  p1  <- fst$Population1[i]
  p2  <- fst$Population2[i]
  val <- fst$Pairwise_fst[i]
  fst_matrix[p1, p2] <- val
  fst_matrix[p2, p1] <- val
}

# ---- 3. Load coordinates and compute geographic distance matrix ----
# coordinates.txt is Latin-1 encoded (unlike weighted_fst.tsv, which is UTF-8),
# so its accented population names (e.g. "Jelenia_Góra", "Gößweinstein") must be
# converted to UTF-8 before matching, otherwise they won't line up with the Fst
# matrix names even though they refer to the same populations.
coord_lines <- readLines(COORDS, encoding = "latin1")
Encoding(coord_lines) <- "latin1"
coord_lines <- iconv(coord_lines, from = "latin1", to = "UTF-8")

coords <- read.table(text = coord_lines, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE) %>%
  filter(pop %in% pops) %>%
  arrange(match(pop, pops))

cat("Populations with coordinates:", nrow(coords), "\n")

# distm() expects (longitude, latitude) order -- note coordinates.txt has
# columns in "lat, lon" order, so they're selected explicitly here.
geo_dist <- distm(coords[, c("lon", "lat")], fun = distVincentyEllipsoid)
rownames(geo_dist) <- coords$pop
colnames(geo_dist) <- coords$pop

# Align Fst matrix to coordinate order
shared_pops  <- intersect(rownames(geo_dist), rownames(fst_matrix))
fst_matrix   <- fst_matrix[shared_pops, shared_pops]
geo_dist     <- geo_dist[shared_pops, shared_pops]

cat("Shared populations for Mantel test:", length(shared_pops), "\n")

write.csv(as.matrix(geo_dist),
          file = file.path(OUT_DIR, "geo_dist_populations.csv"),
          quote = FALSE, fileEncoding = "UTF-8")

# ---- 4. Mantel test ----
mantel_result <- mantel(fst_matrix, geo_dist, method = "pearson", permutations = 999)
print(mantel_result)
mantel_r <- round(mantel_result$statistic, 3)

# ---- 5. Prepare plot data (upper triangle) ----
upper     <- upper.tri(fst_matrix)
plot_data <- data.frame(
  geo_dist = geo_dist[upper] / 1000,   # metres -> km
  fst      = fst_matrix[upper]
)

write.csv(plot_data,
          file = file.path(OUT_DIR, "plot_data_ibd.csv"),
          quote = FALSE, row.names = FALSE)

# ---- 6. Plot ----

p_ibd <- ggplot(plot_data, aes(x = geo_dist, y = fst)) +
  geom_point(size = PT_SIZE, stroke = PT_STROKE, alpha = PT_ALPHA,
             shape = 21, colour = PT_OUTLINE, fill = PT_FILL) +
  geom_smooth(alpha = 0.7, formula = y ~ x, method = lm,
              se = TRUE, level = 0.95,
              color = "#9c9c9c", fill = "#d6d6d6",
              linewidth = LINE_FIT, fullrange = FALSE) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.6,
           label = paste0("Mantel's r = ", mantel_r),
           size = SIZE_ANNOT / .pt, family = FONT_FAMILY) +
  labs(x = "Geographical Distance (km)",
       y = expression(italic(F)[italic(ST)])) +
  ## panel letter for the multi-panel figure: uncomment, or let patchwork's
  ## plot_annotation(tag_levels = "A") do it for all three panels at once
  # labs(tag = "A") +
  scale_x_continuous(n.breaks = N_BREAKS) +
  scale_y_continuous(n.breaks = N_BREAKS) +
  theme_bw(base_size = SIZE_BASE, base_family = FONT_FAMILY) +
  theme(
    ## ---- panel shape --------------------------------------------------------
    aspect.ratio      = PANEL_ASPECT,   # NA = fill the column; see the header
    ## ---- panel / axes -------------------------------------------------------
    panel.border      = element_rect(colour = "black", linewidth = LINE_AXIS,
                                     fill = NA),
    axis.line         = element_blank(),
    axis.ticks        = element_line(colour = "black", linewidth = LINE_AXIS),
    axis.ticks.length = unit(TICK_LEN, "pt"),
    axis.title        = element_text(size = SIZE_AXISTIT, colour = "black"),
    axis.text         = element_text(size = SIZE_AXISTXT, colour = "black"),
    panel.background  = element_rect(fill = "white"),
    plot.background   = element_rect(fill = "white", colour = NA),
    panel.grid.major  = element_blank(),
    panel.grid.minor  = element_blank(),
    ## ---- outer frame --------------------------------------------------------
    plot.tag          = element_text(size = SIZE_TAG, face = "bold"),
    plot.margin       = unit(PLOT_MARGIN, "mm")
  )

## ---- 7. Save the single panel (units are mm = exact size on paper) ----
## Comment these two lines out when you source this script only to build
## `p_ibd` for the patchwork assembly.
ggsave(file.path(OUT_DIR, "IBD_mantel_plot_filtered.pdf"), plot = p_ibd,
       width = FIG_W, height = FIG_H, units = "mm", device = cairo_pdf)
ggsave(file.path(OUT_DIR, "IBD_mantel_plot_filtered.png"), plot = p_ibd,
       width = FIG_W, height = FIG_H, units = "mm", dpi = DPI, bg = "white")

