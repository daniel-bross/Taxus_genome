
###############################################################################
## Requires: ggplot2, maps, sf
##   install.packages(c("ggplot2", "maps", "sf"))
##
## DATA CITATION - the Taxus shapefiles are CC-BY 4.0 and MUST be cited:
##   Caudullo, G., Welk, E., San-Miguel-Ayanz, J. (2017). Chorological maps for
##   the main European woody species. Data in Brief 12, 662-666.
##   https://doi.org/10.1016/j.dib.2017.05.007
###############################################################################

library(ggplot2)
library(maps)
library(sf)

## =============================================================================
## 1. INPUT / OUTPUT  
## =============================================================================
infile   <- "data/fig2_sample_info.tsv"
outstem  <- "Fig2_map"

col_lon   <- "lon"        # longitude column (x)
col_lat   <- "lat"        # latitude  column (y)
col_group <- "Origin"     # column mapped to COLOUR (capital O in the sheet)
col_site  <- "collection_site"   # named sampling site - used by SPLIT_BY_SITE

## Taxus baccata distribution shapefiles ---------------------------------------
TAXUS_DIR <- "data/Taxus_baccata_shp"
## "plg_clip" is the natural-range polygon already clipped to the coastline, so
## it does not bleed into the sea. Use "Taxus_baccata_plg.shp" for unclipped.
TAXUS_PLG <- "Taxus_baccata_plg_clip.shp"
## The "pnt" layer (isolated occurrence records, drawn as small crosses) is
## switched off - set it back to "Taxus_baccata_pnt.shp" to show them again.
TAXUS_PNT <- NULL
## Synanthropic (planted / introduced) occurrences outside the natural range.
## Not wanted in a figure about natural populations. NULL = omit.
TAXUS_SYN <- NULL         # e.g. "Taxus_baccata_syn_plg_clip.shp"

## =============================================================================
## 2. MAP EXTENT AND CLUSTERING
## =============================================================================
## Map window in degrees. Samples span lon 9.9-18.1, lat 47.7-54.5.
MAP_XLIM <- c(4, 20)        # longitude min, max
MAP_YLIM <- c(45.5, 56.5)   # latitude  min, max

MAP_ASPECT <- diff(MAP_YLIM) /
              (diff(MAP_XLIM) * cos(mean(MAP_YLIM) * pi / 180))

## Merge radius: individuals whose chain of neighbours is closer than this
## (single linkage, km) collapse into ONE point at their mean coordinate.
##
## Why 15 km. The distances in this data leave a wide, safe window:
##   - individuals within one population are 0.0-0.3 km apart (most sites have
##     identical coordinates), so anything above ~0.5 km merges each site
##   - Jelenia_Góra and Wierzchlas are 6.3 km apart, so the distance rule
##     alone would merge them - SPLIT_BY_SITE below is what keeps them apart
##   - the next closest pair, Lutter and Eddigehausen, is 29.6 km apart and
##     must stay separate
## Any value from about 7 to 29 km does this; 15 km sits in the middle with
## roughly 2x margin on both sides. Raise above 29 km and you start losing the
## German populations.
##
## Do NOT lower CLUSTER_KM to separate the Polish pair: the samples with no
## site name ("Unknown") are scattered along the coast and are chained together
## by exactly this 15 km radius (one group spans ~15 km), so anything below 15
## also breaks those groups up. Use SPLIT_BY_SITE instead.
CLUSTER_KM <- 15

## Never merge two DIFFERENT named sites, however close they are. The site name
## is simply added to the grouping key, so a cluster holding two sites becomes
## one point per site, each at its own mean coordinate and sized by its own n.
##
## What this changes in this data set: nothing except Poland. Jelenia_Góra and
## Wierzchlas (6 + 6 trees) stop being one n = 12 circle and become two n = 6
## circles. They still sit on top of each other - 6.3 km is ~0.2 mm at this
## extent - so expect two concentric, smaller circles rather than two circles
## side by side. Every other cluster already holds a single site (the five
## German sites, and the "Unknown" groups, which all share the site name
## "Unknown"), so their merging is untouched.
##
## FALSE = old behaviour, distance only, one merged Polish point.
SPLIT_BY_SITE <- TRUE

## =============================================================================
## 3. FIGURE SIZE  -- keep identical to the other panels
## =============================================================================

FIG_W <- 60       # width  in mm  (3 x 60 = 180 mm)
FIG_H <- 65       # height in mm
DPI   <- 600      # PNG resolution

## =============================================================================
## 4. TEXT SIZES  -- all in POINTS
## =============================================================================
## Identical to 01 and 02. Dropped by ~1 pt from the old 105 mm layout: type is
## physically the same size whatever the panel width, so at 60 mm it takes up
## proportionally more room.
FONT_FAMILY   <- "sans"
SIZE_BASE     <- 7
SIZE_AXISTIT  <- 7        # "Longitude" / "Latitude"
SIZE_AXISTXT  <- 6        # degree tick labels
SIZE_LEGTIT   <- 6.5      # size-legend heading
SIZE_LEGTXT   <- 6        # size-legend entries
SIZE_TAG      <- 8        # panel letter ("C") if used - see section 8

## =============================================================================
## 5. MARK SIZES
## =============================================================================
PT_MAX     <- 3.2         # size of the LARGEST point (ggplot size units ~ mm).
                          #   The biggest merged group here is n = 12.
                          #   Down from 5.0: points do not shrink with the
                          #   panel, and a 5 mm circle covers half of Poland
                          #   once the map is only ~42 mm wide
PT_BREAKS  <- c(1, 5, 10) # counts that get a key in the size legend.
                          #   c(1, 10) if the 3-key legend feels crowded
PT_SHAPE   <- 21          # 21 = filled circle (keep in 21-25 for fill/outline)
PT_ALPHA   <- 0.75        # transparency - lower it to read overlaps better,
                          #   raise it for punchier single points
PT_STROKE  <- 0.25        # point outline thickness
PT_OUTLINE <- "grey25"    # point outline colour. A thin dark ring keeps the
                          #   pale gold points readable over the green range
LINE_AXIS  <- 0.25        # panel border / tick thickness (mm)
LINE_BORDER <- 0.15       # country border thickness on the map (mm)
TAXUS_LINE <- 0.1         # outline thickness of the Taxus range polygons (mm)
TICK_LEN   <- 1.0         # tick length (pt)
LEG_KEY    <- 2.6         # legend key size (mm)
PLOT_MARGIN <- c(1, 1, 1, 1)   # t, r, b, l in mm - set to 0 when assembling

## Graticule ticks. Left to itself the default picks too many degree labels
## for a 42 mm-wide map and they overlap; these are passed to coord_sf().
BREAKS_LON <- seq(5, 20, 5)     # 5, 10, 15, 20 deg E
BREAKS_LAT <- seq(46, 56, 4)    # 46, 50, 54 deg N

## Size-legend placement. The legend sits INSIDE the panel, in the top-left
## corner - open sea in this window, and no sample is west of lon 9.9. Keeping
## it inside is not just tidier: a legend outside would eat ~12 mm out of the
## column and shrink this panel relative to the other two.
## 02.PCA_plot.R uses the same three settings, in its own empty corner.
LEG_INSIDE      <- TRUE            # FALSE = legend outside, on the right
LEG_INSIDE_POS  <- c(0.02, 0.98)   # x, y as fractions of the panel
LEG_INSIDE_JUST <- c(0, 1)         # which corner of the legend sits at POS
                                   #   c(0,1) = top-left, c(1,1) = top-right
LEG_INSIDE_BG   <- 0.7             # opacity of the white box behind it; 0 = none

## =============================================================================
## 6. COLOURS
## =============================================================================
## Paul Tol's "high contrast" qualitative scheme: colour-blind safe, stays
## distinguishable in greyscale print, and none of the three fights the green
## range layer underneath. Poland gets the most salient colour.
PAL_ORIGIN <- c("Germany" = "#004488",   # deep blue
                "Poland"  = "#BB5566",   # muted red
                "Unknown" = "#DDAA33")   # ochre / gold


## Which raw value(s) in the Origin column mean "not known". The sheet already
## says "Unknown"; "other" is kept here so older copies of the file still work.
ORIGIN_UNKNOWN_FROM <- c("other", "Unknown")

## Draw order - later groups sit on top. Poland last so it is never buried.
ORIGIN_ORDER <- c("Unknown", "Germany", "Poland")

## Taxus distribution layer ----------------------------------------------------
TAXUS_FILL   <- "#9CBF9C"  
TAXUS_BORDER <- NA         
TAXUS_ALPHA  <- 0.45       

## Map background --------------------------------------------------------------
COL_LAND   <- "grey88"   
COL_BORDER <- "grey55"    
                          
COL_SEA    <- "white"    
COL_GRID   <- NA          

## Legend heading and axis labels ----------------------------------------------
## Short forms: "Longitude (°E)" is wider than the 42 mm axis it sits under.
## Set both to NULL to drop the axis titles altogether - a map rarely needs
## them, and that frees another ~4 mm of panel.
LEG_TITLE_SIZE <- "Samples"
LAB_X <- "Longitude (°E)"
LAB_Y <- "Latitude (°N)"

## =============================================================================
## 7. READ SAMPLES, DROP MISSING COORDINATES, CLUSTER
## =============================================================================
## ENCODING: the current fig2_sample_info.tsv is plain ASCII, so UTF-8 reads it
## correctly. Earlier copies were ISO-8859-1 - if you restore the accented site
## names, export as UTF-8 and this line keeps working.
d <- read.delim(infile, sep = "\t", header = TRUE,
                stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(nrow(d) > 0, col_group %in% names(d))
if (SPLIT_BY_SITE) stopifnot(col_site %in% names(d))

ok <- !is.na(d[[col_lat]]) & !is.na(d[[col_lon]])
message("Dropping ", sum(!ok), " sample(s) without coordinates; ",
        sum(ok), " plotted.")
d <- d[ok, ]

d[[col_group]][d[[col_group]] %in% ORIGIN_UNKNOWN_FROM] <- "Unknown"
d[[col_group]] <- factor(d[[col_group]], levels = ORIGIN_ORDER)
stopifnot(!anyNA(d[[col_group]]))

## --- single-linkage clustering on an equirectangular projection about the ----
## --- mean latitude; distances in km are accurate enough at this extent -------
if (CLUSTER_KM > 0 && nrow(d) > 1) {
  lat0 <- mean(d[[col_lat]])
  xy   <- cbind(x = d[[col_lon]] * 111.320 * cos(lat0 * pi / 180),
                y = d[[col_lat]] * 110.574)
  clust <- cutree(hclust(dist(xy), method = "single"), h = CLUSTER_KM)
} else {
  clust <- seq_len(nrow(d))
}
d$.cluster <- clust

## --- collapse to one point per cluster ---------------------------------------
## Origin is part of the grouping key so a cluster that ever mixed origins
## would split into one point per origin rather than take an arbitrary colour.
## With this data no cluster mixes them, so it is one point per location.
## SPLIT_BY_SITE adds the site name to that same key - see section 2.
keys  <- c(".cluster", col_group)
if (SPLIT_BY_SITE) keys <- c(keys, col_site)
pts   <- aggregate(d[, c(col_lon, col_lat)], by = d[keys], FUN = mean)
pts$n <- aggregate(d[[col_lat]], by = d[keys], FUN = length)$x

message("Merged ", nrow(d), " individual(s) into ", nrow(pts),
        " point(s) at a ", CLUSTER_KM, " km radius",
        if (SPLIT_BY_SITE) ", keeping named sites separate" else "", ".")
print(table(pts[[col_group]]))

## draw big points first so small ones are never hidden underneath, then let
## the Origin order decide what sits on top
pts <- pts[order(pts[[col_group]], -pts$n), ]

## =============================================================================
## 8. THE PLOT
## =============================================================================
## Base map. `maps::map_data` needs no extra data package; only polygons
## reaching into the window are kept, which keeps the PDF small.
world  <- map_data("world")
pad    <- 5   # degrees of slack so shapes crossing the edge stay complete
in_win <- world$long > MAP_XLIM[1] - pad & world$long < MAP_XLIM[2] + pad &
          world$lat  > MAP_YLIM[1] - pad & world$lat  < MAP_YLIM[2] + pad
world  <- world[world$group %in% unique(world$group[in_win]), ]

## Taxus layers. The shapefiles are WGS84 lon/lat, the same coordinates as the
## sample sheet, so nothing needs reprojecting. Cropping to the window keeps
## the vector PDF small - the full range covers lon -10..55, lat 33..63.
win <- c(xmin = MAP_XLIM[1], xmax = MAP_XLIM[2],
         ymin = MAP_YLIM[1], ymax = MAP_YLIM[2])
read_taxus <- function(fname) {
  if (is.null(fname)) return(NULL)
  path <- file.path(TAXUS_DIR, fname)
  if (!file.exists(path)) {
    warning("Taxus layer not found, skipped: ", path, call. = FALSE)
    return(NULL)
  }
  g <- sf::st_read(path, quiet = TRUE)
  g <- sf::st_zm(g, drop = TRUE)                     # drop any Z/M dimension
  suppressWarnings(sf::st_crop(sf::st_make_valid(g), win))
}
tx_plg <- read_taxus(TAXUS_PLG)
tx_pnt <- read_taxus(TAXUS_PNT)
tx_syn <- read_taxus(TAXUS_SYN)
message("Taxus layers in window: ",
        paste(c(if (!is.null(tx_plg)) paste0("range polygons=", nrow(tx_plg)),
                if (!is.null(tx_pnt)) paste0("isolated points=", nrow(tx_pnt)),
                if (!is.null(tx_syn)) paste0("synanthropic=", nrow(tx_syn))),
              collapse = ", "))

## LAYER ORDER matters here. The land is drawn as a FILL ONLY, then the Taxus
## range on top of it, then the country borders are drawn AGAIN as unfilled
## outlines over the green. That is what keeps the borders visible - drawing
## land+borders in one go and covering them with the range layer is what made
## them hard to see, and no amount of alpha fully fixes that.
p_map <- ggplot() +
  geom_polygon(data = world, aes(long, lat, group = group),
               fill = COL_LAND, colour = NA)

if (!is.null(tx_plg) && nrow(tx_plg))
  p_map <- p_map + geom_sf(data = tx_plg, fill = TAXUS_FILL, colour = TAXUS_BORDER,
                   linewidth = TAXUS_LINE, alpha = TAXUS_ALPHA)
if (!is.null(tx_syn) && nrow(tx_syn))
  p_map <- p_map + geom_sf(data = tx_syn, fill = TAXUS_FILL, colour = TAXUS_BORDER,
                   linewidth = TAXUS_LINE, alpha = TAXUS_ALPHA * 0.6)
if (!is.null(tx_pnt) && nrow(tx_pnt))
  p_map <- p_map + geom_sf(data = tx_pnt, colour = "#5E8A5E", shape = 3,
                   size = 0.7, stroke = 0.25)

p_map <- p_map +
  ## country borders redrawn on top of the range layer
  geom_polygon(data = world, aes(long, lat, group = group),
               fill = NA, colour = COL_BORDER, linewidth = LINE_BORDER) +
  geom_point(data = pts,
             aes(x = .data[[col_lon]], y = .data[[col_lat]],
                 size = n, fill = .data[[col_group]]),
             shape = PT_SHAPE, alpha = PT_ALPHA,
             colour = PT_OUTLINE, stroke = PT_STROKE) +
  scale_fill_manual(values = PAL_ORIGIN) +
  ## scale_size_area keeps the point AREA proportional to n
  scale_size_area(name = LEG_TITLE_SIZE, max_size = PT_MAX,
                  breaks = PT_BREAKS) +
  ## no colour legend, as requested - describe the colours in the caption.
  ## The size legend stays, otherwise the circles cannot be read.
  guides(fill = "none",
         size = guide_legend(override.aes = list(
           shape = PT_SHAPE, fill = "grey60", colour = PT_OUTLINE, alpha = 1))) +
  labs(x = LAB_X, y = LAB_Y) +
  ## panel letter for the multi-panel figure: uncomment, or let patchwork's
  ## plot_annotation(tag_levels = "A") letter all three panels at once
  # labs(tag = "C") +
  ## the scales set the graticule / tick positions used by coord_sf
  scale_x_continuous(breaks = BREAKS_LON) +
  scale_y_continuous(breaks = BREAKS_LAT) +
  ## coord_sf is needed because of the geom_sf layers. crs = default_crs =
  ## 4326 means the plain lon/lat layers (land, points) line up with the
  ## shapefiles untouched, and the aspect ratio is latitude-corrected.
  coord_sf(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE,
           crs = sf::st_crs(4326), default_crs = sf::st_crs(4326)) +
  theme_bw(base_size = SIZE_BASE, base_family = FONT_FAMILY) +
  theme(
    ## ---- map panel ----------------------------------------------------------
    panel.background = element_rect(fill = COL_SEA, colour = NA),
    panel.border     = element_rect(colour = "black", linewidth = LINE_AXIS,
                                    fill = NA),
    panel.grid.major = if (is.na(COL_GRID)) element_blank() else
                       element_line(colour = COL_GRID, linewidth = 0.2),
    panel.grid.minor = element_blank(),
    ## ---- axes ---------------------------------------------------------------
    axis.ticks        = element_line(colour = "black", linewidth = LINE_AXIS),
    axis.ticks.length = unit(TICK_LEN, "pt"),
    axis.title        = element_text(size = SIZE_AXISTIT, colour = "black"),
    axis.text         = element_text(size = SIZE_AXISTXT, colour = "black"),
    ## ---- legend -------------------------------------------------------------
    ## legend.position is NOT set here - it comes from `leg_theme` below, which
    ## handles the inside/outside choice made in section 5
    legend.title      = element_text(size = SIZE_LEGTIT, colour = "black"),
    legend.text       = element_text(size = SIZE_LEGTXT, colour = "black"),
    legend.key.size   = unit(LEG_KEY, "mm"),
    legend.margin     = margin(1, 1, 1, 1),
    legend.key        = element_blank(),
    ## ---- outer frame --------------------------------------------------------
    plot.tag          = element_text(size = SIZE_TAG, face = "bold"),
    plot.margin       = unit(PLOT_MARGIN, "mm")
  )

## ggplot2 3.5.0 renamed the inside-legend arguments; this works either way.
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
          ## a faint white box so the keys stay readable over land / range
          legend.background = if (LEG_INSIDE_BG > 0)
            element_rect(fill = alpha("white", LEG_INSIDE_BG), colour = NA)
          else element_blank())
}
p_map <- p_map + leg_theme


## =============================================================================
## 9. SAVE
## =============================================================================
## Comment these out when you source this script only to build `p_map` for the
## patchwork assembly.
ggsave(paste0(outstem, ".pdf"), p_map, width = FIG_W, height = FIG_H,
       units = "mm", device = cairo_pdf)
ggsave(paste0(outstem, ".png"), p_map, width = FIG_W, height = FIG_H,
       units = "mm", dpi = DPI, bg = "white")

