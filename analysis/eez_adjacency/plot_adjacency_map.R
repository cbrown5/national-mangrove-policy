## ============================================================================
## EEZ ADJACENCY — map of order-1 pairs, for visual checking.
##
## Each territory is drawn at an anchor point: the mangrove grid cell (1996)
## closest to the territory's mangrove centroid. Using a real cell rather than
## the centroid itself keeps archipelagos (IDN, PHL) from being anchored in
## open sea. Pairs are drawn as great-circle lines, split at the dateline.
##
## Line colour = mangrove_dist_km class (the screening variable), linetype
## flags pairs that rest on snapping or on a disputed/joint polygon.
##
## OUTPUT (analysis/eez_adjacency/)
##   adjacency_map_world.png   global view
##   adjacency_map.pdf         global view + regional zooms, labelled
##
## Run:  Rscript analysis/eez_adjacency/plot_adjacency_map.R
## ============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(rnaturalearth)
})

dir_out <- "analysis/eez_adjacency"

pairs <- read.csv(file.path(dir_out, "adjacency_pairs.csv"), stringsAsFactors = FALSE)
summ <- read.csv(file.path(dir_out, "adjacency_summary.csv"), stringsAsFactors = FALSE)

mang <- read.csv("data/dat3.csv", stringsAsFactors = FALSE)
mang <- mang[mang$year == 1996 & !is.na(mang$X) & !is.na(mang$Y), c("ISO_TER1", "X", "Y")]

## ============================================================================
## 1. Anchor point per territory.
##
## Centroid is taken on the sphere (mean of unit vectors) so territories that
## straddle the dateline (e.g. FJI) are not averaged to the wrong hemisphere.
## ============================================================================
to_xyz <- function(lon, lat) {
  p <- pi / 180
  cbind(cos(lat * p) * cos(lon * p), cos(lat * p) * sin(lon * p), sin(lat * p))
}

anchors <- do.call(rbind, lapply(split(mang, mang$ISO_TER1), function(d) {
  v <- to_xyz(d$X, d$Y)
  m <- colMeans(v)
  k <- which.max(v %*% m) # cell nearest the spherical centroid
  data.frame(iso = d$ISO_TER1[1], lon = d$X[k], lat = d$Y[k], n_cells = nrow(d))
}))

missing <- setdiff(summ$iso_ter1, anchors$iso)
if (length(missing)) {
  stop("No mangrove cells to anchor: ", paste(missing, collapse = ", "))
}
anchors <- merge(anchors, summ[, c("iso_ter1", "n_neighbours")],
  by.x = "iso", by.y = "iso_ter1"
)

## ============================================================================
## 2. Great-circle lines, split at the dateline.
## ============================================================================
sf_use_s2(TRUE)

pa <- anchors[match(pairs$iso_a, anchors$iso), c("lon", "lat")]
pb <- anchors[match(pairs$iso_b, anchors$iso), c("lon", "lat")]

lines <- st_sfc(lapply(seq_len(nrow(pairs)), function(k) {
  st_linestring(rbind(as.numeric(pa[k, ]), as.numeric(pb[k, ])))
}), crs = 4326)
## Densify on the sphere so the segments follow the great circle.
lines <- st_segmentize(lines, units::set_units(50, "km"))
lines <- st_wrap_dateline(lines, options = c("WRAPDATELINE=YES", "DATELINEOFFSET=180"))

pairs$dist_class <- cut(pairs$mangrove_dist_km,
  breaks = c(-Inf, 100, 500, Inf),
  labels = c("< 100 km", "100-500 km", "> 500 km")
)
pairs$flag <- ifelse(pairs$claim_dependent, "claim-dependent",
  ifelse(pairs$snapped_only, "snapped only (0 km border)", "touching")
)
pairs$flag <- factor(pairs$flag,
  levels = c("touching", "snapped only (0 km border)", "claim-dependent")
)
lines_sf <- st_sf(pairs, geometry = lines)

anchors_sf <- st_as_sf(anchors, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
anchors_sf$isolated <- anchors_sf$n_neighbours == 0

land <- ne_countries(scale = "medium", returnclass = "sf")

cat(sprintf(
  "%d territories, %d pairs (%d claim-dependent, %d snapped-only), %d isolated\n",
  nrow(anchors), nrow(pairs), sum(pairs$claim_dependent),
  sum(pairs$snapped_only & !pairs$claim_dependent), sum(anchors_sf$isolated)
))

## ============================================================================
## 3. Plot.
## ============================================================================
dist_cols <- c("< 100 km" = "#1b7837", "100-500 km" = "#e08214", "> 500 km" = "#c51b7d")
flag_lty <- c("touching" = "solid", "snapped only (0 km border)" = "22", "claim-dependent" = "dotted")

base_map <- function(xlim = NULL, ylim = NULL, labels = FALSE, title = NULL) {
  p <- ggplot() +
    geom_sf(data = land, fill = "grey88", colour = "grey70", linewidth = 0.15) +
    geom_sf(
      data = lines_sf, aes(colour = dist_class, linetype = flag),
      linewidth = 0.45, alpha = 0.85
    ) +
    geom_sf(
      data = anchors_sf, aes(shape = isolated),
      size = 1.3, fill = "white", colour = "black", stroke = 0.4
    ) +
    scale_colour_manual("Min mangrove\nseparation", values = dist_cols, drop = FALSE) +
    scale_linetype_manual("EEZ contact", values = flag_lty, drop = FALSE) +
    scale_shape_manual(NULL, values = c(`FALSE` = 21, `TRUE` = 4), labels = c("has neighbour", "no neighbour")) +
    theme_minimal(base_size = 9) +
    theme(
      panel.background = element_rect(fill = "aliceblue", colour = NA),
      panel.grid = element_line(colour = "white", linewidth = 0.2),
      legend.position = "right",
      axis.title = element_blank()
    ) +
    labs(title = title)
  if (labels) {
    in_box <- anchors
    if (!is.null(xlim)) in_box <- in_box[in_box$lon >= xlim[1] & in_box$lon <= xlim[2], ]
    if (!is.null(ylim)) in_box <- in_box[in_box$lat >= ylim[1] & in_box$lat <= ylim[2], ]
    p <- p + geom_text_repel(
      data = in_box, aes(lon, lat, label = iso),
      size = 2.3, min.segment.length = 0, max.overlaps = Inf,
      segment.colour = "grey40", segment.size = 0.2, seed = 1
    )
  }
  p + coord_sf(xlim = xlim, ylim = ylim, expand = FALSE)
}

world <- base_map(
  ylim = c(-45, 40), labels = TRUE,
  title = sprintf("EEZ adjacency: %d territories, %d order-1 pairs", nrow(anchors), nrow(pairs))
)
ggsave(file.path(dir_out, "adjacency_map_world.png"), world, width = 15, height = 5, dpi = 200, bg = "white")

regions <- list(
  "Caribbean & Central America" = list(x = c(-100, -55), y = c(5, 30)),
  "South America (Atlantic)"    = list(x = c(-60, -30), y = c(-30, 12)),
  "West & Central Africa"       = list(x = c(-20, 15), y = c(-12, 20)),
  "East Africa & Arabia"        = list(x = c(30, 65), y = c(-28, 30)),
  "South & Southeast Asia"      = list(x = c(65, 130), y = c(-12, 28)),
  "Melanesia & Australia"       = list(x = c(110, 180), y = c(-30, 5))
)

pdf(file.path(dir_out, "adjacency_map.pdf"), width = 14, height = 8)
print(world)
for (nm in names(regions)) {
  r <- regions[[nm]]
  print(base_map(xlim = r$x, ylim = r$y, labels = TRUE, title = nm))
}
invisible(dev.off())

cat("Wrote adjacency_map_world.png and adjacency_map.pdf\n")
