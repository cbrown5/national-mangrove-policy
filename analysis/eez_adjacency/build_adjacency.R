## ============================================================================
## EEZ ADJACENCY — build the neighbour graph for the 114 analysis territories
## from the Marine Regions "EEZ + land union" polygons (v3, 2020-03).
##
## WHY THIS EXISTS
## ---------------
## The leakage analysis needs to know which territories are actually NEXT TO
## each other. Defining "neighbour" from great-circle distance between mangrove
## centroids would treat two territories facing each other across a strait the
## same as two separated by open ocean, and makes "close" partly a synonym for
## "in Southeast Asia". This script constructs adjacency from geometry instead.
##
## WHAT ADJACENCY MEANS HERE
## -------------------------
## Two territories are neighbours if their EEZ-plus-land polygons touch, i.e.
## share a maritime or terrestrial boundary. EEZs tile the ocean out to 200 nm,
## so touching EEZs is the natural definition of "next to" for a coastal
## displacement process: cutting pressure, timber and charcoal trade, and
## fishing effort move across shared boundaries, not across open ocean.
##
## One refinement matters, and it is an option rather than a silent choice:
##
##   * `snap_km` (default 1 km) — polygons that should touch sometimes do not,
##     because the source arcs are not coincident to the metre. We treat "within
##     snap_km" as touching. snap_km = 0 gives strict topological touching; the
##     script reports both so the sensitivity is visible rather than buried.
##
## SOURCE-LAYER DECISIONS (all logged, none silent)
## ------------------------------------------------
##   * This is the RAW union layer, in which joint regimes and overlapping
##     claims are SEPARATE polygons that overlap the plain "Union EEZ and
##     country" polygons. That matters for adjacency: an overlapping-claim
##     polygon can bridge two territories that do not otherwise touch.
##     `claims` controls this and is reported both ways:
##       "include" (default) — a territory's claimed and jointly-managed water
##         is part of its operating space, so it counts toward adjacency.
##       "exclude" — only `POL_TYPE == "Union EEZ and country"` polygons.
##     The two adjacency sets are compared in the log, and the pairs that exist
##     ONLY because of a claim polygon are listed by name, so a reader can see
##     exactly which neighbours rest on a disputed polygon.
##   * 114 analysis territories are carried by 143 features; 23 territories are
##     split across several. Features are DISSOLVED by ISO_TER1 first, so each
##     territory is one geometry and each pair is counted once.
##   * Only `ISO_TER1` is matched. A territory appearing as the *second* or
##     *third* party to a joint regime (ISO_TER2/3) is not credited with that
##     polygon; that is deliberate, since TER1 is the layer's primary attribution.
##   * s2 spherical geometry is used throughout, so no projection choice
##     distorts adjacency or border length at global extent.
##
## MANGROVE PROXIMITY — WHY IT IS COMPUTED HERE
## --------------------------------------------
## EEZ adjacency on its own is too generous for a displacement process. EEZs
## tile the whole ocean, so Kiribati and French Polynesia "share a border" with
## their nearest mangroves 2,645 km apart, and China touches Pakistan across the
## whole north Indian Ocean. Sharing a maritime boundary is necessary for
## displacement, not sufficient — the mangroves themselves have to be close
## enough for cutting pressure to move between them.
##
## So each pair also carries `mangrove_dist_km`: the MINIMUM great-circle
## distance between any mangrove grid cell in territory A and any in territory
## B, from the 74,014 cell coordinates in dat3.csv at 1996 (the extent baseline,
## before any loss). Minimum, not centroid-to-centroid: a displacement process
## acts where the two mangrove areas come closest, not between their centres of
## mass. Downstream analyses should screen neighbours on this, and the leakage
## script does.
##
## WHAT THIS SCRIPT DOES *NOT* DO
## ------------------------------
## It does not distinguish a long shared land border from a brief maritime
## contact, beyond reporting `shared_border_km` per pair so a downstream
## analysis can weight by it. Grid-cell coordinates are cell centroids, so
## `mangrove_dist_km` is resolved only to the grid scale; it is a screening
## variable, not a precise separation.
##
## OUTPUT (analysis/eez_adjacency/)
## --------------------------------
##   adjacency_pairs.csv       unordered order-1 pairs + shared border km,
##                             mangrove-to-mangrove min distance, `snapped_only`,
##                             `claim_dependent`
##   adjacency_summary.csv     per territory: neighbour counts, names
##   adjacency_matrix.csv      114 x 114 0/1 matrix, row/col names = ISO_TER1
##   log_build_adjacency.txt   full run log
##
## Run:  Rscript analysis/eez_adjacency/build_adjacency.R
## ============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
})

eez_path <- "data/EEZ_land_union_v3_202003/EEZ_Land_v3_202030.shp"
ter_path <- "data/dat3_ter1.csv"
dir_out <- "analysis/eez_adjacency"
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

## Tolerance for "touching" — see header.
snap_km <- 1
## Treat overlapping claims / joint regimes as part of a territory's footprint.
claims <- "include"

log_con <- file(file.path(dir_out, "log_build_adjacency.txt"), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat("EEZ adjacency build — started", as.character(t0), "\n")
cat(sprintf("  snap_km = %.1f | claims = %s\n\n", snap_km, claims))

sf_use_s2(TRUE)

## ============================================================================
## 1. Load, check, restrict to the analysis territories.
## ============================================================================
cat("---- 1. Loading EEZ + land polygons ----\n")
e <- st_read(eez_path, quiet = TRUE)
cat(sprintf(
  "  %d features, %d fields, CRS %s\n",
  nrow(e), ncol(e) - 1L, st_crs(e)$input
))

n_invalid <- sum(!st_is_valid(e))
if (n_invalid > 0) {
  cat(sprintf("  repairing %d invalid geometries with st_make_valid()\n", n_invalid))
  e <- st_make_valid(e)
  still_bad <- sum(!st_is_valid(e))
  if (still_bad > 0) {
    stop("st_make_valid() left ", still_bad, " invalid geometries; inspect the source layer.")
  }
} else {
  cat("  all source geometries valid\n")
}

ters <- sort(unique(read.csv(ter_path, stringsAsFactors = FALSE)$ISO_TER1))
cat(sprintf("  %d analysis territories in dat3_ter1.csv\n", length(ters)))

sub_all <- e[!is.na(e$ISO_TER1) & e$ISO_TER1 %in% ters, ]
missing <- setdiff(ters, sub_all$ISO_TER1)
if (length(missing)) {
  stop(
    "No EEZ polygon for ", length(missing), " analysis territories: ",
    paste(missing, collapse = ", "),
    ". Adjacency cannot be built with territories absent — fix the crosswalk."
  )
}
cat(sprintf(
  "  %d features carry the %d analysis territories (all present)\n",
  nrow(sub_all), length(unique(sub_all$ISO_TER1))
))
cat(sprintf(
  "  POL_TYPE of matched features: %s\n",
  paste(sprintf("%s=%d", names(table(sub_all$POL_TYPE)), table(sub_all$POL_TYPE)),
    collapse = ", "
  )
))

## The claim/joint-regime polygons, listed by name. These are the features whose
## inclusion is a judgement call, so name them rather than counting them.
is_plain <- sub_all$POL_TYPE == "Union EEZ and country"
if (any(!is_plain)) {
  cat("  disputed / joint-regime features carried by analysis territories:\n")
  disp <- st_drop_geometry(sub_all)[!is_plain, c("ISO_TER1", "UNION", "POL_TYPE", "AREA_KM2")]
  disp <- disp[order(disp$ISO_TER1), ]
  for (k in seq_len(nrow(disp))) {
    cat(sprintf(
      "    %s  %-62s %7.0f km2\n",
      disp$ISO_TER1[k], substr(disp$UNION[k], 1, 62), disp$AREA_KM2[k]
    ))
  }
}

## Every territory must survive the "exclude claims" restriction, or the two
## adjacency sets are not comparable.
plain_ters <- unique(sub_all$ISO_TER1[is_plain])
only_claim <- setdiff(ters, plain_ters)
if (length(only_claim)) {
  cat(sprintf(
    "  NOTE: %d territories have ONLY disputed/joint polygons (%s);\n    they are dropped from the claims=\"exclude\" comparison only.\n",
    length(only_claim), paste(only_claim, collapse = ", ")
  ))
}

## ============================================================================
## 2. Dissolve to one geometry per territory.
##
## A territory split across several features would otherwise be counted as
## several neighbours of the same thing. Dissolving also unions a territory's
## claim polygons into its main EEZ, which is what `claims = "include"` means.
## ============================================================================
cat("\n---- 2. Dissolving to one geometry per territory ----\n")

dissolve <- function(x) {
  n_split <- sum(table(x$ISO_TER1) > 1)
  out <- x %>%
    group_by(ISO_TER1) %>%
    summarise(
      territory = first(TERRITORY1),
      area_km2 = sum(AREA_KM2),
      n_features = n(),
      .groups = "drop"
    ) %>%
    st_make_valid()
  out <- out[order(out$ISO_TER1), ]
  attr(out, "n_split") <- n_split
  out
}

g <- dissolve(sub_all)
cat(sprintf(
  "  claims=include : %d features -> %d territory geometries (%d were multi-feature)\n",
  nrow(sub_all), nrow(g), attr(g, "n_split")
))
stopifnot(identical(sort(g$ISO_TER1), ters))

g_excl <- dissolve(sub_all[is_plain, ])
cat(sprintf(
  "  claims=exclude : %d features -> %d territory geometries\n",
  sum(is_plain), nrow(g_excl)
))

## ============================================================================
## 3. Adjacency, at both tolerances and both claim treatments.
##
## Reported four ways so the two discretionary choices (snapping tolerance,
## disputed polygons) are visible as sensitivities rather than buried defaults.
## ============================================================================
cat("\n---- 3. Building adjacency ----\n")

## Returns a sparse neighbour list, self removed.
neighbours_of <- function(x, tol_km) {
  if (tol_km <= 0) {
    nb <- st_touches(x, sparse = TRUE)
  } else {
    nb <- st_is_within_distance(x, dist = units::set_units(tol_km, "km"), sparse = TRUE)
    nb <- lapply(seq_along(nb), function(i) setdiff(nb[[i]], i))
  }
  names(nb) <- x$ISO_TER1
  nb
}

## Unordered pair keys "ISO_A|ISO_B", A < B, for set comparison.
pair_keys <- function(nb) {
  iso <- names(nb)
  unlist(lapply(seq_along(nb), function(i) {
    j <- nb[[i]][nb[[i]] > i]
    if (!length(j)) return(character(0))
    paste(iso[i], iso[j], sep = "|")
  }))
}

nb_strict <- neighbours_of(g, 0)
nb_snap <- neighbours_of(g, snap_km)
k_strict <- pair_keys(nb_strict)
k_snap <- pair_keys(nb_snap)

cat(sprintf("  claims=include, strict st_touches : %d unordered pairs\n", length(k_strict)))
cat(sprintf(
  "  claims=include, within %.1f km           : %d unordered pairs (+%d from snapping)\n",
  snap_km, length(k_snap), length(setdiff(k_snap, k_strict))
))

nb_excl <- neighbours_of(g_excl, snap_km)
k_excl <- pair_keys(nb_excl)
cat(sprintf(
  "  claims=exclude, within %.1f km           : %d unordered pairs\n",
  snap_km, length(k_excl)
))

## Pairs that exist ONLY because a disputed / joint-regime polygon was included.
## Restrict the comparison to territories present in BOTH sets, otherwise a
## territory dropped by claims="exclude" looks like a claim-dependent pair.
both_ters <- intersect(g$ISO_TER1, g_excl$ISO_TER1)
in_both <- function(k) {
  p <- do.call(rbind, strsplit(k, "|", fixed = TRUE))
  if (is.null(p)) return(character(0))
  k[p[, 1] %in% both_ters & p[, 2] %in% both_ters]
}
claim_only <- setdiff(in_both(k_snap), in_both(k_excl))
cat(sprintf(
  "  pairs that exist ONLY via a disputed/joint polygon: %d%s\n",
  length(claim_only),
  if (length(claim_only)) {
    paste0("\n    ", paste(gsub("|", "-", claim_only, fixed = TRUE), collapse = ", "))
  } else ""
))

## The analysis adjacency: snapped, claims included.
nb <- if (claims == "include") nb_snap else nb_excl
g_use <- if (claims == "include") g else g_excl
iso <- g_use$ISO_TER1
n_ter <- length(iso)

isolated <- iso[lengths(nb) == 0]
cat(sprintf(
  "\n  ANALYSIS SET (snap=%.1f km, claims=%s): %d pairs\n",
  snap_km, claims, sum(lengths(nb)) / 2
))
cat(sprintf(
  "  territories with NO neighbour among the %d: %d\n    %s\n",
  n_ter, length(isolated), paste(isolated, collapse = " ")
))
cat(sprintf(
  "  neighbour count: median %.0f, range %d-%d\n",
  median(lengths(nb)), min(lengths(nb)), max(lengths(nb))
))

## ============================================================================
## 4. Pair table with shared border length.
##
## Border length is the length of the shared boundary arc. For snapped (non-
## touching) pairs the boundary intersection is empty, so the length is 0; those
## pairs are still real neighbours, and the 0 flags a near-miss in the source
## geometry rather than a mapped shared arc. Both facts are carried out
## (`shared_border_km`, `snapped_only`).
## ============================================================================
cat("\n---- 4. Shared border lengths ----\n")

pairs <- do.call(rbind, lapply(seq_len(n_ter), function(i) {
  j <- nb[[i]]
  j <- j[j > i] # each unordered pair once
  if (!length(j)) return(NULL)
  data.frame(iso_a = iso[i], iso_b = iso[j], i = i, j = j, stringsAsFactors = FALSE)
}))
cat(sprintf("  %d unordered pairs\n", nrow(pairs)))

strict_keys <- pair_keys(neighbours_of(g_use, 0))
pairs$key <- paste(pairs$iso_a, pairs$iso_b, sep = "|")
pairs$snapped_only <- !(pairs$key %in% strict_keys)
pairs$claim_dependent <- pairs$key %in% claim_only

pairs$shared_border_km <- 0
touching <- which(!pairs$snapped_only)
if (length(touching)) {
  pairs$shared_border_km[touching] <- vapply(touching, function(k) {
    inter <- suppressWarnings(st_intersection(
      st_boundary(st_geometry(g_use)[pairs$i[k]]),
      st_boundary(st_geometry(g_use)[pairs$j[k]])
    ))
    if (length(inter) == 0) return(0)
    as.numeric(sum(st_length(inter))) / 1000
  }, numeric(1))
}
cat(sprintf(
  "  shared border km: median %.0f, range %.1f-%.0f\n",
  median(pairs$shared_border_km), min(pairs$shared_border_km), max(pairs$shared_border_km)
))
cat(sprintf(
  "  %d pairs snapped-only (0 km) | %d pairs claim-dependent\n",
  sum(pairs$snapped_only), sum(pairs$claim_dependent)
))

## ============================================================================
## 5. Mangrove-to-mangrove minimum distance per pair.
##
## See header. EEZ adjacency is necessary but not sufficient for displacement;
## this is the variable that says whether the two territories' mangroves are
## actually near each other. Minimum over all cell pairs, great-circle, from the
## 1996 grid (the extent baseline, before any loss is realised).
## ============================================================================
cat("\n---- 5. Mangrove-to-mangrove distances ----\n")

mang <- read.csv("data/dat3.csv", stringsAsFactors = FALSE)
mang <- mang[mang$year == 1996, c("ISO_TER1", "X", "Y")]
mang <- mang[!is.na(mang$X) & !is.na(mang$Y), ]
cat(sprintf(
  "  %d mangrove grid cells at 1996 across %d territories\n",
  nrow(mang), length(unique(mang$ISO_TER1))
))

## Unit vectors on the sphere: the minimum great-circle distance is a monotone
## function of the maximum dot product, so the inner loop is one matrix product
## rather than a haversine over every cell pair.
to_xyz <- function(lon, lat) {
  p <- pi / 180
  cbind(cos(lat * p) * cos(lon * p), cos(lat * p) * sin(lon * p), sin(lat * p))
}
xyz <- split.data.frame(to_xyz(mang$X, mang$Y), mang$ISO_TER1)

min_gc_km <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NA_real_)
  ## Chunk the bigger side: the largest territory has ~13,000 cells, so the full
  ## cross-product can be large, but chunked it stays small and fast.
  best <- -1
  chunk <- 2000L
  for (s in seq(1L, nrow(a), by = chunk)) {
    ai <- a[s:min(s + chunk - 1L, nrow(a)), , drop = FALSE]
    best <- max(best, max(tcrossprod(ai, b)))
  }
  6371 * acos(pmin(1, pmax(-1, best)))
}

pairs$mangrove_dist_km <- vapply(seq_len(nrow(pairs)), function(k) {
  min_gc_km(xyz[[pairs$iso_a[k]]], xyz[[pairs$iso_b[k]]])
}, numeric(1))

cat("  min mangrove separation between EEZ neighbours (km):\n")
qq <- quantile(pairs$mangrove_dist_km, c(0, .25, .5, .75, .9, 1), na.rm = TRUE)
cat(sprintf(
  "    min %.0f | q25 %.0f | median %.0f | q75 %.0f | q90 %.0f | max %.0f\n",
  qq[1], qq[2], qq[3], qq[4], qq[5], qq[6]
))
cat(sprintf(
  "  EEZ neighbours whose mangroves are >500 km apart: %d of %d (%.0f%%)\n",
  sum(pairs$mangrove_dist_km > 500, na.rm = TRUE), nrow(pairs),
  100 * mean(pairs$mangrove_dist_km > 500, na.rm = TRUE)
))
cat("  most-separated 'neighbours' (why EEZ adjacency alone is not enough):\n")
far <- pairs[order(-pairs$mangrove_dist_km), c("iso_a", "iso_b", "shared_border_km", "mangrove_dist_km")]
for (k in seq_len(min(6, nrow(far)))) {
  cat(sprintf(
    "    %s-%s  border %5.0f km, mangroves %5.0f km apart\n",
    far$iso_a[k], far$iso_b[k], far$shared_border_km[k], far$mangrove_dist_km[k]
  ))
}

## ============================================================================
## 6. Adjacency matrix.
## ============================================================================
A <- matrix(0L, n_ter, n_ter, dimnames = list(iso, iso))
A[cbind(pairs$i, pairs$j)] <- 1L
A[cbind(pairs$j, pairs$i)] <- 1L

## ============================================================================
## 7. Outputs.
## ============================================================================
cat("\n---- 7. Writing outputs ----\n")

pairs_out <- pairs[
  order(pairs$iso_a, pairs$iso_b),
  c(
    "iso_a", "iso_b", "shared_border_km", "mangrove_dist_km",
    "snapped_only", "claim_dependent"
  )
]
write.csv(pairs_out, file.path(dir_out, "adjacency_pairs.csv"), row.names = FALSE)

summ <- data.frame(
  iso_ter1 = iso,
  territory = g_use$territory,
  eez_area_km2 = g_use$area_km2,
  n_features_dissolved = g_use$n_features,
  n_neighbours = as.integer(rowSums(A)),
  total_shared_border_km = vapply(iso, function(s) {
    sum(pairs$shared_border_km[pairs$iso_a == s | pairs$iso_b == s])
  }, numeric(1)),
  neighbours = vapply(iso, function(s) paste(iso[A[s, ] == 1L], collapse = " "), character(1)),
  stringsAsFactors = FALSE
)
write.csv(summ, file.path(dir_out, "adjacency_summary.csv"), row.names = FALSE)

Aout <- cbind(iso_ter1 = rownames(A), as.data.frame(A))
write.csv(Aout, file.path(dir_out, "adjacency_matrix.csv"), row.names = FALSE)

cat("  adjacency_pairs.csv   ", nrow(pairs_out), "rows\n")
cat("  adjacency_summary.csv ", nrow(summ), "rows\n")
cat("  adjacency_matrix.csv  ", n_ter, "x", n_ter, "\n")

## Sanity checks — a silent adjacency bug would be invisible downstream.
stopifnot(
  isSymmetric(A),
  all(diag(A) == 0L),
  sum(A) / 2 == nrow(pairs_out)
)
cat("\n  checks passed: matrix symmetric, zero diagonal, pair count consistent.\n")

## ============================================================================
## 8. Spot checks — adjacency is easy to get wrong and hard to notice.
## ============================================================================
cat("\n---- 8. Spot checks ----\n")
cat("Most-connected territories:\n")
print(head(
  summ[order(-summ$n_neighbours), c("iso_ter1", "territory", "n_neighbours", "neighbours")], 10
), row.names = FALSE)

## Known-true land borders. If any of these is missing the graph is wrong in a
## way that no summary statistic would reveal.
known <- list(
  c("BGD", "IND"), c("BGD", "MMR"), c("MYS", "THA"), c("MYS", "IDN"),
  c("BRA", "GUF"), c("MEX", "GTM"), c("SEN", "GMB"), c("VNM", "KHM"),
  c("MOZ", "TZA"), c("COL", "PAN"), c("IDN", "PNG"), c("AUS", "IDN")
)
cat("\nKnown-border check:\n")
ok <- TRUE
for (p in known) {
  present <- p[1] %in% iso && p[2] %in% iso && A[p[1], p[2]] == 1L
  if (!present) ok <- FALSE
  cat(sprintf("  %s-%s %s\n", p[1], p[2], if (present) "found" else "MISSING"))
}
if (!ok) {
  cat("\n  WARNING: at least one known border is missing from the graph.\n")
  cat("  Check the snapping tolerance and the dissolve step before using this.\n")
}

t1 <- Sys.time()
cat("\nFinished", as.character(t1), "(", round(difftime(t1, t0, units = "mins"), 2), "min )\n")
sink()
close(log_con)
