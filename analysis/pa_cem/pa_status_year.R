## ============================================================================
## HOW MANY PROTECTED AREAS HAVE A RECORDED YEAR OF IMPLEMENTATION?
##
## Main-text number: "Year of PA implementation was only recorded for XX% of
## protected areas". The PA analysis treats `PA` as time-constant because
## dat3.csv has no implementation year (SPEC-AIM2.md). This script checks
## how much of that is missing at source: WDPA's STATUS_YR (year of enactment),
## from the typology x WDPA intersection that dat3's `Type_MRG_PA` IDs were
## built from.
##
## Unit is the WDPA protected area (WDPAID), restricted to PAs that appear in
## the analysis data. A PA counts as recorded if STATUS_YR is non-missing and
## non-zero on any of its polygons (WDPA codes "not reported" as 0; in this
## extract it comes through as NA).
##
## Run:  Rscript analysis/pa_cem/pa_status_year.R
## Out:  log_pa_status_year.txt in this directory
## ============================================================================

suppressPackageStartupMessages({
    library(sf)
    library(dplyr)
})

dir_out <- "analysis/pa_cem"
wdpa_path <- "../mangrove-drivers-data/Shared/Data/WDPA-typology/WDPA/typology_wdpa.gpkg"
dat_path <- "data/dat3.csv"

log_con <- file(file.path(dir_out, "log_pa_status_year.txt"), open = "wt")
sink(log_con, split = TRUE)

## Attributes only; the geometry is ~1 GB and not needed.
w <- st_read(
    wdpa_path,
    query = "SELECT Type_MRG_PA, WDPAID, STATUS_YR FROM typology_wdpa",
    quiet = TRUE
) |>
    st_drop_geometry()

d <- read.csv(dat_path, stringsAsFactors = FALSE)
pa_polys <- unique(d$Type_MRG_PA[d$PA == 1])
cat(sprintf(
    "PA polygons in dat3: %d | matched in WDPA extract: %d\n",
    length(pa_polys),
    sum(pa_polys %in% w$Type_MRG_PA)
))

pa <- w |>
    filter(Type_MRG_PA %in% pa_polys) |>
    mutate(yr = ifelse(is.na(STATUS_YR) | STATUS_YR == 0, NA, STATUS_YR)) |>
    group_by(WDPAID) |>
    summarise(
        yr = if (all(is.na(yr))) NA_real_ else max(yr, na.rm = TRUE),
        .groups = "drop"
    )

n_rec <- sum(!is.na(pa$yr))
cat(sprintf(
    "\nProtected areas (WDPAID): %d | year recorded: %d (%.0f%%)\n",
    nrow(pa),
    n_rec,
    100 * n_rec / nrow(pa)
))

## The supporting clause: some PAs were designated during the study period, so
## early epochs include loss from before designation.
in_period <- sum(pa$yr >= 1996, na.rm = TRUE)
cat(sprintf(
    "Of those recorded, designated 1996 or later: %d (%.0f%%)\n",
    in_period,
    100 * in_period / n_rec
))
cat("\nDesignation year, recorded PAs:\n")
print(table(cut(
    pa$yr,
    c(-Inf, 1995, 2000, 2005, 2010, 2015, 2020, Inf),
    labels = c("<1996", "1996-2000", "2001-2005", "2006-2010", "2011-2015", "2016-2020", ">2020")
)))

sink()
close(log_con)
