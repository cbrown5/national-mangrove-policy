## Figure S7 — number of protected areas in each national policy group, by epoch.
##
## Counts distinct PAs (WDPA id, field 4 of Type_MRG_PA) in the PA analysis
## sample, split by whether the PA's territory had each policy in that epoch.
## The sample is rebuilt with the same filters as
## analysis/pa_cem/analysis.R (epochs 2001-2016, outcome
## defined, polygon-scale lagged loss available, no missing covariates). These
## are PAs available to CEM; the matched counts are slightly lower (2,695-2,752
## of 2,871 per epoch, see that workflow's log) and are not saved per policy.
##
## Run:  Rscript analysis/manuscript_fig_s7_pa_counts.R
## Out:  figures/figS7_pa_treated_counts.png

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

## Shared manuscript theme, copied from analysis/manuscript_figures.R so this
## script runs standalone.
theme_ms <- function(base = 9) {
    theme_classic(base_size = base) +
        theme(
            strip.background = element_blank(),
            strip.text = element_text(face = "bold", size = base, hjust = 0),
            axis.text = element_text(colour = "black"),
            plot.title = element_text(face = "bold", size = base + 1),
            plot.tag = element_text(face = "bold", size = base + 2),
            legend.key.size = unit(0.8, "lines")
        )
}

## Same blue/orange policy contrast as the PA-by-epoch figure (fig3_pa_by_epoch.png).
COL_NOPOL <- "#0072B2"
COL_POL <- "#D55E00"

## Panel letters go in the strip text, as in figs 1 and 2.
POLICIES <- c(
    cutting_restrict2 = "A  Cutting restriction",
    national_policy = "B  Mangrove-specific policy",
    coord2 = "C  Coordination mechanism"
)

## ---- PA analysis sample (filters copied from the PA workflow) ----
epochs <- c(2001, 2006, 2011, 2016)
covars <- c(
    "log10_citydist",
    "log10Area_1996_km2",
    "Class.x",
    "GDPPC_PPP_CI",
    "Relative_extent",
    "clumpy",
    "cutting_restrict2",
    "cutting_medium_high"
)

d <- read.csv("data/dat3.csv", stringsAsFactors = FALSE)

## Polygon-scale lagged loss, pooled over pixels, as in the workflow. Only its
## availability matters here: it decides which rows enter the sample.
poly_lag <- d |>
    group_by(Type_MRG_PA, year) |>
    summarise(px = sum(npixels_loss + npixels_stable), .groups = "drop") |>
    arrange(Type_MRG_PA, year) |>
    group_by(Type_MRG_PA) |>
    mutate(lag_ok = lag(px) > 0) |>
    ungroup() |>
    select(Type_MRG_PA, year, lag_ok)

pa <- d |>
    left_join(poly_lag, by = c("Type_MRG_PA", "year")) |>
    filter(
        year %in% epochs,
        (npixels_loss + npixels_stable) > 0,
        lag_ok %in% TRUE,
        PA == 1
    ) |>
    filter(if_all(all_of(covars), ~ !is.na(.))) |>
    mutate(
        PA_ID = vapply(
            strsplit(Type_MRG_PA, "_", fixed = TRUE),
            `[`,
            character(1),
            4L
        )
    )

## 27 WDPA ids span two territories (mostly border PAs, e.g. MEX/BLZ, NIC/HND),
## so their policy status can differ between their parts. Each PA is counted
## once, under the territory holding most of its mangrove pixels.
main_ter <- pa |>
    group_by(PA_ID, ISO_TER1) |>
    summarise(px = sum(npixels), .groups = "drop") |>
    group_by(PA_ID) |>
    slice_max(px, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(PA_ID, ISO_TER1)
pa <- semi_join(pa, main_ter, by = c("PA_ID", "ISO_TER1"))

## ---- counts: distinct PAs per epoch x policy status ----
counts <- pa |>
    select(PA_ID, year, all_of(names(POLICIES))) |>
    pivot_longer(
        all_of(names(POLICIES)),
        names_to = "policy",
        values_to = "status"
    ) |>
    filter(!is.na(status)) |>
    distinct(PA_ID, year, policy, status) |>
    count(policy, year, status, name = "n_pa") |>
    mutate(
        policy = factor(POLICIES[policy], levels = POLICIES),
        status = factor(
            ifelse(status == 1, "With policy", "No policy"),
            levels = c("No policy", "With policy")
        ),
        year = factor(year)
    )

## With one territory per PA, each PA lands in exactly one status group per
## policy and epoch.
dup <- pa |>
    select(PA_ID, year, all_of(names(POLICIES))) |>
    pivot_longer(all_of(names(POLICIES)), names_to = "policy") |>
    distinct() |>
    count(PA_ID, year, policy) |>
    filter(n > 1)
if (nrow(dup) > 0) {
    warning(nrow(dup), " PA x epoch x policy combinations fall in both groups")
}

print(as.data.frame(counts))

## ---- plot ----
DODGE <- position_dodge(width = 0.75)

fs7 <- ggplot(counts, aes(x = year, y = n_pa, fill = status)) +
    geom_col(width = 0.7, position = DODGE) +
    geom_text(
        aes(label = n_pa),
        position = DODGE,
        vjust = -0.35,
        size = 2.0
    ) +
    facet_wrap(~policy, nrow = 1) +
    scale_fill_manual(
        values = c("No policy" = COL_NOPOL, "With policy" = COL_POL),
        name = NULL
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = "Epoch (start year)", y = "Protected areas") +
    theme_ms() +
    theme(legend.position = "top", legend.margin = margin(0, 0, 0, 0))

out <- file.path(FIGDIR, "figS7_pa_treated_counts.png")
ggsave(out, fs7, width = 180, height = 70, units = "mm", dpi = 400)
message("Wrote ", out)
