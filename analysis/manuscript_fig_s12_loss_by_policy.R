## Figure S12 — global average rate of mangrove loss by epoch, by policy and
## protected-area status
##
## DESCRIPTIVE ONLY: these are raw averages across grid cells (geomorphic units)
## BEFORE any matching or weighting, so they show trends in the data, not causal
## effects of the policies. The causal estimates are Fig 2.
##
## Loss rate is the outcome used in every analysis (analysis/att/analysis.R):
## loss_prop = npixels_loss / (npixels_loss + npixels_stable), the proportion of
## a cell's mangrove lost in the 5-year epoch, shown here as a percentage. The
## policy columns (cutting_restrict2, cutting_medium_high, national_policy,
## coord2) are read straight from data/dat3.csv, as the ATT analysis does. Panel E
## splits cells by protected-area status (PA, grid-level and time-constant), the
## treatment in analysis/pa_cem/analysis.R.
##
## Filters: rows with a zero outcome denominator are dropped, as in the ATT
## analysis. All five epochs (1996-2016) are kept, including 1996 (dropped from
## the ATT only because it has no prior epoch to lag) and coord2 in 2001 (dropped
## from the ATT only because balance was not achievable); neither reason applies
## to a raw average.
##
## Each line is a GAM of loss rate on epoch start year with three knots,
## geom_smooth(method = "gam", formula = y ~ s(x, k = 3)), fitted across grid
## cells; shading is geom_smooth's default 95% confidence band. Coloured lines
## split cells by the territory's policy status in that epoch (or, in panel E,
## the cell's protected-area status); the grey dashed
## line is all cells together. Grid cells themselves are not plotted.
##
## Run:  Rscript analysis/manuscript_fig_s12_loss_by_policy.R
## Out:  figures/figS12_loss_by_policy.png

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(patchwork)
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

## Policies, panel order and panel titles as in Figs 1 and 2
## (analysis/manuscript_figures.R).
POLICIES <- c(
    "cutting_restrict2",
    "cutting_medium_high",
    "national_policy",
    "coord2",
    "PA"
)
POL_TITLE <- c(
    cutting_restrict2 = "A  Any cutting restriction",
    cutting_medium_high = "B  Strict cutting restriction",
    national_policy = "C  Mangrove-specific policy",
    coord2 = "D  Coordination mechanism",
    PA = "E  Protected area"
)

## Policy-status colours from the Fig 1 map. Labels cover panel E's PA status too.
STATUS_COLS <- c("Policy or PA present" = "#1b7837", "Absent" = "#f4a582")
COL_GLOBAL <- "grey40"

## ---------------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------------
d <- read.csv(file.path("data", "dat3.csv"), stringsAsFactors = FALSE)
d <- d[, c("Type_MRG_PA_Grid", "year", "npixels_loss", "npixels_stable", POLICIES)]
d <- d[(d$npixels_loss + d$npixels_stable) > 0, ]
d$loss_pct <- 100 * d$npixels_loss / (d$npixels_loss + d$npixels_stable)

long <- d |>
    pivot_longer(all_of(POLICIES), names_to = "policy", values_to = "treated") |>
    filter(!is.na(treated)) |>
    mutate(
        policy = factor(policy, levels = POLICIES),
        status = factor(
            ifelse(treated == 1, "Policy or PA present", "Absent"),
            levels = names(STATUS_COLS)
        )
    )

## ---------------------------------------------------------------------------
## Panels
## ---------------------------------------------------------------------------
GAM_FORM <- y ~ s(x, k = 3)

panel <- function(p) {
    dp <- long[long$policy == p, ]
    ggplot(dp, aes(x = year, y = loss_pct)) +
        geom_smooth(
            aes(linetype = "Global average"),
            method = "gam",
            formula = GAM_FORM,
            colour = COL_GLOBAL,
            fill = "grey60",
            alpha = 0.3,
            linewidth = 0.6
        ) +
        geom_smooth(
            aes(colour = status, group = status),
            method = "gam",
            formula = GAM_FORM,
            fill = "grey60",
            alpha = 0.3,
            linewidth = 0.8
        ) +
        scale_colour_manual(values = STATUS_COLS, name = NULL, drop = FALSE) +
        scale_linetype_manual(values = c("Global average" = 2), name = NULL) +
        scale_x_continuous(breaks = c(1996, 2001, 2006, 2011, 2016)) +
        labs(
            title = POL_TITLE[[p]],
            x = "Epoch (start year)",
            y = "Loss (% per 5-yr epoch)"
        ) +
        guides(
            colour = guide_legend(order = 1, override.aes = list(fill = NA)),
            linetype = guide_legend(
                order = 2,
                override.aes = list(colour = COL_GLOBAL, fill = NA)
            )
        ) +
        theme_ms() +
        theme(panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3))
}

## Five panels on a 2-column grid; the collected legend fills the sixth slot.
fs12 <- wrap_plots(c(lapply(POLICIES, panel), list(guide_area())), ncol = 2) +
    plot_layout(guides = "collect", axis_titles = "collect")

out <- file.path(FIGDIR, "figS12_loss_by_policy.png")
ggsave(out, fs12, width = 180, height = 190, units = "mm", dpi = 400)
message("Wrote ", out)

## Echo the raw epoch means behind the splines, as a check on the GAM fits.
message("\nRaw mean loss (% per epoch) by policy status:")
print(
    long |>
        group_by(policy, status, year) |>
        summarise(mean_loss_pct = mean(loss_pct), .groups = "drop") |>
        pivot_wider(names_from = year, values_from = mean_loss_pct) |>
        as.data.frame(),
    digits = 3
)
