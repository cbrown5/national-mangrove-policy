## Manuscript Fig 4: protection effect by METT management-effectiveness cluster
##
## Sources:
##   analysis/METT/mett_cluster_effects.csv                     (modelled cluster effects)
##   analysis/pa_cem/pa_effects_with_mett-v1.csv (per-PA effects; used only for the n per cluster)
##
## Run:  Rscript analysis/manuscript_fig_mett_clusters.R
## Out:  figures/fig4_mett_clusters.png, figures/fig4_mett_clusters.pdf (same single panel)
##
## ---------------------------------------------------------------------------
## ONE PANEL. Fig 4 is the modelled cluster means only. An earlier version added
## a panel B of the individual per-PA effects (to show that Low rests on 14 PAs
## against High's 65, and that the per-PA estimates are heavily dispersed); it was
## dropped from the paper, and the n per cluster on the x-axis labels carries the
## sample-size caveat instead. The per-PA values are still written to
## figures/data/fig4b_mett_pa_effects.csv by analysis/manuscript_figure_data.R.
##
## SIGN CONVENTION, the easiest thing here to misread: the response is the
## effect of PROTECTION on the log-odds of mangrove loss. NEGATIVE means
## protection reduced loss. The axis is drawn with that stated in the label and
## with a reference line at zero (no effect of protection), and the odds-ratio
## axis gives the same quantity in interpretable units.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

## Shared manuscript theme, copied from analysis/manuscript_figures.R so this
## script runs standalone (same as the other manuscript_fig_* scripts).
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

## Okabe-Ito, ordered low -> high management. Sequential rather than the
## categorical blue/orange used for the policy contrast elsewhere, because these
## categories are ORDERED; a diverging or arbitrary palette would hide that.
## Distinguishable in greyscale (light -> dark) and under common colour-vision
## deficiencies.
COL_LOW <- "#E69F00" # orange
COL_MED <- "#56B4E9" # light blue
COL_HIGH <- "#0072B2" # dark blue
CLUST_COLS <- c(Low = COL_LOW, Medium = COL_MED, High = COL_HIGH)

CLUST_LEVELS <- c("Low", "Medium", "High")

## ---------------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------------
cl <- read.csv(
    file.path("analysis", "METT", "mett_cluster_effects.csv"),
    stringsAsFactors = FALSE
)
cl$cluster_name <- factor(cl$cluster_name, levels = CLUST_LEVELS)

pa <- read.csv(
    file.path(
        "analysis",
        "pa_cem",
        "pa_effects_with_mett-v1.csv"
    ),
    stringsAsFactors = FALSE
)
pa$cluster_name <- factor(pa$cluster_name, levels = CLUST_LEVELS)

stopifnot(nrow(cl) == 3L, all(!is.na(pa$cluster_name)))

## y-limits padded around the intervals and zero.
ylim_A <- range(c(cl$ci_low, cl$ci_high, 0))
ylim_A <- ylim_A + c(-0.15, 0.15) * diff(ylim_A)

## n per cluster, for the axis labels. Reporting n ON THE AXIS rather than in
## the caption keeps the Low group's thinness attached to the estimate it
## qualifies.
n_lab <- pa %>%
    count(cluster_name) %>%
    mutate(lab = sprintf("%s\n(n = %d)", cluster_name, n))
lab_vec <- setNames(n_lab$lab, as.character(n_lab$cluster_name))

## ---------------------------------------------------------------------------
## Modelled cluster means.
##
## These are the model-implied effects for an AVERAGE TERRITORY (territory
## random effect at zero) from the weighted glmmTMB fit, not raw group means.
## ---------------------------------------------------------------------------
pA <- ggplot(cl, aes(x = cluster_name, y = estimate_logodds)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(
        aes(ymin = ci_low, ymax = ci_high, colour = cluster_name),
        linewidth = 0.7
    ) +
    geom_point(aes(colour = cluster_name), size = 2.4) +
    scale_colour_manual(values = CLUST_COLS, guide = "none") +
    scale_x_discrete(labels = lab_vec) +
    ## Secondary axis in odds-ratio units. The model is fitted and plotted on
    ## the log-odds scale (where the intervals are symmetric), but an odds ratio
    ## is what a reader can actually interpret, so both are shown rather than
    ## forcing a choice.
    scale_y_continuous(
        limits = ylim_A,
        sec.axis = sec_axis(
            ~ exp(.),
            name = "Odds ratio of loss",
            breaks = c(0.5, 0.75, 1, 1.5)
        )
    ) +
    labs(
        x = NULL,
        y = "Effect of protection\n(log-odds of loss)",
        title = ""
    ) +
    theme_ms() +
    theme(plot.margin = margin(2, 4, 2, 2))

## ---------------------------------------------------------------------------
## Save. PNG and PDF are the same single panel; the PDF stays sharp at any zoom
## in vector form and avoids resampling at typesetting.
## ---------------------------------------------------------------------------
out <- file.path(FIGDIR, "fig4_mett_clusters.png")
ggsave(out, pA, width = 130, height = 100, units = "mm", dpi = 400)
message("Wrote ", out)

out_pdf <- file.path(FIGDIR, "fig4_mett_clusters.pdf")
ggsave(out_pdf, pA, width = 130, height = 100, units = "mm")
message("Wrote ", out_pdf)

## ---------------------------------------------------------------------------
## Echo what the figure shows, so a rerun reports the numbers in the caption
## rather than requiring a cross-check against the model log.
## ---------------------------------------------------------------------------
message("\nFig 4 (model-implied, average territory):")
for (i in seq_len(nrow(cl))) {
    message(sprintf(
        "  %-7s %+.3f log-odds [%+.3f, %+.3f]  OR %.3f [%.3f, %.3f]  n = %d",
        cl$cluster_name[i],
        cl$estimate_logodds[i],
        cl$ci_low[i],
        cl$ci_high[i],
        cl$odds_ratio[i],
        cl$or_low[i],
        cl$or_high[i],
        cl$n_pa[i]
    ))
}
