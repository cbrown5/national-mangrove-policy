## Presentation figures: medium-high cutting restriction, ATT by epoch
##
## Two standalone plots read from the analysis output (nothing typed by hand):
##   figures/presentations/pres_cutting_medium_high_estimate.png  -- effect on the pp scale
##   figures/presentations/pres_cutting_medium_high_ratio.png     -- effect as a loss ratio
##
## BASE_SIZE drives every text element, so bump it up or down to suit the slide.
##
## Run:  Rscript analysis/figures-for-presentations/figures-for-presentations.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})

FIGDIR <- file.path("figures", "presentations")
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

## Single knob for text size across both figures.
BASE_SIZE <- 34

COL_NEG <- "#1b7837" # protective (loss reduced)
COL_POS <- "#762a83" # adverse
COL_NUL <- "grey45"

## Colour a point by whether its interval excludes the null, and on which side.
sig_col <- function(lo, hi, null_at = 0) {
    ifelse(hi < null_at, COL_NEG, ifelse(lo > null_at, COL_POS, COL_NUL))
}

## Presentation theme: same classic frame as the manuscript, scaled up and with
## heavier lines so it survives projection.
theme_pres <- function(base = BASE_SIZE) {
    theme_classic(base_size = base) +
        theme(
            axis.text = element_text(colour = "black"),
            axis.line = element_line(linewidth = 0.6),
            axis.ticks = element_line(linewidth = 0.6),
            plot.title = element_text(face = "bold", size = base * 1.1),
            plot.subtitle = element_text(size = base * 0.8, colour = "grey30"),
            plot.margin = margin(10, 14, 10, 10),
            panel.grid.major.y = element_line(
                colour = "grey92",
                linewidth = 0.4
            )
        )
}

be <- read.csv(file.path(
    "analysis",
    "att_cutting_medium_high",
    "by_epoch_effects.csv"
))
be$epoch <- factor(be$epoch, levels = sort(unique(be$epoch)))

# ---------------------------------------------------------------------------
# 1. Effect on the percentage-point scale
# ---------------------------------------------------------------------------
be$col <- sig_col(be$ci_low, be$ci_high)

p_est <- ggplot(
    be,
    aes(
        x = epoch,
        y = estimate,
        ymin = ci_low,
        ymax = ci_high
    )
) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.6
    ) +
    geom_linerange(aes(colour = col), linewidth = 1.4) +
    geom_point(aes(colour = col), size = 5) +
    scale_colour_identity() +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.10))) +
    labs(
        x = "Epoch (start year)",
        y = "Change in loss (pp)"
    ) +
    theme_pres()

ggsave(
    file.path(FIGDIR, "pres_cutting_medium_high_estimate.png"),
    p_est,
    width = 240,
    height = 160,
    units = "mm",
    dpi = 300
)

# ---------------------------------------------------------------------------
# 2. Effect as a loss ratio
# ---------------------------------------------------------------------------
## Ratios are multiplicative, so plot on a log axis with the null at 1.
## The 2001 lower bound is degenerate (a third of the bootstrap draws collapse
## towards zero loss), which would stretch the axis over 13 orders of magnitude
## and squash the other three epochs into a line. Clip the drawn interval at
## FLOOR and flag which epochs were clipped, rather than silently truncating.
FLOOR <- 0.01

be$col_ratio <- sig_col(be$ratio_ci_low, be$ratio_ci_high, null_at = 1)
be$lo_plot <- pmax(be$ratio_ci_low, FLOOR)
be$clipped <- be$ratio_ci_low < FLOOR

if (any(be$clipped)) {
    message(
        "Ratio CI clipped at ",
        FLOOR,
        " for epoch(s): ",
        paste(be$epoch[be$clipped], collapse = ", ")
    )
}

p_ratio <- ggplot(
    be,
    aes(x = epoch, y = ratio, ymin = lo_plot, ymax = ratio_ci_high)
) +
    geom_hline(
        yintercept = 1,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.6
    ) +
    geom_linerange(aes(colour = col_ratio), linewidth = 1.4) +
    ## Open arrow head marks an interval that runs off the bottom of the axis.
    geom_segment(
        data = be[be$clipped, , drop = FALSE],
        aes(
            x = epoch,
            xend = epoch,
            y = ratio,
            yend = lo_plot,
            colour = col_ratio
        ),
        arrow = arrow(length = unit(4, "mm"), type = "open"),
        linewidth = 1.4
    ) +
    geom_point(aes(colour = col_ratio), size = 5) +
    scale_colour_identity() +
    scale_y_log10(
        breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3),
        labels = c("0.01", "0.03", "0.1", "0.3", "1", "3"),
        expand = expansion(mult = c(0.10, 0.10))
    ) +
    labs(
        x = "Epoch (start year)",
        y = "Loss ratio\n(treated / control)",
        title = "Medium-high cutting restriction",
        subtitle = "Ratio with 95% CI on a log scale; below 1 = less mangrove loss"
    ) +
    theme_pres()

ggsave(
    file.path(FIGDIR, "pres_cutting_medium_high_ratio.png"),
    p_ratio,
    width = 240,
    height = 160,
    units = "mm",
    dpi = 300
)

message("Wrote figures to ", FIGDIR)
