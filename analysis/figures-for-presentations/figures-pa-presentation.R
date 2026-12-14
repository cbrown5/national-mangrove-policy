## Presentation figures: protected-area effect by epoch, split by cutting policy
##
## A two-step BUILD-UP for a slide. Show the first, talk to it, then show the
## second to reveal what changes where a cutting restriction is already in place:
##
##   figures/presentations/pres_pa_by_epoch_1_nopolicy.png   jurisdictions WITHOUT the policy
##   figures/presentations/pres_pa_by_epoch_2_both.png       adds jurisdictions WITH the policy
##
## Both panels are drawn on the SAME y-axis limits, computed from the full
## two-group data, so the first slide's points do not move when the second
## appears. That is the whole point of a build-up — anything that shifts between
## the two frames reads as a change in the result rather than a change in scale.
##
## Source: analysis/pa_cem/by_epoch_by_policy_effects-v1.csv
## (written by that workflow's analysis.R; nothing here is typed by hand).
##
## Moderator is cutting_medium_high, the SECONDARY moderator, chosen because its
## pooled interaction survives the territory cluster bootstrap (p = 0.042) while
## the primary cutting_restrict2 interaction does not (p = 0.108).
##
## READ THE CIs AS DESCRIPTIVE. Splitting each epoch by policy leaves thin
## strata; the tested contrast is the POOLED interaction, not any single epoch.
##
## Run:  Rscript analysis/figures-for-presentations/figures-pa-presentation.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
})

FIGDIR <- file.path("figures", "presentations")
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

## Single knob for text size, matching figures-for-presentations.R.
BASE_SIZE <- 34

## Two-colour scheme for the policy contrast. Distinguishable in greyscale and
## for the common forms of colour-vision deficiency (blue vs orange, not
## red vs green).
COL_NOPOL <- "#0072B2" # jurisdictions without a cutting restriction
COL_POL <- "#D55E00" # jurisdictions with one

LAB_NOPOL <- "No cutting restriction"
LAB_POL <- "With cutting restriction"

## Dodge so the two groups sit side by side within an epoch rather than
## overplotting. Applied identically in both panels.
DODGE <- position_dodge(width = 0.5)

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
            ),
            legend.position = "top",
            legend.title = element_blank(),
            legend.text = element_text(size = base * 0.75),
            legend.key.width = unit(base * 0.6, "pt")
        )
}

csv_in <- file.path(
    "analysis",
    "pa_cem",
    "by_epoch_by_policy_effects-v1.csv"
)
if (!file.exists(csv_in)) {
    stop(
        "Missing ",
        csv_in,
        "\nRun: Rscript analysis/pa_cem/analysis.R",
        call. = FALSE
    )
}
be <- read.csv(csv_in)

## Estimates are already in percentage points (dr_matched multiplies the
## difference scale by 100), so plot them as-is -- do NOT rescale again.
be$group <- factor(
    ifelse(be$stratum == 1, LAB_POL, LAB_NOPOL),
    levels = c(LAB_NOPOL, LAB_POL)
)
be$epoch <- factor(be$epoch, levels = sort(unique(be$epoch)))

## Any epoch whose bootstrap could not produce an interval is dropped from the
## plot and named, rather than being drawn as a bare point that reads like a
## zero-width CI.
bad <- !is.finite(be$ci_low) | !is.finite(be$ci_high)
if (any(bad)) {
    message(
        "No bootstrap interval for: ",
        paste0(be$epoch[bad], " (", be$group[bad], ")", collapse = ", "),
        " -- dropped from the figure"
    )
    be <- be[!bad, , drop = FALSE]
}

## Shared y-limits across BOTH panels, from the full two-group data, so the
## no-policy points hold still when the with-policy group is revealed.
YLIM <- range(c(be$ci_low, be$ci_high, 0))
YLIM <- YLIM + c(-1, 1) * diff(YLIM) * 0.08

## One plotting routine, called twice with different subsets. Colour and fill
## scales are declared over BOTH levels with `drop = FALSE` in both calls, so
## the legend and the colour mapping are identical between panels.
pa_panel <- function(dat, title, subtitle) {
    ggplot(
        dat,
        aes(
            x = epoch,
            y = estimate,
            ymin = ci_low,
            ymax = ci_high,
            colour = group,
            group = group
        )
    ) +
        geom_hline(
            yintercept = 0,
            linetype = 2,
            colour = "grey40",
            linewidth = 0.6
        ) +
        geom_linerange(linewidth = 1.4, position = DODGE) +
        geom_point(size = 5, position = DODGE) +
        scale_colour_manual(
            values = setNames(
                c(COL_NOPOL, COL_POL),
                c(LAB_NOPOL, LAB_POL)
            ),
            limits = c(LAB_NOPOL, LAB_POL),
            drop = FALSE
        ) +
        scale_y_continuous(limits = YLIM, expand = expansion(mult = c(0, 0))) +
        labs(
            x = "Epoch (start year)",
            y = "Effect of protection\non loss (%)"
        ) +
        theme_pres()
}

save_panel <- function(p, file) {
    ggsave(
        file.path(FIGDIR, file),
        p,
        width = 340,
        height = 200,
        units = "mm",
        dpi = 300
    )
    message("Wrote ", file.path(FIGDIR, file))
}

## ---------------------------------------------------------------------------
## Panel 1: jurisdictions WITHOUT a cutting restriction, alone.
## ---------------------------------------------------------------------------
p1 <- pa_panel(
    be[be$group == LAB_NOPOL, , drop = FALSE],
    "Effect of protected areas",
    "Below 0 = protection reduced loss"
)
save_panel(p1, "pres_pa_by_epoch_1_nopolicy.png")

## ---------------------------------------------------------------------------
## Panel 2: both groups, same axes.
## ---------------------------------------------------------------------------
p2 <- pa_panel(
    be,
    "Effect of protected areas",
    "Below 0 = protection reduced loss"
)
save_panel(p2, "pres_pa_by_epoch_2_both.png")

message("Done.")
