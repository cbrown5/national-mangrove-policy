## Manuscript Fig 3: protected-area effect by epoch, split by cutting policy
##
## Manuscript-styled version of figures/presentations/pres_pa_by_epoch_2_both.png,
##
## Source: analysis/pa_cem/by_epoch_by_policy_effects-v1.csv
##
## Moderator is cutting_medium_high, the SECONDARY moderator, matching the
## presentation figure. READ THE CIs AS DESCRIPTIVE: splitting each epoch by
## policy leaves thin strata; the tested contrast is the POOLED interaction
## (results/pa_cem-v1.json ->
## secondary_pa_x_cutting_medium_high), not any single epoch.
##
## Run:  Rscript analysis/manuscript_fig_pa_by_epoch.R
## Out:  figures/fig3_pa_by_epoch.png (Fig 3, difference scale)
##       figures/figS14_pa_by_epoch_lnratio.png (Fig S14, log-ratio scale)

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

## Shared manuscript theme, copied from analysis/manuscript_figures.R so this
## script runs standalone. Science runs figures small: legible type over decoration.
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

## Same two-colour policy contrast as the presentation figure: distinguishable in
## greyscale and under the common colour-vision deficiencies (blue vs orange).
COL_NOPOL <- "#0072B2"
COL_POL <- "#D55E00"
LAB_NOPOL <- "No cutting restriction"
LAB_POL <- "With cutting restriction"

DODGE <- position_dodge(width = 0.45)
F3_EXPAND <- expansion(mult = c(0.08, 0.08))

## Right-hand "Reduced loss" key, copied from analysis/manuscript_figures.R
## (figs 2 and 3) so this script runs standalone. A down arrow from zero, as a
## separate narrow plot given the main plot's y data range and expansion so
## patchwork lines its zero up with the panel's zero line.
COL_NEG <- "#1b7837"
reduced_loss_key <- function(y, expand, label = "Reduced loss") {
    y_rng <- range(y, na.rm = TRUE)
    arrow_end <- y_rng[1]
    ggplot() +
        geom_blank(aes(x = 0, y = y_rng)) +
        annotate(
            "segment",
            x = 0,
            xend = 0,
            y = 0.04 * arrow_end,
            yend = arrow_end,
            arrow = arrow(length = unit(2, "mm"), type = "closed"),
            colour = COL_NEG,
            linewidth = 0.6
        ) +
        annotate(
            "text",
            ## Rotated -90, extra lines stack leftward toward the arrow, so a
            ## two-line label sits further right to clear it.
            x = if (grepl("\n", label)) 1.45 else 0.9,
            y = arrow_end / 2,
            label = label,
            angle = -90,
            size = 2.8,
            lineheight = 0.9,
            colour = COL_NEG,
            fontface = "bold"
        ) +
        scale_x_continuous(limits = c(-0.5, 1.9)) +
        scale_y_continuous(expand = expand) +
        coord_cartesian(clip = "off") +
        theme_void()
}

csv_in <- file.path(
    "analysis",
    "pa_cem",
    "by_epoch_by_policy_effects-v1.csv"
)

be <- read.csv(csv_in, stringsAsFactors = FALSE)

be$group <- factor(
    ifelse(be$stratum == 1, LAB_POL, LAB_NOPOL),
    levels = c(LAB_NOPOL, LAB_POL)
)
be$epoch <- factor(be$epoch, levels = sort(unique(be$epoch)))

be_all <- be

## Any epoch whose bootstrap could not produce an interval is dropped and named,
## rather than drawn as a bare point that reads like a zero-width CI.
drop_no_ci <- function(d, lo, hi, scale) {
    bad <- !is.finite(d[[lo]]) | !is.finite(d[[hi]])
    if (any(bad)) {
        message(
            "No bootstrap interval on the ", scale, " scale for: ",
            paste0(d$epoch[bad], " (", d$group[bad], ")", collapse = ", "),
            " -- dropped from the figure"
        )
    }
    d[!bad, , drop = FALSE]
}
be <- drop_no_ci(be_all, "ci_low", "ci_high", "difference")

## Estimates in this CSV are already percentage points: the PA workflow's
## dr_matched multiplies the difference scale by 100. Plot as-is, matching fig 3,
## which plots the pooled PA effects from the same workflow unscaled.
f5 <- ggplot(
    be,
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
        linewidth = 0.3
    ) +
    geom_linerange(linewidth = 0.6, position = DODGE) +
    geom_point(size = 2.0, position = DODGE) +
    scale_colour_manual(
        values = setNames(c(COL_NOPOL, COL_POL), c(LAB_NOPOL, LAB_POL)),
        limits = c(LAB_NOPOL, LAB_POL),
        name = NULL
    ) +
    scale_y_continuous(expand = F3_EXPAND) +
    labs(
        x = "Epoch (start year)",
        y = "Change in loss (pp per epoch)"
    ) +
    theme_ms() +
    theme(
        legend.position = "top",
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 4, 2, 2)
    )

f5 <- f5 +
    reduced_loss_key(c(be$ci_low, be$ci_high), F3_EXPAND) +
    plot_layout(widths = c(1, 0.05))

out <- file.path(FIGDIR, "fig3_pa_by_epoch.png")
ggsave(out, f5, width = 130, height = 80, units = "mm", dpi = 400)
message("Wrote ", out)

## Fig S14: the same figure on ln(PA loss / matched non-PA loss), from the
## lnratio columns of the same CSV. p-values on this scale come from the same
## bootstrap draws, but lnratio is not a monotone transform of the difference
## scale (it reweights toward low-baseline cells), so the two can disagree.
lr <- drop_no_ci(be_all, "lnratio_ci_low", "lnratio_ci_high", "log-ratio")

fs14 <- f5[[1]] + lr +
    aes(y = lnratio, ymin = lnratio_ci_low, ymax = lnratio_ci_high) +
    labs(y = "Log ratio of loss (PA / non-PA)")

fs14 <- fs14 +
    reduced_loss_key(c(lr$lnratio_ci_low, lr$lnratio_ci_high), F3_EXPAND) +
    plot_layout(widths = c(1, 0.05))

out <- file.path(FIGDIR, "figS14_pa_by_epoch_lnratio.png")
ggsave(out, fs14, width = 130, height = 80, units = "mm", dpi = 400)
message("Wrote ", out)
