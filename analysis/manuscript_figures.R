## Manuscript figures for manuscript.qmd
##
## Every value plotted here is READ from the analysis outputs (results/*.json and
## analysis/*/ *.csv). Nothing is typed in by hand, so the figures cannot drift
## away from the results the way hand-entered numbers would.
##
## Run:  Rscript analysis/manuscript_figures.R
## Out:  figures/fig1_map.png, fig2_policy_att.png, pa_interaction.png (reference, not in the paper),
##       figS1_treated_counts.png, figS4_love_policy.png, figS9_policy_lnratio.png,
##       sensitivity_tipping_points.png, per_territory_att.png
##
## NOTE: results are tentative pending the SCM re-review; re-run this script
## after any re-run of the analysis workflows.

suppressPackageStartupMessages({
    library(jsonlite)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(patchwork)
    library(sf)
    library(rnaturalearth)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

`%||%` <- function(a, b) if (is.null(a)) b else a

## Log-scale threshold below which a bootstrap draw is DEGENERATE rather than
## merely extreme (exp(-5) = 0.0067). Must match `ln_degenerate_at` in the
## analysis scripts. Only used to mark ratio-scale panels.
LN_DEGEN <- -5

POLICIES <- c(
    "cutting_restrict2",
    "cutting_medium_high",
    "national_policy",
    "coord2"
)
POL_LAB <- c(
    cutting_restrict2 = "Any cutting restriction",
    cutting_medium_high = "Strict cutting\nrestriction",
    national_policy = "Mangrove-specific policy",
    coord2 = "Coordination mechanism"
)

pol <- lapply(POLICIES, function(p) {
    fromJSON(file.path("results", paste0("att_", p, ".json")))
})
names(pol) <- POLICIES
pa <- fromJSON(file.path("results", "pa_cem-v1.json"))

## Shared theme: Science runs figures small, so favour legible type over decoration.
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

COL_NEG <- "#1b7837" # protective (loss reduced)
COL_POS <- "#762a83" # adverse
COL_NUL <- "grey45"

## Colour a point by whether its interval excludes zero, and on which side.
sig_col <- function(lo, hi) {
    ifelse(hi < 0, COL_NEG, ifelse(lo > 0, COL_POS, COL_NUL))
}

# ---------------------------------------------------------------------------
# Fig 1. Policy status map
# ---------------------------------------------------------------------------
## Territory policy status as of the final epoch, from the analysis input data.
dat <- read.csv(file.path("data", "dat3.csv"), stringsAsFactors = FALSE)
status <- dat |>
    filter(year == 2016) |>
    group_by(ISO_TER1) |>
    summarise(
        across(all_of(POLICIES), ~ as.integer(max(.x, na.rm = TRUE) > 0)),
        .groups = "drop"
    )

world <- ne_countries(scale = "medium", returnclass = "sf")
world$iso3 <- ifelse(
    is.na(world$iso_a3_eh) | world$iso_a3_eh == "-99",
    world$adm0_a3,
    world$iso_a3_eh
)

map_panel <- function(polvar, title) {
    st <- status[, c("ISO_TER1", polvar)]
    names(st) <- c("iso3", "val")
    w <- left_join(world, st, by = "iso3")
    w$fill <- ifelse(
        is.na(w$val),
        "No mangroves",
        ifelse(w$val == 1, "Policy present", "No policy")
    )
    ggplot(w) +
        geom_sf(aes(fill = fill), colour = "grey70", linewidth = 0.08) +
        ## Maps are clipped to the mangrove latitudinal band. Without an explicit
        ## ratio the layout still reserves full-globe panel height, leaving a large
        ## vertical gap between rows.
        coord_sf(ylim = c(-40, 40), expand = FALSE) +
        scale_fill_manual(
            values = c(
                "Policy present" = COL_NEG,
                "No policy" = "#f4a582",
                "No mangroves" = "grey93"
            ),
            breaks = c("Policy present", "No policy", "No mangroves"),
            name = NULL
        ) +
        labs(title = title) +
        theme_ms() +
        theme(
            axis.line = element_blank(),
            axis.ticks = element_blank(),
            axis.text = element_blank(),
            panel.border = element_rect(fill = NA, colour = "grey60"),
            plot.margin = margin(2, 2, 2, 2)
        )
}

f1 <- (map_panel("cutting_restrict2", "A  Any cutting restriction") +
    map_panel("cutting_medium_high", "B  Strict cutting restriction")) /
    (map_panel("national_policy", "C  Mangrove-specific policy") +
        map_panel("coord2", "D  Coordination mechanism")) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

## Height chosen to suit the 80-degree latitude band actually plotted.
ggsave(
    file.path(FIGDIR, "fig1_map.png"),
    f1,
    width = 180,
    height = 78,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# Fig 2. Policy ATTs, pooled + per epoch
# ---------------------------------------------------------------------------
## Pooled and per-epoch estimates in one frame, with the pooled estimate shown
## as a separate category so the reader can see it against the epochs it summarises.
eff <- bind_rows(lapply(POLICIES, function(p) {
    be <- pol[[p]]$by_epoch
    ov <- pol[[p]]$overall_effect
    bind_rows(
        data.frame(
            policy = p,
            x = as.character(be$epoch),
            estimate = be$estimate,
            ci_low = be$ci_low,
            ci_high = be$ci_high,
            p_value = be$p_value,
            n_ter = be$n_ter_treated,
            kind = "epoch"
        ),
        data.frame(
            policy = p,
            x = "Pooled",
            estimate = ov$estimate,
            ci_low = ov$ci_low,
            ci_high = ov$ci_high,
            p_value = ov$p_value,
            n_ter = pol[[p]]$n_territories_with_att,
            kind = "pooled"
        )
    )
}))
eff$policy <- factor(eff$policy, levels = POLICIES, labels = POL_LAB[POLICIES])
eff$x <- factor(eff$x, levels = c("2001", "2006", "2011", "2016", "Pooled"))
eff$col <- sig_col(eff$ci_low, eff$ci_high)

## Fig 2 only: panel letters go in the strip text, as in fig 1, so the main
## text can cite Fig. 2A-D. `eff$policy` keeps the plain labels because figS1
## reuses it.
POL_TAG <- setNames(
    paste0(LETTERS[seq_along(POLICIES)], "  ", gsub("\n", " ", POL_LAB[POLICIES])),
    POL_LAB[POLICIES]
)
eff_f2 <- eff
eff_f2$policy <- factor(
    POL_TAG[as.character(eff_f2$policy)],
    levels = POL_TAG
)

F2_EXPAND <- expansion(mult = c(0.08, 0.18))

f2_main <- ggplot(eff_f2, aes(x = x, y = estimate, ymin = ci_low, ymax = ci_high)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(aes(colour = col), linewidth = 0.6) +
    geom_point(aes(colour = col, shape = kind), size = 2.1, fill = "white") +
    geom_text(
        aes(label = ifelse(is.na(n_ter), "", paste0("n=", n_ter)), y = ci_high),
        vjust = -0.8,
        size = 2.1,
        colour = "grey35"
    ) +
    facet_wrap(~policy, nrow = 1, labeller = label_wrap_gen(width = 22)) +
    scale_colour_identity() +
    scale_shape_manual(values = c(epoch = 16, pooled = 23), guide = "none") +
    scale_y_continuous(expand = F2_EXPAND) +
    labs(
        x = "Epoch (start year)",
        y = "Change in loss (pp per 5-yr epoch)"
    ) +
    theme_ms() +
    theme(panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3))

## Right-hand key: a down arrow from zero reading "Reduced loss", so the sign of
## the y-axis does not have to be decoded. It is a separate narrow plot that
## must get the main plot's y data range and expansion, so patchwork aligns its
## zero with the panels' zero line. Shared with fig 3A.
## `label` can be split over two lines where the negative range is too short for
## one line of text to fit beside the arrow (fig 3A).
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
        coord_cartesian(clip = "off") +
        scale_y_continuous(expand = expand) +
        theme_void()
}

f2 <- f2_main +
    reduced_loss_key(c(eff$ci_low, eff$ci_high), F2_EXPAND) +
    plot_layout(widths = c(1, 0.035))

ggsave(
    file.path(FIGDIR, "fig2_policy_att.png"),
    f2,
    width = 180,
    height = 78,
    units = "mm",
    dpi = 400
)

## ---------------------------------------------------------------------------
## Main-text numbers for the Fig 2 paragraphs.
## The text quotes effects as a % change in loss. That is (risk ratio - 1) x 100,
## where the risk ratio is treated loss / counterfactual loss, stored alongside
## the pp estimate in each JSON (`ratio`, `ratio_ci_low`, `ratio_ci_high`).
## Ratio-scale p-values equal the difference-scale ones (same bootstrap draws).
## ---------------------------------------------------------------------------
pct <- function(r) 100 * (r - 1)
ratio_tab <- function(p) {
    be <- pol[[p]]$by_epoch
    ov <- pol[[p]]$overall_effect
    ## A null ratio means the counterfactual was degenerate (~0) for that epoch,
    ## so no % change exists there; `ratio_ci_note` in the JSON says why.
    num <- function(v) vapply(v, function(z) if (is.null(z)) NA_real_ else z, 0)
    data.frame(
        policy = p,
        epoch = c(as.character(be$epoch), "Pooled"),
        pp = c(be$estimate, ov$estimate),
        pct = pct(c(num(be$ratio), ov$ratio)),
        pct_low = pct(c(num(be$ratio_ci_low), ov$ratio_ci_low)),
        pct_high = pct(c(num(be$ratio_ci_high), ov$ratio_ci_high)),
        p_value = c(be$p_value, ov$p_value)
    )
}
txt <- bind_rows(lapply(POLICIES, ratio_tab))
cat("\n==== Fig 2: % change in loss, (ratio - 1) x 100 ====\n")
print(mutate(txt, across(c(pp, pct, pct_low, pct_high), ~ round(.x, 1))), row.names = FALSE)

## Para 1 (Fig 2A, any cutting restriction): 2016-2020 epoch and pooled effect.
cr <- txt[txt$policy == "cutting_restrict2", ]
cat(sprintf(
    "\nCutting restrictions: 2016-2020 %.0f%% (p = %.3f); pooled %.0f%% [%.0f, %.0f] (p = %.3f)\n",
    cr$pct[cr$epoch == "2016"], cr$p_value[cr$epoch == "2016"],
    cr$pct[cr$epoch == "Pooled"], cr$pct_low[cr$epoch == "Pooled"],
    cr$pct_high[cr$epoch == "Pooled"], cr$p_value[cr$epoch == "Pooled"]
))

## Para 2 (Fig 2C, mangrove-specific policy): range of epoch means 2001-2011.
## 2001 has no ratio (degenerate counterfactual), so the range is over the
## epochs where one exists.
np <- txt[txt$policy == "national_policy" & txt$epoch %in% c("2001", "2006", "2011"), ]
np_ok <- np[is.finite(np$pct), ]
cat(sprintf(
    "National policy 2001-2011: %.0f%% to %.0f%% (epochs %s; no ratio for %s)\n",
    min(np_ok$pct), max(np_ok$pct),
    paste(np_ok$epoch, collapse = ", "),
    paste(np$epoch[!is.finite(np$pct)], collapse = ", ")
))

# ---------------------------------------------------------------------------
# Fig S9. Policy ATTs on the log-ratio scale, pooled + per epoch
# ---------------------------------------------------------------------------
## Fig 2 on ln(treated loss / counterfactual loss). Same layout, panel letters
## and colour rule; p-values match the difference scale (same bootstrap draws),
## so the colour of each point is the same as in fig 2.
## Two cases need marking rather than plotting as numbers:
##  - DEGENERATE lower bound: enough draws drove the counterfactual to ~0 that
##    the lower limit is an artefact (`ratio_ci_note`). The bar is cut at the
##    axis floor and ends in an arrow; only the upper limit is informative.
##  - NOT ESTIMABLE: the point estimate itself is degenerate (null ratio), so
##    nothing is drawn and the epoch is labelled "n.e.".
num <- function(v) vapply(v, function(z) if (is.null(z)) NA_real_ else z, 0)
lr <- bind_rows(lapply(POLICIES, function(p) {
    be <- pol[[p]]$by_epoch
    ov <- pol[[p]]$overall_effect
    data.frame(
        policy = p,
        x = c(as.character(be$epoch), "Pooled"),
        estimate = log(c(num(be$ratio), ov$ratio)),
        ci_low = log(c(num(be$ratio_ci_low), ov$ratio_ci_low)),
        ci_high = log(c(num(be$ratio_ci_high), ov$ratio_ci_high)),
        n_ter = c(be$n_ter_treated, pol[[p]]$n_territories_with_att),
        kind = c(rep("epoch", nrow(be)), "pooled")
    )
}))
lr$policy <- factor(POL_TAG[POL_LAB[lr$policy]], levels = POL_TAG)
lr$x <- factor(lr$x, levels = levels(eff$x))
lr$col <- sig_col(lr$ci_low, lr$ci_high)
lr$degen <- is.finite(lr$ci_low) & lr$ci_low < LN_DEGEN
lr$ne <- !is.finite(lr$estimate)

## Axis floor: the nearest whole log unit below every informative value, so the
## cut bars run off the bottom of the data without stretching the axis to -30.
LR_FLOOR <- floor(min(c(lr$estimate, lr$ci_low[!lr$degen]), na.rm = TRUE))
lr$ci_draw <- ifelse(lr$degen, LR_FLOOR, lr$ci_low)

FS9_EXPAND <- expansion(mult = c(0.04, 0.18))

fs9_main <- ggplot(lr[!lr$ne, ], aes(x = x, y = estimate)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(
        data = lr[!lr$ne & !lr$degen, ],
        aes(ymin = ci_low, ymax = ci_high, colour = col),
        linewidth = 0.6
    ) +
    geom_segment(
        data = lr[!lr$ne & lr$degen, ],
        aes(xend = x, y = ci_high, yend = ci_draw, colour = col),
        arrow = arrow(length = unit(1.4, "mm"), type = "closed"),
        linewidth = 0.6
    ) +
    geom_point(aes(colour = col, shape = kind), size = 2.1, fill = "white") +
    geom_text(
        aes(label = paste0("n=", n_ter), y = ci_high),
        vjust = -0.8,
        size = 2.1,
        colour = "grey35"
    ) +
    geom_text(
        data = lr[lr$ne, ],
        aes(y = 0, label = "n.e."),
        vjust = -0.6,
        size = 2.1,
        colour = "grey35"
    ) +
    facet_wrap(~policy, nrow = 1, labeller = label_wrap_gen(width = 22), drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_colour_identity() +
    scale_shape_manual(values = c(epoch = 16, pooled = 23), guide = "none") +
    scale_y_continuous(expand = FS9_EXPAND) +
    labs(
        x = "Epoch (start year)",
        y = "Log ratio of loss (treated / counterfactual)"
    ) +
    theme_ms() +
    theme(panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.3))

fs9 <- fs9_main +
    reduced_loss_key(c(lr$estimate, lr$ci_draw, lr$ci_high), FS9_EXPAND) +
    plot_layout(widths = c(1, 0.035))

ggsave(
    file.path(FIGDIR, "figS9_policy_lnratio.png"),
    fs9,
    width = 180,
    height = 78,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# PA effect by legal context (pa_interaction.png). Not in the paper: Fig 3 is
# figures/fig3_pa_by_epoch.png (analysis/manuscript_fig_pa_by_epoch.R). Kept for reference.
# ---------------------------------------------------------------------------
## Panel A: PA effect within each cutting-restriction stratum + the interaction.
## The interaction is the contrast (with - no), so it is plotted on the same
## difference scale but means something different: positive = protection adds LESS
## where the policy applies. Kept in a separate facet for that reason.
d_pa <- bind_rows(
    data.frame(
        contrast = "Any cutting restriction",
        term = c(
            "No restriction",
            "With restriction",
            "Interaction\n(with - no)"
        ),
        estimate = c(
            pa$pa_effect_by_cutting$no_restriction$estimate,
            pa$pa_effect_by_cutting$with_restriction$estimate,
            pa$pa_effect_by_cutting$interaction_diff$estimate
        ),
        ci_low = c(
            pa$pa_effect_by_cutting$no_restriction$ci_low,
            pa$pa_effect_by_cutting$with_restriction$ci_low,
            pa$pa_effect_by_cutting$interaction_diff$ci_low
        ),
        ci_high = c(
            pa$pa_effect_by_cutting$no_restriction$ci_high,
            pa$pa_effect_by_cutting$with_restriction$ci_high,
            pa$pa_effect_by_cutting$interaction_diff$ci_high
        ),
        p = c(
            pa$pa_effect_by_cutting$no_restriction$p_value,
            pa$pa_effect_by_cutting$with_restriction$p_value,
            pa$pa_effect_by_cutting$interaction_diff$p_value
        )
    ),
    data.frame(
        contrast = "Strict cutting restriction",
        term = c(
            "No restriction",
            "With restriction",
            "Interaction\n(with - no)"
        ),
        estimate = c(
            pa$bootstrap_effects$mh_s0$estimate,
            pa$bootstrap_effects$mh_s1$estimate,
            pa$bootstrap_effects$mh_inter$estimate
        ),
        ci_low = c(
            pa$bootstrap_effects$mh_s0$ci_low,
            pa$bootstrap_effects$mh_s1$ci_low,
            pa$bootstrap_effects$mh_inter$ci_low
        ),
        ci_high = c(
            pa$bootstrap_effects$mh_s0$ci_high,
            pa$bootstrap_effects$mh_s1$ci_high,
            pa$bootstrap_effects$mh_inter$ci_high
        ),
        p = c(
            pa$bootstrap_effects$mh_s0$p_value,
            pa$bootstrap_effects$mh_s1$p_value,
            pa$bootstrap_effects$mh_inter$p_value
        )
    )
)
d_pa$term <- factor(
    d_pa$term,
    levels = c("No restriction", "With restriction", "Interaction\n(with - no)")
)
d_pa$col <- sig_col(d_pa$ci_low, d_pa$ci_high)
d_pa$lab <- sprintf("p = %.3f", d_pa$p)

PAI_A_EXPAND <- expansion(mult = c(0.1, 0.2))

pA <- ggplot(d_pa,aes(x = term, y = estimate, ymin = ci_low, ymax = ci_high)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(aes(colour = col), linewidth = 0.6) +
    geom_point(aes(colour = col), size = 2.2) +
    geom_text(
        aes(label = lab, y = ci_high),
        vjust = -0.9,
        size = 2.1,
        colour = "grey35"
    ) +
    facet_wrap(~contrast) +
    scale_colour_identity() +
    scale_y_continuous(expand = PAI_A_EXPAND) +
    labs(
        x = NULL,
        y = "Change in loss (pp per epoch)",
        title = "A  Protected-area effect by national legal context"
    ) +
    theme_ms()

## Panel B: the inference change. Same point estimates, two ways of getting an
## interval. This is the methodological claim of the paper made visual.
se_cmp <- pa$se_comparison
keep <- c("pa_overall", "pa_s0", "pa_s1", "pa_inter", "mh_inter")
se_cmp <- se_cmp[se_cmp$statistic %in% keep, ]
lab_map <- c(
    pa_overall = "PA overall",
    pa_s0 = "PA | no restriction",
    pa_s1 = "PA | restriction",
    pa_inter = "Interaction (any)",
    mh_inter = "Interaction (med-high)"
)
se_cmp$lab <- factor(lab_map[se_cmp$statistic], levels = rev(lab_map[keep]))

pB <- ggplot(se_cmp, aes(y = lab)) +
    geom_segment(
        aes(x = se_clusterrobust, xend = se_bootstrap, yend = lab),
        arrow = arrow(length = unit(2, "mm"), type = "closed"),
        colour = "grey55",
        linewidth = 0.4
    ) +
    geom_point(aes(x = se_clusterrobust), colour = "grey55", size = 1.9) +
    geom_point(aes(x = se_bootstrap), colour = COL_POS, size = 1.9) +
    geom_text(
        aes(x = se_bootstrap, label = sprintf("%.2fx", inflation)),
        hjust = -0.35,
        size = 2.1,
        colour = "grey30"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    labs(
        x = "Standard error",
        y = NULL,
        title = "B  Design-stage uncertainty inflates standard errors",
        subtitle = "grey = cluster-robust sandwich; purple = territory cluster bootstrap"
    ) +
    theme_ms() +
    theme(plot.subtitle = element_text(size = 7.5, colour = "grey30"))

## Arrow on panel A only: panel B's axis is a standard error, not a change in loss.
## Panel B gets an empty spacer column so the two panels stay the same width.
fpi <- pA +
    reduced_loss_key(c(d_pa$ci_low, d_pa$ci_high), PAI_A_EXPAND, "Reduced\nloss") +
    pB +
    plot_spacer() +
    plot_layout(ncol = 2, heights = c(1.15, 1), widths = c(1, 0.05))
ggsave(
    file.path(FIGDIR, "pa_interaction.png"),
    fpi,
    width = 180,
    height = 130,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# Sensitivity to unmeasured confounding: tipping points (sensitivity_tipping_points.png)
# ---------------------------------------------------------------------------
sens <- lapply(c("cutting_restrict2", "cutting_medium_high"), function(p) {
    fromJSON(file.path("results", paste0("sensitivity_", p, ".json")))
})
names(sens) <- c("cutting_restrict2", "cutting_medium_high")

## Panel A: bias-adjusted intervals. Where the interval first crosses zero is the
## tipping point — the amount of confounding that would nullify the result.
ba <- bind_rows(lapply(names(sens), function(p) {
    d <- sens[[p]]$bias_adjusted_overall
    d$policy <- POL_LAB[[p]]
    d
}))
ba$policy <- factor(
    ba$policy,
    levels = POL_LAB[c("cutting_restrict2", "cutting_medium_high")]
)

tip <- bind_rows(lapply(names(sens), function(p) {
    tp <- sens[[p]]$tipping_points
    tp <- tp[tp$scope == "overall", ]
    data.frame(
        policy = POL_LAB[[p]],
        tip = tp$tipping_bias_pp,
        frac = tp$tipping_frac_of_att
    )
}))
tip$policy <- factor(tip$policy, levels = levels(ba$policy))
tip$lab <- sprintf(
    "tipping point\n%.3f pp (%.0f%% of effect)",
    tip$tip,
    100 * tip$frac
)

pA4 <- ggplot(ba, aes(x = bias_pp)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), fill = "grey85") +
    geom_line(aes(y = est_pp), colour = COL_NEG, linewidth = 0.6) +
    geom_vline(
        data = tip,
        aes(xintercept = tip),
        linetype = 3,
        colour = COL_POS,
        linewidth = 0.5
    ) +
    geom_text(
        data = tip,
        aes(x = tip, y = 0.28, label = lab),
        hjust = -0.05,
        size = 2.0,
        colour = COL_POS,
        lineheight = 0.95
    ) +
    facet_wrap(~policy) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    labs(
        x = "Assumed confounding bias (pp)",
        y = "Bias-adjusted ATT (pp)",
        title = "How much confounding would overturn the result?"
    ) +
    theme_ms()

## This figure is the tipping-point panel alone.
ggsave(
    file.path(FIGDIR, "sensitivity_tipping_points.png"),
    pA4,
    width = 180,
    height = 75,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# Fig S1. Treated territories by policy and epoch
# ---------------------------------------------------------------------------
fs1 <- ggplot(eff[eff$kind == "epoch", ], aes(x = x, y = n_ter)) +
    geom_col(fill = COL_NEG, width = 0.65) +
    geom_text(aes(label = n_ter), vjust = -0.35, size = 2.2) +
    facet_wrap(~policy, nrow = 1) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = "Epoch (start year)", y = "Treated territories") +
    theme_ms()
ggsave(
    file.path(FIGDIR, "figS1_treated_counts.png"),
    fs1,
    width = 180,
    height = 60,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# Fig S4. Love plot — covariate balance before/after weighting
# ---------------------------------------------------------------------------
bal <- bind_rows(lapply(POLICIES, function(p) {
    b <- read.csv(
        file.path("analysis", paste0("att_", p), "balance_table.csv"),
        stringsAsFactors = FALSE
    )
    b$policy <- POL_LAB[[p]]
    b
}))
## Covariate names in the balance tables are raw column names, several of which
## are long dummy expansions ("Worldbank_region_Latin America & Caribbean"). Left
## as-is they consume the entire panel width and squeeze the plotting area to
## nothing, so tidy them to short display labels.
tidy_cov <- function(x) {
    x <- gsub("^Worldbank_region_", "Region: ", x)
    ## Binary, so cobalt reports it under the bare column name with no dummy
    ## suffix — it needs its own rule rather than a prefix strip.
    x <- gsub("^Government_type2_?", "Government type", x)
    x <- gsub("^GDPPC_PPP_CI$", "GDP per capita", x)
    x <- gsub("^Relative_extent$", "Relative mangrove extent", x)
    x <- gsub("^lag_loss_prop$", "Prior-epoch loss", x)
    x <- gsub("^prop\\.score$", "Propensity score", x)
    x
}
bal_l <- bal |>
    pivot_longer(
        c(smd_unadjusted, smd_adjusted),
        names_to = "stage",
        values_to = "smd"
    ) |>
    mutate(
        stage = ifelse(
            stage == "smd_unadjusted",
            "Before weighting",
            "After weighting"
        ),
        stage = factor(
            stage,
            levels = c("Before weighting", "After weighting")
        ),
        policy = factor(policy, levels = POL_LAB[POLICIES]),
        covariate = tidy_cov(covariate),
        ## Epochs are 5-year windows labelled by their start year.
        epoch = factor(paste0(epoch, "\u2013", epoch + 4L))
    )
## Order covariates by worst pre-weighting imbalance so the eye lands on the
## covariates the weighting had most work to do.
ord <- bal_l |>
    filter(stage == "Before weighting") |>
    group_by(covariate) |>
    summarise(m = max(abs(smd), na.rm = TRUE), .groups = "drop") |>
    arrange(m)
bal_l$covariate <- factor(bal_l$covariate, levels = ord$covariate)

## Each policy x covariate carries one point per EPOCH, so epoch takes the
## colour channel and the before/after contrast moves to shape: open = before
## weighting, filled = after. Viridis is used rather than a hand-picked ramp
## because epoch is ordered, and a sequential scale reads as ordered while a
## categorical palette would not.
##
## 2 x 2 rather than 1 x 4: at 180 mm four columns leave too little width per
## panel once the covariate axis is drawn.
fs2 <- ggplot(
    bal_l,
    aes(x = abs(smd), y = covariate, colour = epoch, shape = stage)
) +
    ## Solid at 0 (perfect balance), dashed at 0.1 (conventional threshold),
    ## dotted at 0.25 (the analysis scripts' `balance_smd_max` reporting gate).
    geom_vline(
        xintercept = 0,
        linetype = 1,
        colour = "grey30",
        linewidth = 0.35
    ) +
    geom_vline(
        xintercept = 0.1,
        linetype = 2,
        colour = "grey45",
        linewidth = 0.35
    ) +
    geom_vline(
        xintercept = 0.25,
        linetype = 3,
        colour = "grey60",
        linewidth = 0.35
    ) +
    ## Dodge vertically: four epochs x two stages land on the same covariate row
    ## and heavily overplot when drawn at a single y. The dodge separates epochs
    ## into their own sub-rows while keeping each epoch's before/after pair on
    ## one line, so the shrink toward zero is still read horizontally.
    geom_point(
        size = 1.5,
        alpha = 0.9,
        stroke = 0.6,
        position = position_dodge(width = 0.7)
    ) +
    facet_wrap(~policy, ncol = 2) +
    scale_colour_viridis_d(option = "D", end = 0.9, name = "Epoch") +
    scale_shape_manual(
        values = c("Before weighting" = 1, "After weighting" = 16),
        name = NULL
    ) +
    ## A little extra room on the left so the solid line at 0 is not clipped
    ## by the panel edge.
    scale_x_continuous(expand = expansion(mult = c(0.04, 0.08))) +
    ## Shape is the contrast the reader must not miss, so give it its own row
    ## above the epoch ramp and draw its keys in black — coloured keys would
    ## imply the shape legend also encodes epoch.
    guides(
        shape = guide_legend(
            order = 1,
            override.aes = list(colour = "black", size = 2)
        ),
        colour = guide_legend(order = 2, override.aes = list(size = 2))
    ) +
    labs(x = "Absolute standardised mean difference", y = NULL) +
    theme_ms() +
    theme(
        legend.position = "bottom",
        legend.box = "vertical",
        legend.box.spacing = unit(4, "pt"),
        legend.spacing.y = unit(1, "pt"),
        axis.text.y = element_text(size = 7)
    )
ggsave(
    file.path(FIGDIR, "figS4_love_policy.png"),
    fs2,
    width = 180,
    height = 165,
    units = "mm",
    dpi = 400
)

# ---------------------------------------------------------------------------
# Per-territory decomposition (per_territory_att.png) (RANK AND PLOT ONLY — do not test)
# ---------------------------------------------------------------------------
## These intervals are conditioned on the territory having been drawn and are
## anti-conservative; multiplicity across ~50 territories is severe. Plotted as a
## ranked decomposition of the pooled effect, deliberately without significance
## marking, so they cannot be read as per-country tests.
pt <- read.csv(
    file.path(
        "analysis",
        "att_cutting_restrict2",
        "per_territory_effects.csv"
    ),
    stringsAsFactors = FALSE
)
pt <- pt[order(pt$estimate), ]
pt$iso_ter1 <- factor(pt$iso_ter1, levels = pt$iso_ter1)
pooled <- pol$cutting_restrict2$overall_effect$estimate

fs3 <- ggplot(pt, aes(x = estimate, y = iso_ter1)) +
    geom_vline(
        xintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_vline(xintercept = pooled, colour = COL_NEG, linewidth = 0.5) +
    geom_linerange(
        aes(xmin = ci_low, xmax = ci_high, alpha = !thin),
        colour = "grey55",
        linewidth = 0.4
    ) +
    geom_point(aes(alpha = !thin), size = 1.3, colour = "grey20") +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
    ## A handful of thin territories have intervals orders of magnitude wider than
    ## the rest; without clipping they compress every other territory into a sliver.
    coord_cartesian(xlim = c(-4, 1)) +
    labs(
        x = "Change in loss (pp per epoch)",
        y = NULL,
        title = "Per-territory decomposition of the pooled effect",
        subtitle = "Green line = pooled ATT; faded = <30 treated cells (largely model extrapolation).\nAxis clipped at -4 pp; some thin-territory intervals extend beyond.\nRank only — these are NOT independent country tests.",
        caption = NULL
    ) +
    theme_ms() +
    theme(
        axis.text.y = element_text(size = 5.5),
        plot.subtitle = element_text(size = 7, colour = "grey30")
    )
ggsave(
    file.path(FIGDIR, "per_territory_att.png"),
    fs3,
    width = 130,
    height = 165,
    units = "mm",
    dpi = 400
)

cat("Figures written to", FIGDIR, "\n")
cat(paste(" -", list.files(FIGDIR, pattern = "\\.png$")), sep = "\n")
