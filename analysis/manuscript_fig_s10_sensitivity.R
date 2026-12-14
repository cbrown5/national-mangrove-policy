## Figure S10 — sensitivity of the cutting-restriction ATTs to unmeasured confounding.
##
## ONE figure carrying EVERY result the sensitivity workflow produces, so a
## reviewer can audit the confounding argument without opening five files.
##
## Every value plotted here is READ from analysis/sensitivity_<policy>/
## and results/sensitivity_<policy>.json. Nothing is typed in by hand.
##
## Run:  Rscript analysis/manuscript_fig_s10_sensitivity.R
## Out:  figures/figS10_sensitivity.png
##
## PREREQUISITE: run the sensitivity workflow for both policies first, otherwise
## this plots whatever stale outputs happen to be on disk:
##   Rscript analysis/sensitivity/analysis.R cutting_restrict2
##   Rscript analysis/sensitivity/analysis.R cutting_medium_high
##
## LAYOUT is metric-major (A/B = estimate + frontier, C/D = per-epoch E-values and
## tipping points, E = falsification), not policy-major. That puts the E-value and
## the tipping point for the SAME epoch on the SAME row: they encode the same fact
## on two different scales, so a reviewer can see them agree at a glance.

suppressPackageStartupMessages({
    library(jsonlite)
    library(dplyr)
    library(ggplot2)
    library(patchwork)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

## bias_factor() / frontier_rr_y() for panel B. Sourcing is safe: helpers.R is
## pure functions with no side effects (unlike the workflow's analysis.R, which
## runs on load).
source(file.path("analysis", "sensitivity", "helpers.R"))

## Theme and palette are COPIES of manuscript_figures.R lines 47-67, duplicated so
## this script runs standalone — the same pattern manuscript_fig_pa_by_epoch.R uses.
theme_ms <- function(base = 8) {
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

## Share of bootstrap draws above which the ratio-scale CI is treated as an
## artefact. Must match the `ci_artefact` rule in sensitivity/analysis.R
## so this figure stays correct whenever the analysis is re-run.
DEGEN_FRAC <- 0.02

POLICIES <- c("cutting_restrict2", "cutting_medium_high")
## "medium-high" is labelled "strict" throughout the manuscript.
POL_LAB <- c(
    cutting_restrict2 = "Any cutting restriction",
    cutting_medium_high = "Strict cutting restriction"
)

sens <- lapply(POLICIES, function(p) {
    fromJSON(file.path("results", paste0("sensitivity_", p, ".json")))
})
names(sens) <- POLICIES

## Fail loudly rather than silently plotting a stale dose_response row.
for (p in POLICIES) {
    checks <- names(sens[[p]]$falsification)
    if (!setequal(checks, "within_territory")) {
        stop(
            "Unexpected falsification checks for ",
            p,
            ": ",
            paste(checks, collapse = ", "),
            "\nRe-run analysis/sensitivity/analysis.R for this policy."
        )
    }
}

pol_factor <- function(x) {
    factor(unname(POL_LAB[x]), levels = unname(POL_LAB[POLICIES]))
}

## Epoch rows read bottom-to-top with Pooled on top, so reverse the level order:
## ggplot's discrete y-axis puts the first level at the bottom.
## Desired reading order, top of panel downwards. ggplot puts the FIRST factor
## level at the bottom of a discrete y-axis, so the levels are reversed here —
## once, in one place, so panels C and D can never drift out of step.
EPOCH_ORDER <- c("Pooled", "2001", "2006", "2011", "2016")
epoch_factor <- function(scope, epoch) {
    lab <- ifelse(scope == "overall", "Pooled", as.character(epoch))
    factor(lab, levels = rev(EPOCH_ORDER))
}

## Every panel that puts epochs on the y-axis shares this scale. Layers built
## from a data subset would otherwise each derive their own level ordering (a
## subset can be missing a level entirely), so panels C and D could silently
## disagree about which row is which. Setting limits explicitly pins the order.
scale_y_epoch <- function() {
    scale_y_discrete(limits = rev(EPOCH_ORDER), drop = FALSE)
}

bind_policies <- function(extract) {
    bind_rows(lapply(POLICIES, function(p) {
        d <- extract(sens[[p]])
        d$policy <- pol_factor(p)
        d
    }))
}

# ---------------------------------------------------------------------------
# A. Bias-adjusted intervals (pooled). Adapted from manuscript_figures.R:305-321.
# ---------------------------------------------------------------------------
ba <- bind_policies(function(s) s$bias_adjusted_overall)

tip_overall <- bind_policies(function(s) {
    tp <- s$tipping_points
    tp[tp$scope == "overall", c("tipping_bias_pp", "tipping_frac_of_att")]
})
tip_overall$lab <- sprintf(
    "tips at %.3f pp\n(%.0f%% of effect)",
    tip_overall$tipping_bias_pp,
    100 * tip_overall$tipping_frac_of_att
)

pA <- ggplot(ba, aes(x = bias_pp)) +
    geom_hline(
        yintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_ribbon(aes(ymin = ci_low, ymax = ci_high), fill = "grey85") +
    geom_line(aes(y = est_pp), colour = COL_NEG, linewidth = 0.6) +
    geom_vline(
        data = tip_overall,
        aes(xintercept = tipping_bias_pp),
        linetype = 3,
        colour = COL_POS,
        linewidth = 0.5
    ) +
    geom_text(
        data = tip_overall,
        aes(x = tipping_bias_pp, y = 0.30, label = lab),
        hjust = -0.06,
        size = 1.9,
        colour = COL_POS,
        lineheight = 0.95
    ) +
    facet_wrap(~policy) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    labs(
        x = "Assumed confounding bias (pp)",
        y = "Bias-adjusted ATT (pp)",
        title = "A"
    ) +
    theme_ms() +
    theme(axis.title.y = element_text(margin = margin(r = 2)))

# ---------------------------------------------------------------------------
# B. Confounder-strength frontier (pooled). Gives the E-value a geometry.
# ---------------------------------------------------------------------------
## Curve = (RR_treatment, RR_outcome) pairs that exactly nullify the pooled CI.
## Anything above a curve is more than strong enough to overturn that result.
RR_MAX <- 6
frontier <- bind_rows(lapply(POLICIES, function(p) {
    ev <- sens[[p]]$evalues
    e <- ev$evalue_ci[ev$scope == "overall"]
    if (!is.finite(e)) {
        return(NULL)
    }
    bf <- bias_factor(e, e)
    if (!is.finite(bf) || bf <= 1) {
        return(NULL)
    }
    g <- data.frame(rr_t = seq(bf + 1e-6, RR_MAX, length.out = 400))
    g$rr_y <- frontier_rr_y(g$rr_t, bf)
    g <- g[is.finite(g$rr_y) & g$rr_y <= RR_MAX, ]
    g$policy <- pol_factor(p)
    g$evalue <- e
    g
}))
ev_marks <- frontier |>
    group_by(policy) |>
    summarise(evalue = first(evalue), .groups = "drop")
ev_marks$lab <- sprintf("E = %.2f", ev_marks$evalue)

pB <- ggplot(frontier, aes(rr_t, rr_y, colour = policy)) +
    geom_line(linewidth = 0.7) +
    geom_point(
        data = ev_marks,
        aes(x = evalue, y = evalue, colour = policy),
        shape = 4,
        size = 2.4,
        stroke = 1.0,
        inherit.aes = FALSE
    ) +
    geom_text(
        data = ev_marks,
        aes(x = evalue, y = evalue, label = lab, colour = policy),
        hjust = -0.25,
        vjust = -0.6,
        size = 1.9,
        inherit.aes = FALSE,
        show.legend = FALSE
    ) +
    scale_colour_manual(
        values = setNames(c(COL_NUL, COL_NEG), unname(POL_LAB[POLICIES])),
        name = NULL
    ) +
    coord_cartesian(xlim = c(1, RR_MAX), ylim = c(1, RR_MAX)) +
    labs(
        x = "Confounder association with uptake (RR)",
        y = "Confounder association\nwith loss (RR)",
        title = "B"
    ) +
    theme_ms() +
    theme(
        legend.position = "bottom",
        legend.margin = margin(t = -4),
        plot.title = element_text(face = "bold", size = 9)
    )

# ---------------------------------------------------------------------------
# C. E-values by epoch (risk-ratio scale, log axis).
# ---------------------------------------------------------------------------
ev <- bind_policies(function(s) s$evalues)
ev$ep <- epoch_factor(ev$scope, ev$epoch)
## An E-value CI is suppressed (NA) where the ratio CI bound is a numerical
## artefact. That is a DELIBERATE omission, not missing data, so it gets its own
## glyph at the null rather than a silent gap.
ev$ci_suppressed <- is.na(ev$evalue_ci)
## The point estimate itself is unreliable where many draws collapsed; draw it
## weaker rather than letting the largest, least trustworthy value dominate.
ev$degen <- ev$frac_draws_degenerate > DEGEN_FRAC

EV_BREAKS <- c(1, 2, 5, 10, 20, 40)

pC <- ggplot(ev, aes(y = ep)) +
    geom_vline(
        xintercept = 1,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    ## Range from "enough to shift the interval" to "enough to shift the point".
    geom_linerange(
        data = dplyr::filter(ev, !ci_suppressed),
        aes(xmin = evalue_ci, xmax = evalue_point),
        colour = "grey55",
        linewidth = 0.5
    ) +
    geom_point(
        data = dplyr::filter(ev, !ci_suppressed),
        aes(x = evalue_ci),
        shape = 21,
        fill = "white",
        colour = COL_NEG,
        size = 1.7,
        stroke = 0.6
    ) +
    geom_point(
        aes(x = evalue_point, alpha = degen),
        colour = COL_NEG,
        size = 1.9
    ) +
    ## Cross at the null = CI-based E-value not estimable.
    geom_point(
        data = dplyr::filter(ev, ci_suppressed),
        aes(x = 1),
        shape = 4,
        colour = "grey45",
        size = 1.7,
        stroke = 0.7
    ) +
    scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.45), guide = "none") +
    scale_x_log10(
        breaks = EV_BREAKS,
        labels = EV_BREAKS,
        minor_breaks = NULL,
        expand = expansion(mult = c(0.06, 0.10))
    ) +
    scale_y_epoch() +
    facet_wrap(~policy) +
    labs(
        x = "E-value (risk-ratio scale, log axis)",
        y = NULL,
        title = "C"
    ) +
    theme_ms() +
    theme(
        panel.grid.major.x = element_line(colour = "grey93", linewidth = 0.25)
    )

# ---------------------------------------------------------------------------
# D. Tipping points by epoch (percentage points) — the same fact on the pp scale.
# ---------------------------------------------------------------------------
tp <- bind_policies(function(s) s$tipping_points)
tp$ep <- epoch_factor(tp$scope, tp$epoch)
tp$lab <- ifelse(
    tp$already_null,
    "already null",
    sprintf("%.0f%%", 100 * tp$tipping_frac_of_att)
)

pD <- ggplot(tp, aes(y = ep)) +
    ## already_null rows get NO bar: zero bias is needed because the estimate was
    ## never significant. A zero-length bar would read as "a tiny tipping point".
    geom_segment(
        data = dplyr::filter(tp, !already_null),
        aes(x = 0, xend = tipping_bias_pp, yend = ep),
        colour = COL_POS,
        linewidth = 0.9
    ) +
    geom_point(
        data = dplyr::filter(tp, !already_null),
        aes(x = tipping_bias_pp),
        colour = COL_POS,
        size = 1.8
    ) +
    geom_point(
        data = dplyr::filter(tp, already_null),
        aes(x = 0),
        shape = 1,
        colour = "grey45",
        size = 1.7,
        stroke = 0.6
    ) +
    geom_text(
        aes(
            x = tipping_bias_pp,
            label = lab,
            fontface = ifelse(already_null, "italic", "plain")
        ),
        hjust = 0,
        nudge_x = 0.004,
        size = 1.9,
        colour = "grey30"
    ) +
    ## Explicit breaks: the default picked a 0.15 tick that collided with the
    ## neighbouring facet's 0.00 label.
    scale_x_continuous(
        breaks = c(0, 0.05, 0.10),
        limits = c(0, 0.132),
        expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_y_epoch() +
    facet_wrap(~policy) +
    labs(
        x = "Tipping-point bias (pp), labelled as % of the effect",
        y = NULL,
        title = "D"
    ) +
    theme_ms()

# ---------------------------------------------------------------------------
# E. Falsification check — QUARANTINED: log-odds, not comparable to anything above.
# ---------------------------------------------------------------------------
CHECK_LAB <- c(
    within_territory = "Switcher-only territory fixed effect"
)

fals <- bind_rows(lapply(POLICIES, function(p) {
    f <- sens[[p]]$falsification
    bind_rows(lapply(names(f), function(k) {
        data.frame(
            policy = pol_factor(p),
            check = unname(CHECK_LAB[k]),
            coef = f[[k]]$coef_logodds,
            se = f[[k]]$se,
            p_value = f[[k]]$p_value,
            stringsAsFactors = FALSE
        )
    }))
}))
fals$check <- factor(fals$check, levels = unname(CHECK_LAB))
fals$lo <- fals$coef - 1.96 * fals$se
fals$hi <- fals$coef + 1.96 * fals$se
## Neutral colour: the cross-check bounds the result, it does not confirm it.
fals$col <- COL_NUL
fals$lab <- sprintf(
    "%.3f, p = %s",
    fals$coef,
    ifelse(
        fals$p_value < 0.001,
        format(fals$p_value, digits = 2, scientific = TRUE),
        sprintf("%.3f", fals$p_value)
    )
)

pE <- ggplot(fals, aes(x = coef, y = policy)) +
    geom_vline(
        xintercept = 0,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = col), linewidth = 0.5) +
    geom_point(aes(colour = col), size = 1.9) +
    geom_text(aes(label = lab), vjust = -1.6, size = 1.85, colour = "grey30") +
    scale_colour_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.10, 0.10))) +
    scale_y_discrete(expand = expansion(add = c(0.55, 0.85))) +
    facet_wrap(~check) +
    labs(
        x = "Coefficient value (log-odds scale)",
        y = NULL,
        title = "E"
    ) +
    theme_ms() +
    theme(
        panel.background = element_rect(fill = "grey97", colour = NA),
        strip.text = element_text(
            face = "plain",
            size = 6.8,
            hjust = 0,
            lineheight = 1.05
        ),
        axis.title.x = element_text(size = 7, face = "italic")
    )

# ---------------------------------------------------------------------------
# Assemble.
# ---------------------------------------------------------------------------

figS10 <- (pA + pB + plot_layout(widths = c(1.15, 1))) /
    pC /
    pD /
    ## Half width: a single facet stretched across the page reads as empty.
    (pE + plot_spacer() + plot_layout(widths = c(1, 1))) +
    plot_layout(heights = c(1.00, 1.05, 1.05, 0.78))

out <- file.path(FIGDIR, "figS10_sensitivity.png")
ggsave(out, figS10, width = 180, height = 200, units = "mm", dpi = 400)
cat("Wrote", out, "\n")
