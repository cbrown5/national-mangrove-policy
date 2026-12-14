## Falsification check by epoch — the switcher-only within-territory contrast,
## estimated separately for each epoch instead of pooled into a single number.
##
## WHY THIS EXISTS
## ---------------
## sensitivity's D2 check reports ONE within-territory coefficient per
## policy. That answers "does the protective effect survive territory fixed
## effects?" but hides whether it survives in every epoch or rests on one. This
## figure re-fits the same model with a treat x epoch interaction and plots the
## per-epoch contrast.
##
## Effects are estimated on the model's own LOG-ODDS scale (the link scale) via
## easystats/modelbased, then exponentiated so the y-axis is multiplicative: 1 =
## no effect, 0.5 = loss odds halved. Because mangrove loss is rare (~0.1% of
## pixels per epoch) the odds ratio and the risk ratio are numerically almost
## identical here, so this reads as a risk ratio for practical purposes. The
## CIs are exponentiated from the link scale rather than computed on the ratio
## scale, so they are asymmetric about the point estimate, as they should be.
##
## MODEL — identical to D2 in analysis/sensitivity/analysis.R except
## for the interaction:
##   feglm(loss_w ~ treat * yr + lag_loss_prop | ISO_TER1 + year,
##         family = quasibinomial(), weights = npl + nps, cluster = ~ISO_TER1)
##
## WHY 2016 IS ABSENT. Among switchers, every territory is treated by 2016 and
## none is treated in 1996, so neither epoch contains a within-epoch contrast.
## fixest drops the 2016 interaction for collinearity. This is a property of the
## switcher-only design, not a data problem: the identifying variation only
## exists in the epochs where switchers are still mixed.
##
## Run:  Rscript analysis/manuscript_fig_falsification_epoch.R
## Out:  figures/figS11_falsification_by_epoch.png

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(fixest)
    library(modelbased)
})

FIGDIR <- "figures"
dir.create(FIGDIR, showWarnings = FALSE)

## Theme and palette copied from manuscript_figures.R so this runs standalone.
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

## On a multiplicative scale the null is 1, not 0.
sig_col <- function(lo, hi) {
    ifelse(hi < 1, COL_NEG, ifelse(lo > 1, COL_POS, COL_NUL))
}

POLICIES <- c("cutting_restrict2", "cutting_medium_high")
POL_LAB <- c(
    cutting_restrict2 = "Any cutting restriction",
    cutting_medium_high = "Strict cutting restriction"
)

## ---------------------------------------------------------------------------
## Territory-year panel. Mirrors ter_ye in sensitivity/analysis.R:
## treatment is assigned at territory level, so that is the unit of analysis.
## ---------------------------------------------------------------------------
d_raw <- read.csv(file.path("data", "dat3.csv"), stringsAsFactors = FALSE)

build_panel <- function(treat_var) {
    d_raw %>%
        group_by(ISO_TER1, year) %>%
        summarise(
            treat = first(.data[[treat_var]]),
            npl = sum(npixels_loss, na.rm = TRUE),
            nps = sum(npixels_stable, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        mutate(loss = npl / (npl + nps)) %>%
        arrange(ISO_TER1, year) %>%
        group_by(ISO_TER1) %>%
        mutate(lag_loss_prop = lag(loss)) %>%
        ungroup()
}

fit_by_epoch <- function(treat_var) {
    ter <- build_panel(treat_var)

    ## Switchers only: territories that change policy status at some point are
    ## the only ones carrying within-territory identifying variation.
    sw <- ter %>%
        group_by(ISO_TER1) %>%
        filter(n_distinct(treat) > 1) %>%
        pull(ISO_TER1) %>%
        unique()

    ## Epochs with no within-epoch contrast among switchers are dropped up front
    ## rather than left for fixest to discard silently for collinearity.
    fe <- ter %>%
        filter(ISO_TER1 %in% sw, !is.na(lag_loss_prop)) %>%
        mutate(loss_w = npl / (npl + nps), yr = factor(year), wt = npl + nps)

    mixed <- fe %>%
        group_by(year) %>%
        summarise(n_lev = n_distinct(treat), .groups = "drop") %>%
        filter(n_lev > 1) %>%
        pull(year)
    dropped <- setdiff(sort(unique(fe$year)), mixed)

    fe <- fe %>%
        filter(year %in% mixed) %>%
        mutate(yr = droplevels(factor(year)))

    m <- feglm(
        loss_w ~ treat * yr + lag_loss_prop | ISO_TER1 + year,
        data = fe,
        family = quasibinomial(),
        weights = fe$wt,
        cluster = ~ISO_TER1
    )

    ## Contrast treated vs untreated within each epoch, ON THE LINK SCALE, then
    ## exponentiate. Taking the contrast on the link scale and exponentiating is
    ## what makes the result multiplicative and the CI asymmetric; contrasting on
    ## the response scale would give a difference in proportions instead.
    ct <- estimate_contrasts(
        m,
        contrast = "treat",
        by = "yr",
        predict = "link",
        backend = "marginaleffects"
    ) |>
        as.data.frame()

    n_ter <- fe %>%
        group_by(yr) %>%
        summarise(
            n = n_distinct(ISO_TER1),
            n_treat = sum(treat == 1),
            .groups = "drop"
        )

    data.frame(
        policy = unname(POL_LAB[treat_var]),
        epoch = as.integer(as.character(ct$yr)),
        ratio = exp(ct$Difference),
        lo = exp(ct$CI_low),
        hi = exp(ct$CI_high),
        p = ct$p,
        stringsAsFactors = FALSE
    ) %>%
        left_join(
            n_ter %>%
                mutate(epoch = as.integer(as.character(yr))) %>%
                select(epoch, n, n_treat),
            by = "epoch"
        ) %>%
        mutate(dropped_epochs = paste(dropped, collapse = ", "))
}

res <- bind_rows(lapply(POLICIES, fit_by_epoch))
res$policy <- factor(res$policy, levels = unname(POL_LAB[POLICIES]))
res$col <- sig_col(res$lo, res$hi)
res$lab <- sprintf("%.2f", res$ratio)

## Console echo so the plotted numbers can be checked without opening the PNG.
cat("\n---- Within-territory contrast by epoch (odds ratio, 95% CI) ----\n")
for (i in seq_len(nrow(res))) {
    with(
        res[i, ],
        cat(sprintf(
            "  %-28s %d: %.3f [%.3f, %.3f]  p = %.4f  (%d territories, %d treated)\n",
            policy,
            epoch,
            ratio,
            lo,
            hi,
            p,
            n,
            n_treat
        ))
    )
}
cat(
    "  epochs without a within-epoch contrast among switchers:",
    unique(res$dropped_epochs),
    "\n\n"
)

## ---------------------------------------------------------------------------
## Plot. Log y-axis: on a multiplicative scale a halving and a doubling should
## be equal visual distances from the null.
## ---------------------------------------------------------------------------
p_fig <- ggplot(res, aes(x = factor(epoch), y = ratio)) +
    geom_hline(
        yintercept = 1,
        linetype = 2,
        colour = "grey40",
        linewidth = 0.3
    ) +
    geom_linerange(aes(ymin = lo, ymax = hi, colour = col), linewidth = 0.6) +
    geom_point(aes(colour = col), size = 2.2) +
    geom_text(aes(label = lab), nudge_x = 0.19, size = 2.2, colour = "grey30") +
    geom_text(
        aes(y = Inf, label = sprintf("%d/%d", n_treat, n)),
        vjust = 1.4,
        size = 1.9,
        colour = "grey55"
    ) +
    scale_colour_identity() +
    scale_y_log10(
        breaks = c(0.2, 0.5, 1, 2, 5),
        labels = c("0.2", "0.5", "1", "2", "5")
    ) +
    ## Limits come from the data so no interval is ever clipped: a truncated CI
    ## would understate how little the 4-territory 2001 epoch actually says.
    coord_cartesian(ylim = c(min(res$lo) * 0.85, max(res$hi) * 1.35)) +
    facet_wrap(~policy) +
    labs(
        x = "Epoch (start year)",
        y = "Ratio of loss \n policy vs no policy"
    ) +
    theme_ms() +
    theme(
        plot.subtitle = element_text(
            size = 7,
            colour = "grey30",
            lineheight = 1.2
        ),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25)
    )

out <- file.path(FIGDIR, "figS11_falsification_by_epoch.png")
ggsave(out, p_fig, width = 180, height = 85, units = "mm", dpi = 400)
cat("Wrote", out, "\n")
