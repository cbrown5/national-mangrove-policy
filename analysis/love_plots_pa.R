## ============================================================================
## Love plot for the PA analysis: covariate balance before vs after the
## within-territory CEM match, one facet panel per epoch.
##
## Built entirely from the `balance_table-v1.csv` that
## analysis/pa_cem/analysis.R already writes from its
## POINT-ESTIMATE match. Nothing here refits a model or touches the
## bootstrap replicates — as with the policy love plots, individual replicates
## are never diagnosed, only the overall balance that the reported estimate
## rests on. So this is cheap to re-run on its own.
##
## Deliberately a separate script rather than an addition to analysis.R: that
## script is a ~100-minute bootstrap run, and a figure that only needs a CSV
## should not be hostage to it.
##
## Two ways in:
##   * Rscript analysis/love_plots_pa.R
##   * source() it and call love_plot_pa(), which the PA analysis script can
##     do at the end of a run to refresh the figure with its own results.
##
## Out: figures/figS5_love_pa.png
##
## STYLE NOTE: kept deliberately consistent with love_plots_by_epoch.R (same
## colours, thresholds, ordering rule, panel sizing) so the PA and policy
## balance figures read as one pair in the supplement. The ONE substantive
## difference is that this design MATCHES rather than WEIGHTS, so the legend
## says "matching" and there is no ESS to report.
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


`%||%` <- function(a, b) if (is.null(a)) b else a

## Covariate names in the balance table are raw column names, including dummy
## expansions of the geomorphic class and the prior-loss factor. Left as-is
## they are cryptic in a figure, so tidy them to display labels.
tidy_cov <- function(x) {
  x <- gsub("^log10_citydist$", "Distance to city (log10)", x)
  x <- gsub("^log10Area_1996_km2$", "Mangrove area 1996 (log10)", x)
  x <- gsub("^Class\\.x_OpenCoast$", "Typology: open coast", x)
  x <- gsub("^Class\\.x_", "Typology: ", x)
  x <- gsub("^prior_loss_cat_none$", "Prior loss: none", x)
  x <- gsub("^prior_loss_cat_low$", "Prior loss: low", x)
  x <- gsub("^prior_loss_cat_high$", "Prior loss: high", x)
  x
}

COL_BEFORE <- "#b2182b"
COL_AFTER <- "#1738ca"

## The conventional balance threshold. The 0.25 reporting gate from the policy
## workflow is NOT drawn here: that gate is a propensity-weighting standard,
## and CEM guarantees SMD <= the coarsening bin width by construction, so the
## relevant question is only whether the residual imbalance clears 0.1.
SMD_THRESHOLD <- 0.1

love_plot_pa <- function(
  bal_path = NULL,
  out_path = NULL,
  quiet = FALSE
) {
  bal_path <- bal_path %||%
    file.path(
      "analysis",
      "pa_cem",
      "balance_table-v1.csv"
    )
  out_path <- out_path %||% file.path("figures", "figS5_love_pa.png")

  if (!file.exists(bal_path)) {
    if (!quiet) {
      cat("  (no balance table at", bal_path, "— skipping)\n")
    }
    return(invisible(NULL))
  }

  bal <- read.csv(bal_path, stringsAsFactors = FALSE)

  bal_l <- bal |>
    pivot_longer(
      c(smd_unadjusted, smd_adjusted),
      names_to = "stage",
      values_to = "smd"
    ) |>
    mutate(
      stage = ifelse(
        stage == "smd_unadjusted",
        "Before matching",
        "After matching"
      ),
      stage = factor(stage, levels = c("Before matching", "After matching")),
      covariate = tidy_cov(covariate),
      ## Epochs are 5-year windows labelled by their start year, so 2001
      ## covers 2001-2005. Label the window, not the bare start year.
      epoch = paste0(epoch, "–", epoch + 4L)
    )

  ## Order covariates by worst pre-match imbalance across epochs, so the same
  ## row order holds in every panel and the eye lands on the covariates the
  ## matching had most work to do.
  ord <- bal_l |>
    filter(stage == "Before matching") |>
    group_by(covariate) |>
    summarise(m = max(abs(smd), na.rm = TRUE), .groups = "drop") |>
    arrange(m)
  bal_l$covariate <- factor(bal_l$covariate, levels = ord$covariate)

  n_epoch <- length(unique(bal_l$epoch))
  n_cov <- nlevels(bal_l$covariate)

  p <- ggplot(
    bal_l,
    aes(x = abs(smd), y = covariate, colour = stage, shape = stage)
  ) +
    geom_vline(
      xintercept = SMD_THRESHOLD,
      linetype = 2,
      colour = "grey45",
      linewidth = 0.35
    ) +
    geom_point(size = 1.8, alpha = 0.85) +
    facet_wrap(~epoch, nrow = 1) +
    scale_colour_manual(
      values = c(
        "Before matching" = COL_BEFORE,
        "After matching" = COL_AFTER
      ),
      name = NULL
    ) +
    scale_shape_manual(
      values = c("Before matching" = 1, "After matching" = 16),
      name = NULL
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.08))) +
    labs(
      title = "Protected area placement: within-territory CEM balance",
      x = "Absolute standardised mean difference",
      y = NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 9),
      axis.text = element_text(colour = "black"),
      axis.text.y = element_text(size = 7),
      plot.title = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.key.size = unit(0.8, "lines"),
      plot.caption = element_text(size = 6.5, colour = "grey35", hjust = 0)
    )

  dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
  ## Size from the panel contents, matching love_plots_by_epoch.R.
  ggsave(
    out_path,
    p,
    width = 45 + 45 * n_epoch,
    height = 60 + 6 * n_cov,
    units = "mm",
    dpi = 400
  )
  if (!quiet) {
    cat("Wrote", out_path, "\n")
    ## Print the worst residual imbalance so a run that silently degrades the
    ## match is visible in the console, not only in the figure.
    worst <- bal_l |>
      filter(stage == "After matching") |>
      slice_max(abs(smd), n = 1)
    cat(sprintf(
      "  Worst residual |SMD| after matching: %.3f (%s, %s)\n",
      abs(worst$smd[1]),
      worst$covariate[1],
      worst$epoch[1]
    ))
  }
  invisible(out_path)
}

## Only run when invoked as a script, so source()ing for the helper does not
## write a figure as a side effect.
if (sys.nframe() == 0L) {
  love_plot_pa()
}
