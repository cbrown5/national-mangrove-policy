## ============================================================================
## Love plots: one figure per POLICY, one facet panel per EPOCH.
##
## Built entirely from the `balance_table.csv` that each analysis/att/analysis.R run
## already writes from its POINT-ESTIMATE propensity fit. Nothing here refits a
## model or touches the bootstrap, so this is cheap to re-run on its own.
##
## Two ways in:
##   * Rscript analysis/love_plots_by_epoch.R                # all four policies
##     Rscript analysis/love_plots_by_epoch.R coord2         # a subset
##   * source() it and call love_plot_by_epoch("coord2"), which is what
##     att/analysis.R does at the end of a run so a policy's figure
##     is refreshed with its own results.
##
## Out: figures/love_<policy>.png
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})


`%||%` <- function(a, b) if (is.null(a)) b else a

POL_LAB <- c(
  cutting_restrict2 = "Any cutting restriction",
  cutting_medium_high = "Medium-high cutting restriction",
  national_policy = "Mangrove-specific policy",
  coord2 = "Coordination mechanism"
)

## Covariate names in the balance tables are raw column names, several of them
## long dummy expansions ("Worldbank_region_Latin America & Caribbean"). Left
## as-is they eat the whole panel width, so tidy them to short display labels.
## Kept consistent with the same helper in manuscript_figures.R.
tidy_cov <- function(x) {
  x <- gsub("^Worldbank_region_", "Region: ", x)
  x <- gsub("^Government_type2_?", "Government type", x)
  x <- gsub("^GDPPC_PPP_CI$", "GDP per capita", x)
  x <- gsub("^Relative_extent$", "Relative mangrove extent", x)
  x <- gsub("^lag_loss_prop$", "Prior-epoch loss", x)
  x <- gsub("^prop\\.score$", "Propensity score", x)
  x
}

COL_BEFORE <- "#b2182b"
COL_AFTER <- "#1b7837"

## The conventional balance threshold, and the reporting gate used by the
## analysis script (balance_smd_max). Both are drawn so a panel can be read
## against the same standard the results JSON is flagged against.
SMD_THRESHOLD <- 0.1
SMD_GATE <- 0.25

love_plot_by_epoch <- function(
  policy,
  bal_path = NULL,
  out_path = NULL,
  quiet = FALSE
) {
  bal_path <- bal_path %||%
    file.path("analysis", paste0("att_", policy), "balance_table.csv")
  out_path <- out_path %||%
    file.path("figures", paste0("love_", policy, ".png"))

  if (!file.exists(bal_path)) {
    if (!quiet) {
      cat("  (no balance table at", bal_path, "— skipping)\n")
    }
    return(invisible(NULL))
  }

  bal <- read.csv(bal_path, stringsAsFactors = FALSE)
  ## Prefer the tidy display label; the CSV's own `policy_label` is the
  ## lower-case sentence fragment the analysis script writes into prose
  ## ("any cutting restrictions"), which reads badly as a title.
  lab <- if (policy %in% names(POL_LAB)) {
    unname(POL_LAB[[policy]])
  } else {
    bal$policy_label[1] %||% policy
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
      stage = factor(stage, levels = c("Before weighting", "After weighting")),
      covariate = tidy_cov(covariate),
      ## Epochs are 5-year windows labelled by their start year, so 2001
      ## covers 2001-2005. Label the window, not the bare start year.
      epoch = paste0(epoch, "\u2013", epoch + 4L)
    )

  ## Order covariates by worst pre-weighting imbalance across epochs, so the
  ## same row order holds in every panel and the eye lands on the covariates
  ## the weighting had most work to do.
  ord <- bal_l |>
    filter(stage == "Before weighting") |>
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
      xintercept = SMD_GATE,
      linetype = 3,
      colour = "grey70",
      linewidth = 0.35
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
        "Before weighting" = COL_BEFORE,
        "After weighting" = COL_AFTER
      ),
      name = NULL
    ) +
    scale_shape_manual(
      values = c("Before weighting" = 1, "After weighting" = 16),
      name = NULL
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.03, 0.08))) +
    labs(
      title = lab,
      x = "Absolute standardised mean difference",
      y = NULL,
      caption = paste0(
        "Dashed line = ", SMD_THRESHOLD,
        " (conventional balance threshold); dotted line = ", SMD_GATE,
        " (reporting gate). Binary and factor covariates are raw differences."
      )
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
  ## Size from the panel contents: width grows with the number of epochs,
  ## height with the number of covariate rows, so a policy missing an epoch
  ## (coord2 2001) is not stretched to fill a fixed canvas.
  ggsave(
    out_path,
    p,
    width = 45 + 45 * n_epoch,
    height = 55 + 6 * n_cov,
    units = "mm",
    dpi = 400
  )
  if (!quiet) {
    cat("Wrote", out_path, "\n")
  }
  invisible(out_path)
}

## Only run the batch when invoked as a script, so source()ing for the helper
## does not fire off every policy.
if (sys.nframe() == 0L) {
  .args <- commandArgs(trailingOnly = TRUE)
  pols <- if (length(.args)) .args else names(POL_LAB)
  unknown <- setdiff(pols, names(POL_LAB))
  if (length(unknown)) {
    stop(
      "Unknown policy: ",
      paste(unknown, collapse = ", "),
      ". Must be one of: ",
      paste(names(POL_LAB), collapse = ", ")
    )
  }
  for (p in pols) {
    love_plot_by_epoch(p)
  }
}
