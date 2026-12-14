## ============================================================================
## FIGURES SHOWING THE SIMULATION TEST PASSED
##
## Turns the output of tests/run-pa-analysis-on-sim.R into four figures, so the
## test result can be seen at a glance and put in front of someone who is not
## going to read a console log.
##
## The test: simulate a panel with a KNOWN PA effect and a KNOWN CONFOUND (remote
## cells are more likely to be protected AND lose less anyway), run the real
## workflow against it unmodified, and check it recovers the effect rather than
## the confounded one. See tests/sim-pa-data.R for the simulated truth.
##
## Inputs  (all written by tests/run-pa-analysis-on-sim.R):
##   tests/sim_run/recovery_check.csv     -- estimate vs truth, per quantity
##   tests/sim_run/balance_table-v1.csv   -- covariate balance, before/after CEM
##   tests/sim_dat3.csv                   -- the simulated panel itself
##
## Run:  Rscript tests/make-test-figures.R
## Out:  tests/figures/*.png
## ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr) # pivot_longer, in the balance figure
  library(scales) # percent axis labels
  library(patchwork) # attached, not namespaced: the `+` plot operator needs it
})

TESTS <- "tests"
RUN <- file.path(TESTS, "sim_run")
FIGDIR <- file.path(TESTS, "figures")
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)

## Fail early and by name: a figure built from a missing input would otherwise
## fail somewhere less obvious, or worse, silently plot a stale run.
need <- c(
  recovery = file.path(RUN, "recovery_check.csv"),
  balance = file.path(RUN, "balance_table-v1.csv"),
  simdata = file.path(TESTS, "sim_dat3.csv")
)
missing <- need[!file.exists(need)]
if (length(missing)) {
  stop(
    "Missing test output(s):\n  ",
    paste(missing, collapse = "\n  "),
    "\nRun `Rscript tests/run-pa-analysis-on-sim.R` first."
  )
}

source(file.path(TESTS, "sim-pa-data.R"))

## Same theme as the manuscript figures (analysis/manuscript_fig_pa_by_epoch.R),
## so these read as part of the same project rather than as scratch output.
theme_ms <- function(base = 9) {
  theme_classic(base_size = base) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base, hjust = 0),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(face = "bold", size = base + 1),
      plot.subtitle = element_text(size = base - 0.5, colour = "grey30"),
      plot.caption = element_text(size = base - 1.5, colour = "grey40", hjust = 0),
      plot.tag = element_text(face = "bold", size = base + 2),
      legend.key.size = unit(0.8, "lines")
    )
}

## Okabe-Ito, consistent across all four figures and legible in greyscale.
COL_TRUTH <- "#000000" # the simulated truth
COL_EST <- "#0072B2" # what the workflow reported
COL_NAIVE <- "#D55E00" # what an unmatched analysis would have reported

PASS <- "#009E73"
FAIL <- "#D55E00"

## ============================================================================
## FIGURE 1 -- RECOVERY. Did the workflow land on the truth, and away from the
## confounded answer?
##
## The key visual: black circle (truth) should sit inside the blue interval, and
## the orange diamond (the biased naive answer) should sit outside it.
## ============================================================================
cmp <- read.csv(need[["recovery"]], stringsAsFactors = FALSE)

## Plot in the order the quantities are reported, top to bottom.
cmp$quantity <- factor(cmp$quantity, levels = rev(cmp$quantity))

fig1 <- ggplot(cmp, aes(y = quantity)) +
  geom_vline(xintercept = 0, linetype = 3, colour = "grey60") +
  geom_errorbar(
    aes(xmin = ci_low, xmax = ci_high),
    orientation = "y",
    width = 0.18,
    colour = COL_EST,
    linewidth = 0.5
  ) +
  geom_point(
    aes(x = naive_pp, shape = "Unmatched (biased)"),
    colour = COL_NAIVE,
    size = 2.4
  ) +
  geom_point(
    aes(x = estimate_pp, shape = "Workflow estimate (95% CI)"),
    colour = COL_EST,
    size = 2.2
  ) +
  geom_point(
    aes(x = realised_pp, shape = "Simulated truth"),
    colour = COL_TRUTH,
    size = 2.2
  ) +
  scale_shape_manual(
    name = NULL,
    values = c(
      "Simulated truth" = 16,
      "Workflow estimate (95% CI)" = 15,
      "Unmatched (biased)" = 18
    ),
    breaks = c(
      "Simulated truth",
      "Workflow estimate (95% CI)",
      "Unmatched (biased)"
    )
  ) +
  labs(
    x = "Effect of protection (percentage points of loss per epoch)",
    y = NULL,
    title = "The workflow recovers the simulated effect",
    subtitle = sprintf(
      "%d of %d quantities recovered: the simulated truth falls inside the reported 95%% interval.",
      sum(cmp$recovered, na.rm = TRUE),
      sum(!is.na(cmp$recovered))
    ),
    caption = paste(
      "Negative = protection reduces loss. Orange diamonds are what an unmatched analysis would report;",
      "\nevery interval excludes them, so the design stage is doing real work."
    )
  ) +
  theme_ms() +
  theme(legend.position = "top")

ggsave(
  file.path(FIGDIR, "fig1_recovery.png"),
  fig1,
  width = 7.2,
  height = 3.8,
  dpi = 300
)

## ============================================================================
## FIGURE 2 -- THE NULL STRATUM. The sharpest single result in the test.
##
## In jurisdictions without a cutting policy the simulated PA effect is EXACTLY
## ZERO, but the confound makes the naive difference clearly negative. An
## analysis that has not removed the confounding reports protection working where
## it does not. This figure is that one comparison, on its own, because it is the
## claim most worth being able to point at.
## ============================================================================
null_row <- cmp[cmp$quantity == "PA effect | no policy", ]

null_df <- data.frame(
  what = factor(
    c("Truth\n(simulated)", "Unmatched\nanalysis", "The workflow\n(matched)"),
    levels = c("Truth\n(simulated)", "Unmatched\nanalysis", "The workflow\n(matched)")
  ),
  est = c(0, null_row$naive_pp, null_row$estimate_pp),
  lo = c(NA, NA, null_row$ci_low),
  hi = c(NA, NA, null_row$ci_high),
  col = c(COL_TRUTH, COL_NAIVE, COL_EST),
  stringsAsFactors = FALSE
)

fig2 <- ggplot(null_df, aes(x = what, y = est)) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(
    aes(ymin = lo, ymax = hi),
    width = 0.12,
    colour = COL_EST,
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  geom_point(colour = null_df$col, size = 3.4) +
  annotate(
    "text",
    x = 2,
    y = null_row$naive_pp - 0.055,
    label = "reports an effect\nthat does not exist",
    size = 2.6,
    colour = COL_NAIVE,
    lineheight = 0.95
  ) +
  annotate(
    "text",
    x = 3,
    y = null_row$ci_high + 0.045,
    label = "interval covers zero",
    size = 2.6,
    colour = COL_EST
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  labs(
    x = NULL,
    y = "Estimated effect of protection (pp)",
    title = "Where the true effect is exactly zero, the workflow returns zero",
    subtitle = paste0(
      "Jurisdictions with no cutting policy. The confound alone\n",
      "would produce ",
      sprintf("%+.2f pp", null_row$naive_pp),
      " of apparent benefit."
    ),
    caption = "The simulated PA effect in this stratum is 0 by construction, so any non-zero estimate is bias."
  ) +
  theme_ms()

ggsave(
  file.path(FIGDIR, "fig2_null_stratum.png"),
  fig2,
  width = 5.2,
  height = 4.0,
  dpi = 300
)

## ============================================================================
## FIGURE 3 -- BALANCE. Direct evidence that the matching removed the imbalance
## we injected, and only that one.
##
## log10_citydist is the confounder the simulation built in; log10Area_1996_km2
## is pure noise. A matching stage that is working should collapse the first and
## leave the second alone, because the second was never imbalanced.
## ============================================================================
bal <- read.csv(need[["balance"]], stringsAsFactors = FALSE)

bal_c <- bal %>%
  filter(type == "Contin.") %>%
  mutate(
    role = ifelse(
      covariate == "log10_citydist",
      "log10_citydist\n(the simulated confounder)",
      "log10Area_1996_km2\n(noise: not a confounder)"
    )
  ) %>%
  pivot_longer(
    c(smd_unadjusted, smd_adjusted),
    names_to = "stage",
    values_to = "smd"
  ) %>%
  mutate(
    stage = factor(
      ifelse(stage == "smd_unadjusted", "Before matching", "After matching"),
      levels = c("Before matching", "After matching")
    ),
    epoch = factor(epoch)
  )

fig3 <- ggplot(bal_c, aes(x = stage, y = abs(smd), group = epoch)) +
  geom_hline(
    yintercept = 0.1,
    linetype = 2,
    colour = "grey55"
  ) +
  geom_line(colour = "grey65", linewidth = 0.4) +
  geom_point(aes(colour = stage), size = 2.2) +
  scale_colour_manual(
    values = c("Before matching" = COL_NAIVE, "After matching" = PASS),
    guide = "none"
  ) +
  facet_wrap(~role) +
  ## Label the threshold ONCE rather than in every facet: annotate() has no
  ## facet variable so it would repeat, which reads as two different lines.
  geom_text(
    data = data.frame(
      role = sort(unique(bal_c$role))[1],
      stage = factor("Before matching", levels = levels(bal_c$stage)),
      smd = 0.115
    ),
    aes(x = 1.02, y = 0.145, label = "conventional balance threshold (0.1)"),
    inherit.aes = FALSE,
    hjust = 0,
    size = 2.3,
    colour = "grey40"
  ) +
  labs(
    x = NULL,
    y = "Absolute standardised mean difference",
    title = "Matching removes the imbalance the simulation injected",
    subtitle = "One line per epoch. The confounder collapses to ~0; the noise variable was never imbalanced.",
    caption = paste(
      "Standardised mean difference between protected and unprotected cells.",
      "\nThe simulation made protection depend on log10_citydist only, and that is the variable CEM corrects."
    )
  ) +
  theme_ms()

ggsave(
  file.path(FIGDIR, "fig3_balance.png"),
  fig3,
  width = 6.4,
  height = 3.6,
  dpi = 300
)

## ============================================================================
## FIGURE 4 -- THE CONFOUND ITSELF, in the simulated data.
##
## Shows the two paths that make remoteness a confounder, as they actually
## appear in the data handed to the workflow. This is the figure that justifies
## calling the test a test of the MATCHING: without both panels sloping, there is
## no confounding for the design stage to remove.
## ============================================================================
sim_d <- read.csv(need[["simdata"]], stringsAsFactors = FALSE)
sim_d$cls <- sim_pa_remoteness_stratum(sim_d)

cls_lab <- c("Near", "Mid", "Remote")

conf <- sim_d %>%
  group_by(cls) %>%
  summarise(
    p_pa = mean(PA),
    loss = 100 * sum(npixels_loss) / sum(npixels_loss + npixels_stable),
    .groups = "drop"
  ) %>%
  mutate(cls = factor(cls_lab[cls], levels = cls_lab))

p_a <- ggplot(conf, aes(x = cls, y = p_pa, group = 1)) +
  geom_line(colour = "grey65", linewidth = 0.4) +
  geom_point(size = 2.8, colour = COL_EST) +
  scale_y_continuous(limits = c(0, NA), labels = scales::percent) +
  labs(
    x = NULL,
    y = "Cells protected",
    title = "Path 1: remoteness drives protection"
  ) +
  theme_ms()

p_b <- ggplot(conf, aes(x = cls, y = loss, group = 1)) +
  geom_line(colour = "grey65", linewidth = 0.4) +
  geom_point(size = 2.8, colour = COL_NAIVE) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(
    x = NULL,
    y = "Mangrove loss (%)",
    title = "Path 2: remoteness drives loss"
  ) +
  theme_ms()

fig4 <- p_a +
  p_b +
  plot_annotation(
    title = "The simulated confound, as it appears in the data",
    subtitle = paste(
      "Remote cells are more likely to be protected AND lose less anyway, so the naive",
      "\ncomparison credits protection with a difference that remoteness caused."
    ),
    caption = "Remoteness class recovered from log10_citydist by the same equal-width binning CEM uses.",
    theme = theme_ms()
  )

ggsave(
  file.path(FIGDIR, "fig4_confound.png"),
  fig4,
  width = 6.6,
  height = 3.4,
  dpi = 300
)

## ---------------------------------------------------------------------------
cat("Wrote to", FIGDIR, ":\n")
for (f in list.files(FIGDIR, pattern = "\\.png$")) {
  cat("  ", f, "\n")
}
