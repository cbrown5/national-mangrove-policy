# Compare the expert survey of implementation effectiveness to the per-territory ATTs
# CJ Brown
#
# The per-territory ATTs DECOMPOSE the pooled ATT (see SPEC-AIM1.md §8) and so
# are a single number per territory, not one per epoch. The comparison is
# therefore one panel per policy, not one per policy x year.
#
# Sign convention (SPEC-AIM1.md §10): a NEGATIVE estimate means the policy
# REDUCED mangrove loss. If expert-assessed implementation is doing what we
# expect, the correlation with the ATT should be NEGATIVE (better implementation
# -> more loss avoided).
#
# Caveats carried over from SPEC-AIM1.md §8: per-territory intervals are
# conditional on being drawn in a replicate, are likely too narrow, and must be
# ranked/plotted rather than tested individually. The correlations below are
# descriptive.

rm(list = ls())
library(ggplot2)
library(dplyr)
library(readr)
library(patchwork)
library(ggrepel)

theme_set(theme_classic())

outdir <- "results"
figdir <- "figures"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(figdir, showWarnings = FALSE, recursive = TRUE)

# All four policies. The two cutting policies map to the same expert-survey
# question (cutting_restrict) - it is the only implementation score the survey
# has for cutting, so strict and any cutting restrictions share a predictor.
#
# The per-territory ATTs are POOLED ACROSS EPOCHS (SPEC-AIM1.md §8: they
# decompose the single pooled ATT), so there is one estimate per territory per
# policy and no epoch dimension to facet on. coord2 drops epoch 2001 upstream,
# but that changes which epochs went into its pooled estimate, not the shape of
# the output.
policies <- tibble::tribble(
  ~var_att              , ~var_expert        , ~label                        ,
  "cutting_restrict2"   , "cutting_restrict" , "Cutting restrictions"        ,
  "cutting_medium_high" , "cutting_restrict" , "Strict cutting restrictions" ,
  "national_policy"     , "specific_policy"  , "Specific national policy"    ,
  "coord2"              , "coord"            , "Coordination mechanism"
)

#
# Expert survey is keyed by country NAME; the ATTs are keyed by ISO3
# (ISO_TER1), so join through the project crosswalk.
#
# jurisdiction_data.csv has one row per data-analysis unit (DA_NAME). Overseas
# territories are rolled up to their sovereign in ISO_TER1_modified (e.g.
# French Guiana, Mayotte, Guadeloupe -> FRA), which is the key the ATTs use,
# so several rows collapse to one country. distinct() on the pair we need
# removes those duplicates.
#
crosswalk <- read_csv("data/jurisdiction_data.csv", show_col_types = FALSE) %>%
  select(iso_ter1 = ISO_TER1_modified, Country) %>%
  distinct()

stopifnot(!any(duplicated(crosswalk$iso_ter1)))
stopifnot(!any(duplicated(crosswalk$Country)))

expert_survey <- read_csv(
  "data/2024-08-16_expert-survey-scores-countries_summary.csv",
  show_col_types = FALSE
) %>%
  filter(desktop != "DELETE") %>%
  # the survey spells this one out; the crosswalk uses "&"
  mutate(
    desktop = recode(desktop, "Trinidad and Tobago" = "Trinidad & Tobago")
  ) %>%
  left_join(crosswalk, by = c("desktop" = "Country"))

# Every expert-survey country must resolve to an ISO code, otherwise it would
# silently drop out of the comparison.
if (any(is.na(expert_survey$iso_ter1))) {
  stop(
    "Expert-survey countries missing from data/jurisdiction_data.csv: ",
    paste(expert_survey$desktop[is.na(expert_survey$iso_ter1)], collapse = ", ")
  )
}
stopifnot(!any(duplicated(expert_survey$iso_ter1)))

#
# Correlations and plots, one panel per policy
#

gall <- list()
corrs <- NULL
joined_all <- NULL

for (i in seq_len(nrow(policies))) {
  var_att <- policies$var_att[i]
  var_expert <- policies$var_expert[i]
  message("Policy: ", var_att, "  vs expert score: ", var_expert)

  dtemp <- read_csv(
    file.path(
      "analysis",
      paste0("att_", var_att),
      "per_territory_effects.csv"
    ),
    show_col_types = FALSE
  )

  djoined <- dtemp %>%
    inner_join(
      select(expert_survey, iso_ter1, desktop, all_of(var_expert), n),
      by = "iso_ter1"
    ) %>%
    filter(!is.na(.data[[var_expert]])) %>%
    mutate(
      policy = var_att,
      policy_label = policies$label[i],
      expert_score = var_expert,
      # each policy uses a different expert-score column; copy it to a common
      # name so all policies can be stacked and facetted
      expert_score_value = .data[[var_expert]]
    )

  n_unmatched <- nrow(dtemp) - nrow(djoined)
  message(
    "  ",
    nrow(djoined),
    " of ",
    nrow(dtemp),
    " treated territories have an expert score (",
    n_unmatched,
    " dropped)"
  )
  if (n_unmatched > 0) {
    message(
      "  dropped: ",
      paste(setdiff(dtemp$iso_ter1, djoined$iso_ter1), collapse = ", ")
    )
  }

  joined_all <- bind_rows(joined_all, djoined)

  # Thin territories (SPEC-AIM1.md §8) are near-pure extrapolation - drawn as
  # open points and excluded from the sensitivity correlation below. The shape
  # legend is only worth its space when some territory is actually thin, which
  # is not the case for the current results.
  any_thin <- any(djoined$thin)

  g1 <- ggplot(djoined) +
    aes(x = .data[[var_expert]], y = estimate) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_linerange(
      aes(ymin = ci_low, ymax = ci_high),
      colour = "grey70",
      linewidth = 0.4
    ) +
    geom_point(
      aes(size = n_treated_rows, shape = if (any_thin) thin else NULL),
      alpha = 0.8
    ) +
    geom_text_repel(
      aes(label = iso_ter1),
      size = 2.4,
      colour = "grey30",
      max.overlaps = 20,
      seed = 42
    ) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE) +
    scale_size_continuous(name = "Treated grid cells", range = c(1, 4)) +
    labs(
      x = "Expert survey implementation score",
      y = "ATT (percentage-point change\nin loss per epoch)",
      title = policies$label[i]
    )
  if (any_thin) {
    g1 <- g1 +
      scale_shape_manual(
        values = c(`FALSE` = 16, `TRUE` = 1),
        name = "Thin (few treated cells)"
      )
  }
  gall <- c(gall, list(g1))

  # Correlations. Pearson, plus Spearman: the score is a mean of
  # ordinal 1-3 expert ratings, so it is bounded and unevenly spaced rather
  # than interval-scaled, and the rank correlation is the safer read.
  # Reported with and without thin territories (SPEC-AIM1.md §8).
  cor_one <- function(d, subset_label) {
    if (sum(complete.cases(d[[var_expert]], d$estimate)) < 4) {
      return(NULL)
    }
    pe <- cor.test(d[[var_expert]], d$estimate, method = "pearson")
    sp <- suppressWarnings(
      cor.test(d[[var_expert]], d$estimate, method = "spearman")
    )
    data.frame(
      policy = var_att,
      policy_label = policies$label[i],
      expert_score = var_expert,
      subset = subset_label,
      n = nrow(d),
      pearson_r = unname(pe$estimate),
      pearson_df = unname(pe$parameter),
      pearson_ci_low = pe$conf.int[1],
      pearson_ci_high = pe$conf.int[2],
      pearson_p = pe$p.value,
      spearman_rho = unname(sp$estimate),
      spearman_p = sp$p.value
    )
  }

  message("  ", sum(djoined$thin), " of these are thin territories")

  corrs <- bind_rows(
    corrs,
    cor_one(djoined, "all territories"),
    cor_one(filter(djoined, !thin), "excluding thin territories")
  )
}

print(corrs)

write_csv(
  joined_all,
  file.path(outdir, "expert-survey-vs-ATT_joined.csv")
)
write_csv(
  corrs,
  file.path(outdir, "expert-survey-vs-ATT_correlations.csv")
)

#
# Supplementary summary figure: one facet per policy, linear fit with the
# Spearman correlation and p-value annotated in each panel.
#
# Spearman rather than Pearson because the expert score is a mean of ordinal
# 1-3 ratings. The fitted line is an ordinary least-squares fit, shown to
# convey direction and spread - it is not the test being reported.
#
# One facet per policy and no epoch facet: the per-territory ATTs are pooled
# across epochs (SPEC-AIM1.md §8), so there is no per-epoch per-territory
# estimate to plot.

joined_all <- joined_all %>%
  mutate(policy_label = factor(policy_label, levels = policies$label))

# Spearman stats per policy, positioned for annotation in each facet.
stat_labels <- corrs %>%
  filter(subset == "all territories") %>%
  mutate(
    policy_label = factor(policy_label, levels = policies$label),
    label = sprintf(
      "rho == %.2f * ',' ~ italic(p) == %.2f * ',' ~ italic(n) == %d",
      spearman_rho,
      spearman_p,
      n
    )
  )

gsummary <- ggplot(joined_all) +
  aes(x = expert_score_value, y = estimate) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "steelblue",
    fill = "grey85"
  ) +
  geom_point(alpha = 0.75, size = 1.8) +
  geom_text(
    data = stat_labels,
    aes(x = -Inf, y = -Inf, label = label),
    parse = TRUE,
    hjust = -0.08,
    vjust = -0.8,
    size = 2.9,
    inherit.aes = FALSE
  ) +
  facet_wrap(~policy_label, scales = "free_y", nrow = 2) +
  # leave clear space at the bottom of each panel for the stats annotation,
  # which would otherwise overplot points in the sparser facets
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.05))) +
  labs(
    x = "Expert survey implementation score",
    y = "ATT (percentage-point change in loss per epoch)"
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9),
    plot.caption = element_text(hjust = 0, size = 7, colour = "grey30")
  )

ggsave(
  file.path(figdir, "figS13_expert_survey_vs_att.png"),
  plot = gsummary,
  width = 7.5,
  height = 6,
  units = "in",
  dpi = 300
)

gplots <- wrap_plots(gall, ncol = 2) +
  plot_layout(guides = "collect") +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.caption = element_text(hjust = 0, size = 7, colour = "grey30"),
    plot.tag = element_text(face = "bold")
  )

ggsave(
  file.path(figdir, "expert-survey-vs-ATT.png"),
  plot = gplots,
  width = 11,
  height = 5.5,
  units = "in",
  dpi = 300
)

message("Wrote:")
message("  ", file.path(outdir, "expert-survey-vs-ATT_joined.csv"))
message("  ", file.path(outdir, "expert-survey-vs-ATT_correlations.csv"))
message("  ", file.path(figdir, "expert-survey-vs-ATT.png"))
message("  ", file.path(figdir, "figS13_expert_survey_vs_att.png"))
