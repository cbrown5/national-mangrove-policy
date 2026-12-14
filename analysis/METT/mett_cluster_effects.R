## ============================================================================
## DO BETTER-MANAGED PROTECTED AREAS AVERT MORE MANGROVE LOSS?
##
## Models the PA-specific protection effects from
##   analysis/pa_cem/pa_specific_effects.R
## against the METT management-effectiveness clusters (Low / Medium / High),
## controlling for territory.
##
## The response is `effect_logodds`: each PA's own effect of protection on the
## odds of mangrove loss, from the random-slope model in that script. NEGATIVE
## means protection reduced loss, so a NEGATIVE coefficient on a higher METT
## cluster means better-managed PAs avert MORE loss. That sign convention is
## the single easiest thing to misread in this analysis, so every printed
## result below restates it.
##
## ---------------------------------------------------------------------------
## THIS IS A TWO-STAGE ANALYSIS, AND STAGE 2 INHERITS STAGE 1's NOISE.
## The response is an ESTIMATE, not an observed quantity, and its precision
## varies ~60-fold across PAs (SE 0.21 to 1.62; a PA with one matched grid cell
## is barely informative, one with 168 is). Fitting an unweighted model would
## let the noisiest PAs pull the fit as hard as the best-measured ones.
##
## Two things are therefore done throughout:
##   1. INVERSE-VARIANCE WEIGHTS (1 / effect_logodds_se^2) are the primary
##      specification, so each PA counts in proportion to how well its own
##      effect is pinned down.
##   2. The weights are the KNOWN part of the residual variance; glmmTMB still
##      estimates a residual on top, which absorbs genuine between-PA variation
##      in the effect beyond estimation error. That is the intended behaviour —
##      we do not want to assume all spread is measurement error.
##
## A SHRINKAGE CAVEAT THAT CANNOT BE WEIGHTED AWAY. The stage-1 BLUPs are
## shrunk toward the overall mean, and shrunk HARDEST for the PAs with fewest
## grid cells. Shrinkage pulls all clusters toward a common value, so it biases
## the cluster contrasts TOWARD ZERO. Any effect found here is therefore
## conservative; a null is less informative, because heavy shrinkage could
## manufacture one. The >=5 grid cell sensitivity fit below is the check on
## this: those PAs are shrunk least.
## ============================================================================

set.seed(20260810)

dir_out <- "analysis/METT"
eff_path <- file.path(
  "analysis/pa_cem",
  "pa_effects_with_mett-v1.csv"
)

log_con <- file(file.path(dir_out, "log_mett_cluster_effects.txt"), open = "wt")
sink(log_con, split = TRUE)
cat(
  "METT cluster vs PA-specific effects — started",
  as.character(Sys.time()),
  "\n\n"
)

suppressPackageStartupMessages({
  library(dplyr)
  library(glmmTMB)
  library(ggplot2)
})

d <- read.csv(eff_path, stringsAsFactors = FALSE)

d <- d %>%
  mutate(
    cluster_name = factor(cluster_name, levels = c("Low", "Medium", "High")),
    ISO_TER1 = factor(ISO_TER1),
    prec_w = 1 / effect_logodds_se^2
  )

cat(sprintf(
  "PAs: %d | territories: %d | clusters: %s\n",
  nrow(d),
  nlevels(droplevels(d$ISO_TER1)),
  paste(
    sprintf("%s=%d", levels(d$cluster_name), table(d$cluster_name)),
    collapse = ", "
  )
))

## ---------------------------------------------------------------------------
## WHERE THE IDENTIFYING VARIATION ACTUALLY COMES FROM.
##
## With a territory random intercept, the cluster contrast is identified partly
## WITHIN territories (PAs of different management quality in the same country)
## and partly BETWEEN them. Only 14 of 38 territories contain more than one
## cluster level, and 24 territories contribute a single PA each. So a large
## share of the comparison is between countries, where it is confounded with
## everything else that differs between countries.
##
## This is reported up front, and a within-territory-only sensitivity fit at
## the end restricts to the territories that can actually make the comparison
## internally. If the two disagree, the between-country part is doing the work
## and the result should not be read as being about management.
## ---------------------------------------------------------------------------
ter_tab <- d %>%
  group_by(ISO_TER1) %>%
  summarise(n_pa = n(), n_clusters = n_distinct(cluster_name), .groups = "drop")
cat(sprintf(
  "Territories with >1 METT cluster present: %d of %d (%d PAs of %d).\n",
  sum(ter_tab$n_clusters > 1),
  nrow(ter_tab),
  sum(ter_tab$n_pa[ter_tab$n_clusters > 1]),
  nrow(d)
))
cat(sprintf(
  "Territories contributing a single PA: %d — these carry no within-territory information.\n",
  sum(ter_tab$n_pa == 1)
))

cat("\n---- Raw effect by METT cluster (unmodelled) ----\n")
print(as.data.frame(
  d %>%
    group_by(cluster_name) %>%
    summarise(
      n_pa = n(),
      n_territories = n_distinct(ISO_TER1),
      median_grid_cells = median(n_grid_cells),
      mean_logodds = mean(effect_logodds),
      wmean_logodds = weighted.mean(effect_logodds, prec_w),
      median_logodds = median(effect_logodds),
      .groups = "drop"
    )
))
cat("(negative = protection reduces loss)\n")

## ============================================================================
## MODELS.
##
## Gaussian, because the response is a continuous effect estimate on the
## log-odds scale, not a count or proportion. `glmmTMB` is used for consistency
## with stage 1 and because it takes the precision weights and the territory
## random effect in one call.
##
## m0  intercept only + territory      — is there anything to explain?
## m1  + cluster_name (2 df, factor)   — PRIMARY. Does effect differ by cluster?
## m3  + cluster_name + cutting_restrict2
##                                     — does management still matter once the
##                                       national cutting-restriction policy is
##                                       accounted for? These are correlated
##                                       (77% of High-cluster PAs sit under a
##                                       restriction vs 36% of Low), so this
##                                       asks whether METT adds anything beyond
##                                       the policy already tested in the paper.
## ============================================================================
cat("\n\n============ MODELS (weighted by 1/SE^2) ============\n")

## Weights are referred to BY COLUMN NAME (`weights = prec_w`), never as an
## external vector. glmmTMB stores the weights expression in the call and
## predict() re-evaluates it against newdata; an external vector of length
## nrow(dat) then collides with a 3-row prediction frame and fails with
## "variable lengths differ". Naming the column lets predict() find it.
fit_set <- function(dat, label) {
  m0 <- glmmTMB(
    effect_logodds ~ 1 + (1 | ISO_TER1),
    data = dat,
    weights = prec_w
  )
  m1 <- glmmTMB(
    effect_logodds ~ cluster_name + (1 | ISO_TER1),
    data = dat,
    weights = prec_w
  )
  m3 <- glmmTMB(
    effect_logodds ~ cluster_name + cutting_restrict2 + (1 | ISO_TER1),
    data = dat,
    weights = prec_w
  )
  m4 <- glmmTMB(
    effect_logodds ~ cluster_name * cutting_restrict2 + (1 | ISO_TER1),
    data = dat,
    weights = prec_w
  )
  list(label = label, m0 = m0, m1 = m1, m3 = m3, m4 = m4, n = nrow(dat))
}

report <- function(fs) {
  cat(sprintf("\n---- %s (n = %d PAs) ----\n", fs$label, fs$n))

  ## Likelihood-ratio test of the cluster term. The omnibus question — "does
  ## management effectiveness explain anything at all" — is one test, and it
  ## belongs before any individual coefficient is read.
  lr <- anova(fs$m0, fs$m1)
  cat(sprintf(
    "LRT cluster_name vs intercept-only: chisq = %.3f, df = %d, p = %.4g\n",
    lr$Chisq[2],
    lr$`Chi Df`[2],
    lr$`Pr(>Chisq)`[2]
  ))

  co <- summary(fs$m1)$coefficients$cond
  cat("\nm1 fixed effects (reference = Low management):\n")
  for (i in seq_len(nrow(co))) {
    cat(sprintf(
      "  %-24s %+7.4f  (SE %.4f)  z = %+6.2f  p = %.4g\n",
      rownames(co)[i],
      co[i, 1],
      co[i, 2],
      co[i, 3],
      co[i, 4]
    ))
  }

  co3 <- summary(fs$m3)$coefficients$cond
  cat("\nm3 with cutting_restrict2 controlled:\n")
  for (i in seq_len(nrow(co3))) {
    cat(sprintf(
      "  %-24s %+7.4f  (SE %.4f)  p = %.4g\n",
      rownames(co3)[i],
      co3[i, 1],
      co3[i, 2],
      co3[i, 4]
    ))
  }

  vc <- as.numeric(VarCorr(fs$m1)$cond$ISO_TER1[1, 1])
  cat(sprintf(
    "\nTerritory SD (m1): %.4f log-odds | residual SD: %.4f\n",
    sqrt(vc),
    sigma(fs$m1)
  ))
  invisible(fs)
}

main <- fit_set(d, "PRIMARY: all METT PAs")
report(main)

## ---------------------------------------------------------------------------
## BACKWARD STEPWISE SELECTION TABLE, for the paper.
## Order of elimination: M4 (cluster * cutting_restrict2) -> M3 (+ cutting_
## restrict2) -> M1 (cluster only) -> M0 (intercept only). Each row's LRT
## tests that model against the row above (the next-more-complex model in the
## elimination sequence), i.e. whether the term just dropped can be dropped.
## ---------------------------------------------------------------------------
step_seq <- list(
  M4 = main$m4,
  M3 = main$m3,
  M1 = main$m1,
  M0 = main$m0
)
## Model formulas are read off each fitted object, not retyped, so the table
## can never drift out of sync with what was actually fitted.
step_formulas <- vapply(
  step_seq,
  function(m) deparse1(formula(m)),
  character(1)
)
step_tab <- data.frame(
  formula = step_formulas,
  k = vapply(step_seq, function(m) attr(logLik(m), "df"), numeric(1)),
  logLik = round(vapply(
    step_seq,
    function(m) as.numeric(logLik(m)),
    numeric(1)
  )),
  AIC = round(vapply(step_seq, AIC, numeric(1)))
)

## LRT of each model against the previous (more complex) one in the sequence.
lrt_vs_prev <- Map(
  function(fuller, reduced) anova(reduced, fuller),
  step_seq[-length(step_seq)],
  step_seq[-1]
)
step_tab$lrt_vs_formula <- c(NA, step_formulas[-length(step_formulas)])
step_tab$chisq <- round(
  c(NA, vapply(lrt_vs_prev, function(x) x$Chisq[2], numeric(1))),
  2
)
step_tab$df <- c(NA, vapply(lrt_vs_prev, function(x) x$`Chi Df`[2], numeric(1)))
p_raw <- c(NA, vapply(lrt_vs_prev, function(x) x$`Pr(>Chisq)`[2], numeric(1)))
## round() would print a tiny p as "0.00", misreadable as exactly zero.
step_tab$p_value <- ifelse(
  !is.na(p_raw) & p_raw < 0.005,
  "<0.01",
  sprintf("%.2f", p_raw)
)

cat("\n---- Backward stepwise selection table ----\n")
print(step_tab, row.names = FALSE)

write.csv(
  step_tab,
  file.path(dir_out, "mett_stepwise_lrt_table.csv"),
  row.names = FALSE
)
cat("\nWrote", file.path(dir_out, "mett_stepwise_lrt_table.csv"), "\n")

## ---- model-implied cluster means, primary fit ------------------------------
## Predicted effect for each cluster with the territory random effect at zero,
## i.e. for an average territory. This is the headline table.
nd <- data.frame(
  cluster_name = factor(
    c("Low", "Medium", "High"),
    levels = c("Low", "Medium", "High")
  ),
  ISO_TER1 = NA,
  ## Carried only to satisfy predict()'s re-evaluation of the weights
  ## expression. The value is irrelevant to a fixed-effect prediction.
  prec_w = 1
)
pr <- predict(main$m1, newdata = nd, se.fit = TRUE, allow.new.levels = TRUE)
cat("\n---- Model-implied effect by cluster (average territory) ----\n")
for (i in 1:3) {
  cat(sprintf(
    "  %-7s %+7.4f log-odds [%+.4f, %+.4f]  -> odds ratio %.3f [%.3f, %.3f]\n",
    as.character(nd$cluster_name[i]),
    pr$fit[i],
    pr$fit[i] - 1.96 * pr$se.fit[i],
    pr$fit[i] + 1.96 * pr$se.fit[i],
    exp(pr$fit[i]),
    exp(pr$fit[i] - 1.96 * pr$se.fit[i]),
    exp(pr$fit[i] + 1.96 * pr$se.fit[i])
  ))
}
cat("  Odds ratio < 1 = protection reduces the odds of loss.\n")

## ---- main-text number: High vs Low cluster ---------------------------------
## "High-effectiveness PAs had XX% of the low-effectiveness deforestation
## rate." The m1 High coefficient is the High - Low difference in the effect of
## protection on log-odds of loss, so exp() of it is the odds of loss in a
## High-cluster PA relative to a Low-cluster PA, each against its own matched
## unprotected controls. Loss is rare, so the odds ratio approximates the ratio
## of loss rates.
co_m1 <- summary(main$m1)$coefficients$cond
b_hi <- co_m1["cluster_nameHigh", ]
cat(sprintf(
  "\nHigh vs Low: odds of loss %.0f%% of Low [%.0f%%, %.0f%%], p = %.3g\n",
  100 * exp(b_hi[1]),
  100 * exp(b_hi[1] - 1.96 * b_hi[2]),
  100 * exp(b_hi[1] + 1.96 * b_hi[2]),
  b_hi[4]
))

## ============================================================================
## SENSITIVITY. Each targets one specific way the primary fit could mislead.
## They are reported together so the result is judged on whether it SURVIVES,
## not on the primary fit alone.
## ============================================================================
cat("\n\n============ SENSITIVITY ============\n")

## 1. UNWEIGHTED. Shows how much the precision weighting is doing. If the
##    weighted and unweighted fits disagree sharply, the result rests on a
##    handful of well-measured PAs and should be described that way.
cat("\n---- Unweighted (all PAs count equally) ----\n")
m1_uw <- glmmTMB(
  effect_logodds ~ cluster_name + (1 | ISO_TER1),
  data = d
)
co_uw <- summary(m1_uw)$coefficients$cond
for (i in seq_len(nrow(co_uw))) {
  cat(sprintf(
    "  %-24s %+7.4f  (SE %.4f)  p = %.4g\n",
    rownames(co_uw)[i],
    co_uw[i, 1],
    co_uw[i, 2],
    co_uw[i, 4]
  ))
}

## 2. WELL-MEASURED PAs ONLY. The direct check on the shrinkage caveat in the
##    header: these PAs were shrunk least in stage 1, so if shrinkage were
##    manufacturing a null, the effect should be CLEARER here, not weaker.
cat("\n---- PAs with >= 5 matched grid cells ----\n")
d5 <- d[d$n_grid_cells >= 5, ]
cat(sprintf(
  "n = %d (%s)\n",
  nrow(d5),
  paste(
    sprintf("%s=%d", levels(d5$cluster_name), table(d5$cluster_name)),
    collapse = ", "
  )
))
report(fit_set(d5, "SENSITIVITY: >= 5 grid cells"))

## 3. WITHIN-TERRITORY ONLY. Restricts to territories containing more than one
##    cluster level, so every comparison is between PAs in the SAME country.
##    This is the cleanest causal contrast available — it removes all
##    between-country confounding — at the cost of two thirds of the
##    territories. Disagreement with the primary fit means the headline is
##    driven by country differences, not by management.
cat("\n---- Within-territory only (territories with >1 cluster) ----\n")
ters_mixed <- ter_tab$ISO_TER1[ter_tab$n_clusters > 1]
dw <- droplevels(d[d$ISO_TER1 %in% ters_mixed, ])
cat(sprintf(
  "n = %d PAs in %d territories (%s)\n",
  nrow(dw),
  nlevels(dw$ISO_TER1),
  paste(
    sprintf("%s=%d", levels(dw$cluster_name), table(dw$cluster_name)),
    collapse = ", "
  )
))
report(fit_set(dw, "SENSITIVITY: within-territory"))

## 4. CONTINUOUS METT SCORE. The clusters come from a multivariate clustering,
##    not a score cut — Total_Score of 0 appears in both the High and Medium
##    clusters — so the raw score is a genuinely different operationalisation
##    of management, not a reparameterisation. Agreement between the two is
##    meaningful corroboration.
cat("\n---- Continuous METT total score (alternative measure) ----\n")
m_sc <- glmmTMB(
  effect_logodds ~ scale(mett_total_score) + (1 | ISO_TER1),
  data = d,
  weights = prec_w
)
co_sc <- summary(m_sc)$coefficients$cond
cat(sprintf(
  "  per 1 SD of METT score: %+.4f (SE %.4f), p = %.4g\n",
  co_sc[2, 1],
  co_sc[2, 2],
  co_sc[2, 4]
))
cat("  negative = higher-scoring PAs avert more loss\n")

## ============================================================================
## Save the tidy model-implied means for plotting.
## ============================================================================
out <- data.frame(
  cluster_name = as.character(nd$cluster_name),
  n_pa = as.integer(table(d$cluster_name)),
  estimate_logodds = pr$fit,
  se = pr$se.fit,
  ci_low = pr$fit - 1.96 * pr$se.fit,
  ci_high = pr$fit + 1.96 * pr$se.fit,
  odds_ratio = exp(pr$fit),
  or_low = exp(pr$fit - 1.96 * pr$se.fit),
  or_high = exp(pr$fit + 1.96 * pr$se.fit)
)
write.csv(
  out,
  file.path(dir_out, "mett_cluster_effects.csv"),
  row.names = FALSE
)
cat("\nWrote", file.path(dir_out, "mett_cluster_effects.csv"), "\n")

## ============================================================================
## Figure S8: number of PAs (and territories) in each METT cluster. Colours and
## theme match fig 4 (analysis/manuscript_fig_mett_clusters.R).
## ============================================================================
CLUST_COLS <- c(Low = "#E69F00", Medium = "#56B4E9", High = "#0072B2")

n_clust <- d %>%
  group_by(cluster_name) %>%
  summarise(
    n_pa = n(),
    n_territories = n_distinct(ISO_TER1),
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("%d\n(%d territories)", n_pa, n_territories))

fs8 <- ggplot(n_clust, aes(x = cluster_name, y = n_pa, fill = cluster_name)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = label), vjust = -0.3, size = 2.4, lineheight = 0.9) +
  scale_fill_manual(values = CLUST_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Management effectiveness cluster", y = "Protected areas") +
  theme_classic(base_size = 9) +
  theme(axis.text = element_text(colour = "black"))

dir.create("figures", showWarnings = FALSE)
fig_path <- file.path("figures", "figS8_mett_pa_counts.png")
ggsave(fig_path, fs8, width = 85, height = 70, units = "mm", dpi = 400)
cat("Wrote", fig_path, "\n")

cat("\nFinished", as.character(Sys.time()), "\n")
sink()
close(log_con)
