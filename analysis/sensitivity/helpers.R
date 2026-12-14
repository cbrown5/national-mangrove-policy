## ============================================================================
## Helper functions for the sensitivity-to-confounding analysis.
##
## Pure functions only — no side effects, no data loading, no package
## dependencies beyond base R. Sourced by analysis.R in this directory.
##
## PROVENANCE: `boot_ci()` and `LN_DEGENERATE_AT` are COPIES of logic that lives
## in analysis/att/analysis.R (boot_summary() and the `ln_degenerate_at`
## constant in its bootstrap settings). That script is the SOURCE OF TRUTH.
## It is copied rather than sourced because analysis.R executes top-level on
## load (it opens a sink() and runs the full n_boot-replicate cluster
## bootstrap), so sourcing it would trigger a long run as a side effect.
## If the percentile/p-value convention changes there, change it here too.
## ============================================================================

## Log-scale draw below which the g-computation counterfactual is treated as
## having collapsed to numerically zero rather than merely being small.
## exp(-5) = 0.0067. Observed draws cluster either above -5 or below -10, with
## nothing in between (see the `ln_degenerate_at` note in att/analysis.R).
LN_DEGENERATE_AT <- -5

## ----------------------------------------------------------------------------
## E-value (VanderWeele & Ding 2017, Ann Intern Med 167:268).
##
## The MINIMUM strength of association, on the risk-ratio scale, that an
## unmeasured confounder would need with BOTH the treatment and the outcome,
## conditional on the measured covariates, to fully explain away an observed
## association of `rr`.
##
## Protective effects (rr < 1) are inverted first, so the returned value is
## always >= 1. An E-value of 1 means no unmeasured confounding is required —
## the estimate is already null.
## ----------------------------------------------------------------------------
evalue <- function(rr) {
  if (!is.finite(rr) || rr <= 0) {
    return(NA_real_)
  }
  r <- if (rr < 1) 1 / rr else rr
  r + sqrt(r * (r - 1))
}

## E-value for the confidence limit CLOSEST TO THE NULL. This is the more
## conservative and more decision-relevant number: it asks how much confounding
## would be needed to move the *interval* to include the null, not just the
## point estimate. Returns 1 when the interval already covers the null.
evalue_ci <- function(rr_low, rr_high) {
  if (!is.finite(rr_low) || !is.finite(rr_high)) {
    return(NA_real_)
  }
  if (rr_low <= 1 && rr_high >= 1) {
    return(1)
  }
  evalue(if (rr_high < 1) rr_high else rr_low)
}

## ----------------------------------------------------------------------------
## Bias factor for a binary unmeasured confounder U (Ding & VanderWeele 2016).
##
##   BF = (rr_t * rr_y) / (rr_t + rr_y - 1)
##
## where rr_t is U's association with treatment and rr_y is U's association with
## the outcome. The observed RR divided by BF is the maximum amount of the
## association that confounding by U could account for. BF is the factor by
## which a confounder of this strength could inflate an apparent effect.
## ----------------------------------------------------------------------------
bias_factor <- function(rr_t, rr_y) {
  ok <- is.finite(rr_t) & is.finite(rr_y) & rr_t >= 1 & rr_y >= 1
  out <- rep(NA_real_, length(ok))
  out[ok] <- (rr_t[ok] * rr_y[ok]) / (rr_t[ok] + rr_y[ok] - 1)
  out
}

## The confounder-strength FRONTIER: given a target bias factor, the rr_y needed
## to achieve it for each supplied rr_t. Solving BF = (t*y)/(t+y-1) for y gives
##
##   y = BF * (t - 1) / (t - BF)
##
## which is defined only for rr_t > BF — below that, NO strength of outcome
## association can produce the required bias, which is itself informative.
frontier_rr_y <- function(rr_t, bf) {
  out <- rep(NA_real_, length(rr_t))
  ok <- is.finite(rr_t) & rr_t > bf
  out[ok] <- bf * (rr_t[ok] - 1) / (rr_t[ok] - bf)
  out
}

## ----------------------------------------------------------------------------
## Percentile CI + bootstrap-inverted p-value from a vector of replicate draws.
##
## COPY of the convention in att/analysis.R's boot_summary() (see
## PROVENANCE above): percentile interval, and a two-sided p-value equal to the
## smallest alpha at which that interval excludes 0, i.e.
##   p = 2 * min(share of draws <= 0, share of draws >= 0).
## Valid on the log-ratio scale too, since log RR = 0 <=> RR = 1.
##
## `drop_degenerate` removes collapsed log-ratio draws BEFORE taking quantiles.
## att/analysis.R deliberately does NOT do this (it flags them instead,
## because dropping would report an interval for a different estimator). Here it
## defaults to FALSE for exactly the same reason; it exists so the log-ratio
## tipping-point search can avoid an artefactual lower bound, and any use of it
## is reported alongside the count dropped.
## ----------------------------------------------------------------------------
boot_ci <- function(draws, alpha = 0.05, drop_degenerate = FALSE) {
  d <- draws[is.finite(draws)]
  n_degen <- sum(d < LN_DEGENERATE_AT)
  if (drop_degenerate) {
    d <- d[d >= LN_DEGENERATE_AT]
  }
  if (length(d) < 2L) {
    return(list(
      ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
      n_used = length(d), n_degenerate = n_degen
    ))
  }
  qs <- unname(stats::quantile(d, c(alpha / 2, 1 - alpha / 2)))
  p <- min(1, 2 * min(mean(d <= 0), mean(d >= 0)))
  list(
    ci_low = qs[1], ci_high = qs[2], p_value = p,
    n_used = length(d), n_degenerate = n_degen
  )
}

## ----------------------------------------------------------------------------
## Shift every bootstrap replicate by an assumed confounding bias and recompute
## the interval. This is what lets a tipping-point analysis run in seconds
## instead of refitting every bootstrap replicate per bias value.
##
## `bias` is on the SAME SCALE as the draws (percentage points for the
## difference-scale columns). The observed ATT is negative (protective), so a
## POSITIVE bias value moves the estimate toward the null — i.e. `bias` is the
## amount of the apparent protective effect that confounding would account for.
##
## Shifting every draw by a constant assumes the bias is common across
## replicates, not itself resampled. That is the standard assumption for this
## style of adjustment and is stated in the output.
## ----------------------------------------------------------------------------
adjust_draws <- function(draws, bias, alpha = 0.05) {
  boot_ci(draws + bias, alpha = alpha)
}

## ----------------------------------------------------------------------------
## Tipping point: the smallest bias (on the draw scale) at which the percentile
## interval first includes zero — i.e. the point at which the result stops being
## statistically distinguishable from no effect.
##
## Because the observed effect is PROTECTIVE (draws are negative), the binding
## quantity is the interval's UPPER bound: bias shifts the whole distribution
## toward the null and the tipping point is where ci_high first reaches 0.
##
## NOTE: "interval covers zero" is NOT monotonic in bias. Shift far enough and
## the entire interval moves past zero into significantly-positive territory, so
## it stops covering zero again. Bisecting on "covers zero" therefore fails at
## large bias. Solving ci_high(b) = 0 is the correct root to find, and since
## ci_high(b) = ci_high(0) + b exactly (a constant shift moves every quantile by
## the same amount), the tipping point is available in closed form.
##
## Returns NA if the interval already covers zero at bias 0 (nothing to tip).
## ----------------------------------------------------------------------------
tipping_point <- function(draws, alpha = 0.05) {
  ci <- boot_ci(draws, alpha = alpha)
  if (!is.finite(ci$ci_low) || !is.finite(ci$ci_high)) {
    return(NA_real_)
  }
  ## Already null: no confounding at all is required.
  if (ci$ci_low <= 0 && ci$ci_high >= 0) {
    return(0)
  }
  ## Protective effect: bias must close the gap between ci_high and 0.
  ## Harmful effect: bias acts in the opposite direction; return the magnitude.
  if (ci$ci_high < 0) -ci$ci_high else ci$ci_low
}
