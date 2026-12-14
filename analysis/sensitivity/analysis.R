## ============================================================================
## Sensitivity of the cutting-restriction policy ATTs to CONFOUNDING.
##
## RUNS ONE POLICY PER INVOCATION:
##   Rscript analysis/sensitivity/analysis.R cutting_restrict2
##   Rscript analysis/sensitivity/analysis.R cutting_medium_high
##
## WHY THIS EXISTS
## ---------------
## analysis/att/analysis.R identifies the ATT by SELECTION ON OBSERVABLES at territory
## level: policy uptake is assumed conditionally independent of potential loss
## given GDPPC_PPP_CI, Relative_extent, Worldbank_region and territory-aggregated
## lag_loss_prop. There is no DiD / IV / RD fallback — the ATT's own JSON
## says it is "not a staggered-adoption DiD". The headline result therefore rests
## entirely on that assumption. Two things make it worth quantifying rather than
## asserting:
##
##   * The policy ATT returns a significant protective effect, and LATE-ADOPTER
##     SELECTION is the leading alternative explanation for protective signals
##     in cross-sectional/weighting designs.
##   * The territory propensity model is weakly predictive (McFadden pseudo-R^2
##     ~0.135), so there is ample room for an unmeasured territory trait.
##
## NOTE: WGI_after_corrected is deliberately EXCLUDED as a covariate. Adjusting
## for it would be OVERCONTROL BIAS: governance quality is entangled with
## GDPPC_PPP_CI (already in the propensity model, r ~ 0.78 at territory level)
## and, more importantly, is partly DOWNSTREAM of the policies themselves. A
## territory that adopts and enforces mangrove policy is thereby a better-
## governed territory, so WGI sits on the causal path rather than upstream of
## it. Conditioning on it would open a collider path and bias the estimate.
##
## WHAT IT DOES  (three sections; no refit of the ATT pipeline)
## -----------------------------------------------------------
##   A. E-values and the confounder-strength frontier on the risk-ratio scale.
##      Reads the published JSON.
##   C. Bias-adjusted intervals and TIPPING POINTS, computed by shifting the
##      saved bootstrap replicates (n_boot in att/analysis.R). Reads bootstrap_draws.csv.
##   D. Falsification check: a switcher-only territory-FE cross-check.
##
## (There is no section B: refitting the ATT with extra covariates is
## deliberately out of scope. The E-value is not benchmarked against
## measured-but-unadjusted covariates; section D carries the empirical test of
## whether the identifying assumption actually holds.)
##
## WHAT IT DOES NOT DO
## -------------------
## This addresses UNMEASURED CONFOUNDING only. The readme separately flags a
## probable SUTVA violation (leakage between neighbouring territories). That is
## dealt with in analysis/leakage_adjacency/.
##
## This script NEVER writes into analysis/att_<policy>/ and never
## re-runs the main pipeline.
## ============================================================================

set.seed(20260810)

suppressPackageStartupMessages({
  library(dplyr)
  library(jsonlite)
  library(ggplot2)
})

source(file.path("analysis", "sensitivity", "helpers.R"))

do_EVal_Check <- FALSE #set to TRUE to check the E-values are correctly computed against the EValue package

## ============================================================================
## POLICY PARAMETERISATION — mirrors att/analysis.R's CLI contract.
## Scope is the two cutting-restriction policies; national_policy and coord2 are
## out of scope for this analysis.
## ============================================================================
POLICIES <- list(
  cutting_restrict2 = list(label = "any cutting restrictions"),
  cutting_medium_high = list(label = "medium-to-high cutting restrictions")
)

.args <- commandArgs(trailingOnly = TRUE)
POLICY <- if (length(.args) >= 1L) .args[1] else "cutting_restrict2"
if (!POLICY %in% names(POLICIES)) {
  stop(
    "Unknown policy '",
    POLICY,
    "'. Must be one of: ",
    paste(names(POLICIES), collapse = ", ")
  )
}
treat_var <- POLICY
policy_label <- POLICIES[[POLICY]]$label

## ---- paths ----
dir_att <- file.path("analysis", paste0("att_", POLICY))
dir_out <- file.path("analysis", paste0("sensitivity_", POLICY))
json_in <- file.path("results", paste0("att_", POLICY, ".json"))
json_out <- file.path(
  "results",
  paste0("sensitivity_", POLICY, ".json")
)
draws_in <- file.path(dir_att, "bootstrap_draws.csv")
dat_path <- file.path("data", "dat3.csv")
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

for (f in c(json_in, draws_in, dat_path)) {
  if (!file.exists(f)) {
    stop(
      "Required input missing: ",
      f,
      "\nRun analysis/att/analysis.R for this policy first."
    )
  }
}

log_con <- file(file.path(dir_out, "log.txt"), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat("Workflow 6 SENSITIVITY TO CONFOUNDING — started", as.character(t0), "\n")
cat(sprintf("Policy: %s (%s)\n\n", treat_var, policy_label))

att <- fromJSON(json_in)
draws <- read.csv(draws_in)

## ============================================================================
## SECTION A — E-values and the confounder-strength frontier.
##
## The E-value (VanderWeele & Ding 2017) is the MINIMUM association, on the risk
## ratio scale, that an unmeasured confounder would need with BOTH treatment and
## outcome — beyond the measured covariates — to fully explain away the result.
##
## DEGENERACY GUARD. `lnratioavg` collapses when baseline loss is tiny: the
## fitted counterfactual goes to numerically zero and the log-ratio lands near
## -30 (a risk ratio of ~1e-13). Those values are FINITE, so is.finite() does
## not catch them. Rather than rely on the flags att/analysis.R writes to the
## JSON (point_degenerate / ratio_frac_degenerate), degeneracy is re-detected
## here from lnratio against the same threshold att/analysis.R uses
## (LN_DEGENERATE_AT = -5), and from the share of collapsed bootstrap draws.
## An E-value computed from a numerical collapse would be meaningless, so those
## rows report NA with a reason.
## ============================================================================
cat("---- Section A: E-values ----\n")

ln_col <- function(epoch) {
  cn <- if (identical(epoch, "overall")) "ln_overall" else paste0("ln_", epoch)
  if (cn %in% names(draws)) draws[[cn]] else rep(NA_real_, nrow(draws))
}

## Assemble pooled + per-epoch rows from the published JSON.
be <- att$by_epoch
rows <- c(
  list(list(
    scope = "overall",
    epoch = NA_integer_,
    est_pp = att$overall_effect$estimate,
    ci_low_pp = att$overall_effect$ci_low,
    ci_high_pp = att$overall_effect$ci_high,
    rr = att$overall_effect$ratio,
    rr_low = att$overall_effect$ratio_ci_low,
    rr_high = att$overall_effect$ratio_ci_high,
    lnratio = att$overall_effect$lnratio,
    ln_draws = "overall"
  )),
  lapply(seq_len(nrow(be)), function(i) {
    list(
      scope = "epoch",
      epoch = be$epoch[i],
      est_pp = be$estimate[i],
      ci_low_pp = be$ci_low[i],
      ci_high_pp = be$ci_high[i],
      rr = be$ratio[i],
      rr_low = be$ratio_ci_low[i],
      rr_high = be$ratio_ci_high[i],
      lnratio = be$lnratio[i],
      ln_draws = as.character(be$epoch[i])
    )
  })
)

evalue_tab <- do.call(
  rbind,
  lapply(rows, function(r) {
    lnd <- ln_col(r$ln_draws)
    frac_degen <- mean(is.finite(lnd) & lnd < LN_DEGENERATE_AT)
    point_degen <- is.finite(r$lnratio) && r$lnratio < LN_DEGENERATE_AT
    ## An artefactual CI bound is a milder problem than a degenerate point
    ## estimate: the E-value for the point estimate is still meaningful, but the
    ## CI-based one is not.
    ci_artefact <- frac_degen > 0.02

    note <- if (point_degen) {
      sprintf(
        paste0(
          "NOT ESTIMABLE on the ratio scale: the point estimate itself is degenerate ",
          "(lnratio %.1f, fitted counterfactual numerically zero); %.1f%% of draws agree. ",
          "The difference-scale result for this row is unaffected."
        ),
        r$lnratio,
        100 * frac_degen
      )
    } else if (ci_artefact) {
      sprintf(
        paste0(
          "%.1f%% of draws collapsed (lnratio < %g), so the ratio CI lower bound is an ",
          "artefact and the CI-based E-value is not reported. The point E-value stands."
        ),
        100 * frac_degen,
        LN_DEGENERATE_AT
      )
    } else {
      NA_character_
    }

    data.frame(
      policy = treat_var,
      scope = r$scope,
      epoch = r$epoch,
      estimate_pp = r$est_pp,
      ci_low_pp = r$ci_low_pp,
      ci_high_pp = r$ci_high_pp,
      risk_ratio = if (point_degen) NA_real_ else r$rr,
      evalue_point = if (point_degen) NA_real_ else evalue(r$rr),
      evalue_ci = if (point_degen || ci_artefact) {
        NA_real_
      } else {
        evalue_ci(r$rr_low, r$rr_high)
      },
      frac_draws_degenerate = frac_degen,
      point_degenerate = point_degen,
      note = note,
      stringsAsFactors = FALSE
    )
  })
)

for (i in seq_len(nrow(evalue_tab))) {
  r <- evalue_tab[i, ]
  lbl <- if (r$scope == "overall") "pooled" else as.character(r$epoch)
  if (is.na(r$evalue_point)) {
    cat(sprintf(
      "  %-7s ATT %+.4f pp | E-value NOT ESTIMABLE (degenerate ratio)\n",
      lbl,
      r$estimate_pp
    ))
  } else {
    cat(sprintf(
      "  %-7s ATT %+.4f pp | RR %.3f | E-value point %.2f | CI-bound %s\n",
      lbl,
      r$estimate_pp,
      r$risk_ratio,
      r$evalue_point,
      if (is.na(r$evalue_ci)) {
        "n/a (degenerate CI)"
      } else {
        sprintf("%.2f", r$evalue_ci)
      }
    ))
  }
}

## ----------------------------------------------------------------------------
## Cross-check against the EValue package.
##
## The manual evalue()/evalue_ci() in helpers.R operate on RISK RATIOS (see
## `rows` above: rr, rr_low, rr_high, taken from att$overall_effect$ratio /
## be$ratio), not standardized mean differences — the ATT here is a difference
## in loss proportions, g-computed to a risk ratio. So the correct package
## constructor is RR(), not MD(). One row per (scope, epoch) in `rows`,
## skipping anything the degeneracy guard above already marked as not
## estimable.
## ----------------------------------------------------------------------------

if (do_EVal_Check) {
  library(EValue)

  pkg_check <- do.call(
    rbind,
    lapply(seq_along(rows), function(i) {
      r <- rows[[i]]
      et <- evalue_tab[i, ]
      if (is.na(et$evalue_point)) {
        return(NULL)
      }
      pkg <- EValue::evalue(EValue::RR(r$rr), lo = r$rr_low, hi = r$rr_high)
      data.frame(
        policy = treat_var,
        scope = et$scope,
        epoch = et$epoch,
        risk_ratio = r$rr,
        manual_point = et$evalue_point,
        pkg_point = pkg["E-values", "point"],
        manual_ci = et$evalue_ci,
        pkg_ci = if (r$rr < 1) {
          pkg["E-values", "upper"]
        } else {
          pkg["E-values", "lower"]
        },
        stringsAsFactors = FALSE
      )
    })
  )
  cat("\n---- EValue package cross-check (RR scale) ----\n")
  print(pkg_check, row.names = FALSE)

  pkg_check_path <- file.path(dir_out, "evalue_package_check.csv")
  write.csv(pkg_check, pkg_check_path, row.names = FALSE)
  cat("Wrote", pkg_check_path, "\n")

  ## Plot: manual vs package E-values, point and CI-bound, on a shared axis.
  ## Points on the y=x line mean the two implementations agree exactly.
  pkg_check_plot_path <- file.path(dir_out, "evalue_package_check.png")
  invisible(tryCatch(
    {
      plot_dat <- rbind(
        data.frame(
          label = sprintf(
            "%s (point)",
            ifelse(pkg_check$scope == "overall", "pooled", pkg_check$epoch)
          ),
          kind = "Point estimate",
          manual = pkg_check$manual_point,
          package = pkg_check$pkg_point
        ),
        data.frame(
          label = sprintf(
            "%s (CI)",
            ifelse(pkg_check$scope == "overall", "pooled", pkg_check$epoch)
          ),
          kind = "CI bound",
          manual = pkg_check$manual_ci,
          package = pkg_check$pkg_ci
        )
      )
      plot_dat <- plot_dat[
        is.finite(plot_dat$manual) & is.finite(plot_dat$package),
      ]
      lim <- range(c(plot_dat$manual, plot_dat$package), na.rm = TRUE)
      lim <- c(floor(lim[1]), ceiling(lim[2] * 1.05))
      p <- ggplot(plot_dat, aes(manual, package, colour = kind)) +
        geom_abline(
          slope = 1,
          intercept = 0,
          linetype = "dashed",
          colour = "grey50"
        ) +
        geom_point(size = 2.6) +
        coord_equal(xlim = lim, ylim = lim) +
        labs(
          title = sprintf("Manual vs EValue package: %s", policy_label),
          subtitle = "Dashed line = exact agreement (y = x)",
          x = "Manual E-value (helpers.R)",
          y = "EValue package (RR())",
          colour = NULL
        ) +
        theme_minimal(base_size = 11)
      ggsave(pkg_check_plot_path, p, width = 6, height = 5, dpi = 150)
      cat("Wrote", pkg_check_plot_path, "\n")
    },
    error = function(e) {
      cat("  (package check plot skipped:", conditionMessage(e), ")\n")
    }
  ))
}

## ----------------------------------------------------------------------------
## Territory-level panel used by the falsification check in Section D.
##
## Built at TERRITORY level, because that is where treatment is assigned. The
## grid-cell row count (296,052) is the wrong denominator for anything to do
## with policy uptake.
## ----------------------------------------------------------------------------
d_raw <- read.csv(dat_path, stringsAsFactors = FALSE)

## Pooled CI-bound E-value, used by the frontier plot and the verdict below.
ev_ci_overall <- evalue_tab$evalue_ci[evalue_tab$scope == "overall"]

## Epochs the ATT actually uses (1996 is dropped there).
epochs_used <- att$policy$epochs_estimated

## One row per territory-epoch, with loss aggregated over that territory's cells.
##
## lag_loss_prop mirrors the headline ATT's fourth covariate (att/analysis.R's
## only TIME-VARYING one — see the D1 comment below). The headline computes it
## per GRID CELL, lagged one epoch within cell, then aggregates; here it is
## computed directly on the territory-aggregated loss series, lagged one epoch
## within territory. This is the natural territory-level analogue, not a
## cell-level average, and is consistent with how loss itself is aggregated
## (sum of pixels) rather than averaged across cells.
ter_ye <- d_raw %>%
  group_by(ISO_TER1, year) %>%
  summarise(
    treat = first(.data[[treat_var]]),
    ## The three time-invariant propensity-model covariates, carried through so
    ## the section D regressions adjust for the same things the ATT does.
    gdppc = first(GDPPC_PPP_CI),
    rel_extent = first(Relative_extent),
    region = first(Worldbank_region),
    npl = sum(npixels_loss, na.rm = TRUE),
    nps = sum(npixels_stable, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(loss = npl / (npl + nps)) %>%
  arrange(ISO_TER1, year) %>%
  group_by(ISO_TER1) %>%
  mutate(lag_loss_prop = lag(loss)) %>%
  ungroup()


## ============================================================================
## SECTION C — bias-adjusted intervals and tipping points.
##
## Shifts each of the saved bootstrap replicates by an assumed confounding
## bias and recomputes the percentile interval. Because a constant shift moves
## every quantile equally, the tipping point (where the interval first touches
## zero) is exact rather than grid-searched.
##
## `bias` is in percentage points on the difference scale — the scale the paper
## leads with — and is interpreted as "the portion of the apparent protective
## effect that confounding would account for".
##
## ASSUMPTION: the bias is common across replicates rather than itself resampled.
## That is the standard convention for this adjustment and is recorded in the
## JSON output.
## ============================================================================
cat("\n---- Section C: bias-adjusted intervals / tipping points ----\n")

## Null-op check: at zero bias this must reproduce the published interval
## exactly. If it does not, the draw-shifting code is not faithful to the
## ATT's own percentile convention and everything downstream is suspect.
nullop <- boot_ci(draws$overall)
pub_low <- att$overall_effect$ci_low
pub_high <- att$overall_effect$ci_high
nullop_ok <- isTRUE(all.equal(nullop$ci_low, pub_low, tolerance = 1e-6)) &&
  isTRUE(all.equal(nullop$ci_high, pub_high, tolerance = 1e-6))
cat(sprintf(
  "  null-op check: recomputed [%.6f, %.6f] vs published [%.6f, %.6f] -> %s\n",
  nullop$ci_low,
  nullop$ci_high,
  pub_low,
  pub_high,
  if (nullop_ok) "MATCH" else "MISMATCH"
))
if (!nullop_ok) {
  stop(
    "Null-op check failed: recomputed CI does not reproduce the published CI."
  )
}

scopes <- c("overall", as.character(epochs_used))
tipping <- do.call(
  rbind,
  lapply(scopes, function(s) {
    col <- if (s == "overall") "overall" else paste0("X", s)
    if (!col %in% names(draws)) {
      col <- s
    }
    if (!col %in% names(draws)) {
      return(NULL)
    }
    v <- draws[[col]]
    tp <- tipping_point(v)
    pt <- stats::median(v, na.rm = TRUE)
    data.frame(
      policy = treat_var,
      scope = if (s == "overall") "overall" else "epoch",
      epoch = if (s == "overall") NA_integer_ else as.integer(s),
      att_pp = if (s == "overall") {
        att$overall_effect$estimate
      } else {
        be$estimate[be$epoch == as.integer(s)]
      },
      ci_low_pp = if (s == "overall") {
        pub_low
      } else {
        be$ci_low[be$epoch == as.integer(s)]
      },
      ci_high_pp = if (s == "overall") {
        pub_high
      } else {
        be$ci_high[be$epoch == as.integer(s)]
      },
      tipping_bias_pp = tp,
      ## The headline framing: what share of the estimated effect would
      ## confounding need to explain for significance to vanish?
      tipping_frac_of_att = if (is.finite(tp)) {
        tp /
          abs(
            if (s == "overall") {
              att$overall_effect$estimate
            } else {
              be$estimate[be$epoch == as.integer(s)]
            }
          )
      } else {
        NA_real_
      },
      already_null = is.finite(tp) && tp == 0,
      stringsAsFactors = FALSE
    )
  })
)

for (i in seq_len(nrow(tipping))) {
  t_ <- tipping[i, ]
  lbl <- if (t_$scope == "overall") "pooled" else as.character(t_$epoch)
  if (isTRUE(t_$already_null)) {
    cat(sprintf(
      "  %-7s ATT %+.4f pp | already includes zero\n",
      lbl,
      t_$att_pp
    ))
  } else {
    cat(sprintf(
      "  %-7s ATT %+.4f pp | tips at %.4f pp of bias (%.0f%% of the effect)\n",
      lbl,
      t_$att_pp,
      t_$tipping_bias_pp,
      100 * t_$tipping_frac_of_att
    ))
  }
}

## A readable grid of bias values for the report.
bias_grid <- c(0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4)
adjusted <- do.call(
  rbind,
  lapply(bias_grid, function(b) {
    ci <- adjust_draws(draws$overall, b)
    data.frame(
      policy = treat_var,
      bias_pp = b,
      est_pp = att$overall_effect$estimate + b,
      ci_low = ci$ci_low,
      ci_high = ci$ci_high,
      p_value = ci$p_value,
      significant = is.finite(ci$ci_high) && ci$ci_high < 0,
      stringsAsFactors = FALSE
    )
  })
)

## ============================================================================
## SECTION D — falsification / negative-control checks.
##
## These fit small models on TERRITORY-level aggregates. They deliberately do
## not re-run the ATT pipeline: the question is not "what is the effect" but
## "does the data behave the way the identifying assumption requires".
## ============================================================================
cat("\n---- Section D: falsification checks ----\n")

falsification <- list()

## Switchers: territories whose policy status changes over the study period.
## Only these contribute within-territory variation to the FE contrast below.
switchers <- ter_ye %>%
  group_by(ISO_TER1) %>%
  filter(n_distinct(treat) > 1) %>%
  distinct(ISO_TER1)

## ---- D1. Switcher-only within-territory contrast ----------------------------
## Territory fixed effects absorb ALL time-invariant territory confounding,
## which is most of the threat here: every covariate in the design except
## lag_loss_prop is time-invariant. If the protective effect survives, it is not
## driven by fixed territory traits. Thin and low-powered by construction, so it
## bounds rather than replaces the headline.
##
## lag_loss_prop is added explicitly (not just left to the FE) because it is
## time-varying and therefore NOT absorbed by ISO_TER1 + year fixed effects —
## see the headline ATT's own fourth covariate. Territories with elevated
## recent loss could both adopt the policy sooner AND mean-revert toward lower
## loss regardless of the policy; without this term that pattern would show up
## as a spurious within-territory `treat` effect.
sw_ids <- switchers$ISO_TER1
fe_dat <- ter_ye %>% filter(ISO_TER1 %in% sw_ids, !is.na(lag_loss_prop))

fe_ok <- requireNamespace("fixest", quietly = TRUE) &&
  n_distinct(fe_dat$ISO_TER1) >= 5L
if (fe_ok) {
  fe_dat$loss_w <- fe_dat$npl / (fe_dat$npl + fe_dat$nps)
  # loss rate num pixels loss over pixels loss + pixels stable

  # equivalent to glm(cbind(npl, nps) ~ treat + lag_loss_prop + factor(ISO_TER1) + factor(year), family = quasibinomial(), data = fe_dat)
  # with the advantage that we get clustered SEs

  m_fe <- fixest::feglm(
    loss_w ~ treat + lag_loss_prop | ISO_TER1 + year,
    data = fe_dat,
    family = quasibinomial(),
    weights = fe_dat$npl + fe_dat$nps,
    cluster = ~ISO_TER1
  )
  ct <- summary(m_fe)$coeftable
  cat(sprintf(
    "  D1 switcher-only territory FE: coef = %+.5f (SE %.5f), p = %.4f, %d territories\n",
    ct["treat", 1],
    ct["treat", 2],
    ct["treat", 4],
    n_distinct(fe_dat$ISO_TER1)
  ))
  falsification$within_territory <- list(
    test = "Effect using only within-territory variation (territory + year FE, switchers only, adjusted for lag_loss_prop)",
    n_territories = n_distinct(fe_dat$ISO_TER1),
    coef_logodds = unname(ct["treat", 1]),
    se = unname(ct["treat", 2]),
    p_value = unname(ct["treat", 4]),
    interpretation = paste0(
      "Territory FE absorb all time-invariant territory confounding; lag_loss_prop is added ",
      "explicitly because it is the ATT's only time-varying covariate and is not absorbed by ",
      "the FE. Coefficient is on the LOG-ODDS scale and is not directly comparable in ",
      "magnitude to the ATT in percentage points; the SIGN and significance are what matter. ",
      "Low power by construction (",
      n_distinct(fe_dat$ISO_TER1),
      " switchers), so a null here is a ",
      "weak null. Reported as a bounded cross-check, not a replacement estimate."
    )
  )
  cat("    ", falsification$within_territory$interpretation, "\n")
} else {
  cat("  D1 skipped (fixest unavailable or too few switchers)\n")
  falsification$within_territory <- list(skipped = TRUE)
}

## ============================================================================
## Frontier plot — a supporting panel for Fig S10.
##
## The curve is the set of (RR_treatment, RR_outcome) pairs that would exactly
## nullify the pooled CI: an unmeasured confounder whose associations place it
## ON the curve is just strong enough to overturn the result, and anything in
## the shaded region ABOVE it is more than strong enough. The cross marks the
## E-value, the single point where the two associations are equal — so the plot
## gives that number a geometry rather than leaving it bare.
##
## Deciding whether a confounder of that strength is PLAUSIBLE is not something this plot can do; section D carries
## the empirical test.
## ============================================================================
plot_path <- file.path(dir_out, "frontier_plot.png")
invisible(tryCatch(
  {
    bf_target <- if (is.finite(ev_ci_overall)) {
      bias_factor(ev_ci_overall, ev_ci_overall)
    } else {
      NA_real_
    }
    if (is.finite(bf_target) && bf_target > 1) {
      grid <- data.frame(rr_t = seq(bf_target + 1e-6, 6, length.out = 400))
      grid$rr_y <- frontier_rr_y(grid$rr_t, bf_target)
      grid <- grid[is.finite(grid$rr_y) & grid$rr_y <= 6, ]
      p <- ggplot(grid, aes(rr_t, rr_y)) +
        geom_ribbon(
          aes(ymin = rr_y, ymax = 6),
          fill = "#d7301f",
          alpha = 0.10
        ) +
        geom_line(linewidth = 0.9, colour = "#d7301f") +
        ## The E-value marker sits ON the curve at (E, E).
        annotate(
          "point",
          x = ev_ci_overall,
          y = ev_ci_overall,
          shape = 4,
          size = 3.4,
          stroke = 1.1
        ) +
        annotate(
          "text",
          x = ev_ci_overall + 0.15,
          y = ev_ci_overall + 0.42,
          label = sprintf("E-value %.2f", ev_ci_overall),
          hjust = 0,
          size = 3
        ) +
        coord_cartesian(xlim = c(1, 6), ylim = c(1, 6)) +
        labs(
          title = sprintf("Confounding needed to nullify: %s", policy_label),
          subtitle = paste0(
            "Shaded = confounder strengths that would overturn the result.\n",
            "Cross = the E-value, where both associations are equal."
          ),
          x = "Confounder association with TREATMENT (risk ratio)",
          y = "Confounder association with LOSS (risk ratio)"
        ) +
        theme_minimal(base_size = 11) +
        theme(plot.subtitle = element_text(size = 9, lineheight = 1.15))
      ggsave(plot_path, p, width = 7.5, height = 5.2, dpi = 150)
      cat("\nWrote", plot_path, "\n")
    }
  },
  error = function(e) {
    cat("\n  (frontier plot skipped:", conditionMessage(e), ")\n")
  }
))

## ============================================================================
## Write outputs.
## ============================================================================
write.csv(evalue_tab, file.path(dir_out, "evalue_table.csv"), row.names = FALSE)
write.csv(tipping, file.path(dir_out, "tipping_points.csv"), row.names = FALSE)
write.csv(
  adjusted,
  file.path(dir_out, "bias_adjusted_overall.csv"),
  row.names = FALSE
)

fals_df <- do.call(
  rbind,
  lapply(names(falsification), function(k) {
    f <- falsification[[k]]
    if (isTRUE(f$skipped)) {
      return(data.frame(
        check = k,
        statistic = NA_real_,
        p_value = NA_real_,
        interpretation = "skipped",
        stringsAsFactors = FALSE
      ))
    }
    data.frame(
      check = k,
      statistic = if (!is.null(f$coef)) {
        f$coef
      } else {
        f$coef_logodds
      },
      p_value = f$p_value,
      interpretation = f$interpretation,
      stringsAsFactors = FALSE
    )
  })
)
write.csv(fals_df, file.path(dir_out, "falsification.csv"), row.names = FALSE)

## Headline verdict, stated plainly. This is the sentence the paper needs.
ev_ci_txt <- if (is.finite(ev_ci_overall)) {
  sprintf("%.2f", ev_ci_overall)
} else {
  "n/a"
}
tip_overall <- tipping$tipping_bias_pp[tipping$scope == "overall"]
tip_frac <- tipping$tipping_frac_of_att[tipping$scope == "overall"]
verdict <- paste0(
  "To move the pooled ",
  treat_var,
  " interval to the null, an unmeasured confounder ",
  "would need risk-ratio associations of at least ",
  ev_ci_txt,
  " with BOTH policy uptake ",
  "and mangrove loss, beyond the measured covariates. Equivalently, confounding would ",
  "need to account for ",
  sprintf("%.3f", tip_overall),
  " pp — only ",
  sprintf("%.0f%%", 100 * tip_frac),
  " of the estimated ",
  sprintf("%.3f", abs(att$overall_effect$estimate)),
  " pp effect. ",
  "That is a thin margin: the identifying assumption has to hold well, not merely ",
  "approximately. Whether it does is addressed by the falsification check in section D ",
  "rather than by the E-value itself."
)
cat("\n---- Verdict ----\n", verdict, "\n", sep = "")

out <- list(
  workflow = paste0("sensitivity_", POLICY),
  approach = paste0(
    "Sensitivity of the pooled ATT for ", policy_label, " to unmeasured confounding. Three parts, none of ",
    "which refits the ATT pipeline: (A) E-values and a confounder-strength frontier on the ",
    "risk-ratio scale; (C) bias-adjusted percentile intervals and exact tipping points ",
    "obtained by shifting the ", nrow(draws), " saved bootstrap replicates; (D) a falsification check ",
    "(switcher-only territory-FE cross-check)."
  ),
  policy = list(variable = treat_var, label = policy_label),
  source_result = list(
    json = basename(json_in),
    pooled_att_pp = att$overall_effect$estimate,
    pooled_ci = c(att$overall_effect$ci_low, att$overall_effect$ci_high),
    pooled_risk_ratio = att$overall_effect$ratio
  ),
  evalues = evalue_tab,
  tipping_points = tipping,
  bias_adjusted_overall = adjusted,
  falsification = falsification,
  verdict = verdict,
  assumptions = paste0(
    "E-values assume a binary unmeasured confounder and are computed on the risk-ratio ",
    "scale (VanderWeele & Ding 2017); they are a MINIMUM required strength, not a claim ",
    "that such a confounder exists. Bias-adjusted intervals assume the bias is common ",
    "across bootstrap replicates rather than itself resampled. The falsification check is ",
    "computed at TERRITORY level, which is the level at which treatment is assigned; the ",
    "grid-cell row count in the source JSON is not a valid denominator for anything to do ",
    "with policy uptake. Ratio-scale quantities are suppressed ",
    "where the g-computation counterfactual collapsed numerically (see the degeneracy notes)."
  ),
  caveats = paste0(
    "This analysis addresses UNMEASURED CONFOUNDING ONLY. It does not address the probable ",
    "SUTVA violation flagged in the readme (leakage between neighbouring territories), which ",
    "is a distinct threat and would bias the ATT independently. The falsification check in ",
    "section D is low-powered (30 and 23 switchers respectively), so it bounds the result ",
    "rather than confirming it. The within-territory ",
    "cross-check is on the log-odds scale and is not magnitude-comparable to the ",
    "percentage-point ATT."
  ),
  null_op_check = list(
    recomputed_ci = c(nullop$ci_low, nullop$ci_high),
    published_ci = c(pub_low, pub_high),
    match = nullop_ok
  )
)

write_json(
  out,
  json_out,
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 8,
  na = "null"
)
cat("\nWrote", json_out, "\n")
cat("Wrote CSVs to", dir_out, "\n")

t1 <- Sys.time()
cat(
  "\nFinished",
  as.character(t1),
  "(",
  round(difftime(t1, t0, units = "mins"), 2),
  "min )\n"
)
sink()
close(log_con)
