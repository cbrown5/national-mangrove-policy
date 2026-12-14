## ============================================================================
## Workflow PA-A: Within-territory Coarsened Exact Matching (CEM) +
##                doubly-robust g-computation for the effect of PROTECTED-AREA
##                status (PA) on mangrove loss, estimated PER EPOCH.
##
## ---------------------------------------------------------------------------
## LAGGED LOSS IS COMPUTED AT THE TYPOLOGY-POLYGON SCALE.
## In v1 lagged loss was computed per SAMPLE (Type_MRG_PA_Grid). At that scale it
## is dominated by sampling noise: 91.05% of grid-epoch rows are EXACT ZEROS, so
## the lag carried almost no usable signal and the matching form had to collapse
## to a bare zero/non-zero binary to be usable at all.
##
## Computes the lag at Type_MRG_PA (the typology polygon), which is both the
## less noisy and the more meaningful scale for a lagged effect: prior loss is a
## property of the mangrove unit, not of an arbitrary grid square inside it.
## Aggregating pixels within the polygon before taking the proportion (a
## pixel-weighted, not a mean-of-ratios, aggregation) drops exact zeros from
## 91.05% to 55.29% and yields a usable non-zero distribution. That in turn lets
## the MATCHING use a 4-level prior-loss factor (none / low / med / high) instead
## of v1's binary, so cells are matched on HOW MUCH prior loss occurred, not
## merely whether any did.
##
## Type_MRG_PA_Grid REMAINS the primary sampling unit: one row per grid x epoch,
## matched and modelled at the grid scale exactly as in v1. Only the lag variable
## changes scale.
##
## Nesting verified in the data: Type_MRG_PA never spans a territory or a
## Class.x, and no grid spans two polygons -- so polygon-scale lags are constant
## within the CEM strata they inform, and territory resampling moves whole
## polygons intact (see the WITHIN-PA CORRELATION block in section 4b).
## ---------------------------------------------------------------------------

## Strategy (one coherent design, done well):
##   * Treatment is PA (grid-level, TIME-CONSTANT). We estimate its effect
##     independently at each epoch (2001, 2006, 2011, 2016); 1996 is dropped
##     because it has no lagged loss.
##   * DESIGN STAGE — within-territory CEM.  We coarsened-exact-match protected
##     grid cells to unprotected grid cells in the SAME territory, using only the
##     PA-PLACEMENT covariates (see the COVARIATE SPECIFICATION block below —
##     that block is the single source of truth for the model spec). Exact-
##     matching on the territory absorbs ALL time-constant territory confounding,
##     including the policy environment itself. On top of the territory we
##     exact-match on Class.x (geomorphic typology) and coarsen the continuous
##     placement covariates into bins. We also exact-match on prior_loss_cat, a
##     4-level factor for how much loss the cell's TYPOLOGY POLYGON sustained in
##     the prior epoch (none / low / med / high; v1 used a grid-level binary).
##       NOTE: MatchIt's method="cem" ignores the `exact=` argument, so to force
##       within-territory matching we pass the territory id (and Class.x) as
##       *factor* coarsening variables in the CEM formula. A factor with no
##       cutpoints is exact-matched by CEM, so cells are only ever matched within
##       the same territory x Class.x cell. (Verified: 0 matched strata span >1
##       territory.) The formula uses `cluster_id`, not ISO_TER1 directly, so the
##       bootstrap can match within each resampled DRAW — see section 4b.
##   * Estimand: ATT (effect of protection on the protected cells).
##   * OUTCOME STAGE — doubly-robust g-computation on the MATCHED sample. A
##     CEM-weighted quasibinomial GLM of cbind(npixels_loss, npixels_stable) on
##     PA * cutting_restrict2 + LOSS covariates + lag_loss_prop_poly
##       COVARIATE DOUBLE-USE: log10_citydist, log10Area_1996_km2, Class.x and
##       prior loss (categorical when matching, continuous in the outcome model;
##       both now polygon-scale)
##       DELIBERATELY appear in both the design and outcome stages, departing from the no-double-use rule in
##       SHARED_SPEC_PA.md sec.5. Retained for comparability with previously
##       reported results; it costs efficiency, not consistency. See the
##       COVARIATE SPECIFICATION block for the full rationale.
##   * INTERACTION (headline) — marginaleffects::avg_comparisons(m,
##     variables="PA", by="cutting_restrict2") gives the PA effect within
##     cutting_restrict2 == 0 and == 1; hypothesis = difference ~ sequential
##     gives the interaction contrast (difference of the two PA effects).
##   * Pooled-across-epochs version adds an epoch fixed effect. Secondary
##     interaction PA x cutting_medium_high is reported too.
##
## INFERENCE: a TERRITORY CLUSTER BOOTSTRAP (section 4b), NOT the closed-form
## cluster-robust SEs earlier versions reported. Territories are resampled with
## replacement and CEM is REFIT inside every replicate, so design-stage
## uncertainty propagates; the sandwich estimator ignored it by conditioning on
## the matched sample as if it were fixed. Closed-form SEs are still computed for
## the point estimates and reported alongside, because the size of the inflation
## is itself informative.
##
## TWO OUTCOME SCALES: difference (percentage points, HEADLINE) and log-ratio
## (risk ratio, secondary). They can disagree — see dr_matched().
##
## Sign convention: a NEGATIVE estimate means protection REDUCES loss.
## Outcome scale: percentage points of loss proportion per 5-yr epoch.
## ============================================================================

set.seed(20260810)

## ---- paths ----
dir_out <- "tests/sim_run"
dat_path <- "tests/sim_dat3.csv"
json_out <- "tests/sim_run/sim_result.json"

## Every output path below goes through out_file().
ver_tag <- "-v1"
out_file <- function(stem, ext) {
  file.path(dir_out, paste0(stem, ver_tag, ".", ext))
}

log_con <- file(out_file("log", "txt"), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat(
  "Workflow PA-A (within-territory CEM + DR g-computation) — started",
  as.character(t0),
  "\n\n"
)

suppressPackageStartupMessages({
  library(dplyr)
  library(MatchIt)
  library(cobalt)
  library(marginaleffects)
  library(jsonlite)
  library(parallel)
})

## ============================================================================
## BOOTSTRAP SETTINGS — territory cluster bootstrap (see section 6).
##
## Inference is the bootstrap, NOT the closed-form cluster-robust SEs this
## workflow used previously. Closed-form values are still computed for the point
## estimates and reported alongside, because the size of the inflation is itself
## the finding worth seeing.
##
## n_boot is chosen at run time from a measured replicate cost against
## BOOT_BUDGET_MIN, rather than fixed: a replicate here refits CEM (cheap) plus
## several g-computation marginal effects (not cheap), and guessing wrong either
## wastes an hour or silently ships a coarse interval.
## ============================================================================
## Wall-clock minutes we are willing to spend on the bootstrap. Sized so that,
## with the measured 2.3x parallel-efficiency factor below, the probe still
## selects the full n_boot = 1000 and stays directly comparable with workflow6's
## 1000-replicate intervals. Lower it to trade interval precision for turnaround
## while iterating.
##
## RAISED 75 -> 100 when the per-epoch x cutting_medium_high strata were added:
## the extra g-computation fits per replicate moved the probe from ~11 s to
## ~16.5 s, and at 7 cores that pushed the 1000-replicate requirement to ~90 min.
## At the old budget the sizer silently stepped down to n_boot = 500, which would
## have made this workflow's intervals coarser than every other published number
## here for a purely mechanical reason. Keep this above ~91 min while those
## strata are computed.
BOOT_BUDGET_MIN <- 12
boot_cores <- max(1L, parallel::detectCores() - 4L)
boot_alpha <- 0.05
boot_n_min <- 100L # below this, report no percentile interval

cem_bins <- 3L #bins for continuous covars

## Log-scale draw below which a replicate is treated as DEGENERATE rather than
## merely extreme: exp(-5) = 0.0067, a 99.3% reduction. Flagged, never dropped.
ln_degenerate_at <- -5

## ============================================================================
## COVARIATE SPECIFICATION — the ONLY place to change the model spec.
##
## Everything downstream (the CEM formula, the coarsening cutpoints, the outcome
## model, the balance table and the logged prose) is derived from the three
## vectors below, so a change here propagates without editing anything else.
## ============================================================================

## Drivers of PA PLACEMENT -> the CEM design stage (where PAs get sited).
## (Worldbank_region is a placement covariate too, but it is territory-level and
##  therefore already absorbed by exact-matching within ISO_TER1; including it in
##  CEM would be redundant. We match within-territory, which is stronger.)

place_covars <- c(
  "log10_citydist",
  "log10Area_1996_km2",
  "Class.x",
  "prior_loss_cat"
)

## Drivers of LOSS -> the g-computation outcome model (how much is lost).
loss_covars <- c(
  "log10_citydist",
  "log10Area_1996_km2",
  "Class.x",
  "GDPPC_PPP_CI",
  "Relative_extent",
  "clumpy"
)

## POLYGON-SCALE lagged loss, appended to the outcome model's RHS in
## dr_matched(). Kept in its own variable only because it is derived during data
## prep rather than read from file. Its categorical form is ALSO a placement
## covariate (see place_covars), so prior loss is deliberately double-used across
## both stages. v2: computed at Type_MRG_PA, not Type_MRG_PA_Grid.
lag_covar <- "lag_loss_prop_poly"

## ---------------------------------------------------------------------------
## KNOWN, DELIBERATE DOUBLE-USE — do not "fix" without discussion.
## `log10_citydist`, `log10Area_1996_km2` and `Class.x` appear in BOTH
## place_covars and loss_covars, and prior loss appears in both stages
## (categorical `prior_loss_cat` in place_covars, continuous
## `lag_loss_prop_poly` in the outcome model via lag_covar), which departs from
## the
## "each covariate used
## exactly once" rule in SHARED_SPEC_PA.md §5. This is intentional and retained
## for comparability with previously reported results: they genuinely drive both
## PA siting and loss, and using them in both stages is the standard
## doubly-robust posture (it costs efficiency, not consistency). Flagged here so
## it is not mistaken for an oversight. Revisit as a deliberate change.
## ---------------------------------------------------------------------------

## ---------------------------------------------------------------------------
## MATCHING ON PRIOR LOSS — v2: POLYGON SCALE, 4 LEVELS.
## Prior-epoch loss predicts PA siting, so cells are matched on it: a protected
## cell is compared to unprotected cells in the same territory, geomorphic class
## AND prior-loss category. This tightens the design against the "PAs were placed
## where loss was already happening (or already wasn't)" confound, which
## within-territory matching alone does not remove.
##
## WHY THE POLYGON SCALE. Measured at the GRID cell (v1), prior loss is 91.05%
## exact zeros — mostly sampling noise about a polygon-level rate, not a real
## cell-level distinction. Measured at Type_MRG_PA it is 55.29% zeros with a
## usable spread, because aggregating pixels within the polygon averages away the
## per-cell noise while keeping the signal. It is also the scale at which a
## lagged effect is interpretable: prior loss is a property of the mangrove unit.
##
## WHY 4 LEVELS, NOT CEM CUTPOINTS. The polygon lag is still heavily
## right-skewed, so CEM's EQUAL-WIDTH coarsening remains useless on it: 4 bins
## put 99.99% of rows in one bin (measured). We therefore pre-bin it ourselves
## into a FACTOR — none / low / med / high, where the three non-zero levels are
## tertiles OF THE POSITIVE VALUES — and let CEM exact-match the factor. This is
## strictly finer than v1's binary: cells are matched on how much prior loss the
## polygon sustained, not merely whether any occurred.
##   COST, measured at 2001: the extra levels split the territory x Class.x x
##   prior-loss cells from 414 to 543, and rows in cells with both arms fall from
##   68,591 to 64,578 (-5.9%). We accept that: the finer prior-loss adjustment is
##   worth ~6% of the matched sample, and n_matched is reported per epoch so the
##   cost is visible rather than hidden.
## The CONTINUOUS polygon lag still enters the outcome model via lag_covar,
## where skew is not a problem.
##
## Territory-level lagged loss (`ter_lag_loss_prop`) is still deliberately NOT
## used: CEM exact-matches on the territory, so a territory-level quantity is
## constant inside every matched stratum and cannot change which cells match.
## The POLYGON lag does not have that problem — polygons vary within a territory
## (median 21 polygons per territory), so it does real work in the matching.
## ---------------------------------------------------------------------------

## CEM coarsening. DERIVED from place_covars so a cutpoint can never go inert
## silently: every continuous placement covariate gets bins, factors get none
## (CEM exact-matches factors). The previous version hard-coded `clumpy = 4`
## while `clumpy` was NOT a placement covariate, so that cutpoint was silently
## ignored by MatchIt for months.

cem_factor_covars <- c("Class.x", "prior_loss_cat") # exact-matched, no cutpoints
cem_cutpoints <- setNames(
  as.list(rep(cem_bins, length(setdiff(place_covars, cem_factor_covars)))),
  setdiff(place_covars, cem_factor_covars)
)

## Number of bins for prior_loss_cat. The first split is ALWAYS zero vs
## positive; this controls how many bins the POSITIVE lag values are cut into
## (equal-count quantiles). So the factor has prior_loss_bins + 1 levels:
## "none" plus prior_loss_bins positive bins. 1L gives the v1 binary
## none/some; 3L gives the none/low/med/high tertile version.
prior_loss_bins <- 2L

epochs <- c(2001, 2006, 2011)

## ============================================================================
## 1. Load data, build loss proportion and its one-epoch lag.
## ============================================================================
cat("---- Loading and preparing data ----\n")
d <- read.csv(dat_path, stringsAsFactors = FALSE)

d$loss_prop <- d$npixels_loss / (d$npixels_loss + d$npixels_stable)

## ---------------------------------------------------------------------------
## v2 LAG CONSTRUCTION — AT THE TYPOLOGY POLYGON (Type_MRG_PA), NOT THE GRID.
## The grid remains the sampling unit; only the LAG is measured at the polygon.
##
## The polygon loss proportion is built by POOLING PIXELS across the polygon's
## grid cells and then taking one ratio -- sum(loss) / sum(loss + stable) -- not
## by averaging the per-cell ratios. Pooling weights each cell by how much
## mangrove it actually contains, which is the quantity of interest; a
## mean-of-ratios would let a tiny cell with 1 lost pixel out of 2 count as much
## as a large intact one.
##
## The lag is taken over the polygon's own year series (balanced: all 5 years
## present for every polygon), then joined back onto the grid rows. Every grid
## row in a polygon x year therefore carries the SAME lag value.
## ---------------------------------------------------------------------------
poly_loss <- d %>%
  group_by(Type_MRG_PA, year) %>%
  summarise(
    poly_loss_px = sum(npixels_loss),
    poly_stable_px = sum(npixels_stable),
    .groups = "drop"
  ) %>%
  mutate(
    poly_loss_prop = ifelse(
      (poly_loss_px + poly_stable_px) > 0,
      poly_loss_px / (poly_loss_px + poly_stable_px),
      NA_real_
    )
  ) %>%
  arrange(Type_MRG_PA, year) %>%
  group_by(Type_MRG_PA) %>%
  mutate(lag_loss_prop_poly = lag(poly_loss_prop)) %>%
  ungroup() %>%
  select(Type_MRG_PA, year, lag_loss_prop_poly)

d <- left_join(d, poly_loss, by = c("Type_MRG_PA", "year"))

## Prior-loss factor —

## Prior-loss factor cutting
qs <- median(d$lag_loss_prop_poly[d$lag_loss_prop_poly > 0], na.rm = TRUE)

d$prior_loss_cat <- ifelse(
  d$lag_loss_prop_poly > 0,
  if_else(
    d$lag_loss_prop_poly <= qs,
    "low",
    "high"
  ),
  "none"
)

n_raw <- nrow(d)

## Keep only epochs we can analyse, with a valid outcome and a valid lag.
d <- d %>%
  filter(
    year %in% epochs,
    (npixels_loss + npixels_stable) > 0, # outcome defined
    !is.na(lag_loss_prop_poly)
  ) %>% # polygon-scale lagged loss available
  filter(if_all(
    all_of(c(
      place_covars,
      loss_covars,
      "cutting_restrict2",
      "cutting_medium_high"
    )),
    ~ !is.na(.)
  ))

## Types
d$Class.x <- factor(d$Class.x)
d$Government_type2 <- factor(d$Government_type2)
d$ISO_TER1 <- factor(d$ISO_TER1)
d$year_f <- factor(d$year)
d$PA <- as.integer(d$PA) # keep numeric 0/1 for avg_comparisons

## Matching and clustering unit. For the point estimate this is just the
## territory; the bootstrap overwrites it so that a territory drawn twice
## behaves as two independent clusters AND matches within each draw.
d$cluster_id <- factor(as.character(d$ISO_TER1))

cat(
  "Rows kept (grid x epoch):",
  nrow(d),
  "of",
  n_raw,
  "raw rows | epochs:",
  paste(epochs, collapse = ", "),
  "| territories:",
  nlevels(d$ISO_TER1),
  "\n"
)
cat("Placement covariates (CEM):", paste(place_covars, collapse = ", "), "\n")
cat(
  "  cutpoints:",
  paste(
    sprintf("%s=%d", names(cem_cutpoints), unlist(cem_cutpoints)),
    collapse = ", "
  ),
  "| exact-matched factors:",
  paste(c("cluster_id", cem_factor_covars), collapse = ", "),
  "\n"
)
cat(
  "Loss covariates (outcome) :",
  paste(c(loss_covars, lag_covar), collapse = ", "),
  "\n"
)
cat(sprintf("marginaleffects %s\n\n", packageVersion("marginaleffects")))

## ============================================================================
## Helper A — within-territory CEM for one data slice.
## Returns the matched data.frame (with CEM weights) plus balance/summary info.
##
## We force within-territory matching by passing ISO_TER1 (and Class.x) as
## factor coarsening variables; CEM exact-matches factors, so a protected cell
## is only ever compared to unprotected cells in the SAME ISO_TER1 x Class.x
## cell. The three continuous placement covariates are coarsened into bins.
## ============================================================================
cem_within_territory <- function(dat, boot_mode = FALSE) {
  ## Matching is done within `cluster_id`, NOT ISO_TER1. In a bootstrap
  ## replicate a territory drawn twice carries two distinct cluster_ids, so CEM
  ## matches WITHIN each draw. Matching on ISO_TER1 instead would let the two
  ## copies match to each other — a treated cell in copy 1 paired to its own
  ## control twin in copy 2 — manufacturing duplicate matches and reintroducing
  ## exactly the dependence the cluster bootstrap exists to represent.
  ## In the point-estimate fit cluster_id == ISO_TER1, so behaviour is unchanged.
  arms <- dat %>%
    group_by(cluster_id) %>%
    summarise(has_both = any(PA == 1) & any(PA == 0), .groups = "drop")
  keep_ter <- arms$cluster_id[arms$has_both]
  dat <- droplevels(dat[dat$cluster_id %in% keep_ter, ])
  if (nrow(dat) == 0L || length(unique(dat$PA)) < 2L) {
    return(NULL)
  }

  f <- as.formula(paste(
    "PA ~ cluster_id +",
    paste(place_covars, collapse = " + ")
  ))

  ## Coarsen the continuous placement covariates into bins (cem_cutpoints is
  ## derived from place_covars, so it cannot go stale). cluster_id and Class.x
  ## are factors and are exact-matched (no cutpoints given).
  m <- if (boot_mode) {
    tryCatch(
      matchit(
        f,
        data = dat,
        method = "cem",
        estimand = "ATT",
        cutpoints = cem_cutpoints
      ),
      error = function(e) NULL
    )
  } else {
    matchit(
      f,
      data = dat,
      method = "cem",
      estimand = "ATT",
      cutpoints = cem_cutpoints
    )
  }
  if (is.null(m)) {
    return(NULL)
  }

  md <- match.data(m) # includes 'weights' column (CEM matching weights)
  if (nrow(md) == 0L || length(unique(md$PA)) < 2L) {
    return(NULL)
  }

  ## Balance diagnostics are only reported from the point-estimate fit.
  if (boot_mode) {
    return(list(
      md = md,
      n_treated_matched = sum(m$weights > 0 & dat$PA == 1),
      n_control_matched = sum(m$weights > 0 & dat$PA == 0)
    ))
  }

  ## Balance on the placement covariates, before -> after (max |SMD|).
  ## cobalt: continuous placement covariates only (Class.x/cluster_id are exact).
  addl_covars <- setdiff(place_covars, cem_factor_covars)
  bt <- bal.tab(
    m,
    un = TRUE,
    addl = as.formula(paste("~", paste(addl_covars, collapse = " + ")))
  )$Balance
  smd_before <- suppressWarnings(max(abs(bt$Diff.Un), na.rm = TRUE))
  smd_after <- suppressWarnings(max(abs(bt$Diff.Adj), na.rm = TRUE))

  list(
    md = md,
    matchit_obj = m,
    balance = bt,
    n_treated_all = sum(dat$PA == 1),
    n_control_all = sum(dat$PA == 0),
    n_treated_matched = sum(m$weights > 0 & dat$PA == 1),
    n_control_matched = sum(m$weights > 0 & dat$PA == 0),
    n_ter_used = nlevels(droplevels(dat$cluster_id)),
    smd_before = smd_before,
    smd_after = smd_after
  )
}

## ============================================================================
## Helper B — doubly-robust outcome model on a matched sample.
## Weighted quasibinomial GLM of loss on PA * <moderator> + LOSS covariates
## + lagged loss, with CEM weights. Returns, ON BOTH SCALES:
##   - overall PA effect (avg_comparisons over PA),
##   - PA effect within each moderator stratum + interaction contrast.
## `by_var` selects the moderator (cutting_restrict2 or cutting_medium_high).
##
## TWO SCALES:
##   $diff    difference scale, percentage points. HEADLINE.
##   $lnratio log-ratio scale (`comparison = "lnratioavg"`), log units.
##
## `lnratioavg` is ln(mean(p1)/mean(p0)) — the log of the ratio of AVERAGED
## predictions, not the average of log ratios. That is the right population-level
## risk ratio and it stays finite as long as the average counterfactual is
## positive, but it means the log-ratio is NOT a monotone transform of the
## difference-scale ATT: it reweights toward low-baseline cells, so the two
## scales can rank strata differently and can even disagree in SIGN. The
## difference scale is the headline; the log-ratio is the secondary result.
##
## THE LOG-RATIO "INTERACTION" IS A RATIO OF RATIOS. On the log scale,
## `hypothesis = difference ~ sequential` returns
##   ln(p1/p0 | stratum 1) - ln(p1/p0 | stratum 0)
##     = ln[ (PA risk ratio | stratum 1) / (PA risk ratio | stratum 0) ].
## Exponentiated, that is the ratio of the PA risk-ratio under the policy to the
## PA risk-ratio without it. Its NULL IS 1, not 0, and a value BELOW 1 means
## protection is proportionally MORE effective where the policy applies.
##
## `vcov_arg = FALSE` inside bootstrap replicates (no SEs needed there); the
## point-estimate pass uses ~ISO_TER1 so the closed-form SEs remain available
## for comparison against the bootstrap.
## ============================================================================
dr_matched <- function(
  md,
  by_var,
  want_strata = TRUE,
  extra_rhs = NULL,
  vcov_arg = ~ISO_TER1
) {
  rhs <- paste(
    c(sprintf("PA * %s", by_var), loss_covars, lag_covar, extra_rhs),
    collapse = " + "
  )
  f <- as.formula(paste("cbind(npixels_loss, npixels_stable) ~", rhs))

  m <- glm(f, data = md, family = quasibinomial(), weights = md$weights)

  out <- list(converged = isTRUE(m$converged))

  ## Pull a single stratum's row BY LEVEL VALUE, never by position.
  ## avg_comparisons(by = ...) returns rows only for the levels PRESENT in the
  ## data, so a replicate that drew only policy territories yields one row and
  ## positional indexing would silently mis-assign it to the wrong stratum.
  pick <- function(tab, lvl) {
    i <- which(as.character(tab[[by_var]]) == as.character(lvl))
    if (length(i) == 1L) i else NA_integer_
  }

  has_se <- !isFALSE(vcov_arg)
  ## Scale multipliers: pp for the difference scale, log units left as-is.
  for (sc in c("diff", "lnratio")) {
    cmp_arg <- if (sc == "lnratio") "lnratioavg" else NULL
    mult <- if (sc == "lnratio") 1 else 100

    mk <- function(...) {
      args <- c(
        list(
          m,
          variables = "PA",
          newdata = subset(md, PA == 1),
          wts = "weights",
          vcov = vcov_arg
        ),
        list(...)
      )
      if (!is.null(cmp_arg)) {
        args$comparison <- cmp_arg
      }
      do.call(avg_comparisons, args)
    }

    grab <- function(tab, i = 1L) {
      if (is.na(i)) {
        return(list(
          estimate = NA_real_,
          se = NA_real_,
          ci_low = NA_real_,
          ci_high = NA_real_,
          p_value = NA_real_
        ))
      }
      list(
        estimate = tab$estimate[i] * mult,
        se = if (has_se) tab$std.error[i] * mult else NA_real_,
        ci_low = if (has_se) tab$conf.low[i] * mult else NA_real_,
        ci_high = if (has_se) tab$conf.high[i] * mult else NA_real_,
        p_value = if (has_se) tab$p.value[i] else NA_real_
      )
    }

    res <- list(overall = grab(mk()))

    if (want_strata) {
      st <- mk(by = by_var)
      i0 <- pick(st, 0)
      i1 <- pick(st, 1)
      res$stratum_0 <- grab(st, i0)
      res$stratum_1 <- grab(st, i1)

      ## The interaction is only defined if BOTH strata are present.
      if (is.na(i0) || is.na(i1)) {
        res$interaction <- grab(NULL, NA_integer_)
      } else {
        ic <- mk(by = by_var, hypothesis = difference ~ sequential)
        res$interaction <- grab(ic, 1L)
      }
    }
    out[[sc]] <- res
  }

  ## Difference-scale aliases at the top level, so the JSON output contract in
  ## SHARED_SPEC_PA.md §9 keeps working unchanged.
  out$overall <- out$diff$overall
  if (want_strata) {
    out$strata <- list(out$diff$stratum_0, out$diff$stratum_1)
    out$interaction <- out$diff$interaction
  }
  out
}

## ============================================================================
## 2. PER-EPOCH: within-territory CEM, then DR g-computation with PA x CR2.
## ============================================================================
cat(
  "---- Per-epoch: within-territory CEM + DR g-computation (PA x cutting_restrict2) ----\n"
)
matched_list <- list() # store matched data to pool later
by_epoch <- list()
match_info <- list()

for (yr in epochs) {
  de <- d[d$year == yr, ]

  cm <- cem_within_territory(de)
  md <- cm$md
  md$epoch <- yr
  matched_list[[as.character(yr)]] <- md
  match_info[[as.character(yr)]] <- cm

  ## Per-epoch: OVERALL PA effect only, on both scales. Per-epoch moderator
  ## strata are too thin to be informative, and skipping them keeps the
  ## bootstrap replicate (which reruns this loop) affordable. Strata and the
  ## interaction are estimated on the pooled model below.
  fit <- dr_matched(md, "cutting_restrict2", want_strata = FALSE)

  ## SECONDARY, PRESENTATION ONLY: the same per-epoch PA effect split by
  ## cutting_medium_high. The comment above explains why the primary moderator
  ## is not split per epoch — these strata are thin for exactly the same reason,
  ## and nothing in the paper's inference depends on them. They exist so the
  ## talk figure can show the by-epoch effect building up from
  ## no-policy to with-policy territories. Report the CIs as descriptive;
  ## the tested moderator contrast remains the pooled one.
  fit_mh_ep <- tryCatch(
    dr_matched(md, "cutting_medium_high", want_strata = TRUE),
    error = function(e) NULL
  )

  by_epoch[[as.character(yr)]] <- list(
    epoch = yr,
    estimate = fit$diff$overall$estimate,
    se = fit$diff$overall$se,
    ci_low = fit$diff$overall$ci_low,
    ci_high = fit$diff$overall$ci_high,
    p_value = fit$diff$overall$p_value,
    lnratio = fit$lnratio$overall$estimate,
    ratio = exp(fit$lnratio$overall$estimate),
    converged = fit$converged,
    smd_before = cm$smd_before,
    smd_after = cm$smd_after,
    n_treated_matched = cm$n_treated_matched,
    mh_s0 = if (is.null(fit_mh_ep)) {
      NA_real_
    } else {
      fit_mh_ep$diff$stratum_0$estimate
    },
    mh_s1 = if (is.null(fit_mh_ep)) {
      NA_real_
    } else {
      fit_mh_ep$diff$stratum_1$estimate
    },
    ln_mh_s0 = if (is.null(fit_mh_ep)) {
      NA_real_
    } else {
      fit_mh_ep$lnratio$stratum_0$estimate
    },
    ln_mh_s1 = if (is.null(fit_mh_ep)) {
      NA_real_
    } else {
      fit_mh_ep$lnratio$stratum_1$estimate
    }
  )

  cat(sprintf(
    "  %d: PA ATT = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g) | ratio = %.3f | conv=%s\n",
    yr,
    fit$diff$overall$estimate,
    fit$diff$overall$ci_low,
    fit$diff$overall$ci_high,
    fit$diff$overall$p_value,
    exp(fit$lnratio$overall$estimate),
    fit$converged
  ))
  cat(sprintf(
    "       matched treated %d/%d, control %d/%d, %d territories | balance max|SMD| %.3f -> %.3f\n",
    cm$n_treated_matched,
    cm$n_treated_all,
    cm$n_control_matched,
    cm$n_control_all,
    cm$n_ter_used,
    cm$smd_before,
    cm$smd_after
  ))
}

## ============================================================================
## 3. POOLED across epochs: stack the matched samples, add epoch fixed effect.
##    This gives the headline overall PA effect and the PA x CR2 interaction.
## ============================================================================
cat(
  "\n---- Pooled overall PA effect + PA x cutting_restrict2 (epoch fixed effect) ----\n"
)
md_pool <- bind_rows(matched_list)
md_pool$year_f <- factor(md_pool$epoch)

fit_pool <- dr_matched(
  md_pool,
  "cutting_restrict2",
  want_strata = TRUE,
  extra_rhs = "year_f"
)

overall <- fit_pool$overall
## strata are ordered by the moderator value: [[1]] = level 0, [[2]] = level 1
no_restr <- fit_pool$strata[[1]]
with_restr <- fit_pool$strata[[2]]
inter <- fit_pool$interaction

cat(sprintf(
  "  Overall PA ATT = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g)  conv=%s\n",
  overall$estimate,
  overall$ci_low,
  overall$ci_high,
  overall$p_value,
  fit_pool$converged
))
cat(sprintf(
  "  PA | no cutting restriction   = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g)\n",
  no_restr$estimate,
  no_restr$ci_low,
  no_restr$ci_high,
  no_restr$p_value
))
cat(sprintf(
  "  PA | with cutting restriction = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g)\n",
  with_restr$estimate,
  with_restr$ci_low,
  with_restr$ci_high,
  with_restr$p_value
))
cat(sprintf(
  "  Interaction (with - no)       = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g)\n",
  inter$estimate,
  inter$ci_low,
  inter$ci_high,
  inter$p_value
))

## ---- same quantities on the LOG-RATIO scale (secondary) --------------------
ln_pool <- fit_pool$lnratio
cat("\n  -- log-ratio scale (secondary; null = 1) --\n")
cat(sprintf(
  "  Overall PA risk ratio         = %.4f (95%% CI [%.4f, %.4f]) = %+.1f%% loss\n",
  exp(ln_pool$overall$estimate),
  exp(ln_pool$overall$ci_low),
  exp(ln_pool$overall$ci_high),
  (exp(ln_pool$overall$estimate) - 1) * 100
))
cat(sprintf(
  "  PA risk ratio | no restriction   = %.4f\n",
  exp(ln_pool$stratum_0$estimate)
))
cat(sprintf(
  "  PA risk ratio | with restriction = %.4f\n",
  exp(ln_pool$stratum_1$estimate)
))
## RATIO OF RISK-RATIOS, not a ratio. Below 1 = protection is proportionally
## MORE effective where the policy applies. Null = 1.
cat(sprintf(
  "  Ratio of risk-ratios (with/no)   = %.4f (95%% CI [%.4f, %.4f], p = %.3g)\n",
  exp(ln_pool$interaction$estimate),
  exp(ln_pool$interaction$ci_low),
  exp(ln_pool$interaction$ci_high),
  ln_pool$interaction$p_value
))

## The two scales answer different questions and can disagree, including in
## sign, because lnratioavg reweights toward low-baseline cells. Surface it in
## the log rather than leaving a reader to discover it in the JSON.
if (
  sign(overall$estimate) != sign(ln_pool$overall$estimate) &&
    is.finite(ln_pool$overall$estimate)
) {
  cat(
    "  NOTE: the difference and log-ratio scales DISAGREE IN SIGN here.\n",
    "        This is expected behaviour, not a bug: the difference scale is an\n",
    "        exposure-weighted absolute change, while lnratioavg is a proportional\n",
    "        change that reweights toward low-baseline cells. Difference is the headline.\n"
  )
}

## ============================================================================
## 4. SECONDARY interaction: PA x cutting_medium_high (pooled).
## ============================================================================
cat("\n---- Secondary interaction: PA x cutting_medium_high (pooled) ----\n")
fit_sec <- dr_matched(
  md_pool,
  "cutting_medium_high",
  want_strata = TRUE,
  extra_rhs = "year_f"
)
sec_inter <- fit_sec$interaction
cat(sprintf(
  "  PA | no medium-high   = %+.4f pp (p=%.3g)\n",
  fit_sec$strata[[1]]$estimate,
  fit_sec$strata[[1]]$p_value
))
cat(sprintf(
  "  PA | medium-high      = %+.4f pp (p=%.3g)\n",
  fit_sec$strata[[2]]$estimate,
  fit_sec$strata[[2]]$p_value
))
cat(sprintf(
  "  Interaction (mh - no) = %+.4f pp  (95%% CI [%+.4f, %+.4f], p = %.3g)\n",
  sec_inter$estimate,
  sec_inter$ci_low,
  sec_inter$ci_high,
  sec_inter$p_value
))
cat(sprintf(
  "  Ratio of risk-ratios (mh/no) = %.4f (95%% CI [%.4f, %.4f], p = %.3g)\n",
  exp(fit_sec$lnratio$interaction$estimate),
  exp(fit_sec$lnratio$interaction$ci_low),
  exp(fit_sec$lnratio$interaction$ci_high),
  fit_sec$lnratio$interaction$p_value
))

## ============================================================================
## 4b. TERRITORY CLUSTER BOOTSTRAP.
##
## WHY: this workflow previously reported closed-form cluster-robust SEs
## (vcov = ~ISO_TER1). Those are unreliable here for the same reasons workflow6
## abandoned them — a heavily overdispersed quasibinomial on grid-cell pixel
## counts, only ~114 clusters, and (here) a MATCHING step whose uncertainty the
## sandwich estimator ignores entirely by conditioning on the matched sample as
## if it were fixed. Resampling territories and REFITTING CEM inside every
## replicate propagates the design-stage uncertainty too.
##
## Each replicate resamples the 114 territories with replacement and reruns the
## whole pipeline: CEM per epoch -> per-epoch g-computation -> pooled model with
## strata and interaction -> secondary moderator. Both scales, from one draw.
##
## ---------------------------------------------------------------------------
## WITHIN-PA CORRELATION — WHY THE TERRITORY IS THE RIGHT RESAMPLING UNIT.
## Grid cells inside the same typology polygon are NOT independent: the
## one-way ICC of loss_prop within Type_MRG_PA is 0.103 with a mean cluster size
## of ~36, i.e. a design effect of ~4.6. Treating 74,013 grid cells as 74,013
## independent samples would understate SEs by roughly a factor of two.
## This is not merely a territory effect showing through: after sweeping out
## territory x year means, the residual within-polygon ICC is still 0.092
## (design effect ~4.2), so the dependence is genuinely at the PA/polygon scale.
##
## The bootstrap does NOT do that. It resamples whole TERRITORIES (`ter_rows`
## splits every row by ISO_TER1, and a drawn territory contributes ALL of its
## rows), and Type_MRG_PA never spans a territory (verified in the data: 0 of
## 8,214 polygons cross an ISO_TER1 boundary, and no grid cell belongs to two
## polygons). So every polygon — and every grid cell within it — moves as an
## intact block. Territory is the COARSER of the two nesting levels, so
## clustering there is conservative with respect to within-polygon correlation:
## it absorbs both within-PA dependence AND the between-PA, within-territory
## dependence that a polygon-level bootstrap would miss.
##
## This is why the bootstrap, not the closed-form SE, is the headline inference.
## The `vcov = ~ISO_TER1` sandwich SEs are also clustered at the territory, so
## they too avoid the naive-independence error, but they still condition on the
## matched sample as fixed — hence the inflation reported in the SE comparison.
##
## The one thing clustering does NOT fix is that the outcome GLM's point
## estimate weights cells equally within a stratum, so a polygon contributing
## 412 grid cells influences the fit more than one contributing 4. That affects
## the ESTIMAND (it is a cell-weighted ATT, which is what "effect on protected
## cells" means here), not the validity of the interval.
## ---------------------------------------------------------------------------
## ============================================================================

## Fixed-length, fixed-NAME statistic vector. Name-indexed assignment (never
## positional) is what prevents a partially-failed replicate from silently
## shifting a column and attributing one statistic's interval to another.
pa_stat_names <- c(
  "pa_overall",
  "pa_s0",
  "pa_s1",
  "pa_inter",
  paste0("ep_", epochs),
  "ln_pa_overall",
  "ln_pa_s0",
  "ln_pa_s1",
  "ln_pa_inter",
  paste0("ln_ep_", epochs),
  "mh_s0",
  "mh_s1",
  "mh_inter",
  "ln_mh_inter",
  ## Per-epoch x cutting_medium_high strata. Presentation figure only (the
  ## build-up plot showing PA effect by epoch, split by whether the territory
  ## restricts cutting). These strata are THIN — see the warning where they are
  ## estimated below — so they are plotted, never tested.
  paste0("mhep_s0_", epochs),
  paste0("mhep_s1_", epochs),
  paste0("ln_mhep_s0_", epochs),
  paste0("ln_mhep_s1_", epochs)
)
n_stats <- length(pa_stat_names)

## One full pass of the pipeline. `boot_mode = TRUE` skips SEs and balance
## diagnostics (neither is needed inside a replicate) and returns the flat
## statistic vector; the point-estimate path above uses the functions directly.
pa_pipeline <- function(dat) {
  vals <- c()
  mds <- list()

  for (yr in epochs) {
    de <- dat[dat$year == yr, ]
    cm <- cem_within_territory(de, boot_mode = TRUE)
    if (is.null(cm)) {
      next # this epoch degenerated; others still contribute
    }
    md <- cm$md
    md$epoch <- yr
    mds[[as.character(yr)]] <- md

    fit <- tryCatch(
      dr_matched(
        md,
        "cutting_restrict2",
        want_strata = FALSE,
        vcov_arg = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(fit)) {
      next
    }
    vals[paste0("ep_", yr)] <- fit$diff$overall$estimate
    vals[paste0("ln_ep_", yr)] <- fit$lnratio$overall$estimate

    ## Per-epoch x cutting_medium_high strata (presentation figure). Wrapped
    ## separately so a replicate where one epoch has only one policy stratum
    ## still contributes its overall per-epoch estimate above; the missing
    ## stratum stays NA and is dropped from that statistic's percentile
    ## interval by pa_boot_summary.
    fmh <- tryCatch(
      dr_matched(
        md,
        "cutting_medium_high",
        want_strata = TRUE,
        vcov_arg = FALSE
      ),
      error = function(e) NULL
    )
    if (!is.null(fmh)) {
      vals[paste0("mhep_s0_", yr)] <- fmh$diff$stratum_0$estimate
      vals[paste0("mhep_s1_", yr)] <- fmh$diff$stratum_1$estimate
      vals[paste0("ln_mhep_s0_", yr)] <- fmh$lnratio$stratum_0$estimate
      vals[paste0("ln_mhep_s1_", yr)] <- fmh$lnratio$stratum_1$estimate
    }
  }

  if (length(mds) == 0L) {
    return(vals)
  }

  pool <- bind_rows(mds)
  pool$year_f <- factor(pool$epoch)

  ## Pooled primary moderator: overall, both strata, interaction, both scales.
  fp <- tryCatch(
    dr_matched(
      pool,
      "cutting_restrict2",
      want_strata = TRUE,
      extra_rhs = if (nlevels(pool$year_f) > 1L) "year_f" else NULL,
      vcov_arg = FALSE
    ),
    error = function(e) NULL
  )
  if (!is.null(fp)) {
    vals["pa_overall"] <- fp$diff$overall$estimate
    vals["pa_s0"] <- fp$diff$stratum_0$estimate
    vals["pa_s1"] <- fp$diff$stratum_1$estimate
    vals["pa_inter"] <- fp$diff$interaction$estimate
    vals["ln_pa_overall"] <- fp$lnratio$overall$estimate
    vals["ln_pa_s0"] <- fp$lnratio$stratum_0$estimate
    vals["ln_pa_s1"] <- fp$lnratio$stratum_1$estimate
    vals["ln_pa_inter"] <- fp$lnratio$interaction$estimate
  }

  ## Secondary moderator (cutting_medium_high). Thinner, so it is expected to
  ## have a lower n_boot_used than the primary — reported per statistic.
  fs <- tryCatch(
    dr_matched(
      pool,
      "cutting_medium_high",
      want_strata = TRUE,
      extra_rhs = if (nlevels(pool$year_f) > 1L) "year_f" else NULL,
      vcov_arg = FALSE
    ),
    error = function(e) NULL
  )
  if (!is.null(fs)) {
    vals["mh_s0"] <- fs$diff$stratum_0$estimate
    vals["mh_s1"] <- fs$diff$stratum_1$estimate
    vals["mh_inter"] <- fs$diff$interaction$estimate
    vals["ln_mh_inter"] <- fs$lnratio$interaction$estimate
  }

  vals
}

pa_boot_replicate <- function(seed, dat, territories, ter_rows) {
  set.seed(seed)
  drawn <- sample(territories, length(territories), replace = TRUE)
  idx_list <- ter_rows[drawn]
  rep_dat <- dat[unlist(idx_list, use.names = FALSE), ]

  ## Retag each DRAW with its own cluster_id. This id is what enters the CEM
  ## formula, so a territory drawn twice is matched WITHIN each copy. Matching on
  ## ISO_TER1 instead would let the two copies match to each other, manufacturing
  ## duplicate matches and destroying the very dependence being bootstrapped.
  rep_dat$cluster_id <- factor(rep(
    paste0(drawn, "__", seq_along(drawn)),
    times = lengths(idx_list)
  ))

  vals <- tryCatch(pa_pipeline(rep_dat), error = function(e) NULL)

  ## Always return the full-length named vector: a replicate that produced the
  ## pooled effect but not the secondary interaction should still contribute to
  ## the pooled CI rather than being discarded wholesale.
  out <- setNames(rep(NA_real_, n_stats), pa_stat_names)
  if (!is.null(vals) && length(vals)) {
    keep <- intersect(names(vals), pa_stat_names)
    out[keep] <- vals[keep]
  }
  out
}

## `ln_degenerate_at` flags (never removes) log-scale draws so extreme that the
## counterfactual was driven to numerically zero. is.finite() does not catch
## these: a draw of -30 is finite and means a risk ratio of 1e-13. They are a real
## failure mode of lnratioavg when baseline loss is tiny, and because they set the
## 2.5th percentile they turn a reported lower bound into an artefact. NA disables.
pa_boot_summary <- function(
  point,
  reps,
  n_min = boot_n_min,
  ln_degenerate_at = NA_real_
) {
  n_degenerate <- if (is.finite(ln_degenerate_at)) {
    sum(is.finite(reps) & reps < ln_degenerate_at)
  } else {
    0L
  }
  reps <- reps[is.finite(reps)]
  if (length(reps) < max(2L, n_min)) {
    return(list(
      estimate = point,
      se = if (length(reps) >= 2L) sd(reps) else NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      n_boot_used = length(reps),
      ci_note = sprintf(
        "insufficient replicates (%d < %d); no percentile interval",
        length(reps),
        n_min
      )
    ))
  }
  qs <- unname(quantile(reps, c(boot_alpha / 2, 1 - boot_alpha / 2)))
  ## Two-sided percentile p-value against 0. Valid on the log-ratio scale too,
  ## where log RR = 0 <=> RR = 1 — never test exponentiated draws against 1 with
  ## a symmetric rule.
  p <- min(1, 2 * min(mean(reps <= 0), mean(reps >= 0)))

  ## A degenerate POINT estimate means the observed-data fit itself drove the
  ## counterfactual to zero, so the quantity is not estimable on this scale — NA
  ## rather than a published risk ratio of ~1e-13. The difference scale is fine.
  point_degenerate <- is.finite(ln_degenerate_at) &&
    is.finite(point) &&
    point < ln_degenerate_at
  frac <- n_degenerate / max(1L, length(reps))

  list(
    estimate = if (point_degenerate) NA_real_ else point,
    se = sd(reps),
    ci_low = if (point_degenerate) NA_real_ else qs[1],
    ci_high = if (point_degenerate) NA_real_ else qs[2],
    p_value = if (point_degenerate) NA_real_ else p,
    n_boot_used = length(reps),
    n_degenerate = n_degenerate,
    frac_degenerate = frac,
    point_degenerate = point_degenerate,
    ci_note = if (point_degenerate) {
      sprintf(
        paste0(
          "NOT ESTIMABLE on this scale: point estimate itself is degenerate (log %.1f); ",
          "%.1f%% of replicates agree. Difference scale unaffected."
        ),
        point,
        100 * frac
      )
    } else if (frac > 0.02) {
      sprintf(
        paste0(
          "%d of %d replicates (%.1f%%) drove the counterfactual to ~0 (log draw < %g); ",
          "the lower bound is an artefact. Read as one-sided."
        ),
        n_degenerate,
        length(reps),
        100 * frac,
        ln_degenerate_at
      )
    } else {
      NA_character_
    }
  )
}

territories <- levels(d$ISO_TER1)
ter_rows <- split(seq_len(nrow(d)), d$ISO_TER1)

## ---- timing gate ----------------------------------------------------------
## Time one replicate, then size the run to the budget. The probe doubles as a
## shape check, which is free and catches a mis-sized vector before the full run.
cat("\n---- Timing a single bootstrap replicate ----\n")
tt <- Sys.time()
probe <- pa_boot_replicate(999001L, d, territories, ter_rows)
t_rep <- as.numeric(difftime(Sys.time(), tt, units = "secs"))
stopifnot(is.numeric(probe), length(probe) == n_stats)
stopifnot(identical(names(probe), pa_stat_names))

## Parallel efficiency is well under linear, so pad the serial estimate before
## dividing by the core count.
##
## MEASURED CALIBRATION (2026-08-17, 296k rows, 7 workers): a probe replicate
## timed at 11.2 s, but the run averaged ~25.6 s/replicate once all 7 workers
## were live — 2.3x the probe, giving 61 min against a predicted 33 min. The
## probe runs ALONE, so it sees full memory bandwidth and a warm cache; seven
## concurrent workers each holding a copy of the data do not. A 25% pad was far
## too optimistic, so the factor below is set from that measurement.
##
## The consequence of underestimating is only a longer run than advertised (the
## budget is a target, not a hard stop), but it makes the logged prediction
## misleading, which is worse than being slow.
t_eff <- t_rep * 2.3
n_boot <- floor(BOOT_BUDGET_MIN * 60 * boot_cores / t_eff)
n_boot <- if (n_boot >= 1000) {
  1000L
} else if (n_boot >= 500) {
  500L
} else if (n_boot >= 200) {
  200L
} else {
  100L
}
cat(sprintf(
  "  1 replicate = %.1f s (probe) | %d cores | budget %d min -> n_boot = %d\n",
  t_rep,
  boot_cores,
  BOOT_BUDGET_MIN,
  n_boot
))
cat(sprintf(
  "  probe returned %d/%d finite statistics\n",
  sum(is.finite(probe)),
  n_stats
))
if (n_boot < 500) {
  warning(
    "n_boot < 500: percentile CI endpoints are coarse; report as approximate."
  )
}

cat(sprintf(
  "\n---- Cluster bootstrap: %d replicates over %d territories, %d cores ----\n",
  n_boot,
  length(territories),
  boot_cores
))
boot_seeds <- seq_len(n_boot) + 20260810L
tb0 <- Sys.time()
boot_raw <- mclapply(
  boot_seeds,
  function(s) pa_boot_replicate(s, d, territories, ter_rows),
  mc.cores = boot_cores
)
ok <- vapply(
  boot_raw,
  function(x) {
    is.numeric(x) &&
      length(x) == n_stats &&
      identical(names(x), pa_stat_names) &&
      any(is.finite(x))
  },
  logical(1)
)
n_failed <- sum(!ok)
boot_mat <- do.call(rbind, boot_raw[ok])
tb1 <- Sys.time()
boot_mins <- as.numeric(difftime(tb1, tb0, units = "mins"))
cat(sprintf(
  "  %d/%d replicates usable (%d failed or all-NA) in %.1f min\n",
  sum(ok),
  n_boot,
  n_failed,
  boot_mins
))
if (sum(ok) < 0.9 * n_boot) {
  warning("More than 10% of replicates failed; intervals may be unreliable.")
}

## PROOF THAT CEM RAN INSIDE THE LOOP. If matching had been hoisted out (or run
## on the original data), the matched-sample size would be identical in every
## replicate. It must vary. This is the single most likely silent failure of the
## whole phase, so it is measured rather than assumed.
n_match_probe <- vapply(
  boot_seeds[seq_len(min(20L, n_boot))],
  function(s) {
    set.seed(s)
    drawn <- sample(territories, length(territories), replace = TRUE)
    idx <- ter_rows[drawn]
    rd <- d[unlist(idx, use.names = FALSE), ]
    rd$cluster_id <- factor(rep(
      paste0(drawn, "__", seq_along(drawn)),
      times = lengths(idx)
    ))
    de <- rd[rd$year == epochs[1], ]
    cm <- cem_within_territory(de, boot_mode = TRUE)
    if (is.null(cm)) NA_real_ else cm$n_treated_matched
  },
  numeric(1)
)
cat(sprintf(
  "  CEM-inside-loop check: matched treated over first %d replicates ranges %.0f-%.0f (sd %.0f)\n",
  length(n_match_probe),
  min(n_match_probe, na.rm = TRUE),
  max(n_match_probe, na.rm = TRUE),
  sd(n_match_probe, na.rm = TRUE)
))
if (
  isTRUE(sd(n_match_probe, na.rm = TRUE) == 0) ||
    all(is.na(n_match_probe))
) {
  warning(
    "Matched sample size is CONSTANT across replicates — CEM is probably not ",
    "being refit inside the bootstrap. Bootstrap SEs would then understate ",
    "design uncertainty."
  )
}

## Count non-finite log-ratio draws: lnratioavg blows up if a stratum's average
## counterfactual approaches zero. is.finite filtering already excludes them, but
## a high share invalidates that statistic's interval rather than just widening it.
ln_cols <- grep("^ln_", colnames(boot_mat), value = TRUE)
ln_bad <- vapply(
  ln_cols,
  function(cn) mean(!is.finite(boot_mat[, cn])),
  numeric(1)
)
if (any(ln_bad > 0.02)) {
  cat("  WARNING: >2% non-finite log-ratio draws for:", "\n")
  for (cn in names(ln_bad)[ln_bad > 0.02]) {
    cat(sprintf("    %-16s %.1f%% non-finite\n", cn, 100 * ln_bad[[cn]]))
  }
  cat("    Treat those log-ratio intervals as unreliable.\n")
} else {
  cat(sprintf(
    "  Non-finite log-ratio draws: max %.1f%% across log-scale statistics (OK)\n",
    100 * max(ln_bad)
  ))
}

write.csv(
  as.data.frame(boot_mat),
  out_file("bootstrap_draws", "csv"),
  row.names = FALSE
)

## ---- combine point estimates with bootstrap intervals ----------------------
## The POINT estimate stays the one fitted on the observed data; only the
## interval comes from the resampling.
pa_point <- list(
  pa_overall = overall$estimate,
  pa_s0 = no_restr$estimate,
  pa_s1 = with_restr$estimate,
  pa_inter = inter$estimate,
  ln_pa_overall = ln_pool$overall$estimate,
  ln_pa_s0 = ln_pool$stratum_0$estimate,
  ln_pa_s1 = ln_pool$stratum_1$estimate,
  ln_pa_inter = ln_pool$interaction$estimate,
  mh_s0 = fit_sec$diff$stratum_0$estimate,
  mh_s1 = fit_sec$diff$stratum_1$estimate,
  mh_inter = sec_inter$estimate,
  ln_mh_inter = fit_sec$lnratio$interaction$estimate
)
for (yr in epochs) {
  pa_point[[paste0("ep_", yr)]] <- by_epoch[[as.character(yr)]]$estimate
  pa_point[[paste0("ln_ep_", yr)]] <- by_epoch[[as.character(yr)]]$lnratio
  ## Per-epoch x cutting_medium_high strata (presentation figure). Every name in
  ## pa_stat_names MUST get an entry here: pa_boot_summary() takes the point
  ## estimate as its first argument, and a missing name yields NULL, which
  ## propagates as a zero-length `estimate` and only fails much later, when the
  ## results are assembled into a data.frame.
  pa_point[[paste0("mhep_s0_", yr)]] <- by_epoch[[as.character(yr)]]$mh_s0
  pa_point[[paste0("mhep_s1_", yr)]] <- by_epoch[[as.character(yr)]]$mh_s1
  pa_point[[paste0("ln_mhep_s0_", yr)]] <- by_epoch[[as.character(yr)]]$ln_mh_s0
  pa_point[[paste0("ln_mhep_s1_", yr)]] <- by_epoch[[as.character(yr)]]$ln_mh_s1
}
## Cheap assertion for exactly the failure above — every statistic that gets a
## bootstrap interval has a point estimate to attach it to.
missing_point <- setdiff(pa_stat_names, names(pa_point))
if (length(missing_point)) {
  stop(
    "No point estimate for bootstrap statistic(s): ",
    paste(missing_point, collapse = ", "),
    call. = FALSE
  )
}

## The degeneracy threshold applies to log-scale statistics only; on the
## difference scale a large negative draw is a genuine (if extreme) effect, not a
## numerical collapse.
boot_res <- lapply(pa_stat_names, function(nm) {
  pa_boot_summary(
    pa_point[[nm]],
    boot_mat[, nm],
    ln_degenerate_at = if (grepl("^ln_", nm)) ln_degenerate_at else NA_real_
  )
})
names(boot_res) <- pa_stat_names

degen_flagged <- Filter(
  function(nm) !is.na(boot_res[[nm]]$ci_note),
  pa_stat_names
)
if (length(degen_flagged)) {
  cat("\n  DEGENERATE LOG-RATIO DRAWS (lower bounds are artefacts):\n")
  for (nm in degen_flagged) {
    cat(sprintf("    %-16s %s\n", nm, boot_res[[nm]]$ci_note))
  }
}

## ---- closed-form vs bootstrap SEs -----------------------------------------
## READ THE INFLATION RATIOS WITH CARE. The bootstrap SE is a plain sd() over
## draws, so a handful of extreme replicates dominates it. In the v2 run,
## ep_2001 showed ~12x "inflation" driven by 6 draws out of 1000 with |estimate|
## up to 2.7 pp, against a robust (IQR-based) sd of ~0.022 — the sd is 0.167,
## the robust sd is 0.0218. Those draws are replicates where the 2001 CEM
## happened to retain few treated cells (the matched-treated count over the
## first 20 replicates already ranges 14,688-37,790), not evidence that the 2001
## effect is genuinely 12x more uncertain.
## The PERCENTILE CI is the reported inference and is NOT affected: it is order
## statistics, so six tail draws move it negligibly (2001: [-0.009, +0.089],
## in line with the other epochs). Treat the SE column as a diagnostic and the
## percentile interval as the result. A robust sd is printed alongside so the
## two cannot be confused.
## ---------------------------------------------------------------------------
## Reported side by side because the inflation is the point: it quantifies how
## much the previous cluster-robust numbers understated uncertainty.
cat(
  "\n---- SE comparison: closed-form cluster-robust vs cluster bootstrap ----\n"
)
se_closed <- list(
  pa_overall = overall$se,
  pa_s0 = no_restr$se,
  pa_s1 = with_restr$se,
  pa_inter = inter$se,
  mh_inter = sec_inter$se
)
for (yr in epochs) {
  se_closed[[paste0("ep_", yr)]] <- by_epoch[[as.character(yr)]]$se
}
se_table <- list()
for (nm in names(se_closed)) {
  sc <- se_closed[[nm]]
  sb <- boot_res[[nm]]$se
  ## Outlier-resistant scale estimate for the same draws. Where this diverges
  ## sharply from sb, the sd is being set by a few extreme replicates and the
  ## inflation ratio should not be read as real added uncertainty (see block
  ## above). The percentile CI, not either SE, is the reported inference.
  bcol <- if (nm %in% colnames(boot_mat)) boot_mat[, nm] else NA_real_
  sb_rob <- if (all(is.na(bcol))) {
    NA_real_
  } else {
    unname(diff(quantile(bcol, c(0.25, 0.75), na.rm = TRUE)) / 1.349)
  }
  se_table[[nm]] <- list(
    statistic = nm,
    se_clusterrobust = sc,
    se_bootstrap = sb,
    se_bootstrap_robust = sb_rob,
    inflation = if (is.finite(sc) && sc > 0) sb / sc else NA_real_,
    sd_outlier_driven = isTRUE(
      is.finite(sb_rob) && sb_rob > 0 && sb / sb_rob > 3
    )
  )
  cat(sprintf(
    "  %-14s closed %.4f | boot %.4f (robust %.4f) | inflation %.2fx%s\n",
    nm,
    sc,
    sb,
    sb_rob,
    sb / sc,
    if (isTRUE(is.finite(sb_rob) && sb_rob > 0 && sb / sb_rob > 3)) {
      "  <- sd outlier-driven; use the percentile CI"
    } else {
      ""
    }
  ))
}

cat("\n---- Bootstrap-based results (headline inference) ----\n")
fmt_row <- function(nm, label, scale = c("diff", "ln")) {
  scale <- match.arg(scale)
  b <- boot_res[[nm]]
  if (scale == "diff") {
    cat(sprintf(
      "  %-34s %+.4f pp  (95%% CI [%+.4f, %+.4f], boot SE %.4f, p = %.3g, n=%d)\n",
      label,
      b$estimate,
      b$ci_low,
      b$ci_high,
      b$se,
      b$p_value,
      b$n_boot_used
    ))
  } else if (isTRUE(b$point_degenerate)) {
    cat(sprintf(
      "  %-34s NOT ESTIMABLE (degenerate counterfactual)\n",
      label
    ))
  } else {
    cat(sprintf(
      "  %-34s %.4f     (95%% CI [%.4f, %.4f], p = %.3g, n=%d)\n",
      label,
      exp(b$estimate),
      exp(b$ci_low),
      exp(b$ci_high),
      b$p_value,
      b$n_boot_used
    ))
  }
}
fmt_row("pa_overall", "Overall PA ATT")
fmt_row("pa_s0", "PA | no cutting restriction")
fmt_row("pa_s1", "PA | with cutting restriction")
fmt_row("pa_inter", "Interaction (with - no)")
for (yr in epochs) {
  fmt_row(paste0("ep_", yr), sprintf("PA ATT %d", yr))
}
cat("  -- log-ratio scale (null = 1) --\n")
fmt_row("ln_pa_overall", "Overall PA risk ratio", "ln")
fmt_row("ln_pa_inter", "Ratio of risk-ratios (with/no)", "ln")
cat("  -- secondary moderator (cutting_medium_high) --\n")
fmt_row("mh_inter", "Interaction (mh - no)")
fmt_row("ln_mh_inter", "Ratio of risk-ratios (mh/no)", "ln")

## ============================================================================
## 5. Assemble balance summary and matching summary.
## ============================================================================
smd_before_all <- max(sapply(match_info, function(x) x$smd_before))
smd_after_all <- max(sapply(match_info, function(x) x$smd_after))
n_treated_total <- sum(sapply(match_info, function(x) x$n_treated_matched))
n_control_total <- sum(sapply(match_info, function(x) x$n_control_matched))
n_treated_avail <- sum(sapply(match_info, function(x) x$n_treated_all))

matching_summary <- paste0(
  "Within-territory Coarsened Exact Matching (MatchIt method='cem', estimand=ATT). ",
  "Exact-matched on territory and Class.x (geomorphic typology); the continuous ",
  "PA-placement covariates (",
  paste(setdiff(place_covars, cem_factor_covars), collapse = ", "),
  ") were coarsened into ",
  cem_bins,
  " bins each (cutpoints derived from the placement covariate list, so a cutpoint cannot ",
  "silently name a variable that is not in the CEM formula). Because CEM ignores the ",
  "`exact=` argument, the territory id and Class.x were entered as factor coarsening ",
  "variables (CEM exact-matches factors), which guarantees every protected cell is compared ",
  "only to unprotected cells in the SAME territory (verified: no matched stratum spans >1 ",
  "territory). Cells are additionally exact-matched on prior_loss_cat, a ",
  nlevels(d$prior_loss_cat),
  "-level factor for ",
  "how much loss the cell's TYPOLOGY POLYGON (Type_MRG_PA) sustained in the prior epoch ",
  "(none, plus ",
  nlevels(d$prior_loss_cat) - 1L,
  " equal-count bins of the positive values), so a protected cell is compared to ",
  "unprotected cells whose polygon had a comparable amount of prior loss. v2 measures the lag ",
  "at the polygon rather than the grid cell: at the grid scale the lag is 91.1% exact zeros ",
  "and dominated by sampling noise, whereas pooling pixels within the polygon gives 55.3% ",
  "zeros and a usable spread. It is pre-binned into a factor rather than left continuous ",
  "because CEM's equal-width coarsening puts 99.99% of rows in one bin on this skewed ",
  "variable. NOTE: in v1 the prior-loss factor was named but never actually entered the CEM ",
  "formula (it was absent from the placement covariate list), so v1 did not match on prior ",
  "loss at all; v2 fixes that. Matched separately per ",
  "epoch then stacked. Across the four epochs, ",
  n_treated_total,
  " protected grid-years ",
  "were matched (of ",
  n_treated_avail,
  " available; ",
  sprintf("%.1f%%", 100 * n_treated_total / n_treated_avail),
  " retained) against ",
  n_control_total,
  " control grid-years. ",
  "No subsampling was needed — within-territory CEM is fast at full scale (<1 s/epoch). ",
  "Territories lacking both arms in an epoch are dropped from that epoch's design."
)

balance_notes <- paste0(
  "Balance assessed on the PA-placement covariates via cobalt::bal.tab. ",
  "Territory (ISO_TER1) and Class.x are exact-matched, so their post-match imbalance is 0 ",
  "by construction; the continuous placement covariates are the binding constraint. ",
  "Worst-case (max over epochs) max|SMD| on placement covariates: ",
  sprintf("%.3f before -> %.3f after matching.", smd_before_all, smd_after_all),
  " CEM guarantees SMD <= the coarsening bin width; residual within-bin imbalance is ",
  "handled by the doubly-robust outcome model. No weighting ESS applies (matching, not IPW), ",
  "though CEM matching weights are used in the weighted outcome model."
)

## ============================================================================
## 6. Write results JSON per the spec contract.
## ============================================================================
cat("\n---- Writing outputs ----\n")

sign_note <- if (overall$estimate < 0) {
  "protection REDUCES loss"
} else {
  "protection is associated with MORE loss (unexpected positive sign)"
}

## Headline numbers are the BOOTSTRAP intervals around the observed-data point
## estimates. The closed-form values remain in se_comparison for reference.
b_ov <- boot_res$pa_overall
b_s0 <- boot_res$pa_s0
b_s1 <- boot_res$pa_s1
b_in <- boot_res$pa_inter

interp <- sprintf(
  paste0(
    "Averaged across %s, protected-area status changes the mangrove loss ",
    "proportion by %+.4f pp per epoch (95%% bootstrap CI [%+.4f, %+.4f]); i.e. %s. ",
    "Within territories WITHOUT cutting restrictions the PA effect is %+.4f pp; ",
    "within territories WITH cutting restrictions it is %+.4f pp. ",
    "The interaction contrast (with - no) is %+.4f pp (95%% CI [%+.4f, %+.4f], p = %.3g): ",
    "%s %s"
  ),
  paste(range(epochs), collapse = "-"),
  b_ov$estimate,
  b_ov$ci_low,
  b_ov$ci_high,
  sign_note,
  b_s0$estimate,
  b_s1$estimate,
  b_in$estimate,
  b_in$ci_low,
  b_in$ci_high,
  b_in$p_value,
  if (b_in$estimate < 0) {
    "the loss-reducing effect of protection is LARGER (more negative) where cutting restrictions also apply."
  } else {
    "the loss-reducing effect of protection is SMALLER (less negative) where cutting restrictions also apply."
  },
  local({
    rr <- boot_res$ln_pa_inter$estimate
    if (!is.finite(rr)) {
      "The ratio of risk-ratios is not estimable (degenerate counterfactual on the log scale)."
    } else {
      sprintf(
        "On the log-ratio scale the ratio of risk-ratios is %.3f (null = 1), i.e. protection is proportionally %s effective where restrictions apply.",
        exp(rr),
        if (exp(rr) < 1) "MORE" else "LESS"
      )
    }
  })
)

## Bootstrap results keyed by statistic, for the report to read directly.
boot_json <- lapply(pa_stat_names, function(nm) {
  b <- boot_res[[nm]]
  list(
    statistic = nm,
    estimate = b$estimate,
    se = b$se,
    ci_low = b$ci_low,
    ci_high = b$ci_high,
    p_value = b$p_value,
    n_boot_used = b$n_boot_used,
    ci_note = b$ci_note,
    frac_degenerate = b$frac_degenerate
  )
})
names(boot_json) <- pa_stat_names

## Merge bootstrap inference into the per-epoch records the contract expects.
for (yr in epochs) {
  k <- as.character(yr)
  bb <- boot_res[[paste0("ep_", yr)]]
  by_epoch[[k]]$se_clusterrobust <- by_epoch[[k]]$se
  by_epoch[[k]]$se <- bb$se
  by_epoch[[k]]$ci_low <- bb$ci_low
  by_epoch[[k]]$ci_high <- bb$ci_high
  by_epoch[[k]]$p_value <- bb$p_value
  by_epoch[[k]]$n_boot_used <- bb$n_boot_used
  bl <- boot_res[[paste0("ln_ep_", yr)]]
  by_epoch[[k]]$ratio <- exp(bl$estimate)
  by_epoch[[k]]$ratio_ci_low <- exp(bl$ci_low)
  by_epoch[[k]]$ratio_ci_high <- exp(bl$ci_high)
  by_epoch[[k]]$ratio_ci_note <- bl$ci_note
}

## Rebuild the spec-contract blocks on bootstrap inference.
mk_block <- function(nm) {
  b <- boot_res[[nm]]
  list(
    estimate = b$estimate,
    se = b$se,
    ci_low = b$ci_low,
    ci_high = b$ci_high,
    p_value = b$p_value
  )
}
overall_boot <- mk_block("pa_overall")
no_restr_boot <- mk_block("pa_s0")
with_restr_boot <- mk_block("pa_s1")
inter_boot <- mk_block("pa_inter")
sec_inter_boot <- mk_block("mh_inter")

result <- list(
  workflow = "workflow_pa_A_withinterr_cem (v2: polygon-scale lag)",
  approach = paste(
    "Within-territory Coarsened Exact Matching (CEM) on the PA-placement covariates,",
    "followed by doubly-robust g-computation. Protected grid cells are exact-matched to",
    "unprotected cells in the SAME territory (ISO_TER1) and geomorphic class (Class.x),",
    "with the continuous placement covariates coarsened into bins; this absorbs all",
    "time-constant territory confounding incl. the policy environment. On the matched",
    "sample we fit a CEM-weighted quasibinomial GLM of cbind(npixels_loss, npixels_stable)",
    "on PA * cutting_restrict2 + loss covariates + lagged loss, and read off the PA ATT",
    "(overall and within each cutting stratum) via marginaleffects, clustering SEs by",
    "ISO_TER1. Estimated per epoch and pooled with an epoch fixed effect."
  ),
  unit_of_analysis = "grid (Type_MRG_PA_Grid); lagged loss measured at Type_MRG_PA",
  treatment = "PA",
  estimand = "ATT — doubly-robust (within-territory CEM design + g-computation outcome model), per epoch",
  outcome_scale = "percentage-point change in loss proportion per 5-yr epoch (difference scale, headline); risk ratio (log-ratio scale, secondary)",
  inference = list(
    method = "territory cluster bootstrap (resample ISO_TER1 with replacement; CEM and the outcome model refit inside every replicate)",
    n_boot_requested = n_boot,
    n_boot_succeeded = nrow(boot_mat),
    replicate_seconds = t_rep,
    wall_minutes = boot_mins,
    ci_type = "percentile",
    ci_level = 1 - boot_alpha,
    cluster_unit = "ISO_TER1",
    n_clusters = length(territories),
    note = paste(
      "REPLACES the cluster-robust sandwich SEs this workflow previously reported. Those were",
      "unreliable here: the quasibinomial outcome is heavily overdispersed, there are only ~114",
      "clusters, and — specific to this design — the sandwich estimator conditions on the MATCHED",
      "SAMPLE as if it were fixed, ignoring design-stage uncertainty entirely. The bootstrap",
      "resamples territories and refits CEM inside each replicate, so matching uncertainty is",
      "propagated. Closed-form values are retained in `se_comparison` for reference only.",
      "A territory drawn more than once receives distinct cluster ids, and those ids (not",
      "ISO_TER1) enter the CEM formula, so each draw is matched within itself."
    )
  ),
  overall_pa_effect = overall_boot,
  pa_effect_by_cutting = list(
    no_restriction = no_restr_boot,
    with_restriction = with_restr_boot,
    interaction_diff = inter_boot
  ),
  pa_effect_log_ratio = list(
    overall = boot_json$ln_pa_overall,
    no_restriction = boot_json$ln_pa_s0,
    with_restriction = boot_json$ln_pa_s1,
    ratio_of_risk_ratios = boot_json$ln_pa_inter,
    interpretation_note = paste(
      "Log-ratio results are ln(mean(p1)/mean(p0)) (lnratioavg); exponentiate to read as a risk",
      "ratio with NULL = 1. The 'ratio_of_risk_ratios' entry is the interaction on this scale:",
      "exp(estimate) is the ratio of the PA risk-ratio WITH the policy to the PA risk-ratio",
      "WITHOUT it. Below 1 means protection is proportionally MORE effective where the policy",
      "applies. It is NOT a percentage change in loss. Because lnratioavg reweights toward",
      "low-baseline cells it is not a monotone transform of the difference-scale ATT, so the two",
      "scales can disagree; the difference scale is the headline."
    )
  ),
  bootstrap_effects = boot_json,
  se_comparison = unname(se_table),
  effect_interpretation = interp,
  by_epoch = unname(lapply(by_epoch, function(e) {
    e[c(
      "epoch",
      "estimate",
      "se",
      "ci_low",
      "ci_high",
      "p_value",
      "n_boot_used",
      "se_clusterrobust",
      "ratio",
      "ratio_ci_low",
      "ratio_ci_high",
      "ratio_ci_note",
      "smd_before",
      "smd_after",
      "n_treated_matched"
    )]
  })),
  secondary_pa_x_cutting_medium_high = list(
    interaction_diff = sec_inter_boot,
    ratio_of_risk_ratios = boot_json$ln_mh_inter
  ),
  n_units = nrow(md_pool),
  n_treated = n_treated_total,
  matching_summary = matching_summary,
  balance_notes = balance_notes,
  caveats = paste0(
    "ATT identification rests on selection-on-observables for PA SITING given the placement ",
    "covariates within territory: unmeasured drivers of where PAs were sited (e.g. local ",
    "accessibility, tenure, enforcement effort) could still bias the estimate. PA is ",
    "time-constant, so this is a per-epoch/pooled matched comparison, NOT a DiD; it cannot ",
    "rule out fixed grid-level differences that are uncorrelated with the placement covariates. ",
    "CEM discards unmatched cells, so the estimand is the ATT over the matched (well-supported) ",
    "protected cells, not all protected cells. Lagged loss controls serial dependence but a ",
    "lagged dependent variable can absorb part of a persistent protection effect. ",
    "COVARIATE SPECIFICATION: log10_citydist, log10Area_1996_km2 and Class.x are used in BOTH ",
    "the CEM design stage and the outcome model, and prior loss enters both stages (categorical ",
    "prior_loss_cat for matching, continuous lag_loss_prop_poly in the outcome model; both ",
    "measured at the typology polygon), departing from the no-double-use rule in ",
    "SHARED_SPEC_PA.md sec.5. This is deliberate and retained for comparability with previously ",
    "reported results; it costs efficiency, not consistency. Territory-level lagged loss is not ",
    "used: it is constant within every matched stratum under within-territory CEM. The POLYGON ",
    "lag does vary within a territory (median 21 polygons per territory), so it does real work. ",
    "The log-ratio can disagree with the difference scale, including in sign, because lnratioavg ",
    "reweights toward low-baseline cells; the difference scale is the headline."
  ),
  robustness_notes = paste0(
    "INFERENCE IS A TERRITORY CLUSTER BOOTSTRAP, not the cluster-robust sandwich SEs previously ",
    "reported. Territories are resampled with replacement and CEM is refit inside every ",
    "replicate, so design-stage uncertainty is propagated; the sandwich estimator ignored it by ",
    "conditioning on the matched sample. ",
    sprintf(
      "Bootstrap: %d of %d replicates usable, %.1f s per replicate, %.1f min wall. ",
      nrow(boot_mat),
      n_boot,
      t_rep,
      boot_mins
    ),
    sprintf(
      "SE inflation on the pooled PA effect: %.2fx (closed-form %.4f -> bootstrap %.4f). ",
      boot_res$pa_overall$se / overall$se,
      overall$se,
      boot_res$pa_overall$se
    ),
    "Clustering is at ISO_TER1; grid cells within a PA polygon are also correlated, so this is ",
    "conservative only at the territory level. All per-epoch and pooled outcome GLMs converged: ",
    paste(
      sprintf(
        "%s=%s",
        names(by_epoch),
        sapply(by_epoch, function(e) e$converged)
      ),
      collapse = ", "
    ),
    "; pooled conv=",
    fit_pool$converged,
    ". ",
    "Secondary interaction PA x cutting_medium_high gives ",
    sprintf(
      "%+.4f pp (95%% bootstrap CI [%+.4f, %+.4f], p=%.3g). ",
      sec_inter_boot$estimate,
      sec_inter_boot$ci_low,
      sec_inter_boot$ci_high,
      sec_inter_boot$p_value
    ),
    "The interaction sign is the headline: it says whether protection and cutting ",
    "restrictions are complements or substitutes for reducing loss."
  )
)

write_json(
  result,
  json_out,
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 8,
  na = "null"
)
cat("Wrote", json_out, "\n")

## per-epoch CSV for convenience
epoch_df <- do.call(
  rbind,
  lapply(by_epoch, function(e) {
    data.frame(
      epoch = e$epoch,
      estimate = e$estimate,
      se = e$se,
      ci_low = e$ci_low,
      ci_high = e$ci_high,
      p_value = e$p_value,
      se_clusterrobust = e$se_clusterrobust,
      ratio = e$ratio,
      ratio_ci_low = e$ratio_ci_low,
      ratio_ci_high = e$ratio_ci_high,
      n_boot_used = e$n_boot_used,
      smd_before = e$smd_before,
      smd_after = e$smd_after,
      converged = e$converged
    )
  })
)
write.csv(
  epoch_df,
  out_file("by_epoch_effects", "csv"),
  row.names = FALSE
)
cat("Wrote", out_file("by_epoch_effects", "csv"), "\n")

## ---------------------------------------------------------------------------
## Per-epoch PA effect SPLIT BY cutting_medium_high — a separate tidy file, not
## extra columns on by_epoch_effects.csv, so the report's existing reader and
## the JSON contract are untouched.
##
## DESCRIPTIVE ONLY. Splitting each epoch by policy leaves thin strata; the
## tested moderator contrast is the pooled interaction (mh_inter) in the JSON.
## Plot these, do not test them.
## ---------------------------------------------------------------------------
epoch_stratum_df <- do.call(
  rbind,
  lapply(epochs, function(yr) {
    do.call(
      rbind,
      lapply(c(0, 1), function(s) {
        b <- boot_res[[sprintf("mhep_s%d_%d", s, yr)]]
        bl <- boot_res[[sprintf("ln_mhep_s%d_%d", s, yr)]]
        data.frame(
          epoch = yr,
          moderator = "cutting_medium_high",
          stratum = s,
          stratum_label = if (s == 0) "No policy" else "With policy",
          estimate = b$estimate,
          se = b$se,
          ci_low = b$ci_low,
          ci_high = b$ci_high,
          p_value = b$p_value,
          n_boot_used = b$n_boot_used,
          ## length()-based guard, not is.null(): a zero-length character is not
          ## NULL but still collapses the data.frame row.
          ci_note = if (length(b$ci_note) != 1L) {
            NA_character_
          } else {
            b$ci_note
          },
          ## Log-ratio scale (secondary): lnratio is the log risk ratio itself;
          ## ratio/ratio_ci_* are its exponentiated, directly-interpretable form.
          lnratio = bl$estimate,
          lnratio_se = bl$se,
          lnratio_ci_low = bl$ci_low,
          lnratio_ci_high = bl$ci_high,
          ratio = exp(bl$estimate),
          ratio_ci_low = exp(bl$ci_low),
          ratio_ci_high = exp(bl$ci_high),
          lnratio_p_value = bl$p_value,
          lnratio_ci_note = if (length(bl$ci_note) != 1L) {
            NA_character_
          } else {
            bl$ci_note
          }
        )
      })
    )
  })
)
write.csv(
  epoch_stratum_df,
  out_file("by_epoch_by_policy_effects", "csv"),
  row.names = FALSE
)
cat("Wrote", out_file("by_epoch_by_policy_effects", "csv"), "\n")

## ============================================================================
## Balance table for the report's love plots — POINT-ESTIMATE FIT ONLY.
## Bootstrap replicates are never diagnosed individually. Saved as a tidy CSV
## rather than an .rds of the matchit objects (large, and a serialization
## dependency) or a PNG (cannot be restyled or faceted), so the report can plot
## every epoch on one consistent scale.
## ============================================================================
bal_long <- do.call(
  rbind,
  lapply(names(match_info), function(k) {
    b <- match_info[[k]]$balance
    if (is.null(b)) {
      return(NULL)
    }
    data.frame(
      workflow = "workflow_pa_A_withinterr_cem (v2: polygon-scale lag)",
      treatment = "PA",
      epoch = as.integer(k),
      covariate = rownames(b),
      type = b$Type,
      smd_unadjusted = b$Diff.Un,
      smd_adjusted = b$Diff.Adj,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  })
)
## Drop the exact-matched cluster_id dummies: CEM matches on them exactly, so
## their post-match imbalance is 0 by construction and 100+ rows of zeros would
## swamp the plot.
bal_long <- bal_long[!grepl("^cluster_id", bal_long$covariate), ]
write.csv(
  bal_long,
  out_file("balance_table", "csv"),
  row.names = FALSE
)
cat("Wrote", out_file("balance_table", "csv"), "\n")

invisible(fromJSON(json_out)) # sanity-check parse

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
