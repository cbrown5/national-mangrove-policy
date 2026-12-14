## ============================================================================
## Per-epoch ATT: doubly-robust effect of a territory-level
## mangrove POLICY on mangrove loss, estimated for the TREATED territories.
##
## RUNS ONE POLICY PER INVOCATION (see the POLICY block below):
##   cutting_restrict2 | cutting_medium_high | national_policy | coord2
## Outputs go to analysis/att_<policy>/ and
## results/att_<policy>.json, so runs never overwrite each other.
## Use analysis/run_all_policies.R to run all four.
##
## What makes this an ATT rather than an ATE:
##   * Propensity weights use estimand = "ATT" (weight the control group to
##     look like the treated group; treated units keep weight 1).
##   * The average marginal effect is averaged over the TREATED subset only
##     (newdata = treated rows), which is the ATT contrast.
##
## Estimand: ATT = "among territories that adopted the policy, how much did it
## change mangrove loss, relative to the loss they would have experienced
## without it?"
##
## THREE RESULT LAYERS, all from the same bootstrap replicates:
##   * per-epoch ATT and pooled ATT;
##   * both on the DIFFERENCE scale (percentage points, headline) and the
##     LOG-RATIO scale (risk ratio, secondary);
##   * a PER-TERRITORY decomposition of the pooled ATT ("national" estimates) —
##     see the extended warning at section 3b before using those.
##
## Design per epoch (2001, 2006, 2011, 2016):
##   1. Propensity score for policy uptake, fit at TERRITORY level (treatment is
##      a territory-level policy), then ATT weights broadcast to grid cells.
##   2. Check covariate balance on the policy-uptake covariates.
##   3. Weighted quasibinomial outcome (g-computation) of loss on treatment +
##      loss covariates + lagged loss.
##   4. Average marginal effect of treatment over the TREATED (percentage
##      points), with uncertainty from a CLUSTER BOOTSTRAP over territories.
##
## INFERENCE NOTE (why a cluster bootstrap rather than cluster-robust SEs)
## ----------------------------------------------------------------------
## Sandwich cluster-robust SEs (vcovJK / vcov = ~ISO_TER1) are unreliable here for two compounding reasons:
##
##   * The outcome is a heavily OVERDISPERSED quasibinomial on grid-cell pixel
##     counts. The sandwich estimator relies on the model's estimating equations
##     being roughly correctly scaled; with dispersion this large and only ~114
##     clusters, the meat matrix is estimated from very few effective units and
##     the resulting SEs are badly downward-biased (the "deflated SE" problem).
##   * The propensity WEIGHTS are themselves estimated, on only ~114
##     territories. The cluster-robust SE conditions on the weights as if they
##     were fixed and known, ignoring that first-stage sampling uncertainty.
##
## The cluster bootstrap fixes both. Territories (the treatment-assignment and
## clustering unit) are resampled WITH REPLACEMENT, and the ENTIRE pipeline is
## refit inside each replicate — propensity model, ATT weights, outcome GLM and
## the averaged marginal effect. So the reported interval propagates both the
## outcome-model dispersion and the first-stage weight-estimation uncertainty,
## neither of which requires the dispersion to be correctly specified.
## ============================================================================

set.seed(20260810)

## ============================================================================
## POLICY PARAMETERISATION
## ----------------------------------------------------------------------------
## One script, ONE policy per invocation. The policy is the only thing that
## changes between runs; the design, covariates and inference are identical, so
## the four policies stay directly comparable. Override from the driver with:
##   Rscript analysis.R cutting_medium_high
##
## `drop_epochs` declares epochs that CANNOT be estimated for a policy, so the
## reason lives next to the data rather than in a special case downstream.
## coord2 2001 has only 5 treated territories (control ESS 11.2, max|SMD| 0.52):
## balance is not achievable and the estimate would not be reportable.
##
## NOTE on coord2: coord2 == (coordination >= 1), so WEAK coordination (level 1)
## is grouped WITH the treated, not with the untreated. Only 2 of the 22
## ever-treated territories top out at level 1, so the pooling is near-harmless,
## but it is a real definitional choice and is reported in the JSON caveats.
## ============================================================================
POLICIES <- list(
  cutting_restrict2 = list(
    label = "any cutting restrictions",
    drop_epochs = integer(0)
  ),
  cutting_medium_high = list(
    label = "medium-to-high cutting restrictions",
    drop_epochs = integer(0)
  ),
  national_policy = list(
    label = "a national mangrove policy",
    drop_epochs = integer(0)
  ),
  coord2 = list(
    label = "cross-agency coordination",
    drop_epochs = 2001L
  )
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
drop_epochs <- POLICIES[[POLICY]]$drop_epochs

## ---- bootstrap settings ----
## Territory-level (cluster) bootstrap. n_boot replicates; percentile CIs.
## 5000 because at 1000 the percentile CI ends and p-values moved visibly
## between runs. Seeds are seq_len(n_boot) + offset, so runs with different
## n_boot share their leading replicates.
n_boot <- 5000
boot_cores <- max(1L, parallel::detectCores() - 4L)
boot_alpha <- 0.05

## Reporting gate for covariate balance. Epochs failing this are still
## ESTIMATED and published, but flagged so the report can grey them out; we do
## not silently drop results on a diagnostic.
balance_smd_max <- 0.25
balance_ess_min <- 20

## Log-scale draw below which a replicate is treated as DEGENERATE rather than
## extreme: exp(-5) = 0.0067, i.e. a 99.3% reduction in loss. Observed draws
## cluster either above -5 or below -10 (a ratio of 1e-13) with nothing between,
## so the counterfactual has gone to numerically zero rather than merely small.
## Such draws are flagged, never silently dropped — dropping them would report an
## interval for a different estimator than the one being estimated.
ln_degenerate_at <- -5

## ---- paths (policy-specific so runs never overwrite each other) ----
dir_out <- file.path(
  "analysis",
  paste0("att_", POLICY)
)
dat_path <- "data/dat3.csv"
json_out <- file.path(
  "results",
  paste0("att_", POLICY, ".json")
)
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

log_con <- file(file.path(dir_out, "log.txt"), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat(
  "Policy ATT by epoch (lagged loss) — started",
  as.character(t0),
  "\n"
)
cat(sprintf(
  "Policy: %s (%s) | marginaleffects %s\n\n",
  treat_var,
  policy_label,
  as.character(packageVersion("marginaleffects"))
))

suppressPackageStartupMessages({
  library(dplyr)
  library(WeightIt)
  library(cobalt)
  library(marginaleffects)
  library(jsonlite)
  library(parallel)
})

## ============================================================================
## Covariate roles — each covariate is used ONCE, in one step only.
## ============================================================================
## Drivers of POLICY UPTAKE  -> used in matching / propensity weighting.
uptake_covars <- c(
  "GDPPC_PPP_CI",
  "Relative_extent",
  "Worldbank_region",
  "lag_loss_prop",
  "Government_type2"
)

## Drivers of MANGROVE LOSS  -> used in the g-computation outcome model.
## (lag_loss_prop, the prior epoch's loss, is added below.)
loss_covars <- c("log10_citydist", "clumpy", "PA", "Area_1996_km2")

## 1996 dropped: no prior loss to lag. `drop_epochs` removes epochs a given
## policy cannot support (see POLICIES above).
all_epochs <- c(2001, 2006, 2011, 2016)
epochs <- setdiff(all_epochs, drop_epochs)
if (length(drop_epochs)) {
  cat(sprintf(
    "NOTE: epoch(s) %s dropped for %s (insufficient treated territories for a balanced comparison).\n",
    paste(drop_epochs, collapse = ", "),
    treat_var
  ))
}

## ============================================================================
## 1. Load data, build loss proportion and its one-epoch lag.
## ============================================================================
cat("---- Loading and preparing data ----\n")
d <- read.csv(dat_path, stringsAsFactors = FALSE)

x <- d$npixels_stable + d$npixels_loss


d$loss_prop <- d$npixels_loss / (d$npixels_loss + d$npixels_stable)

## Lag loss within each grid cell (grid is balanced: every cell has all 5 years).
d <- d %>%
  arrange(Type_MRG_PA_Grid, year) %>%
  group_by(Type_MRG_PA_Grid) %>%
  mutate(
    lag_loss_prop = lag(loss_prop),
    lag_npixels_stable = lag(npixels_stable),
    lag_npixels_loss = lag(npixels_loss)
  ) %>% # previous epoch's loss for this cell
  ungroup()


## Keep only epochs we can analyse, with a valid outcome and a valid lag.
d <- d %>%
  filter(
    year %in% epochs,
    (npixels_loss + npixels_stable) > 0, # outcome defined
    !is.na(lag_loss_prop)
  ) %>% # lagged loss available
  filter(if_all(
    all_of(c(uptake_covars, loss_covars, treat_var)),
    ~ !is.na(.)
  ))

## Types
d$Worldbank_region <- factor(d$Worldbank_region)
d$PA <- factor(d$PA)
d$ISO_TER1 <- factor(d$ISO_TER1)
d$year_f <- factor(d$year)

## Clustering unit. For the point estimate this is just the territory; the
## bootstrap overwrites it so repeat draws of a territory stay distinct.
d$cluster_id <- factor(d$ISO_TER1)

## ============================================================================
## Per-territory ("national") ATT alignment set.
##
## Only territories with at least one TREATED row have an ATT — the estimand
## averages the treatment contrast over treated rows, so a never-treated
## territory contributes none. This level set is computed ONCE from the OBSERVED
## data and never from a replicate: it is what makes the bootstrap's per-
## replicate statistic vector fixed-length, with NA for territories a given
## replicate did not draw.
##
## `ter_att_id` deliberately carries the ORIGINAL territory code, unlike
## `cluster_id`. A territory drawn twice gets two cluster_ids (so the propensity
## stage sees two independent clusters) but ONE ter_att_id, so its duplicate
## draws pool into a single per-territory estimate. The estimand is "the ATT in
## territory X"; treating duplicate draws as separate estimates has no target of
## inference.
## ============================================================================
ter_att_levels <- sort(unique(as.character(d$ISO_TER1[d[[treat_var]] == 1])))
n_ter_att <- length(ter_att_levels)
d$ter_att_id <- factor(as.character(d$ISO_TER1), levels = ter_att_levels)

cat(
  "Rows (grid x epoch):",
  nrow(d),
  "| epochs:",
  paste(epochs, collapse = ", "),
  "| territories:",
  nlevels(d$ISO_TER1),
  "\n"
)
cat(
  "Estimand: ATT (effect on the treated). Loss covariates carry a lagged term:",
  "lag_loss_prop",
  "\n"
)
cat(sprintf(
  "Treated territories per epoch: %s\n",
  paste(
    sapply(epochs, function(y) {
      s <- d[d$year == y, ]
      sprintf(
        "%d: %d",
        y,
        sum(tapply(s[[treat_var]], droplevels(s$ISO_TER1), max) == 1)
      )
    }),
    collapse = " | "
  )
))
cat(sprintf(
  "Territories with an ATT (ever treated, pooled): %d\n\n",
  n_ter_att
))

## ============================================================================
## Helper A — propensity weights for POLICY UPTAKE, fit at territory level.
## Treatment is a territory-level policy, so we fit one propensity score per
## territory and give every grid cell the territory's ATT weight.
## ATT weights: treated units get weight 1; control units get p/(1-p).
## Returns the grid-level weight vector plus a balance summary.
## ============================================================================
## `boot_mode = TRUE` suppresses balance diagnostics (not needed inside a
## replicate) and lets the caller keep going if a resampled epoch degenerates.
uptake_weights <- function(dat, treat, boot_mode = FALSE) {
  ## Cluster the propensity model on `cluster_id`, NOT on ISO_TER1. In a
  ## bootstrap replicate a territory drawn twice must behave as two independent
  ## clusters; grouping on ISO_TER1 would silently collapse the duplicates back
  ## into one territory and shrink the resampled territory count. In the
  ## point-estimate fit cluster_id == ISO_TER1, so behaviour is unchanged.
  ter <- dat %>%
    group_by(cluster_id) %>%
    summarise(
      GDPPC_PPP_CI = first(GDPPC_PPP_CI),
      Relative_extent = first(Relative_extent),
      Worldbank_region = first(Worldbank_region),
      Government_type2 = first(Government_type2),
      treat = first(.data[[treat]]),
      lag_npixels_stable = sum(lag_npixels_stable),
      lag_npixels_loss = sum(lag_npixels_loss),
      .groups = "drop"
    ) %>%
    # territory-level lagged loss proportion
    mutate(
      lag_loss_prop = lag_npixels_loss / (lag_npixels_loss + lag_npixels_stable)
    )

  ## A resampled epoch can lose all treated (or all control) territories, or
  ## drop a factor level entirely. Such a replicate carries no ATT information.
  if (length(unique(ter$treat)) < 2L) {
    if (boot_mode) {
      return(NULL)
    }
    stop("Propensity model needs both treated and control territories.")
  }

  f <- as.formula(paste("treat ~", paste(uptake_covars, collapse = " + ")))
  ## estimand = "ATT": reweight controls toward the treated distribution.
  ## (stabilize is an ATE-only option in WeightIt; ATT treated weights are 1.)
  w <- if (boot_mode) {
    ## Drop single-level factors, which weightit cannot fit on.
    ter_fit <- droplevels(ter)
    keep <- uptake_covars[vapply(
      uptake_covars,
      function(v) !is.factor(ter_fit[[v]]) || nlevels(ter_fit[[v]]) > 1L,
      logical(1)
    )]
    f_boot <- as.formula(paste("treat ~", paste(keep, collapse = " + ")))
    tryCatch(
      weightit(f_boot, data = ter_fit, method = "glm", estimand = "ATT"),
      error = function(e) NULL
    )
  } else {
    weightit(f, data = ter, method = "glm", estimand = "ATT")
  }
  if (is.null(w)) {
    return(NULL)
  }

  ter$wt <- w$weights

  ## Broadcast the territory weight back to that territory's grid cells.
  grid_wt <- dat %>%
    select(cluster_id) %>%
    left_join(ter[, c("cluster_id", "wt")], by = "cluster_id") %>%
    pull(wt)

  ## Inside a replicate we only need the weights; balance diagnostics are
  ## reported from the point-estimate fit.
  if (boot_mode) {
    return(list(grid_wt = grid_wt))
  }

  bal <- bal.tab(w, un = TRUE)$Balance
  #effective sample size of the reweighted control group
  ess_ctrl <- bal.tab(w, un = TRUE)$Observations$Control[2]

  list(
    grid_wt = grid_wt,
    weighit_obj = w,
    smd_before = max(abs(bal$Diff.Un), na.rm = TRUE),
    smd_after = max(abs(bal$Diff.Adj), na.rm = TRUE),
    ess = ess_ctrl,
    n_ter = nrow(ter),
    n_ter_treated = sum(ter$treat)
  )
}

## ============================================================================
## Helper B — doubly-robust ATT POINT ESTIMATE from the weighted outcome
## (g-computation). Weighted quasibinomial GLM of loss on treatment + LOSS
## covariates + lagged loss; average marginal effect of treatment averaged over
## the TREATED rows, in percentage points.
##
## Returns the point estimate ONLY. All uncertainty comes from the cluster
## bootstrap below, so `vcov = FALSE` here
## ============================================================================
dr_effect <- function(dat, treat, wt) {
  rhs <- paste0(
    treat,
    "*(",
    paste(c(loss_covars, "lag_loss_prop"), collapse = " + "),
    ")"
  )
  f <- as.formula(paste("cbind(npixels_loss, npixels_stable) ~", rhs))
  m <- glm(f, data = dat, family = quasibinomial(), weights = wt)

  ## ATT: average the treatment contrast over the treated units only.
  is_treated <- dat[[treat]] == 1
  cmp <- avg_comparisons(
    m,
    variables = treat,
    vcov = FALSE,
    newdata = dat[is_treated, ],
    wts = wt[is_treated]
  )

  ## ATT on the LOG-RATIO scale: log(mean p1 / mean p0) over the treated rows.
  ## Estimated on the log scale (not as a raw ratio) because that is where the
  ## bootstrap distribution is roughly symmetric; exponentiate only at the
  ## reporting step. A raw ratio would blow up in any replicate where the
  ## untreated counterfactual p0 lands near zero, which is a live risk given
  ## baseline loss here is well under 1%.
  cmp_ln <- avg_comparisons(
    m,
    variables = treat,
    vcov = FALSE,
    newdata = dat[is_treated, ],
    wts = wt[is_treated],
    comparison = "lnratioavg"
  )

  ## Diagnostic: the two counterfactual means the ATT is the difference of,
  ## averaged over the treated rows with the same weights. Expressed in
  ## percentage points so they are directly comparable to `estimate`.
  ## If p0_pp is implausibly high, or estimate is close to -p0_pp (implying the
  ## treated counterfactual loss is driven to ~0), the outcome model is
  ## extrapolating rather than estimating.
  dt <- dat[is_treated, ]
  d1 <- dt
  d1[[treat]] <- 1
  d0 <- dt
  d0[[treat]] <- 0
  wt_t <- wt[is_treated]
  p1 <- predict(m, newdata = d1, type = "response")
  p0 <- predict(m, newdata = d0, type = "response")
  ok <- is.finite(p1) & is.finite(p0) & is.finite(wt_t)
  p1_pp <- sum(p1[ok] * wt_t[ok]) / sum(wt_t[ok]) * 100
  p0_pp <- sum(p0[ok] * wt_t[ok]) / sum(wt_t[ok]) * 100

  list(
    estimate = cmp$estimate * 100,
    lnratio = cmp_ln$estimate,
    p1_pp = p1_pp,
    p0_pp = p0_pp,
    rel_reduction = if (p0_pp > 0) (p0_pp - p1_pp) / p0_pp else NA_real_,
    converged = m$converged
  )
}

## ============================================================================
## Helper C — pooled ATT point estimate across epochs (epoch fixed effect).
## `wt_col` names the pre-computed weight column on `dat`.
## ============================================================================
pooled_effect <- function(dat, treat, wt_col, ter_levels) {
  rhs <- paste0(
    treat,
    "*(",
    paste(c(loss_covars, "lag_loss_prop", "year_f"), collapse = " + "),
    ")"
  )

  wt <- dat[[wt_col]]
  m <- glm(
    as.formula(paste("cbind(npixels_loss, npixels_stable) ~", rhs)),
    data = dat,
    family = quasibinomial(),
    weights = wt
  )
  is_treated <- dat[[treat]] == 1
  nd <- dat[is_treated, ]
  w_t <- wt[is_treated]

  cmp <- avg_comparisons(
    m,
    variables = treat,
    vcov = FALSE,
    newdata = nd,
    wts = w_t
  )
  cmp_ln <- avg_comparisons(
    m,
    variables = treat,
    vcov = FALSE,
    newdata = nd,
    wts = w_t,
    comparison = "lnratioavg"
  )

  ## ---- per-territory ("national") ATT, pooled across epochs ---------------
  ## `by = "ter_att_id"` splits the SAME treated-row average by territory, so
  ## these decompose the pooled ATT rather than being separate fits.
  per <- avg_comparisons(
    m,
    variables = treat,
    by = "ter_att_id",
    vcov = FALSE,
    newdata = nd,
    wts = w_t
  )
  per_ln <- avg_comparisons(
    m,
    variables = treat,
    by = "ter_att_id",
    vcov = FALSE,
    newdata = nd,
    wts = w_t,
    comparison = "lnratioavg"
  )

  ## ALIGN BY NAME, never by position. avg_comparisons returns rows only for
  ## the levels PRESENT in newdata, so a bootstrap replicate that did not draw
  ## territory X yields a SHORTER table. Indexing a fixed-length NA vector by
  ## name is what keeps the replicate statistic vector length-invariant, and is
  ## the difference between a correct interval and one silently attributed to
  ## the wrong country.
  align <- function(tab) {
    out <- setNames(rep(NA_real_, length(ter_levels)), ter_levels)
    out[as.character(tab$ter_att_id)] <- tab$estimate
    out
  }

  list(
    diff_pp = cmp$estimate * 100,
    lnratio = cmp_ln$estimate,
    per_ter_diff_pp = align(per) * 100,
    per_ter_lnratio = align(per_ln)
  )
}

## ============================================================================
## Helper D — one full pass of the pipeline: per-epoch weights + per-epoch ATTs
## + pooled ATT, for both treatments. This is the function the bootstrap
## resamples. Refitting the PROPENSITY MODEL inside here (not just the outcome
## model) is what propagates first-stage weight-estimation uncertainty.
## ============================================================================
fit_pipeline <- function(dat, boot_mode = FALSE) {
  dat$w_primary <- NA_real_
  epoch_est <- setNames(rep(NA_real_, length(epochs)), as.character(epochs))
  epoch_ln <- setNames(rep(NA_real_, length(epochs)), as.character(epochs))
  epoch_diag <- list()

  for (yr in epochs) {
    idx <- dat$year == yr
    de <- dat[idx, ]

    ## A degenerate epoch yields NA for THAT EPOCH ONLY; the replicate keeps
    ## going. Aborting the whole replicate would discard every other epoch's
    ## perfectly good estimate, which matters for the
    ## thinner policies where one sparse epoch would otherwise decimate
    ## n_boot_used everywhere. Per-epoch n_boot_used is reported so a
    ## systematically degenerate epoch stays visible rather than silently
    ## resting on fewer replicates.
    wp <- uptake_weights(de, treat_var, boot_mode = boot_mode)
    if (is.null(wp)) {
      if (!boot_mode) {
        stop("Degenerate epoch ", yr, " in the point-estimate fit.")
      }
      next
    }
    dat$w_primary[idx] <- wp$grid_wt

    eff <- if (boot_mode) {
      tryCatch(
        dr_effect(de, treat_var, wp$grid_wt),
        error = function(e) NULL
      )
    } else {
      dr_effect(de, treat_var, wp$grid_wt)
    }
    if (is.null(eff)) {
      next
    }
    epoch_est[as.character(yr)] <- eff$estimate
    epoch_ln[as.character(yr)] <- eff$lnratio
    if (!boot_mode) {
      ## Carry the counterfactual means alongside the weighting diagnostics.
      wp$p1_pp <- eff$p1_pp
      wp$p0_pp <- eff$p0_pp
      wp$rel_reduction <- eff$rel_reduction
      epoch_diag[[as.character(yr)]] <- wp
    }
  }

  ## Keep the EXACT shape on failure — including the fixed-length per-territory
  ## vectors — so a degenerate replicate cannot silently change the statistic
  ## vector's length or ordering.
  na_pool <- list(
    diff_pp = NA_real_,
    lnratio = NA_real_,
    per_ter_diff_pp = setNames(
      rep(NA_real_, length(ter_att_levels)),
      ter_att_levels
    ),
    per_ter_lnratio = setNames(
      rep(NA_real_, length(ter_att_levels)),
      ter_att_levels
    )
  )

  fit_pool <- function(pdat, treat, wcol) {
    if (boot_mode) {
      tryCatch(
        pooled_effect(pdat, treat, wcol, ter_att_levels),
        error = function(e) na_pool
      )
    } else {
      pooled_effect(pdat, treat, wcol, ter_att_levels)
    }
  }

  ## The pooled model needs weights for every epoch it spans. If a replicate
  ## lost an epoch above, those rows carry NA weights; drop them so the pooled
  ## fit uses only the epochs that estimated successfully.
  pool_dat <- dat[!is.na(dat$w_primary), ]
  pooled <- if (nrow(pool_dat) == 0L) {
    na_pool # every epoch degenerated; nothing to pool
  } else {
    fit_pool(pool_dat, treat_var, "w_primary")
  }

  list(
    by_epoch = epoch_est,
    by_epoch_lnratio = epoch_ln,
    overall = unname(pooled[["diff_pp"]]),
    overall_lnratio = unname(pooled[["lnratio"]]),
    per_ter_diff_pp = pooled[["per_ter_diff_pp"]],
    per_ter_lnratio = pooled[["per_ter_lnratio"]],
    diagnostics = epoch_diag,
    weights = if (boot_mode) NULL else dat[, "w_primary", drop = FALSE]
  )
}

## ============================================================================
## Helper E — TERRITORY CLUSTER BOOTSTRAP.
##
## Resample the 114 territories WITH REPLACEMENT, carrying every grid-cell x
## epoch row belonging to a drawn territory, then refit the whole pipeline.
## Territories drawn more than once are given distinct `cluster_id`s so they
## count as independent clusters (see uptake_weights).
##
## Territory is the correct resampling unit because treatment is assigned at
## the territory level. Resampling grid cells instead would destroy the
## within-territory dependence the bootstrap exists to capture.
##
## `ter_rows` is a precomputed list mapping each territory to its row indices in
## `dat` (built once, outside the loop). A replicate is then a single vectorised
## subset — dat[unlist(...), ] — instead of 114 logical scans plus an rbind of
## 114 data frames, which matters at thousands of replicates.
## ============================================================================
boot_replicate <- function(seed, dat, territories, ter_rows) {
  set.seed(seed)
  drawn <- sample(territories, length(territories), replace = TRUE)

  ## Row indices for the drawn territories, in draw order.
  idx_list <- ter_rows[drawn]
  rep_dat <- dat[unlist(idx_list, use.names = FALSE), ]

  ## Tag each draw with its own cluster id so a territory drawn twice counts as
  ## two independent clusters. rep() over the per-draw row counts lines the tags
  ## up with the rows pulled above.
  n_rows <- lengths(idx_list)
  rep_dat$cluster_id <- factor(rep(
    paste0(drawn, "__", seq_along(drawn)),
    times = n_rows
  ))

  res <- tryCatch(
    fit_pipeline(rep_dat, boot_mode = TRUE),
    error = function(e) NULL
  )

  if (is.null(res)) {
    return(NULL)
  }
  ## Difference-scale and log-ratio-scale statistics travel through the same
  ## replicate, so both sets of CIs come from one bootstrap. `ln_` prefixes keep
  ## the two scales distinct when the replicate matrix is summarised.
  ##
  ## The per-territory blocks are ALREADY fixed-length and name-aligned by
  ## pooled_effect()'s align(), with NA for territories this replicate did not
  ## draw. That is what lets the caller assert a constant length AND constant
  ## names on every replicate.
  c(
    res$by_epoch,
    overall = res$overall,
    setNames(res$by_epoch_lnratio, paste0("ln_", names(res$by_epoch_lnratio))),
    ln_overall = res$overall_lnratio,
    setNames(res$per_ter_diff_pp, paste0("ter_", ter_att_levels)),
    setNames(res$per_ter_lnratio, paste0("terln_", ter_att_levels))
  )
}

## Summarise a bootstrap distribution: percentile CI, bootstrap SE, and a
## two-sided p-value from inverting the percentile interval.
## `n_min` is a floor below which a percentile interval is not reported at all.
## A per-territory statistic only exists in the ~63% of replicates that drew that
## territory, and a handful of usable draws would give confidently wrong
## endpoints; returning NA with a note is the honest alternative.
## `ln_degenerate_at` flags (does NOT remove) log-scale draws so extreme that the
## counterfactual was driven to numerically zero. `is.finite()` does not catch
## these: ln = -30 is a perfectly finite number that means a ratio of 1e-13. They
## are a real failure mode of lnratioavg when baseline loss is tiny — 9% of 2001
## replicates hit it — and they drag the 2.5th percentile to ~0, producing a
## published interval of [0.000, x] that looks like a result and is not one.
## Set to NA to disable the check.
boot_summary <- function(
  point,
  reps,
  n_min = 200L,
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
  qs <- unname(quantile(
    reps,
    c(boot_alpha / 2, 1 - boot_alpha / 2),
    na.rm = TRUE
  ))
  ## Bootstrap p-value: smallest alpha at which the percentile interval
  ## excludes 0, i.e. 2 * min(share below 0, share above 0).
  ## Valid on the log-ratio scale too: log RR = 0 <=> RR = 1.
  p_below <- mean(reps <= 0)
  p_above <- mean(reps >= 0)
  p <- min(1, 2 * min(p_below, p_above))
  ## A degenerate POINT estimate is a different, worse problem than a degenerate
  ## interval bound: the observed-data fit itself drove the counterfactual to
  ## zero, so the quantity is not estimable at all on this scale. Report it as NA
  ## rather than publishing a risk ratio of 3e-14 as though it were a 100%
  ## reduction. The difference-scale estimate for the same epoch is unaffected.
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
          "NOT ESTIMABLE on this scale: the point estimate itself is degenerate ",
          "(log draw %.1f, i.e. the fitted counterfactual is numerically zero), and ",
          "%.1f%% of replicates agree. No risk ratio is reported. The difference-scale ",
          "estimate for this epoch is unaffected."
        ),
        point,
        100 * frac
      )
    } else if (frac > 0.02) {
      sprintf(
        paste0(
          "%d of %d replicates (%.1f%%) drove the counterfactual to ~0 (log-scale draw < %g), ",
          "so the lower bound is an artefact rather than an estimate. Read this ",
          "interval as one-sided: the upper bound is informative, the lower is not."
        ),
        n_degenerate,
        length(reps),
        100 * n_degenerate / length(reps),
        ln_degenerate_at
      )
    } else {
      NA_character_
    }
  )
}

## ============================================================================
## 2. POINT ESTIMATES — one full pass of the pipeline on the observed data.
##    (Per-epoch ATT + pooled ATT, all point estimates.)
## ============================================================================
cat("---- Point estimates (full pipeline on observed data) ----\n")
fit_obs <- fit_pipeline(d, boot_mode = FALSE)

## Reuse the observed-data weights for reporting/diagnostics.
d$w_primary <- fit_obs$weights$w_primary

for (yr in epochs) {
  winfo <- fit_obs$diagnostics[[as.character(yr)]]
  cat(sprintf(
    "  %d: ATT = %+.4f pp | balance max|SMD| %.3f -> %.3f | control ESS %.0f/%d territories\n",
    yr,
    fit_obs$by_epoch[[as.character(yr)]],
    winfo$smd_before,
    winfo$smd_after,
    winfo$ess,
    winfo$n_ter
  ))
  cat(sprintf(
    "        counterfactual loss over treated: untreated %.4f pp -> treated %.4f pp (%.0f%% relative reduction)\n",
    winfo$p0_pp,
    winfo$p1_pp,
    winfo$rel_reduction * 100
  ))
}
cat(sprintf("  Pooled overall ATT = %+.4f pp\n", fit_obs$overall))

## ============================================================================
## 3. TERRITORY CLUSTER BOOTSTRAP for all uncertainty.
##
## Every replicate resamples territories with replacement and refits the FULL
## pipeline (propensity model -> ATT weights -> outcome GLM -> marginal effect)
## for all estimands at once, so the per-epoch, pooled and secondary intervals
## all come from the same resampled territory draws.
## ============================================================================
cat(sprintf(
  "\n---- Cluster bootstrap: %d replicates over %d territories, %d cores ----\n",
  n_boot,
  nlevels(d$ISO_TER1),
  boot_cores
))

territories <- levels(d$ISO_TER1)
boot_seeds <- seq_len(n_boot) + 20260810L

## Row indices per territory, computed once and reused by every replicate.
ter_rows <- split(seq_len(nrow(d)), d$ISO_TER1)

tb0 <- Sys.time()


# boot_raw <- lapply(
#   boot_seeds,
#   function(s) boot_replicate(s, d, territories, ter_rows)
# )

boot_raw <- mclapply(
  boot_seeds,
  function(s) boot_replicate(s, d, territories, ter_rows),
  mc.cores = boot_cores
)

## mclapply returns try-error objects for replicates that crashed a worker.
## Each replicate carries both scales: (epochs + overall) x 2, plus the
## per-territory decomposition on both scales.
n_stats <- 2L * (length(epochs) + 1L) + 2L * n_ter_att
expected_names <- c(
  as.character(epochs),
  "overall",
  paste0("ln_", epochs),
  "ln_overall",
  paste0("ter_", ter_att_levels),
  paste0("terln_", ter_att_levels)
)
stopifnot(length(expected_names) == n_stats)

## The NAME check is the load-bearing part, not the length check: a misaligned
## vector of the right length would attribute a territory's interval to a
## different country, silently and unrecoverably. Names make that impossible.
ok <- vapply(
  boot_raw,
  function(x) {
    is.numeric(x) &&
      length(x) == n_stats &&
      identical(names(x), expected_names)
  },
  logical(1)
)
n_failed <- sum(!ok)
boot_mat <- do.call(rbind, boot_raw[ok])

tb1 <- Sys.time()
cat(sprintf(
  "  %d/%d replicates succeeded (%d degenerate or failed) in %.1f min\n",
  sum(ok),
  n_boot,
  n_failed,
  as.numeric(difftime(tb1, tb0, units = "mins"))
))
if (sum(ok) < 0.9 * n_boot) {
  warning(
    "More than 10% of bootstrap replicates failed; intervals may be unreliable."
  )
}

## ---- assemble per-epoch results ----
by_epoch <- list()
for (yr in epochs) {
  key <- as.character(yr)
  winfo <- fit_obs$diagnostics[[key]]
  bs <- boot_summary(fit_obs$by_epoch[[key]], boot_mat[, key])
  ## Same replicates, log-ratio scale. Exponentiating the log-scale point and
  ## percentile bounds gives a risk ratio whose CI is transformation-respecting
  ## (percentile intervals are equivariant under monotone transforms).
  bs_ln <- boot_summary(
    fit_obs$by_epoch_lnratio[[key]],
    boot_mat[, paste0("ln_", key)],
    ln_degenerate_at = ln_degenerate_at
  )
  by_epoch[[key]] <- list(
    epoch = yr,
    estimate = bs$estimate,
    se = bs$se,
    ci_low = bs$ci_low,
    ci_high = bs$ci_high,
    p_value = bs$p_value,
    n_boot_used = bs$n_boot_used,
    ratio = exp(bs_ln$estimate),
    ratio_ci_low = exp(bs_ln$ci_low),
    ratio_ci_high = exp(bs_ln$ci_high),
    lnratio = bs_ln$estimate,
    lnratio_se = bs_ln$se,
    ratio_p_value = bs_ln$p_value,
    ## Non-NA when a material share of replicates drove the counterfactual to ~0,
    ## making the lower ratio bound an artefact. Carried into the JSON so the
    ## report can flag it instead of plotting a spurious interval.
    ratio_ci_note = bs_ln$ci_note,
    ratio_frac_degenerate = bs_ln$frac_degenerate,
    smd_before = winfo$smd_before,
    smd_after = winfo$smd_after,
    ess_control = winfo$ess,
    n_treated = sum(d$year == yr & d[[treat_var]] == 1),
    n_ter_treated = winfo$n_ter_treated,
    ## Reporting gate, not an estimation gate: the estimate is published either
    ## way, flagged so the report can grey it and the reader is not misled into
    ## treating a poorly balanced epoch as equivalent to a well balanced one.
    balance_ok = isTRUE(
      winfo$smd_after <= balance_smd_max && winfo$ess >= balance_ess_min
    )
  )
  cat(sprintf(
    "  %d: ATT = %+.4f pp  (95%% CI [%+.4f, %+.4f], boot SE %.4f, p = %.3g)\n",
    yr,
    bs$estimate,
    bs$ci_low,
    bs$ci_high,
    bs$se,
    bs$p_value
  ))
  if (isTRUE(bs_ln$point_degenerate)) {
    cat("        ratio = NOT ESTIMABLE (degenerate counterfactual)\n")
  } else {
    cat(sprintf(
      "        ratio = %.3f (95%% CI [%.3f, %.3f]) = %+.1f%% loss, p = %.3g\n",
      exp(bs_ln$estimate),
      exp(bs_ln$ci_low),
      exp(bs_ln$ci_high),
      (exp(bs_ln$estimate) - 1) * 100,
      bs_ln$p_value
    ))
  }
  if (!is.na(bs_ln$ci_note)) {
    cat("        RATIO WARNING:", bs_ln$ci_note, "\n")
  }
}

## ---- pooled overall ATT ----
cat("\n---- Pooled overall ATT (2001-2016, epoch fixed effect) ----\n")
overall <- boot_summary(fit_obs$overall, boot_mat[, "overall"])
overall$n_boot_used <- NULL
cat(sprintf(
  "  Overall ATT = %+.4f pp  (95%% CI [%+.4f, %+.4f], boot SE %.4f, p = %.3g)\n",
  overall$estimate,
  overall$ci_low,
  overall$ci_high,
  overall$se,
  overall$p_value
))

overall_ln <- boot_summary(
  fit_obs$overall_lnratio,
  boot_mat[, "ln_overall"],
  ln_degenerate_at = ln_degenerate_at
)
overall$ratio <- exp(overall_ln$estimate)
overall$ratio_ci_low <- exp(overall_ln$ci_low)
overall$ratio_ci_high <- exp(overall_ln$ci_high)
overall$lnratio <- overall_ln$estimate
overall$lnratio_se <- overall_ln$se
overall$ratio_p_value <- overall_ln$p_value
overall$ratio_ci_note <- overall_ln$ci_note
overall$ratio_frac_degenerate <- overall_ln$frac_degenerate
overall_ln$n_boot_used <- NULL
if (isTRUE(overall_ln$point_degenerate)) {
  cat("  Overall ratio = NOT ESTIMABLE (degenerate counterfactual)\n")
} else {
  cat(sprintf(
    "  Overall ratio = %.3f (95%% CI [%.3f, %.3f]) = %+.1f%% loss, p = %.3g\n",
    overall$ratio,
    overall$ratio_ci_low,
    overall$ratio_ci_high,
    (overall$ratio - 1) * 100,
    overall$ratio_p_value
  ))
}
if (!is.na(overall_ln$ci_note)) {
  cat("  RATIO WARNING:", overall_ln$ci_note, "\n")
}


## ============================================================================
## 3b. PER-TERRITORY ("national") ATT — a decomposition of the pooled effect.
##
## READ THIS BEFORE USING THESE NUMBERS.
##
## These are NOT 51 independent studies. They split the pooled ATT by territory
## using the SAME pooled model, so a territory's estimate is driven by its cells'
## covariate values under shared coefficients, not by a within-territory
## comparison. Three consequences, all reported in the JSON caveats:
##
##  1. CONDITIONING. A territory's bootstrap draws only exist in the ~63% of
##     replicates that drew it (1 - (1-1/114)^114), and those are exactly the
##     replicates where its own rows influenced the fit. It also appears 1x/2x/3x
##     with different up-weighting. The intervals are therefore likely somewhat
##     TOO NARROW — they are not comparable to the pooled interval.
##  2. MULTIPLICITY. With one interval per treated territory, some will exclude
##     zero by chance. Rank and plot these; do not test them individually.
##  3. THIN TERRITORIES. A territory with a handful of treated grid-cells is
##     almost pure model extrapolation. n_treated_rows is reported so such rows
##     can be de-emphasised.
## ============================================================================
cat("\n---- Per-territory ATT (decomposition of the pooled effect) ----\n")

## SANITY IDENTITY: the weighted mean of the per-territory ATTs must reproduce
## the pooled ATT. This single check catches essentially every plausible
## misalignment, mis-weighting or wrong-newdata bug in the per-territory
## machinery, which would otherwise be invisible.
##
## The weights are the ATT weights ALONE, not weights x pixel exposure:
## avg_comparisons(by = ...) averages unit-level contrasts using `wts` only, so
## the exposure already inside the binomial denominator does not re-enter the
## averaging. (Verified directly: weighting by wts reproduces the pooled
## estimate to machine precision, weighting by wts x exposure does not.)
is_t_obs <- d[[treat_var]] == 1
ter_w_obs <- tapply(
  d$w_primary[is_t_obs],
  droplevels(d$ter_att_id[is_t_obs]),
  sum
)
per_pt <- fit_obs$per_ter_diff_pp
common <- intersect(names(per_pt)[is.finite(per_pt)], names(ter_w_obs))
recomb <- sum(per_pt[common] * ter_w_obs[common]) / sum(ter_w_obs[common])
cat(sprintf(
  "  Recombination check: weighted mean of per-territory ATTs = %+.6f pp vs pooled %+.6f pp (diff %.2e)\n",
  recomb,
  fit_obs$overall,
  abs(recomb - fit_obs$overall)
))
if (abs(recomb - fit_obs$overall) > 1e-6) {
  warning(
    "Per-territory ATTs do not recombine to the pooled ATT (diff ",
    signif(abs(recomb - fit_obs$overall), 3),
    " pp). Check ter_att_id alignment and the weights passed to avg_comparisons."
  )
}

n_treated_rows <- as.integer(table(droplevels(d$ter_att_id[is_t_obs]))[
  ter_att_levels
])
names(n_treated_rows) <- ter_att_levels

per_territory <- lapply(ter_att_levels, function(tt) {
  bs <- boot_summary(per_pt[[tt]], boot_mat[, paste0("ter_", tt)])
  bs_ln <- boot_summary(
    fit_obs$per_ter_lnratio[[tt]],
    boot_mat[, paste0("terln_", tt)],
    ln_degenerate_at = ln_degenerate_at
  )
  list(
    iso_ter1 = tt,
    estimate = bs$estimate,
    se = bs$se,
    ci_low = bs$ci_low,
    ci_high = bs$ci_high,
    p_value = bs$p_value,
    n_boot_used = bs$n_boot_used,
    ci_note = bs$ci_note,
    ratio = exp(bs_ln$estimate),
    ratio_ci_low = exp(bs_ln$ci_low),
    ratio_ci_high = exp(bs_ln$ci_high),
    lnratio = bs_ln$estimate,
    n_treated_rows = n_treated_rows[[tt]],
    ## Thin territories are flagged rather than dropped; 30 treated grid-cells
    ## is a judgement call, documented so it can be revisited.
    thin = isTRUE(n_treated_rows[[tt]] < 30L)
  )
})
names(per_territory) <- ter_att_levels

per_ter_df <- do.call(
  rbind,
  lapply(per_territory, function(e) {
    data.frame(
      iso_ter1 = e$iso_ter1,
      estimate = e$estimate,
      se = e$se,
      ci_low = e$ci_low,
      ci_high = e$ci_high,
      p_value = e$p_value,
      n_boot_used = e$n_boot_used,
      ratio = e$ratio,
      ratio_ci_low = e$ratio_ci_low,
      ratio_ci_high = e$ratio_ci_high,
      n_treated_rows = e$n_treated_rows,
      thin = e$thin,
      stringsAsFactors = FALSE
    )
  })
)
per_ter_df <- per_ter_df[order(per_ter_df$estimate), ]
write.csv(
  per_ter_df,
  file.path(dir_out, "per_territory_effects.csv"),
  row.names = FALSE
)

## n_boot_used should cluster near n_boot * (1 - (1-1/114)^114), i.e. ~63% of
## n_boot (~3165 at n_boot = 5000). Values near
## 0 mean the name alignment is failing; values near n_boot would mean the NA
## padding is not happening (impossible, hence a bug).
nbu <- vapply(per_territory, function(e) e$n_boot_used, numeric(1))
cat(sprintf(
  "  %d territories with an ATT | n_boot_used: median %.0f, range %.0f-%.0f (expected ~%.0f)\n",
  length(per_territory),
  median(nbu),
  min(nbu),
  max(nbu),
  n_boot * (1 - (1 - 1 / nlevels(d$ISO_TER1))^nlevels(d$ISO_TER1))
))
cat(sprintf(
  "  Thin territories (<30 treated grid-cells): %d | estimates span %+.3f to %+.3f pp\n",
  sum(per_ter_df$thin),
  min(per_ter_df$estimate, na.rm = TRUE),
  max(per_ter_df$estimate, na.rm = TRUE)
))
cat("  Most protective 5:\n")
for (i in seq_len(min(5L, nrow(per_ter_df)))) {
  cat(sprintf(
    "    %-5s %+.4f pp [%+.4f, %+.4f] (n=%d%s)\n",
    per_ter_df$iso_ter1[i],
    per_ter_df$estimate[i],
    per_ter_df$ci_low[i],
    per_ter_df$ci_high[i],
    per_ter_df$n_treated_rows[i],
    if (per_ter_df$thin[i]) ", THIN" else ""
  ))
}

## Persist the raw bootstrap draws so intervals can be recomputed without refit.
write.csv(
  as.data.frame(boot_mat),
  file.path(dir_out, "bootstrap_draws.csv"),
  row.names = FALSE
)

## ============================================================================
## 4. Write outputs (per-epoch CSV + results JSON).
## ============================================================================
cat("\n---- Writing outputs ----\n")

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
      ratio = e$ratio,
      ratio_ci_low = e$ratio_ci_low,
      ratio_ci_high = e$ratio_ci_high,
      ratio_p_value = e$ratio_p_value,
      ## The LOG-scale point too, not just the exponentiated ratio: the
      ## bootstrap draws live on the log scale, so check_draws.R needs this to
      ## draw a comparable reference line on the ln_* panels.
      lnratio = e$lnratio,
      lnratio_se = e$lnratio_se,
      ratio_frac_degenerate = e$ratio_frac_degenerate,
      smd_before = e$smd_before,
      smd_after = e$smd_after,
      ess_control = e$ess_control,
      n_treated = e$n_treated,
      n_ter_treated = e$n_ter_treated,
      balance_ok = e$balance_ok
    )
  })
)
write.csv(
  epoch_df,
  file.path(dir_out, "by_epoch_effects.csv"),
  row.names = FALSE
)

sign_note <- if (overall$estimate < 0) {
  sprintf("NEGATIVE estimate = %s REDUCES mangrove loss.", policy_label)
} else {
  sprintf(
    "POSITIVE estimate = %s is associated with MORE loss (unexpected sign).",
    policy_label
  )
}

result <- list(
  workflow = paste0("att_", POLICY),
  approach = paste(
    "Doubly-robust, per-epoch ATT.",
    "Covariates are split by causal role and used only once: territory-level drivers of",
    sprintf(
      "policy uptake (%s) enter a",
      paste(uptake_covars, collapse = ", ")
    ),
    "territory-level propensity-score / IP-weighting step with estimand = ATT (controls reweighted",
    sprintf(
      "toward the treated distribution); grid-level drivers of loss (%s)",
      paste(loss_covars, collapse = ", ")
    ),
    "plus the prior epoch's loss (lag_loss_prop) enter the weighted",
    "quasibinomial g-computation outcome model. The average marginal effect is taken over the",
    "TREATED rows only. 1996 is dropped (no prior loss).",
    "Uncertainty comes from a TERRITORY CLUSTER BOOTSTRAP: territories are resampled with",
    "replacement and the entire pipeline (propensity model, ATT weights, outcome GLM, marginal",
    "effect) is refit in each replicate, so intervals reflect both the overdispersed outcome and",
    "the uncertainty in the estimated first-stage weights.",
    "Results are reported on TWO scales: the difference scale (percentage points, headline) and",
    "the log-ratio scale (risk ratio), both from the same replicates."
  ),
  policy = list(
    variable = treat_var,
    label = policy_label,
    epochs_estimated = epochs,
    epochs_dropped = if (length(drop_epochs)) drop_epochs else NULL,
    epochs_dropped_reason = if (length(drop_epochs)) {
      paste(
        "Too few treated territories for a balanced comparison in the dropped epoch(s);",
        "the propensity model could not achieve acceptable covariate balance."
      )
    } else {
      NULL
    },
    definition_note = if (identical(treat_var, "coord2")) {
      paste(
        "coord2 == (coordination >= 1), so WEAK coordination (level 1) is grouped WITH the",
        "treated rather than with the untreated. Only 2 of the 22 ever-treated territories top",
        "out at level 1, so the pooling is near-harmless, but it is a definitional choice."
      )
    } else {
      NULL
    }
  ),
  unit_of_analysis = "grid",
  estimand = "ATT (doubly-robust IPW + g-computation), per epoch",
  inference = list(
    method = "territory cluster bootstrap (resample territories with replacement, refit full pipeline)",
    n_boot_requested = n_boot,
    n_boot_succeeded = nrow(boot_mat),
    ci_type = "percentile",
    ci_level = 1 - boot_alpha,
    cluster_unit = "ISO_TER1",
    n_clusters = nlevels(d$ISO_TER1),
    note = paste(
      "Territories are resampled with replacement and the full pipeline (propensity model, ATT",
      "weights, outcome GLM, marginal effect) is refit in each replicate. This propagates the",
      "first-stage uncertainty in the estimated weights and does not rely on the dispersion being",
      "correctly specified. Sandwich cluster-robust SEs (vcov = ~ISO_TER1) are not used: they are",
      "downward-biased here because the quasibinomial outcome is heavily overdispersed and, with only",
      "~114 clusters, the sandwich meat matrix is estimated from too few effective units; they also",
      "treat the estimated propensity weights as fixed and known."
    )
  ),
  outcome_scale = "percentage-point change in loss proportion per 5-yr epoch (difference scale, headline); risk ratio (log-ratio scale, secondary)",
  treatment = treat_var,
  overall_effect = overall,
  effect_interpretation = sprintf(
    "Among territories that adopted %s, the policy changes the loss proportion by %+.4f pp per epoch (95%% CI [%+.4f, %+.4f]), averaged across %s. On the log-ratio scale the risk ratio is %.3f (95%% CI [%.3f, %.3f]), i.e. %+.1f%% loss relative to the counterfactual. %s",
    policy_label,
    overall$estimate,
    overall$ci_low,
    overall$ci_high,
    paste(range(epochs), collapse = "-"),
    overall$ratio,
    overall$ratio_ci_low,
    overall$ratio_ci_high,
    (overall$ratio - 1) * 100,
    sign_note
  ),
  by_epoch = unname(lapply(by_epoch, function(e) {
    e[c(
      "epoch",
      "estimate",
      "se",
      "ci_low",
      "ci_high",
      "p_value",
      "n_boot_used",
      "ratio",
      "ratio_ci_low",
      "ratio_ci_high",
      "lnratio",
      "ratio_p_value",
      "ratio_ci_note",
      "ratio_frac_degenerate",
      "smd_before",
      "smd_after",
      "ess_control",
      "n_treated",
      "n_ter_treated",
      "balance_ok"
    )]
  })),
  per_territory = unname(lapply(per_territory, function(e) {
    e[c(
      "iso_ter1",
      "estimate",
      "se",
      "ci_low",
      "ci_high",
      "p_value",
      "n_boot_used",
      "ratio",
      "ratio_ci_low",
      "ratio_ci_high",
      "n_treated_rows",
      "thin"
    )]
  })),
  per_territory_notes = paste(
    "Per-territory ATTs DECOMPOSE the pooled effect using the same pooled model; they are not",
    "independent estimates. Their intervals are conditioned on the territory having been drawn",
    "(~63% of replicates, and with varying multiplicity when drawn more than once), so they are",
    "likely somewhat ANTI-CONSERVATIVE (too narrow) and are not comparable to the pooled interval.",
    "With one interval per treated territory, multiplicity is severe: rank and plot these, do NOT",
    "test individual territories. `thin` marks territories with fewer than 30 treated grid-cells,",
    "whose estimates are largely model extrapolation. The mean of these estimates weighted by each",
    "territory's summed ATT weights reproduces the pooled ATT (checked at run time)."
  ),
  n_units = nrow(d),
  n_treated = sum(d[[treat_var]] == 1),
  n_territories_with_att = n_ter_att,
  balance_notes = paste0(
    "Balance assessed on the policy-uptake covariates only (used for weighting). ",
    "ATT weights reweight controls toward the treated group. ",
    "Per-epoch max |SMD| before -> after weighting: ",
    paste(
      sprintf(
        "%d: %.3f->%.3f",
        epoch_df$epoch,
        epoch_df$smd_before,
        epoch_df$smd_after
      ),
      collapse = "; "
    ),
    "."
  ),
  caveats = paste0(
    sprintf(
      "ATT targets the effect for the territories that actually adopted %s, so it does NOT ",
      policy_label
    ),
    "generalise to never-treated territories (that would require an ATE). ",
    sprintf(
      "This policy has %d ever-treated territories of %d; per-epoch treated counts are %s. ",
      n_ter_att,
      nlevels(d$ISO_TER1),
      paste(
        sprintf("%d: %d", epoch_df$epoch, epoch_df$n_ter_treated),
        collapse = "; "
      )
    ),
    if (any(!epoch_df$balance_ok)) {
      sprintf(
        paste0(
          "BALANCE WARNING: epoch(s) %s did not meet the reporting standard ",
          "(max|SMD| <= %.2f and control ESS >= %d). Their estimates are published but flagged ",
          "balance_ok = false and should not be read as equivalent to the other epochs. "
        ),
        paste(epoch_df$epoch[!epoch_df$balance_ok], collapse = ", "),
        balance_smd_max,
        balance_ess_min
      )
    } else {
      ""
    },
    "Each covariate is used once (uptake drivers for weighting, loss drivers incl. lagged loss for the ",
    "outcome model) to avoid over-controlling. Propensity scores are fit on only ~114 territories, so ",
    "weight estimates carry territory-level sampling uncertainty; this is propagated by refitting the ",
    "propensity step inside every bootstrap replicate. Inference is a territory cluster bootstrap rather ",
    "than cluster-robust sandwich SEs, which were downward-biased under the heavy quasibinomial ",
    "overdispersion. With ~114 clusters the bootstrap itself is somewhat coarse, so percentile intervals ",
    "should be read as approximate. ",
    "For ATT the effective sample size that binds is the reweighted CONTROL group. ",
    "Controlling for lagged loss handles serial dependence but a lagged dependent variable can absorb some ",
    "of a persistent treatment effect. This is a per-epoch/pooled ATT, not a staggered-adoption DiD. ",
    "The log-ratio (lnratioavg) is ln(mean(p1)/mean(p0)), NOT the mean of log ratios: it is a ",
    "population-level risk ratio, and because it reweights toward low-baseline cells it is not a ",
    "monotone transform of the difference-scale ATT. The two scales can therefore disagree, including ",
    "in sign; the difference scale is the headline."
  ),
  robustness_notes = paste0(
    "1996 dropped by design. Weights are ATT weights (treated weight = 1, controls p/(1-p); no trimming) fit separately per epoch. ",
    "A degenerate epoch inside a bootstrap replicate yields NA for that epoch alone and the rest of the ",
    "replicate is kept, so per-epoch n_boot_used can differ between epochs; each is reported. ",
    sprintf(
      "Bootstrap replicates used: %d of %d requested (%d rejected as failed or malformed). ",
      nrow(boot_mat),
      n_boot,
      n_failed
    )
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
cat("Wrote", file.path(dir_out, "by_epoch_effects.csv"), "\n")
cat("Wrote", file.path(dir_out, "per_territory_effects.csv"), "\n")
invisible(fromJSON(json_out)) # sanity-check parse

## ============================================================================
## 5. Balance table for the report's love plots.
##
## Written from the POINT-ESTIMATE fit only — bootstrap replicates are never
## diagnosed individually. Saved as a (tiny) tidy CSV rather than an .rds of the
## weightit objects or a PNG: the CSV is text-diffable, survives package
## upgrades, and lets the report facet every policy x epoch balance panel in one
## consistent plot, which love.plot() cannot do across separate fitted objects.
## ============================================================================
bal_long <- do.call(
  rbind,
  lapply(names(fit_obs$diagnostics), function(k) {
    w <- fit_obs$diagnostics[[k]]$weighit_obj
    if (is.null(w)) {
      return(NULL)
    }
    b <- bal.tab(w, un = TRUE)$Balance
    data.frame(
      policy = treat_var,
      policy_label = policy_label,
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
write.csv(
  bal_long,
  file.path(dir_out, "balance_table.csv"),
  row.names = FALSE
)
cat("Wrote", file.path(dir_out, "balance_table.csv"), "\n")

## Faceted love plot for THIS policy: one panel per epoch, written to figures/.
## Reads back the CSV just written rather than the fitted weightit objects, so
## the figure a run produces is exactly the one `love_plots_by_epoch.R` would
## rebuild from the committed table.
invisible(tryCatch(
  {
    ## Sourced into its own environment so its top-level objects
    ## (POL_LAB, tidy_cov, ...) cannot collide with anything in this script.
    lp_env <- new.env(parent = globalenv())
    sys.source(
      file.path(
        "analysis",
        "love_plots_by_epoch.R"
      ),
      envir = lp_env
    )
    lp_env$love_plot_by_epoch(POLICY)
  },
  error = function(e) {
    cat("  (faceted love plot skipped:", conditionMessage(e), ")\n")
  }
))

## Quick-look love plot per epoch for eyeballing during development; the report
## rebuilds these from the CSV above.
invisible(tryCatch(
  {
    for (k in names(fit_obs$diagnostics)) {
      w <- fit_obs$diagnostics[[k]]$weighit_obj
      if (is.null(w)) {
        next
      }
      ## `stars = "raw"` labels which rows are raw rather than standardized
      ## mean differences (binary/factor covariates are reported raw), which is
      ## what cobalt warns about when both appear on one axis.
      p <- cobalt::love.plot(
        w,
        stat = "mean.diffs",
        abs = TRUE,
        thresholds = c(m = .1),
        stars = "raw",
        title = sprintf("%s — %s", policy_label, k)
      )
      ggplot2::ggsave(
        file.path(dir_out, paste0("love_plot_", k, ".png")),
        p,
        width = 7,
        height = 4,
        dpi = 150
      )
    }
  },
  error = function(e) {
    cat("  (love plot PNGs skipped:", conditionMessage(e), ")\n")
  }
))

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
