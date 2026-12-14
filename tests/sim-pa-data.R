## ============================================================================
## SIMULATE A PA-ANALYSIS DATASET WITH A KNOWN TRUTH
##
## Purpose: check that the PA workflow (within-territory CEM + doubly-robust
## g-computation + territory cluster bootstrap, see
## analysis/pa_cem/analysis.R) RECOVERS an effect that we
## put in on purpose. The real data are 370,070 rows and the bootstrap takes
## ~100 minutes; this file makes a small dataset with the SAME COLUMN NAMES so
## the workflow can be pointed at it unmodified and run in minutes.
##
## ---------------------------------------------------------------------------
## THE SIMULATED TRUTH (what the analysis should recover)
##
##   * 50 jurisdictions (ISO_TER1), 500 PA polygons (Type_MRG_PA), grid cells
##     nested inside polygons, 4 years -> 3 ANALYSABLE EPOCHS (see below).
##   * Jurisdictions are split into those with a policy (cutting_restrict2 == 1)
##     and those without (== 0). The split is at the JURISDICTION level, which
##     is how the real moderator works.
##   * PA is grid-level and TIME-CONSTANT (a cell is protected for the whole
##     panel), exactly as in the real data.
##   * PA EFFECT:
##       - in jurisdictions WITHOUT a policy: NULL (exactly zero, all epochs);
##       - in jurisdictions WITH a policy: NEGATIVE (protection reduces loss)
##         and VARYING BY EPOCH -- see `pa_effect_pp_policy` below.
##     So the headline interaction contrast (PA effect | policy) - (PA effect |
##     no policy) has a known non-zero value, and the per-epoch PA effects have
##     a known shape.
##   * Two MATCHING VARIABLES occupying the column names the workflow already
##     matches on (log10_citydist, log10Area_1996_km2), so no analysis code
##     changes are needed:
##       - log10Area_1996_km2 is pure noise -- unrelated to PA and to loss;
##       - log10_citydist is a REAL CONFOUNDER (see below). This is what makes
##         the test a test OF THE MATCHING rather than merely of the estimator.
##
## ---------------------------------------------------------------------------
## THE CONFOUNDER -- why the matching stage has real work to do.
##
## `log10_citydist` (remoteness) does BOTH of the things that define a
## confounder:
##   1. it drives PA PLACEMENT -- remote cells are much more likely to be
##      protected (`pa_prob_by_remoteness`), which is how real PAs get sited; and
##   2. it drives LOSS on its own -- remote cells lose less mangrove regardless
##      of protection (`remoteness_loss_pp`).
## Neither path involves the PA effect, so the causal effect we are trying to
## recover is unaffected. What the confounder does is BIAS the NAIVE
## protected-minus-unprotected difference: protected cells are disproportionately
## remote, and remote cells would have lost less anyway, so the raw difference
## overstates how much protection helps. `sim_pa_realised()` reports both the
## naive (biased) and the within-stratum (unbiased) difference, and the size of
## the gap between them is the bias the CEM stage exists to remove.
##
## WHY THE CONFOUNDER IS CATEGORICAL UNDERNEATH. CEM coarsens continuous
## covariates into `cem_bins` EQUAL-WIDTH bins computed on whatever subset it is
## handed, so bin EDGES move between epochs and between bootstrap replicates. If
## remoteness varied smoothly, cells at opposite ends of one bin would differ in
## their true loss and a RESIDUAL confound would survive matching -- a bias that
## is a property of the coarsening, not of the estimator, and that no correct
## analysis could remove. So remoteness is drawn as a latent 3-LEVEL CLASS and
## `log10_citydist` is set to a tight, well-separated value per class. Equal-width
## binning into 3 bins then recovers those classes exactly and stably, the
## backdoor is fully closed WITHIN a stratum, and any bias left in the matched
## estimate is genuinely the estimator's. `n_remoteness_classes` is kept equal to
## the workflow's `cem_bins` for exactly this reason -- see the stopifnot in the
## generator.
##
## The confound is built to be LARGE ENOUGH TO SEE: with the shipped settings
## the naive difference in the no-policy stratum -- where the true effect is
## exactly zero -- is around -0.5 pp, i.e. an unmatched analysis "finds" a
## protection effect of about the size of the real one in the first epoch. A
## correct analysis must return zero there.
##
## WHY 4 YEARS FOR 3 EPOCHS. The workflow builds a one-epoch LAGGED loss and
## drops the first year because it has no lag. So to get 3 analysable epochs we
## must simulate 4. `sim_years` is the simulated series; `analysis_epochs` is
## what survives into the analysis, and it is what the effect sizes below are
## indexed by.
##
## RESIDUAL VARIANCE. The brief was "tight enough to recover the effect easily,
## not so tight the model fits fall over". The outcome is a pixel COUNT of loss
## out of a binomial denominator, so the residual spread is controlled by
## `overdispersion` (1 = pure binomial) plus jurisdiction/polygon random
## effects. See the NUMERICAL SAFETY block for why we do not set it to 1.
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr) # pivot_wider, in the generator self-check
})

## ---------------------------------------------------------------------------
## Simulation settings. Everything the test's expectations depend on is here.
## ---------------------------------------------------------------------------
sim_pa_settings <- list(
  seed = 20260912,

  n_jurisdictions = 50L,
  n_polygons = 500L,
  n_grids = 3000L, # grid cells, nested in polygons

  ## 4 simulated years -> 3 analysable epochs (the first is consumed by the lag).
  sim_years = c(1996, 2001, 2006, 2011),

  prop_policy_jurisdictions = 0.5, # jurisdictions with cutting_restrict2 == 1
  prop_protected = 0.40, # grid cells with PA == 1 (real data: 0.41)

  ## ---- THE CONFOUNDER: REMOTENESS -----------------------------------------
  ## A latent 3-level remoteness class per grid cell, surfaced to the analysis
  ## ONLY as `log10_citydist`. See the CONFOUNDER block in the header for why it
  ## is categorical underneath rather than smooth.
  ##
  ## Must equal the workflow's `cem_bins` (3), so that CEM's equal-width
  ## coarsening of log10_citydist recovers the classes one-for-one and the
  ## backdoor closes exactly. Checked at generation time.
  n_remoteness_classes = 3L,

  ## Class prevalence: near, mid, remote. Mildly skewed towards the near class,
  ## as real coastlines are.
  remoteness_class_probs = c(0.40, 0.35, 0.25),

  ## The log10 distance-to-city value each class is placed at, and the (small)
  ## within-class jitter. The gaps between centres are ~13 jitter SDs, so the
  ## classes do not overlap and equal-width binning separates them cleanly
  ## whatever subset CEM is handed. Range matches the real covariate's.
  remoteness_class_centres = c(1.5, 2.1, 2.7),
  remoteness_jitter_sd = 0.02,

  ## PATH 1 -- remoteness -> PA. Probability of protection by class. Remote
  ## cells are far more likely to be protected. The `prop_protected` target is
  ## still honoured on average: these probabilities are RESCALED per
  ## jurisdiction so the realised protected share matches it (see the generator),
  ## which keeps the matched sample size comparable to the unconfounded version.
  pa_prob_by_remoteness = c(0.20, 0.40, 0.70),

  ## PATH 2 -- remoteness -> LOSS. Percentage-POINT shift in baseline loss
  ## proportion by class, applied to EVERY cell regardless of protection. Remote
  ## cells lose less anyway. This is what turns path 1 into a bias rather than a
  ## harmless imbalance.
  ##
  ## Sized so the naive difference in the null (no-policy) stratum is about
  ## -0.5 pp: big enough that an unmatched analysis would report a spurious
  ## protection effect comparable to the real one, small enough that the
  ## baseline stays comfortably positive in every class (2% - 0.6% = 1.4% at
  ## worst, before any PA effect).
  remoteness_loss_pp = c(+0.6, 0.0, -0.6),

  ## Baseline loss on the proportion scale, for an unprotected cell. The real
  ## data average ~0.2% loss per 5-yr epoch at the grid scale; we use a higher
  ## baseline (2%) so that a negative PA effect has room to show without
  ## pushing predicted counts to zero (see NUMERICAL SAFETY).
  baseline_loss_prop = 0.02,

  ## ---- THE EFFECT WE ARE TRYING TO RECOVER --------------------------------
  ## Percentage-POINT change in loss proportion caused by protection, indexed
  ## by analysable epoch. NEGATIVE = protection REDUCES loss (the workflow's
  ## stated sign convention).
  ##
  ## In no-policy jurisdictions the effect is exactly 0 in every epoch.
  ## In policy jurisdictions it is negative and grows over time, so that the
  ## by-epoch output has a known, non-flat shape to check against.
  pa_effect_pp_nopolicy = c("2001" = 0, "2006" = 0, "2011" = 0),
  pa_effect_pp_policy = c("2001" = -0.5, "2006" = -1.0, "2011" = -1.5),

  ## ---- RESIDUAL VARIANCE ---------------------------------------------------
  ## Overdispersion multiplier on the binomial variance. 1 = pure binomial.
  ## Small random effects on top, on the logit scale.
  overdispersion = 2.0,
  sd_jurisdiction = 0.15, # logit-scale jurisdiction random intercept
  sd_polygon = 0.10, # logit-scale polygon random intercept

  ## Mangrove area per cell, as a binomial denominator in pixels. UNEVEN across
  ## jurisdictions (the brief): each jurisdiction draws a mean cell size, then
  ## cells vary around it. Bigger denominators = tighter proportions.
  pixels_lognorm_meanlog = 6.2, # ~ exp(6.2) = 493 px, near the real median
  pixels_lognorm_sdlog_within = 0.5, # spread of cells within a jurisdiction
  pixels_lognorm_sdlog_between = 0.6 # spread of jurisdiction means
)

## ---------------------------------------------------------------------------
## NUMERICAL SAFETY -- why these numbers and not tighter ones.
##
## The brief asked for tight residual variance, but there is a floor below which
## the fits themselves start failing rather than the estimate getting sharper:
##
##  * BASELINE ABOVE ZERO. quasibinomial g-computation needs the counterfactual
##    mean loss to stay positive: the log-ratio scale the workflow reports is
##    ln(mean(p1)/mean(p0)), which blows up as mean(p0) -> 0. With baseline 2%
##    and the largest effect -1.5 pp, a protected cell in a policy jurisdiction
##    still has 0.5% expected loss, so neither arm approaches zero.
##  * ENOUGH PIXELS, NOT TOO FEW. The denominator is the real precision knob
##    here. ~500 px at 2% loss gives ~10 lost pixels per cell, so a cell is
##    informative but still stochastic -- no all-zero strata and no separation.
##  * OVERDISPERSION > 1. Pure binomial (= 1) would be the tightest possible
##    outcome, but the workflow fits a QUASIbinomial and estimates a dispersion
##    parameter. Handing it perfectly binomial data is an unrealistically easy
##    case and makes the SE comparison meaningless. 2.0 is mild -- far below the
##    real data -- so the effect stays easy to recover.
##  * RANDOM EFFECTS SMALL BUT NON-ZERO. The bootstrap resamples jurisdictions,
##    so if jurisdictions were identical the bootstrap would have nothing to
##    resample and would report near-zero SEs. Small (0.10-0.15 logit) effects
##    give it real between-cluster variation without swamping the signal.
##
## If you want to make recovery EASIER, raise the pixel counts first -- it
## sharpens the outcome without touching the causal structure or risking
## degenerate strata.
## ---------------------------------------------------------------------------

## The epochs that survive into the analysis (the first simulated year is
## consumed by the lag). Derived, never hard-coded, so changing sim_years
## cannot leave this stale.
sim_pa_analysis_epochs <- function(settings = sim_pa_settings) {
  settings$sim_years[-1]
}

## ---------------------------------------------------------------------------
## The truth table: the PA effect, in percentage points, for every combination
## of analysable epoch x policy stratum. This is what the analysis output gets
## compared against, so it is BUILT FROM THE SAME VECTORS the simulation uses
## -- there is no second, hand-written copy to drift out of sync.
## ---------------------------------------------------------------------------
sim_pa_truth <- function(settings = sim_pa_settings) {
  eps <- as.character(sim_pa_analysis_epochs(settings))

  stopifnot(
    "pa_effect_pp_nopolicy must name every analysable epoch" = setequal(
      names(settings$pa_effect_pp_nopolicy),
      eps
    ),
    "pa_effect_pp_policy must name every analysable epoch" = setequal(
      names(settings$pa_effect_pp_policy),
      eps
    )
  )

  truth <- expand.grid(
    epoch = as.numeric(eps),
    cutting_restrict2 = c(0L, 1L),
    stringsAsFactors = FALSE
  )
  truth$pa_effect_pp <- ifelse(
    truth$cutting_restrict2 == 1L,
    settings$pa_effect_pp_policy[as.character(truth$epoch)],
    settings$pa_effect_pp_nopolicy[as.character(truth$epoch)]
  )

  ## The interaction contrast the workflow reports, per epoch:
  ## (PA effect | policy) - (PA effect | no policy).
  inter <- settings$pa_effect_pp_policy[eps] -
    settings$pa_effect_pp_nopolicy[eps]

  list(
    by_epoch_by_policy = truth,
    ## Marginal over epochs, WITHIN a policy stratum. The workflow's pooled
    ## estimate is a cell-weighted average over epochs; epochs are balanced by
    ## construction here (every cell appears in every epoch), so the simple
    ## mean is the right target.
    pooled_nopolicy_pp = mean(settings$pa_effect_pp_nopolicy[eps]),
    pooled_policy_pp = mean(settings$pa_effect_pp_policy[eps]),
    pooled_interaction_pp = mean(inter),
    interaction_by_epoch_pp = inter
  )
}

## ============================================================================
## THE GENERATOR
##
## Returns a data.frame with the SAME COLUMN NAMES as data/dat3.csv, so
## analysis/pa_cem/analysis.R runs against it with only
## `dat_path` changed. Columns the workflow never reads are still present (as
## constants or noise) so that nothing errors on a missing name.
##
## STRUCTURE OF THE EFFECT. We want the PA effect to be a known number of
## PERCENTAGE POINTS on the loss proportion, because that is the scale the
## workflow reports. But the outcome is generated as a binomial count, whose
## natural parameter is the logit. So we do the arithmetic on the PROPORTION
## scale first -- take each cell's baseline proportion, add the epoch- and
## policy-specific effect in pp if the cell is protected -- and only then
## convert to the logit for sampling. The pp effect is therefore EXACT by
## construction at the cell level, rather than being an approximation of some
## odds-ratio.
## ============================================================================
simulate_pa_data <- function(settings = sim_pa_settings) {
  set.seed(settings$seed)

  eps <- sim_pa_analysis_epochs(settings)
  sim_pa_truth(settings) # validates the effect vectors against the epochs

  ## ---- jurisdictions ------------------------------------------------------
  n_ter <- settings$n_jurisdictions
  ter <- data.frame(
    ISO_TER1 = sprintf("TER%02d", seq_len(n_ter)),
    stringsAsFactors = FALSE
  )

  ## Policy assignment: exactly `prop_policy_jurisdictions` of jurisdictions get
  ## the policy. Assigned by a SHUFFLE, not a coin flip, so the design is
  ## balanced in every run and a seed change cannot land us with 40/10.
  n_policy <- round(n_ter * settings$prop_policy_jurisdictions)
  ter$cutting_restrict2 <- 0L
  ter$cutting_restrict2[sample(n_ter, n_policy)] <- 1L

  ## The secondary moderator the workflow also reports. Made a strict SUBSET of
  ## the policy jurisdictions (as in the real data, where medium-high cutting
  ## restriction implies some restriction), and given NO effect of its own --
  ## it exists so the workflow's secondary output has valid support, not as a
  ## thing to recover.
  ter$cutting_medium_high <- 0L
  pol_idx <- which(ter$cutting_restrict2 == 1L)
  ter$cutting_medium_high[sample(pol_idx, round(length(pol_idx) / 2))] <- 1L

  ## Jurisdiction-level nuisance covariates the outcome model adjusts for.
  ter$GDPPC_PPP_CI <- round(exp(rnorm(n_ter, log(15000), 0.6)))
  ter$Relative_extent <- rnorm(n_ter, 11.5, 1.5)
  ter$Worldbank_region <- sample(
    c("East Asia & Pacific", "Latin America & Caribbean", "Sub-Saharan Africa"),
    n_ter,
    replace = TRUE
  )
  ter$Government_type2 <- sample(c("Democracy", "Other"), n_ter, replace = TRUE)

  ## Jurisdiction random intercept (logit scale) -- the between-cluster
  ## variation the territory bootstrap resamples.
  ter$u_ter <- rnorm(n_ter, 0, settings$sd_jurisdiction)

  ## ---- UNEVEN MANGROVE AREA ACROSS JURISDICTIONS --------------------------
  ## Two distinct kinds of unevenness, both asked for in the brief:
  ##   1. a jurisdiction's TYPICAL CELL SIZE (pixels per cell) varies, and
  ##   2. the NUMBER of cells per jurisdiction varies.
  ## Together these make total mangrove area per jurisdiction highly skewed,
  ## like the real data, which is what stresses the cluster bootstrap: a few
  ## big jurisdictions carry much of the information.
  ter$ter_meanlog <- settings$pixels_lognorm_meanlog +
    rnorm(n_ter, 0, settings$pixels_lognorm_sdlog_between)

  ## ---- polygons, allocated unevenly to jurisdictions ----------------------
  ## A Dirichlet-like share via normalised exponentials gives a realistic skew
  ## (some jurisdictions hold many polygons, some only one) while guaranteeing
  ## EVERY jurisdiction gets at least one -- an empty jurisdiction would be
  ## silently dropped and quietly shrink the design.
  shares <- rexp(n_ter)
  shares <- shares / sum(shares)
  n_poly_extra <- settings$n_polygons - n_ter
  stopifnot(
    "n_polygons must be >= n_jurisdictions" = n_poly_extra >= 0
  )
  poly_per_ter <- 1L + as.integer(rmultinom(1, n_poly_extra, shares))

  poly <- data.frame(
    Type_MRG_PA = sprintf("POLY%04d", seq_len(settings$n_polygons)),
    ISO_TER1 = rep(ter$ISO_TER1, times = poly_per_ter),
    stringsAsFactors = FALSE
  )
  ## Geomorphic typology is a polygon property (in the real data Type_MRG_PA
  ## never spans two classes -- the workflow's CEM relies on that nesting).
  poly$Class.x <- sample(
    c("Delta", "Estuary", "Lagoon", "OpenCoast"),
    settings$n_polygons,
    replace = TRUE
  )
  poly$u_poly <- rnorm(settings$n_polygons, 0, settings$sd_polygon)

  ## ---- grid cells, allocated unevenly to polygons -------------------------
  grid_shares <- rexp(settings$n_polygons)
  grid_shares <- grid_shares / sum(grid_shares)
  n_grid_extra <- settings$n_grids - settings$n_polygons
  stopifnot("n_grids must be >= n_polygons" = n_grid_extra >= 0)
  grids_per_poly <- 1L + as.integer(rmultinom(1, n_grid_extra, grid_shares))

  g <- data.frame(
    Type_MRG_PA_Grid = sprintf("GRID%05d", seq_len(settings$n_grids)),
    Type_MRG_PA = rep(poly$Type_MRG_PA, times = grids_per_poly),
    stringsAsFactors = FALSE
  )
  g <- left_join(g, poly, by = "Type_MRG_PA")
  g <- left_join(g, ter, by = "ISO_TER1")

  ## ---- THE CONFOUNDER: LATENT REMOTENESS CLASS ----------------------------
  ## Drawn per grid cell and time-constant. It is never written to the output:
  ## the analysis sees it only through `log10_citydist`, which is exactly the
  ## situation the matching stage is designed for -- a measured confounder.
  n_cls <- settings$n_remoteness_classes
  stopifnot(
    "remoteness_class_probs must give one probability per class" =
      length(settings$remoteness_class_probs) == n_cls,
    "remoteness_class_centres must give one centre per class" =
      length(settings$remoteness_class_centres) == n_cls,
    "pa_prob_by_remoteness must give one probability per class" =
      length(settings$pa_prob_by_remoteness) == n_cls,
    "remoteness_loss_pp must give one shift per class" =
      length(settings$remoteness_loss_pp) == n_cls
  )
  g$remote_cls <- sample(
    seq_len(n_cls),
    settings$n_grids,
    replace = TRUE,
    prob = settings$remoteness_class_probs
  )

  ## ---- THE TWO MATCHING VARIABLES -----------------------------------------
  ## log10_citydist IS THE CONFOUNDER: a tight draw around its class centre, so
  ## CEM's equal-width coarsening into `cem_bins` bins recovers the latent class
  ## exactly (see the CONFOUNDER block in the header).
  ## log10Area_1996_km2 is pure noise -- unrelated to PA, to the policy and to
  ## loss -- so the matching stage has one variable that genuinely needs
  ## adjusting and one that does not.
  g$log10_citydist <- settings$remoteness_class_centres[g$remote_cls] +
    rnorm(settings$n_grids, 0, settings$remoteness_jitter_sd)
  g$log10Area_1996_km2 <- rnorm(settings$n_grids, -0.5, 0.5)

  ## ---- PA STATUS: grid-level, TIME-CONSTANT, CONFOUNDED BY REMOTENESS ------
  ## Protection probability DEPENDS ON REMOTENESS (`pa_prob_by_remoteness`),
  ## so the protected and unprotected arms differ systematically in a variable
  ## that also drives loss. That is the confound the CEM stage exists to remove;
  ## it is fully measured (it acts only through log10_citydist), so a correct
  ## analysis must still recover the true effect.
  ##
  ## PA remains INDEPENDENT OF THE POLICY given remoteness -- remoteness classes
  ## are drawn identically in both strata -- so the policy moderator is not
  ## itself confounded and the interaction contrast keeps its known value.
  ##
  ## PA is drawn ONCE PER GRID CELL and then repeated across years, so a cell is
  ## protected for the whole panel, as in the real data.
  ##
  ## Drawn WITHIN JURISDICTION, with the class probabilities RESCALED so each
  ## jurisdiction still hits `prop_protected` overall. Two reasons:
  ##   * the workflow matches within jurisdiction and discards any jurisdiction
  ##     with only one arm, so a jurisdiction that came out all-protected by
  ##     chance would silently vanish from the design; and
  ##   * holding the protected SHARE fixed keeps the matched sample size
  ##     comparable to an unconfounded design, so the width of the recovered
  ##     interval reflects the confounding rather than a change in n.
  ## Rescaling is multiplicative on the odds, which preserves the ORDERING and
  ## the relative strength of the remoteness -> PA path while moving the mean.
  g$PA <- 0L
  odds <- settings$pa_prob_by_remoteness / (1 - settings$pa_prob_by_remoteness)
  for (tt in unique(g$ISO_TER1)) {
    idx <- which(g$ISO_TER1 == tt)
    cls <- g$remote_cls[idx]

    ## Solve for the odds multiplier `k` that makes the mean protection
    ## probability in THIS jurisdiction equal prop_protected. Monotone in k, so
    ## a bisection is enough and cannot fail to converge.
    mean_p <- function(k) mean((k * odds[cls]) / (1 + k * odds[cls]))
    k <- tryCatch(
      uniroot(
        function(k) mean_p(k) - settings$prop_protected,
        interval = c(1e-4, 1e4)
      )$root,
      error = function(e) 1 # jurisdiction too small to hit the target exactly
    )
    p_pa <- (k * odds[cls]) / (1 + k * odds[cls])

    pa <- rbinom(length(idx), 1L, p_pa)

    ## Guarantee both arms are present. A jurisdiction with one arm is dropped
    ## by the workflow, and with remoteness-driven assignment an all-one-arm
    ## draw is likelier than under uniform assignment (a small
    ## jurisdiction can be entirely remote). Flip the most/least likely cell
    ## rather than redrawing, so the remoteness gradient is preserved.
    if (length(idx) >= 2L) {
      if (all(pa == 1L)) pa[which.min(p_pa)] <- 0L
      if (all(pa == 0L)) pa[which.max(p_pa)] <- 1L
    }
    g$PA[idx] <- pa
  }

  ## Cell size in pixels: uneven within jurisdiction, around that
  ## jurisdiction's own mean (set above). Time-constant.
  g$npixels_mangrove <- pmax(
    30L,
    round(exp(rnorm(
      settings$n_grids,
      g$ter_meanlog,
      settings$pixels_lognorm_sdlog_within
    )))
  )

  ## ---- expand to the panel ------------------------------------------------
  d <- g[rep(seq_len(nrow(g)), each = length(settings$sim_years)), ]
  d$year <- rep(settings$sim_years, times = nrow(g))
  rownames(d) <- NULL

  ## ---- THE OUTCOME --------------------------------------------------------
  ## Step 1: each cell-year's baseline loss proportion for an UNPROTECTED cell.
  ## The random effects act on the logit scale; the effect is added afterwards
  ## on the proportion scale (see the header of this function for why).
  logit <- function(p) log(p / (1 - p))
  inv_logit <- function(x) 1 / (1 + exp(-x))

  eta0 <- logit(settings$baseline_loss_prop) + d$u_ter + d$u_poly
  p0 <- inv_logit(eta0)

  ## Step 1b: THE SECOND CONFOUNDING PATH -- remoteness -> loss. A shift in
  ## baseline loss that applies to EVERY cell, protected or not, so it changes
  ## what the arms WOULD have lost rather than what protection does. Added on
  ## the proportion scale, for the same reason the PA effect is (below): it
  ## keeps the induced bias an exact, known number of percentage points.
  ##
  ## Combined with the remoteness -> PA path this is what makes the naive
  ## difference biased. Both paths run through log10_citydist alone, so the
  ## confounding is entirely measured and the CEM stage can close it.
  p0 <- p0 + settings$remoteness_loss_pp[d$remote_cls] / 100
  p0 <- pmin(pmax(p0, 1e-4), 0.95)

  ## Step 2: the PA effect in percentage points, looked up by epoch and policy
  ## stratum. The FIRST simulated year gets the same effect as the first
  ## analysable epoch -- it is dropped by the lag and never reaches the
  ## estimator, but giving it a sane value keeps the lagged-loss covariate free
  ## of a spurious jump between year 1 and year 2.
  eff_lookup <- function(year, policy) {
    yr_key <- as.character(ifelse(year %in% eps, year, eps[1]))
    ifelse(
      policy == 1L,
      settings$pa_effect_pp_policy[yr_key],
      settings$pa_effect_pp_nopolicy[yr_key]
    )
  }
  eff_pp <- eff_lookup(d$year, d$cutting_restrict2)

  ## Step 3: apply it to the protected cells only, on the proportion scale.
  ## Floored well above zero: a proportion at or below 0 cannot be sampled
  ## from, and one near zero makes the log-ratio scale explode. The floor is
  ## never reached with the settings above (baseline 2%, max effect -1.5 pp);
  ## it is here so that an edited, more aggressive effect degrades gracefully
  ## instead of producing NaNs deep inside the workflow.
  p_true <- p0 + ifelse(d$PA == 1L, eff_pp / 100, 0)
  p_true <- pmin(pmax(p_true, 1e-4), 0.95)

  ## Step 4: sample the loss counts with mild overdispersion. Beta-binomial:
  ## a per-row beta draw around p_true whose spread is set by
  ## `overdispersion` (= 1 collapses to a plain binomial). This is the
  ## residual-variance knob described in the NUMERICAL SAFETY block.
  n_px <- d$npixels_mangrove
  if (settings$overdispersion > 1) {
    ## Solve the beta-binomial variance inflation factor
    ## 1 + (n-1)*rho = overdispersion for rho, using a representative n so the
    ## nominal dispersion is hit on average across the (uneven) cell sizes.
    n_rep <- mean(n_px)
    rho <- (settings$overdispersion - 1) / (n_rep - 1)
    rho <- min(max(rho, 1e-8), 0.5)
    nu <- (1 - rho) / rho
    p_draw <- rbeta(nrow(d), p_true * nu, (1 - p_true) * nu)
  } else {
    p_draw <- p_true
  }
  d$npixels_loss <- rbinom(nrow(d), n_px, p_draw)
  d$npixels_stable <- n_px - d$npixels_loss
  d$npixels <- n_px

  ## ---- columns the workflow reads or merely expects to exist --------------
  ## Present so the script's NA filters and formulas resolve. Only the ones
  ## used by the model spec carry signal; the rest are constants or noise.
  d$clumpy <- runif(nrow(d), 0.5, 1) # a loss covariate in the outcome model
  d$citydist_mean <- 10^d$log10_citydist
  d$Area_1996_km2 <- 10^d$log10Area_1996_km2
  d$WGI_after_corrected <- rnorm(nrow(d))
  d$cutting_restrict <- d$cutting_restrict2
  d$national_policy <- 0L
  d$Government_type <- d$Government_type2
  d$coordination <- 0L
  d$coord2 <- 0L
  d$rate_loss_human <- 0
  d$loss_human_km2 <- 0
  d$X <- runif(nrow(d), -180, 180)
  d$Y <- runif(nrow(d), -30, 30)
  d$ln_loss <- log(d$npixels_loss + 1)
  d$ln_area <- log(d$npixels + 1)
  d$loss_pa <- 0

  ## Drop the simulation's internal machinery -- the latent random effects and
  ## the true probabilities must NOT reach the analysis, or a future edit could
  ## accidentally adjust for them.
  d$u_ter <- NULL
  d$u_poly <- NULL
  d$ter_meanlog <- NULL
  d$npixels_mangrove <- NULL
  ## The latent remoteness CLASS goes too: the analysis must work from
  ## log10_citydist alone, exactly as it would with a real measured confounder.
  ## (sim_pa_realised() recovers the class by binning log10_citydist, the same
  ## way CEM does, so the within-stratum comparison does not need this column.)
  d$remote_cls <- NULL

  ## Column order matching data/dat3.csv, so a diff against the real file is
  ## readable. Any extra simulated columns are appended rather than dropped.
  real_cols <- c(
    "Type_MRG_PA_Grid", "Type_MRG_PA", "year", "PA", "WGI_after_corrected",
    "GDPPC_PPP_CI", "cutting_restrict", "cutting_restrict2",
    "cutting_medium_high", "national_policy", "Relative_extent",
    "Worldbank_region", "Government_type", "citydist_mean", "coordination",
    "Class.x", "ISO_TER1", "rate_loss_human", "loss_human_km2", "clumpy",
    "Area_1996_km2", "X", "Y", "ln_loss", "ln_area", "loss_pa",
    "Government_type2", "npixels_loss", "npixels", "npixels_stable", "coord2",
    "log10_citydist", "log10Area_1996_km2"
  )
  d <- d[, c(intersect(real_cols, names(d)), setdiff(names(d), real_cols))]

  d
}

## ---------------------------------------------------------------------------
## RECOVER THE REMOTENESS STRATUM FROM THE OBSERVED DATA.
##
## The latent class is deliberately NOT written to the CSV, so anything that
## needs to compare like with like has to rebin `log10_citydist` the same way
## CEM does: equal-width bins over the observed range. Because the classes are
## tight and well separated (see the CONFOUNDER block in the header), this
## returns the latent class exactly -- which is the whole point of making the
## confounder categorical underneath.
##
## Used by the generator self-check and by sim_pa_realised() to compute the
## WITHIN-STRATUM (unbiased) PA difference, i.e. the quantity a correct matched
## analysis is estimating.
## ---------------------------------------------------------------------------
sim_pa_remoteness_stratum <- function(d, settings = sim_pa_settings) {
  cut(
    d$log10_citydist,
    breaks = settings$n_remoteness_classes,
    labels = FALSE,
    include.lowest = TRUE
  )
}

## ============================================================================
## SELF-CHECK -- does the SIMULATED DATA actually contain the effect we asked
## for, and the confound we asked for, before any estimator touches it?
##
## This is a check on the GENERATOR, not on the workflow. If it fails, the
## simulation is wrong and any conclusion about the workflow drawn from it is
## meaningless -- so run it before trusting a recovery result.
##
## It reports TWO differences in mean loss proportion (protected minus
## unprotected), per epoch and policy stratum, straight from the counts:
##
##   * NAIVE -- pooled over everything. This is BIASED BY CONSTRUCTION:
##     protected cells are disproportionately remote and remote cells lose less
##     anyway, so it overstates the benefit of protection. It should NOT land on
##     the truth, and the check warns if it does -- a naive difference that is
##     already correct would mean the confound never made it into the data and
##     the test had quietly stopped testing the matching.
##
##   * WITHIN-STRATUM -- computed inside each remoteness class and then averaged
##     back over the TREATED cells' class distribution (an ATT weighting, which
##     is the estimand the workflow's CEM targets). With the confound closed
##     this SHOULD land on the simulated truth up to sampling noise. It is the
##     number the recovery check is judged against.
##
## The gap between the two is the bias the CEM stage has to remove.
##
## Both are PIXEL-WEIGHTED means (pooled counts), matching how the workflow's
## binomial outcome weights cells by exposure.
## ============================================================================
check_sim_pa_data <- function(d, settings = sim_pa_settings, verbose = TRUE) {
  truth <- sim_pa_truth(settings)
  eps <- sim_pa_analysis_epochs(settings)
  realised <- sim_pa_realised(d, settings)

  cmp <- truth$by_epoch_by_policy %>%
    left_join(
      realised$by_epoch_by_policy,
      by = c("epoch", "cutting_restrict2")
    ) %>%
    mutate(
      error_pp = within_stratum_pp - pa_effect_pp,
      bias_pp = naive_pp - within_stratum_pp
    )

  if (verbose) {
    cat("---- Generator self-check: PA difference vs simulated truth ----\n")
    cat("(pixel-weighted loss proportion, protected minus unprotected)\n")
    cat("naive       = pooled over all cells -- BIASED by the remoteness confound\n")
    cat("within      = within remoteness class, ATT-weighted -- the honest target\n")
    cat("error       = within minus truth (should be ~0)\n")
    cat("bias        = naive minus within -- what the matching has to remove\n\n")
    print(
      cmp %>%
        transmute(
          epoch,
          policy = cutting_restrict2,
          truth_pp = round(pa_effect_pp, 3),
          naive_pp = round(naive_pp, 3),
          within_pp = round(within_stratum_pp, 3),
          error_pp = round(error_pp, 3),
          bias_pp = round(bias_pp, 3)
        ),
      row.names = FALSE
    )
    cat(sprintf(
      "\nmax |error| (within vs truth) = %.3f pp | mean |bias| from confounding = %.3f pp\n",
      max(abs(cmp$error_pp)),
      mean(abs(cmp$bias_pp))
    ))
    cat(sprintf(
      "zero-loss cell-years = %.1f%% | mean loss = %.3f%%\n",
      100 * mean(d$npixels_loss == 0),
      100 * sum(d$npixels_loss) / sum(d$npixels_loss + d$npixels_stable)
    ))

    ## ---- IS THE CONFOUND ACTUALLY THERE? --------------------------------
    ## Both arms of the confound are checked separately, so a broken one is
    ## named rather than just showing up as a smaller bias.
    cls <- sim_pa_remoteness_stratum(d, settings)
    pa_by_cls <- tapply(d$PA, cls, mean)
    loss_by_cls <- tapply(seq_len(nrow(d)), cls, function(i) {
      sum(d$npixels_loss[i]) / sum(d$npixels_loss[i] + d$npixels_stable[i])
    })
    cat("\n---- The confound, as it appears in the data ----\n")
    cat(sprintf(
      "  recovered remoteness classes : %d (simulated: %d)\n",
      length(pa_by_cls),
      settings$n_remoteness_classes
    ))
    cat("  P(PA) by remoteness class    : ")
    cat(paste(sprintf("%.2f", pa_by_cls), collapse = " -> "), "\n")
    cat("  loss % by remoteness class    : ")
    cat(paste(sprintf("%.2f", 100 * loss_by_cls), collapse = " -> "), "\n")

    naive_null <- realised$by_epoch_by_policy %>%
      filter(cutting_restrict2 == 0L)
    cat(sprintf(
      "  naive PA effect where truth is ZERO (no-policy stratum): %s pp\n",
      paste(sprintf("%+.3f", naive_null$naive_pp), collapse = ", ")
    ))

    ## Warn loudly if the confound has gone missing -- silence here would mean
    ## the test had stopped exercising the matching without anyone noticing.
    if (max(abs(naive_null$naive_pp)) < 0.1) {
      cat(
        "\n  WARNING: the naive difference in the NULL stratum is near zero.\n",
        " The confound is not reaching the data, so this dataset no longer\n",
        " tests the matching stage. Check pa_prob_by_remoteness and\n",
        " remoteness_loss_pp.\n",
        sep = ""
      )
    }
    if (length(pa_by_cls) != settings$n_remoteness_classes) {
      cat(
        "\n  WARNING: equal-width binning of log10_citydist did not recover the\n",
        " simulated remoteness classes. The within-stratum target above is\n",
        " then not the quantity CEM estimates. Check remoteness_class_centres\n",
        " and remoteness_jitter_sd.\n",
        sep = ""
      )
    }
  }

  invisible(cmp)
}

## ============================================================================
## WRITE IT OUT
##
## Writes the simulated panel to tests/sim_dat3.csv and prints the truth the
## analysis should recover. Point the workflow's `dat_path` at this file.
## ============================================================================
write_sim_pa_data <- function(
  path = "tests/sim_dat3.csv",
  settings = sim_pa_settings
) {
  d <- simulate_pa_data(settings)
  write.csv(d, path, row.names = FALSE)
  cat(sprintf(
    "Wrote %s: %d rows, %d grid cells, %d polygons, %d jurisdictions, years %s\n",
    path,
    nrow(d),
    length(unique(d$Type_MRG_PA_Grid)),
    length(unique(d$Type_MRG_PA)),
    length(unique(d$ISO_TER1)),
    paste(sort(unique(d$year)), collapse = ", ")
  ))
  invisible(d)
}


## ---------------------------------------------------------------------------
## WHAT THIS TEST COVERS, AND WHAT IT DOES NOT.
##
## PA placement DEPENDS on log10_citydist, and log10_citydist also drives loss,
## so the unadjusted difference is biased by a known amount and the matched
## estimate has to remove it. That is the CEM stage's actual job, and it is
## under test.
##
## The confounding here is entirely MEASURED and entirely CATEGORICAL once
## coarsened, which is the friendly case -- deliberately, so that a failure
## points at the estimator rather than at an unclosable backdoor. Two harder
## variants remain worth writing:
##
##   * RESIDUAL CONFOUNDING WITHIN A BIN. Make remoteness vary smoothly instead
##     of in classes. CEM's equal-width coarsening then leaves a confound inside
##     each bin, and the matched estimate SHOULD retain a small, predictable
##     bias. The test becomes "is the leftover bias the size coarsening theory
##     says it is?" rather than "is it zero" -- a check on how much protection
##     the binning actually buys.
##
##   * UNMEASURED CONFOUNDING. Drive PA placement partly from a variable never
##     written to the CSV. No amount of matching can fix that; the value is in
##     quantifying how far the estimate moves, i.e. how sensitive the published
##     number is to a confounder of a given strength.
##
## Also absent: PA status that CHANGES over time (here a cell is protected
## for the whole panel, as in the real data), and any confounding of the POLICY
## moderator itself (remoteness is drawn identically in both policy strata, so
## the interaction contrast is clean by construction).
## ---------------------------------------------------------------------------

## ============================================================================
## REALISED (as opposed to NOMINAL) EFFECTS.
##
## WHY THIS EXISTS -- it is the difference between a test that measures the
## estimator and one that measures the random number generator.
##
## `sim_pa_truth()` returns the effects we ASKED FOR (-0.5, -1.0, -1.5 pp).
## Any one simulated dataset realises something slightly different, because the
## loss counts are random draws. That gap is larger than it sounds: the design
## has thousands of matched units, so the workflow's 95% interval can be narrow
## enough to EXCLUDE the nominal value while sitting exactly on the realised
## one. Checking recovery against the nominal value alone therefore produces a
## failure that says nothing about the estimator; it only says the dataset is
## finite.
##
## So the recovery check compares against BOTH:
##   * the REALISED effect -- the strict test of the estimator. This is the
##     right target: an unbiased estimator should recover what is in the data
##     it was handed.
##   * the NOMINAL effect -- a looser sanity check that the simulation is
##     configured as intended and the realised value has not drifted far.
##
## ---------------------------------------------------------------------------
## TWO REALISED EFFECTS, BECAUSE PA PLACEMENT IS CONFOUNDED.
##
## With remoteness driving both PA placement and loss, "the effect in this
## dataset" is not one number:
##
##   * `naive_pp` -- protected minus unprotected, pooled over everything. This
##     is what an UNMATCHED analysis would report, and it is BIASED: it mixes
##     the PA effect with the remoteness difference between the arms. It is
##     returned so the test can show how much bias the matching removed, and so
##     a regression that silently disables the matching shows up as the estimate
##     drifting towards this number. It is NOT a recovery target.
##
##   * `within_stratum_pp` -- computed inside each remoteness class, then
##     averaged back over the TREATED cells' class distribution. Closing the
##     backdoor this way makes it an unbiased estimate of the causal effect in
##     this dataset, and the ATT weighting matches the estimand CEM targets
##     (`estimand = "ATT"` in the workflow). THIS is the strict recovery target.
##
## The within-stratum value is computed on the FULL simulated sample, whereas
## the workflow estimates on the CEM-matched subset and additionally adjusts for
## the other covariates, so the two are not identical even in principle -- but
## both target the same estimand, and with the confounding fully measured they
## agree closely. That agreement is itself the thing being tested.
##
## Both are pixel-weighted differences in loss proportion, matching how the
## workflow's binomial outcome weights cells by exposure.
## ============================================================================
sim_pa_realised <- function(d, settings = sim_pa_settings) {
  eps <- sim_pa_analysis_epochs(settings)
  de <- d[d$year %in% eps, ]
  de$.remote <- sim_pa_remoteness_stratum(de, settings)

  ## Pixel-weighted loss proportion for one subset, split by PA arm. Returns the
  ## protected-minus-unprotected difference in percentage points.
  diff_pp <- function(x) {
    if (nrow(x) == 0L) {
      return(NA_real_)
    }
    agg <- tapply(
      seq_len(nrow(x)),
      x$PA,
      function(i) sum(x$npixels_loss[i]) / sum(x$npixels_loss[i] + x$npixels_stable[i])
    )
    if (length(agg) < 2L || !all(c("0", "1") %in% names(agg))) {
      return(NA_real_)
    }
    (agg[["1"]] - agg[["0"]]) * 100
  }

  ## The confounding-adjusted version: the same difference computed WITHIN each
  ## remoteness class, then averaged over the class distribution OF THE TREATED
  ## cells (ATT weights, weighted by treated mangrove pixels so the weighting
  ## matches the outcome model's exposure weighting).
  ##
  ## Strata where only one arm is present contribute nothing and their weight is
  ## dropped, mirroring what CEM does with an unmatchable stratum.
  within_pp <- function(x) {
    if (nrow(x) == 0L) {
      return(NA_real_)
    }
    parts <- lapply(split(x, x$.remote), function(xs) {
      d_pp <- diff_pp(xs)
      tr <- xs$PA == 1L
      w <- sum(xs$npixels_loss[tr] + xs$npixels_stable[tr])
      c(d = d_pp, w = w)
    })
    parts <- do.call(rbind, parts)
    ok <- !is.na(parts[, "d"]) & parts[, "w"] > 0
    if (!any(ok)) {
      return(NA_real_)
    }
    sum(parts[ok, "d"] * parts[ok, "w"]) / sum(parts[ok, "w"])
  }

  both <- function(x) {
    data.frame(
      naive_pp = diff_pp(x),
      within_stratum_pp = within_pp(x),
      stringsAsFactors = FALSE
    )
  }

  by_ep_pol <- do.call(
    rbind,
    lapply(eps, function(e) {
      do.call(
        rbind,
        lapply(c(0L, 1L), function(pol) {
          cbind(
            data.frame(
              epoch = e,
              cutting_restrict2 = pol,
              stringsAsFactors = FALSE
            ),
            both(de[de$year == e & de$cutting_restrict2 == pol, ])
          )
        })
      )
    })
  )

  pooled_nopolicy <- both(de[de$cutting_restrict2 == 0L, ])
  pooled_policy <- both(de[de$cutting_restrict2 == 1L, ])

  ## Per-epoch pooled across BOTH strata -- the quantity the workflow's
  ## `by_epoch` block reports.
  by_epoch <- do.call(rbind, lapply(eps, function(e) {
    cbind(data.frame(epoch = e), both(de[de$year == e, ]))
  }))
  rownames(by_epoch) <- as.character(eps)

  list(
    by_epoch_by_policy = by_ep_pol,

    ## --- the strict recovery targets (confounding closed) -----------------
    pooled_nopolicy_pp = pooled_nopolicy$within_stratum_pp,
    pooled_policy_pp = pooled_policy$within_stratum_pp,
    pooled_interaction_pp = pooled_policy$within_stratum_pp -
      pooled_nopolicy$within_stratum_pp,
    by_epoch_pp = setNames(by_epoch$within_stratum_pp, as.character(eps)),

    ## --- what an UNMATCHED analysis would have reported (not a target) ----
    naive = list(
      pooled_nopolicy_pp = pooled_nopolicy$naive_pp,
      pooled_policy_pp = pooled_policy$naive_pp,
      pooled_interaction_pp = pooled_policy$naive_pp - pooled_nopolicy$naive_pp,
      by_epoch_pp = setNames(by_epoch$naive_pp, as.character(eps))
    )
  )
}

## ---------------------------------------------------------------------------
## Run when executed directly (Rscript tests/sim-pa-data.R); silent when sourced
## by a test that just wants the functions.
##
## Kept at the very END of the file because the self-check calls
## sim_pa_realised(), which is defined below the generator -- running this
## block any earlier would hit a function that does not exist yet.
## ---------------------------------------------------------------------------
if (sys.nframe() == 0L) {
  d <- write_sim_pa_data()
  cat("\n")
  check_sim_pa_data(d)
  truth <- sim_pa_truth()
  cat("\n---- What the workflow should recover ----\n")
  cat(sprintf(
    "  PA effect | no policy (pooled)  : %+.2f pp\n",
    truth$pooled_nopolicy_pp
  ))
  cat(sprintf(
    "  PA effect | policy    (pooled)  : %+.2f pp\n",
    truth$pooled_policy_pp
  ))
  cat(sprintf(
    "  interaction contrast  (pooled)  : %+.2f pp\n",
    truth$pooled_interaction_pp
  ))
  cat("  per-epoch PA effect in policy jurisdictions:\n")
  for (e in names(sim_pa_settings$pa_effect_pp_policy)) {
    cat(sprintf(
      "    %s : %+.2f pp\n",
      e,
      sim_pa_settings$pa_effect_pp_policy[[e]]
    ))
  }
  cat("\nSign convention: NEGATIVE = protection REDUCES loss.\n")
}
