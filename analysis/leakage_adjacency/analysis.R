## ============================================================================
## LEAKAGE / SPILLOVER — did cutting restrictions displace mangrove loss into
## NEIGHBOURING territories?
##
## Neighbours are defined by EEZ adjacency, not by great-circle distance between
## mangrove centroids: centroid distance misclassifies neighbours (Kiribati and
## French Polynesia are EEZ neighbours with their mangroves 2,645 km apart). And
## the design is a within-territory panel, not a cross-section, because
## cross-sectionally "close to a restricted territory" is largely a synonym for
## "in Southeast Asia".
##
## THE DESIGN
## ----------
## Sample: territories that NEVER adopt the policy in 1996-2016. Their own
## treatment status is therefore constant, and any change in their loss cannot
## be their own policy.
##
## Exposure: `nbr_treated`, whether any EEZ-adjacent territory has the policy in
## that epoch. Because adoption is staggered (30 of 114 territories switch on
## `cutting_restrict2`), a never-treated territory's neighbours can switch from
## unrestricted to restricted while the territory itself does not move. That
## WITHIN-TERRITORY change in neighbour status is the identifying variation.
##
## Estimator: two-way fixed effects quasibinomial on pixel counts,
##
##   cbind(loss, stable) ~ nbr_treated + lag_loss_prop | ISO_TER1 + year
##
## Territory fixed effects absorb every time-invariant territory
## characteristic — region, governance, coastline, baseline loss pressure, and
## the spatial clustering of policy adoption itself. Epoch fixed effects absorb
## global shocks common to all territories. What identifies the coefficient is
## only the timing of NEIGHBOURS' adoption relative to a territory's own loss
## trajectory, which a cross-sectional comparison cannot isolate.
##
## SIGN CONVENTION: a POSITIVE coefficient is the LEAKAGE-CONSISTENT direction —
## more loss in an unrestricted territory when its neighbours become restricted.
##
## INFERENCE
## ---------
## Territory cluster bootstrap throughout (SPEC-AIM1.md §7): percentile CIs,
## bootstrap SEs and bootstrap p-values, for the headline, the lead test and the
## mangrove-distance sensitivity grid.
##
## WHAT IDENTIFICATION STILL REQUIRES
## ----------------------------------
## Parallel trends conditional on the fixed effects: absent neighbours' adoption,
## a territory whose neighbours adopt would have followed the same loss path as
## one whose neighbours did not. That is an assumption, not a result. It is
## probed with a LEAD ("anticipation") TEST, reported whatever it shows: the
## coefficient on neighbours' FUTURE adoption, controlling for current. Loss
## cannot be displaced by a policy that has not happened yet, so a large lead
## coefficient indicates the pre-trends assumption fails.
##
## MANGROVE-DISTANCE SCREEN
## ------------------------
## EEZ adjacency is necessary but not sufficient: EEZs tile the whole ocean, so
## 25% of adjacent pairs have their nearest mangroves >500 km apart, too far for
## cutting pressure to move. The headline screens neighbours at
## `mangrove_km_max` = 500 km minimum mangrove-to-mangrove distance. The
## sensitivity table re-runs at Inf / 1000 / 500 / 250 km, because the threshold
## is a judgement call and should be visible as one.
##
##
## WHAT THIS CANNOT SETTLE
## -----------------------
## If leakage is real it violates SUTVA and therefore also biases the HEADLINE
## ATT estimates, because never-treated comparison territories would not be
## untreated in the relevant sense. This script is the diagnostic for that
## problem, not a correction of it. The direction of that bias is stated in the
## output: positive leakage would make the headline ATT look MORE protective
## than it is.
##
## Run:  Rscript analysis/leakage_adjacency/analysis.R [policy]
##       policy defaults to cutting_restrict2
## ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(fixest)
  library(jsonlite)
  library(parallel)
})

dir_out <- "analysis/leakage_adjacency"
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
POLICY <- if (length(args) >= 1) args[1] else "cutting_restrict2"
POLICY_LABELS <- c(
  cutting_restrict2 = "any cutting restrictions",
  cutting_medium_high = "strict (medium-to-high) cutting restrictions",
  national_policy = "a national mangrove policy",
  coord2 = "cross-agency coordination"
)
stopifnot(POLICY %in% names(POLICY_LABELS))

## Headline screen: neighbours whose nearest mangroves are within this many km.
mangrove_km_max <- 500
mangrove_km_grid <- c(Inf, 1000, 500, 250)

n_boot <- 1000
seed <- 20260810
n_cores <- max(1, detectCores() - 4)

log_con <- file(file.path(dir_out, sprintf("log_%s.txt", POLICY)), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat("Leakage / spillover analysis — started", as.character(t0), "\n")
cat(sprintf("  policy = %s (%s)\n", POLICY, POLICY_LABELS[[POLICY]]))
cat(sprintf(
  "  mangrove screen = %g km | bootstrap = %d replicates on %d cores | seed %d\n\n",
  mangrove_km_max,
  n_boot,
  n_cores,
  seed
))

## ============================================================================
## 1. Adjacency + territory panel.
## ============================================================================
cat("---- 1. Data ----\n")

adj_path <- "analysis/eez_adjacency/adjacency_pairs.csv"
if (!file.exists(adj_path)) {
  stop(
    "No adjacency at ",
    adj_path,
    " — run analysis/eez_adjacency/build_adjacency.R first."
  )
}
pairs1 <- read.csv(adj_path, stringsAsFactors = FALSE)
cat(sprintf("  adjacency: %d neighbour pairs\n", nrow(pairs1)))

d <- read.csv("data/dat3_ter1.csv", stringsAsFactors = FALSE)
d$denom <- d$npixels_loss + d$npixels_stable
d <- d[d$denom > 0, ]
d$loss_prop <- d$npixels_loss / d$denom
d$treat <- d[[POLICY]]
cat(sprintf(
  "  panel: %d territory-years, %d territories, epochs %s\n",
  nrow(d),
  n_distinct(d$ISO_TER1),
  paste(sort(unique(d$year)), collapse = ", ")
))

## Lagged own loss, within territory. Serial dependence in loss is strong and a
## territory whose loss is already rising is not a clean counterfactual for one
## whose loss is flat.
d <- d %>%
  arrange(ISO_TER1, year) %>%
  group_by(ISO_TER1) %>%
  mutate(lag_loss_prop = dplyr::lag(loss_prop)) %>%
  ungroup()

## ============================================================================
## 2. Neighbour exposure.
##
## Built as a function of the screen so the sensitivity grid re-derives it
## rather than re-using the headline's neighbour sets.
## ============================================================================
cat("\n---- 2. Neighbour exposure ----\n")

## Symmetric neighbour lists from an unordered pair table.
nb_list <- function(p) {
  if (!nrow(p)) {
    return(list())
  }
  split(c(p$iso_b, p$iso_a), c(p$iso_a, p$iso_b))
}

## For each territory-year: how many of its neighbours have the policy?
## `treat_by_year` is a year -> named treatment vector lookup, so this is a
## table read rather than a join inside every bootstrap replicate.
add_exposure <- function(dat, nb, prefix) {
  treat_by_year <- split(setNames(dat$treat, dat$ISO_TER1), dat$year)
  n_nb <- vapply(dat$ISO_TER1, function(s) length(nb[[s]]), integer(1))
  n_tr <- vapply(
    seq_len(nrow(dat)),
    function(k) {
      s <- nb[[dat$ISO_TER1[k]]]
      if (!length(s)) {
        return(0L)
      }
      tv <- treat_by_year[[as.character(dat$year[k])]]
      sum(tv[s], na.rm = TRUE)
    },
    integer(1)
  )
  dat[[paste0(prefix, "_n")]] <- n_nb
  dat[[paste0(prefix, "_n_treated")]] <- n_tr
  dat[[paste0(prefix, "_treated")]] <- as.integer(n_tr > 0)
  dat[[paste0(prefix, "_share_treated")]] <- ifelse(
    n_nb > 0,
    n_tr / n_nb,
    NA_real_
  )
  dat
}

## Screen adjacency on mangrove proximity, then attach neighbour exposure.
build_panel <- function(dat, km_max) {
  p1 <- pairs1[
    is.finite(pairs1$mangrove_dist_km) & pairs1$mangrove_dist_km <= km_max,
  ]
  add_exposure(dat, nb_list(p1), "nbr")
}

d <- build_panel(d, mangrove_km_max)

## Never-treated territories only: their own policy status cannot confound.
never <- d %>%
  group_by(ISO_TER1) %>%
  summarise(ever = max(treat), .groups = "drop") %>%
  filter(ever == 0) %>%
  pull(ISO_TER1)

## The estimation sample drops 1996 (no lag) and territories with no neighbour.
est_sample <- function(dat) {
  dat %>% filter(ISO_TER1 %in% never, !is.na(lag_loss_prop), nbr_n > 0)
}
est <- est_sample(d)
cat(sprintf(
  "  never-treated territories: %d of %d\n",
  length(never),
  n_distinct(d$ISO_TER1)
))
cat(sprintf(
  "  estimation sample: %d territory-epochs, %d territories (1996 dropped: no lag)\n",
  nrow(est),
  n_distinct(est$ISO_TER1)
))

## The count that decides whether anything is identified: territories whose
## NEIGHBOUR treatment status changes over time. Territory fixed effects mean
## only these contribute.
n_varying <- function(dat) {
  sum(tapply(dat$nbr_treated, dat$ISO_TER1, function(z) {
    length(unique(z)) > 1
  }))
}
n_varies <- n_varying(est)

cat(sprintf(
  "  territories with WITHIN-territory variation in neighbour treatment: %d\n",
  n_varies
))
cat("  neighbour-treated territory-epochs:\n")
print(table(est$nbr_treated, est$year), zero.print = ".")

if (n_varies < 5) {
  cat(
    "\n  *** WARNING: fewer than 5 territories provide identifying variation.\n"
  )
  cat(
    "  *** The fixed-effects estimate below is not interpretable. Reported anyway,\n"
  )
  cat("  *** flagged `identified = false`, per the never-silently-drop rule.\n")
}

## Lead of neighbour exposure, for the anticipation test in section 4. Added
## here so every bootstrap replicate carries it.
est <- est %>%
  arrange(ISO_TER1, year) %>%
  group_by(ISO_TER1) %>%
  mutate(nbr_treated_lead = dplyr::lead(nbr_treated)) %>%
  ungroup()

## ============================================================================
## 3. Two-way fixed effects estimate.
## ============================================================================
cat("\n---- 3. Two-way fixed effects ----\n")

## Weights are pixel exposure: a territory-epoch with 12,000 mangrove cells
## carries more information about a loss proportion than one with 2.
fit_twfe <- function(dat, rhs = "nbr_treated", fe = "ISO_TER1") {
  f <- as.formula(sprintf(
    "loss_prop ~ %s + lag_loss_prop | %s + year",
    rhs,
    fe
  ))
  suppressMessages(fixest::feglm(
    f,
    data = dat,
    family = quasibinomial(),
    weights = dat$denom
  ))
}

## feglm drops territories whose outcome is constant (all-zero loss) as
## singletons, so the territories that actually identify the coefficient are
## those SURVIVING that drop AND having within-territory variation in neighbour
## status — typically a handful. Naming them is the single most informative
## diagnostic here.
identifying_territories <- function(fit, dat) {
  used <- dat[fixest::obs(fit), ]
  names(which(tapply(
    used$nbr_treated,
    used$ISO_TER1,
    function(z) length(unique(z)) > 1
  )))
}

m <- fit_twfe(est)
co <- unname(coef(m)["nbr_treated"])
cat(sprintf("  nbr_treated coefficient = %+.4f (log-odds)\n", co))

used <- est[fixest::obs(m), ]
id_ters <- identifying_territories(m, est)
switch_year <- vapply(
  id_ters,
  function(t) {
    min(used$year[used$ISO_TER1 == t & used$nbr_treated == 1])
  },
  numeric(1)
)

cat(sprintf(
  "  observations %d of %d | territories in fit %d of %d (all-zero-loss territories dropped)\n",
  nobs(m),
  nrow(est),
  n_distinct(used$ISO_TER1),
  n_distinct(est$ISO_TER1)
))
cat(sprintf(
  "  *** the coefficient is identified by %d territories: %s\n",
  length(id_ters),
  paste(id_ters, collapse = " ")
))
cat(sprintf(
  "  *** their neighbour-switch epochs: %s\n",
  paste(sprintf("%s=%d", id_ters, switch_year), collapse = " ")
))
n_late <- sum(switch_year == max(est$year))
late_heavy <- n_late >= 0.5 * length(id_ters)
if (late_heavy) {
  cat(sprintf(
    "  *** WARNING: %d of %d switch only in the final epoch (%d), so nbr_treated is\n      near-collinear with that epoch's fixed effect. Any common final-epoch shock\n      would be attributed to neighbours' policy. Treat the point estimate as fragile.\n",
    n_late,
    length(id_ters),
    max(est$year)
  ))
}

## Translate the log-odds coefficient into percentage points at the sample's own
## loss level — a log-odds coefficient is not a quantity anyone can judge.
## Sample-wide exposure-weighted loss rate. Not the nbr_treated == 0 rows alone:
## after the singleton drop those are few and unrepresentative, and a baseline
## taken from them makes the pp translation an order of magnitude too small.
base_p <- weighted.mean(est$loss_prop, est$denom, na.rm = TRUE)
pp_effect <- function(b, p0 = base_p) {
  o <- p0 / (1 - p0)
  100 * ((o * exp(b)) / (1 + o * exp(b)) - p0)
}
cat(sprintf(
  "  sample-wide exposure-weighted loss: %.3f%% per epoch (baseline for the pp scale)\n",
  100 * base_p
))
cat(sprintf(
  "  implied change when a neighbour becomes restricted: %+.4f pp\n",
  pp_effect(co)
))

## ============================================================================
## 4. Lead (anticipation) test.
##
## Loss cannot be displaced by a policy that has not happened yet, so a large
## lead coefficient means the parallel-trends assumption is failing.
## ============================================================================
cat("\n---- 4. Lead (anticipation) test ----\n")

lead_dat <- est[!is.na(est$nbr_treated_lead), ]
m_lead <- fit_twfe(lead_dat, "nbr_treated + nbr_treated_lead")
co_lead <- unname(coef(m_lead)["nbr_treated_lead"])
cat(sprintf(
  "  lead (neighbours' FUTURE adoption): %+.4f -> %+.4f pp\n",
  co_lead,
  pp_effect(co_lead)
))
cat(sprintf(
  "    with current-adoption coefficient in the same model: %+.4f\n",
  coef(m_lead)["nbr_treated"]
))

## ============================================================================
## 5. Territory cluster bootstrap.
##
## Resample territories with replacement and refit, per SPEC-AIM1.md §7.
## A territory drawn twice gets two distinct fixed-effect ids, so it is two
## independent clusters rather than one silently doubled one.
## ============================================================================
cat(sprintf(
  "\n---- 5. Territory cluster bootstrap (%d replicates) ----\n",
  n_boot
))

stat_names <- c("order1", "lead")

## One replicate on `dat`. `with_lead = FALSE` skips the lead model, for the
## sensitivity grid where only the headline coefficient is needed.
boot_one <- function(b, dat, with_lead = TRUE) {
  set.seed(seed + b)
  ters <- unique(dat$ISO_TER1)
  drawn <- sample(ters, length(ters), replace = TRUE)
  rep_dat <- do.call(
    rbind,
    lapply(seq_along(drawn), function(k) {
      x <- dat[dat$ISO_TER1 == drawn[k], ]
      x$cluster_id <- paste0(drawn[k], "_", k)
      x
    })
  )
  out <- setNames(rep(NA_real_, length(stat_names)), stat_names)
  try(
    {
      f1 <- fit_twfe(rep_dat, fe = "cluster_id")
      if ("nbr_treated" %in% names(coef(f1))) {
        out["order1"] <- coef(f1)["nbr_treated"]
      }
    },
    silent = TRUE
  )
  if (with_lead) {
    try(
      {
        ld <- rep_dat[!is.na(rep_dat$nbr_treated_lead), ]
        fl <- fit_twfe(ld, "nbr_treated + nbr_treated_lead", fe = "cluster_id")
        if ("nbr_treated_lead" %in% names(coef(fl))) {
          out["lead"] <- coef(fl)["nbr_treated_lead"]
        }
      },
      silent = TRUE
    )
  }
  ## Fixed-length, name-checked vector — never align draws by position.
  stopifnot(identical(names(out), stat_names))
  out
}

run_boot <- function(dat, with_lead = TRUE) {
  draws <- mclapply(
    seq_len(n_boot),
    boot_one,
    dat = dat,
    with_lead = with_lead,
    mc.cores = n_cores
  )
  bad <- vapply(
    draws,
    function(x) !is.numeric(x) || length(x) != length(stat_names),
    logical(1)
  )
  if (any(bad)) {
    cat(sprintf(
      "  %d replicates returned a malformed vector and were rejected\n",
      sum(bad)
    ))
    draws <- draws[!bad]
  }
  B <- do.call(rbind, draws)
  colnames(B) <- stat_names
  B
}

B <- run_boot(est)

n_used <- colSums(is.finite(B))
cat("  usable replicates per statistic:\n")
for (s in stat_names) {
  cat(sprintf("    %-8s %d / %d\n", s, n_used[[s]], n_boot))
}
if (any(n_used < 0.9 * n_boot)) {
  cat(
    "  NOTE: >10% of replicates failed for at least one statistic (see above).\n"
  )
}

## Percentile CI + bootstrap SE and p-value, per SPEC-AIM1.md §7.
boot_ci <- function(v, est_point) {
  v <- v[is.finite(v)]
  if (length(v) < 200) {
    return(list(
      estimate = unname(est_point),
      se = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      n_boot_used = length(v),
      note = "fewer than 200 usable replicates; interval not reported"
    ))
  }
  q <- unname(quantile(v, c(0.025, 0.975)))
  list(
    estimate = unname(est_point),
    se = sd(v),
    ci_low = q[1],
    ci_high = q[2],
    p_value = 2 * min(mean(v <= 0), mean(v >= 0)),
    n_boot_used = length(v),
    note = NULL
  )
}

res_o1 <- boot_ci(B[, "order1"], co)
res_lead <- boot_ci(B[, "lead"], co_lead)

cat(
  "\n  Bootstrap SE, percentile interval and p-value (log-odds scale, and in pp):\n"
)
show <- function(lab, r) {
  cat(sprintf(
    "    %-10s %+.4f (SE %.4f) [%+.4f, %+.4f] p=%.3g | %+.4f pp [%+.4f, %+.4f]\n",
    lab,
    r$estimate,
    r$se,
    r$ci_low,
    r$ci_high,
    r$p_value,
    pp_effect(r$estimate),
    pp_effect(r$ci_low),
    pp_effect(r$ci_high)
  ))
}
show("neighbour", res_o1)
show("lead", res_lead)

## ============================================================================
## 5b. Leave-one-territory-out.
##
## With the coefficient resting on a handful of territories, the question that
## matters is whether any single country carries it. This is reported whatever
## it shows.
## ============================================================================
cat("\n---- 5b. Leave-one-territory-out ----\n")
loo <- do.call(
  rbind,
  lapply(id_ters, function(t) {
    dd <- est[est$ISO_TER1 != t, ]
    fit <- try(fit_twfe(dd), silent = TRUE)
    if (inherits(fit, "try-error") || !"nbr_treated" %in% names(coef(fit))) {
      return(data.frame(
        dropped = t,
        estimate = NA_real_,
        estimate_pp = NA_real_,
        pct_change = NA_real_
      ))
    }
    b <- unname(coef(fit)["nbr_treated"])
    data.frame(
      dropped = t,
      estimate = b,
      estimate_pp = pp_effect(b),
      pct_change = 100 * (b - co) / abs(co)
    )
  })
)
loo <- rbind(
  data.frame(
    dropped = "(none)",
    estimate = co,
    estimate_pp = pp_effect(co),
    pct_change = 0
  ),
  loo
)
print(loo, row.names = FALSE, digits = 4)
max_swing <- max(abs(loo$pct_change[loo$dropped != "(none)"]), na.rm = TRUE)

## A percentage swing is meaningless when the point estimate is near zero: a
## coefficient of -0.0004 moving to +0.08 is a 20,000% "swing" but is a move
## from one null to another. Fragility is therefore judged on whether dropping a
## territory moves the estimate by a large fraction of the BOOTSTRAP SE — i.e.
## whether it moves the conclusion, not the ratio.
max_swing_abs <- max(
  abs(loo$estimate[loo$dropped != "(none)"] - co),
  na.rm = TRUE
)
swing_in_se <- if (is.finite(res_o1$se) && res_o1$se > 0) {
  max_swing_abs / res_o1$se
} else {
  NA_real_
}
cat(sprintf(
  "  largest single-territory swing: %.4f log-odds (%.0f%% of the point estimate, %.2f bootstrap SEs)\n",
  max_swing_abs,
  max_swing,
  swing_in_se
))
unstable <- is.finite(swing_in_se) && swing_in_se > 0.5
if (unstable) {
  cat(
    "  *** The estimate is NOT robust to dropping one country. Read the bootstrap\n"
  )
  cat("  *** interval, not the point estimate.\n")
}
write.csv(
  loo,
  file.path(dir_out, sprintf("leave_one_out_%s.csv", POLICY)),
  row.names = FALSE
)

## ============================================================================
## 6. Sensitivity to the mangrove-distance screen.
##
## The 500 km screen is a judgement call, so it is shown as a grid rather than
## defended. Each screen gets its own territory bootstrap (headline coefficient
## only); the 500 km row reproduces section 5 exactly.
## ============================================================================
cat("\n---- 6. Sensitivity: mangrove-distance screen ----\n")
sens <- do.call(
  rbind,
  lapply(mangrove_km_grid, function(km) {
    ee <- est_sample(build_panel(d, km))
    row <- data.frame(
      mangrove_km_max = km,
      n_obs = nrow(ee),
      n_ter = n_distinct(ee$ISO_TER1),
      n_varying = n_varying(ee),
      n_identifying = NA_integer_,
      estimate = NA_real_,
      se = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      estimate_pp = NA_real_,
      ci_low_pp = NA_real_,
      ci_high_pp = NA_real_
    )
    fit <- try(fit_twfe(ee), silent = TRUE)
    if (inherits(fit, "try-error") || !"nbr_treated" %in% names(coef(fit))) {
      return(row)
    }
    r <- boot_ci(
      run_boot(ee, with_lead = FALSE)[, "order1"],
      coef(fit)["nbr_treated"]
    )
    row$n_identifying <- length(identifying_territories(fit, ee))
    row$estimate <- r$estimate
    row$se <- r$se
    row$ci_low <- r$ci_low
    row$ci_high <- r$ci_high
    row$p_value <- r$p_value
    row$estimate_pp <- pp_effect(r$estimate)
    row$ci_low_pp <- pp_effect(r$ci_low)
    row$ci_high_pp <- pp_effect(r$ci_high)
    row
  })
)
print(sens, row.names = FALSE, digits = 4)

## ============================================================================
## 7. Interpretation and outputs.
## ============================================================================
cat("\n---- 7. Interpretation ----\n")

sig_o1 <- is.finite(res_o1$p_value) && res_o1$p_value < 0.05
sig_lead <- is.finite(res_lead$p_value) && res_lead$p_value < 0.05
## n_varies counts within-territory variation in the full sample; id_ters counts
## the territories that survive feglm's singleton drop AND vary. The latter is
## what actually identifies the coefficient, so it is what gates the verdict.
n_identifying <- length(id_ters)
identified <- n_identifying >= 5

direction <- if (res_o1$estimate > 0) {
  "LEAKAGE-CONSISTENT DIRECTION: unrestricted territories lose MORE mangrove when their neighbours become restricted."
} else {
  "OPPOSITE of leakage: unrestricted territories lose LESS mangrove when their neighbours become restricted (consistent with positive spillover, or with nothing)."
}

fragile <- unstable || late_heavy

## Plain-language statement of why the point estimate is fragile, for the
## verdict and caveats. Empty when neither condition applies.
fragility_reasons <- c(
  if (late_heavy) {
    sprintf(
      "%d of the %d identifying territories see their neighbours adopt only in the final epoch",
      n_late,
      n_identifying
    )
  },
  if (unstable) {
    sprintf(
      "dropping a single territory moves the estimate by %.2f bootstrap SEs",
      swing_in_se
    )
  }
)

verdict <- if (!identified) {
  paste(
    "NOT IDENTIFIED: only",
    n_identifying,
    "territories both survive the singleton drop and vary in neighbour treatment.",
    "No conclusion about leakage can be drawn."
  )
} else if (!sig_o1) {
  paste(
    "NO DETECTABLE LEAKAGE. The effect of neighbours' adoption on an",
    "unrestricted territory's loss is not distinguishable from zero",
    sprintf(
      "(%+.3f pp, 95%% CI %+.3f to %+.3f, bootstrap p = %.2f).",
      pp_effect(res_o1$estimate),
      pp_effect(res_o1$ci_low),
      pp_effect(res_o1$ci_high),
      res_o1$p_value
    ),
    "This does not prove leakage is absent — with",
    n_identifying,
    "identifying territories the design can only rule out large effects."
  )
} else if (sig_lead) {
  paste(
    "NOT CREDIBLE AS CAUSAL. The neighbour effect is distinguishable from zero,",
    "but so is the coefficient on neighbours' FUTURE adoption, which cannot",
    "cause present loss. Parallel trends fails; the estimate should not be read",
    "as displacement."
  )
} else {
  paste(
    "LEAKAGE DETECTED, and it survives the anticipation test:",
    direction,
    sprintf(
      "%+.3f pp (95%% CI %+.3f to %+.3f, bootstrap p = %.2f).",
      pp_effect(res_o1$estimate),
      pp_effect(res_o1$ci_low),
      pp_effect(res_o1$ci_high),
      res_o1$p_value
    ),
    "The coefficient on neighbours' future adoption is null, which is what",
    "a displacement process should look like.",
    if (fragile) {
      paste0(
        "HOWEVER the estimate is fragile: it rests on ",
        n_identifying,
        " territories and ",
        paste(fragility_reasons, collapse = "; "),
        ". Report the interval, not the point estimate."
      )
    } else {
      ""
    }
  )
}

## The 500 km screen is a judgement call, so a verdict that flips under another
## screen is stated as screen-dependent rather than left in the table.
sens_sig <- is.finite(sens$p_value) & sens$p_value < 0.05
screen_dependent <- identified && any(sens_sig != sig_o1, na.rm = TRUE)
if (screen_dependent) {
  verdict <- paste(
    verdict,
    "SCREEN-DEPENDENT: the bootstrap p-value is",
    paste(
      sprintf(
        "%.3f at %g km",
        sens$p_value,
        sens$mangrove_km_max
      ),
      collapse = ", "
    ),
    "- the conclusion depends on the mangrove-distance screen."
  )
}

cat("  ", direction, "\n\n")
cat("  VERDICT:", verdict, "\n")

bias_note <- if (identified && sig_o1 && res_o1$estimate > 0) {
  paste(
    "SUTVA IS VIOLATED. Because comparison territories are themselves affected,",
    "the headline ATT estimates in analysis/att_* are biased AWAY FROM ZERO:",
    "they compare treated territories against controls whose loss was inflated",
    "by displacement, so the policy looks MORE protective than it is."
  )
} else {
  paste(
    "No evidence here that SUTVA is violated for the headline ATT estimates.",
    "That is reassuring but not conclusive: the test has limited power with",
    n_identifying,
    "identifying territories, and it only examines displacement to",
    "immediate EEZ neighbours."
  )
}
cat("\n  FOR THE HEADLINE ATT:", bias_note, "\n")

## ---- Outputs ---------------------------------------------------------------
cat("\n---- Writing outputs ----\n")

write.csv(
  est %>%
    select(
      ISO_TER1,
      year,
      loss_prop,
      npixels_loss,
      denom,
      lag_loss_prop,
      nbr_n,
      nbr_n_treated,
      nbr_treated,
      nbr_share_treated,
      nbr_treated_lead
    ),
  file.path(dir_out, sprintf("panel_%s.csv", POLICY)),
  row.names = FALSE
)
write.csv(
  sens,
  file.path(dir_out, sprintf("sensitivity_%s.csv", POLICY)),
  row.names = FALSE
)
write.csv(
  B,
  file.path(dir_out, sprintf("bootstrap_draws_%s.csv", POLICY)),
  row.names = FALSE
)

as_out <- function(r) {
  list(
    estimate_logodds = r$estimate,
    se = r$se,
    ci_low = r$ci_low,
    ci_high = r$ci_high,
    p_value = r$p_value,
    estimate_pp = pp_effect(r$estimate),
    ci_low_pp = pp_effect(r$ci_low),
    ci_high_pp = pp_effect(r$ci_high),
    n_boot_used = r$n_boot_used,
    note = r$note
  )
}

result <- list(
  workflow = "leakage_adjacency",
  approach = paste(
    "Two-way fixed effects on NEVER-TREATED territories only. The exposure is whether any",
    "EEZ-adjacent territory holds the policy in that epoch; adjacency is built from the",
    "Marine Regions EEZ+land union polygons (analysis/eez_adjacency/) and screened so that",
    "neighbours' nearest mangroves are within",
    mangrove_km_max,
    "km. Territory fixed effects absorb all",
    "time-invariant territory characteristics including the spatial clustering of policy",
    "adoption; epoch fixed effects absorb global shocks. Identification comes only from the",
    "TIMING of neighbours' adoption within a territory's own loss trajectory."
  ),
  policy = list(variable = POLICY, label = unname(POLICY_LABELS[[POLICY]])),
  unit_of_analysis = "territory-epoch (never-treated territories only)",
  estimand = paste(
    "Effect of a neighbour holding the policy on an unrestricted territory's own loss",
    "proportion, under parallel trends conditional on territory and epoch fixed effects"
  ),
  outcome_scale = "loss proportion per 5-yr epoch; coefficients on the quasibinomial log-odds scale, also reported in percentage points at the sample baseline",
  sign_convention = "POSITIVE = leakage-consistent (MORE loss in unrestricted territories when neighbours restrict)",
  identification = list(
    n_never_treated = length(never),
    n_in_estimation = n_distinct(est$ISO_TER1),
    n_territories_in_fit = n_distinct(used$ISO_TER1),
    n_identifying_territories = n_identifying,
    n_varying_before_singleton_drop = n_varies,
    identifying_territories = id_ters,
    switch_epoch = as.list(switch_year),
    n_switching_in_final_epoch = n_late,
    identified = identified,
    fragile = fragile,
    screen_dependent = screen_dependent,
    max_leave_one_out_swing_pct = max_swing,
    max_leave_one_out_swing_logodds = max_swing_abs,
    max_leave_one_out_swing_in_bootstrap_se = swing_in_se,
    unstable_to_dropping_one_territory = unstable,
    note = paste(
      "Only territories whose neighbour-treatment status CHANGES contribute to a",
      "fixed-effects estimate, and feglm drops all-zero-loss territories as singletons.",
      "After both, the coefficient is identified by",
      n_identifying,
      "territories:",
      paste0(paste(id_ters, collapse = ", "), "."),
      n_late,
      "of them switch only in the final epoch, where the exposure is near-collinear",
      "with that epoch's fixed effect. Dropping a single territory moves the point estimate",
      sprintf("by up to %.2f bootstrap SEs.", swing_in_se)
    )
  ),
  leave_one_out = loo,
  inference = list(
    method = "territory cluster bootstrap: bootstrap SE, percentile CI, bootstrap p-value",
    n_boot_requested = n_boot,
    ci_level = 0.95,
    cluster_unit = "ISO_TER1",
    n_clusters = n_distinct(est$ISO_TER1)
  ),
  baseline_loss_pp = 100 * base_p,
  main_effect = as_out(res_o1),
  lead_test = c(
    as_out(res_lead),
    list(
      rationale = "Neighbours' FUTURE adoption, controlling for current. Loss cannot be displaced by a policy that has not yet happened, so a non-null lead means parallel trends fails."
    )
  ),
  sensitivity_mangrove_screen = sens,
  effect_interpretation = direction,
  verdict = verdict,
  implication_for_headline_att = bias_note,
  caveats = paste(
    "(1) Parallel trends conditional on the fixed effects is an ASSUMPTION; the lead test",
    "probes it but cannot verify it.",
    "(2) Power is limited —",
    n_identifying,
    "territories identify the coefficient — so a null",
    "rules out only large displacement effects.",
    "(3) Adjacency is EEZ-based. It captures displacement across a shared maritime or land",
    "boundary; it cannot capture displacement through trade to a distant country, which is a",
    "plausible route for timber and charcoal and would not appear here at all.",
    "(4) The binary `nbr_treated` treats one restricted neighbour the same as five; the panel",
    "CSV carries `nbr_share_treated` and `nbr_n_treated` for a dose-response extension.",
    "(5) TWFE with a staggered binary exposure can be biased under strongly heterogeneous",
    "effects. With this few switchers a Callaway-Sant'Anna style estimator is not feasible,",
    "so the fixed-effects estimate is reported as-is with this limitation stated.",
    if (fragile) {
      paste0(
        "(6) THE POINT ESTIMATE IS FRAGILE: ",
        paste(fragility_reasons, collapse = "; "),
        ". Quote the bootstrap interval, never the point estimate alone."
      )
    } else {
      ""
    }
  ),
  robustness_notes = paste(
    "The mangrove-distance screen is reported across Inf/1000/500/250 km, each with its own",
    "territory bootstrap, rather than fixed silently. The lead test and leave-one-out are",
    "reported whatever they show."
  )
)

json_out <- file.path(
  sprintf("results/leakage_adjacency_%s.json", POLICY)
)
dir.create(dirname(json_out), showWarnings = FALSE, recursive = TRUE)
write_json(
  result,
  json_out,
  auto_unbox = TRUE,
  pretty = TRUE,
  digits = 8,
  na = "null"
)
invisible(fromJSON(json_out)) # re-parse as a sanity check

cat("  ", json_out, "\n")
cat("  ", file.path(dir_out, sprintf("panel_%s.csv", POLICY)), "\n")
cat("  ", file.path(dir_out, sprintf("sensitivity_%s.csv", POLICY)), "\n")
cat("  ", file.path(dir_out, sprintf("bootstrap_draws_%s.csv", POLICY)), "\n")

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
