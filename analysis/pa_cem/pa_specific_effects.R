## ============================================================================
## PA-SPECIFIC EFFECT SIZES — one causal effect per protected area, for the
## 2011 epoch, to be correlated against METT management-effectiveness scores.
##
## COMPANION to analysis.R. analysis.R estimates the POOLED
## PA effect (and its policy moderation) with a territory cluster bootstrap.
## This script asks a different question: does the effect of protection VARY
## BETWEEN INDIVIDUAL PAs, and does that variation track how well each PA is
## managed?
##
## ---------------------------------------------------------------------------
## WHY A RANDOM SLOPE AND NOT A PER-PA g-COMPUTATION.
## The cheap way to get a per-PA number is to fit analysis.R's pooled model and
## then call avg_comparisons(by = PA_ID). That decomposes the pooled ATT, but
## the resulting spread between PAs comes ONLY from differences in covariate
## composition — the model has a single PA coefficient, so two PAs with
## identical covariates get identical effects BY CONSTRUCTION. Correlating that
## against METT would be correlating METT against covariates, not against
## management.
##
## Instead we fit a PA-level RANDOM SLOPE on PA:
##     ... + (0 + PA | PA_ID_re)
## where PA_ID_re is the WDPA id for protected cells and a single "control"
## level for every unprotected cell. Because the term is (0 + PA | ...), the
## random effect multiplies PA, so it is zero for every control cell and acts
## only on the treated arm (no random intercept is fitted);
## so each protected area gets its own deviation from the average protection
## effect, estimated from ITS OWN grid cells versus its OWN matched controls.
## That deviation is what can plausibly reflect management. The BLUPs are
## shrunk toward the mean in proportion to how little data each PA has, which
## is the behaviour we want when the median PA contributes 3 grid cells: a
## one-cell PA with an extreme raw difference is pulled back toward the average
## rather than entering the correlation as a spurious outlier.
##
## ---------------------------------------------------------------------------
## NO BOOTSTRAP HERE — DELIBERATE.
## analysis.R bootstraps because its headline number carries the paper's
## inference. This script's output is an INPUT to a downstream correlation, and
## the territory cluster bootstrap is actively ill-suited to it: each replicate
## drops whole territories, so any given PA is absent from a large share of
## draws and its per-PA interval would be built on a ragged, unequal number of
## replicates. Conditional SEs from the fitted random effects are reported
## instead, and are sufficient for weighting or filtering a correlation.
##
## ---------------------------------------------------------------------------
## 2011 EPOCH ONLY.
## The METT scores this feeds are a single snapshot nearest 2011, so the effect
## is estimated on the 2011 epoch alone rather than pooled over 2001-2016. That
## keeps the effect and the management score contemporaneous. It also means the
## matching, the outcome model and the random effect all use one epoch's data —
## the year fixed effect in analysis.R's pooled model is therefore absent here.
## ============================================================================

set.seed(20260810)

## ---- paths ----
dir_out <- "analysis/pa_cem"
dat_path <- "data/dat3.csv"

ver_tag <- "-v1"
out_file <- function(stem, ext) {
  file.path(dir_out, paste0(stem, ver_tag, ".", ext))
}

log_con <- file(out_file("log_pa_specific", "txt"), open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
cat("PA-specific effect sizes (2011 epoch) — started", as.character(t0), "\n\n")

suppressPackageStartupMessages({
  library(dplyr)
  library(MatchIt)
  library(glmmTMB)
})

## The epoch the PA-specific effects are estimated for. Single value by design;
## see the header. Changing it changes which METT snapshot it should be joined
## to, so it is not a free parameter.
target_epoch <- 2011

## ============================================================================
## 1. Data preparation — IDENTICAL to analysis.R sections 1 and the CEM helper.
##
## The lag construction, filters, factor coding and matching below are copied
## rather than sourced: analysis.R runs a 100-minute bootstrap on load, so
## source()ing it to reuse two functions is not viable. The consequence is that
## these blocks MUST be kept in step with analysis.R. If the covariate spec,
## the lag scale or the CEM settings change there, change them here too — the
## whole point of this script is that its matched 2011 sample is the same
## sample analysis.R uses.
## ============================================================================
place_covars <- c(
  "log10_citydist",
  "log10Area_1996_km2",
  "Class.x",
  "prior_loss_cat"
)
loss_covars <- c(
  "log10_citydist",
  "log10Area_1996_km2",
  "Class.x",
  "GDPPC_PPP_CI",
  "Relative_extent",
  "clumpy"
)
lag_covar <- "lag_loss_prop_poly"
cem_bins <- 3L
cem_factor_covars <- c("Class.x", "prior_loss_cat")
cem_cutpoints <- setNames(
  as.list(rep(cem_bins, length(setdiff(place_covars, cem_factor_covars)))),
  setdiff(place_covars, cem_factor_covars)
)

cat("---- Loading and preparing data ----\n")
d <- read.csv(dat_path, stringsAsFactors = FALSE)
d$loss_prop <- d$npixels_loss / (d$npixels_loss + d$npixels_stable)

## Polygon-scale lagged loss (pixel-pooled, not mean-of-ratios). See analysis.R
## section 1 for why the lag is measured at Type_MRG_PA and not at the grid.
## NOTE: the lag must be built from the FULL year series, before the epoch
## filter, or 2011's lag (which comes from 2006) would not exist.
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

qs <- median(d$lag_loss_prop_poly[d$lag_loss_prop_poly > 0], na.rm = TRUE)
d$prior_loss_cat <- ifelse(
  d$lag_loss_prop_poly > 0,
  if_else(d$lag_loss_prop_poly <= qs, "low", "high"),
  "none"
)

## ---------------------------------------------------------------------------
## PA identity. Type_MRG_PA is "<Class>_<MRGid>_<TerritoryId>_<WDPAid>", and the
## WDPA field is literally "NA" for unprotected polygons. The WDPA id is the
## FOURTH underscore-delimited field, and it is the join key to METT (which is
## keyed on WDPA_ID).
##
## PARSE POSITIONALLY, NOT "AFTER THE LAST UNDERSCORE". 8,875 rows carry a FIFTH
## field: a WDPA sub-parcel letter (A-E), the WDPA_PID convention for a
## protected area recorded as several polygons — e.g.
## "Delta_8742_8323_555548204_D" is parcel D of WDPA id 555548204. A greedy
## sub("^.*_", "") returns "D" for those, which would collapse 32 distinct
## PAs into 5 chimeric groups named A-E (one of them the largest group in the
## analysis, at 547 grid cells against a median of 3) and, because as.integer("D")
## is NA, exclude every one of them from the METT join while the diagnostic
## below reported them as having no grid cells at all. Field 4 is the id.
##
## Sub-parcels are grouped TOGETHER under their shared WDPA_ID: that is the unit
## METT scores and the unit the random effect should therefore represent. The
## full WDPA_PID is retained alongside as a diagnostic only.
##
## Verified in the data before relying on it: the check below asserts the arity
## is 4 or 5, that field 4 is "NA" for every PA == 0 row, and that it is a bare
## integer for every PA == 1 row. The last of those is what a greedy parse would
## have failed, and is re-run rather than trusted because a change to how
## Type_MRG_PA is built upstream would otherwise silently produce PA ids that
## are really territory ids or parcel letters.
## ---------------------------------------------------------------------------
mrg_parts <- strsplit(d$Type_MRG_PA, "_", fixed = TRUE)
mrg_nfield <- lengths(mrg_parts)
if (!all(mrg_nfield %in% c(4L, 5L))) {
  stop(sprintf(
    paste0(
      "Type_MRG_PA has unexpected structure: %d rows do not have 4 or 5 ",
      "underscore-delimited fields (field counts seen: %s). The WDPA id is ",
      "read from field 4, so this parse cannot be trusted — fix it before ",
      "using this output."
    ),
    sum(!mrg_nfield %in% c(4L, 5L)),
    paste(sort(unique(mrg_nfield)), collapse = ", ")
  ))
}
d$PA_ID <- vapply(mrg_parts, `[`, character(1), 4L)
## Sub-parcel id, kept for diagnostics: "<WDPAid>_<letter>" where the polygon is
## one parcel of a multi-part PA, otherwise identical to PA_ID.
d$WDPA_PID <- ifelse(
  mrg_nfield == 5L,
  paste0(
    d$PA_ID,
    "_",
    vapply(mrg_parts, function(x) x[[length(x)]], character(1))
  ),
  d$PA_ID
)

bad_treated <- sum(d$PA == 1 & d$PA_ID == "NA")
bad_control <- sum(d$PA == 0 & d$PA_ID != "NA")
if (bad_treated > 0 || bad_control > 0) {
  stop(sprintf(
    paste0(
      "Type_MRG_PA no longer encodes the WDPA id in field 4: ",
      "%d protected rows parse to 'NA' and %d unprotected rows parse to a ",
      "real id. The PA_ID join key to METT cannot be trusted — fix the parse ",
      "before using this output."
    ),
    bad_treated,
    bad_control
  ))
}

## The check the greedy parse failed: every treated PA_ID must be a bare
## integer. A parcel letter, a territory id with stray characters, or anything
## else non-numeric means field 4 is not the WDPA id.
nonint <- unique(d$PA_ID[d$PA == 1 & !grepl("^[0-9]+$", d$PA_ID)])
if (length(nonint) > 0) {
  stop(sprintf(
    paste0(
      "%d distinct treated PA_IDs are not bare integers (e.g. %s). Field 4 of ",
      "Type_MRG_PA is not the WDPA id for those rows, so they cannot be joined ",
      "to METT and would form spurious random-effect groups. Fix the parse ",
      "before using this output."
    ),
    length(nonint),
    paste(utils::head(nonint, 5), collapse = ", ")
  ))
}

n_parcelled <- sum(mrg_nfield == 5L)
cat(sprintf(
  "PA id parse checked: %d protected rows all carry an integer WDPA id, %d unprotected rows all carry none.\n",
  sum(d$PA == 1),
  sum(d$PA == 0)
))
cat(sprintf(
  "Multi-parcel polygons: %d rows across %d WDPA ids, grouped under their shared WDPA_ID.\n",
  n_parcelled,
  length(unique(d$PA_ID[mrg_nfield == 5L]))
))

n_raw <- nrow(d)
d <- d %>%
  filter(
    year == target_epoch,
    (npixels_loss + npixels_stable) > 0,
    !is.na(lag_loss_prop_poly)
  ) %>%
  filter(if_all(
    all_of(c(
      place_covars,
      loss_covars,
      "cutting_restrict2",
      "cutting_medium_high"
    )),
    ~ !is.na(.)
  ))

d$Class.x <- factor(d$Class.x)
d$ISO_TER1 <- factor(d$ISO_TER1)
d$PA <- as.integer(d$PA)
d$cluster_id <- factor(as.character(d$ISO_TER1))

cat(sprintf(
  "Rows kept (grid cells, %d epoch): %d of %d raw rows | territories: %d | distinct PAs: %d\n",
  target_epoch,
  nrow(d),
  n_raw,
  nlevels(droplevels(d$ISO_TER1)),
  length(unique(d$PA_ID[d$PA == 1]))
))

## ============================================================================
## 2. Within-territory CEM — same design as analysis.R.
## Treated cells are only ever compared with untreated cells in the same
## territory x Class.x x prior-loss cell, with the two continuous placement
## covariates coarsened into 3 bins.
## ============================================================================
cat("\n---- Within-territory CEM ----\n")

## Territories with only one arm contribute nothing to a within-territory
## comparison and would otherwise break matchit.
arms <- d %>%
  group_by(cluster_id) %>%
  summarise(has_both = any(PA == 1) & any(PA == 0), .groups = "drop")
d <- droplevels(d[d$cluster_id %in% arms$cluster_id[arms$has_both], ])

f_cem <- as.formula(paste(
  "PA ~ cluster_id +",
  paste(place_covars, collapse = " + ")
))
m_cem <- matchit(
  f_cem,
  data = d,
  method = "cem",
  estimand = "ATT",
  cutpoints = cem_cutpoints
)
md <- match.data(m_cem)

cat(sprintf(
  "Matched: %d treated of %d, %d control of %d, across %d territories\n",
  sum(md$PA == 1),
  sum(d$PA == 1),
  sum(md$PA == 0),
  sum(d$PA == 0),
  nlevels(droplevels(md$ISO_TER1))
))
cat(sprintf(
  "Distinct PAs surviving matching: %d of %d\n",
  length(unique(md$PA_ID[md$PA == 1])),
  length(unique(d$PA_ID[d$PA == 1]))
))

## ============================================================================
## 3. Outcome model with a PA-specific random slope.
##
## THE RANDOM TERM IS (0 + PA | PA_ID_re)
##
## This gives PA (0/1) by PA_ID interactions. This allows each PA to have its own deviation from the pooled PA effect, and the
## for the random effect to effectively ignore the control group (PA == 0)
##
## Family is betabinomial rather than the quasibinomial analysis.R uses:
## glmmTMB has no quasi families, and the overdispersion those cbind() counts
## carry has to go somewhere. Betabinomial models it explicitly with a
## dispersion parameter, which is the closer analogue and gives honest random
## effect variances. The CEM weights enter as prior weights exactly as in
## analysis.R.
## No PA x covariate interactions, because:
##   * BIC was lower without the interactions;
##   * small per-PA sample sizes make convergence difficult;
##   * the PA-level random slope already captures between-PA (incl. policy)
##     variation in the effect.
## ============================================================================
cat("\n---- Fitting PA random-slope model ----\n")

md$PA_ID_re <- factor(ifelse(md$PA == 1, md$PA_ID, "control"))

rhs <- paste(
  c(
    "PA",
    loss_covars,
    lag_covar,
    "(0 + PA | PA_ID_re)"
  ),
  collapse = " + "
)

f_out <- as.formula(paste("cbind(npixels_loss, npixels_stable) ~", rhs))
cat("Model:", deparse1(f_out), "\n")

## The weights are attached as a COLUMN OF md rather than passed as an external
## vector (`weights = md$weights`). Both fit identically, but the external form
## stores a literal length-nrow(md) vector in the call, and predict() re-evaluates
## that call against newdata — which has fewer rows — and dies with
## "variable lengths differ". Referring to the column by name lets predict()
## pick the weights up from newdata instead.
md$cem_w <- md$weights

fit <- glmmTMB(
  f_out,
  data = md,
  family = betabinomial(),
  weights = cem_w
)

conv_ok <- fit$fit$convergence == 0
cat(sprintf(
  "Converged: %s | betabinomial dispersion: %.3f\n",
  conv_ok,
  sigma(fit)
))
if (!conv_ok) {
  cat(
    "WARNING: model did not converge cleanly; treat the BLUPs with caution.\n"
  )
}

## Between-PA SD of the protection effect, on the log-odds scale. This is the
## quantity that has to be non-trivial for a correlation with METT to be worth
## running at all: if it is ~0, the data say every PA has the same effect and
## there is nothing for management scores to explain.
vc <- VarCorr(fit)$cond$PA_ID_re
sd_pa <- sqrt(as.numeric(vc[1, 1]))
cat(sprintf(
  "Between-PA SD of the protection effect (log-odds): %.4f\n",
  sd_pa
))
if (sd_pa < 1e-4) {
  cat(
    "WARNING: between-PA variance is essentially zero. The model finds no\n",
    "  detectable heterogeneity between protected areas, so every PA-specific\n",
    "  effect below is the pooled effect. A correlation against METT would be\n",
    "  uninformative — check this before interpreting the output.\n",
    sep = ""
  )
}

## ============================================================================
## 4. Extract per-PA effects.
##
## THREE SCALES, because the correlation may want any of them:
##   effect_logodds  fixed PA coefficient + this PA's BLUP. The effect of
##                   protection for this PA on the log-odds scale. This is the
##                   model's native scale and the one to correlate on — it is
##                   the only one that is symmetric and not bounded by the PA's
##                   own baseline loss rate.
##   effect_or       exp() of the above. A PA's odds ratio of loss, protected
##                   versus not. Below 1 = protection reduces loss.
##   effect_pp       the same effect expressed in percentage points, evaluated
##                   at THIS PA's own observed covariates: the difference
##                   between predicted loss with PA = 1 and PA = 0 averaged
##                   over the PA's own matched treated cells. Directly
##                   comparable with analysis.R's headline pp numbers, but note
##                   it mixes the PA's effect with its baseline loss level, so
##                   a PA in a low-loss setting shows a small pp effect even
##                   with a strong relative effect. Correlate on log-odds,
##                   report in pp.
##
## blup_se is the CONDITIONAL SE of the random deviation. It is the shrinkage
## diagnostic: a PA with few cells has a large blup_se and a BLUP pulled toward
## zero. Use it to weight or filter the correlation.
## ============================================================================
cat("\n---- Extracting per-PA effects ----\n")

fe_pa <- fixef(fit)$cond[["PA"]]
re <- ranef(fit)$cond$PA_ID_re
re_se <- as.data.frame(ranef(fit, condVar = TRUE))
re_se <- re_se[re_se$grpvar == "PA_ID_re" & re_se$term == "PA", ]

pa_re <- data.frame(
  PA_ID = rownames(re),
  blup = re[["PA"]],
  stringsAsFactors = FALSE
)
pa_re$blup_se <- re_se$condsd[match(pa_re$PA_ID, as.character(re_se$grp))]
pa_re <- pa_re[pa_re$PA_ID != "control", ]

pa_re$effect_logodds <- fe_pa + pa_re$blup
pa_re$effect_or <- exp(pa_re$effect_logodds)
## SE of the PA's total effect. The fixed-effect SE and the conditional SD are
## treated as independent, which is the standard approximation for a BLUP-based
## interval and is adequate here given the conditional SD dominates for all but
## the largest PAs.
se_fe <- sqrt(vcov(fit)$cond["PA", "PA"])
pa_re$effect_logodds_se <- sqrt(se_fe^2 + pa_re$blup_se^2)
pa_re$effect_logodds_lo <- pa_re$effect_logodds - 1.96 * pa_re$effect_logodds_se
pa_re$effect_logodds_hi <- pa_re$effect_logodds + 1.96 * pa_re$effect_logodds_se

## ---- percentage-point effect, per PA, at that PA's own covariates ----------
## Counterfactual contrast: predict each treated cell twice, once as protected
## and once not, holding everything else (including its own random draw) fixed,
## then average within PA weighting by CEM weight. allow.new.levels is not
## needed — every level here is one the model was fitted on.
trt <- md[md$PA == 1, ]
nd1 <- trt
nd1$PA <- 1L
nd0 <- trt
nd0$PA <- 0L
p1 <- predict(fit, newdata = nd1, type = "response")
p0 <- predict(fit, newdata = nd0, type = "response")

pp_tab <- data.frame(
  PA_ID = trt$PA_ID,
  d_pp = 100 * (p1 - p0),
  w = trt$weights,
  stringsAsFactors = FALSE
) %>%
  group_by(PA_ID) %>%
  summarise(effect_pp = weighted.mean(d_pp, w), .groups = "drop")

## ============================================================================
## 5. Sample-size and context columns.
##
## All matched PAs are written, with the n columns needed to filter AFTER the
## METT coverage is known — a threshold applied now could not be revisited
## without a rerun. n_grid_cells is the honest measure of how much this PA's
## own estimate rests on; anything at 1-2 cells is essentially the pooled
## effect wearing a PA label, and blup_se will say so.
##
## The context columns (territory, policy flags) are carried so the downstream
## correlation can condition on them without a second join back to dat3.
## ============================================================================
pa_n <- trt %>%
  group_by(PA_ID) %>%
  summarise(
    n_grid_cells = n(),
    n_polygons = n_distinct(Type_MRG_PA),
    ## >1 means this PA is recorded in WDPA as several lettered sub-parcels,
    ## pooled here under their shared WDPA_ID.
    n_parcels = n_distinct(WDPA_PID),
    n_pixels = sum(npixels_loss + npixels_stable),
    n_pixels_loss = sum(npixels_loss),
    sum_cem_weight = sum(weights),
    obs_loss_prop = sum(npixels_loss) / sum(npixels_loss + npixels_stable),
    ## Territory and policy are constant within a PA for all but the 28 PAs
    ## that straddle a territory border; for those, take the modal value and
    ## flag it rather than silently picking the first.
    n_territories = n_distinct(ISO_TER1),
    ISO_TER1 = names(sort(table(as.character(ISO_TER1)), decreasing = TRUE))[1],
    Class = names(sort(table(as.character(Class.x)), decreasing = TRUE))[1],
    cutting_restrict2 = names(sort(
      table(as.character(cutting_restrict2)),
      decreasing = TRUE
    ))[1],
    cutting_medium_high = names(sort(
      table(as.character(cutting_medium_high)),
      decreasing = TRUE
    ))[1],
    national_policy = names(sort(
      table(as.character(national_policy)),
      decreasing = TRUE
    ))[1],
    coord2 = names(sort(table(as.character(coord2)), decreasing = TRUE))[1],
    .groups = "drop"
  ) %>%
  mutate(spans_territories = n_territories > 1)

pa_out <- pa_re %>%
  left_join(pp_tab, by = "PA_ID") %>%
  left_join(pa_n, by = "PA_ID") %>%
  mutate(
    epoch = target_epoch,
    ## WDPA_ID as an integer alongside the character key, because METT files
    ## key on a numeric WDPA_ID and a character/numeric mismatch is the most
    ## likely way this join silently returns zero rows.
    WDPA_ID = suppressWarnings(as.integer(PA_ID))
  ) %>%
  select(
    PA_ID,
    WDPA_ID,
    epoch,
    effect_logodds,
    effect_logodds_se,
    effect_logodds_lo,
    effect_logodds_hi,
    effect_or,
    effect_pp,
    blup,
    blup_se,
    n_grid_cells,
    n_polygons,
    n_parcels,
    n_pixels,
    n_pixels_loss,
    obs_loss_prop,
    sum_cem_weight,
    ISO_TER1,
    Class,
    n_territories,
    spans_territories,
    cutting_restrict2,
    cutting_medium_high,
    national_policy,
    coord2
  ) %>%
  arrange(effect_logodds)

if (any(is.na(pa_out$WDPA_ID))) {
  cat(sprintf(
    "NOTE: %d PA_IDs are not integer-valued and have WDPA_ID = NA. Join on PA_ID for those.\n",
    sum(is.na(pa_out$WDPA_ID))
  ))
}

write.csv(pa_out, out_file("pa_specific_effects", "csv"), row.names = FALSE)
cat("\nWrote", out_file("pa_specific_effects", "csv"), "\n")

## ============================================================================
## 5b. Join the METT management-effectiveness clusters.
##
## Written as a SECOND file rather than extra columns on the first: the full
## table is the reusable artefact (any future management dataset joins to it),
## while this one is specifically the analysis-ready subset for the METT
## question. `cluster_name` — the Low/Medium/High management-effectiveness
## cluster — is the covariate of interest.
##
## Only the LATEST assessment per PA is used. Every row in the current file is
## already flagged latest, but the filter is explicit so that adding historical
## assessments upstream cannot silently duplicate PAs and double-count them in
## the correlation.
## ============================================================================
mett_path <- "data/2024-10-09_METTs-clusters.csv"

if (file.exists(mett_path)) {
  cat("\n---- Joining METT clusters ----\n")
  mett <- read.csv(mett_path, stringsAsFactors = FALSE)

  ## METT's own PA_ID is a country-name code (e.g. "BHS_LITT"), NOT the WDPA id
  ## this script's PA_ID holds. Renaming it on the way in stops the two from
  ## colliding in the join and producing PA_ID.x / PA_ID.y.
  mett <- mett %>%
    filter(latest %in% TRUE) %>%
    rename(mett_pa_code = PA_ID) %>%
    select(
      WDPA_ID,
      cluster,
      cluster_name,
      mett_total_score = Total_Score,
      mett_pa_code,
      PA_Name,
      PA_Designation,
      IUCN_Category,
      Country,
      ISO3,
      Year_Assessment,
      mangrove_2016_area_ha
    )

  dup <- sum(duplicated(mett$WDPA_ID))
  if (dup > 0) {
    stop(sprintf(
      paste0(
        "%d duplicate WDPA_IDs in the METT file after filtering to the latest ",
        "assessment. An inner_join would multiply those PAs' effect estimates ",
        "into several rows and over-weight them in the correlation. Resolve ",
        "which assessment to keep before proceeding."
      ),
      dup
    ))
  }

  mett_joined <- inner_join(mett, pa_out, by = "WDPA_ID") %>%
    mutate(
      cluster_name = factor(cluster_name, levels = c("Low", "Medium", "High"))
    ) %>%
    arrange(cluster_name, effect_logodds)

  write.csv(
    mett_joined,
    out_file("pa_effects_with_mett", "csv"),
    row.names = FALSE
  )
  cat("Wrote", out_file("pa_effects_with_mett", "csv"), "\n")

  cat(sprintf(
    "METT PAs: %d | matched to an effect estimate: %d | unmatched: %d\n",
    nrow(mett),
    nrow(mett_joined),
    nrow(mett) - nrow(mett_joined)
  ))

  ## Name the dropped PAs and say WHERE they were lost. A METT PA can fail to
  ## get an effect for two quite different reasons, and the distinction matters
  ## for whether the shortfall is a coverage problem or a design one:
  ##   not in dat3   — the PA has no mangrove grid cells in this dataset at all.
  ##   dropped by CEM — it has cells, but no comparable unprotected cell in the
  ##                    same territory x Class x prior-loss stratum, so the
  ##                    within-territory design cannot identify its effect.
  ## The second kind is a non-random loss: PAs in territories that are almost
  ## entirely protected drop out preferentially, so the surviving sample is
  ## mildly biased toward territories with substantial unprotected mangrove.
  lost <- mett[!mett$WDPA_ID %in% mett_joined$WDPA_ID, ]
  if (nrow(lost) > 0) {
    lost$reason <- ifelse(
      lost$WDPA_ID %in% suppressWarnings(as.integer(d$PA_ID)),
      "dropped by CEM (no comparable control in its stratum)",
      "no mangrove grid cells in dat3"
    )
    cat("Unmatched METT PAs:\n")
    for (i in seq_len(nrow(lost))) {
      cat(sprintf(
        "  %-10s %-32s %-8s %s\n",
        lost$WDPA_ID[i],
        substr(lost$PA_Name[i], 1, 32),
        lost$cluster_name[i],
        lost$reason[i]
      ))
    }
  }
  cat(
    "\nEffect by METT cluster (log-odds; negative = protection reduces loss):\n"
  )
  print(as.data.frame(
    mett_joined %>%
      group_by(cluster_name) %>%
      summarise(
        n_pa = n(),
        median_grid_cells = median(n_grid_cells),
        mean_logodds = mean(effect_logodds),
        median_logodds = median(effect_logodds),
        median_or = exp(median(effect_logodds)),
        mean_pp = mean(effect_pp),
        .groups = "drop"
      )
  ))

  ## Headline correlation, reported here so the sign and rough magnitude are
  ## visible in the log without a separate script. Spearman because
  ## cluster_name is ordinal and the effect distribution is heavy-tailed.
  ## THIS IS DESCRIPTIVE — it ignores territory clustering and the unequal
  ## precision of the per-PA estimates, both of which a proper model
  ## (as in analysis/METT/10_METT-MSM-PAs.R) should handle.
  ct <- suppressWarnings(cor.test(
    as.numeric(mett_joined$cluster_name),
    mett_joined$effect_logodds,
    method = "spearman"
  ))
  cat(sprintf(
    "\nSpearman(cluster rank, effect_logodds) = %+.3f, p = %.3g, n = %d\n",
    ct$estimate,
    ct$p.value,
    nrow(mett_joined)
  ))
  cat(
    "  DESCRIPTIVE ONLY — ignores territory clustering and per-PA precision.\n",
    "  A negative correlation means better-managed PAs have MORE negative\n",
    "  effects, i.e. better management is associated with less mangrove loss.\n",
    sep = ""
  )
} else {
  cat("\nMETT file not found at", mett_path, "— skipping the join.\n")
}

## ============================================================================
## 6. Summary — what the downstream correlation is actually working with.
## ============================================================================
cat("\n---- Summary ----\n")
cat(sprintf("PAs with an effect estimate: %d\n", nrow(pa_out)))
cat(sprintf(
  "Pooled (fixed) protection effect: %+.4f log-odds (OR %.3f)\n",
  fe_pa,
  exp(fe_pa)
))
cat(sprintf("Between-PA SD: %.4f log-odds\n", sd_pa))
cat("\nGrid cells per PA:\n")
print(quantile(pa_out$n_grid_cells, c(0, 0.25, 0.5, 0.75, 0.9, 1)))
cat("\nPer-PA effect (log-odds) distribution:\n")
print(quantile(pa_out$effect_logodds, c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)))
cat("\nPer-PA effect (percentage points) distribution:\n")
print(quantile(pa_out$effect_pp, c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)))
cat(sprintf(
  "\nPAs with >= 5 matched grid cells: %d | >= 10: %d\n",
  sum(pa_out$n_grid_cells >= 5),
  sum(pa_out$n_grid_cells >= 10)
))
cat(
  "\nCorrelate on effect_logodds; weight by 1/effect_logodds_se^2 or filter on\n",
  "n_grid_cells. Negative effect_logodds = protection reduces loss.\n",
  "Any other PA-level dataset joins to pa_specific_effects.csv on WDPA_ID.\n",
  sep = ""
)

t1 <- Sys.time()
cat("\nFinished", as.character(t1), "\n")
cat(sprintf(
  "Elapsed: %.1f min\n",
  as.numeric(difftime(t1, t0, units = "mins"))
))
sink()
close(log_con)
