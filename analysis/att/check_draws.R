## ============================================================================
## Diagnostics for the policy ATT (analysis/att/analysis.R) territory cluster bootstrap.
##
## Run AFTER analysis.R has written bootstrap_draws.csv, by_epoch_effects.csv
## and per_territory_effects.csv.
##
## Usage (defaults to the cutting_restrict2 output dir):
##   Rscript analysis/att/check_draws.R
##   Rscript analysis/att/check_draws.R national_policy
##
## Purpose: the bootstrap refits `weightit` inside every replicate, and some
## resampled territory draws hit near-perfect separation in the propensity
## model. Those replicates produce extreme control weights and hence extreme
## ATTs. Because mclapply swallows the warnings, the only way to see this is in
## the spread of the saved draws. This script asks three questions:
##
##   1. Are the percentile endpoints being set by a handful of extreme
##      replicates rather than by genuine sampling variability?
##   2. Is the distribution bimodal (= two estimation regimes) rather than
##      merely skewed?
##   3. Does the point estimate sit sensibly inside the resampling
##      distribution, or is there bootstrap bias?
##
## NOTE: some skew is expected and legitimate. Control ESS is as low as ~25
## territories in 2006, so that epoch will genuinely be the widest and most
## skewed. Wide != broken.
##
## THREE COLUMN FAMILIES live in bootstrap_draws.csv:
##   <epoch> / overall            difference scale, percentage points
##   ln_<epoch> / ln_overall      log-ratio scale, log units
##   ter_<ISO> / terln_<ISO>      per-territory decomposition, both scales
## The per-territory family is large (2 columns per treated territory), so it is
## summarised COLLECTIVELY rather than one histogram per territory.
## ============================================================================

.args <- commandArgs(trailingOnly = TRUE)
POLICY <- if (length(.args) >= 1L) .args[1] else "cutting_restrict2"

dir_out <- file.path(
  "analysis",
  paste0("att_", POLICY)
)
if (!dir.exists(dir_out)) {
  stop("No output directory for policy '", POLICY, "': ", dir_out)
}
cat(sprintf("Diagnostics for %s\n  %s\n\n", POLICY, dir_out))

draws <- read.csv(file.path(dir_out, "bootstrap_draws.csv"))
pts <- read.csv(file.path(dir_out, "by_epoch_effects.csv"))
ter_path <- file.path(dir_out, "per_territory_effects.csv")
ter_pts <- if (file.exists(ter_path)) read.csv(ter_path) else NULL

## ---- column classification -------------------------------------------------
## Epoch columns arrive from read.csv as "X2001"; the rest keep their names.
## ORDER MATTERS: test `^ln_` before the bare-year pattern, and `^terln_` before
## `^ter_`, or "terln_IDN" would be misread as territory "ln_IDN". Stripping the
## "X" prefix unconditionally would silently produce NA for every log-scale
## column, leaving those panels without a reference line.
classify <- function(nm) {
  if (identical(nm, "overall")) {
    return(list(kind = "diff", key = NA_character_))
  }
  if (identical(nm, "ln_overall")) {
    return(list(kind = "ln", key = NA_character_))
  }
  if (grepl("^ln_[0-9]{4}$", nm)) {
    return(list(kind = "ln", key = sub("^ln_", "", nm)))
  }
  if (grepl("^X?[0-9]{4}$", nm)) {
    return(list(kind = "diff", key = sub("^X", "", nm)))
  }
  if (grepl("^terln_", nm)) {
    return(list(kind = "terln", key = sub("^terln_", "", nm)))
  }
  if (grepl("^ter_", nm)) {
    return(list(kind = "ter", key = sub("^ter_", "", nm)))
  }
  list(kind = "unknown", key = NA_character_)
}

point_for <- function(nm) {
  cl <- classify(nm)
  if (cl$kind == "unknown") {
    return(NA_real_)
  }
  if (cl$kind == "diff") {
    if (is.na(cl$key)) {
      ## Pooled overall difference-scale point is not in the epoch CSV.
      return(NA_real_)
    }
    return(pts$estimate[match(as.numeric(cl$key), pts$epoch)])
  }
  if (cl$kind == "ln") {
    if (is.na(cl$key) || is.null(pts$lnratio)) {
      return(NA_real_)
    }
    return(pts$lnratio[match(as.numeric(cl$key), pts$epoch)])
  }
  if (is.null(ter_pts)) {
    return(NA_real_)
  }
  i <- match(cl$key, ter_pts$iso_ter1)
  if (is.na(i)) {
    return(NA_real_)
  }
  if (cl$kind == "ter") ter_pts$estimate[i] else log(ter_pts$ratio[i])
}

x_label <- function(nm) {
  switch(
    classify(nm)$kind,
    diff = "ATT (pp)",
    ter = "ATT (pp)",
    ln = "ln(risk ratio)",
    terln = "ln(risk ratio)",
    "value"
  )
}

kinds <- vapply(names(draws), function(nm) classify(nm)$kind, character(1))
headline <- names(draws)[kinds %in% c("diff", "ln")]
per_ter <- names(draws)[kinds %in% c("ter", "terln")]
unknown <- names(draws)[kinds == "unknown"]
if (length(unknown)) {
  warning(
    "Unclassified draw columns (classify() needs a new branch): ",
    paste(unknown, collapse = ", ")
  )
}
cat(sprintf(
  "%d headline columns, %d per-territory columns%s\n\n",
  length(headline),
  length(per_ter),
  if (length(unknown)) sprintf(", %d UNCLASSIFIED", length(unknown)) else ""
))

## Verify every headline column resolved a point estimate — an NA here means a
## classify() branch or a missing CSV column, which would otherwise leave a
## panel silently without its reference line.
missing_pt <- headline[!is.finite(vapply(headline, point_for, numeric(1)))]
missing_pt <- setdiff(missing_pt, c("overall", "ln_overall"))
if (length(missing_pt)) {
  warning(
    "No point estimate resolved for: ",
    paste(missing_pt, collapse = ", "),
    " (check by_epoch_effects.csv has an `lnratio` column)"
  )
}

## Summary sections below cover the headline columns plus the most extreme
## per-territory ones, so the report stays readable at 100+ columns.
extreme_ter <- character(0)
if (length(per_ter)) {
  spread <- vapply(
    per_ter,
    function(nm) {
      x <- draws[[nm]][is.finite(draws[[nm]])]
      if (length(x) < 20) return(NA_real_)
      r <- IQR(x) / 1.349
      if (r <= 0) NA_real_ else sd(x) / r
    },
    numeric(1)
  )
  extreme_ter <- names(sort(spread, decreasing = TRUE, na.last = NA))[
    seq_len(min(10L, sum(!is.na(spread))))
  ]
}
report_cols <- c(headline, extreme_ter)

## ---- 1. Spread: robust vs raw ----------------------------------------------
## rob = the SD implied by the middle 50% of draws. If sd(x) is much larger
## than rob, the tails are doing the work, not the bulk of the distribution.
cat("---- Spread of bootstrap draws (headline + 10 most dispersed territories) ----\n")
cat(sprintf(
  "%-14s %5s %8s %8s %8s %8s %7s %6s %s\n",
  "col",
  "n",
  "point",
  "median",
  "sd",
  "robSD",
  "sd/rob",
  "nOut",
  "ci95"
))

for (nm in report_cols) {
  x <- draws[[nm]]
  x <- x[is.finite(x)]
  if (length(x) < 2) {
    next
  }

  rob <- IQR(x) / 1.349
  ratio <- if (rob > 0) sd(x) / rob else NA_real_
  ## Outliers on a robust scale: beyond median +/- 5 * robust SD.
  out <- if (rob > 0) sum(abs(x - median(x)) > 5 * rob) else NA_integer_
  ci <- quantile(x, c(0.025, 0.975))

  cat(sprintf(
    "%-14s %5d %8.3f %8.3f %8.3f %8.3f %7.1f %6d [%+.3f, %+.3f]\n",
    nm,
    length(x),
    point_for(nm),
    median(x),
    sd(x),
    rob,
    ratio,
    out,
    ci[1],
    ci[2]
  ))
}

cat("\n-- Interpretation --\n")
cat("sd/rob near 1       : well-behaved, percentile CI trustworthy\n")
cat("sd/rob > ~2         : tails inflated by extreme replicates\n")
cat("nOut > ~2.5% of n   : enough outliers to move the 2.5/97.5 endpoints\n")
cat("median far off point: bootstrap bias - overlap degrading under resampling\n")

## ---- 2. Does it actually matter? -------------------------------------------
## Drop the most extreme 1% each side and recompute. If the interval barely
## moves, the extremes are cosmetic and the reported CI stands.
cat("\n---- CI with the most extreme 1% of draws removed each side ----\n")
for (nm in report_cols) {
  x <- draws[[nm]]
  x <- x[is.finite(x)]
  if (length(x) < 20) {
    next
  }
  full <- quantile(x, c(0.025, 0.975))
  keep <- x[x >= quantile(x, 0.01) & x <= quantile(x, 0.99)]
  trim <- quantile(keep, c(0.025, 0.975))
  cat(sprintf(
    "%-14s full [%+.3f, %+.3f]  trimmed [%+.3f, %+.3f]  width %.2fx\n",
    nm,
    full[1],
    full[2],
    trim[1],
    trim[2],
    diff(full) / diff(trim)
  ))
}
cat("\nwidth near 1.0x: extremes are not moving the interval, ignore them.\n")
cat("width > ~1.5x  : reported CI is wider than the bulk of draws supports.\n")

## ---- 3. Bimodality ---------------------------------------------------------
## A gap in the sorted draws that a unimodal distribution would not produce
## indicates two estimation regimes (converged vs separation-affected).
cat("\n---- Largest gaps in the central 90% of draws (bimodality check) ----\n")
for (nm in report_cols) {
  x <- sort(draws[[nm]][is.finite(draws[[nm]])])
  if (length(x) < 20) {
    next
  }
  core <- x[x >= quantile(x, 0.05) & x <= quantile(x, 0.95)]
  gaps <- diff(core)
  cat(sprintf(
    "%-14s max gap %.4f vs median gap %.5f  (ratio %.0f)\n",
    nm,
    max(gaps),
    median(gaps),
    max(gaps) / median(gaps)
  ))
}
cat("\nratio > ~50 suggests a real gap => two regimes, not one distribution.\n")

## ---- 3b. Per-territory coverage --------------------------------------------
## A territory only appears in replicates that drew it: expected share is
## 1 - (1 - 1/K)^K ~ 0.63 for K territories. Counts near ZERO mean the name
## alignment in pooled_effect()'s align() is failing; counts near n_boot would
## mean the NA padding is not happening at all. Both are bugs, and neither is
## visible in the estimates themselves.
if (length(per_ter)) {
  cat("\n---- Per-territory replicate coverage ----\n")
  n_used <- vapply(
    per_ter[grepl("^ter_", per_ter)],
    function(nm) sum(is.finite(draws[[nm]])),
    numeric(1)
  )
  expected <- nrow(draws) * (1 - (1 - 1 / 114)^114)
  cat(sprintf(
    "  %d territories | n_boot_used: median %.0f, range %.0f-%.0f (expected ~%.0f of %d)\n",
    length(n_used),
    median(n_used),
    min(n_used),
    max(n_used),
    expected,
    nrow(draws)
  ))
  if (min(n_used) < 0.25 * expected) {
    warning(
      "Some territories appear in far fewer replicates than expected (min ",
      min(n_used),
      " vs ~",
      round(expected),
      "). Check ter_att_id name alignment."
    )
  }
  if (max(n_used) > 0.95 * nrow(draws)) {
    warning(
      "Some territories appear in nearly EVERY replicate (max ",
      max(n_used),
      "), which is not possible under territory resampling. Check the NA padding."
    )
  }
}

## ---- 4. Histograms ---------------------------------------------------------
## Red line = point estimate, dashed = percentile CI endpoints.
## Headline columns get one panel each, paged 2x3. The per-territory family is
## summarised collectively instead: one histogram per territory would be 100+
## unreadable panels, and the useful questions about them are distributional.
pdf(file.path(dir_out, "bootstrap_diagnostics.pdf"), width = 9, height = 7)

op <- par(mfrow = c(3, 2), mar = c(4, 4, 2, 1))
for (nm in headline) {
  x <- draws[[nm]][is.finite(draws[[nm]])]
  if (length(x) < 2) next
  hist(
    x,
    breaks = 60,
    main = nm,
    xlab = x_label(nm),
    col = "grey85",
    border = "white"
  )
  abline(v = quantile(x, c(0.025, 0.975)), lty = 2)
  pt <- point_for(nm)
  if (is.finite(pt)) {
    abline(v = pt, col = "red", lwd = 2)
  }
}
par(op)

if (length(per_ter) && !is.null(ter_pts)) {
  ## (a) caterpillar plot: per-territory point estimates with percentile CIs.
  o <- order(ter_pts$estimate)
  tp <- ter_pts[o, ]
  op <- par(mar = c(4, 5, 3, 1))
  plot(
    tp$estimate,
    seq_len(nrow(tp)),
    xlim = range(c(tp$ci_low, tp$ci_high), na.rm = TRUE),
    pch = 19,
    cex = 0.6,
    yaxt = "n",
    ylab = "",
    xlab = "per-territory ATT (pp)",
    ## ASCII only: the default pdf() device font cannot encode an em-dash and
    ## substitutes it with a warning.
    main = sprintf("Per-territory ATT - %s", POLICY)
  )
  segments(tp$ci_low, seq_len(nrow(tp)), tp$ci_high, seq_len(nrow(tp)))
  axis(2, at = seq_len(nrow(tp)), labels = tp$iso_ter1, las = 1, cex.axis = 0.5)
  abline(v = 0, lty = 3)
  ## Thin territories marked: their estimates are largely model extrapolation.
  if (any(tp$thin)) {
    points(
      tp$estimate[tp$thin],
      which(tp$thin),
      pch = 1,
      cex = 1.4,
      col = "red"
    )
    mtext("red ring = <30 treated grid-cells", side = 3, cex = 0.7)
  }
  par(op)

  ## (b) replicate coverage and (c) dispersion across territories.
  op <- par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
  n_used <- vapply(
    per_ter[grepl("^ter_", per_ter)],
    function(nm) sum(is.finite(draws[[nm]])),
    numeric(1)
  )
  hist(
    n_used,
    breaks = 30,
    main = "Replicates per territory (should cluster ~0.63 x n_boot)",
    xlab = "n_boot_used",
    col = "grey85",
    border = "white"
  )
  abline(v = nrow(draws) * (1 - (1 - 1 / 114)^114), col = "red", lwd = 2)

  disp <- vapply(
    per_ter[grepl("^ter_", per_ter)],
    function(nm) {
      x <- draws[[nm]][is.finite(draws[[nm]])]
      if (length(x) < 20) return(NA_real_)
      r <- IQR(x) / 1.349
      if (r <= 0) NA_real_ else sd(x) / r
    },
    numeric(1)
  )
  hist(
    disp[is.finite(disp)],
    breaks = 30,
    main = "Per-territory sd/robSD (tail contamination)",
    xlab = "sd / robust SD",
    col = "grey85",
    border = "white"
  )
  abline(v = 1, lty = 2)
  par(op)
}

dev.off()
cat("\nWrote", file.path(dir_out, "bootstrap_diagnostics.pdf"), "\n")

## ============================================================================
## If the draws ARE contaminated, fix it upstream, not here: trim() the weights
## inside uptake_weights() in analysis.R (e.g. at the 99th percentile) so the
## same trimming applies to the point estimate AND every replicate. Trimming
## only the bootstrap output would give an interval for a different estimator
## than the one being reported. The robustness_notes in analysis.R currently
## say "no trimming" and would need updating.
## ============================================================================
