## ============================================================================
## RUN THE REAL PA WORKFLOW AGAINST THE SIMULATED DATA, AND CHECK RECOVERY.
##
## This runs analysis/pa_cem/analysis.R -- the actual
## analysis script, not a reimplementation of it -- against the simulated panel
## from tests/sim-pa-data.R, then compares what it reports against the effect
## the simulation put in.
##
## WHAT IS BEING TESTED. PA placement in the simulation is CONFOUNDED: remote
## cells are much more likely to be protected, and remote cells lose less
## mangrove anyway. So the naive protected-minus-unprotected difference is
## biased towards "protection works" -- in the stratum where the true effect is
## exactly zero, it still reports roughly -0.35 pp. Removing that bias is
## precisely what the workflow's within-territory CEM stage exists to do, so
## this run tests the DESIGN stage as well as the estimator. The confounder is
## fully measured (it acts only through log10_citydist, which the workflow
## already matches on), so a correct analysis has no excuse.
##
## HOW THE WORKFLOW IS REDIRECTED. The script is NOT edited. It is read as text
## and a handful of its configuration lines (the data path, the epochs, the
## output paths incl. the love plot's, the bootstrap budget) are rewritten in the COPY
## that gets executed, which is written to a temp file and sourced. Each
## substitution below is checked -- if a line the workflow moved or renamed no
## longer matches, this script stops rather than silently running the real
## analysis on the real data and overwriting published results.
##
## Usage:  Rscript tests/run-pa-analysis-on-sim.R
## ============================================================================

tests_dir <- "tests"
workflow_r <- file.path(
  "analysis/pa_cem/analysis.R"
)
sim_csv <- file.path(tests_dir, "sim_dat3.csv")
out_dir <- file.path(tests_dir, "sim_run")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(jsonlite)
})

source(file.path(tests_dir, "sim-pa-data.R"))

## Regenerate the data unless it is already there, so the run is reproducible
## from a clean checkout.
if (!file.exists(sim_csv)) {
  write_sim_pa_data(sim_csv)
}

sim_epochs <- sim_pa_analysis_epochs()
truth <- sim_pa_truth()

## The effect actually realised in this dataset (see the REALISED vs NOMINAL
## block in sim-pa-data.R). Read back from the CSV the workflow will read, so
## the comparison cannot drift from the file under test.
##
## PA placement is CONFOUNDED by remoteness, so this returns two numbers per
## quantity: the WITHIN-STRATUM effect (the honest target, confounding closed)
## and the NAIVE difference an unmatched analysis would report. The recovery
## check is judged against the former and reports the latter, because the gap
## between them is the bias the CEM stage is supposed to remove.
sim_d <- read.csv(sim_csv, stringsAsFactors = FALSE)
realised <- sim_pa_realised(sim_d)

## Confirm the confound actually reached the data before running a 12-minute
## workflow against it. If the naive difference in the NULL stratum is ~0 then
## the confounding never made it in, the matching has nothing to remove, and a
## pass would not mean what the test claims it means.
naive_null <- realised$naive$pooled_nopolicy_pp
if (is.na(naive_null) || abs(naive_null) < 0.1) {
  stop(sprintf(
    paste0(
      "The simulated confound is missing: the naive PA difference in the ",
      "no-policy stratum (true effect = 0) is %.3f pp, which is ~0.\n",
      "This dataset does not test the matching stage. Regenerate it and check ",
      "the generator self-check in tests/sim-pa-data.R."
    ),
    naive_null
  ))
}
cat(sprintf(
  "Simulated confound present: naive PA effect where the truth is ZERO = %+.3f pp.\n",
  naive_null
))
cat("A correct, matched analysis must return ~0 there.\n\n")

## ---------------------------------------------------------------------------
## Rewrite the workflow's configuration lines. `swap` fails loudly when the
## pattern does not match exactly once -- the whole safety of this approach
## rests on the redirection actually taking effect.
## ---------------------------------------------------------------------------
src <- readLines(workflow_r)

swap <- function(src, pattern, replacement, what) {
  hits <- grep(pattern, src)
  if (length(hits) != 1L) {
    stop(sprintf(
      "Cannot redirect the workflow: expected exactly 1 line matching %s (%s), found %d.\nThe workflow script has changed -- update tests/run-pa-analysis-on-sim.R before running.",
      pattern,
      what,
      length(hits)
    ))
  }
  src[hits] <- replacement
  src
}

src <- swap(
  src,
  "^dat_path <- ",
  sprintf("dat_path <- %s", deparse(sim_csv)),
  "input data path"
)
src <- swap(
  src,
  "^dir_out <- ",
  sprintf("dir_out <- %s", deparse(out_dir)),
  "output directory"
)
src <- swap(
  src,
  "^json_out <- ",
  sprintf("json_out <- %s", deparse(file.path(out_dir, "sim_result.json"))),
  "results JSON path"
)
## 3 analysable epochs, taken from the simulation rather than hard-coded.
src <- swap(
  src,
  "^epochs <- ",
  sprintf("epochs <- c(%s)", paste(sim_epochs, collapse = ", ")),
  "epoch vector"
)
## The workflow fixes n_boot at 1000. 500 is enough for the recovery check
## (below ~500 the percentile CI endpoints get coarse, which would make the
## check turn on interval noise rather than on the estimator) and runs in a
## couple of minutes on the simulated panel (~3.8 s/replicate probe, 7 cores).
src <- swap(
  src,
  "^n_boot <- ",
  "n_boot <- 500L",
  "bootstrap replicate count"
)
## The love plot defaults to figures/figS5_love_pa.png, the manuscript figure.
## Point it at the test output directory so a simulated run cannot overwrite it.
src <- swap(
  src,
  "^\\s*lp_env\\$love_plot_pa\\(",
  sprintf(
    "    lp_env$love_plot_pa(bal_path = out_file(\"balance_table\", \"csv\"), out_path = %s)",
    deparse(file.path(out_dir, "love_pa_sim.png"))
  ),
  "love plot output path"
)

run_r <- file.path(out_dir, "analysis_on_sim.R")
writeLines(src, run_r)

cat("---- Running the PA workflow against simulated data ----\n")
cat("  workflow :", workflow_r, "\n")
cat("  data     :", sim_csv, "\n")
cat("  epochs   :", paste(sim_epochs, collapse = ", "), "\n")
cat("  outputs  :", out_dir, "\n\n")

t0 <- Sys.time()
## Run in a separate R process: the workflow calls sink() and mclapply() and
## defines a lot of globals, none of which we want leaking into the comparison
## below.
status <- system2("Rscript", run_r, stdout = TRUE, stderr = TRUE)
elapsed <- difftime(Sys.time(), t0, units = "mins")

log_path <- file.path(out_dir, "run_console.txt")
writeLines(status, log_path)
cat(sprintf(
  "Workflow finished in %.1f min. Console output -> %s\n\n",
  as.numeric(elapsed),
  log_path
))

json_path <- file.path(out_dir, "sim_result.json")
if (!file.exists(json_path)) {
  cat(tail(status, 40), sep = "\n")
  stop("The workflow did not write its results JSON -- see the console output above.")
}

res <- fromJSON(json_path, simplifyVector = TRUE)

## ---------------------------------------------------------------------------
## COMPARE. The workflow reports percentage points with a NEGATIVE sign meaning
## protection reduces loss -- the same convention the simulation uses -- so the
## numbers are directly comparable with no rescaling.
##
## TWO TARGETS, AND THE STRICT ONE IS THE REALISED EFFECT.
##   * REALISED -- the PA difference actually present in this simulated dataset.
##     This is the strict test: an unbiased estimator should recover what is in
##     the data it was handed.
##   * NOMINAL -- the effect the settings asked for (-0.5/-1.0/-1.5 pp). A
##     looser check that the simulation is configured as intended.
##
## They differ by sampling noise, and with thousands of matched units the
## workflow's interval is narrow enough to tell them apart -- so judging
## recovery on the nominal value alone manufactures failures that say nothing
## about the estimator. See the REALISED vs NOMINAL block in
## tests/sim-pa-data.R for the worked numbers.
##
## A THIRD COLUMN, REPORTED BUT NEVER ASSERTED ON: `naive_pp`, the difference an
## UNMATCHED analysis would have reported. PA placement is confounded by
## remoteness, so this is biased by a known amount. It is shown next to the
## estimate to make the matching's contribution visible: the estimate should sit
## on `realised_pp` and away from `naive_pp`. If it ever drifts towards
## `naive_pp` -- above all in the no-policy stratum, where the truth is exactly
## zero but the naive difference is not -- the design stage has stopped working.
##
## `recovered` means the REALISED effect falls inside the reported 95%
## interval. That is the honest test of an interval estimator: whether the
## analysis's own uncertainty statement covers the right answer, not whether
## the point estimate happens to be close to it.
## ---------------------------------------------------------------------------
fmt <- function(x) if (is.null(x) || is.na(x)) NA_real_ else as.numeric(x)

covers <- function(lo, hi, target) {
  lo <- fmt(lo)
  hi <- fmt(hi)
  if (is.na(lo) || is.na(hi)) NA else (target >= lo && target <= hi)
}

rows <- list()
add <- function(label, est, lo, hi, realised_target, nominal_target, naive_value) {
  rows[[length(rows) + 1L]] <<- data.frame(
    quantity = label,
    realised_pp = realised_target,
    nominal_pp = nominal_target,
    naive_pp = naive_value,
    estimate_pp = fmt(est),
    ci_low = fmt(lo),
    ci_high = fmt(hi),
    recovered = covers(lo, hi, realised_target),
    covers_nominal = covers(lo, hi, nominal_target),
    ## TRUE when the interval EXCLUDES the biased naive value -- i.e. the
    ## analysis did not merely land near the right answer, it actively ruled out
    ## the answer an unmatched analysis would have given. Only meaningful where
    ## the two targets are far enough apart to distinguish; NA otherwise.
    excludes_naive = if (
      is.na(naive_value) ||
        abs(naive_value - realised_target) < 0.05
    ) {
      NA
    } else {
      !isTRUE(covers(lo, hi, naive_value))
    },
    stringsAsFactors = FALSE
  )
}

pbc <- res$pa_effect_by_cutting
add(
  "PA effect | no policy",
  pbc$no_restriction$estimate,
  pbc$no_restriction$ci_low,
  pbc$no_restriction$ci_high,
  realised$pooled_nopolicy_pp,
  truth$pooled_nopolicy_pp,
  realised$naive$pooled_nopolicy_pp
)
add(
  "PA effect | policy",
  pbc$with_restriction$estimate,
  pbc$with_restriction$ci_low,
  pbc$with_restriction$ci_high,
  realised$pooled_policy_pp,
  truth$pooled_policy_pp,
  realised$naive$pooled_policy_pp
)
add(
  "interaction contrast",
  pbc$interaction_diff$estimate,
  pbc$interaction_diff$ci_low,
  pbc$interaction_diff$ci_high,
  realised$pooled_interaction_pp,
  truth$pooled_interaction_pp,
  realised$naive$pooled_interaction_pp
)

## Per-epoch effects are reported POOLED ACROSS POLICY STRATA. The realised
## target is computed the same way (pixel-weighted over both strata). The
## nominal target is the unweighted mean of the two strata's effects, which is
## only approximate: the strata hold equal numbers of jurisdictions but not
## equal mangrove area, so the pixel weighting tilts it. That approximation is
## exactly why the realised value is the one `recovered` is judged against.
be <- res$by_epoch
for (i in seq_len(nrow(be))) {
  e <- as.character(be$epoch[i])
  nominal <- mean(c(
    sim_pa_settings$pa_effect_pp_nopolicy[[e]],
    sim_pa_settings$pa_effect_pp_policy[[e]]
  ))
  add(
    sprintf("epoch %s (both strata)", e),
    be$estimate[i],
    be$ci_low[i],
    be$ci_high[i],
    realised$by_epoch_pp[[e]],
    nominal,
    realised$naive$by_epoch_pp[[e]]
  )
}

cmp <- bind_rows(rows)

cat("================ RECOVERY OF THE SIMULATED EFFECT ================\n")
cat("All figures are percentage points of loss proportion per epoch.\n")
cat("NEGATIVE = protection reduces loss.\n")
cat("realised_pp    = effect actually in this dataset, confounding closed\n")
cat("                 (the strict target).\n")
cat("nominal_pp     = effect the settings asked for (sanity check).\n")
cat("naive_pp       = what an UNMATCHED analysis would report -- biased by the\n")
cat("                 remoteness confound. The estimate should sit AWAY from it.\n")
cat("recovered      = realised effect inside the reported 95% CI.\n")
cat("excludes_naive = the CI rules out the biased naive value.\n\n")
print(
  cmp %>%
    mutate(across(
      c(realised_pp, nominal_pp, naive_pp, estimate_pp, ci_low, ci_high),
      ~ round(.x, 3)
    )),
  row.names = FALSE
)

n_ok <- sum(cmp$recovered, na.rm = TRUE)
n_tot <- sum(!is.na(cmp$recovered))
cat(sprintf("\n%d of %d quantities recovered (realised effect inside 95%% CI).\n", n_ok, n_tot))

## The nominal column is reported, never asserted on: a narrow interval can
## legitimately exclude the nominal value while sitting on the realised one.
n_nom <- sum(cmp$covers_nominal, na.rm = TRUE)
cat(sprintf(
  "%d of %d intervals also cover the nominal (asked-for) effect.\n",
  n_nom,
  n_tot
))
max_bias <- max(abs(cmp$estimate_pp - cmp$realised_pp), na.rm = TRUE)
cat(sprintf(
  "Largest gap between estimate and realised effect: %.3f pp.\n",
  max_bias
))

## ---------------------------------------------------------------------------
## DID THE MATCHING DO ITS JOB? PA placement is confounded, so this is the part
## of the test that is about the DESIGN stage rather than the estimator.
## ---------------------------------------------------------------------------
cat("\n---- Confounding removed by the design stage ----\n")
conf_bias <- abs(cmp$naive_pp - cmp$realised_pp)
resid_bias <- abs(cmp$estimate_pp - cmp$realised_pp)
ok_bias <- !is.na(conf_bias) & !is.na(resid_bias)
cat(sprintf(
  "  bias in the naive (unmatched) difference : %.3f pp on average\n",
  mean(conf_bias[ok_bias])
))
cat(sprintf(
  "  bias left in the workflow's estimate     : %.3f pp on average\n",
  mean(resid_bias[ok_bias])
))
if (any(ok_bias) && sum(conf_bias[ok_bias]) > 0) {
  cat(sprintf(
    "  -> %.0f%% of the simulated confounding was removed.\n",
    100 * (1 - sum(resid_bias[ok_bias]) / sum(conf_bias[ok_bias]))
  ))
}
n_excl <- sum(cmp$excludes_naive, na.rm = TRUE)
n_excl_tot <- sum(!is.na(cmp$excludes_naive))
cat(sprintf(
  "  %d of %d intervals actively EXCLUDE the biased naive value.\n",
  n_excl,
  n_excl_tot
))

## The sharpest single check in the whole test: in the no-policy stratum the
## true PA effect is EXACTLY zero, but the confound makes the naive difference
## clearly negative. An analysis that has not removed the confounding reports a
## protection effect here that does not exist.
null_row <- cmp[cmp$quantity == "PA effect | no policy", ]
if (nrow(null_row) == 1L) {
  cat("\n  THE NULL STRATUM (true PA effect is exactly zero):\n")
  cat(sprintf(
    "    naive (unmatched) would report : %+.3f pp\n",
    null_row$naive_pp
  ))
  cat(sprintf(
    "    workflow reports               : %+.3f pp [%+.3f, %+.3f]\n",
    null_row$estimate_pp,
    null_row$ci_low,
    null_row$ci_high
  ))
  zero_covered <- covers(null_row$ci_low, null_row$ci_high, 0)
  cat(sprintf(
    "    interval covers zero           : %s\n",
    ifelse(is.na(zero_covered), "NA", ifelse(zero_covered, "YES", "NO"))
  ))
  if (isTRUE(!zero_covered)) {
    cat(
      "    -> The workflow reports a PA effect where there is none. Either the\n",
      "       confounding survived the matching, or the interval is too narrow.\n",
      sep = ""
    )
  }
}

cat("\n---- Workflow diagnostics ----\n")
cat(sprintf("  n_units           : %s\n", res$n_units))
cat(sprintf("  n_treated         : %s\n", res$n_treated))
cat(sprintf("  balance           : %s\n", res$balance_notes))
if (!is.null(res$bootstrap)) {
  cat(sprintf(
    "  bootstrap         : %s of %s replicates succeeded\n",
    res$bootstrap$n_boot_succeeded,
    res$bootstrap$n_boot_requested
  ))
}

write.csv(
  cmp,
  file.path(out_dir, "recovery_check.csv"),
  row.names = FALSE
)
cat(sprintf("\nComparison table -> %s\n", file.path(out_dir, "recovery_check.csv")))

if (n_tot > 0 && n_ok < n_tot) {
  cat("\nNOTE: not everything was recovered. Before concluding the analysis is\n")
  cat("wrong, check the generator self-check in tests/sim-pa-data.R -- the\n")
  cat("simulated data itself must contain the effect for this test to mean\n")
  cat("anything.\n")
}
