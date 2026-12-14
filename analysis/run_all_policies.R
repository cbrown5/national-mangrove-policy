## ============================================================================
## Driver: run the policy ATT analysis (analysis/att/analysis.R) once per policy.
##
## Each policy is a separate invocation of analysis/att/analysis.R,
## writing to its own analysis/att_<policy>/ directory and
## results/att_<policy>.json.
##
## SEQUENTIAL BY DESIGN. Each run's internal cluster bootstrap already uses
## detectCores() - 4 workers, so running policies concurrently would
## oversubscribe the CPU and make every run slower rather than the set faster.
##
## Usage:
##   Rscript analysis/run_all_policies.R                 # all four policies
##   Rscript analysis/run_all_policies.R national_policy coord2   # a subset
## ============================================================================

script <- file.path("analysis", "att", "analysis.R")

all_policies <- c(
  "cutting_restrict2",
  "cutting_medium_high",
  "national_policy",
  "coord2"
)

args <- commandArgs(trailingOnly = TRUE)
policies <- if (length(args)) args else all_policies

unknown <- setdiff(policies, all_policies)
if (length(unknown)) {
  stop(
    "Unknown policy: ",
    paste(unknown, collapse = ", "),
    ". Must be one of: ",
    paste(all_policies, collapse = ", ")
  )
}

cat(sprintf(
  "Running analysis/att/analysis.R for %d policy/policies: %s\n\n",
  length(policies),
  paste(policies, collapse = ", ")
))

t_all <- Sys.time()
status <- setNames(rep(NA_integer_, length(policies)), policies)

for (p in policies) {
  cat(sprintf("==== %s ====\n", p))
  t0 <- Sys.time()
  ## Rscript in a fresh process per policy: guarantees no state leaks between
  ## runs (seeds, factor levels, cached objects) and means one policy failing
  ## cannot take the others down.
  status[[p]] <- system2("Rscript", c(shQuote(script), shQuote(p)))
  cat(sprintf(
    "     exit %d in %.1f min\n\n",
    status[[p]],
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ))
}

cat(sprintf(
  "All done in %.1f min\n",
  as.numeric(difftime(Sys.time(), t_all, units = "mins"))
))
for (p in policies) {
  cat(sprintf(
    "  %-22s %s\n",
    p,
    if (identical(status[[p]], 0L)) {
      "OK"
    } else {
      paste("FAILED (exit", status[[p]], ")")
    }
  ))
}

failed <- names(status)[status != 0L]
if (length(failed)) {
  ## Non-zero exit so a caller (or CI) notices, but only after every policy has
  ## had its turn — one failure must not silently skip the rest.
  stop("Policies failed: ", paste(failed, collapse = ", "))
}
