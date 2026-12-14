# Specification — territory-level POLICY impact evaluation (Aim 1)

> Implementation: `analysis/att/analysis.R` (one policy per run), driven by
> `analysis/run_all_policies.R`. Companion analyses (§12): `analysis/sensitivity/`
> (unmeasured confounding) and `analysis/leakage_adjacency/` with
> `analysis/eez_adjacency/` (spillover to neighbouring territories).

---

## 1. Research question

**Primary:** Among territories that adopted a mangrove policy, how much did the
policy change mangrove loss relative to the loss those same territories would
have experienced without it? (**ATT** — effect on the treated.)

**Secondary:** How does that effect vary across the time epochs (2001, 2006,
2011, 2016)?

**Tertiary (descriptive):** Which territories contribute most to the pooled
effect? (Per-territory decomposition — see §8, and read the warnings there
before using those numbers.)

## 2. Policies (treatments)

One script, **one policy per invocation**. The design, covariates and inference
are identical across policies so the four stay directly comparable.

| `POLICY` | Meaning | Epochs dropped |
|---|---|---|
| `cutting_restrict2` | any cutting restrictions (default) | — |
| `cutting_medium_high` | strict (medium-to-high level) cutting restrictions | — |
| `national_policy` | a national mangrove policy | — |
| `coord2` | cross-agency coordination | 2001 |

- `coord2` 2001 is dropped: only 5 treated territories (control ESS 11.2,
  max\|SMD\| 0.52) — balance is not achievable and the estimate is not
  reportable. The reason lives in the `POLICIES` list next to the data, not as a
  downstream special case.
- **`coord2` definition note:** `coord2 == (coordination >= 1)`, so it includes
  any wetland coordination mechanism (level 2 is mangrove-specific). Weak
  coordination (level 1) is grouped **with the treated**; only 2 of the 22
  ever-treated territories top out at level 1.
- Treated territories per epoch (2001 / 2006 / 2011 / 2016):
  `cutting_restrict2` 30 / 34 / 41 / 51; `cutting_medium_high` 14 / 19 / 26 / 33;
  `national_policy` 9 / 12 / 14 / 16; `coord2` – / 9 / 15 / 22.

### Running

```bash
Rscript analysis/att/analysis.R                      # cutting_restrict2 (default)
Rscript analysis/att/analysis.R cutting_medium_high  # one policy
Rscript analysis/run_all_policies.R                            # all four, sequentially
Rscript analysis/run_all_policies.R national_policy coord2     # a subset
```

`run_all_policies.R` runs the policies **sequentially** — each run's internal bootstrap
already uses `detectCores() - 4` workers, so running policies concurrently
oversubscribes the CPU. Each policy runs in a fresh `Rscript` process so no
state (seeds, factor levels, cached objects) leaks between runs and one failure
cannot take the others down.

## 3. Outcome

Grid-cell loss **proportion** per 5-year epoch, modelled as binomial counts:

```r
loss_prop <- npixels_loss / (npixels_loss + npixels_stable)
# outcome in the GLM:  cbind(npixels_loss, npixels_stable)
```

Rows are kept only where `(npixels_loss + npixels_stable) > 0`.

Reported on **two scales, from the same bootstrap replicates**:

- **Difference scale — percentage points. This is the headline.**
- **Log-ratio scale — risk ratio.** Secondary. Estimated as `lnratioavg`
  = `ln(mean(p1) / mean(p0))` over the treated rows, i.e. a **population-level
  risk ratio, not the mean of log ratios**. 

## 4. Covariate roles — each covariate is used in one stage only

Covariates are split by causal role: territory-level drivers of policy adoption
enter the propensity model, grid-level drivers of loss enter the outcome model,
and no covariate other than lagged loss appears in both. This avoids
over-controlling.

**Drivers of POLICY UPTAKE** → propensity / IP-weighting step (territory level):

```
GDPPC_PPP_CI + Relative_extent + Worldbank_region + lag_loss_prop + Government_type2
```

**Drivers of MANGROVE LOSS** → g-computation outcome model (grid level;
`PA` as a factor, `Area_1996_km2` on the raw scale):

```
log10_citydist + clumpy + PA + Area_1996_km2 + lag_loss_prop
```

`lag_loss_prop` (the prior epoch's loss) is the exception and appears in both stages — at
territory level in the uptake model (aggregated: summed lagged pixel counts, then
`lag_npixels_loss / (lag_npixels_loss + lag_npixels_stable)`), and at grid level
in the outcome model.

**Epoch 1996 is dropped**: no prior epoch to lag. Estimated epochs are
**2001, 2006, 2011, 2016**, minus any in `drop_epochs` for that policy.

## 5. Data

- `data/dat3.csv` — grid/typology scale,
  one row per `Type_MRG_PA_Grid` × year; ~114 territories × 5 years.
- Lags are computed **within grid cell** (`Type_MRG_PA_Grid`), ordered by year.
  The grid is balanced: every cell has all 5 years.
- Rows with any missing uptake covariate, loss covariate, or treatment value are
  dropped (complete cases). This leaves 296,052 grid-epoch rows in 114
  territories (222,039 for `coord2`, which has three epochs).

**Key structural fact:** data are NESTED. Policy is assigned at territory level
(`ISO_TER1`); grid cells are nested within territories. All inference must
account for this — see §7.

## 6. Estimation — doubly robust, per epoch

For each epoch independently:

1. **Propensity model, fit at TERRITORY level** (treatment is a territory-level
   policy). `WeightIt::weightit(method = "glm", estimand = "ATT")` on the uptake
   covariates. **ATT weights: treated units get weight 1; controls get
   p/(1-p).** No trimming. The territory's weight is then **broadcast to all its
   grid cells**.
2. **Covariate balance** checked with `cobalt::bal.tab` on the uptake covariates
   only (they are the ones used for weighting).
3. **Weighted quasibinomial outcome model** (g-computation):
   `cbind(npixels_loss, npixels_stable) ~ treat * (loss_covars + lag_loss_prop)`
   — treatment is fully interacted with the loss covariates.
4. **Average marginal effect over the TREATED rows only**
   (`marginaleffects::avg_comparisons(newdata = treated rows, wts = treated
   weights)`) — this is what makes the estimand the ATT rather than the ATE.

**Pooled ATT** adds `year_f` to the interaction and averages over treated rows
across all estimated epochs.

**Diagnostic carried alongside each epoch:** the two counterfactual means the
ATT is the difference of (`p1_pp`, `p0_pp`, in percentage points) and the
implied relative reduction. If `p0_pp` is implausibly high, or the estimate is
close to `-p0_pp`, the outcome model is extrapolating rather than estimating.

## 7. Inference — TERRITORY CLUSTER BOOTSTRAP

**All uncertainty comes from a cluster bootstrap.** `n_boot = 5000` replicates
(enough for percentile CI endpoints and p-values to be stable between runs),
percentile CIs at 95%, `mclapply` with
`mc.cores = detectCores() - 4`. `set.seed(20260810)`; replicate seeds are
`seq_len(n_boot) + 20260810`. All four policies completed 5000/5000 replicates.

Each replicate resamples the ~114 **territories with replacement** and refits
the **entire pipeline** — propensity model → ATT weights → outcome GLM →
marginal effect. Every estimand (per-epoch, pooled, both scales, per-territory)
travels through the same replicates, so all intervals come from one bootstrap.

### Why the bootstrap

The outcome is a heavily overdispersed quasibinomial with only ~114 clusters,
and the propensity weights are themselves estimated on ~114 territories.
Refitting the propensity step inside every replicate propagates that
first-stage uncertainty, and nothing relies on the dispersion being correctly
specified. No closed-form SEs are reported (`vcov = FALSE` throughout).

### Bootstrap mechanics

- **A territory drawn twice gets two distinct `cluster_id`s**, so the propensity
  stage treats it as two independent clusters. Grouping on `ISO_TER1` would
  silently collapse duplicates and shrink the resampled territory count.
- **But it keeps ONE `ter_att_id`** (the original code), so duplicate draws pool
  into a single per-territory estimate. The estimand is "the ATT in territory
  X"; separate estimates per draw have no target of inference.
- **A degenerate epoch inside a replicate yields NA for that epoch alone**, not
  a discarded replicate. Per-epoch `n_boot_used` is reported so a systematically
  degenerate epoch stays visible.
- Every replicate returns a **fixed-length, name-checked** statistic vector.
  Per-territory results are **aligned by name, never by position** — a replicate
  that did not draw territory X returns a shorter `avg_comparisons` table, and
  positional indexing would attribute an interval to the wrong country.
  Replicates failing the name/length check are rejected and counted.
- A warning fires if >10% of replicates fail.
- Raw draws are persisted to `bootstrap_draws.csv` so intervals can be
  recomputed without refitting.

### Bootstrap p-value

`p = 2 * min(share of draws <= 0, share >= 0)` — the smallest alpha at which the
percentile interval excludes 0. Valid on the log-ratio scale too
(`log RR = 0 ⟺ RR = 1`).

### Degenerate log-ratio draws

`ln_degenerate_at = -5` (`exp(-5) = 0.0067`, a 99.3% reduction). Observed draws
cluster either above -5 or below -10 (a ratio of 1e-13) with nothing between, so
such a draw means the counterfactual has gone to **numerically zero**, not
merely small. `is.finite()` does not catch this — `ln = -30` is perfectly
finite.

- Degenerate draws are **flagged, never silently dropped** — dropping them would
  report an interval for a different estimator.
- If **>2% of replicates** are degenerate, a `ci_note` says the lower bound is
  an artefact and the interval should be read as one-sided.
- If the **point estimate itself** is degenerate, the ratio is reported as
  **NA / NOT ESTIMABLE** rather than publishing a risk ratio of 3e-14. The
  difference-scale estimate for that epoch is unaffected.

### Reporting gates (flags, not filters)

- `balance_smd_max = 0.25`, `balance_ess_min = 20` (control ESS).
- Epochs failing these are **still estimated and published**, flagged
  `balance_ok = false` so the report can grey them out. Results are never
  silently dropped on a diagnostic.
- Per-territory: `thin = n_treated_rows < 30`.
- Any percentile interval (per-epoch, pooled or per-territory) requires
  `n_min = 200` usable replicates, else `ci_low`/`ci_high` are NA with a note.
  In practice this binds only for per-territory statistics.

## 8. Per-territory ("national") ATT 

These **decompose** the pooled ATT (`avg_comparisons(by = "ter_att_id")` on the
same pooled model). They are **not independent studies**. Three consequences:

1. **Conditioning.** A territory's draws only exist in the ~63% of replicates
   that drew it (`1 - (1-1/114)^114`), which are exactly the replicates where
   its own rows influenced the fit — and it appears 1×/2×/3× with different
   up-weighting. Intervals are likely **too narrow** and are **not comparable to
   the pooled interval**.
2. **Multiplicity.** One interval per treated territory means some exclude zero
   by chance. **Rank and plot these; do not test them individually.**
3. **Thin territories.** A territory with a handful of treated grid cells is
   almost pure model extrapolation — `n_treated_rows` is reported so these can
   be de-emphasised.

**Recombination check (run at execution time):** the weighted mean of the
per-territory ATTs must reproduce the pooled ATT to within 1e-6 pp, or a warning
fires. Weights are the **ATT weights alone**, not weights × pixel exposure —
`avg_comparisons(by = ...)` averages unit-level contrasts using `wts` only, so
the exposure inside the binomial denominator does not re-enter the averaging
(verified directly). This single check catches essentially every plausible
misalignment, mis-weighting, or wrong-`newdata` bug.

Per-territory `n_boot_used` should cluster near
`n_boot * (1 - (1-1/114)^114)` ≈ 3,169 (observed medians 3,162–3,176 across
policies); values near 0 would mean name alignment is failing.

## 9. Outputs

Per policy, so runs never overwrite each other:

**`analysis/att_<policy>/`**
- `log.txt` — full run log (`sink`ed, split to console)
- `by_epoch_effects.csv`
- `per_territory_effects.csv` (sorted by estimate)
- `bootstrap_draws.csv` — raw replicate matrix
- `balance_table.csv` — tidy long balance, one row per policy × epoch × covariate
- `love_plot_<epoch>.png` — quick-look only; the report rebuilds these from the CSV

Balance is saved as a **tidy CSV**. A faceted love plot per policy (one panel
per epoch) is also written to `figures/` by sourcing
`analysis/love_plots_by_epoch.R`.

**`results/att_<policy>.json`** — structure:

```jsonc
{
  "workflow": "att_<policy>",
  "approach": "...",
  "policy": {"variable", "label", "epochs_estimated", "epochs_dropped",
             "epochs_dropped_reason", "definition_note"},
  "unit_of_analysis": "grid",
  "estimand": "ATT (doubly-robust IPW + g-computation), per epoch",
  "inference": {"method", "n_boot_requested", "n_boot_succeeded", "ci_type",
                "ci_level", "cluster_unit", "n_clusters", "note"},
  "outcome_scale": "percentage-point change in loss proportion per 5-yr epoch (headline); risk ratio (secondary)",
  "treatment": "<policy>",
  "overall_effect": {"estimate", "se", "ci_low", "ci_high", "p_value",
                     "ratio", "ratio_ci_low", "ratio_ci_high",
                     "lnratio", "lnratio_se", "ratio_p_value",
                     "ratio_ci_note", "ratio_frac_degenerate"},
  "effect_interpretation": "plain English, SIGN stated explicitly",
  "by_epoch": [{"epoch", "estimate", "se", "ci_low", "ci_high", "p_value",
                "n_boot_used", "ratio", "ratio_ci_low", "ratio_ci_high",
                "lnratio", "ratio_p_value", "ratio_ci_note",
                "ratio_frac_degenerate", "smd_before", "smd_after",
                "ess_control", "n_treated", "n_ter_treated", "balance_ok"}],
  "per_territory": [{"iso_ter1", "estimate", "se", "ci_low", "ci_high",
                     "p_value", "n_boot_used", "ratio", "ratio_ci_low",
                     "ratio_ci_high", "n_treated_rows", "thin"}],
  "per_territory_notes": "...",
  "n_units", "n_treated", "n_territories_with_att",
  "balance_notes", "caveats", "robustness_notes"
}
```

Written with `auto_unbox = TRUE, pretty = TRUE, digits = 8, na = "null"`, then
re-parsed as a sanity check.

## 10. Sign convention

**A NEGATIVE estimate means the policy REDUCES mangrove loss.** The script
states this explicitly in `effect_interpretation`, and flips the wording if the
sign comes out positive ("associated with MORE loss (unexpected sign)").

## 11. Caveats the script itself reports

- Propensity scores are fit on only ~114 territories; with ~114 clusters the
  bootstrap itself is coarse, so **percentile intervals are approximate**.
- Controlling for lagged loss handles serial dependence but a **lagged dependent
  variable can absorb some of a persistent treatment effect**.
- This is a per-epoch / pooled ATT, **not a staggered-adoption DiD**.
- Spatial autocorrelation exists at global scale but is not modelled —
  acknowledged, partly addressed through units of bootstrapping
- The two reporting scales can disagree in sign (see §3); **the difference scale
  is the headline**.

## 12. Companion analyses

### 12a. Sensitivity to unmeasured confounding (`analysis/sensitivity/`)

`Rscript analysis/sensitivity/analysis.R <policy>`, for `cutting_restrict2` and
`cutting_medium_high` only. Reads `results/att_<policy>.json` and
`analysis/att_<policy>/bootstrap_draws.csv`; never refits the ATT pipeline.
Helpers (`helpers.R`) are pure base-R functions and copy the bootstrap
percentile / p-value convention of `att/analysis.R`.

- **A. E-values** (VanderWeele & Ding 2017) on the risk-ratio scale, for the
  pooled ATT and each epoch: point E-value and E-value for the CI limit closest
  to the null (1 if the interval covers the null). Rows whose `lnratio` point is
  below `-5` are NOT ESTIMABLE; if more than 2% of log-ratio draws are below
  `-5` the CI-based E-value is withheld. A frontier plot
  (`frontier_plot.png`) shows the (RR_treatment, RR_outcome) pairs that would
  nullify the pooled CI, using the Ding & VanderWeele (2016) bias factor
  `BF = RR_t * RR_y / (RR_t + RR_y - 1)`.
- **C. Bias-adjusted intervals and tipping points.** Every saved bootstrap
  draw is shifted by a constant bias (pp, difference scale) and the percentile
  interval recomputed. A null-op check requires the zero-bias interval to
  reproduce the published pooled CI to 1e-6. The tipping point (the bias at
  which the upper CI bound reaches 0) is computed in closed form for the pooled
  ATT and each epoch, also as a fraction of the ATT; an adjusted-interval table
  is given over bias = 0–0.4 pp.
- **D. Falsification: switcher-only territory fixed effects.** On a
  territory × epoch panel (pixels summed within territory; `lag_loss_prop` =
  territory loss lagged one epoch), restricted to territories whose policy
  status changes:
  `fixest::feglm(loss_w ~ treat + lag_loss_prop | ISO_TER1 + year, family =
  quasibinomial(), weights = pixels, cluster = ~ISO_TER1)`. Reported on the
  log-odds scale as a low-powered cross-check (30 and 23 switchers).
- `WGI_after_corrected` is not used as a covariate: governance is correlated
  with GDP and partly downstream of the policies, so adjusting for it would be
  overcontrol.

Outputs: `analysis/sensitivity_<policy>/` (`log.txt`, `evalue_table.csv`,
`tipping_points.csv`, `bias_adjusted_overall.csv`, `falsification.csv`,
`frontier_plot.png`) and
`results/sensitivity_<policy>.json`.

### 12b. Leakage to neighbouring territories (`analysis/leakage_adjacency/`, `analysis/eez_adjacency/`)

**Adjacency** (`eez_adjacency/build_adjacency.R`): two territories are
neighbours if their Marine Regions EEZ + land union polygons touch, with a
`snap_km = 1` km tolerance and overlapping-claim / joint-regime polygons
included (`claims = "include"`). Features are dissolved by `ISO_TER1`, s2
spherical geometry is used throughout, and each pair carries
`mangrove_dist_km`, the minimum great-circle distance between the two
territories' mangroves. Output: `adjacency_pairs.csv`, `adjacency_matrix.csv`,
`adjacency_summary.csv`.

**Leakage test** (`Rscript analysis/leakage_adjacency/analysis.R <policy>`, run
for all four policies) on the territory panel `data/dat3_ter1.csv`:

- Sample: territories that **never** adopt the policy in 1996–2016, with at
  least one neighbour; 1996 dropped (no lag).
- Exposure: `nbr_treated` = any EEZ neighbour has the policy in that epoch,
  using neighbours whose mangroves are within `mangrove_km_max = 500` km.
- Estimator: two-way fixed-effects quasibinomial,
  `fixest::feglm(loss_prop ~ nbr_treated + lag_loss_prop | ISO_TER1 + year,
  weights = npixels_loss + npixels_stable)`. Identification comes only from
  neighbours' adoption timing. A **positive** coefficient is the
  leakage-consistent direction; it is also converted to pp at the sample-wide
  exposure-weighted baseline loss.
- Lead (anticipation) test: adds `nbr_treated_lead` (neighbours' next-epoch
  status); a non-null lead indicates failure of parallel trends.
- Inference: territory cluster bootstrap, `n_boot = 1000`, seed `20260810`,
  distinct cluster ids per draw, percentile CIs and bootstrap p-values for the
  headline and lead coefficients.
- Leave-one-territory-out over the identifying territories, and a
  mangrove-distance sensitivity grid at Inf / 1000 / 500 / 250 km.
- Outputs: `analysis/leakage_adjacency/` (`log_<policy>.txt`,
  `panel_<policy>.csv`, `bootstrap_draws_<policy>.csv`,
  `leave_one_out_<policy>.csv`, `sensitivity_<policy>.csv`) and
  `results/leakage_adjacency_<policy>.json`.

Leakage, if present, violates SUTVA for the headline ATT and would make it look
more protective than it is; this analysis diagnoses that, it does not correct it.

## 13. Software and numerical conventions

- R, with `dplyr`, `WeightIt`, `cobalt`, `marginaleffects`, `jsonlite`,
  `parallel`, `ggplot2` (ATT); `fixest` (sensitivity §D, leakage); `sf`
  (adjacency).
- Results that fail a diagnostic are flagged and published, never silently
  dropped.
- Bootstrap statistics are aligned by name, never by position.
