# Specification — PROTECTED-AREA (PA) impact evaluation (Aim 2)

> Companion to `SPEC-AIM1.md` (the territory-level policy analysis). Aim 2
> works at the **grid / protected-area** scale. The implementation is:
>
> | Script | Role |
> |---|---|
> | `analysis/pa_cem/analysis.R` | Pooled and per-epoch PA effect, PA × policy interaction, territory cluster bootstrap |
> | `analysis/pa_cem/covariates.qmd` | Rendered documentation of the covariates and the analysis sample |
> | `analysis/pa_cem/pa_specific_effects.R` | One effect per protected area (2011), joined to METT |
> | `analysis/METT/mett_cluster_effects.R` | Do PA-specific effects differ by METT management-effectiveness cluster? |
> | `analysis/pa_cem/pa_status_year.R` | Share of PAs with a recorded designation year |

---

## 1. Research questions

**Primary:** the causal effect of **protected-area status (`PA`)** on mangrove
loss at the grid scale, for protected cells (ATT).

**Interaction (headline):** does the protection effect differ between
territories with and without **cutting restrictions (`cutting_restrict2`)**? We
report the PA effect within each `cutting_restrict2` stratum and the difference
between them (the interaction contrast). The same is reported for
`cutting_medium_high` as a secondary moderator.

**Secondary:** how the PA effect varies across epochs (2001, 2006, 2011, 2016).

**PA heterogeneity and management:** does the effect of protection vary between
individual PAs, and does that variation track METT management-effectiveness
clusters?

## 2. Design rationale

- **`PA` is time-constant.** `dat3.csv` has no implementation year, so a grid
  cell is protected or not for the whole panel. Staggered-adoption DiD and
  synthetic control are therefore not possible, and we estimate the effect
  independently at each epoch, plus a pooled estimate with an epoch fixed
  effect. `pa_status_year.R` quantifies the missing timing at source: 83% of
  the 2,868 WDPA protected areas in the data have a recorded `STATUS_YR`, and
  67% of those were designated in 1996 or later.
- **Confounding by placement.** PAs are not sited at random. The design adjusts
  for siting by **coarsened exact matching within territory**, which compares
  protected cells only with unprotected cells in the same territory and so
  absorbs every time-constant territory-level confounder, including the policy
  environment.
- **Matching + g-computation.** Outcome-model adjustment on the matched sample
  makes the estimator doubly robust.

## 3. Data and unit of analysis

- **Data file:** `data/dat3.csv` (grid scale), one row per
  `Type_MRG_PA_Grid` × year (1996–2016, 5 epochs).
- **Unit:** `Type_MRG_PA_Grid` (5×5 km grid × geomorphic typology × PA cell).
- **Nesting:** grid cells within typology polygons (`Type_MRG_PA`) within
  territories (`ISO_TER1`, 114). `Type_MRG_PA` never spans a territory or a
  `Class.x`, and no grid cell belongs to two polygons.
- **PA identity:** `PA_ID` is the WDPA id, parsed as the **fourth**
  underscore-delimited field of `Type_MRG_PA` (`"NA"` for unprotected cells).
  Lettered sub-parcels (a fifth field, A–E) are grouped under their shared WDPA
  id. `pa_specific_effects.R` asserts the parse (4 or 5 fields; `"NA"` for every
  `PA == 0` row; a bare integer for every `PA == 1` row).
- **Rows kept:** epochs 2001–2016 (1996 has no lag), rows with
  `(npixels_loss + npixels_stable) > 0`, a non-missing polygon lag, and complete
  cases on every placement covariate, loss covariate and both moderators. This
  leaves 296,052 grid-epoch rows (74,013 cells × 4 epochs) in 114 territories.

## 4. Treatment, moderators, outcome

**Treatment:** `PA` (0/1), grid level, time-constant.

**Moderators:** `cutting_restrict2` (headline) and `cutting_medium_high`
(secondary). Both are territory-level binaries that vary over epochs, so the
pooled interaction is identified partly from cross-territory contrasts and
partly from territories that changed status. They enter as `PA × moderator`
interactions in the outcome model, not as confounders.

**Outcome:** loss proportion per 5-year epoch, modelled as binomial counts:

```r
loss_prop <- npixels_loss / (npixels_loss + npixels_stable)
# outcome in the GLM: cbind(npixels_loss, npixels_stable)
```

**Lagged loss is measured at the typology polygon (`Type_MRG_PA`).** For each
polygon × year we pool pixels across the polygon's grid cells and take one ratio,
`sum(npixels_loss) / sum(npixels_loss + npixels_stable)` (not a mean of per-cell
ratios), lag it one epoch over the polygon's year series, and join it back to
every grid row in that polygon (`lag_loss_prop_poly`). The grid cell remains the
sampling and modelling unit.

## 5. Covariates

| Covariate | Design stage (CEM) | Outcome model |
|---|---|---|
| territory (`cluster_id` = `ISO_TER1`) | exact | — |
| `Class.x` (geomorphic typology) | exact | factor |
| `log10_citydist` | 3 equal-width bins | linear |
| `log10Area_1996_km2` | 3 equal-width bins | linear |
| prior loss | `prior_loss_cat`, exact | `lag_loss_prop_poly`, linear |
| `GDPPC_PPP_CI` | — | linear |
| `Relative_extent` | — | linear |
| `clumpy` | — | linear |

- **`prior_loss_cat`** is a 3-level factor built from `lag_loss_prop_poly`:
  `none` (lag = 0), and `low` / `high` split at the **median of the positive lag
  values** (computed over all rows of `dat3.csv` with a positive lag, before the
  epoch filter). We pre-bin it because the lag is heavily right-skewed, so CEM's
  equal-width coarsening would put almost every row in one bin.
- **Double use is deliberate.** `log10_citydist`, `log10Area_1996_km2`,
  `Class.x` and prior loss enter both stages. They drive both PA siting and
  loss; using them in both stages is the standard doubly-robust posture and
  costs efficiency, not consistency.
- **Not used:** `Worldbank_region` and `Government_type2` (territory-level,
  absorbed by within-territory matching); territory-level lagged loss (constant
  within every matched stratum); WGI, `coordination`, `national_policy` (not
  part of this specification); `PA` (the treatment).
- CEM cutpoints are derived from the placement-covariate list (every continuous
  placement covariate gets `cem_bins = 3`; factors get none), so a cutpoint
  cannot name a variable that is not in the matching formula.

## 6. Design stage — within-territory CEM

Per epoch, `MatchIt::matchit(method = "cem", estimand = "ATT")` with

```r
PA ~ cluster_id + log10_citydist + log10Area_1996_km2 + Class.x + prior_loss_cat
cutpoints = list(log10_citydist = 3, log10Area_1996_km2 = 3)
```

- MatchIt's `cem` ignores `exact=`, so the territory id and `Class.x` are entered
  as factor coarsening variables; CEM exact-matches factors. No matched stratum
  spans more than one territory.
- Territories without both arms in an epoch are dropped from that epoch before
  matching (107 of 114 territories contribute).
- Matching runs separately per epoch; the matched samples are stacked for the
  pooled model. 92–94% of protected grid cells are retained in each epoch
  (e.g. 2011: 28,406 of 30,407 treated, 36,079 of 43,311 controls).
- Balance (`cobalt::bal.tab`) is reported on the continuous placement
  covariates, before → after (max |SMD| ≈ 0.17–0.20 → 0.07–0.09 across
  epochs). Exact-matched factors balance to zero by construction. No
  subsampling is used.

## 7. Outcome stage — doubly-robust g-computation

On each matched sample, a CEM-weighted quasibinomial GLM:

```r
cbind(npixels_loss, npixels_stable) ~ PA * <moderator>
    + log10_citydist + log10Area_1996_km2 + Class.x
    + GDPPC_PPP_CI + Relative_extent + clumpy
    + lag_loss_prop_poly  [+ year_f in the pooled model]
glm(..., family = quasibinomial(), weights = <CEM weights>)
```

Effects are obtained with `marginaleffects::avg_comparisons(m, variables =
"PA", newdata = <treated rows of matched sample>, wts = "weights")`:

- **overall PA effect** — no `by`;
- **PA effect within each moderator stratum** — `by = <moderator>`, with strata
  selected by level value, never by position;
- **interaction contrast** — `by = <moderator>, hypothesis = difference ~
  sequential` (stratum 1 − stratum 0).
- **ATT** subset for treated units

Model fits:

| Fit | Data | Moderator | Reported |
|---|---|---|---|
| Per epoch | that epoch's matched sample | `cutting_restrict2` | overall PA effect only |
| Per epoch (descriptive) | that epoch's matched sample | `cutting_medium_high` | PA effect in each stratum (for the by-epoch presentation figure; not tested) |
| Pooled | stacked matched samples, `+ year_f` | `cutting_restrict2` | overall, both strata, interaction (headline) |
| Pooled | stacked matched samples, `+ year_f` | `cutting_medium_high` | both strata, interaction (secondary) |

**Two scales:**

- **Difference scale (percentage points) — headline.**
- **Log-ratio scale — secondary.** `comparison = "lnratioavg"`,
  i.e. `ln(mean(p1) / mean(p0))`, read as a risk ratio (null = 1). On this scale
  the interaction is a **ratio of risk ratios** (PA risk ratio with the policy ÷
  without it; below 1 means protection is proportionally more effective where
  the policy applies). Because `lnratioavg` reweights toward low-baseline cells,
  it is not a monotone transform of the difference scale and can disagree with
  it in sign.

## 8. Inference — territory cluster bootstrap

- Each replicate resamples the 114 territories with replacement and reruns the
  **whole pipeline**: CEM per epoch → per-epoch g-computation → pooled model
  (strata and interaction) → secondary moderator, on both scales. Refitting CEM
  inside each replicate propagates design-stage uncertainty.
- A territory drawn more than once gets a distinct `cluster_id` per draw, and
  `cluster_id` (not `ISO_TER1`) enters the CEM formula, so each copy is matched
  within itself.
- Territory resampling moves whole polygons intact, so it also covers the
  within-polygon correlation of grid cells (ICC ≈ 0.10, design effect ≈ 4.6).
- **Replicate count** is fixed at `n_boot = 1000` on `detectCores() - 4`
  cores (earlier runs sized it at run time from a timed probe replicate against
  a wall-clock budget). **The reported run used
  `n_boot = 1000`** (probe 49 s, 7 cores; 200/200 replicates usable). Seeds are
  `seq_len(n_boot) + 20260810`.
- Percentile 95% CIs; bootstrap SE = `sd` of the draws; two-sided p-value
  `2 * min(share <= 0, share >= 0)`. Statistics with fewer than 100 usable draws
  get no interval.
- Log-scale draws below `ln_degenerate_at = -5` are flagged (never dropped); a
  `ci_note` is attached if more than 2% are degenerate, and a degenerate point
  estimate is reported as NA.
- Every replicate returns a fixed-length, name-indexed statistic vector; a
  partly failed replicate contributes the statistics it produced.
- A check confirms CEM is refit inside the loop (matched-treated count varies
  across the first 20 replicates).
- Closed-form cluster-robust SEs (`vcov = ~ISO_TER1`) are computed for the
  point-estimate fits and reported alongside the bootstrap SE in
  `se_comparison`, with an IQR-based robust SD, for reference only. The
  percentile interval is the reported inference.

**Estimand.** ATT: the CEM-weighted, grid-cell-weighted effect of protection on
matched (well-supported) protected cells. Point estimates come from the
observed data; intervals come from the bootstrap.

## 9. PA-specific effects (`pa_specific_effects.R`)

One effect per protected area, **2011 epoch only** (contemporaneous with the
METT snapshot). No bootstrap.

1. Data preparation, polygon lag, `prior_loss_cat` and within-territory CEM are
   identical to `analysis.R`, restricted to 2011 (the lag is built from the full
   year series before filtering).
2. Outcome model, `glmmTMB` with a **betabinomial** family (glmmTMB has no
   quasi families) and CEM prior weights:

   ```r
   cbind(npixels_loss, npixels_stable) ~ PA
       + log10_citydist + log10Area_1996_km2 + Class.x
       + GDPPC_PPP_CI + Relative_extent + clumpy + lag_loss_prop_poly
       + (0 + PA | PA_ID_re)
   ```

   `PA_ID_re` is the WDPA id for protected cells and `"control"` for all
   controls, so each PA gets its own random deviation from the pooled PA effect.
   There is no moderator interaction in this model.
3. Per-PA outputs:
   - `effect_logodds` = fixed PA coefficient + the PA's BLUP (the scale used
     downstream); `effect_or = exp(effect_logodds)`;
   - `effect_logodds_se = sqrt(SE_fixed^2 + condSD_BLUP^2)` with ±1.96 SE limits;
   - `effect_pp`: predicted loss with PA = 1 minus PA = 0 for the PA's own
     matched treated cells, CEM-weighted mean, ×100;
   - sample-size and context columns (`n_grid_cells`, `n_polygons`,
     `n_parcels`, pixels, modal territory / class / policy flags,
     `spans_territories`).
4. **METT join:** `data/2024-10-09_METTs-clusters.csv`, latest assessment only
   (duplicate WDPA ids stop the script), inner-joined on `WDPA_ID`. Unmatched
   METT PAs are logged with the reason (no grid cells in `dat3`, or dropped by
   CEM). A descriptive Spearman correlation of cluster rank vs `effect_logodds`
   is logged.

Outputs: `pa_specific_effects-v1.csv` (all matched PAs),
`pa_effects_with_mett-v1.csv` (METT subset), `log_pa_specific-v1.txt`.

## 10. METT cluster model (`analysis/METT/mett_cluster_effects.R`)

Stage 2 of a two-stage analysis. Input: `pa_effects_with_mett-v1.csv` (141 PAs,
38 territories; Low = 14, Medium = 62, High = 65).

- **Response:** `effect_logodds` (negative = protection reduces loss).
- **Model:** Gaussian `glmmTMB` with a territory random intercept and
  **inverse-variance weights** `prec_w = 1 / effect_logodds_se^2`. A residual
  variance is still estimated, absorbing between-PA variation beyond estimation
  error.
- **Models:**
  - `M0`: `effect_logodds ~ 1 + (1 | ISO_TER1)`
  - `M1`: `effect_logodds ~ cluster_name + (1 | ISO_TER1)` — primary (reference = Low)
  - `M3`: `effect_logodds ~ cluster_name + cutting_restrict2 + (1 | ISO_TER1)`
  - `M4`: `effect_logodds ~ cluster_name * cutting_restrict2 + (1 | ISO_TER1)`
- **Tests:** LRT of `M1` vs `M0`; a backward stepwise LRT table
  `M4 → M3 → M1 → M0` (`mett_stepwise_lrt_table.csv`).
- **Reported quantities:** model-implied effect per cluster from `M1` for an
  average territory (log-odds and odds ratio, ±1.96 SE;
  `mett_cluster_effects.csv`), and the High-vs-Low odds ratio.
- **Sensitivity fits:** unweighted `M1`; PAs with ≥ 5 matched grid cells (least
  shrunk); within-territory only (territories with more than one cluster
  present); continuous METT total score (`scale(mett_total_score)`) in place of
  the cluster.
- **Caveat:** stage-1 BLUPs are shrunk toward the mean, hardest for small PAs,
  which biases cluster contrasts toward zero.
- Figure S8 (`figures/figS8_mett_pa_counts.png`): PAs and territories per
  cluster.

## 11. Outputs of `analysis.R`

In `analysis/pa_cem/` (all with the `-v1` suffix): `log-v1.txt`,
`by_epoch_effects-v1.csv`, `by_epoch_by_policy_effects-v1.csv` (per-epoch ×
`cutting_medium_high` strata, descriptive), `bootstrap_draws-v1.csv`,
`balance_table-v1.csv` (per epoch × covariate, territory dummies dropped). The
faceted love plot is drawn via `analysis/love_plots_pa.R`.

**`results/pa_cem-v1.json`** (`auto_unbox = TRUE, pretty = TRUE, digits = 8,
na = "null"`, re-parsed as a check):

```jsonc
{
  "workflow", "approach", "unit_of_analysis", "treatment": "PA",
  "estimand", "outcome_scale",
  "inference": {"method", "n_boot_requested", "n_boot_succeeded",
                "replicate_seconds", "wall_minutes", "ci_type", "ci_level",
                "cluster_unit", "n_clusters", "note"},
  "overall_pa_effect":   {"estimate", "se", "ci_low", "ci_high", "p_value"},
  "pa_effect_by_cutting": {"no_restriction", "with_restriction", "interaction_diff"},
  "pa_effect_log_ratio":  {"overall", "no_restriction", "with_restriction",
                           "ratio_of_risk_ratios", "interpretation_note"},
  "bootstrap_effects": {<statistic>: {"estimate", "se", "ci_low", "ci_high",
                        "p_value", "n_boot_used", "ci_note", "frac_degenerate"}},
  "se_comparison": [{"statistic", "se_clusterrobust", "se_bootstrap",
                     "se_bootstrap_robust", "inflation", "sd_outlier_driven"}],
  "effect_interpretation",
  "by_epoch": [{"epoch", "estimate", "se", "ci_low", "ci_high", "p_value",
                "n_boot_used", "se_clusterrobust", "ratio", "ratio_ci_low",
                "ratio_ci_high", "ratio_ci_note", "smd_before", "smd_after",
                "n_treated_matched", "n_pa_matched"}],
  "secondary_pa_x_cutting_medium_high": {"interaction_diff", "ratio_of_risk_ratios"},
  "n_units", "n_treated", "n_pa_matched", "n_pa_available", "n_pa_matched_by_epoch",
  "matching_summary", "balance_notes", "caveats", "robustness_notes"
}
```

Difference-scale blocks are in percentage points with bootstrap inference.

## 12. Sign convention

**A NEGATIVE estimate means protection REDUCES loss.** For the interaction, a
negative difference means the loss-reducing effect of protection is larger where
the policy also applies.

## 13. Caveats

- Identification rests on selection on observables for PA siting within
  territory; unmeasured siting drivers (accessibility, tenure, enforcement)
  could bias the estimate.
- `PA` is time-constant, so this is a matched comparison per epoch, not a DiD.
  Some PAs were designated during the study period, so early epochs include loss
  from before designation.
- CEM discards unmatched cells; the estimand is the ATT over matched protected
  cells.
- A lagged dependent variable can absorb part of a persistent protection effect.
- The outcome model weights grid cells equally within a stratum (a cell-weighted
  ATT), so large polygons influence the fit more than small ones.
- The two scales can disagree; the difference scale is the headline.
