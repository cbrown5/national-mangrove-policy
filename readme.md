# Impact of national policies and laws on global mangrove deforestation

Code to support the paper. 

Pre-print: https://papers.ssrn.com/sol3/papers.cfm?abstract_id=5347386

CJ Brown 2026

Causal analysis of how national mangrove policies and protected areas (PAs)
affect mangrove deforestation across ~114 territories, 2001-2016. Aim 1
estimates the effect on the treated (ATT) of four national policies (cutting
restrictions, strict cutting restrictions, a national mangrove policy, a
wetland coordination mechanism), per epoch, with doubly-robust propensity
weighting and g-computation and a territory cluster bootstrap. Aim 2 estimates
the grid-scale PA effect by within-territory coarsened exact matching (CEM)
plus g-computation, including how it differs with and without cutting
restrictions, and then fits PA-specific effects and compares them across METT
management-effectiveness clusters. Companion analyses test leakage to
neighbouring territories, sensitivity to unmeasured confounding, and agreement
with expert-survey implementation scores. The full designs are in
`analysis/SPEC-AIM1.md` and `analysis/SPEC-AIM2.md`.

Readme written with Claude Code. 

A guide to where each analysis lives, what it reads, and what it writes. Results
are not recorded here — read them from `results/` and the per-analysis output
directories. The design rationale for each analysis is in the header comments of
its script.

## Repository layout

```
analysis/
  1_SCM.qmd, 1_SCM.R             DAG / adjustment sets (dagitty). qmd renders 1_SCM.html
  SPEC-AIM1.md                   spec for the national-policy analysis (Aim 1)
  SPEC-AIM2.md                   spec for the PA analysis (Aim 2)
  run_all_policies.R             driver: all four policies through att/analysis.R
  att/                           national-policy ATT script (parameterised by policy)
  att_<policy>/                  its outputs, one dir per policy
  sensitivity/                   unmeasured-confounding sensitivity script + helpers.R
  sensitivity_<policy>/          its outputs (cutting policies only)
  pa_cem/                        PA analysis: within-territory CEM + g-computation
  eez_adjacency/                 EEZ neighbour graph from the EEZ+land polygons
  leakage_adjacency/             leakage/spillover analysis (uses that graph)
  METT/                          management effectiveness vs PA-specific effects
  expert-survey/                 expert implementation scores vs per-territory ATTs
  love_plots_by_epoch.R          policy balance figures, one per policy
  love_plots_pa.R                PA balance figure (Fig S5)
  manuscript_figures.R           figs 1-3, S1, S4, S9 + unnumbered
  manuscript_fig_*.R             standalone manuscript figures
  manuscript_figure_data.R       CSVs of the values plotted in the main-text figures
  figures-for-presentations/     talk versions, not manuscript
data/                            analysis inputs; documented in data/README.md
results/                         published JSON + expert-survey CSVs
figures/                         manuscript figure output (figures/presentations/ for talks)
tests/                           simulation test of the PA workflow
archive/                         superseded workflows and outputs, kept for reference
figure-legends-paper.md          manuscript figure legends, in paper order
overview-flowchart.drawio.png    analysis workflow diagram (Fig S2, hand-drawn)
```

Policies: `cutting_restrict2`, `cutting_medium_high` (AKA strict cutting restrictions), `national_policy`, `coord2`.
Scripts that take a policy argument default to `cutting_restrict2`.

Data for analyses are derived from publicly available sources. Derived data are
available on request. The data files, their columns and provenance are
described in `data/README.md`.

All R scripts use paths relative to the repo root, so run everything from the
repo root (e.g. `Rscript analysis/att/analysis.R`). The `.qmd` files
use paths relative to their own folder, as Quarto renders from there.
`analysis/pa_cem/pa_status_year.R` expects the `mangrove-drivers-data` repo to
sit alongside this one.

## Where to find each analysis

### National-policy ATT

Script: `analysis/att/analysis.R <policy>`, or
`analysis/run_all_policies.R [policy ...]` for all four in sequence.

Reads `data/dat3.csv`. Writes `results/att_<policy>.json` and, in
`analysis/att_<policy>/`: `log.txt`, `by_epoch_effects.csv`,
`per_territory_effects.csv`, `bootstrap_draws.csv`, `balance_table.csv`,
`love_plot_<epoch>.png`. At the end of a run it also calls
`analysis/love_plots_by_epoch.R`, which writes `figures/love_<policy>.png`.

Bootstrap diagnostics: `analysis/att/check_draws.R <policy>` writes
`bootstrap_diagnostics.pdf` into the same policy directory.

### Sensitivity to unmeasured confounding

Script: `analysis/sensitivity/analysis.R <policy>`, for
`cutting_restrict2` and `cutting_medium_high` only. Pure helpers are in
`analysis/sensitivity/helpers.R`.

Reads `results/att_<policy>.json`,
`analysis/att_<policy>/bootstrap_draws.csv` and `data/dat3.csv`.
Writes `results/sensitivity_<policy>.json` and, in
`analysis/sensitivity_<policy>/`: `log.txt`, `evalue_table.csv`,
`tipping_points.csv`, `bias_adjusted_overall.csv`, `falsification.csv` (the
switcher-only territory-FE check), `frontier_plot.png`. With
`do_EVal_Check <- TRUE` it also writes `evalue_package_check.{csv,png}`.

The per-epoch version of the switcher falsification check is
`analysis/manuscript_fig_falsification_epoch.R` (Fig S11).

### Leakage / spillover

1. `analysis/eez_adjacency/build_adjacency.R` (run first) reads the Marine
   Regions EEZ + land union polygons (EEZ_land_union_v3_202003/, not currently
   in `data/`; see `data/README.md`), `data/dat3_ter1.csv` and `data/dat3.csv`;
   writes `adjacency_pairs.csv`, `adjacency_summary.csv`, `adjacency_matrix.csv`
   and `log_build_adjacency.txt` in `analysis/eez_adjacency/`.
   `analysis/eez_adjacency/plot_adjacency_map.R` draws `adjacency_map_world.png`
   and `adjacency_map.pdf` there for checking.
2. `analysis/leakage_adjacency/analysis.R <policy>` reads
   `analysis/eez_adjacency/adjacency_pairs.csv` and `data/dat3_ter1.csv`. Writes
   `results/leakage_adjacency_<policy>.json` and, in
   `analysis/leakage_adjacency/`: `log_<policy>.txt`, `panel_<policy>.csv`,
   `sensitivity_<policy>.csv`, `bootstrap_draws_<policy>.csv`,
   `leave_one_out_<policy>.csv`.

The old centroid-distance version is in `archive/leakage_check/` and is
superseded.

### Protected-area (PA) analysis

Script: `analysis/pa_cem/analysis.R` (~100 min).

Reads `data/dat3.csv`. Outputs are tagged by the `ver_tag` constant (currently
`-v1`). Writes `results/pa_cem-v1.json` and, in `analysis/pa_cem/`:
`log-v1.txt`, `by_epoch_effects-v1.csv`, `by_epoch_by_policy_effects-v1.csv`,
`bootstrap_draws-v1.csv`, `balance_table-v1.csv`. At the end of a run it calls
`analysis/love_plots_pa.R`, which writes `figures/figS5_love_pa.png`.

`analysis/pa_cem/covariates.qmd` documents the PA covariate choices and
renders to `covariates.html`. Its drift check stops the render if the
covariates, CEM bins or prior-loss construction differ from `analysis.R`.

`analysis/pa_cem/pa_status_year.R` reports the share of PAs with a recorded
designation year (reads the WDPA typology layer in `mangrove-drivers-data`);
writes `analysis/pa_cem/log_pa_status_year.txt`.

### PA-specific effects and METT

1. `analysis/pa_cem/pa_specific_effects.R` reads
   `data/dat3.csv` and `data/2024-10-09_METTs-clusters.csv`. Writes
   `log_pa_specific-v1.txt`, `pa_specific_effects-v1.csv` and
   `pa_effects_with_mett-v1.csv` in `analysis/pa_cem/`.
2. `analysis/METT/mett_cluster_effects.R` reads
   `analysis/pa_cem/pa_effects_with_mett-v1.csv`. Writes
   `mett_cluster_effects.csv`, `mett_stepwise_lrt_table.csv` and
   `log_mett_cluster_effects.txt` in `analysis/METT/`, and Fig S8
   (`figures/figS8_mett_pa_counts.png`).

### Expert survey

Script: `analysis/expert-survey/expert-survey-vs-ATT.R`.

Reads `data/jurisdiction_data.csv` (country crosswalk),
`data/2024-08-16_expert-survey-scores-countries_summary.csv` and
`analysis/att_<policy>/per_territory_effects.csv`. Writes
`results/expert-survey-vs-ATT_joined.csv`,
`results/expert-survey-vs-ATT_correlations.csv`,
`figures/figS13_expert_survey_vs_att.png` and `figures/expert-survey-vs-ATT.png`.

### Structural causal model

`analysis/1_SCM.qmd` (renders `1_SCM.html`) and `analysis/1_SCM.R` hold the DAG
and adjustment sets used to choose matching covariates.

### Tests

`tests/sim-pa-data.R` simulates a panel with a known PA effect and a known
confound, using the same column names as the real data (`tests/sim_dat3.csv`).
`tests/run-pa-analysis-on-sim.R` runs the real PA workflow against it
unmodified: it reads `analysis/pa_cem/analysis.R` as text, rewrites the
top-level config assignments (data path, epochs, output paths including the
love plot's, bootstrap budget), and checks every substitution so a renamed
config line stops the test rather than overwriting published results.

Outputs land in `tests/sim_run/` (`sim_result.json`, `recovery_check.csv`,
`balance_table-v1.csv`, `log-v1.txt`, `love_pa_sim.png`, `run_console.txt`, and
`analysis_on_sim.R`, the rewritten copy that actually ran).
`tests/make-test-figures.R` turns these into four figures in `tests/figures/`;
`tests/figures/README.md` explains each. Regenerate both after any change to
the workflow or the simulation.

## Figures for manuscript

Ordered by manuscript number (see `figure-legends-paper.md`). All write to
`figures/`; scripts are in `analysis/`.

| Manuscript | Script | File | Reads |
|---|---|---|---|
| Fig 1 map — DONE | `manuscript_figures.R` | `fig1_map.png` | `data/dat3.csv` |
| Fig 2 causal impacts by policy — DONE | `manuscript_figures.R` | `fig2_policy_att.png` | `results/att_<policy>.json` |
| Fig 3 PA effect by epoch and cutting restrictions | `manuscript_fig_pa_by_epoch.R` | `fig3_pa_by_epoch.png` | `pa_cem/by_epoch_by_policy_effects-v1.csv` |
| Fig 4 METT clusters (single panel) — DONE | `manuscript_fig_mett_clusters.R` | `fig4_mett_clusters.{png,pdf}` | `METT/mett_cluster_effects.csv`, `pa_effects_with_mett-v1.csv` |
| Fig S1 treated counts — DONE | `manuscript_figures.R` | `figS1_treated_counts.png` | `results/att_<policy>.json` |
| Fig S2 workflow diagram | none (drawn by hand) | `overview-flowchart.drawio.png` (repo root) | — |
| Fig S3 causal model | `1_SCM.qmd` (to revive) | — | — |
| Fig S4 love plots, policy — DONE | `manuscript_figures.R` | `figS4_love_policy.png` | `att_<policy>/balance_table.csv` |
| Fig S5 love plot, PA | `love_plots_pa.R` | `figS5_love_pa.png` | `pa_cem/balance_table-v1.csv` |
| Fig S6 METT locations | raw-data repo | — | — |
| Fig S7 PA treated counts | `manuscript_fig_s7_pa_counts.R` | `figS7_pa_treated_counts.png` | `data/dat3.csv` |
| Fig S8 PAs per METT cluster — DONE | `METT/mett_cluster_effects.R` | `figS8_mett_pa_counts.png` | `pa_effects_with_mett-v1.csv` |
| Fig S9 policy ATTs, log-ratio scale — DONE | `manuscript_figures.R` | `figS9_policy_lnratio.png` | `results/att_<policy>.json` |
| Fig S10 sensitivity, full — DONE | `manuscript_fig_s10_sensitivity.R` | `figS10_sensitivity.png` | `results/sensitivity_<policy>.json` |
| Fig S11 falsification by epoch | `manuscript_fig_falsification_epoch.R` | `figS11_falsification_by_epoch.png` | `data/dat3.csv` (refits the model) |
| Fig S12 loss trends by policy | `manuscript_fig_s12_loss_by_policy.R` | `figS12_loss_by_policy.png` | `data/dat3.csv` |
| Fig S13 expert survey vs ATT | `expert-survey/expert-survey-vs-ATT.R` | `figS13_expert_survey_vs_att.png` | see Expert survey |
| Fig S14 PA effect by epoch, log-ratio scale — DONE | `manuscript_fig_pa_by_epoch.R` | `figS14_pa_by_epoch_lnratio.png` | `pa_cem/by_epoch_by_policy_effects-v1.csv` |
| Sensitivity tipping points — DONE | `manuscript_figures.R` | `sensitivity_tipping_points.png` | `results/sensitivity_<policy>.json` |
| PA effect by cutting stratum, with SE comparison | `manuscript_figures.R` | `pa_interaction.png` | `results/pa_cem-v1.json` |
| Per-territory ATTs | `manuscript_figures.R` | `per_territory_att.png` | `att_cutting_restrict2/per_territory_effects.csv` |
| Love plots per policy, by epoch — DONE | `love_plots_by_epoch.R [policy ...]` | `love_<policy>.png` | `att_<policy>/balance_table.csv` |
| Expert survey vs ATT, scatter | `expert-survey/expert-survey-vs-ATT.R` | `expert-survey-vs-ATT.png` | see Expert survey |

`analysis/manuscript_figure_data.R` writes the values plotted in the main-text
figures (Figs 1-4, plus `sensitivity_tipping_points.png` and `pa_interaction.png`)
to `figures/data/`, one CSV per panel.

Presentation figures (not manuscript) are in
`analysis/figures-for-presentations/` and write to `figures/presentations/`:
`figures-for-presentations.R` (cutting medium-high ATT by epoch) and
`figures-pa-presentation.R` (PA effect by epoch, two-step build-up).

## Run order

```bash
Rscript analysis/run_all_policies.R                           # national-policy ATTs, ~15-20 min each
Rscript analysis/sensitivity/analysis.R cutting_restrict2
Rscript analysis/sensitivity/analysis.R cutting_medium_high
Rscript analysis/eez_adjacency/build_adjacency.R
Rscript analysis/leakage_adjacency/analysis.R <policy>        # once per policy
Rscript analysis/pa_cem/analysis.R                            # ~100 min
Rscript analysis/pa_cem/pa_specific_effects.R
Rscript analysis/METT/mett_cluster_effects.R
Rscript analysis/expert-survey/expert-survey-vs-ATT.R
Rscript analysis/manuscript_figures.R
Rscript analysis/manuscript_fig_s7_pa_counts.R
Rscript analysis/manuscript_fig_s10_sensitivity.R
Rscript analysis/manuscript_fig_pa_by_epoch.R
Rscript analysis/manuscript_fig_mett_clusters.R
Rscript analysis/manuscript_fig_falsification_epoch.R
Rscript analysis/manuscript_fig_s12_loss_by_policy.R
Rscript analysis/manuscript_figure_data.R
```

## License

Code is released under the MIT License; see `LICENSE`.
