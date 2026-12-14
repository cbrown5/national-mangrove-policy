# Data files

Metadata for the inputs in `data/`. Dimensions, types, ranges and levels were
read from the files themselves. Column meanings come from the scripts that use
them, `analysis/1_SCM.qmd`, `analysis/SPEC-AIM1.md`, `analysis/SPEC-AIM2.md` and
`analysis/pa_cem/covariates.qmd`. 

All script paths are relative to the repo root, which is where the R scripts
are run from.

| File | One row = | Rows x cols | Read by |
|---|---|---|---|
| `dat3.csv` | grid cell x epoch | 370,070 x 33 | the policy ATT, sensitivity, PA, adjacency and figure scripts |
| `dat3_ter1.csv` | territory x epoch | 570 x 19 | `eez_adjacency/build_adjacency.R`, `leakage_adjacency/analysis.R` |
| `2024-08-16_expert-survey-scores-countries_summary.csv` | country | 71 x 8 | `expert-survey/expert-survey-vs-ATT.R` |
| `2024-10-09_METTs-clusters.csv` | METT assessment of one PA | 150 x 44 | `pa_cem/pa_specific_effects.R` |
| `jurisdiction_data.csv` | data-analysis unit (country or territory) | 125 x 14 | `expert-survey/expert-survey-vs-ATT.R` |
| `EEZ_land_union_v3_202003/` | EEZ + land polygon | not present | `eez_adjacency/build_adjacency.R` |

Shared conventions:

- **Epochs.** `year` takes the values 1996, 2001, 2006, 2011 and 2016. Each is
  the start year of a 5-year epoch (the PA by-epoch figure labels it "Epoch
  (start year)"). The analyses drop 1996 because it has no prior epoch to lag.
- **Territory key.** `ISO_TER1` is a 3-letter ISO code for the territory. There
  are 114 territories. Overseas territories have their own code (e.g. GUF, MTQ).
- **Missing values** are written as the literal string `NA` in all CSVs.
- **Sign convention** in all outputs: a negative effect means less loss.

---

## dat3.csv

The main analysis input. A balanced panel of mangrove grid cells: 74,014 cells
x 5 epochs = 370,070 rows. Cells nest in typology polygons (`Type_MRG_PA`,
8,214), which nest in territories (`ISO_TER1`, 114).

The file is 127 MB and is git-ignored (over GitHub's 100 MB limit).

**Provenance:** The typology polygon IDs were built from a
typology x WDPA intersection. Where the loss, area, city-distance, clumpiness,
GDP, governance and policy values came from is not recorded in the code.

**Read by:**

- `analysis/att/analysis.R` (run for each policy, also via `analysis/run_all_policies.R`)
- `analysis/sensitivity/analysis.R`
- `analysis/pa_cem/analysis.R`
- `analysis/pa_cem/pa_specific_effects.R`
- `analysis/pa_cem/pa_status_year.R`
- `analysis/pa_cem/covariates.qmd` (as `../../data/dat3.csv`)
- `analysis/eez_adjacency/build_adjacency.R` and `plot_adjacency_map.R` (uses `ISO_TER1`, `X`, `Y`)
- `analysis/manuscript_figures.R`, `manuscript_figure_data.R`,
  `manuscript_fig_s7_pa_counts.R`, `manuscript_fig_s12_loss_by_policy.R`,
  `manuscript_fig_falsification_epoch.R`

`tests/sim-pa-data.R` writes `tests/sim_dat3.csv` with the same columns in the
same order. Its filler values for unused columns are not a guide to their
meaning.

**Missing values:**

- `WGI_after_corrected` is `NA` for all rows of 17 territories (17,960 rows):
  ATG, BHS, BRN, CIV, COD, COG, EGY, FSM, GMB, IRN, SLB, STP, TTO, TWN, VCT,
  VEN, YEM. No current analysis uses this column.
- `ln_loss` is `NA` in 10 rows, the rows where `rate_loss_human` is negative.
- In the ID strings, the WDPA field is the text `NA` for unprotected polygons
  (e.g. `Delta_30028_8348_NA`). This is a code, not a missing value.
- No other column has missing values.

**Derived relationships** (checked against the data):

- One mangrove pixel is 0.0009 km2 (a 30 m pixel). `Area_1996_km2 = 0.0009 *
  npixels` and `loss_human_km2 = 0.0009 * npixels_loss`. The pixel counts are
  therefore not always whole numbers.
- `npixels_stable = max(npixels - npixels_loss, 0)`, computed per epoch against
  the 1996 extent (not cumulative). In 12 rows `npixels_loss > npixels`, so
  `npixels_stable` is 0.
- The outcome used in every analysis is `loss_prop = npixels_loss /
  (npixels_loss + npixels_stable)`, fitted as `cbind(npixels_loss,
  npixels_stable)`. Rows with a zero denominator are dropped.
- `cutting_restrict2 = (cutting_restrict != "0")`,
  `cutting_medium_high = cutting_restrict %in% c("2", "3A", "3B")`,
  `coord2 = (coordination >= 1)`, `Government_type2 = (Government_type == "Federal")`.
- `log10_citydist = log10(max(citydist_mean, 0.001))`. 5,495 rows have a city
  distance of 0 and are floored at -3.
- `log10Area_1996_km2 = log10(max(Area_1996_km2, 1e-10))`. 5 rows have zero
  area and are floored at -10.
- `ln_area = log(Area_1996_km2 + 1e-8)`.

**Scale of each variable.** Constant within a grid cell across years: IDs, `PA`,
`Class.x`, `X`, `Y`, `Area_1996_km2`, `npixels`, `citydist_mean`, `clumpy` and
their logs. Constant within a territory and year: the policy variables,
`GDPPC_PPP_CI`, `WGI_after_corrected`, `Relative_extent`, `Worldbank_region`,
`Government_type`. Of these, only the policy variables change between years.
`GDPPC_PPP_CI` and `WGI_after_corrected` hold one value per territory for the
whole panel.

### Columns

| Column | Type | Units / coding | Description |
|---|---|---|---|
| `Type_MRG_PA_Grid` | chr | `<Type_MRG_PA>_g<grid id>` | Grid cell ID: the unit of analysis. A 5 x 5 km grid cell x geomorphic typology x PA cell (SPEC-AIM2). Every cell has all 5 years. |
| `Type_MRG_PA` | chr | `<Class>_<MRG id>_<territory id>_<WDPA id>`, plus an optional 5th field, a sub-parcel letter A to E (8,875 rows) | Typology x PA polygon. The 4th field is the WDPA ID (`NA` if unprotected). `pa_specific_effects.R` parses it positionally to join METT data. Meaning of the "MRG id" field: grid IDs |
| `year` | int | 1996, 2001, 2006, 2011, 2016 | Start year of the 5-year epoch. |
| `PA` | int | 0/1 | 1 = grid cell is inside a protected area. Time-constant: there is no year of designation. Treatment in the PA analysis; a loss covariate in the policy ATT. 152,060 protected rows, 218,010 unprotected. |
| `WGI_after_corrected` | num | -1.99 to 2.01 | Governance quality score ("WGI"), one value per territory. Deliberately not used as a covariate (overcontrol; see `sensitivity/analysis.R`).  |
| `GDPPC_PPP_CI` | num | 1,534 to 138,172 | GDP per capita, PPP-adjusted, one value per territory. Uptake covariate in the policy ATT; loss covariate in the PA analysis. |
| `cutting_restrict` | chr | `0`, `1`, `2`, `3A`, `3B` | Level of national restriction on mangrove cutting, by territory and year. `0` = none. `2`, `3A`, `3B` are grouped as "medium-to-high". |
| `cutting_restrict2` | int | 0/1 | Any cutting restriction (`cutting_restrict != "0"`). Default policy for the ATT; moderator in the PA analysis. |
| `cutting_medium_high` | int | 0/1 | Medium-to-high (strict) cutting restriction (`cutting_restrict` in 2, 3A, 3B). |
| `national_policy` | int | 0/1 | Territory has a national mangrove policy in that epoch. |
| `Relative_extent` | num | -0.39 to 14.54 | Mangrove extent relative to national land area (1_SCM.qmd), one value per territory. Uptake covariate. The values look log-transformed (a single negative value, TGO)|
| `Worldbank_region` | chr | 6 levels: East Asia & Pacific, Latin America & Caribbean, Middle East & North Africa, North America, South Asia, Sub-Saharan Africa | World Bank region of the territory. Uptake covariate. |
| `Government_type` | chr | Federal, Unitary independent, Not fully independent | Government type. Not used directly; see `Government_type2`. "Not fully independent" covers overseas territories (e.g. GUF, PRI, GUM). |
| `citydist_mean` | num | km, 0 to 7,948 | Distance to the nearest city, in km (covariates.qmd). 0 = cell contains a city, mean over mangrove cells |
| `coordination` | int | 0, 1, 2, 3 | Level of cross-agency coordination on mangrove management. SPEC-AIM1: level 1 is weak coordination (any wetland mechanism); level 2 is mangrove-specific |
| `Class.x` | chr | Delta, Estuary, Lagoon, OpenCoast | Geomorphic mangrove typology class. Placement covariate in the PA analysis.  |
| `ISO_TER1` | chr | ISO 3166-1 alpha-3 | Territory code (114 values). Policy is assigned at this level, and the bootstrap resamples clusters at this level. |
| `rate_loss_human` | num | -4.38 to 5.67 | Not used by any current script. `loss_human_km2 / Area_1996_km2` in 1996.  |
| `loss_human_km2` | num | km2, 0 to 9.11 | Human-driven mangrove loss in the cell in the epoch (`0.0009 * npixels_loss`).  |
| `clumpy` | num | index, -1 to 1 | Spatial aggregation (clumpiness) of mangrove patches in the cell; 1 = maximally clumped. 10 rows sit at -1. Loss covariate. |
| `Area_1996_km2` | num | km2, 0 to 24.94 | Mangrove area in the cell in 1996 (the baseline extent). Loss covariate in the policy ATT. |
| `X` | num | decimal degrees, -180 to 180 | Longitude of the cell. `build_adjacency.R` uses it as longitude for great-circle distances. Cell centroid |
| `Y` | num | decimal degrees, -38.9 to 32.4 | Latitude of the cell (as for `X`). |
| `ln_loss` | num | log | Not used. Equals `log(1e-8)` when there is no loss, otherwise `log(rate_loss_human)`; `NA` when `rate_loss_human < 0`. |
| `ln_area` | num | log km2 | Not used. `log(Area_1996_km2 + 1e-8)`. |
| `loss_pa` | int | 0/1 | Not used. 1 when the cell had any loss in the epoch (matches `npixels_loss > 0` except for the 10 rows with negative `rate_loss_human`). It does not mean "loss inside a PA" (it is 1 in 26,892 unprotected rows). |
| `Government_type2` | int | 0/1 | 1 = Federal government. Uptake covariate in the policy ATT. |
| `npixels_loss` | num | 30 m pixels | Mangrove pixels lost to human drivers in the epoch. Numerator of the outcome. |
| `npixels` | num | 30 m pixels | Mangrove pixels in the cell in 1996 (`Area_1996_km2 / 0.0009`). Used in the PA-count figure (S7). |
| `npixels_stable` | num | 30 m pixels | Pixels not lost in the epoch: `max(npixels - npixels_loss, 0)`. Second column of the binomial outcome. |
| `coord2` | int | 0/1 | Any coordination mechanism (`coordination >= 1`). Policy for the ATT; its 2001 epoch is dropped (only 5 treated territories). |
| `log10_citydist` | num | log10 km, -3 to 3.90 | `log10` of `citydist_mean`, floored at 0.001 km. Loss covariate in the ATT; placement and loss covariate in the PA analysis. |
| `log10Area_1996_km2` | num | log10 km2, -10 to 1.40 | `log10` of `Area_1996_km2`, floored at 1e-10. Placement and loss covariate in the PA analysis. |

---

## dat3_ter1.csv

`dat3.csv` aggregated to territory x epoch: 114 territories x 5 epochs = 570
rows. Checked against `dat3.csv`: the pixel counts, `loss_human_km2` and
`Area_1996_km2` are sums over the territory's grid cells, `citydist_mean` and
`clumpy` are unweighted means over grid cells, and the policy and territory
covariates are the same values as in `dat3.csv`. 

**Read by:** `analysis/eez_adjacency/build_adjacency.R` (the list of analysis
territories only) and `analysis/leakage_adjacency/analysis.R` (outcome pixel
counts, `ISO_TER1`, `year` and the policy columns).

**Missing values:** `WGI_after_corrected` is `NA` for the same 17 territories as
in `dat3.csv` (85 rows). Nothing else is missing.

| Column | Type | Units / coding | Description |
|---|---|---|---|
| `ISO_TER1` | chr | ISO alpha-3 | Territory (same 114 as `dat3.csv`). |
| `year` | int | 1996 to 2016, 5 values | Epoch start year. |
| `loss_human_km2` | num | km2, 0 to 501.5 | Sum of grid-cell loss. |
| `Area_1996_km2` | num | km2, 0.12 to 32,220 | Sum of 1996 mangrove area. |
| `cutting_restrict` | chr | `0`, `1`, `2`, `3A`, `3B` | As in `dat3.csv`. |
| `cutting_restrict2` | int | 0/1 | As in `dat3.csv`. |
| `cutting_medium_high` | int | 0/1 | As in `dat3.csv`. |
| `national_policy` | int | 0/1 | As in `dat3.csv`. |
| `coord2` | int | 0/1 | As in `dat3.csv`. |
| `GDPPC_PPP_CI` | num | 1,534 to 138,172 | As in `dat3.csv`. |
| `WGI_after_corrected` | num | -1.99 to 2.01 | As in `dat3.csv`. |
| `Relative_extent` | num | -0.39 to 14.54 | As in `dat3.csv`. |
| `Worldbank_region` | chr | 6 levels | As in `dat3.csv`. |
| `Government_type2` | int | 0/1 | 1 = Federal. |
| `citydist_mean` | num | km, 1.5 to 7,348 | Mean over the territory's grid cells of `citydist_mean`. |
| `coordination` | int | 0 to 3 | As in `dat3.csv`. |
| `clumpy` | num | 0.49 to 0.95 | Mean over grid cells of `clumpy`. |
| `npixels_stable` | num | 30 m pixels | Sum over grid cells. |
| `npixels_loss` | num | 30 m pixels | Sum over grid cells. |

---

## 2024-08-16_expert-survey-scores-countries_summary.csv

Country-level summary of an expert survey that scored how well each national
policy is implemented. The expert-survey figure legend in `figure-legends-paper.md` gives the scale: 1 to 3, where 3 is
high implementation effectiveness. 

**One row = country** (71 rows, including one placeholder row named `DELETE`,
which the script drops). Countries are keyed by name, not ISO code.

**Read by:** `analysis/expert-survey/expert-survey-vs-ATT.R`, which joins the
file to `jurisdiction_data.csv` by name (recoding "Trinidad and Tobago" to
"Trinidad & Tobago") and then to the per-territory ATTs. The script uses
`desktop`, `specific_policy`, `cutting_restrict`, `coord` and `n`. The `_med`
columns are not used.

**Missing values:** `NA` where no score was given for that policy (23 to 32 rows
per policy). Australia and Barbados have no scores at all.

| Column | Type | Units / coding | Description |
|---|---|---|---|
| `desktop` | chr | country name | Country name. Desktop review of policies|
| `specific_policy` | num | 1 to 3 | Implementation score for a specific national mangrove policy. Compared with the `national_policy` ATT. Looks like a mean over respondents (takes values like 2.29) |
| `cutting_restrict` | num | 1 to 3 | Implementation score for cutting restrictions. Compared with the `cutting_restrict2` and `cutting_medium_high` ATTs. Mean over respondents |
| `coord` | num | 1 to 3 | Implementation score for coordination mechanisms. Compared with the `coord2` ATT. Mean over respondents|
| `specific_policy_med` | num | 1 to 3 | Median of `specific_policy` Not used. |
| `cutting_restrict_med` | num | 1 to 3 | Median of `cutting_restrict`. Not used. |
| `coord_med` | num | 1 to 3 | Median of `coord`|
| `n` | int | count, 1 to 20 | The number of respondents for the country.  Carried into the joined output. |

---

## 2024-10-09_METTs-clusters.csv

Management Effectiveness Tracking Tool (METT) assessments for protected areas
with mangroves, with each PA assigned to a Low / Medium / High
management-effectiveness cluster.

**One row = one METT assessment of one PA.** 150 rows, one per `WDPA_ID` (no
duplicates); all rows have `latest == TRUE`. 44 columns (one data row has 45
fields; see below).

**Read by:** `analysis/pa_cem/pa_specific_effects.R`. It keeps `latest == TRUE`,
renames `PA_ID` to `mett_pa_code`, joins to the per-PA effects on `WDPA_ID`, and
writes `pa_effects_with_mett-v1.csv` (then used by
`analysis/METT/mett_cluster_effects.R` and
`analysis/manuscript_fig_mett_clusters.R`). Columns used: `WDPA_ID`, `cluster`,
`cluster_name`, `Total_Score`, `PA_ID`, `PA_Name`, `PA_Designation`,
`IUCN_Category`, `Country`, `ISO3`, `Year_Assessment`, `mangrove_2016_area_ha`,
`latest`. The item columns are not used.

**Missing values:** no `NA` or empty cells. Missing information is coded
inside the values instead: `Year_Assessment = 0` with date `1/01/2000` (17 rows), and `IUCN_Category` /
`PA_Designation` values `Not Reported` or `N/A`.

**Known problems in the file** (not fixed, flagged for the data owner):
- Some text fields have Latin-1 accented characters (e.g. Portuguese and
  Spanish designations).

| Column | Type | Units / coding | Description |
|---|---|---|---|
| `Assessment_ID` | int | ID | Assessment identifier. |
| `Total_Score` | int | 0 to 91 | Total METT score (not the row sum of the items here). |
| `X1_Legal_Status` ... `X27_Condition_Assessment` | int | mostly 0 to 3; see problems above | 25 METT questionnaire items, named by item number and topic (items 2 and 13 are absent). Not used. |
| `mett` | int | 1 or 3 | 115 rows = 3, 35 rows = 1. |
| `PAME_ID` | int | ID, 0 to 49,982 | PAME record ID. 54 rows are 0. |
| `WDPA_ID` | int | WDPA ID | Protected area ID; join key to the 4th field of `Type_MRG_PA` in `dat3.csv`. |
| `Country` | chr | name | Country. |
| `ISO3` | chr | ISO alpha-3 | Country code (one bad value, see above). |
| `PA_ID` | chr | `<ISO3>_<code>`, e.g. `BHS_LITT` | Short PA code. Not the WDPA ID. |
| `PA_Name` | chr | | Short PA name. |
| `PA_Full_Name` | chr | | Full PA name. |
| `PA_Designation` | chr | free text | Designation type (National Park, Marine Reserve, ...). |
| `IUCN_Category` | chr | I, IA, IB, II, III, IV, V, VI, N/A, Not Reported | IUCN management category. |
| `Date_Assessment` | chr | d/mm/yyyy | Assessment date. |
| `Year_Assessment` | int | 2003 to 2017; 0 = unknown | Assessment year. |
| `date` | chr | d/mm/yyyy | Identical to `Date_Assessment`. |
| `latest` | logi | TRUE | Latest assessment for the PA (all TRUE in this file). |
| `mangrove_2016_area_ha` | num | ha, 0 to 278,200 | Mangrove area in the PA in 2016. 72 rows are 0. |
| `cluster` | int | 1, 2, 3 | Cluster number: 1 = Low (17 PAs), 2 = High (67), 3 = Medium (66). |
| `cluster_name` | chr | Low, Medium, High | Management-effectiveness cluster; the covariate of interest in the METT analysis. |

---

## jurisdiction_data.csv

Maps data-analysis unit names to territory and sovereign ISO
codes, with some territory attributes.

**One row = data-analysis unit** (`DA_NAME`, 125 rows). Rows 116 to 125 are
overseas territories and the Netherlands added at the end, with blank
`WB_CODE`, `TERRITORY1` and `SOVEREIGN1` and `NA` for region and government
type.

**Read by:** `analysis/expert-survey/expert-survey-vs-ATT.R`, which uses only
`ISO_TER1_modified` and `Country`. In `ISO_TER1_modified` overseas territories
are rolled up to their sovereign (e.g. GUF, MTQ, GLP, MYT, ATF, WLF -> FRA;
BES -> NLD; AIA -> GBR), so several rows collapse to one country. Note that
`dat3.csv` keeps ATF, BES, GLP, GUF, MTQ and WLF as separate territories.

**Missing values:** `NA` in `ISO_SOV1` (1 row), `Notes` (all rows),
`Worldbank_region` and `Government_type` (9 rows), and
`Median_fisher_days_yr_km2` (54 rows). Empty strings in `WB_CODE`, `TERRITORY1`
and `SOVEREIGN1` for rows 116 to 125.

| Column | Type | Units / coding | Description |
|---|---|---|---|
| (unnamed) | int | 1 to 125 | Row number written by R. |
| `DA_NAME` | chr | name | Data-analysis unit name. |
| `WB_CODE` | chr | 3-letter code | Code for the unit. Blank for rows 116 to 125. |
| `TERRITORY1` | chr | name | Territory name, as in the EEZ layer (has a typo, "American Smoa"). |
| `ISO_TER1` | chr | ISO alpha-3 | Territory code, matching `ISO_TER1` in `dat3.csv`. |
| `SOVEREIGN1` | chr | name | Sovereign state name. |
| `ISO_SOV1` | chr | ISO alpha-3 | Sovereign state code. |
| `Notes` | logi | all `NA` | Empty. |
| `ISO_TER1_modified` | chr | ISO alpha-3 | `ISO_TEsR1` with overseas territories rolled up to the sovereign. Join key used by the expert-survey script (117 unique values). |
| `Country` | chr | name | Country name used to match `desktop` in the expert survey. |
| `Worldbank_region` | chr | 7 levels (the 6 in `dat3.csv` plus Europe & Central Asia) | World Bank region. |
| `Government_type` | chr | Federal, Unitary independent, Not fully independent | Government type. |
| `Relative_extent` | num | -0.39 to 15,433 | Same as `dat3.csv` for 108 of the 114 shared territories. Very different (224 to 15,433) for the other 6 (ATF, BES, GLP, GUF, MTQ, WLF); Curacao and Mayotte (not in `dat3.csv`) are also above 300. Not used. |
| `Median_fisher_days_yr_km2` | int | fisher-days / yr / km2 | Median fishing effort. Not used anywhere. |

---

## EEZ_land_union_v3_202003/ (not currently in `data/`)

Marine Regions "EEZ + land union" polygons, version 3 (2020-03). `build_adjacency.R` reads
`data/EEZ_land_union_v3_202003/EEZ_Land_v3_202030.shp` and uses the attributes
`ISO_TER1`, `POL_TYPE`, `UNION` and `AREA_KM2`. It keeps only
`POL_TYPE == "Union EEZ and country"` polygons and dissolves features by
`ISO_TER1`.

**One row = EEZ + land polygon.** Download it from Marine Regions before
running `analysis/eez_adjacency/build_adjacency.R`.

**Read by:** `analysis/eez_adjacency/build_adjacency.R` only. Its outputs
(`analysis/eez_adjacency/adjacency_*.csv`) are what the leakage analysis reads.

---

## External: sibling repo `mangrove-drivers-data`

`analysis/pa_cem/pa_status_year.R` expects the repo `mangrove-drivers-data` to
sit next to this one and reads

```
../mangrove-drivers-data/Shared/Data/WDPA-typology/WDPA/typology_wdpa.gpkg
```

This is the typology x WDPA intersection that the `Type_MRG_PA` IDs in
`dat3.csv` were built from. The script reads only the attributes
`Type_MRG_PA`, `WDPAID` and `STATUS_YR` (year of PA designation; 0 or `NA`
means not reported) to count how many PAs have a recorded designation year.
The geometry (~1 GB) is not loaded. 
