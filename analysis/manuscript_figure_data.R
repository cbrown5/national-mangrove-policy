## Source data for the main-text figures, as CSV
##
## One CSV per figure panel, holding exactly the values each figure draws. The
## data prep mirrors the figure scripts line for line, so a value here is the
## value plotted; if a figure script changes what it reads or how it filters,
## change the matching block here too.
##
##   Fig 1  analysis/manuscript_figures.R           fig1_policy_status.csv
##   Fig 2  analysis/manuscript_figures.R           fig2_policy_att.csv
##   --     analysis/manuscript_figures.R           pa_interaction_a_pa_by_cutting.csv, pa_interaction_b_se_comparison.csv (pa_interaction.png, not in the paper)
##   --     analysis/manuscript_figures.R           sensitivity_bias_adjusted.csv, sensitivity_tipping_points.csv (sensitivity_tipping_points.png)
##   Fig 3  analysis/manuscript_fig_pa_by_epoch.R   fig3_pa_by_epoch.csv (fig3_pa_by_epoch.png)
##   Fig 4  analysis/manuscript_fig_mett_clusters.R fig4a_mett_cluster_effects.csv, fig4b_mett_pa_effects.csv
##
## Run:  Rscript analysis/manuscript_figure_data.R
## Out:  figures/data/*.csv

suppressPackageStartupMessages({
    library(jsonlite)
    library(dplyr)
})

OUTDIR <- "figures/data"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a)) b else a

write_out <- function(d, name) {
    f <- file.path(OUTDIR, name)
    write.csv(d, f, row.names = FALSE)
    message(sprintf("Wrote %-32s %4d rows", name, nrow(d)))
}

POLICIES <- c(
    "cutting_restrict2",
    "cutting_medium_high",
    "national_policy",
    "coord2"
)
POL_LAB <- c(
    cutting_restrict2 = "Any cutting restriction",
    cutting_medium_high = "Strict cutting restriction",
    national_policy = "Mangrove-specific policy",
    coord2 = "Coordination mechanism"
)

pol <- lapply(POLICIES, function(p) {
    fromJSON(paste0("results/", paste0("att_", p, ".json")))
})
names(pol) <- POLICIES
pa <- fromJSON(paste0("results/", "pa_cem-v1.json"))

## Same rule the figures use to colour a point.
direction <- function(lo, hi) {
    ifelse(
        hi < 0,
        "reduced loss",
        ifelse(lo > 0, "increased loss", "includes zero")
    )
}

## A null in the JSON (degenerate counterfactual) becomes NA rather than
## dropping the element.
num <- function(v) vapply(v, function(z) if (is.null(z)) NA_real_ else z, 0)

# ---------------------------------------------------------------------------
# Fig 1. Policy status by territory, final epoch (2016)
# ---------------------------------------------------------------------------
## Territories only. Countries the map draws as "No mangroves" are those absent
## from this table.
dat <- read.csv("data/dat3.csv", stringsAsFactors = FALSE)
status <- dat |>
    filter(year == 2016) |>
    group_by(ISO_TER1) |>
    summarise(
        across(all_of(POLICIES), ~ as.integer(max(.x, na.rm = TRUE) > 0)),
        .groups = "drop"
    ) |>
    rename(iso3 = ISO_TER1)
write_out(status, "fig1_policy_status.csv")

# ---------------------------------------------------------------------------
# Fig 2. Policy ATTs, per epoch and pooled
# ---------------------------------------------------------------------------
## The figure plots the pp columns; the ratio columns are the % change quoted
## in the text, (ratio - 1) x 100.
eff <- bind_rows(lapply(POLICIES, function(p) {
    be <- pol[[p]]$by_epoch
    ov <- pol[[p]]$overall_effect
    bind_rows(
        data.frame(
            policy = p,
            policy_label = POL_LAB[[p]],
            epoch = as.character(be$epoch),
            estimate_pp = be$estimate,
            ci_low_pp = be$ci_low,
            ci_high_pp = be$ci_high,
            p_value = be$p_value,
            n_ter_treated = be$n_ter_treated,
            ratio = num(be$ratio),
            ratio_ci_low = num(be$ratio_ci_low),
            ratio_ci_high = num(be$ratio_ci_high)
        ),
        data.frame(
            policy = p,
            policy_label = POL_LAB[[p]],
            epoch = "Pooled",
            estimate_pp = ov$estimate,
            ci_low_pp = ov$ci_low,
            ci_high_pp = ov$ci_high,
            p_value = ov$p_value,
            n_ter_treated = pol[[p]]$n_territories_with_att,
            ratio = ov$ratio %||% NA_real_,
            ratio_ci_low = ov$ratio_ci_low %||% NA_real_,
            ratio_ci_high = ov$ratio_ci_high %||% NA_real_
        )
    )
}))
eff$direction <- direction(eff$ci_low_pp, eff$ci_high_pp)
write_out(eff, "fig2_policy_att.csv")

# ---------------------------------------------------------------------------
# pa_interaction.png panel A. PA effect within each cutting-restriction stratum + interaction
# ---------------------------------------------------------------------------
pa_row <- function(contrast, term, x) {
    data.frame(
        contrast = contrast,
        term = term,
        estimate_pp = x$estimate,
        ci_low_pp = x$ci_low,
        ci_high_pp = x$ci_high,
        p_value = x$p_value
    )
}
by_cut <- pa$pa_effect_by_cutting
bs <- pa$bootstrap_effects
d_pa <- bind_rows(
    pa_row("Any cutting restriction", "No restriction", by_cut$no_restriction),
    pa_row(
        "Any cutting restriction",
        "With restriction",
        by_cut$with_restriction
    ),
    pa_row(
        "Any cutting restriction",
        "Interaction (with - no)",
        by_cut$interaction_diff
    ),
    pa_row("Strict cutting restriction", "No restriction", bs$mh_s0),
    pa_row("Strict cutting restriction", "With restriction", bs$mh_s1),
    pa_row("Strict cutting restriction", "Interaction (with - no)", bs$mh_inter)
)
d_pa$direction <- direction(d_pa$ci_low_pp, d_pa$ci_high_pp)
write_out(d_pa, "pa_interaction_a_pa_by_cutting.csv")

# ---------------------------------------------------------------------------
# pa_interaction.png panel B. Cluster-robust vs bootstrap standard errors
# ---------------------------------------------------------------------------
keep <- c("pa_overall", "pa_s0", "pa_s1", "pa_inter", "mh_inter")
lab_map <- c(
    pa_overall = "PA overall",
    pa_s0 = "PA | no restriction",
    pa_s1 = "PA | restriction",
    pa_inter = "Interaction (any)",
    mh_inter = "Interaction (med-high)"
)
se_cmp <- pa$se_comparison
se_cmp <- se_cmp[match(keep, se_cmp$statistic), ]
d_se <- data.frame(
    statistic = se_cmp$statistic,
    label = lab_map[se_cmp$statistic],
    se_clusterrobust = se_cmp$se_clusterrobust,
    se_bootstrap = se_cmp$se_bootstrap,
    inflation = se_cmp$inflation
)
write_out(d_se, "pa_interaction_b_se_comparison.csv")

# ---------------------------------------------------------------------------
# Sensitivity to unmeasured confounding (sensitivity_tipping_points.png)
# ---------------------------------------------------------------------------
SENS_POL <- c("cutting_restrict2", "cutting_medium_high")
sens <- lapply(SENS_POL, function(p) {
    fromJSON(paste0("results/", paste0("sensitivity_", p, ".json")))
})
names(sens) <- SENS_POL

ba <- bind_rows(lapply(SENS_POL, function(p) {
    d <- sens[[p]]$bias_adjusted_overall
    d$policy <- p
    d$policy_label <- POL_LAB[[p]]
    d[, c(
        "policy",
        "policy_label",
        "bias_pp",
        "est_pp",
        "ci_low",
        "ci_high",
        "p_value"
    )]
}))
write_out(ba, "sensitivity_bias_adjusted.csv")

tip <- bind_rows(lapply(SENS_POL, function(p) {
    tp <- sens[[p]]$tipping_points
    tp <- tp[tp$scope == "overall", ]
    data.frame(
        policy = p,
        policy_label = POL_LAB[[p]],
        tipping_bias_pp = tp$tipping_bias_pp,
        tipping_frac_of_att = tp$tipping_frac_of_att
    )
}))
write_out(tip, "sensitivity_tipping_points.csv")

# ---------------------------------------------------------------------------
# Fig 3. PA effect by epoch, split by strict cutting restriction (fig3_pa_by_epoch.png)
# ---------------------------------------------------------------------------
## Epochs without a bootstrap interval are dropped from the figure; kept here
## with plotted = FALSE so the gap is visible in the data.
be <- read.csv(
    paste0(
        "analysis/",
        "pa_cem/",
        "by_epoch_by_policy_effects-v1.csv"
    ),
    stringsAsFactors = FALSE
)
d5 <- data.frame(
    epoch = be$epoch,
    moderator = be$moderator,
    group = ifelse(
        be$stratum == 1,
        "With cutting restriction",
        "No cutting restriction"
    ),
    estimate_pp = be$estimate,
    ci_low_pp = be$ci_low,
    ci_high_pp = be$ci_high,
    p_value = be$p_value,
    plotted = is.finite(be$ci_low) & is.finite(be$ci_high)
)
d5 <- d5[order(d5$epoch, d5$group), ]
write_out(d5, "fig3_pa_by_epoch.csv")

# ---------------------------------------------------------------------------
# Fig 4. Protection effect by METT cluster
# ---------------------------------------------------------------------------
## Panel A (modelled cluster means) is the PNG; panel B (individual PAs) is in
## the two-panel PDF only.
CLUST_LEVELS <- c("Low", "Medium", "High")
cl <- read.csv(
    paste0("analysis/", "METT/", "mett_cluster_effects.csv"),
    stringsAsFactors = FALSE
)
cl <- cl[order(match(cl$cluster_name, CLUST_LEVELS)), ]
write_out(cl, "fig4a_mett_cluster_effects.csv")

pam <- read.csv(
    paste0(
        "analysis/",
        "pa_cem/",
        "pa_effects_with_mett-v1.csv"
    ),
    stringsAsFactors = FALSE
)
pam <- pam[order(match(pam$cluster_name, CLUST_LEVELS), pam$effect_logodds), ]
write_out(
    pam[, c(
        "WDPA_ID",
        "PA_Name",
        "ISO3",
        "cluster_name",
        "mett_total_score",
        "effect_logodds",
        "effect_logodds_se",
        "n_grid_cells"
    )],
    "fig4b_mett_pa_effects.csv"
)

message("Figure data written to ", OUTDIR)
