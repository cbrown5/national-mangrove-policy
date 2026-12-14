#Structural causal model
#Identify what variables we need to account for when matching

library(dagitty)
library(ggdag)
library(ggplot2)

theme_set(theme_dag())

mod1 <- dagify(
  Cut_restrict ~ National_loss_lag + GPD_PPP + Rel_extent + Region + Gov_type,
  Mg_policy ~ National_loss_lag + GPD_PPP + Rel_extent + Region + Gov_type,
  Coord ~ National_loss_lag + GPD_PPP + Rel_extent + Region + Gov_type,
  Local_loss_lag ~ National_loss_lag,
  PA ~ Local_loss_lag +
    GPD_PPP +
    Region +
    Dist_city +
    Class +
    Local_area +
    Cut_restrict +
    Mg_policy +
    Coord +
    ISO_TER1,
  GPD_PPP ~ Region,
  Mg_loss ~ Local_loss_lag +
    Cut_restrict +
    Mg_policy +
    Coord +
    Class +
    Dist_city +
    Clumpy +
    PA +
    Local_area +
    ISO_TER1
)

g1 <- ggdag(mod1, text_size = 2, node_size = 15)
g1

# Adjustment set for policy uptake matching stage
adjustmentSets(
  mod1,
  exposure = "Cut_restrict",
  outcome = "Mg_loss",
  type = "minimal",
  effect = "total"
)
# we will use: { GPD_PPP, Gov_type, National_loss_lag, Region, Rel_extent }

# Adjustment set for policy uptake, including variables that can improve precision
adjustmentSets(
  mod1,
  exposure = "Cut_restrict",
  outcome = "Mg_loss",
  type = "canonical",
  effect = "total"
)
# this one gives us other variables that can improve precision: { Clumpy, Coord, Dist_city, Local_area etc...

# Adjustment set for direct policy effect - not using as matching all policies at once would fail to find matches
adjustmentSets(
  mod1,
  exposure = "Cut_restrict",
  outcome = "Mg_loss",
  type = "minimal",
  effect = "direct"
)

#adjustments for PAs
adjustmentSets(
  mod1,
  exposure = "PA",
  outcome = "Mg_loss",
  type = "minimal",
  effect = "total"
)

adjustmentSets(
  mod1,
  exposure = "PA",
  outcome = "Mg_loss",
  type = "canonical",
  effect = "total"
)
