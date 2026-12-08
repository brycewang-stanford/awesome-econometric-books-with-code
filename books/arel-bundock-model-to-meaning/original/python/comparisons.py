# ---- 6.1 Quantity
import polars as pl
import numpy as np
from marginaleffects import *
from plotnine import *
from scipy.stats import norm
from statsmodels.formula.api import logit, ols

dat = get_dataset("thornton")
dat_pd = dat.to_pandas()
dat_pd['agecat'] = dat_pd['agecat'].astype('category')
mod = logit("outcome ~ incentive * (agecat + distance)",
  data=dat_pd).fit()

# ---- 6.1 Quantity
mod.summary()

# ---- 6.1.1 First steps: risk difference with a binary treatment
grid = pl.DataFrame({
    "distance": 2,
    "agecat": ["18 to 35"],
    "incentive": 1
})
print(grid)

# ---- 6.1.1 First steps: risk difference with a binary treatment
g_treatment = grid.with_columns(pl.lit(1).alias("incentive"))
g_control = grid.with_columns(pl.lit(0).alias("incentive"))
p_treatment = mod.predict(g_treatment.to_pandas())
p_control = mod.predict(g_control.to_pandas())
print(p_treatment - p_control)

# ---- 6.1.1 First steps: risk difference with a binary treatment
comparisons(mod, variables = "incentive", newdata = grid)

# ---- 6.1.1 First steps: risk difference with a binary treatment
comparisons(mod,
  variables="incentive",
  newdata=grid)

# ---- 6.1.2 Comparison functions
comparisons(mod,
  variables = "incentive",
  comparison = "ratio",
  hypothesis = 1,
  newdata = grid)

# ---- 6.1.2 Comparison functions
comparisons(mod,
  variables = "incentive",
  comparison = "lift",
  hypothesis = 1,
  newdata = grid)

# ---- 6.1.2 Comparison functions
def lnor(hi, lo):
    hi = np.asarray(hi)
    lo = np.asarray(lo)
    return np.log((hi.mean() / (1 - hi.mean())) / (lo.mean() / (1 - lo.mean())))

comparisons(mod,
  variables="incentive",
  comparison=lnor)

# ---- 6.2.1.1 Change in binary predictors
comparisons(mod,
  variables="incentive",
  newdata=grid)

# ---- 6.2.1.1 Change in binary predictors
comparisons(mod,
  variables={"incentive" : [1, 0]},
  newdata=grid)

# ---- 6.2.1.2 Change in categorical predictors
comparisons(mod, variables="agecat", newdata=grid)

# ---- 6.2.1.2 Change in categorical predictors
comparisons(mod,
  variables={"agecat" : ["18 to 35", ">35"]},
  newdata=grid)

comparisons(mod,
  variables={"agecat" : "sequential"},
  newdata=grid)

# ---- 6.2.1.3 Change in numeric predictors
comparisons(mod, variables="distance", newdata=grid)

# ---- 6.2.1.3 Change in numeric predictors
grid

# ---- 6.2.1.3 Change in numeric predictors
# Increase of 5 units
comparisons(mod, variables={"distance": 5}, newdata=grid)
# Increase of 1 standard deviation
comparisons(mod, variables={"distance": "sd"}, newdata=grid)
# Change between specific values
comparisons(mod, variables={"distance" : [0, 3]}, newdata=grid)
# Change across the interquartile range
comparisons(mod, variables={"distance" : "iqr"}, newdata=grid)
# Change across the full range
comparisons(mod, variables={"distance": "minmax"}, newdata=grid)

# ---- 6.2.1.4 Cross-comparisons
comparisons(mod,
  variables = ["incentive", "distance"],
  cross = True,
  newdata = grid)

# ---- 6.2.2.1 Empirical distribution
comparisons(mod, variables = "incentive")

# ---- 6.2.2.1 Empirical distribution
cmp = comparisons(mod)
cmp.shape

# ---- 6.2.2.1 Empirical distribution
cmp

# ---- 6.2.2.2 Interesting grid
comparisons(mod,
  variables = "incentive", newdata = datagrid(
    agecat = dat["agecat"].unique(),
    distance = dat["distance"].mean()))

# ---- 6.2.2.3 Representative grids
comparisons(mod, variables = "incentive", newdata = "mean")

# ---- 6.2.2.4 Balanced grids
comparisons(mod, variables = "incentive", newdata = "balanced")

# ---- 6.3 Aggregation
avg_comparisons(mod, variables = "incentive")

# ---- 6.3 Aggregation
cmp = comparisons(mod, variables = "incentive")
cmp["estimate"].mean()

# ---- 6.3 Aggregation
avg_comparisons(mod, variables = "incentive", by = "agecat")

# ---- 6.3 Aggregation
avg_comparisons(mod,
  variables = "incentive",
  newdata = dat.filter(pl.col("incentive") == 1))

# ---- 6.3.1 Average predictions vs. average comparisons
penguins = get_dataset("penguins", "palmerpenguins")
penguins.select(["body_mass_g", "flipper_length_mm", "species"]) \
  .group_by("species").mean()

# ---- 6.3.1 Average predictions vs. average comparisons
penguins_pd = penguins.to_pandas()
penguins_pd['species'] = penguins_pd['species'].astype('category')
fit = ols(
  "flipper_length_mm ~ body_mass_g * species",
  data = penguins_pd).fit()

avg_predictions(fit, by = "species")

# ---- 6.3.1 Average predictions vs. average comparisons
p = avg_predictions(fit, variables = "species", by = "species")
p

# ---- 6.3.1 Average predictions vs. average comparisons
p['estimate'].diff()

# ---- 6.3.1 Average predictions vs. average comparisons
avg_comparisons(fit, variables = {"species": "sequential"})

# ---- 6.5 Test
cmp = avg_comparisons(mod,
  variables="incentive",
  by="agecat")
cmp

# ---- 6.5 Test
avg_comparisons(mod, 
                hypothesis = "b0 - b2 = 0",
                variables = "incentive", 
                by = "agecat")

# ---- 6.6.1 Marginal comparisons
avg_comparisons(mod, variables = "incentive", by = "agecat")

# ---- 6.6.1 Marginal comparisons
plot_comparisons(mod,
  variables = "incentive",
  by = "agecat").show()

# ---- 6.6.2 Conditional comparisons
plot_comparisons(mod,
  variables = "incentive",
  condition = "distance").show()

# ---- 6.6.2 Conditional comparisons
plot_comparisons(mod,
  variables = "incentive",
  condition = ["distance", "agecat"]).show()
