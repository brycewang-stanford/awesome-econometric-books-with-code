# ---- 9.1 Regression adjustment
import polars as pl
from marginaleffects import *
from statsmodels.formula.api import logit, ols

dat = get_dataset("thornton")
mod = ols("outcome ~ incentive", data = dat.to_pandas()).fit()
mod.params

# ---- 9.1 Regression adjustment
avg_comparisons(mod, variables = "incentive", vcov = "HC2")

# ---- 9.1 Regression adjustment
mod = ols("outcome ~ incentive * (age + distance + hiv2004)",
  data=dat.to_pandas()).fit()

# ---- 9.1 Regression adjustment
mod.params

# ---- 9.1 Regression adjustment
avg_comparisons(mod, variables = "incentive", vcov = "HC2")

# ---- 9.2 Factorial experiments
dat = get_dataset("factorial_01")
mod = ols("Y ~ Ta + Tb + Ta:Tb", data = dat.to_pandas()).fit()
mod.params

# ---- 9.2 Factorial experiments
plot_predictions(mod, by = ["Ta", "Tb"]).show()

# ---- 9.2 Factorial experiments
avg_comparisons(mod, variables = "Ta",
  newdata = dat.filter(pl.col("Tb") == 0))

# ---- 9.2 Factorial experiments
avg_comparisons(mod, variables=["Ta", "Tb"], cross=True)

# ---- 9.2 Factorial experiments
avg_comparisons(mod, variables = "Ta", by = "Tb")

# ---- 9.2 Factorial experiments
avg_comparisons(mod, variables = "Ta", by = "Tb",
  hypothesis = "b1 - b0 = 0")
