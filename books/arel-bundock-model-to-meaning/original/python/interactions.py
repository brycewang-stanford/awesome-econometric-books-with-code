# ---- 10.1.1 Categorical-by-categorical
import polars as pl
import numpy as np
from marginaleffects import *
from statsmodels.formula.api import logit, ols

dat = get_dataset("interaction_01")
dat = dat.with_columns(pl.col('M').cast(pl.Categorical))

def fivenum(x):
    arr = np.asarray(x)
    return np.quantile(arr, [0, 0.25, 0.5, 0.75, 1]).tolist()

def minmax(x):
    arr = np.asarray(x)
    return [float(arr.min()), float(arr.max())]

# ---- 10.1.1 Categorical-by-categorical
mod = logit("Y ~ X * M", data=dat.to_pandas()).fit()

# ---- 10.1.1 Categorical-by-categorical
mod.summary()

# ---- Marginal predictions
avg_predictions(mod, by=["X", "M"])

# ---- Marginal predictions
plot_predictions(mod, by=["M", "X"]).show()

# ---- Does \(X\) affect \(Y\)?
avg_comparisons(mod, variables = "X")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
avg_comparisons(mod, variables = "X", by = "M")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
avg_comparisons(mod,
  variables = "X",
  by = "M",
  hypothesis = "b2 - b0 = 0")

# ---- 10.1.2 Categorical-by-continuous
dat = get_dataset("interaction_02")
# Convert categorical columns to proper dtypes
for col in dat.columns:
    if dat[col].dtype in [pl.Utf8, pl.String]:
        dat = dat.with_columns(pl.col(col).cast(pl.Categorical))

# ---- 10.1.2 Categorical-by-continuous
mod = logit("Y ~ X * M", data=dat.to_pandas()).fit()

# ---- 10.1.2 Categorical-by-continuous
mod.summary()

# ---- Conditional predictions
p = predictions(mod, newdata=datagrid(X = [0, 1], M = fivenum))

# ---- Conditional predictions
plot_predictions(mod, condition = ["M", "X"]).show()

# ---- Does \(X\) affect \(Y\)?
avg_comparisons(mod, variables = "X")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
comparisons(mod, variables = "X", newdata=datagrid(M = minmax))

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
comparisons(mod, variables = "X",
  newdata=datagrid(M = minmax),
  hypothesis = "b1 - b0 = 0")

# ---- 10.1.3 Continuous-by-continuous
dat = get_dataset("interaction_03")
# Convert categorical columns to proper dtypes
for col in dat.columns:
    if dat[col].dtype in [pl.Utf8, pl.String]:
        dat = dat.with_columns(pl.col(col).cast(pl.Categorical))
mod = logit("Y ~ X * M", data=dat.to_pandas()).fit()

# ---- Conditional predictions
predictions(mod, newdata = datagrid(
  X = [-2, 2], 
  M = [-1, 0, 1]))

# ---- Conditional predictions
plot_predictions(mod, condition=["X", "M"]).show()

# ---- Does \(X\) affect \(Y\)?
avg_slopes(mod, variables = "X")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
slopes(mod, variables = "X", newdata = datagrid(M = fivenum))

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
plot_slopes(mod, variables = "X", condition = "M").show()

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
slopes(mod, variables = "X", newdata=datagrid(M = minmax))

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M\)?
slopes(mod, variables = "X", newdata=datagrid(M = minmax),
  hypothesis = "b1 - b0 = 0")

# ---- 10.1.4 Multiple interactions
dat = get_dataset("interaction_04")
# Convert categorical columns to proper dtypes
for col in dat.columns:
    if dat[col].dtype in [pl.Utf8, pl.String]:
        dat = dat.with_columns(pl.col(col).cast(pl.Categorical))

# ---- 10.1.4 Multiple interactions
mod = logit("Y ~ X * M1 * M2", data = dat.to_pandas()).fit()

# ---- 10.1.4 Multiple interactions
mod.summary()

# ---- Marginal predictions
plot_predictions(mod, by = ["X", "M1", "M2"]).show()

# ---- Marginal predictions
avg_predictions(mod, newdata = datagrid(X = 0, M1 = 0, M2 = 0))

# ---- Does \(X\) affect \(Y\)?
avg_comparisons(mod, variables = "X")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M_1\)?
avg_comparisons(mod, variables = "X", by = "M1")

# ---- Is the effect of \(X\) on \(Y\) moderated by \(M_1\)?
avg_comparisons(mod, variables = "X", by = "M1",
  hypothesis = "b1 - b0 = 0")

# ---- Does the moderating effect of \(M_1\) depend on \(M_2\)?
avg_comparisons(mod,
  variables = "X", by = ["M2", "M1"])

# ---- Does the moderating effect of \(M_1\) depend on \(M_2\)?
avg_comparisons(mod,
  hypothesis = "b1 - b0 = 0",
  variables = "X", by = ["M2", "M1"])

# ---- Does the moderating effect of \(M_1\) depend on \(M_2\)?
avg_comparisons(mod,
  hypothesis = "b3 - b2 = 0",
  variables = "X", by = ["M2", "M1"])

# ---- Does the moderating effect of \(M_1\) depend on \(M_2\)?
avg_comparisons(mod,
  hypothesis = "(b1 - b0) - (b3 - b2) = 0",
  variables = "X", by = ["M2", "M1"])

# ---- 10.2 Polynomial regression
dat = get_dataset("polynomial_01")
# Convert categorical columns to proper dtypes
for col in dat.columns:
    if dat[col].dtype in [pl.Utf8, pl.String]:
        dat = dat.with_columns(pl.col(col).cast(pl.Categorical))

mod_linear = ols("Y ~ X", data = dat.to_pandas()).fit()
plot_predictions(mod_linear, condition="X", points=0.05).show()

# ---- 10.2 Polynomial regression
mod_cubic = ols("Y ~ X + I(X**2) + I(X**3)", data = dat.to_pandas()).fit()
plot_predictions(mod_cubic, condition="X", points=0.05).show()

# ---- 10.2 Polynomial regression
slopes(mod_cubic, variables="X", newdata=datagrid(X=[-2, 0, 2]))

# ---- 10.2 Polynomial regression
dat = get_dataset("polynomial_02")
# Convert categorical columns to proper dtypes
for col in dat.columns:
    if dat[col].dtype in [pl.Utf8, pl.String]:
        dat = dat.with_columns(pl.col(col).cast(pl.Categorical))

mod_cubic = ols("Y ~ X + I(X**2) + I(X**3)", data = dat.to_pandas()).fit()
plot_predictions(mod_cubic, condition="X", points = 0.1).show()

# ---- 10.2 Polynomial regression
mod_cubic_interaction = ols("Y ~ M * (X + I(X**2) + I(X**3))",
  data=dat.to_pandas()).fit()
plot_predictions(mod_cubic_interaction,
  condition=["X", "M"]).show()

# ---- 10.2 Polynomial regression
slopes(mod_cubic_interaction, variables="X",
  newdata=datagrid(M=[0, 1], X=fivenum))
