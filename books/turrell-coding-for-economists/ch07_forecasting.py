# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 7 — Forecasting: setting up the environment
#
# Arthur Turrell, *Coding for Economists*,
# [Forecasting: setting up the environment](https://aeturrell.github.io/coding-for-economists/time-fcasts-env.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# The chapter is about the bookkeeping of forecasting: aligning $y_{t+h}$
# with the features dated $t$, and splitting time into in-sample and
# out-of-sample blocks for expanding and rolling windows (shown in the
# book as tile charts). Its one estimate is a toy regression: a line
# through the origin fitted to the first five periods and used to predict
# the next five.
#
# | Example | Book | StatsPAI | Stata |
# |---|---|---|---|
# | `sec7_1_fit` | `LinearRegression(fit_intercept=False)` | `sp.regress("... - 1")` | `regress, noconstant` |
# | `sec7_2_rmse` | `mean_squared_error` | the residuals | `predict` |
#
# Original code for this chapter:
# [`time-fcasts-env.ipynb`](original/time-fcasts-env.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tcfit import scalars

# %% [markdown]
# The target $y$ rises from 0 to 4 and then falls from 9 to 5; the feature
# $x$ is the time index. With a horizon of three periods, $y_{t+3}$ is
# brought back to row $t$ and the rows without a target are dropped.

# %%
T, window_size, horizon = 10, 5, 3
df = pd.DataFrame({
    "x": range(0, T + horizon),
    "y": [0] * horizon + list(range(0, window_size)) + list(range(T - 1, window_size - 1, -1)),
})
df["x"] = df["x"].astype(float)
df["y_h"] = df["y"].shift(-horizon)
df = df.drop(columns="y").dropna().reset_index(drop=True)
df

# %% [markdown]
# Fit on the first five rows (in-sample), predict all ten.

# %%
sec7_1_fit = sp.regress("y_h ~ x - 1", df.loc[: window_size - 1])
slope = sec7_1_fit.params["x"]
df["pred"] = slope * df["x"]
err = df["pred"] - df["y_h"]
is_rmse = np.sqrt(np.mean(err[:window_size] ** 2))
os_rmse = np.sqrt(np.mean(err[window_size:] ** 2))
sec7_2_rmse = scalars(in_sample=is_rmse, out_of_sample=os_rmse)
print(f"The rmse for in-sample best predictions is {is_rmse:.2f}")
print(f"The rmse for out-of-sample best predictions is {os_rmse:.2f}")
