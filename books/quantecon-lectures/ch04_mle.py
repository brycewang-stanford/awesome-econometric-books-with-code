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
# # Chapter 4 — Maximum likelihood: Poisson regression and probit
#
# Sargent and Stachurski, *Intermediate Quantitative Economics with Python*
# (QuantEcon), lecture "Maximum Likelihood Estimation" (`mle.md`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Lecture (JAX Newton–Raphson, statsmodels) | StatsPAI | Stata |
# |---|---|---|
# | `Poisson(y, X).fit()` on 5 observations | `sp.poisson` | `poisson` |
# | `Poisson(df[["numbil0"]], df[reg], missing="drop").fit(cov_type="HC0")` | `sp.poisson(..., robust="hc0")` | `poisson, vce(robust)`, s.e. × sqrt((N − 1)/N) |
# | `results[-1].predict()` (model 3) | `exp(Xb)` from the estimates | `predict, n` |
# | `Probit(y, X).fit()` on 5 observations (exercise) | `sp.probit` | `probit` |
#
# Data: Treisman (2016), `fp.dta`, the year 2008 (the paper's estimation
# year), from QuantEcon's data repository; the lecture's two five-row data
# sets typed in.
#
# **How the lecture's numbers compare.** The lecture uses statsmodels'
# `HC0` sandwich for the billionaire regressions, as Treisman did. Stata's
# `vce(robust)` multiplies HC0 by N/(N − 1); the do-file removes that factor
# so that both sides report HC0 (`sp.poisson(robust="robust")` would give
# Stata's version). The Newton–Raphson iterations of the lecture's own JAX
# code converge to the same maximum likelihood estimates.
#
# **Not covered.** The plots of the Poisson likelihood.
#
# Original code for this chapter:
# [`mle.md`](original/lecture-python.myst/mle.md)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from qel_data import read
from qelfit import const, scalars, vector

# %% [markdown]
# ## 4.1 — Poisson regression on five observations
#
# ```python
# X = jnp.array([[1, 2, 5], [1, 1, 3], [1, 4, 2], [1, 5, 2], [1, 3, 1]])
# y = jnp.array([1, 0, 1, 1, 0])
# stats_poisson = Poisson(y_numpy, X_numpy).fit()
# ```

# %%
toy = pd.DataFrame({"y": [1, 0, 1, 1, 0], "x1": [2, 1, 4, 5, 3], "x2": [5, 3, 2, 2, 1]}, dtype=float)
sec4_1 = sp.poisson("y ~ x1 + x2", data=toy)
sec4_1.summary()

# %% [markdown]
# ## 4.2 — Treisman's billionaires, 2008 (Table 1, models 1–3, HC0 s.e.)
#
# ```python
# df = df[df["year"] == 2008]
# reg1 = ["const", "lngdppc", "lnpop", "gattwto08"]
# reg2 = reg1 + ["lnmcap08", "rintr", "topint08"]
# reg3 = reg2 + ["nrrents", "roflaw"]
# Poisson(df[["numbil0"]], df[reg], missing="drop").fit(cov_type="HC0", maxiter=100, disp=0)
# ```

# %%
fp = read("fp")
fp = fp[fp["year"] == 2008].copy()
reg1 = ["lngdppc", "lnpop", "gattwto08"]
reg2 = reg1 + ["lnmcap08", "rintr", "topint08"]
reg3 = reg2 + ["nrrents", "roflaw"]
sec4_2_m1 = sp.poisson("numbil0 ~ " + " + ".join(reg1), data=fp, robust="hc0")
sec4_2_m2 = sp.poisson("numbil0 ~ " + " + ".join(reg2), data=fp, robust="hc0")
sec4_2_m3 = sp.poisson("numbil0 ~ " + " + ".join(reg3), data=fp, robust="hc0")
sec4_2_fit = scalars(**{f"ll{j}": m.model_info["ll"] for j, m in enumerate([sec4_2_m1, sec4_2_m2, sec4_2_m3], 1)},
                     **{f"r2p{j}": m.model_info["pseudo_r2"] for j, m in enumerate([sec4_2_m1, sec4_2_m2, sec4_2_m3], 1)})
print(sec4_2_fit)
sp.esttab(sec4_2_m1, sec4_2_m2, sec4_2_m3, se=True)

# %% [markdown]
# ## 4.3 — Billionaires above the predicted number (model 3)
#
# ```python
# results_df = df[data].dropna(); results_df["prediction"] = results[-1].predict()
# results_df["difference"] = results_df["numbil0"] - results_df["prediction"]
# ```
#
# The five countries with the largest excess, in that order.

# %%
cols = reg3 + ["numbil0", "country"]
res = fp[cols].dropna().copy()
b = sec4_2_m3.params
res["prediction"] = np.exp(const(b) + res[reg3].to_numpy() @ b[reg3].to_numpy())
res["difference"] = res["numbil0"] - res["prediction"]
top = res.sort_values("difference", ascending=False).head(5)
print(top[["country", "numbil0", "prediction", "difference"]])
sec4_3 = scalars(**vector("diff", top["difference"].to_numpy()), mean_pred=res["prediction"].mean())
sec4_3

# %% [markdown]
# ## 4.4 — Probit on five observations (exercise)
#
# ```python
# X = jnp.array([[1, 2, 4], [1, 1, 1], [1, 4, 3], [1, 5, 6], [1, 3, 5]])
# y = jnp.array([1, 0, 1, 1, 0])
# print(Probit(y_numpy, X_numpy).fit().summary())
# ```

# %%
toyp = pd.DataFrame({"y": [1, 0, 1, 1, 0], "x1": [2, 1, 4, 5, 3], "x2": [4, 1, 3, 6, 5]}, dtype=float)
sec4_4 = sp.probit("y ~ x1 + x2", data=toyp)
sec4_4.summary()
