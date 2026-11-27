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
# # Chapter 2 — Probability and Regression Review
#
# Scott Cunningham, *Causal Inference: The Mixtape* (Yale University Press, 2021),
# Chapter 2, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each section shows the book's Stata code it replaces. The do-file
# [`stata/ch02.do`](stata/ch02.do) runs the book's code, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the book's repository (`read_data` mirrors the book's R helper).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mixtape_data import read_data

# %% [markdown]
# ## 2.1 — Yule (1899): pauperism and out-relief
#
# Stata (`yule.do`):
# ```stata
# use https://github.com/scunning1975/mixtape/raw/master/yule.dta, clear
# regress paup outrelief old pop
# ```

# %%
yule = read_data("yule.dta")
ex2_1_yule = sp.regress("paup ~ outrelief + old + pop", data=yule)
print(ex2_1_yule.summary())

# %% [markdown]
# A one-point rise in the out-relief ratio goes with a 0.75-point rise in
# pauperism. Yule read this as causal; the chapter uses it to show why a
# regression coefficient is not a causal effect without an identifying
# assumption.
#
# ## 2.2 — OLS mechanics on simulated data (illustration, no parity)
#
# Stata (`ols.do`): `set seed 1`, `set obs 10000`, `y = 5.5*x + 12*u`,
# `reg y x`. Stata's and NumPy's random number generators differ, so the
# numbers differ from the book's; the algebra they illustrate does not.

# %%
rng = np.random.default_rng(1)
sim = pd.DataFrame({"x": rng.normal(size=10_000), "u": rng.normal(size=10_000)})
sim["y"] = 5.5 * sim["x"] + 12 * sim["u"]
ols_sim = sp.regress("y ~ x", data=sim)
yhat, uhat = ols_sim.fitted_values(), ols_sim.residuals()
print(ols_sim.params.round(4).to_dict())
print(f"mean residual: {uhat.mean():.2e}   corr(x, residual): {np.corrcoef(sim['x'], uhat)[0, 1]:.2e}")

# %% [markdown]
# ## 2.3 — Regression anatomy (Frisch–Waugh–Lovell)
#
# Stata (`reganat.do`):
# ```stata
# sysuse auto.dta, replace
# regress price length
# regress price length weight headroom mpg
# reganat price length weight headroom mpg, dis(length) biline
# ```
# `reganat` draws the bivariate and the multivariate slope of `length`. The
# multivariate slope equals the slope of `price` on the part of `length` that
# the other regressors do not explain.

# %%
auto = read_data("auto.dta")
ex2_3_short = sp.regress("price ~ length", data=auto)
ex2_3_long = sp.regress("price ~ length + weight + headroom + mpg", data=auto)

aux = sp.regress("length ~ weight + headroom + mpg", data=auto)
auto["length_tilde"] = aux.residuals()
ex2_3_anatomy = sp.regress("price ~ length_tilde", data=auto)

print(sp.regtable(ex2_3_short, ex2_3_long, ex2_3_anatomy,
                  model_labels=["Bivariate", "Multivariate", "Anatomy"]))
print(f"slope of length, multivariate : {ex2_3_long.params['length']:.4f}")
print(f"slope on residualised length  : {ex2_3_anatomy.params['length_tilde']:.4f}")
