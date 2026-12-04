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
# # Chapter 5 — Regression diagnostics
#
# Arthur Turrell, *Coding for Economists*,
# [Regression diagnostics](https://aeturrell.github.io/coding-for-economists/econmt-diagnostics.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Example | Book | StatsPAI | Stata |
# |---|---|---|---|
# | `sec5_1_crime` | `smf.ols` | `sp.regress` | `regress` |
# | `sec5_2_*` | `sm.graphics.influence_plot` | `sp.influence_measures` | `predict, leverage rstudent cooksd` |
# | `sec5_3_loglog`, `sec5_4_controls` | `smf.ols("np.log(sales) ~ ...")` | `sp.regress` | `regress` |
# | `sec5_5_*` | `binsreg.binsreg` | `sp.binscatter(method="binsreg")` | `binsreg` |
# | `sec5_6_boxcox` | `st.boxcox(hp)` | `sp.boxcox("hp ~ 1")` | `boxcox hp, model(lhsonly)` |
# | `sec5_7_spec_*` | `specification_curve.SpecificationCurve` | `sp.spec_curve` | a `regress` per specification |
#
# Original code for this chapter:
# [`econmt-diagnostics.ipynb`](original/econmt-diagnostics.ipynb)
# ([sources and licence](original/README.md)).

# %%
from itertools import combinations

import numpy as np
import pandas as pd
import statspai as sp

import tc_data
from tcfit import Fit, scalars, series

# %% [markdown]
# ## Influence
#
# The murder rate of US states on high-school graduation, urbanisation,
# poverty and single-parent households (statsmodels' `statecrime` data).

# %%
crime = tc_data.load("statecrime")
sec5_1_crime = sp.regress("murder ~ hs_grad + urban + poverty + single", crime)
sec5_1_crime.summary()

# %% [markdown]
# The influence plot shows each state's leverage (hat value), externally
# studentised residual and Cook's distance.

# %%
infl = sp.influence_measures(sec5_1_crime)
sec5_2_leverage = series(infl["leverage"], "obs")
sec5_2_rstudent = series(infl["rstudent"], "obs")
sec5_2_cooksd = series(infl["cooksd"], "obs")
infl.assign(state=crime["state"]).nlargest(5, "cooksd")[["state", "leverage", "rstudent", "cooksd"]]

# %% [markdown]
# ## Non-linearity: a simulated marketplace
#
# 10,000 firms (the book's `dgp_marketplace`, drawn with seed 78557 in
# `tc_data.py`): sales on the firm's age, with and without controls for
# selling only online and the number of products.

# %%
sales = tc_data.load("marketplace")
sec5_3_loglog = sp.regress("np.log(sales) ~ np.log(age)", sales)
sec5_4_controls = sp.regress("np.log(sales) ~ np.log(age) + C(online) + products", sales)
sec5_4_controls.params

# %% [markdown]
# ### Binned scatter plots
#
# Cattaneo, Crump, Farrell and Feng's `binsreg`: quantile-spaced bins,
# their number chosen by the IMSE-optimal rule, and the mean of sales in
# each bin (with `products` as a control, the fit at the mean of the
# control; then separately for online and offline firms). Stata's
# `binsreg` (and the Python package the book calls) chooses the number of
# bins on a random subsample of about 5,000 rows when there are more
# rows; `randcut(1)` makes Stata use them all, as `sp.binscatter` does.
# Both then choose the same number of bins with the same quantile knots,
# but the row that equals a knot falls in different bins (see the notes).
# The book's 95% bands (`ci=(3, 3)`, cubic B-splines) are not compared.

# %%
def bins(**kwargs):
    fig, ax, dots = sp.binscatter(sales, "sales", "age", method="binsreg", **kwargs)
    return dots


d1 = bins()
sec5_5_bins = scalars(nbins=len(d1))
sec5_5_dots = series(d1["y_mean"], "bin")
d2 = bins(controls=["products"])
sec5_5_bins_w = scalars(nbins=len(d2))
sec5_5_dots_w = series(d2["y_mean"], "bin")
d1.head()

# %%
d3 = bins(controls=["products"], by="online")
d3.groupby("online" if "online" in d3 else d3.columns[-1]).size()

# %% [markdown]
# ## Transformations and the specification curve
#
# The Box–Cox transformation of horsepower in `mtcars`: the maximum
# likelihood $\lambda$ of $(hp^\lambda - 1)/\lambda \sim N(\mu, \sigma^2)$.

# %%
mpg = pd.read_csv(tc_data.path("mtcars.csv"))
bc = sp.boxcox("hp ~ 1", data=mpg)
lam = bc.lambda_
sec5_6_boxcox = lam
mpg["hp_boxcox"] = (mpg["hp"] ** lam - 1) / lam
mpg["lnhp"] = np.log(mpg["hp"])
lam

# %% [markdown]
# The book's specification curve: miles per gallon on log horsepower or
# Box–Cox horsepower, always controlling for the number of gears, with
# every subset of rear-axle ratio, quarter-mile time and the number of
# cylinders (as dummies): 2 × 8 = 16 regressions.

# %%
mpg["cyl6"] = (mpg["cyl"] == 6).astype(float)
mpg["cyl8"] = (mpg["cyl"] == 8).astype(float)
optional = [["drat"], ["qsec"], ["cyl6", "cyl8"]]
controls = [["gear"] + sum(c, []) for k in range(4) for c in combinations(optional, k)]
spec = {x: sp.spec_curve(mpg, "mpg", x, controls=controls, se_types=["nonrobust"]).results_df
        for x in ["lnhp", "hp_boxcox"]}
sec5_7_spec_lnhp = Fit(pd.Series(spec["lnhp"]["estimate"].to_numpy(), index=[f"s{j}" for j in range(1, 9)]),
                       pd.Series(spec["lnhp"]["se"].to_numpy(), index=[f"s{j}" for j in range(1, 9)]))
sec5_7_spec_boxcox = Fit(pd.Series(spec["hp_boxcox"]["estimate"].to_numpy(), index=[f"s{j}" for j in range(1, 9)]),
                         pd.Series(spec["hp_boxcox"]["se"].to_numpy(), index=[f"s{j}" for j in range(1, 9)]))
spec["lnhp"][["controls", "estimate", "se", "pvalue"]]

# %% [markdown]
# ## Parity notes

# %%
PARITY_NOTES = {
    "sec5_5_dots": (
        "same 33 bins at the same knots (Stata's _pctile, nq(33)), but binsreg puts a "
        "value equal to a knot in the bin above ([k1, k2)), sp.binscatter in the bin "
        "below (x <= k1): bin sizes 303, 303, 304, ... vs 304, 303, 303, ...; the "
        "means of the bins that gain or lose that row differ by up to 1.5%"
    ),
    "sec5_5_dots_w": (
        "same 30 bins; the knot rows are assigned as in sec5_5_dots, so the "
        "conditional means differ by up to 5e-4"
    ),
}
