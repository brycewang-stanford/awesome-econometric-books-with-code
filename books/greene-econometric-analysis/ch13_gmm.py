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
# # Chapter 13 — Minimum distance estimation and the generalized method of moments
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 13, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# Greene publishes no code for this chapter. The examples use Dahlberg and
# Johansson's municipal expenditure panel (Table F13.1, 265 Swedish
# municipalities, 1979–1987) and the Cornwell–Rupert data (F8.1); the ids
# number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `xtabond y x, lags(3) noconstant` | `sp.xtabond(df, "y", x=[...], id=..., time=..., lags=3, robust=False)` |
# | `xtabond ..., vce(robust)` | `sp.xtabond(..., robust=True)` |
# | `xtabond ..., twostep vce(robust)` | `sp.xtabond(..., twostep=True, robust=True)` (Windmeijer) |
# | `estat sargan`, `estat abond` | `r.model_info["sargan_stat"]`, `["ar1_z"]`, `["ar2_z"]` |
# | `ivregress gmm y x (w = z)` | `sp.iv("y ~ x + (w ~ z)", data=df, method="gmm")` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import gmm_fit, scalars

# %% [markdown]
# ## 13.1 — A dynamic equation for municipal expenditure: Arellano–Bond (Table F13.1)
#
# Expenditure on three of its own lags and three lags each of revenue and
# grants (the lagged revenues and grants are taken as strictly
# exogenous), by difference GMM: one-step, one-step with robust standard
# errors, and two-step with Windmeijer's correction. Stata's `xtabond`
# adds a constant by default, recovered from an extra moment in levels;
# `sp.xtabond` has no constant in difference GMM (it raises an error for
# `constant=True` and points to system GMM), so the reference run uses
# `noconstant`. Stata: `xtabond EXPEND REV1-REV3 GRA1-GRA3, lags(3) noconstant`.

# %%
dj = read("F13.1").sort_values(["id", "YEAR"]).reset_index(drop=True)
for v, s in [("REVENUE", "REV"), ("GRANTS", "GRA")]:
    for k in (1, 2, 3):
        dj[f"{s}{k}"] = dj.groupby("id")[v].shift(k)
xs = ["REV1", "REV2", "REV3", "GRA1", "GRA2", "GRA3"]
one = sp.xtabond(dj, "EXPEND", x=xs, id="id", time="YEAR", lags=3, robust=False)
sec13_1_onestep = gmm_fit(one)
sec13_1_robust = gmm_fit(sp.xtabond(dj, "EXPEND", x=xs, id="id", time="YEAR", lags=3, robust=True))
two = sp.xtabond(dj, "EXPEND", x=xs, id="id", time="YEAR", lags=3, twostep=True, robust=True)
sec13_1_twostep = gmm_fit(two)
mi = one.model_info
sec13_1_tests = scalars(sargan=mi["sargan_stat"], ar1=two.model_info["ar1_z"], ar2=two.model_info["ar2_z"])
print(one.detail, sec13_1_tests, sep="\n\n")

# %% [markdown]
# ## 13.2 — GMM estimation of the labour supply equation (Cornwell–Rupert, 1982)
#
# The Chapter 8 equation with three instruments (industry, SMSA, south) by
# two-step efficient GMM with a heteroscedasticity-robust weight matrix.
# Stata: `ivregress gmm WKS ED UNION FEM (LWAGE = IND SMSA SOUTH), small` (`sp.iv` scales
# the covariance by n/(n − K), as `small` does).

# %%
cr = read("F8.1")
cr["t"] = np.tile(np.arange(1, 8), len(cr) // 7)
c82 = cr[cr["t"] == 7]
sec13_2 = sp.iv("WKS ~ ED + UNION + FEM + (LWAGE ~ IND + SMSA + SOUTH)", data=c82, method="gmm")
print(sec13_2.summary())
