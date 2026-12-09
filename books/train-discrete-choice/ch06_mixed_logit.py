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
# # Chapter 6 — Mixed logit (Exercise 3: choice of electricity supplier)
#
# Kenneth Train, *Discrete Choice Methods with Simulation* (2nd ed., 2009),
# Chapter 6, through Train's Exercise 3 as written up in R by Train and
# Croissant (package mlogit), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (mlogit) | StatsPAI | Stata |
# |---|---|---|
# | `mlogit(..., rpar = c(pf = "n", ...), R = 100, halton = NA, panel = TRUE)` | `sp.mixlogit(x_random=[...], panel_id="id", n_draws=100, halton_burn=15, halton_shift=False, robust=False)` | `mixlogit chosen, rand(...) group(chid) id(id) nrep(100) burn(15)` (SSC) |
# | a fixed `pf` | `x_fixed=["pf"]` | `mixlogit chosen pf, rand(...)` |
# | `coef(m)["cl"]/coef(m)["pf"]` | `sp.nlcom(m, "mean_cl/mean_pf")` | `nlcom _b[Mean:cl]/_b[Mean:pf]` |
# | `pnorm(-coef/sd)` | `scipy.stats.norm.cdf` | `normal()` |
#
# The data are `Electricity`: 361 residential customers, each choosing a
# supplier in up to 12 stated-preference experiments (4,308 choice
# situations, four contracts each), described by the price `pf` (cents per
# kWh for a fixed price), the contract length `cl` in years, whether the
# supplier is local (`loc`) or well known (`wk`), and time-of-day (`tod`)
# or seasonal (`seas`) rates.
#
# **How these numbers compare with the book's.** mlogit draws its Halton
# sequences its own way (`halton = NA`), and the vignette starts the
# optimiser from values saved from an earlier run, so the book's numbers
# carry their own simulation error. StatsPAI and Stata here use the same
# 100 Halton draws per person (those of Stata `mixlogit`, burn 15, no
# shift), so they maximise the same simulated likelihood; the estimates
# are close to the book's (e.g. mean price coefficient −0.97 against the
# vignette's −0.97). The standard deviations are identified only up to
# sign; StatsPAI reports them positive and the Stata side writes their
# absolute values.
#
# **Not covered** (no Stata reference): the model with a uniform
# coefficient of `wk` (`Elec.mxl3`), the model adding lognormal `tod` and
# `seas` to it (`Elec.mxl4`), and the correlated version of that model
# with its likelihood-ratio, Wald and score tests (`Elec.mxl5`). StatsPAI
# 1.48.0 fits the uniform coefficient (`random_dist={"wk": "uniform"}`), but
# SSC `mixlogit`, whose Halton draws `sp.mixlogit` reproduces, has no
# uniform distribution, and Stata's `cmmixlogit` simulates with its own
# draws, which give another simulated likelihood.
#
# Original code for this chapter: [`e3.mxlogit.R`](original/mlogit/inst/doc/e3.mxlogit.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from dcm_data import read
from dcfit import lc

el = read("Electricity")
el["chid"] = np.arange(1, len(el) + 1)
X = ["pf", "cl", "loc", "wk", "tod", "seas"]
E = (pd.wide_to_long(el, X, i="chid", j="alt").reset_index()
     .sort_values(["chid", "alt"]).reset_index(drop=True))
E["chosen"] = (E["choice"] == E["alt"]).astype(float)
print(E.shape, E["id"].nunique())

MIX = dict(y="chosen", chid="chid", panel_id="id", n_draws=100, halton_burn=15,
           halton_shift=False, robust=False)

# %% [markdown]
# ## Exercise 3(a) — six normal coefficients
#
# All the coefficients are significant and so are their standard
# deviations: people differ in how much they value each attribute.

# %%
ex6_1 = sp.mixlogit(E, x_random=X, **MIX)
print(ex6_1.params, ex6_1.std_errors, sep="\n")

# %% [markdown]
# The mean willingness to pay for a one-year shorter contract, in cents
# per kWh: the ratio of the mean coefficients of `cl` and `pf`.

# %%
ex6_1_wtp = lc(sp.nlcom(ex6_1, "mean_cl/mean_pf"))
print(ex6_1_wtp.params, ex6_1_wtp.std_errors)

# %% [markdown]
# The share of people with a negative coefficient: Φ(−b/s). Most dislike
# a long contract, and nobody likes a higher price.

# %%
b = ex6_1.params
ex6_1_neg_cl = norm.cdf(-b["mean_cl"] / abs(b["sd_cl"]))
ex6_1_neg_pf = norm.cdf(-b["mean_pf"] / abs(b["sd_pf"]))
print(ex6_1_neg_cl, ex6_1_neg_pf)

# %% [markdown]
# ## Exercise 3(b) — a fixed price coefficient
#
# With the price coefficient fixed, the willingness to pay for each
# attribute has the distribution of that attribute's coefficient, scaled.

# %%
ex6_2 = sp.mixlogit(E, x_fixed=["pf"], x_random=X[1:], **MIX)
print(ex6_2.params, ex6_2.std_errors, sep="\n")
