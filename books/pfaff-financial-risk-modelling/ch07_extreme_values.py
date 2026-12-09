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
# # Chapter 7 — Extreme value theory
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 7 (listings `C7R1` and `C7R3`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `evir::gev(x, block = "semester")`, `ismev::gev.fit` | `sp.gev_fit(maxima)` | `mlexp` with the GEV log density |
# | `fExtremes::gpdFit(x, u = 3)` | `sp.gpd_fit(x, threshold=3)` | `mlexp` with the GPD log density of the excesses |
# | `gpdRiskMeasures(fit, prob)` | `.value_at_risk(p)`, `.expected_shortfall(p)` | the same formulas from `_b[]` |
#
# Both programs maximise the same likelihood; the standard errors are the
# inverse of the observed information (Stata's `mlexp` default).
#
# **Not covered.** The r-largest order statistics model (`rlarg.fit`,
# `C7R2`), the declustered point process (`C7R4`), the probability-weighted
# moments fit of `gevFit(type = "pwm")`, the profile likelihoods and every
# plot. `gpdRiskMeasures` also reports the 95% level, which lies below the
# threshold here (only 4.0% of the losses exceed 3%); `sp.gpd_fit` refuses
# it, so the 99% and 99.5% levels are compared.
#
# Original code for this chapter:
# [`C7R1.R`](original/inst/BookEx/C7R1.R),
# [`C7R3.R`](original/inst/BookEx/C7R3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from frapo_data import read
from pffit import Fit, scalars

# %% [markdown]
# ## Listing 7.1 — GEV of the semester maxima of Siemens losses
#
# ```r
# SieLoss <- -100.0 * siemens
# SieGEV <- gev(SieLoss, block = "semester")
# SieGEV2 <- gev.fit(SieGEV$data)
# mYears <- 1 / (1 - pgev(mLoss, mu = ..., sigma = ..., xi = ...)) / 2
# ```

# %%
s = read("siemens")
loss = -100 * s["siemens"]
semester = loss.groupby([loss.index.year, (loss.index.month > 6).astype(int)]).max()
gev = sp.gev_fit(semester.to_numpy())
print(gev.summary())
names = ["mu", "sigma", "xi"]
labels = ["/mu", "/sigma", "/xi"]                           # mlexp's parameter names
ex7_1_gev = Fit(pd.Series([gev.mu, gev.sigma, gev.xi], index=labels), pd.Series(gev.se[names].to_numpy(), index=labels),
                nobs=len(semester))
m_loss = semester.max()
z = 1 + gev.xi * (m_loss - gev.mu) / gev.sigma
ex7_1_years = scalars(max_loss=m_loss, years=1 / (1 - np.exp(-z ** (-1 / gev.xi))) / 2, loglik=gev.loglik)
print(f"largest semester loss {m_loss:.3f}%: once in {ex7_1_years.params['years']:.1f} years")

# %% [markdown]
# ## Listing 7.3 — GPD of Boeing losses over 3%
#
# ```r
# BALoss <- -1.0 * returns(DJ[, "BA"], percentage = TRUE, trim = TRUE)
# BAFit <- gpdFit(BALoss, u = 3)
# gpdRiskMeasures(BAFit, prob = c(0.95, 0.99, 0.995))
# ```

# %%
dj = read("DowJones30")
ba_loss = -100 * np.log(dj["BA"]).diff().dropna()
gpd = sp.gpd_fit(ba_loss.to_numpy(), threshold=3)
print(gpd.summary())
ex7_3_gpd = Fit(pd.Series([gpd.xi, gpd.beta], index=["/xi", "/beta"]),
                pd.Series(gpd.se[["xi", "beta"]].to_numpy(), index=["/xi", "/beta"]), nobs=int(gpd.n_exceed))
ex7_3_risk = scalars(**{f"{k}_{p}": f(p) for p in (0.99, 0.995)
                        for k, f in [("var", gpd.value_at_risk), ("es", gpd.expected_shortfall)]})
print(ex7_3_risk)
