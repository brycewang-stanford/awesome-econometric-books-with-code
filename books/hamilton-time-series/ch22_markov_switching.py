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
# # Chapter 22 — Modeling time series with changes in regime
#
# Hamilton, *Time Series Analysis* (1994), Section 22.4 (pp. 697–699): the
# two-state Markov-switching model of U.S. real GNP growth, 1951Q2–1984Q2,
# with a switching mean and AR(4) deviations [22.4.24], and the filtered and
# smoothed probabilities of recession (Figure 22.4), as RcompHam94's
# `p697.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch22.do`](stata/ch22.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `infer.regimes()` (Hamilton filter over the 2⁵ histories, ergodic start, [22.4.5]–[22.4.8]) and `optim(method="BFGS", hessian=TRUE)` | `sp.mswitch(g, model="ar", ar=4, states=2, vce="oim")` | `mswitch ar g, ar(1/4)` |
# | `xi.t.t` (filtered), `xi.t.T` (Kim smoother [22.4.14]) | `result.filtered`, `result.smoothed` | `predict p*, pr smethod(filter)`; `predict p*, pr smethod(smooth)` |
#
# **The book's numbers.** RcompHam94's GNP series (`gnpdata`) is a later
# vintage than the one Hamilton (1989) estimated, so the estimates differ
# from the book's (μ = 1.16 and −0.36, p₁₁ = 0.90, p₂₂ = 0.75 there). The R
# script starts BFGS from p₁₁* = .85, p₂₂* = .70, μ = (1, 0) and the OLS AR(4).
# Here the states are ordered by their mean: state 1 is the recession state
# (the R script's state 2), so StatsPAI's and Stata's p₁₁ is the book's q.
#
# **Not covered.** The two mixture-density figures at the start of
# `p697.R` (plots of `dnorm`), and the NBER recession shading.
#
# Original code for this chapter:
# [`p697.R`](original/RcompHam94/demo/p697.R), explained in
# [`p697.H`](original/RcompHam94/doc/p697.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import Fit, vector, window

s = window(read("gnpdata"), 1951.0, 1984.25)
g = np.diff(100 * np.log(s.GNP.to_numpy()))
print(len(g))

# %% [markdown]
# ## Starting values: OLS AR(4) of GNP growth
#
# ```r
# g.lm <- dynlm(g ~ 1 + L(g,1:4), data=zooreg(data.frame(g=g)))
# ```
#
# Stata: `regress g L(1/4).g`

# %%
d = pd.DataFrame({"g": g})
for k in range(1, 5):
    d[f"L{k}"] = d.g.shift(k)
ex22_697_ols = sp.regress("g ~ L1 + L2 + L3 + L4", d)
print(ex22_697_ols.params)

# %% [markdown]
# ## Maximum likelihood of the Markov-switching AR(4)
#
# ```r
# optimizer.results <- optim(par=THETA, hessian=TRUE, fn=objective, YT=as.vector(g), method="BFGS")
# se <- diag(solve(optimizer.results$hessian))^.5
# ```
#
# Stata: `mswitch ar g, ar(1/4)`; `estat transition`

# %%
ms = sp.mswitch(g, model="ar", ar=4, states=2, vce="oim", starts=5, seed=1)
tab = ms.params.set_index(["state", "term"])
tr = ms.transition_table.set_index(["from", "to"])
names = ["ar1", "ar2", "ar3", "ar4", "mu1", "mu2", "sig", "p11", "p21"]
rows = [("all", "ar.L1"), ("all", "ar.L2"), ("all", "ar.L3"), ("all", "ar.L4"),
        ("state1", "const"), ("state2", "const"), ("all", "sigma")]
b = [tab.loc[r, "estimate"] for r in rows] + [tr.loc[("state1", "state1"), "estimate"],
                                              tr.loc[("state2", "state1"), "estimate"]]
se = [tab.loc[r, "se"] for r in rows] + [tr.loc[("state1", "state1"), "se"],
                                         tr.loc[("state2", "state1"), "se"]]
ex22_697_ms = Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=ms.n_obs)
ex22_697_ms_ll = ms.log_likelihood
print(ms.summary())

# %% [markdown]
# ## Filtered and smoothed probabilities of the recession state (Figure 22.4)
#
# ```r
# recession.probability <- as.vector((1:nstates > nstates/2) %*% regimes$xi.t.t)
# smoothed.recession.probability <- as.vector((1:nstates > nstates/2) %*% regimes$xi.t.T)
# ```
#
# Stata: `predict pf*, pr smethod(filter)`; `predict ps*, pr smethod(smooth)`

# %%
ex22_697_filtered = vector("t", ms.filtered["state1"].to_numpy())
ex22_697_smoothed = vector("t", ms.smoothed["state1"].to_numpy())
print(pd.DataFrame({"filtered": ms.filtered["state1"], "smoothed": ms.smoothed["state1"]}).round(3).head(12))
