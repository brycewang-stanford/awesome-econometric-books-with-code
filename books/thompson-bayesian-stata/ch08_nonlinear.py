# %% [markdown]
# # Chapter 8 — Using WinBUGS: a nonlinear growth curve
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 8. Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# Chapter 8 runs models through WinBUGS/OpenBUGS from Stata (`wbsscript`,
# `wbsrun`, `wbscoda`). The port does not run WinBUGS.
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | broomrape random-effects logit in WinBUGS (Section 8.2) | the same model and priors as Section 7.4 ([`ch07_logistic.py`](ch07_logistic.py)) | — |
# | dugongs growth curve y = α − β γˣ (Section 8.3), the posterior | `sp.bayes_custom` on the log posterior | `bayesmh Y = ({a} - {b}*{g}^x)` |
# | the same curve by least squares (the posterior mode under the book's flat priors) | `sp.nls("Y ~ {a} - {b}*{g}^x")` | `nl (Y = {a} - {b}*{g}^x)` |
#
# **Not covered.** The jaw-growth model with a multivariate normal outcome
# (Section 8.4): StatsPAI 1.48.0 has no Bayesian multivariate normal
# regression, and `sp.bayes_custom` would need the book's Wishart prior
# written by hand for a 4 × 4 covariance; the WinBUGS run controls
# (over-relaxation, CODA files).
#
# Original code for this chapter: [`chapter8.do`](original/bas/do/chapter8.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import read
from basfit import Fit, scalars
from scipy.special import expit

dug = read("dudongs")
print(dug.describe())

# %% [markdown]
# ## Section 8.3 — dugongs: nonlinear least squares
#
# 27 dugongs, length `Y` and age `x`. Starting values a = 1, b = 1,
# g = 0.9 (the book's initial values). Stata:
# `nl (Y = {a} - {b}*{g}^x), initial(a 1 b 1 g 0.9)`. The estimates and
# their standard errors are compared as scalars.

# %%
fit = sp.nls("Y ~ {a} - {b}*{g}^x", data=dug, start={"a": 1, "b": 1, "g": 0.9})
print(fit.summary())
b = pd.Series(fit.params, dtype=float)
se = pd.Series(fit.std_errors, dtype=float)
sec8_3_nls = scalars(**{k: b[k] for k in ["a", "b", "g"]},
                     **{f"se_{k}": se[k] for k in ["a", "b", "g"]})
rss = float(((dug["Y"] - (b["a"] - b["b"] * b["g"] ** dug["x"])) ** 2).sum())
sec8_3_rss = scalars(rss=rss)
print(sec8_3_nls, sec8_3_rss, sep="\n")

# %% [markdown]
# ## Section 8.3 — dugongs: the posterior
#
# The book's priors: α, β ~ N(0, 10⁶), γ ~ U(0.5, 1), and the precision
# τ ~ gamma(0.001, 0.001), i.e. the variance σ² ~ inverse-gamma(0.001,
# 0.001). `sp.bayes_custom` samples an unrestricted vector, so the log
# posterior is written in (α, β, z, log σ²) with γ = 0.5 + 0.5 logistic(z),
# the Jacobians included; the posterior means of γ and σ² are taken over
# the transformed draws. Stata: `bayesmh Y = ({a} - {b}*{g}^x),
# likelihood(normal({sig2})) prior({a b}, normal(0, 1e6))
# prior({g}, uniform(0.5, 1)) prior({sig2}, igamma(0.001, 0.001))`
# (random-walk Metropolis, 100,000 draws in both). The posterior means are
# compared within three Monte Carlo standard errors.

# %%
xd, yd = dug["x"].to_numpy(float), dug["Y"].to_numpy(float)


def dugong_logpost(th):
    a, b, z, ls = th
    g, s2 = 0.5 + 0.5 * expit(z), np.exp(ls)
    resid = yd - (a - b * g ** xd)
    loglik = -0.5 * len(yd) * np.log(2 * np.pi * s2) - 0.5 * (resid @ resid) / s2
    logprior = -0.5 * (a ** 2 + b ** 2) / 1e6
    logprior += np.log(0.5 * expit(z) * (1 - expit(z)))    # U(0.5, 1) on g, times dg/dz
    logprior += -0.001 * np.log(s2) - 0.001 / s2           # IG(0.001, 0.001) on s2, times ds2/dlog s2
    return loglik + logprior


post = sp.bayes_custom(dugong_logpost, {"a": 2.6, "b": 1.0, "z": 1.0, "ls": np.log(0.01)},
                       draws=100000, burnin=10000, seed=8301)
dr = post.draws
dr = pd.DataFrame({"a": dr["a"], "b": dr["b"], "g": 0.5 + 0.5 * expit(dr["z"]), "sig2": np.exp(dr["ls"])})
summ8 = pd.concat({c: sp.mcmc_summary(dr[c].to_numpy()).iloc[0] for c in dr}, axis=1).T
sec8_3_bayes = Fit(summ8["mean"].astype(float), summ8["sd"].astype(float), len(dug))
mcse8_3 = summ8["ts_se"].astype(float).to_dict()
summ8[["mean", "sd", "ts_se", "q2.5", "q50", "q97.5"]]

# %%
PARITY_MCMC = {"sec8_3_bayes": mcse8_3}
