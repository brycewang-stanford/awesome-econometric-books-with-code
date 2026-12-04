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
# # Chapter 10 — Causal estimands
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 10,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# Which population does an estimate describe? A randomized A/B test, the
# finite-sample bias of inverse probability weighting, the populations that
# the ATE, ATT, ATU, ATM and ATO weights create in the Magic Kingdom data,
# and the weights that linear regression implicitly uses (`lmw`). The book
# draws its simulations with R's generator; here NumPy draws them with the
# same design and the do-file reads the same rows.
#
# Original code for this chapter:
# [`10-estimands.qmd`](original/chapters/10-estimands.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cir_data import sim_path
from cirfit import ess, scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}

# %% [markdown]
# ## A randomized A/B test
#
# With randomized exposure the difference in means estimates the ATE; with
# 100 users it is noisy, with 100,000 it is close to the true 1.
#
# ```stata
# regress y x
# ```

# %%
rng = np.random.default_rng(928)
res = {}
for n in (100, 100_000):
    x = rng.binomial(1, 0.5, n)
    ab = pd.DataFrame({"x": x, "y": x + rng.standard_normal(n)})
    ab.to_csv(sim_path(f"ch10_ab{n}"), index=False, float_format="%.17g")
    n_a, n_b = ab["x"].sum(), (1 - ab["x"]).sum()
    est = (ab["y"] * ab["x"] / n_a - ab["y"] * (1 - ab["x"]) / n_b).sum()
    res[n] = sp.regress("y ~ x", data=ab)
    print(n, est, res[n].params["x"])
ex10_1 = res[100]
ex10_2 = res[100_000]

# %% [markdown]
# ## Finite-sample bias of IPW
#
# One data set of 100 with a confounder `z` and no effect, a probit
# propensity model and ATE weights; then the book's simulation: the mean
# estimate over repeated samples of each size, ATE and ATO weights. The
# simulation runs 200 replications per size (the book: 1000) and is shown,
# not compared.
#
# ```stata
# probit x z
# predict double ps, pr
# ```

# %%
def finite(n, rng):
    z = rng.standard_normal(n)
    x = (0.5 + z + rng.standard_normal(n) > 0).astype(float)
    return pd.DataFrame({"z": z, "x": x, "y": z + rng.standard_normal(n)})


def wdiff(f, w):
    x, y = f["x"].to_numpy(), f["y"].to_numpy()
    return (y * x * w).sum() / (x * w).sum() - (y * (1 - x) * w).sum() / ((1 - x) * w).sum()


fs = finite(100, np.random.default_rng(9280))
fs.to_csv(sim_path("ch10_finite"), index=False, float_format="%.17g")
ex10_3 = sp.probit("x ~ z", data=fs)
fps = np.asarray(ex10_3.predict(fs), float)
ex10_4 = scalars(effect=wdiff(fs, np.asarray(sp.ps_weights(fps, fs["x"], "ATE"))))
print(ex10_4.params)

rng_sim = np.random.default_rng(1)
rows = []
for n in (50, 100, 500, 1000, 5000, 10000):
    for _ in range(200):
        f = finite(n, rng_sim)
        p = np.asarray(sp.probit("x ~ z", data=f).predict(f), float)
        rows.append((n, wdiff(f, np.asarray(sp.ps_weights(p, f["x"], "ATE"))),
                     wdiff(f, np.asarray(sp.ps_weights(p, f["x"], "ATO")))))
bias = pd.DataFrame(rows, columns=["n", "ATE", "ATO"]).groupby("n").mean()
print(bias)

# %% [markdown]
# ## The populations of the five estimands
#
# Weighted means of the confounders in each exposure group, and the
# effective sample size of each group, under the ATE, ATT, ATU (ATC), ATM and
# ATO weights (`tbl_svysummary` with `add_ess_header`). The ATO weights
# balance the means of the propensity model's covariates exactly; every
# Extra Magic Morning score is below 0.5 here, so the ATM weights equal the
# ATT weights.
#
# ```stata
# summarize park_temperature_high [aweight = w] if park_extra_magic_morning == `g'
# ```

# %%
d = seven_dwarfs(9)
t = d["park_extra_magic_morning"].to_numpy()
fit = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=d)
ps = np.asarray(fit.predict(d), float)
out = {}
for est in ("ATE", "ATT", "ATC", "ATM", "ATO"):
    w = np.asarray(sp.ps_weights(ps, t, est))
    res = {}
    for g in (0, 1):
        k = t == g
        res.update({f"temp{g}": np.average(d["park_temperature_high"][k], weights=w[k]),
                    f"close{g}": np.average(d["park_close"][k], weights=w[k]),
                    f"value{g}": np.average(d["value"][k], weights=w[k]), f"ess{g}": ess(w[k])})
    out[est] = scalars(**res)
    print(est, {k: round(v, 3) for k, v in res.items()})
ex10_5, ex10_6, ex10_7, ex10_8, ex10_9 = (out[e] for e in ("ATE", "ATT", "ATC", "ATM", "ATO"))

# %% [markdown]
# ## The weights implied by regression adjustment
#
# `lmw::lmw(~ emm + covariates)`: the outcome regression with one set of
# slopes is a weighted difference in means; its weights sum to each group's
# size and here are all positive. With the exposure interacted with the
# covariates (`lmw(~ emm * (covariates))`, the ATE) some weights are
# negative: extrapolation.
#
# ```stata
# regress park_extra_magic_morning regular value park_close park_temperature_high
# predict double r, residuals      // URI weights: n_g r / sum_g r
# * MRI weights: n1 [1/n1 + (xbar - xbar1)' (X1c'X1c)^-1 (x - xbar1)] in Mata
# ```

# %%
cov = ["regular", "value", "park_close", "park_temperature_high"]
iw = np.asarray(sp.implied_weights(d, "park_extra_magic_morning", cov), float)
ex10_10 = scalars(mean=iw.mean(), sum=iw.sum(), n=len(iw), ess=ess(iw), min=iw.min(), max=iw.max(),
                  **{f"w{j}": iw[j - 1] for j in range(1, 7)})
ii = np.asarray(sp.implied_weights(d, "park_extra_magic_morning", cov, interactions=True, estimand="ATE"), float)
ex10_11 = scalars(min=ii.min(), sum=ii.sum(), ess=ess(ii), **{f"w{j}": ii[j - 1] for j in range(1, 7)})
print(ex10_10.params.round(4).to_dict(), ex10_11.params.round(4).to_dict())
