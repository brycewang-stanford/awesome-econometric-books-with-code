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
# # Chapter 9 — Evaluating your propensity score model
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 9,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# How good are the ATE weights of Chapter 8? The weighted AUC (0.5 is
# perfect balance), the effective sample size, the Kolmogorov–Smirnov
# distance of the temperature distributions before and after weighting, a
# more flexible propensity model, balancing weights (optweight, energy) and
# matching with shrinking calipers.
#
# Original code for this chapter:
# [`09-evaluating-ps.qmd`](original/chapters/09-evaluating-ps.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from cirfit import ns_knots, q7, rcs, scalars, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}
d = seven_dwarfs(9)
cov = ["regular", "value", "park_close", "park_temperature_high"]
t = d["park_extra_magic_morning"].to_numpy()
fit = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=d)
ps = np.asarray(fit.predict(d), float)
w = np.asarray(sp.ps_weights(ps, t, "ATE"))


def wauc(score, w):
    """Weighted AUC: the weighted share of (exposed, unexposed) pairs in which
    the exposed day has the higher score, ties counting one half."""
    s1, s0, w1, w0 = score[t == 1], score[t == 0], w[t == 1], w[t == 0]
    gt = (s1[:, None] > s0[None, :]) + 0.5 * (s1[:, None] == s0[None, :])
    return float(w1 @ gt @ w0 / (w1.sum() * w0.sum()))


# %% [markdown]
# ## Weighted AUC and effective sample size
#
# `check_model_auc(..., .weights = w_ate)` and `halfmoon::ess()`; the ESS
# again with the scores truncated at their 1st and 99th percentiles.
#
# ```stata
# * weighted AUC over all exposed-unexposed pairs (Mata); ESS = (sum w)^2 / sum w^2
# ```

# %%
ex9_1 = scalars(observed=wauc(ps, np.ones_like(w)), weighted=wauc(ps, w))
ess_g = sp.ess(w, by=t)
wt = np.asarray(sp.ps_weights(ps, t, "ATE", truncate=(0.01, 0.99), truncate_scale="quantile"))
ex9_2 = scalars(all=sp.ess(w), unexposed=ess_g[0], exposed=ess_g[1], truncated=sp.ess(wt))
print(ex9_1.params.to_dict(), ex9_2.params.to_dict())

# %% [markdown]
# ## Balance of the whole distribution: Kolmogorov–Smirnov
#
# The book computes the largest gap between the (weighted) empirical CDFs of
# the historic high temperature by hand; the same here. Standardized mean
# differences from `sp.balance_diagnostics` are shown, not compared: the
# book's `halfmoon::check_balance` (via `smd::smd`) divides the weighted mean
# difference by the *unweighted* group variances with its own conventions,
# and its numbers could not be reproduced exactly.

# %%
x = d["park_temperature_high"].to_numpy()
at = np.unique(x)


def ks(wts):
    c0 = np.array([wts[(t == 0) & (x <= a)].sum() for a in at]) / wts[t == 0].sum()
    c1 = np.array([wts[(t == 1) & (x <= a)].sum() for a in at]) / wts[t == 1].sum()
    k = int(np.argmax(np.abs(c0 - c1)))
    return dict(x=at[k], y0=c0[k], y1=c1[k], ks=abs(c0[k] - c1[k]))


ex9_3 = scalars(**{f"u_{k}": v for k, v in ks(np.ones_like(w)).items()}, **{f"w_{k}": v for k, v in ks(w).items()})
print(ex9_3.params.to_dict())
bal = sp.balance_diagnostics(d, "park_extra_magic_morning", cov, weights=w, sd_denom="unweighted")
print(bal.table)

# %% [markdown]
# ## A more flexible propensity score model
#
# Temperature as a natural spline with 5 degrees of freedom; then the
# "improved" model with the spline, a squared closing time and all pairwise
# interactions. `ns(x, 5)` spans the same space as `x` plus a restricted
# cubic spline with `ns`'s knots (range and quintiles), so the fitted scores
# and weights are R's (their coefficients depend on the basis and are not
# compared). Closing time is in hours here, which changes no fitted value.
#
# ```stata
# mkspline h = park_temperature_high, cubic knots(<min> <q20> <q40> <q60> <q80> <max>)
# logit park_extra_magic_morning regular value park_close park_temperature_high h*
# ```

# %%
H = rcs(x, ns_knots(x, 5))
for j in range(H.shape[1]):
    d[f"h{j + 1}"] = H[:, j]
d["close_h"] = d["park_close"] / 3600
hs = " + ".join(f"h{j + 1}" for j in range(H.shape[1]))
m5 = sp.logit(f"park_extra_magic_morning ~ regular + value + close_h + park_temperature_high + {hs}", data=d)
w5 = np.asarray(sp.ps_weights(np.asarray(m5.predict(d), float), t, "ATE"))
ex9_4 = scalars(ess=sp.ess(w5), sum=w5.sum(), max=w5.max())
d["close2"] = d["close_h"] ** 2
for a, b in [("regular", "close_h"), ("value", "close_h"), ("regular", "park_temperature_high"),
             ("value", "park_temperature_high"), ("close_h", "park_temperature_high")]:
    d[f"{a}_x_{b}"] = d[a] * d[b]
inter = " + ".join(c for c in d.columns if "_x_" in c)
mi = sp.logit(f"park_extra_magic_morning ~ regular + value + close_h + park_temperature_high + {hs} + close2 + {inter}",
              data=d)
wi = np.asarray(sp.ps_weights(np.asarray(mi.predict(d), float), t, "ATE"))
ex9_5 = scalars(ess=sp.ess(wi), sum=wi.sum(), max=wi.max())
print(ex9_4.params.to_dict(), ex9_5.params.to_dict())

# %% [markdown]
# ## Balancing weights
#
# `optweight(..., estimand = "ATE", tols = 0.01)` finds the least variable
# weights that balance the means within 0.01 standard deviations, and
# `WeightIt::weightit(method = "energy")` the weights that minimise the
# energy distance. Neither has a Stata command, so they are shown, not
# compared. R: optweight ESS 341.3 (one day gets weight 0), energy ESS 146.9
# (weights 0.086–6.87). StatsPAI has no optweight; its stable balancing
# weights `sp.sbw` solve a similar problem (balance each group to the pooled
# means within 0.01 sd, minimum sum of squares) but normalise each group to
# sum to one, so the ESS is computed after scaling them to the group sizes.

# %%
sbw = sp.sbw(d, "park_extra_magic_morning", cov, estimand="ate", delta=0.01)
wo = np.asarray(sbw.weights, float)
wo = np.where(t == 1, wo * (t == 1).sum() / wo[t == 1].sum(), wo * (t == 0).sum() / wo[t == 0].sum())
energy = sp.weightit(d, "park_extra_magic_morning", cov, method="energy", estimand="ATE")
we = np.asarray(energy.weights, float)
print(f"sbw ESS {sp.ess(wo):.1f}, zero weights {(wo < 1e-8).sum()}; "
      f"energy ESS {sp.ess(we):.1f}, range {we.min():.3f}-{we.max():.3f}")

# %% [markdown]
# ## Matching with shrinking calipers
#
# `matchit(..., method = "nearest", distance = "glm", caliper = c)`: 1:1
# matching without replacement on the score (probability scale), within `c`
# standard deviations of it. The number of matched days and the difference
# in mean temperature between the matched groups.
#
# ```stata
# nnround park_extra_magic_morning ps, ratio(1) caliper(`=`c'*r(sd)') generate(m)
# ```

# %%
d["ps"] = ps
sd_ps = d["ps"].std()
out = {}
for j, c in enumerate([0.25, 0.1, 0.05, 0.025, 0.01], start=1):
    r = sp.match(d, y="wait_minutes_posted_avg", treat="park_extra_magic_morning", covariates=cov, pscore="ps",
                 replace=False, m_order="largest", n_matches=1, estimand="ATT", caliper=c * sd_ps)
    md = r.matched_data
    md = md[md["_weight"].fillna(0) > 0]
    g = md.groupby("park_extra_magic_morning")["park_temperature_high"].mean()
    out[f"n{j}"], out[f"diff{j}"] = len(md), g[1] - g[0]
ex9_6 = scalars(**out)
print(pd.Series(out))
