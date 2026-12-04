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
# # Chapter 26 — Measurement Error Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 26.5 (`mma26p1melogit.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference run [`stata/ch26.do`](stata/ch26.do).
#
# Table 26.1: attenuation bias in a logit model. The data are
# $\Pr[y=1] = \Lambda(1 + 2x^*)$ with $x^* \sim U[0,1]$, but the regressor
# observed is $x = x^* + v$, $v \sim N[0, \sigma^2_v]$. For noise-to-signal
# ratios $\sigma^2_v / V[x^*] = 12\sigma^2_v$ of 0, 0.04, 0.25, 1, 4 and 9 the
# logit of $y$ on $x$ is fitted in 1000 samples of 1000 observations and
# the estimates are averaged.
#
# The draws ($x^*$, a standard normal $z$ with $v = \sigma_v z$, and the
# uniform $u$ of the logistic error $\ln\{u/(1-u)\}$) are the shared ones of
# `mma_sim.py`; as in the book's program, the same draws serve every noise
# level. The authors note that their program gives different numbers from
# the printed table (which they think is in error): the slope is attenuated
# much as in OLS, by about $1/(1 + \text{noise/signal})$.
#
# Original code for this chapter:
# [`mma26p1melogit.do`](original/mma26p1melogit.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_sim import mc_draws
from mmafit import scalars

warnings.simplefilter("ignore")

mc = mc_draws("ch26_logit", 1000, 1000, {"xstar": "uniform", "z": "normal", "u": "uniform"}, 10101)
mc = mc.sort_values(["rep", "i"]).reset_index(drop=True)
mc["y"] = (1 + 2 * mc.xstar + np.log(mc.u / (1 - mc.u)) > 0) * 1.0

# one sample with the true regressor
sec26_5_logit_true = sp.logit("y ~ xstar", data=mc[mc.rep == 1])
print(sec26_5_logit_true.params.round(4))

# %% [markdown]
# ## Table 26.1 — average logit estimates by noise-to-signal ratio

# %%
RATIOS = {"0": 0, "004": 0.04, "025": 0.25, "1": 1, "4": 4, "9": 9}
reps = [g for _, g in mc.groupby("rep")]
rows = {}
for lab, ratio in RATIOS.items():
    est = []
    for g in reps:
        g = g.assign(x=g.xstar + np.sqrt(ratio / 12) * g.z)
        est.append(sp.logit("y ~ x", data=g).params[["Intercept", "x"]].to_numpy())
    est = np.array(est)
    globals()[f"sec26_5_noise_{lab}"] = scalars(cons=est[:, 0].mean(), x=est[:, 1].mean())
    rows[ratio] = {"average intercept": est[:, 0].mean(), "average slope": est[:, 1].mean(),
                   "slope / (1 + ratio)": 2 / (1 + ratio)}
print(pd.DataFrame(rows).round(3))
