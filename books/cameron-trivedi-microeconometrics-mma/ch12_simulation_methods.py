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
# # Chapter 12 — Simulation-Based Methods
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Sections 12.3–12.5 (`mma12p1integration.do`,
# `mma12p2mslmsm.do`); Stata reference run [`stata/ch12.do`](stata/ch12.do).
# `mma12p3draws.do` only draws two figures (inverse transformation and
# accept–reject envelopes) and is not repeated.
#
# StatsPAI has no general maximum simulated likelihood command (its `sp.smm`
# matches simulated moments to data moments with its own random draws), so
# the simulated likelihood below is maximized with `scipy.optimize`. All
# random draws come from `mma_sim.py`, and Stata uses the same ones.
#
# Original code for this chapter:
# [`mma12p1integration.do`](original/mma12p1integration.do),
# [`mma12p2mslmsm.do`](original/mma12p2mslmsm.do) and
# [`mma12p3draws.do`](original/mma12p3draws.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import optimize, stats
from mma_data import read
from mma_sim import mc_draws
from mmafit import Fit, scalars

# %% [markdown]
# ## 12.3.3 — numerical integration of $E[x]$ and $E[\exp(-\exp(x))]$, $x \sim N(0,1)$
#
# The midpoint rule on $(-5, 5)$ and Monte Carlo integration with the first
# $n$ draws.

# %%
for n in (20, 200, 2000):
    inc = 10 / n
    xb = -5 - 0.5 * inc + inc * np.arange(1, n + 1)
    dens = np.exp(-xb * xb / 2) / np.sqrt(2 * np.pi)
    globals()[f"sec12_3_midpoint_{n}"] = scalars(Ex=np.sum(xb * dens) * inc,
                                                 Eexp=np.sum(np.exp(-np.exp(xb)) * dens) * inc)
xs = mc_draws("ch12_integration", 1, 1000000, ["x"], 10101).x.to_numpy()
rows = []
for n in (10, 25, 50, 100, 500, 1000, 100000, 1000000):
    s = scalars(Ex=xs[:n].mean(), Eexp=np.exp(-np.exp(xs[:n])).mean())
    globals()[f"sec12_3_sim_{n}"] = s
    rows.append((n, *s.params))
print(pd.DataFrame(rows, columns=["draws", "E[x]", "E[exp(-exp(x))]"]).set_index("draws"))

# %% [markdown]
# ## 12.4.5 — maximum simulated likelihood
#
# $y = \theta + u + \varepsilon$ with $u$ type-I extreme value and
# $\varepsilon \sim N(0, 1)$, $\theta = 1$, 100 observations. The density of
# $y$ is simulated by averaging $\phi(y - \theta - u^s)$ over $S = 100$
# draws of $u$ per observation; the standard error is from the Hessian of
# the simulated log likelihood.

# %%
d = read("mma12p2mslmsm.asc", names=["u", "e", "y"])
mc = mc_draws("ch12_msl", 100, 100, {"uu": "uniform", "ee": "normal"}, 10101)
G = -np.log(-np.log(mc.uu.to_numpy().reshape(100, 100))).T      # obs x sims
Eps = mc.ee.to_numpy().reshape(100, 100).T
y = d.y.to_numpy()


def simulated_loglik(theta):
    return np.sum(np.log(stats.norm.pdf(y[:, None] - theta - G).mean(axis=1)))


opt = optimize.minimize_scalar(lambda t: -simulated_loglik(t), bounds=(-5, 5), method="bounded",
                               options={"xatol": 1e-12})
theta = opt.x
r = y[:, None] - theta - G
phi = stats.norm.pdf(r)
f = phi.mean(axis=1)
score = (phi * r).mean(axis=1) / f
hess = np.sum((phi * (r ** 2 - 1)).mean(axis=1) / f - score ** 2)
sec12_4_msl = Fit(pd.Series({"one": theta}), pd.Series({"one": np.sqrt(-1 / hess)}), len(y))
print(f"MSL: theta = {theta:.6f}, se = {np.sqrt(-1 / hess):.6f}")

# %% [markdown]
# ## 12.5.5 — method of simulated moments
#
# $E[y] = \theta + E[u] + E[\varepsilon]$; the simulated moment replaces the
# expectations by averages over the 100 draws per observation. The book
# approximates the standard error by the standard deviation of the
# per-observation estimates divided by $\sqrt{S}$.

# %%
theta_i = y - G.mean(axis=1) - Eps.mean(axis=1)
sec12_5_msm = scalars(theta=theta_i.mean(), approx_se=theta_i.std(ddof=1) / np.sqrt(100))
print(sec12_5_msm.params)
