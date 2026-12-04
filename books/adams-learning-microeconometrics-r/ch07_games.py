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
# # Chapter 7 — Estimating Games
#
# Adams, *Learning Microeconometrics with R*, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `q_fun` (mixed-strategy equilibrium) and the simulated plays | NumPy | the same formulas |
# | `optim(..., fn = f_1mom)` (the OLS moment) | `sp.regress` | `regress` |
# | OLS by matrix algebra | `sp.regress` | `regress` |
#
# **Not reproduced.** The book's other GMM examples are not identified as
# written, so `optim` stops wherever Nelder–Mead stalls and no other
# software would return the same numbers: `f_2mom` and `f_ols_gmm` have
# fewer moments than parameters (one moment for three, two for three), the
# returns-to-schooling `f_iv_gmm` uses two instruments for sixteen
# coefficients, and the third-down `p3_fun` uses three moments for four
# success probabilities. `f_gmm_simple` adds two criteria with no weighting
# matrix (not a GMM estimator in StatsPAI or Stata). The NFL play-by-play
# data (`NFLQ1.csv`, 7.5) is not in the book's repositories.
#
# Original code for this chapter:
# [`LMMwR.R`, lines 1501–1826](original/LMMwR.R#L1501-L1826)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from adm_data import read, sim
from admfit import scalars

rng = np.random.default_rng(70707)

# %% [markdown]
# ## 7.2 Third and fourth down — simulation
#
# R: 2,000 plays; field position `Y = 50 + 20*U`, the positions after a
# punt, a pass and a run, the expected points `EP(x) = 5 - 5x/100`, and the
# equilibrium probabilities of passing (`qo`) and of defending the pass
# (`qd`) from `q_fun`, for third down (failure means a punt) and fourth
# down (failure hands over the ball). The plays and their success are
# drawn from those probabilities.

# %%
theta = np.array([0.2, 0.8, 0.5, 0.1])


def q_fun(theta, Ep):
    Ep_run, Ep_pass, Ep_fail = Ep[:, 0], Ep[:, 1], Ep[:, 2]
    V_rr = -(1 - theta[0]) * Ep_fail + theta[0] * Ep_run
    V_rp = -(1 - theta[1]) * Ep_fail + theta[1] * Ep_run
    V_pr = -(1 - theta[2]) * Ep_fail + theta[2] * Ep_pass
    V_pp = -(1 - theta[3]) * Ep_fail + theta[3] * Ep_pass
    qo = (V_rp - V_rr) / ((V_rp - V_rr) + (V_pr - V_pp))
    qd = (V_pr - V_rr) / ((V_pr - V_rr) + (V_rp - V_pp))
    return np.clip(qo, 0, 1), np.clip(qd, 0, 1)


N = 2000
g = sim("ch07_game", pd.DataFrame({"r0": rng.uniform(size=N), "ek": rng.normal(35, 1, N),
                                   "ep": rng.normal(15, 1, N), "er": rng.normal(3, 1, N),
                                   "r1": rng.uniform(size=N), "r2": rng.uniform(size=N),
                                   "r3": rng.uniform(size=N), "r4": rng.uniform(size=N)}))
Y = 50 + 20 * g.r0.to_numpy()
Yk = Y - g.ek.to_numpy()
Yk = np.where(Yk > 0, Yk, 20)
Yp = np.maximum(Y - g.ep.to_numpy(), 0)
Yr = np.maximum(Y - g.er.to_numpy(), 0)


def EP(x):
    return 5 - 5 * x / 100


q3o, q3d = q_fun(theta, np.column_stack([EP(Yr), EP(Yp), EP(100 - Yk)]))
q4o, q4d = q_fun(theta, np.column_stack([EP(Yr), EP(Yp), EP(100 - Y)]))


def play(qo, qd, r_pass, r_succ):
    Pass = r_pass < qo
    p = Pass * (theta[2] * (1 - qd) + theta[3] * qd) + (~Pass) * (theta[0] * (1 - qd) + theta[1] * qd)
    return Pass, r_succ < p


pass3, success3 = play(q3o, q3d, g.r1.to_numpy(), g.r2.to_numpy())
pass4, success4 = play(q4o, q4d, g.r3.to_numpy(), g.r4.to_numpy())
sec7_2_game = scalars(qo3=q3o.mean(), qd3=q3d.mean(), qo4=q4o.mean(), qd4=q4d.mean(),
                      pass3=pass3.mean(), pass4=pass4.mean(), success3=success3.mean(), success4=success4.mean())
print(sec7_2_game.params)

# %% [markdown]
# ## 7.3 Generalized method of moments — the OLS moment
#
# R: `y = 2 + 3x + u`, `u ~ N(0, 2^2)`, `N = 500`; minimising the mean
# squared residual (`f_1mom`) is OLS.

# %%
n = 500
m = sim("ch07_gmm", pd.DataFrame({"x": rng.uniform(size=n), "u": rng.normal(0, 2, n)}))
m["y"] = 2 + 3 * m.x + m.u
sec7_3_ols = sp.regress("y ~ x", data=m)
print(sec7_3_ols.params)

# %% [markdown]
# ### Returns to schooling
#
# R: the OLS starting values of `f_iv_gmm`,
# `solve(t(X1)%*%X1)%*%t(X1)%*%y`, with Card's controls (Chapter 2's `lm4`).

# %%
x1 = read("nls.csv", na_values=".")
x1 = x1[x1.lwage76.notna()].copy()
x1["exp"] = x1.age76 - x1.ed76 - 6
x1["exp2"] = x1.exp ** 2 / 100
regs = " + ".join(f"reg66{k}" for k in range(2, 10))
sec7_3_schooling = sp.regress(f"lwage76 ~ ed76 + exp + exp2 + black + reg76r + smsa76r + smsa66r + {regs}",
                              data=x1)
print(sec7_3_schooling.params["ed76"])
