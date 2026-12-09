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
# # Chapter 18 — The empirical distribution function and empirical process (Figures 18.6, 18.7)
#
# Hansen, *Probability and Statistics for Economists*, Chapter 18: the EDF
# $F_n(x)$ of n = 100 draws and the empirical process
# $\nu_n(x) = \sqrt n\,(F_n(x) - F(x))$, for uniform draws (Figure 18.6) and
# standard normal draws (Figure 18.7), on a grid of 10001 points.
#
# The book draws with R's `set.seed(429)`. Here the draws are made once with
# NumPy (`hps_data.sim_draws()`, seed 429) and saved to
# `~/.cache/hansen-prob/sim/fig18_6.csv`, which the do-file
# [`stata/ch18.do`](stata/ch18.do) reads, so both sides use the same sample;
# the numbers are not the book's, whose draws come from R's generator.
#
# Compared: the extremes of $\nu_n$ on the book's grid, and the exact
# Kolmogorov–Smirnov statistics $D^+ = \sup(F_n - F)$,
# $D^- = \sup(F - F_n)$ and $D = \max(D^+, D^-)$ against Stata's one-sample
# `ksmirnov u = u` and `ksmirnov z = normal(z)`. StatsPAI 1.48.0 runs the
# one-sample test with `sp.ksmirnov(data, y, cdf=...)` and gives the EDF
# with `sp.ecdf`. Figures 18.1–18.5 are drawings of formulas and are not
# ported.
#
# Original code for this chapter: the figure programs
# [`figure18_*.R`](original/) ([sources and licence](original/README.md)).

# %%
import warnings
from statistics import NormalDist

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hps_data import sim_draws
from hpsfit import scalars

warnings.filterwarnings("ignore")

sim = pd.read_csv(sim_draws())
u, z = sim.u.to_numpy(), sim.z.to_numpy()
n = len(u)
Phi = np.vectorize(NormalDist().cdf)

# %% [markdown]
# ## The empirical process on the book's grid
#
# ```r
# x <- (0:N)/N                                    # Figure 18.6, N = 10000
# v[i] <- (mean(e <= xi) - xi)*sqrt(n)
# x <- a*8 - 4                                    # Figure 18.7
# v[i] <- (mean(e <= xi) - pnorm(xi))*sqrt(n)
# ```


# %%
def process(var, grid, F):
    edf = sp.ecdf(sim, var)                       # value, freq, cum_freq, ecdf
    Fn = np.r_[0.0, edf.ecdf.to_numpy()][np.searchsorted(edf.value.to_numpy(), grid, side="right")]
    return Fn, (Fn - F(grid)) * np.sqrt(len(sim))


a = np.arange(10001) / 10000
xu, xz = a, a * 8 - 4
Fu, vu = process("u", xu, lambda x: x)
Fz, vz = process("z", xz, Phi)
ex18_6_process = scalars(max=vu.max(), min=vu.min(), argmax=xu[vu.argmax()], argmin=xu[vu.argmin()])
ex18_7_process = scalars(max=vz.max(), min=vz.min(), argmax=xz[vz.argmax()], argmin=xz[vz.argmin()])
print(ex18_6_process.params, ex18_7_process.params, sep="\n")

fig, axes = plt.subplots(2, 2, figsize=(9, 6))
axes[0, 0].step(xu, Fu, where="post")
axes[0, 0].plot(xu, xu, "--")
axes[0, 1].plot(xu, vu)
axes[1, 0].step(xz, Fz, where="post")
axes[1, 0].plot(xz, Phi(xz), "--")
axes[1, 1].plot(xz, vz)
axes[0, 0].set_title("EDF, uniform")
axes[0, 1].set_title("empirical process, uniform")
axes[1, 0].set_title("EDF, normal")
axes[1, 1].set_title("empirical process, normal")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Kolmogorov–Smirnov statistics
#
# ```stata
# ksmirnov u = u          // r(D_1) = D+, r(D_2) = D-, r(D)
# ksmirnov z = normal(z)
# ```


# %%
def ks(var, cdf):
    t = sp.ksmirnov(sim, var, cdf=cdf).table      # rows: var (D+), Cumulative (-D-), combined (D)
    return dict(D_plus=t.loc[var, "D"], D_minus=abs(t.loc["Cumulative", "D"]), D=t.loc["combined", "D"])


ex18_6_ks = scalars(**ks("u", "uniform"))
ex18_7_ks = scalars(**ks("z", "normal"))
print(ex18_6_ks.params, ex18_7_ks.params, sep="\n")
