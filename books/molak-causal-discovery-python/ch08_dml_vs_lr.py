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
# # Chapter 8 — Causal models: assumptions and challenges
#
# Molak, *Causal Inference and Discovery in Python* (Packt, 2023), Chapter 8,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Book (DoWhy 0.8) | StatsPAI | Stata |
# |---|---|---|
# | `backdoor.linear_regression` in a loop | `sp.regress("Y ~ X + Q", data=df)` | `regress Y X Q` by draw |
# | `backdoor.econml.dml.DML` (boosting) in a loop | `sp.dml(..., ml_g=GradientBoostingRegressor(), ...)` | — |
# | `df[df.C == 1].Y.mean()` | `sp.sumstats(df, ["Y"], by="C")` | `summarize Y if C == 1` |
#
# **The simulation (c5).** The five-node graph of Chapter 7 is drawn
# 20 times for each of four sample sizes (30, 100, 1,000, 10,000) and eight
# noise levels, and the effect of X on Y (true value 0.7) is estimated by
# linear regression on the backdoor set {Q} and by DML with boosting. The
# notebook sets no seed; this port sets `np.random.seed(45)` and draws the
# data in the book's order, so its numbers differ from the book's.
#
# **What is compared with Stata.** The mean of the 20 linear-regression
# estimates for each sample size at noise level 0.3 (the level the book
# plots), from the saved draws. The DML reruns use boosting, which Stata
# lacks; they are run at noise 0.3 for sample sizes up to 1,000 and shown,
# not compared (the book's 10,000-row boosting fits take minutes each round
# and add nothing to the comparison).
#
# **Not covered.** The positivity illustration (c10–c15: a deterministic
# function drawn on two grids, no estimate), the graphs and the plots.
#
# Original code for this chapter:
# [`Chapter_08.ipynb`](original/Chapter_08.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import GradientBoostingRegressor
from cdfit import scalars, write_sim

TRUE_EFFECT = .7
sample_sizes = [30, 100, 1000, 10000]
noise_coefs = [.1, .2, .3, .4, .5, .6, .7, .8]
n_samples = 20

# %% [markdown]
# ## The draws, in the book's order (c5)

# %%
np.random.seed(45)
draws = []
for sample_size in sample_sizes:
    for noise_coef in noise_coefs:
        for i in range(n_samples):
            S = np.random.random(sample_size)
            Q = 0.2 * S + noise_coef * np.random.random(sample_size)
            X = 0.14 * Q + noise_coef * np.random.random(sample_size)
            Y = TRUE_EFFECT * X + 0.11 * Q + 0.32 * S + noise_coef * np.random.random(sample_size)
            P = 0.43 * X + 0.21 * Y + noise_coef * np.random.random(sample_size)
            draws.append((sample_size, noise_coef, i,
                          pd.DataFrame({"S": S, "Q": Q, "X": X, "Y": Y, "P": P})))

# %% [markdown]
# ## Linear regression on the backdoor set, every draw

# %%
results = pd.DataFrame([
    {"sample_size": n, "noise_coef": nc, "draw": i,
     "estimate_lr": sp.regress("Y ~ X + Q", data=d).params["X"]}
    for n, nc, i, d in draws])
results["error_lr"] = results["estimate_lr"] - TRUE_EFFECT
print(results.pivot_table(index="noise_coef", columns="sample_size",
                          values="error_lr", aggfunc=lambda e: np.mean(np.abs(e))).round(4))

# %% [markdown]
# ## Example 8.1 — mean linear-regression estimate by sample size, noise 0.3
#
# Stata: `regress y x q` on each saved draw, then the mean of `_b[x]`.

# %%
noise3 = [(n, i, d) for n, nc, i, d in draws if nc == .3]
write_sim("ch08_noise3", pd.concat(
    [d.assign(n=n, draw=i) for n, i, d in noise3], ignore_index=True))
m = results[results.noise_coef == .3].groupby("sample_size")["estimate_lr"].mean()
ex8_1 = scalars(**{f"mean_n{n}": m[n] for n in sample_sizes})
print(ex8_1)

# %% [markdown]
# ## DML with boosting at noise 0.3 (shown, not compared)

# %%
dml = []
for n, i, d in noise3:
    if n > 1000:
        continue
    r = sp.dml(d, y="Y", treat="X", covariates=["Q"], model="plr",
               ml_g=GradientBoostingRegressor(random_state=0),
               ml_m=GradientBoostingRegressor(random_state=0))
    dml.append({"sample_size": n, "estimate_dml": r.estimate})
dml = pd.DataFrame(dml)
dml["abs_error_dml"] = (dml["estimate_dml"] - TRUE_EFFECT).abs()
print(dml.groupby("sample_size")[["estimate_dml", "abs_error_dml"]].mean().round(4))

# %% [markdown]
# ## Example 8.2 — selection bias (c19–c20)
#
# Damage severity Y rises with T; only units with T + Y < 100 come back
# (C = 1). The mean severity among those who came back understates the mean
# in the population. Stata: `summarize y`, `summarize y if c == 1` and
# `if c == 0`.

# %%
np.random.seed(45)
SAMPLE_SIZE = 1000
T = np.random.uniform(20, 110, SAMPLE_SIZE)
Y = T + np.random.uniform(0, 40, SAMPLE_SIZE)
C = (T + Y < 100).astype("int")
sel = write_sim("ch08_selection", pd.DataFrame({"T": T, "Y": Y, "C": C}))
ss = sp.sumstats(sel, ["Y"], by="C", output="numeric")
print(ss)
ex8_2 = scalars(mean_all=sel["Y"].mean(),
                mean_c1=sel.loc[sel.C == 1, "Y"].mean(),
                mean_c0=sel.loc[sel.C == 0, "Y"].mean())
print(ex8_2)
