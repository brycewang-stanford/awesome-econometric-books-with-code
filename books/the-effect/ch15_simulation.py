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
# # Chapter 15 — Simulation
#
# Huntington-Klein, *The Effect*, Chapter 15, in StatsPAI.
# [`stata/ch15.do`](stata/ch15.do) runs the chapter's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Stata's and NumPy's generators differ, so `effect_data.py` makes the draws
# once and both programs read them: every replication is the same data set.
# The book uses `set seed`, so its own numbers differ from these. Left out:
# the power loop over samples of 10,000 to 25,000.
#
# Original code for this chapter: [`Simulation.do`](original/Simulation.do),
# [`Simulation.py`](original/Simulation.py) and
# [`Simulation.R`](original/Simulation.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data, sim_path
from fxfit import Fit


def mc_mean(x):
    return Fit(pd.Series({"mean": np.mean(x)}), pd.Series({"mean": np.std(x, ddof=1)}))


# %% [markdown]
# ## 15.2 — Creating data
#
# ```stata
# g W = runiform(0, .1);  g X = runiform() < .2 + W;  g Y = 3*X + W + rnormal()
# create_panel_data 100 5
# create_het_data 500
# ```

# %%
d = pd.read_csv(sim_path("ch15_xy"))
d["W"] = .1 * d.u1
d["X"] = (d.u2 < .2 + d.W).astype(float)
d["Y"] = 3 * d.X + d.W + d.e
ex15_1_xy = sp.regress("Y ~ X + W", data=d)

p = pd.read_csv(sim_path("ch15_panel"))
p["ID"] = (p.i - 1) // 5
p["W2"] = p.groupby("ID").w2.transform("first")
p["X"] = 2 * p.w1 + 1.5 * p.W2 + p.ex
p["Y"] = 3 * p.X + p.w1 - 2 * p.W2 + p.ey
ex15_2_panel = sp.regress("Y ~ X + w1", data=p)

h = pd.read_csv(sim_path("ch15_xy"))
h["X"] = h.u1
h["Y"] = 3 * h.X + 5 * h.X * h.e
ex15_3_het = sp.regress("Y ~ X", data=h, robust="hc1")
print(ex15_3_het.summary())

# %% [markdown]
# ### Repeating an analysis: clustered errors
#
# `est_model 200 5`, many times. The estimate stays centred on 3.

# %%
c = pd.read_csv(sim_path("ch15_clus"))
c["ID"] = (c.i - 1) // 5
c["C"] = c.groupby(["rep", "ID"]).c.transform("first")
c["X"] = 2 * c.w + c.ex
c["Y"] = 3 * c.X + c.C + c.ey
est = [sp.regress("Y ~ X + w", data=g).params["X"] for _, g in c.groupby("rep")]
ex15_4_clus = mc_mean(est)
print(ex15_4_clus.params, ex15_4_clus.std_errors)

# %% [markdown]
# ## 15.3 — Trying out a new estimator
#
# Keep only the observations in the bottom and top 20% of X.

# %%
t = pd.read_csv(sim_path("ch15_tails"))
t["Y"] = 2 * t.x + t.e
rows = []
for _, g in t.groupby("rep"):
    g = g.sort_values("x")
    n = np.arange(1, len(g) + 1)
    tail = g[(n <= .2 * 1000) | (n >= (1 - .2) * 1000)]
    a = sp.regress("Y ~ x", data=tail)
    rows.append((a.params["x"], a.std_errors["x"], sp.regress("Y ~ x", data=g).params["x"]))
res = pd.DataFrame(rows, columns=["agus", "se", "regular"])
for v in res:
    globals()[f"ex15_5_{v}"] = mc_mean(res[v])
print(res.describe().loc[["mean", "std"]])

# %% [markdown]
# ## 15.3.3 — Breaking things: leaving out W
#
# Bias of the coefficient on X when W affects X and Y (200 replications of
# 2,000 observations, as in the book).

# %%
b = pd.read_csv(sim_path("ch15_bias"))
settings = [(0, 0), (0, 1), (1, 1), (.1, .1), (.5, .1), (.1, .5)]
table = {}
for k, (wx, wy) in enumerate(settings, start=1):
    d_ = b.assign(X=wx * b.w + b.ex)
    d_["Y"] = 5 * d_.X + wy * d_.w + d_.ey
    bias = [sp.regress("Y ~ X", data=g).params["X"] - 5 for _, g in d_.groupby("rep")]
    globals()[f"ex15_6_bias{k}"] = mc_mean(bias)
    table[f"W->X {wx}, W->Y {wy}"] = np.mean(bias)
print(pd.Series(table).round(4))

# %% [markdown]
# ## 15.4 — Power analysis by simulation
#
# The share of 500 samples of 2,000 in which the girl × training interaction
# is significant at 5%, for several sizes of the interaction.

# %%
pw = pd.read_csv(sim_path("ch15_power"))
pw["Training"] = (pw.u + .1 * pw.w < .5).astype(float)
power = {}
for k, diff in enumerate([.8, 1.6, 2.4, 3.2], start=1):
    d_ = pw.assign(Test=2 * pw.Training + diff * pw.girl * pw.Training + 4 * pw.w + 9 * pw.e)
    sig = [sp.regress("Test ~ girl * Training + w", data=g).pvalues["girl:Training"] < .05
           for _, g in d_.groupby("rep")]
    power[diff] = float(np.mean(sig))
    globals()[f"ex15_7_power{k}"] = power[diff]
print(power)

# %% [markdown]
# ## 15.5 — The bootstrap
#
# ```stata
# sysuse auto.dta
# bootstrap, reps(1000): est_model     // reg price mpg weight
# ```

# %%
auto = read_data("auto")
ex15_8_auto = sp.regress("price ~ mpg + weight", data=auto)
boot = sp.bootstrap(auto, lambda x: sp.regress("price ~ mpg + weight", data=x).params["mpg"], n_boot=1000, seed=1000)
print(ex15_8_auto.summary())
print(f"bootstrap standard error of mpg: {boot.se:.3f} (analytic {ex15_8_auto.std_errors['mpg']:.3f})")
