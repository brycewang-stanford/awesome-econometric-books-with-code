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
# # Chapter 3 — The sample mean
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): coin tosses,
# the 400 sample means of 30 coin tosses, the 100 sample means of ages from
# the 1880 US Census, and computer-generated samples. The Stata reference
# run is [`stata/ch03.do`](stata/ch03.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `summarize x` | `sp.sumstats(d, ["x"], stats=["mean", "sd", "min", "max", "n"])` |
# | `set seed 10101` … `runiform()`, `rnormal()`, `simulate` | NumPy draws (seed 10101), saved for Stata |
#
# **Simulations.** Stata and NumPy draw different random numbers, so the
# simulated samples here are not the book's: the draws are made once in
# Python (`numpy.random.default_rng(10101)`), written to the data cache,
# and the Stata reference run reads the same draws. The book's own 400 coin
# toss means and the 100 Census means are the saved data sets
# `cointossmeans` and `censusagemeans`, and those numbers are the book's
# (mean of the 400 means 0.4994, standard deviation 0.0863).
#
# **Not covered.** The histograms (Figures 3.1–3.3).
#
# Original code for this chapter: [`aed_ch03.do`](original/stata/aed_ch03.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import CACHE, read
from aedfit import summ

csv = CACHE / "csv"
csv.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(10101)

# %% [markdown]
# ## 3.2 One sample of 30 tosses of a fair coin

# %%
toss = pd.DataFrame({"u": rng.uniform(size=30)})
toss["x"] = (toss["u"] > 0.5).astype(float)
toss.to_csv(csv / "ch03_toss.csv", index=False, float_format="%.17g")
sec3_2_toss = summ(toss, ["x"])
print(sp.sumstats(toss, ["x"], stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## The 400 sample means of the book (`cointossmeans`)

# %%
ctm = read("cointossmeans")
sec3_2_means = summ(ctm, ["xbar", "stdev", "numobs"])
print(sp.sumstats(ctm, ["xbar", "stdev", "numobs"], stats=["n", "mean", "sd", "min", "max"]))

# %% [markdown]
# ## 3.4 Sampling from a finite population: 100 means of ages, 1880 Census

# %%
cam = read("censusagemeans")
sec3_4_census = summ(cam, ["mean", "stdev", "numobs"])

# %% [markdown]
# ## 3.7 Computer generation of a random sample
#
# One sample of 100 draws of x ~ U(3, 9) and y ~ N(5, 2²), then 400
# samples of 30 coin tosses, each summarized by its mean and standard
# deviation (the book's `simulate ..., reps(400)`).

# %%
one = pd.DataFrame({"x": rng.uniform(3, 9, size=100), "y": rng.normal(5, 2, size=100)})
one.to_csv(csv / "ch03_xy.csv", index=False, float_format="%.17g")
sec3_7_xy = summ(one, ["x", "y"])

u = rng.uniform(size=(400, 30))
tosses = pd.DataFrame({"sample": np.repeat(np.arange(1, 401), 30), "x": (u.ravel() > 0.5).astype(float)})
tosses.to_csv(csv / "ch03_tosses.csv", index=False, float_format="%.17g")
sims = tosses.groupby("sample")["x"].agg(xbar="mean", stdev="std", numobs="count").reset_index()
sec3_7_sim = summ(sims, ["xbar", "stdev", "numobs"])
print(sp.sumstats(sims, ["xbar", "stdev", "numobs"], stats=["n", "mean", "sd", "min", "max"]))
