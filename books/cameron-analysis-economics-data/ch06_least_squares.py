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
# # Chapter 6 — The least squares estimator
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): a regression on
# five generated observations, three regressions on generated samples of
# 30, and the distribution of slopes over 400 generated samples and 400
# samples from the 1880 Census. The Stata reference run is
# [`stata/ch06.do`](stata/ch06.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress y x` | `sp.regress("y ~ x", data=d)` |
# | `set seed 12345` … `rnormal(3,1)` | NumPy draws (seed 12345), saved for Stata |
#
# The five generated observations (`generateddata`) and the 400 slopes are
# the book's saved data, so those numbers are the book's (slope 2.81,
# intercept 2.81 for the five observations). The three samples of 30 are
# drawn in Python (`numpy.random.default_rng(12345)`) and read by Stata,
# so they are not the book's draws.
#
# **Not covered.** The figures.
#
# Original code for this chapter: [`aed_ch06.do`](original/stata/aed_ch06.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import CACHE, read
from aedfit import fitstats, summ

csv = CACHE / "csv"
csv.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## 6.1 Population and sample model: five generated observations

# %%
gen = read("generateddata")
sec6_1_summ = summ(gen, ["x", "Eygivenx", "u", "y"])
sec6_1_reg = sp.regress("y ~ x", data=gen)
print(sec6_1_reg.summary())
sec6_1_fit = fitstats(sec6_1_reg)

# %% [markdown]
# ## 6.2 Examples of sampling from a population: three samples of 30
#
# y = 1 + 2x + u with x ~ N(3, 1) and u ~ N(0, 2²).

# %%
rng = np.random.default_rng(12345)
sim = pd.DataFrame()
for j in (1, 2, 3):
    sim[f"x{j}"] = rng.normal(3, 1, size=30)
    sim[f"u{j}"] = rng.normal(0, 2, size=30)
    sim[f"y{j}"] = 1 + 2 * sim[f"x{j}"] + sim[f"u{j}"]
sim.to_csv(csv / "ch06_samples.csv", index=False, float_format="%.17g")
for j in (1, 2, 3):
    globals()[f"sec6_2_reg{j}"] = sp.regress(f"y{j} ~ x{j}", data=sim)
print(sp.regtable(sec6_2_reg1, sec6_2_reg2, sec6_2_reg3))

# %% [markdown]
# ## 6.3 Properties of the least squares estimator: 400 generated samples

# %%
greg = read("generatedregressions")
sec6_3_generated = summ(greg, ["slope", "seslope", "intercept", "seintercept", "rsquared", "numobs"])
creg = read("censusregressions")
sec6_3_census = summ(creg, ["slope", "seslope", "intercept", "seintercept", "numobs"])
print(sp.sumstats(greg, ["slope", "seslope", "intercept", "rsquared"], stats=["n", "mean", "sd", "min", "max"]))
