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
# # Chapter 6 — Regression Discontinuity
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/06-Regression_Discontinuity.html)),
# Chapter 6, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `rddensity bac1, c(0.08) plot` | `sp.rddensity(df, x="bac1", c=0.08)` | `rddensity` |
# | `reg y dui##c.bac1 if ..., robust` | `sp.regress("y ~ dui + bac1_c + dui:bac1_c", robust="hc1")` | same |
# | `cmogram y bac1_orig, cut(0.08) lfit` | a binned scatter with linear fits on each side (picture only) | – |
#
# The Remix keeps one data exercise in its RD chapter, Hansen (2015) on drunk
# driving, with the code of the 1st edition's `hansen1.do` and `hansen2.do`
# (see [`../causal-inference-mixtape/`](../causal-inference-mixtape/)). The
# data are in the `causal-inference-class` repository.
#
# Original code for this chapter:
# [`06-Regression_Discontinuity.do`](original/06-Regression_Discontinuity.do)
# and [`.R`](original/06-Regression_Discontinuity.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from rmx_data import read_class
from rmxfit import nums

# %% [markdown]
# ## 6.6 — DUI and recidivism: is the running variable manipulated?
#
# Drivers with a blood alcohol content (BAC) of 0.08 or more face harsher
# punishment. If drivers or officers could manipulate the measured BAC, the
# density would jump at 0.08. The book plots the histogram and runs the
# Cattaneo–Jansson–Ma density test.

# %%
dwi = read_class("hansen_dwi.dta")
plt.hist(dwi["bac1"], bins=np.arange(0, dwi["bac1"].max() + 0.001, 0.001), color="gray")
plt.axvline(0.08, color="black")
plt.title("BAC Histogram")
plt.show()

density = sp.rddensity(dwi, x="bac1", c=0.08)
sec6_6_density = nums(T=density.estimate, p=density.pvalue)
print(f"T = {density.estimate:.4f}, p = {density.pvalue:.4f}")

# %% [markdown]
# No evidence of manipulation at the threshold.
#
# ## 6.6 — Covariate balance at the threshold (`hansen2.do`)
#
# Within 0.05 of the threshold, regress each driver characteristic on the
# treatment dummy, the centred running variable and their interaction. The
# jump at 0.08 should be zero for every predetermined characteristic.
#
# A float-precision trap: `bac1` is stored as a 4-byte float and Stata
# compares it with the 8-byte literal 0.08. The float nearest 0.08 is
# 0.0799999982, so `bac1>=0.08` is false for the drivers measured at exactly
# 0.080, and the window edges move the same way. NumPy would compare in
# single precision; widening to double first reproduces the book's code.

# %%
dwi["bac1"] = dwi["bac1"].astype("float64")
print(f"drivers at BAC = 0.080 coded dui = 0 by the book's code: "
      f"{(dwi['bac1'] == float(np.float32(0.08))).sum()}")
dwi["dui"] = (dwi["bac1"] >= 0.08).astype(int)
dwi["bac1_c"] = dwi["bac1"] - 0.08
near = dwi[(dwi["bac1"] >= 0.03) & (dwi["bac1"] <= 0.13)]
balance = {y: sp.regress(f"{y} ~ dui + bac1_c + dui:bac1_c", data=near, robust="hc1")
           for y in ["male", "white", "aged", "acc"]}
sec6_6_bal_male, sec6_6_bal_white, sec6_6_bal_aged, sec6_6_bal_acc = balance.values()
print(sp.regtable(*balance.values(), dep_var_labels=list(balance)))

# %% [markdown]
# The book's pictures use `cmogram`: means of each characteristic in bins of
# BAC with a linear fit on each side of 0.08.

# %%
near = near.assign(bin=(near["bac1"] // 0.002) * 0.002 + 0.001)
fig, axes = plt.subplots(2, 2, figsize=(9, 6))
for ax, y, title in zip(axes.flat, ["male", "white", "aged", "acc"],
                        ["Male Driver", "White Driver", "Age of Driver", "Driver in Accident"]):
    means = near.groupby("bin")[y].mean()
    ax.scatter(means.index, means.values, s=8, color="black")
    for side in (near["dui"] == 0, near["dui"] == 1):
        b = np.polyfit(near.loc[side, "bac1"], near.loc[side, y], 1)
        xs = np.linspace(near.loc[side, "bac1"].min(), near.loc[side, "bac1"].max(), 2)
        ax.plot(xs, np.polyval(b, xs), color="gray")
    ax.axvline(0.08, ls="--", color="black")
    ax.set_title(title)
fig.suptitle("Covariate Balance Across the BAC Running Variable")
plt.tight_layout()
plt.show()
