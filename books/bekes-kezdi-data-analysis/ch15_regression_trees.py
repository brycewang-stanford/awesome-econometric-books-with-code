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
# # Chapter 15 — Regression Trees
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 15, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Predicting used car value with regression trees* (Toyota
# Camrys in Chicago and Los Angeles). The authors' code is in R only:
# [`ch15-used-cars-cart.R`](original/ch15-used-cars-cart/ch15-used-cars-cart.R).
# Stata reference, written for this port: [`stata/ch15.do`](stata/ch15.do).
#
# **What is ported.** The sample, the training/test split and the three
# linear regressions the trees are compared with (their test-set RMSE).
# **What is not.** The regression trees (`rpart`) and the loess benchmark.
# StatsPAI has no CART, and Stata has no built-in CART to check one
# against. The benchmark is R's `loess` (local quadratic fits on a span
# of 0.75, interpolated from a k-d tree), which is not `lowess`:
# `sp.lowess` implements Stata's and R's `lowess`, and Stata has no
# `loess`. The tree results of the book are not reproduced here.
#
# The split is random (R's `set.seed(20180122)`); it is drawn once in
# `bk_sim.py` and shared with Stata, so the RMSEs differ from the book's.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import scalars, stats

# %% [markdown]
# ## Data
#
# The Chapter 13 filters on both cities, as in the R script: a missing
# condition counts as *good*, pickups are dropped with trucks.

# %%
cars = read("used-cars_2cities_prep.dta")
cars["rowid"] = np.arange(1, len(cars) + 1)
cars.loc[cars["condition"] == "NA", "condition"] = "good"   # data$condition[is.na(...)] <- "good"
cars = cars[cars["Hybrid"] == 0]
cars = cars[cars["fuel"] == "gas"]
cars = cars[~cars["condition"].isin(["new", "fair"])]
cars = cars[(cars["price"] >= 500) & (cars["price"] <= 25000) & (cars["odometer"] <= 100)]
cars = cars[~((cars["price"] < 1000) & ((cars["condition"] == "like new") | (cars["age"] < 8)))]
cars = cars[(cars["transmission"] != "manual") & ~cars["type"].isin(["truck", "pickup"])].copy()
cars["cond_excellent"] = (cars["condition"] == "excellent").astype(int)
cars["cond_good"] = (cars["condition"] == "good").astype(int)
cars["cond_likenew"] = (cars["condition"] == "like new").astype(int)
cars["cylind6"] = (cars["cylinders"] == "6 cylinders").astype(int)
cars["chicago"] = (cars["area"] == "chicago").astype(int)
cars["agesq"], cars["odometersq"] = cars["age"] ** 2, cars["odometer"] ** 2
ex15_1_summ = scalars(**{f"{s}_{v}": stats(cars[v], s).params[s] for v in ("price", "age", "odometer")
                         for s in ("N", "mean", "sd", "min", "p50", "max")})

# %%
# 70% training sample: the rows with the smallest shared draws
cars = cars.merge(draws("ch15_split"), on="rowid", how="left").sort_values("u", kind="mergesort")
cars["train"] = (np.arange(1, len(cars) + 1) <= np.floor(0.7 * len(cars))).astype(int)
train, test = cars[cars["train"] == 1], cars[cars["train"] == 0]
ex15_1_split = scalars(n_train=len(train), n_test=len(test))

# %% [markdown]
# ## Linear regressions on the training sample, RMSE on the test sample

# %%
models = {
    1: "age",
    2: "age + odometer + LE + XLE + SE + cond_excellent + cond_good + cylind6 + dealer + chicago",
    3: "age + agesq + odometer + odometersq + LE + XLE + SE + cond_excellent + cond_good + cylind6 + dealer + chicago",
}
rmse = {}
for i, rhs in models.items():
    r = sp.regress(f"price ~ {rhs}", data=train)
    globals()[f"ex15_2_linreg{i}"] = r
    rmse[f"linreg{i}"] = np.sqrt(((test["price"] - np.asarray(r.predict(test), float)) ** 2).mean())
ex15_2_rmse = scalars(**rmse)
print(sp.esttab(ex15_2_linreg1, ex15_2_linreg2, ex15_2_linreg3))
print(pd.Series(rmse).round(1))

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(train["age"], train["price"], s=8)
xs = np.array([train["age"].min(), train["age"].max()])
b = ex15_2_linreg1.params
ax.plot(xs, b["Intercept"] + b["age"] * xs, color="C2")
ax.set(xlabel="Age (years)", ylabel="Price (US dollars)")
plt.show()

# %%
PARITY_NOTES = {}
