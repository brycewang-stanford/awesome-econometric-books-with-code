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
# # Chapter 19 — A Framework for Causal Analysis
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 19, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Food and health* (NHANES, adults aged 30–59): fruit and
# vegetable consumption, blood pressure, and the confounders the chapter
# discusses. The authors' code:
# [`ch19-food-health.do`](original/ch19-food-health/ch19-food-health.do)
# (descriptives and fitted lines) and
# [`ch19-food-health.R`](original/ch19-food-health/ch19-food-health.R)
# (the table of the four regressions, HC1 standard errors).
# Stata reference: [`stata/ch19.do`](stata/ch19.do). The data-construction
# script (`ch19_food-health-maker`) is not ported: the clean
# `food-health.dta` is in the authors' data repository.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import scalars, stats

# %%
food = read("food-health.dta")
food["fv"] = food["veggies_n_fruits_gr"]
food["bp"] = food["blood_pressure"]
ex19_1_fv_all = stats(food["fv"], "N", "mean", "sd", "min", "p50", "p99", "max")
# exerc = paq655 if paq655<=7; replace exerc = 0 if paq650==2
food["exerc"] = food["paq655"].where(food["paq655"] <= 7)
food.loc[food["paq650"] == 2, "exerc"] = 0
food["pchips"] = food["gr_potato_chips"]
# keep if age>=30 & age<60; drop if fv>3200 (missing fv is > 3200); drop if bp==.
food = food[(food["age"] >= 30) & (food["age"] < 60)]
food = food[(food["fv"] <= 3200) & food["bp"].notna()].copy()
ex19_1_exerc = scalars(**{f"n_{int(k)}": v for k, v in food["exerc"].value_counts().sort_index().items()},
                       n_missing=food["exerc"].isna().sum())
ex19_1_desc = scalars(**{f"{s}_{v}": stats(food[v], s).params[s] for v in ("bp", "fv")
                         for s in ("mean", "p50", "sd", "min", "max", "N")})
print(food[["bp", "fv"]].describe().round(1))

# %% [markdown]
# ## Blood pressure and fruit and vegetables; fruit and vegetables and the confounders

# %%
food["lninc"] = np.log(food["hh_income_percap"])
ex19_2_bp_fv = sp.regress("bp ~ fv", data=food, robust="hc1")
ex19_2_fv_lninc = sp.regress("fv ~ lninc", data=food, robust="hc1")
ex19_2_fv_exerc = sp.regress("fv ~ exerc", data=food, robust="hc1")
ex19_2_fv_pchips = sp.regress("fv ~ pchips", data=food, robust="hc1")
print(sp.esttab(ex19_2_bp_fv, ex19_2_fv_lninc, ex19_2_fv_exerc, ex19_2_fv_pchips))

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].scatter(food["fv"], food["bp"], s=4)
xs = np.array([0, 3200])
axes[0].plot(xs, ex19_2_bp_fv.params["Intercept"] + ex19_2_bp_fv.params["fv"] * xs, color="C2")
axes[0].set(xlabel="Fruit and vegetables per day (grams)", ylabel="Blood pressure (systolic+diastolic)")
axes[1].scatter(food["lninc"], food["fv"], s=4)
xs = np.array([food["lninc"].min(), food["lninc"].max()])
axes[1].plot(xs, ex19_2_fv_lninc.params["Intercept"] + ex19_2_fv_lninc.params["lninc"] * xs, color="C2")
axes[1].set(xlabel="Log household income per capita", ylabel="Fruit and vegetables per day (grams)")
plt.show()

# %%
PARITY_NOTES = {}
