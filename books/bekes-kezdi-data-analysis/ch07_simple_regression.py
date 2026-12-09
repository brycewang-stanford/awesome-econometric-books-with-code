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
# # Chapter 7 — Simple Regression
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Finding a good deal among hotels with simple regression*, and
# the OLS simulation. The authors' code:
# [`ch07-hotels-simple-reg.do`](original/ch07-hotels-simple-reg/ch07-hotels-simple-reg.do),
# [`ch07-ols-simulation.do`](original/ch07-ols-simulation/ch07-ols-simulation.do).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import bystats, cut_at, scalars, stats

# %% [markdown]
# ## The hotels: Vienna, 3–4 stars, below 600 euros

# %%
hotels = read("hotels-vienna.dta")
hotels = hotels[hotels["stars"].between(3, 4) & (hotels["accommodation_type"] == "Hotel")
                & ~(hotels["price"] > 600)]
print(hotels["city_actual"].value_counts())
hotels = hotels[hotels["city_actual"] == "Vienna"].copy()
# Stata: tabstat price, s(mean sd min p50 p95 max n); tabstat distance, s(mean sd min p50 max n)
ex7_1_price = stats(hotels["price"], "mean", "sd", "min", "p50", "p95", "max", "N")
ex7_1_distance = stats(hotels["distance"], "mean", "sd", "min", "p50", "max", "N")

# %% [markdown]
# ## Conditional means: two, four and seven distance bins

# %%
# Stata: generate dist_2groups = distance >= 2
hotels["dist_2groups"] = (hotels["distance"] >= 2).astype(int)
ex7_2_dist2 = bystats(hotels, "distance", "dist_2groups", "mean", "sd", "min", "max", "N")
ex7_2_price2 = bystats(hotels, "price", "dist_2groups", "mean", "sd", "min", "p25", "p50", "p75", "max", "N")
# Stata: egen dist4groups = cut(distance), at(0 1 2 3 7); +0.5; 3.5 -> 5
hotels["dist4groups"] = cut_at(hotels["distance"], [0, 1, 2, 3, 7]) + 0.5
hotels.loc[hotels["dist4groups"] == 3.5, "dist4groups"] = 5
ex7_2_dist4 = bystats(hotels, "distance", "dist4groups", "min", "mean", "max", "p95", "N")
ex7_2_price4 = bystats(hotels, "price", "dist4groups", "mean", "sd", "min", "p25", "p50", "p75", "p95",
                       "max", "N")
# Stata: egen dist7groups = cut(distance), at(0(1)7)
hotels["dist7groups"] = cut_at(hotels["distance"], range(0, 8))
ex7_2_dist7 = bystats(hotels, "distance", "dist7groups", "min", "max", "N")
ex7_2_price7 = bystats(hotels, "price", "dist7groups", "mean")
print(hotels.groupby("dist4groups")["price"].agg(["mean", "size"]))

# %% [markdown]
# ## Lowess (Figure 7.3)
#
# `sp.lowess` with Stata's convention (centred windows of 80% of the
# observations, tricube weights, no robustness iterations). The smoothed
# values are compared through their distribution.

# %%
# Stata: lowess price distance, bwidth(0.8) generate(price_lowess)
lw = sp.lowess(hotels, "price", "distance", bwidth=0.8)
ex7_2_lowess = stats(lw.fitted, "mean", "sd", "min", "p25", "p50", "p75", "max", "N")
fig, ax = plt.subplots(figsize=(5, 3))
ax.scatter(hotels["distance"], hotels["price"], s=8)
ax.plot(lw.table["x"], lw.table["fitted"], color="green", lw=2)
ax.set_xlabel("Distance to city center (miles)"); ax.set_ylabel("Price (US dollars)")
plt.show()

# %% [markdown]
# ## The regression line

# %%
# Stata: regress price distance
ex7_3_reg = sp.regress("price ~ distance", data=hotels)
print(ex7_3_reg.summary())
hotels["pred_price"] = ex7_3_reg.predict(hotels)
hotels["e"] = hotels["price"] - hotels["pred_price"]
# Stata: sort e; list hotel_id distance price pred_price e if _n <= 5
# (two hotels have the same residual: ties are broken by hotel_id)
best = hotels.sort_values(["e", "hotel_id"]).head(5)
print(best[["hotel_id", "distance", "price", "pred_price", "e"]])
ex7_3_deals = scalars(**{f"e{i + 1}": e for i, e in enumerate(best["e"])},
                      **{f"id{i + 1}": h for i, h in enumerate(best["hotel_id"])})
ex7_3_resid = stats(hotels["e"], "sd", "min", "max")
fig, ax = plt.subplots(1, 2, figsize=(10, 3))
ax[0].scatter(hotels["distance"], hotels["price"], s=8)
xs = np.linspace(0, 7, 50)
ax[0].plot(xs, ex7_3_reg.params["Intercept"] + ex7_3_reg.params["distance"] * xs, color="green")
ax[1].hist(hotels["e"], bins=20)
plt.show()

# %% [markdown]
# ## Case study 7.2 — OLS on simulated data
#
# 100 draws of y = 2 + 0.5 x + u (the draws are shared with Stata).

# %%
sim = draws("ch07_ols")
ex7_4_sim = sp.regress("y ~ x", data=sim)
ex7_4_means = scalars(meany=sim["y"].mean(), meanx=sim["x"].mean())
print(ex7_4_sim.summary())
