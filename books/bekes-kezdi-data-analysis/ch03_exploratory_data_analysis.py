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
# # Chapter 3 — Exploratory Data Analysis
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Six case studies: *Finding a good deal among hotels* (data exploration),
# *Comparing hotel prices in Europe: Vienna vs. London*, *Measuring home
# team advantage in football*, *Distributions of body height and income*,
# *Size distribution of Japanese cities* and the simulated theoretical
# distributions. The authors' code is in [`original/`](original/)
# (`ch03-*`). Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# The histograms and density plots are drawn with matplotlib; the numbers
# behind them (counts, means, medians, standard deviations, skewness) are
# checked against Stata.
#
# Original code for this chapter:
# [`ch03-city-size-japan/`](original/ch03-city-size-japan/),
# [`ch03-distributions-height-income/`](original/ch03-distributions-height-income/),
# [`ch03-football-home-advantage/`](original/ch03-football-home-advantage/),
# [`ch03-hotels-europe-compare/`](original/ch03-hotels-europe-compare/),
# [`ch03-hotels-vienna-explore/`](original/ch03-hotels-vienna-explore/) and
# [`ch03-simulations/`](original/ch03-simulations/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import bystats, counts, scalars, stats

# %% [markdown]
# ## Case study 3.1 — Finding a good deal among hotels: data exploration

# %%
# Stata: keep if city == "Vienna"; keep if accommodation_type == "Hotel"
vienna = read("hotels-vienna.dta")
h = vienna[(vienna["city"] == "Vienna") & (vienna["accommodation_type"] == "Hotel")]
ex3_1_n = scalars(N=len(h))
# Stata: histogram stars, discrete frequency
print(sp.tab(h, "stars"))
ex3_1_stars = counts(h["stars"])

# %%
# Stata: keep if accommodation_type == "Hotel"; keep if stars >= 3 & stars <= 4; keep if price < 1000
h = vienna[(vienna["accommodation_type"] == "Hotel") & vienna["stars"].between(3, 4)
           & (vienna["price"] < 1000)]
# Stata: table city stars, statistic(frequency)
print(pd.crosstab(h["city"], h["stars"]))
ex3_1_filtered = scalars(N=len(h), **{f"n_{s}": (h["stars"] == s).sum()
                                      for s in sorted(h["stars"].unique())})
ex3_1_price = stats(h["price"], "N", "mean", "sd", "min", "p25", "p50", "p75", "max")
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
ax[0].hist(h["price"], bins=np.arange(0, 1000, 40))
ax[1].hist(h["distance"], bins=np.arange(0, 14, 0.5))
plt.show()
# Stata: count if distance > 8; drop if distance > 8; tabulate city_actual; keep if city_actual == "Vienna"
far = (h["distance"] > 8).sum()
h = h[~(h["distance"] > 8)]
print(h["city_actual"].value_counts().sort_index())
ex3_1_city_actual = counts(h["city_actual"])
ex3_1_final = scalars(far=far, N=(h["city_actual"] == "Vienna").sum())

# %% [markdown]
# ## Case study 3.2 — Comparing hotel prices in Europe: Vienna vs. London

# %%
# Stata: use hotels-europe_price; merge m:m hotel_id using hotels-europe_features
# (the features file has one row per hotel, so this is a many-to-one merge)
europe = read("hotels-europe_price.dta").merge(read("hotels-europe_features.dta"), on="hotel_id",
                                                how="outer")
vl = europe[(europe["year"] == 2017) & (europe["month"] == 11) & (europe["weekend"] == 0)
            & europe["city"].isin(["Vienna", "London"]) & (europe["accommodation_type"] == "Hotel")
            & europe["stars"].between(3, 4) & europe["city_actual"].isin(["Vienna", "London"])
            & (europe["price"] < 1000)]
print(sp.tab(vl, "city"))
ex3_2_city = counts(vl["city"])

# %%
# Stata: tabstat price, s(n mean median min max sd) by(city)
#        table city, statistic(skewness price)
ex3_2_price = bystats(vl, "price", "city", "N", "mean", "p50", "min", "max", "sd", "skewness")
print(ex3_2_price.params.round(2))
# Stata: display (r(mean) - r(p50)) / r(sd)   (London, then Vienna)
ex3_2_skew = scalars(**{c: (g["price"].mean() - g["price"].median()) / g["price"].std()
                        for c, g in vl.groupby("city") if c in ("London", "Vienna")})
fig, ax = plt.subplots(figsize=(5, 3))
for c, g in vl.groupby("city"):
    g["price"].plot.kde(ax=ax, label=c)
ax.set_xlim(0, 500)
ax.legend()
plt.show()

# %% [markdown]
# ## Case study 3.3 — Measuring home team advantage in football

# %%
# Stata: keep if season == 2016; generate home_goaladv = goals_home - goals_away
games = read("epl_games.dta")
games = games[games["season"] == 2016].copy()
games["home_goaladv"] = games["goals_home"] - games["goals_away"]
games["home_goaldir"] = np.sign(games["home_goaladv"])
# Stata: tabstat home_goaladv, s(mean sd n); tabulate home_goaldir
ex3_3_goaladv = stats(games["home_goaladv"], "mean", "sd", "N")
ex3_3_dir = counts(games["home_goaldir"])
print(ex3_3_goaladv.params, ex3_3_dir.params, sep="\n")

# %% [markdown]
# ## Case study 3.4 — Distributions of body height and income
#
# Women aged 55 to 59 in the Health and Retirement Study, 2014.

# %%
hrs = read("hrs_height_income.dta")
w = hrs[(hrs["age"] >= 55) & (hrs["age"] < 60) & (hrs["female"] == 1)]
# Stata: summarize height if ...; tabulate height if height > 1.80 & ...
ex3_4_height = stats(w["height"], "N", "mean", "sd", "min", "max")
ex3_4_tall = counts(w.loc[w["height"] > 1.80, "height"])
hh = w[w["height"] > 1.3]
ex3_4_height13 = stats(hh["height"], "N", "mean", "sd", "min", "max")
# Stata: count if hhincome < 1, > 1000, == ., between
inc = w["hhincome"]
ex3_4_income_counts = scalars(N=len(w), below1=(inc < 1).sum(), above1000=(inc > 1000).sum(),
                              missing=inc.isna().sum(), between=((inc > 1) & (inc < 1000)).sum())
mid = w[(inc > 1) & (inc < 1000)]
ex3_4_income = stats(mid["hhincome"], "N", "mean", "sd", "p50", "skewness")
lnincome = np.log(w["hhincome"])
ex3_4_lnincome = stats(lnincome[(lnincome > 0) & (w["hhincome"] < 1000)], "N", "mean", "sd", "p50",
                       "skewness")
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
ax[0].hist(hh["height"], bins=np.arange(1.3, 2.0, 0.025))
ax[1].hist(lnincome[(lnincome > 0) & (w["hhincome"] < 1000)], bins=np.arange(0, 7.5, 0.25))
plt.show()

# %% [markdown]
# ## Case study 3.5 — Size distribution of Japanese cities

# %%
japan = read("city-size-japan.csv")
# Stata: generate pop = pop_2015/1000; gsort -pop; generate rank = _n
japan["pop"] = japan["pop_2015"] / 1000
japan["lnpop"] = np.log(japan["pop"])
japan = japan.sort_values("pop", ascending=False).reset_index(drop=True)
japan["rank"] = np.arange(1, len(japan) + 1)
japan["lnrank"] = np.log(japan["rank"])
# Stata: lfit lnrank lnpop, i.e. regress lnrank lnpop
ex3_5_zipf = sp.regress("lnrank ~ lnpop", data=japan)
print(ex3_5_zipf.summary())

# %%
# Stata: count if pop >= x*(1-bound) & pop <= x*(1+bound), for x = 200, 300, 600, 900
bound = 0.2
ex3_5_counts = scalars(**{f"x{x}": ((japan["pop"] >= x * (1 - bound)) & (japan["pop"] <= x * (1 + bound))).sum()
                          for x in (200, 300, 600, 900)})
print(ex3_5_counts.params)

# %% [markdown]
# ## Case study 3.6 — Theoretical distributions, simulated
#
# 100,000 draws of each distribution (the draws are shared with Stata, see
# `bk_sim.py`); the power-law sequence is deterministic.

# %%
sim = draws("ch03_distributions")
ex3_6_sim = scalars(**{f"{s}_{v}": sim[v].agg(s) for v in sim.columns for s in ("mean", "std")})
# Stata: generate powerlaw = xmin*x^(-alpha); summarize powerlaw, d; replace powerlaw = powerlaw/r(sum)
x = np.arange(1, 100_001, dtype=float)
powerlaw = 1.0 * x ** -6
powerlaw = powerlaw / powerlaw.sum()
ex3_6_powerlaw = stats(powerlaw, "N", "mean", "sd", "p75", "max", "skewness")
print(ex3_6_sim.params.round(4))
