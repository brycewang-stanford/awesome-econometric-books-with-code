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
# # Project 1 — Measuring climate change
#
# CORE Econ, *Doing Economics*, Empirical Project 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# NASA's northern-hemisphere temperature anomalies (GISTEMP v4; the book
# reads the live file, which changes every month, so the data here are a
# Wayback Machine copy of 3 March 2024) and the Mauna Loa CO2 series.
#
# Part 1.2: the 30% and 70% quantiles of monthly anomalies in 1951–1980,
# the share of 1981–2010 months outside them, the mean and variance of the
# seasonal anomalies in three 30-year periods; Part 1.3: the correlation of
# June anomalies with CO2.
#
# Original code for this chapter:
# [`empirical_project_1.ipynb`](original/empirical_project_1.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import gstat, q7, scalars

MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
df = pd.read_csv(ce_data.path("NH.Ts+dSST.csv"), skiprows=1, na_values="***").set_index("Year")
df.tail()

# %% [markdown]
# ## 1.2 Variation in temperature over time
#
# The 30% and 70% quantiles of all monthly anomalies from 1951 to 1980
# (NumPy's default linear interpolation; `sp.sumstats` offers only fixed
# percentiles such as p25 or p75, so `q7` computes these), and the share
# of months from 1981 to 2010 below the first and above the second.

# %%
base = df.loc[1951:1980, MONTHS].stack()
recent = df.loc[1981:2010, MONTHS].stack()
q30, q70 = q7(base, 0.3), q7(base, 0.7)
sec1_2_quantiles = scalars(q30=q30, q70=q70)
sec1_2_shares = scalars(below=(recent < q30).mean(), above=(recent > q70).mean())
q30, q70, sec1_2_shares.params

# %% [markdown]
# Mean and variance of the four seasonal series (DJF, JJA, MAM, SON, in that
# order) in 1922–1950, 1951–1980 and 1981–2010. The book's `pd.cut` with
# bins 1921, 1950, 1980, 2010 is right-closed, so its first period starts in
# 1922.

# %%
seasons = (df.loc[:, "DJF":"SON"].stack().rename("value").reset_index()
           .rename(columns={"level_1": "season"}))
seasons["period"] = pd.cut(seasons["Year"], bins=[1921, 1950, 1980, 2010], labels=[1, 2, 3])
sec1_2_season_mean = gstat(seasons, "value", ["season", "period"], "mean")
sec1_2_season_var = gstat(seasons, "value", ["season", "period"], "var")
seasons.groupby(["season", "period"], observed=True)["value"].agg(["mean", "var"])

# %% [markdown]
# ## 1.3 Carbon dioxide and temperature
#
# June CO2 (the trend series) merged with the June anomaly by year, and
# their Pearson correlation (`sp.pwcorr`).

# %%
co2 = pd.read_csv(ce_data.path("1_CO2-data.csv"))
june = co2.loc[co2["Month"] == 6].merge(df.reset_index(), on="Year")
r = sp.pwcorr(june, ["Jun", "Trend"], output="dataframe")
sec1_3_corr = scalars(r=r.loc["Jun", "Trend"], N=len(june))
r
