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
# # Project 10 — Characteristics of banking systems around the world
#
# CORE Econ, *Doing Economics*, Empirical Project 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# The World Bank's Global Financial Development Database (June 2017
# release). Part 10.1: bank deposits by region and income group,
# population-weighted bank accounts, and a winsorised mean. Part 10.2:
# risk-weighted assets in 2007 and 2014 compared region by region with
# t-tests.
#
# Original code for this chapter:
# [`empirical_project_10.ipynb`](original/empirical_project_10.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gstat, scalars, series, test

gfdd = pd.read_excel(ce_data.path("GlobalFinancialDevelopmentDatabaseJune2017.xlsx"),
                     sheet_name="Data - June 2016")
names = {"GFDD.DI.01": "private_credit", "GFDD.DI.02": "bank_assets", "GFDD.AI.01": "bank_accounts",
         "GFDD.SI.05": "risk_weighted_assets", "SP.POP.TOTL": "pop"}
gfdd = gfdd.rename(columns=names)
gfdd[["Country", "Region", "Income Group", "Year"] + list(names.values())].dropna().head()

# %% [markdown]
# ## 10.1 Banking indicators by region and income
#
# Mean deposits (`bank_assets`, % of GDP) and the number of countries by
# year and region (2000–2014), and by year and income group (2000–).

# %%
reg = gfdd.query("Year > 1999 & Year < 2015")
inc = gfdd.query("Year > 1999")
sec10_1_region_mean = gstat(reg, "bank_assets", ["Year", "Region"], "mean")
sec10_1_region_n = gstat(reg, "bank_assets", ["Year", "Region"], "count")
sec10_1_income_mean = gstat(inc, "bank_assets", ["Year", "Income Group"], "mean")
sec10_1_income_n = gstat(inc, "bank_assets", ["Year", "Income Group"], "count")
reg.groupby(["Year", "Region"])["bank_assets"].agg(["mean", "count"]).unstack().round(1).head()

# %% [markdown]
# Bank accounts per 1,000 adults, 2004–2014, averaged within year and
# region with weights proportional to population (a country with no
# population figure counts as zero).

# %%
wt = gfdd.query("Year > 2003 & Year < 2015").dropna(subset=["bank_accounts"]).copy()
wt["weight"] = wt.groupby(["Year", "Region"])["pop"].transform(lambda x: x / x.sum())
wt["weighted"] = wt["bank_accounts"] * wt["weight"]
sec10_1_weighted = series(wt.groupby(["Year", "Region"])["weighted"].sum(), "w")
wt.groupby(["Year", "Region"])["weighted"].sum().unstack().round(1).head()

# %% [markdown]
# 2010: the 5% and 95% quantiles of bank accounts (`sp.sumstats` with
# NumPy's linear interpolation), and the mean by income
# group after replacing values outside them with the quantiles
# (winsorising).

# %%
b10 = gfdd.query("Year == 2010").dropna(subset=["bank_accounts"]).copy()
qs = sp.sumstats(b10, vars=["bank_accounts"], stats=["p5", "p95"], output="numeric",
                 percentile_method="linear").loc["bank_accounts"]
q05, q95 = float(qs["P5"]), float(qs["P95"])
b10["bank_accounts"] = b10["bank_accounts"].clip(q05, q95)
sec10_1_quantiles = scalars(q05=q05, q95=q95)
sec10_1_winsor = gstat(b10, "bank_accounts", "Income Group", "mean")
b10.groupby("Income Group")["bank_accounts"].mean().round(2)

# %% [markdown]
# ## 10.2 Risk-weighted assets, 2007 against 2014
#
# For each region, a two-sample t-test of the 2007 values against the 2014
# values across countries. pingouin, as the book uses it, applies the
# equal-variance test when the two years have the same number of countries
# and Welch's test otherwise; so does this port.

# %%
rwa = gfdd.loc[gfdd["Year"].isin([2007, 2014])].pivot(
    index=["Region", "Country"], columns="Year", values="risk_weighted_assets")
rwa.columns = ["y2007", "y2014"]
rows = {}
for j, (region, d) in enumerate(rwa.groupby(level="Region"), 1):
    n07, n14 = d["y2007"].count(), d["y2014"].count()
    res = sp.ttest(d, "y2007", other="y2014", paired=False, unequal=bool(n07 != n14))
    globals()[f"sec10_2_ttest_{j}"] = test(res)
    rows[region] = {"n2007": n07, "n2014": n14, "diff": res.estimate, "lo": res.ci[0], "hi": res.ci[1],
                    "p": res.pvalue}
pd.DataFrame(rows).T.round(3)
