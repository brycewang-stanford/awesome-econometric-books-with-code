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
# # Project 5 — Measuring inequality: Lorenz curves and Gini coefficients
#
# CORE Econ, *Doing Economics*, Empirical Project 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# Part 5.1: income deciles from the Global Consumption and Income Project
# (GCIP): cumulative income shares (Lorenz curves) for China and the United
# States in 1980 and 2014, Gini coefficients from the deciles for every
# country-year, and their distribution. Part 5.2: other dimensions of
# inequality — access to essential medicines (WHO) and the share of girls
# among primary-school pupils.
#
# **The Gini coefficient.** The book computes it as half the relative mean
# absolute difference over all *n*² ordered pairs of values (the plug-in
# Gini, which Stata's `ineqdeco` reports). `sp.inequality_index(index="gini")`
# returns the bias-corrected Gini, the plug-in one times *n*/(*n* − 1); with
# ten deciles that is 10/9 of the book's number, and it has no option for
# the plug-in version. The book's numbers come from `gini_book` (NumPy); the
# StatsPAI value is shown next to them, and the comparison with Stata
# (`sec5_1_gini_sp`) records the factor.
#
# Original code for this chapter:
# [`empirical_project_5.ipynb`](original/empirical_project_5.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import ce_data
from cefit import Fit, gini_book, q7, scalars, series

df = pd.read_excel(ce_data.path("GCIPrawdata.xlsx"), skiprows=2)
deciles = [c for c in df.columns if "Decile" in c]
df.head()

# %% [markdown]
# ## 5.1 Lorenz curves and Gini coefficients
#
# Cumulative income share of the poorest 10%, 20%, … (each decile's mean
# income, cumulated, over ten times the mean income) for China 1980, the
# United States 1980, the United States 2014 and China 2014.

# %%
cases = [("China", 1980), ("United States", 1980), ("United States", 2014), ("China", 2014)]
rows = [df.loc[(df["Country"] == c) & (df["Year"] == y)].iloc[0] for c, y in cases]
lorenz = np.array([r[deciles].astype(float).cumsum() / (10 * r["Mean Income"]) for r in rows])
sec5_1_lorenz = series(lorenz, "s")
pd.DataFrame(lorenz, index=[f"{c}, {y}" for c, y in cases], columns=range(1, 11)).round(3)

# %% [markdown]
# The Gini coefficients of those four distributions: the book's (plug-in)
# formula, and `sp.inequality_index`'s bias-corrected value.

# %%
g_book = [gini_book(r[deciles].astype(float)) for r in rows]
g_sp = [sp.inequality_index(r[deciles].to_numpy(float), index="gini") for r in rows]
sec5_1_gini = series(g_book, "g")
sec5_1_gini_sp = series(g_sp, "g")
PARITY_NOTES = {"sec5_1_gini_sp": "sp.inequality_index(index='gini') returns the bias-corrected Gini, the plug-in "
                                  "value times n/(n - 1) = 10/9 for ten deciles (China 1980: 0.3232 against "
                                  "0.2909); the Stata reference is the plug-in Gini of the book and of `ineqdeco`. "
                                  "StatsPAI has no option for the plug-in version; the book's numbers "
                                  "(sec5_1_gini) come from gini_book and agree."}
pd.DataFrame({"book (plug-in)": g_book, "sp.inequality_index": g_sp},
             index=[f"{c}, {y}" for c, y in cases]).round(4)

# %% [markdown]
# The Gini coefficient of every country-year, its summary statistics
# (`describe()`: count, mean, standard deviation, minimum, quartiles,
# maximum) and the number of country-years with a Gini below 0.2 or above
# 0.73.

# %%
df["gini"] = [gini_book(v) for v in df[deciles].to_numpy(float)]
s = sp.sumstats(df, vars=["gini"], stats=["n", "mean", "sd", "min", "p25", "median", "p75", "max"],
                output="numeric", percentile_method="linear").loc["gini"]
sec5_1_gini_describe = scalars(count=s["N"], mean=s["Mean"], std=s["Std. Dev."], min=s["Min"],
                               q25=s["P25"], q50=s["Median"], q75=s["P75"], max=s["Max"])
sec5_1_gini_extremes = scalars(below_0_2=(df["gini"] < 0.2).sum(), above_0_73=(df["gini"] > 0.73).sum())
sec5_1_gini_describe.params.round(4)

# %% [markdown]
# ## 5.2 Other dimensions of inequality
#
# Availability of selected generic medicines in public and private health
# facilities (2007–2013): the number of countries with 100% and with 0%
# availability in the public sector.

# %%
med = pd.read_csv(ce_data.path("MDG_0000000010,WHS6_101.csv"), skiprows=1)
med.columns = ["country", "private_access", "public_access"]
sec5_2_medicines = scalars(N=len(med), public_100=(med["public_access"] == 100).sum(),
                           public_0=(med["public_access"] == 0).sum(),
                           mean_public=med["public_access"].mean(),
                           mean_private=med["private_access"].mean())
sec5_2_medicines.params

# %% [markdown]
# Share of girls among primary-school pupils: the change from 1980 to 2010
# in ten countries (in alphabetical order).

# %%
gap = pd.read_csv(ce_data.path("gender-gap-in-primary-education.csv"))
gap = gap.rename(columns={"Primary education, pupils (% female)": "PFE"})
sel = ["Albania", "China", "France", "India", "Norway", "South Korea", "Switzerland",
       "United Arab Emirates", "United Kingdom", "Zambia"]
piv = gap.loc[gap["Entity"].isin(sel)].pivot(index="Entity", columns="Year", values="PFE")
change = (piv[2010] - piv[1980]).sort_index()
sec5_2_gender_gap = series(change, "d")
change.sort_values()
