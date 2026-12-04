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
# # Chapter 2 — Basics
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-Basics", package = "AER")`; Stata reference:
# [`stata/ch02.do`](stata/ch02.do).
#
# Sections 2.1–2.6 teach the R language itself (vectors, matrices, lists,
# control flow, classes, graphics); they have no counterpart in a Python
# library and are not repeated here. Section 2.8 is the chapter's data
# analysis: exploratory statistics of the 1985 Current Population Survey
# wages (`CPS1985`).
#
# R's `summary()` and `quantile()` use the type-7 quantile (linear
# interpolation), which is `sp.sumstats`' default `percentile_method="linear"`;
# the Stata run computes the same rule (`summarize, detail` would give its
# own percentile definition).
#
# Original code for this chapter: [`Ch-Basics.R`](original/demo/Ch-Basics.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from kz_data import load
from kzfit import scalars

# %% [markdown]
# ## 2.8 Exploratory data analysis with R
#
# ### One numerical variable: wages

# %%
CPS1985 = load("CPS1985")
CPS1985["occupation"] = CPS1985["occupation"].cat.rename_categories(
    {"technical": "techn", "management": "mgmt"})
CPS1985["lwage"] = np.log(CPS1985["wage"])
print(CPS1985.head())

# R: summary(wage); mean(wage); median(wage); var(wage); sd(wage)
s = sp.sumstats(CPS1985, vars=["wage"], output="numeric",
                stats=["min", "p25", "p50", "mean", "p75", "max", "variance", "sd"]).loc["wage"]
print(s)
sec2_8_wage = scalars(min=s["Min"], q1=s["P25"], median=s["Median"], mean=s["Mean"], q3=s["P75"],
                      max=s["Max"], var=s["Variance"], sd=s["Std. Dev."])

# %%
fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
axes[0].hist(CPS1985["wage"], bins=20, density=True)
axes[0].set_xlabel("wage")
axes[1].hist(CPS1985["lwage"], bins=20, density=True)
axes[1].set_xlabel("log(wage)")
plt.show()

# %% [markdown]
# ### One categorical variable: occupation

# %%
# R: summary(occupation); prop.table(table(occupation))
# Stata: tabulate occupation
tab = sp.tab(CPS1985, "occupation", output="dataframe")
print(tab)
counts = CPS1985["occupation"].value_counts(sort=False)
sec2_8_occupation = scalars(**{f"n_{k}": v for k, v in counts.items()},
                            **{f"p_{k}": v / counts.sum() for k, v in counts.items()})

# %% [markdown]
# ### Two categorical variables: gender and occupation

# %%
# R: xtabs(~ gender + occupation, data = CPS1985)
# Stata: tabulate gender occupation
xt = sp.tab(CPS1985, "gender", "occupation", output="dataframe", test=False)
print(xt)
sec2_8_xtabs = scalars(**{f"{g}_{o}": xt.loc[g, o] for g in ["male", "female"]
                          for o in CPS1985["occupation"].cat.categories})

# %% [markdown]
# ### Two numerical variables: log(wage) and education

# %%
# R: cor(log(wage), education); cor(..., method = "spearman")
# Stata: correlate lwage education; spearman lwage education
r_pearson = sp.pwcorr(CPS1985, vars=["lwage", "education"], output="dataframe").loc["lwage", "education"]
r_spearman = sp.spearman(CPS1985, "lwage", "education")
print(r_pearson, r_spearman.statistic)
sec2_8_cor = scalars(pearson=r_pearson, spearman=r_spearman.statistic)

# %% [markdown]
# ### One numerical and one categorical variable: log(wage) by gender

# %%
# R: tapply(log(wage), gender, mean)
# Stata: mean lwage, over(gender)
by_gender = sp.sumstats(CPS1985, vars=["lwage"], by="gender", output="numeric", stats=["mean"])
print(by_gender)
means = CPS1985.groupby("gender", observed=True)["lwage"].mean()
sec2_8_tapply = scalars(male=means["male"], female=means["female"])
