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
# # Chapter 4 — Tests on error component models: cross-sectional dependence
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 4, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch04.do`](stata/ch04.do). Code from `?RDSpillovers`
# (Example 4-10) and `?HousePricesUS` (Example 4-11).
#
# `pcdtest` computes, for every pair of units, the correlation ρᵢⱼ of the
# residuals (or of a series) over the periods both units are observed, and
# Pesaran's CD = √(2 / (N(N−1))) Σ √Tᵢⱼ ρᵢⱼ, or the average ρ or |ρ|:
# `sp.pcdtest` (`test="cd"`, `"rho"`, `"absrho"`; with `formula=` on the
# residuals of one OLS regression per unit). `cortab` is `sp.cortab`. The
# Stata side uses the same definition ([`pcd.ado`](stata/pcd.ado)).
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `pcdtest(formula, data)` (residuals of unit-by-unit OLS) | `sp.pcdtest(formula=)` | `regress ... if id == i` + `pcd` |
# | `pcdtest(plm within twoways, test = "cd"/"rho"/"absrho")` | `sp.feols(... \| id + year)` residuals + `sp.pcdtest` | `xtreg ... i.year, fe` residuals + `pcd` |
# | `pcdtest(series)`, `cortab(series, grouping)` | `sp.pcdtest`, `sp.cortab` | `pcd`, `corr` + Mata |
#
# Original code for this chapter: [`Ch4.R`](original/Codes/Ch4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import scalars


def cd_stats(data, variable=None, **kw):
    """pcdtest's CD statistic and the average correlation and absolute
    correlation, from sp.pcdtest."""
    r = {t: sp.pcdtest(data, variable, test=t, **kw).statistic for t in ("cd", "rho", "absrho")}
    return scalars(cd=r["cd"], mean_rho=r["rho"], mean_absrho=r["absrho"])


rds = read_data("RDSpillovers")

# %% [markdown]
# ## Example 4-10 — R&D spillovers: CD tests
#
# 119 country-sectors, 11 to 26 years. First the CD test on the residuals of
# the production function estimated separately for every unit, then on the
# residuals of the two-way fixed-effects model.

# %%
FM = "lny ~ lnl + lnk + lnrd"
ex4_10_cd_unit = scalars(cd=sp.pcdtest(rds, id="id", time="year", formula=FM).statistic)
fe2 = sp.feols("lny ~ lnl + lnk + lnrd | id + year", data=rds)
ex4_10_2fe = fe2
ex4_10_cd_2fe = cd_stats(rds, np.asarray(fe2.residuals(), float), id="id", time="year")
print(ex4_10_cd_unit.params["cd"], ex4_10_cd_2fe.params, sep="\n")

# %% [markdown]
# ## Example 4-11 — House prices in the US states
#
# 49 states, 29 years. The average correlation (and average absolute
# correlation) of the growth of house prices, and its CD statistic.

# %%
hp = read_data("HousePricesUS").sort_values(["state", "year"]).reset_index(drop=True)
hp["lp"] = np.log(hp.price)
hp["dlp"] = hp.groupby("state").lp.diff()
ex4_11_cd_dlp = cd_stats(hp, "dlp", id="state", time="year")
print(ex4_11_cd_dlp.params)

# %% [markdown]
# `cortab`: the average correlation of house price growth between the states
# of two regions (diagonal: pairs of states within one region).

# %%
tab = sp.cortab(hp, "dlp", id="state", time="year", group="region")
names = ["New Engl", "Mideast", "Southeast", "Great Lks", "Plains", "Southwest", "Rocky Mnt", "Far West"]
tab.index = tab.columns = names
vals = {f"r{a}{b}": tab.iloc[a - 1, b - 1] for a in range(1, 9) for b in range(1, a + 1)}
ex4_11_cortab = scalars(**vals)
print(tab.round(2))

# %% [markdown]
# The CD test on the residuals of a unit-by-unit AR(2) of house price growth,
# `pcdtest(diff(log(price)) ~ diff(lag(log(price))) + diff(lag(log(price), 2)))`.

# %%
hp["dlp1"] = hp.groupby("state").dlp.shift(1)
hp["dlp2"] = hp.groupby("state").dlp.shift(2)
ex4_11_cd_ar2 = scalars(cd=sp.pcdtest(hp, id="state", time="year", formula="dlp ~ dlp1 + dlp2").statistic)
print(ex4_11_cd_ar2.params["cd"])
