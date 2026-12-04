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
# Pesaran's CD = √(2 / (N(N−1))) Σ √Tᵢⱼ ρᵢⱼ, or the average ρ or |ρ|.
# StatsPAI has `PanelResults.pesaran_cd_test()` for its own one-way fits but
# no `pcdtest` for an arbitrary series, for unit-by-unit regressions or with
# the average-correlation statistics, so those are computed from StatsPAI
# residuals with [`cmfit.cd_stats`](cmfit.py). The Stata side uses the same
# definition ([`pcd.ado`](stata/pcd.ado)).
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `pcdtest(formula, data)` (residuals of unit-by-unit OLS) | `sp.regress` per unit + `cd_stats` | `regress ... if id == i` + `pcd` |
# | `pcdtest(plm within twoways, test = "cd"/"rho"/"absrho")` | `sp.feols(... \| id + year)` residuals + `cd_stats` | `xtreg ... i.year, fe` residuals + `pcd` |
# | `pcdtest(series)`, `cortab(series, grouping)` | `cd_stats`, pairwise correlations | `pcd`, `corr` + Mata |
#
# Original code for this chapter: [`Ch4.R`](original/Codes/Ch4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import Fit, scalars, cd_stats


def unit_resid(data, formula, entity):
    """Residuals of one sp.regress per unit, aligned with ``data``."""
    out = pd.Series(np.nan, index=data.index)
    for _, d in data.groupby(entity):
        f = sp.regress(formula, data=d)
        out.loc[f.sample_index if hasattr(f, "sample_index") and f.sample_index is not None
                else d.dropna().index] = np.asarray(f.residuals(), float)
    return out


rds = read_data("RDSpillovers")

# %% [markdown]
# ## Example 4-10 — R&D spillovers: CD tests
#
# 119 country-sectors, 11 to 26 years. First the CD test on the residuals of
# the production function estimated separately for every unit, then on the
# residuals of the two-way fixed-effects model.

# %%
FM = "lny ~ lnl + lnk + lnrd"
e_unit = unit_resid(rds, FM, "id")
ex4_10_cd_unit = Fit(pd.Series({"cd": cd_stats(e_unit, rds.id, rds.year).params["cd"]}),
                     pd.Series({"cd": 0.0}))
fe2 = sp.feols("lny ~ lnl + lnk + lnrd | id + year", data=rds)
ex4_10_2fe = fe2
ex4_10_cd_2fe = cd_stats(np.asarray(fe2.residuals(), float), rds.id, rds.year)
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
ex4_11_cd_dlp = cd_stats(hp.dlp, hp.state, hp.year)
print(ex4_11_cd_dlp.params)

# %% [markdown]
# `cortab`: the average correlation of house price growth between the states
# of two regions (diagonal: pairs of states within one region).

# %%
wide = hp.pivot(index="year", columns="state", values="dlp").dropna()
C = wide.corr().to_numpy()
reg = hp.groupby("state").region.first().reindex(wide.columns).to_numpy()
names = ["New Engl", "Mideast", "Southeast", "Great Lks", "Plains", "Southwest", "Rocky Mnt", "Far West"]
tab = pd.DataFrame(np.nan, index=names, columns=names)
vals = {}
for a in range(1, 9):
    for b in range(1, a + 1):
        ia, ib = np.where(reg == a)[0], np.where(reg == b)[0]
        if a == b:
            r = [C[i, j] for k, i in enumerate(ia) for j in ia[k + 1:]]
        else:
            r = [C[i, j] for i in ia for j in ib]
        tab.iloc[a - 1, b - 1] = vals[f"r{a}{b}"] = np.mean(r)
ex4_11_cortab = scalars(**vals)
print(tab.round(2))

# %% [markdown]
# The CD test on the residuals of a unit-by-unit AR(2) of house price growth,
# `pcdtest(diff(log(price)) ~ diff(lag(log(price))) + diff(lag(log(price), 2)))`.

# %%
hp["dlp1"] = hp.groupby("state").dlp.shift(1)
hp["dlp2"] = hp.groupby("state").dlp.shift(2)
e_ar = unit_resid(hp, "dlp ~ dlp1 + dlp2", "state")
ex4_11_cd_ar2 = Fit(pd.Series({"cd": cd_stats(e_ar, hp.state, hp.year).params["cd"]}),
                    pd.Series({"cd": 0.0}))
print(ex4_11_cd_ar2.params["cd"])
