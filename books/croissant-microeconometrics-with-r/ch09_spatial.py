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
# # Chapter 9 — Spatial data
#
# Croissant, *Microeconometrics with R* (2025), Chapter 9, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm()` | `sp.regress` | `regress` |
#
# Most of this chapter handles `sf` geometries: maps, distances to the
# Texas border, contiguity and distance-based weights (`spdep`), Moran's
# and Geary's statistics, and local Moran. The county polygons
# (`us_counties`) and the country points (`necountries::countries()`)
# are R spatial objects that the replication does not rebuild, so only
# the regressions that use no geometry are compared: the growth of
# Louisiana's counties (§9.2), selected from `agglo_growth` by their FIPS
# code (state 22), and Mankiw, Romer and Weil's Solow model (§9.3).
#
# Original code for this chapter:
# [`spatial.qmd`](original/chapters/spatial.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import scalars

# %% [markdown]
# ## 9.2 Population growth of Louisiana's counties
#
# Growth on log population and its square; the population at which the
# growth is lowest, $\exp(-b_1 / 2 b_2)$.

# %%
ag = read_data("agglo_growth")
lou = ag[ag.fips.str[:2] == "22"].copy()
lou["lpop"] = np.log(lou["pop"])
lou["lpop2"] = lou.lpop**2
mod1 = sp.regress("pop_gr ~ lpop + lpop2", data=lou)
sec9_2_louisiana = mod1
lpops = -mod1.params["lpop"] / 2 / mod1.params["lpop2"]
sec9_2_minimum = scalars(lpops=lpops, pops=np.exp(lpops))
sec9_2_minimum.params

# %% [markdown]
# ## 9.3 The Solow model
#
# Log GDP per capita in 1995 on the log saving rate and the log of
# $n + g + \delta$ (labour growth plus 0.05), the same with $\ln(i/v)$, and
# the constrained model, from which the capital share
# $\kappa = b / (1 + b)$.

# %%
sol = read_data("sp_solow").rename(columns={"saving": "i"})
sol["v"] = sol.labgwth + 0.05
sol["lgdp95"] = np.log(sol.gdp95)
sol["li"] = np.log(sol.i)
sol["lv"] = np.log(sol.v)
sol["liv"] = np.log(sol.i / sol.v)
sec9_3_solow = sp.regress("lgdp95 ~ li + lv", data=sol)
sec9_3_solow_repar = sp.regress("lgdp95 ~ liv + lv", data=sol)
z = sp.regress("lgdp95 ~ liv", data=sol)
sec9_3_solow_constr = z
b = z.params["liv"]
sec9_3_kappa = scalars(kappa=b / (1 + b))
print(sec9_3_solow.summary())
