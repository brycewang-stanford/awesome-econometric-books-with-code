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
# # Chapter 10 — Spatial panels
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 10, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch10.do`](stata/ch10.do). Code from `?HousePricesUS`
# and `?EvapoTransp`.
#
# | R (`plm`, `splm`) | StatsPAI | Stata |
# |---|---|---|
# | `pcdtest(x, w = usaw49)` (local CD) | `sp.pcdtest(w=)` | `pcd, w()` (this book's ado) |
# | `pmg(model = "cmg")` | `sp.xtmg(method="cce")` | `xtmg, cce` |
# | `plm(model = "pooling")` | `sp.regress` | `regress` |
# | `spreml(errors = "sem")` (pooled, spatial errors) | `sp.sem` with W = I_T ⊗ W | `spregress, ml errorlag()` |
#
# Not compared: `rwtest` (randomized W test, 999 permutations; neither
# StatsPAI 1.48.0 nor Stata has it), and the `spreml` models with serially
# correlated errors (`errors = "semsr"`, Examples 10-14 and 10-17; Stata's
# `spxtregress` and StatsPAI's `sp.spatial_panel` have no AR(1) error term).
#
# Original code for this chapter: [`Ch10.R`](original/Codes/Ch10.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data, read_matrix
from cmfit import scalars, subset


def cd_stats(data, variable, **kw):
    """pcdtest's CD statistic and the average correlation and absolute
    correlation, from sp.pcdtest."""
    r = {t: sp.pcdtest(data, variable, test=t, **kw).statistic for t in ("cd", "rho", "absrho")}
    return scalars(cd=r["cd"], mean_rho=r["rho"], mean_absrho=r["absrho"])

# %% [markdown]
# ## Example 10-2 — Local cross-sectional dependence in house prices
#
# Pesaran's CD test over the pairs of contiguous states only (`usaw49`), for
# the price level and for the residuals of the CCE mean-group model.

# %%
hp = read_data("HousePricesUS").sort_values(["state", "year"])
hp["lp"], hp["li"] = np.log(hp.price), np.log(hp.income)
w49 = read_matrix("usaw49")
ex10_2_lcd_price = cd_stats(hp, "price", id="state", time="year", w=w49)
ccemg = sp.xtmg(hp, "lp ~ li", id="state", time="year", method="cce")
ex10_2_lcd_ccemg = cd_stats(hp, ccemg.model_info["resid"].loc[hp.index], id="state", time="year", w=w49)
print(pd.DataFrame({"price": ex10_2_lcd_price.params, "CCEMG residuals": ex10_2_lcd_ccemg.params}))

# %% [markdown]
# ## Example 10-14 — Evapotranspiration: pooled OLS and spatial errors
#
# 86 plots observed in 5 periods; `etw` is the row-standardised contiguity
# matrix of the plots. The pooled spatial-error model stacks the periods,
# so its weights are the block-diagonal I_5 ⊗ etw (rows sorted by period,
# then plot). Stata's `spregress, ml` uses the observed information
# (`vce="oim"`); splm and the book use the expected information
# (`sp.sem`'s default, printed below).

# %%
ev = read_data("EvapoTransp").sort_values(["period", "id"]).reset_index(drop=True)
X = ["prec", "meansmd", "potet", "infil", "biomass", "plantcover", "softforbs", "tallgrass",
     "diversity", "matgram", "dwarfshrubs", "legumes"]
F = "et ~ " + " + ".join(X)
ex10_14_pooling = sp.regress(F, data=ev)
W = np.kron(np.eye(ev.period.nunique()), read_matrix("etw"))
sem = sp.sem(W, ev, F, row_normalize=False, vce="oim")
c = sem.params.index[0]  # the constant
ex10_14_sem = subset(sem, [c] + X)
sem_eim = sp.sem(W, ev, F, row_normalize=False)
print(pd.DataFrame({"OLS": ex10_14_pooling.params.values, "SEM": ex10_14_sem.params.values},
                   index=[c] + X))
print(pd.DataFrame({"se (observed)": sem.std_errors, "se (expected, splm)": sem_eim.std_errors}))

# %%
PARITY_NOTES = {}
