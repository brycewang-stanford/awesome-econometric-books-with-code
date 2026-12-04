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
# | R (`plm`, `splm`) | StatsPAI / this book's helpers | Stata |
# |---|---|---|
# | `pcdtest(x, w = usaw49)` (local CD) | `cmfit.cd_stats(w=...)` | `pcd, w()` (this book's ado) |
# | `plm(model = "pooling")` | `sp.regress` | `regress` |
# | `spreml(errors = "sem")` (pooled, spatial errors) | `sp.sem` with W = I_T ⊗ W | `spregress, ml errorlag()` |
#
# Not compared: `rwtest` (randomized W test, 999 permutations; neither
# StatsPAI nor Stata has it), and the `spreml` models with serially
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
from cmfit import cce, cd_stats, subset

# %% [markdown]
# ## Example 10-2 — Local cross-sectional dependence in house prices
#
# Pesaran's CD test over the pairs of contiguous states only (`usaw49`), for
# the price level and for the residuals of the CCE mean-group model.

# %%
hp = read_data("HousePricesUS").sort_values(["state", "year"])
hp["lp"], hp["li"] = np.log(hp.price), np.log(hp.income)
w49 = read_matrix("usaw49")
ex10_2_lcd_price = cd_stats(hp.price, hp.state, hp.year, w=w49)
ccemg = cce(hp, "lp", ["li"], "state", "year", model="mg")
ex10_2_lcd_ccemg = cd_stats(ccemg.resid.loc[hp.index], hp.state, hp.year, w=w49)
print(pd.DataFrame({"price": ex10_2_lcd_price.params, "CCEMG residuals": ex10_2_lcd_ccemg.params}))

# %% [markdown]
# ## Example 10-14 — Evapotranspiration: pooled OLS and spatial errors
#
# 86 plots observed in 5 periods; `etw` is the row-standardised contiguity
# matrix of the plots. The pooled spatial-error model stacks the periods,
# so its weights are the block-diagonal I_5 ⊗ etw (rows sorted by period,
# then plot).

# %%
ev = read_data("EvapoTransp").sort_values(["period", "id"]).reset_index(drop=True)
X = ["prec", "meansmd", "potet", "infil", "biomass", "plantcover", "softforbs", "tallgrass",
     "diversity", "matgram", "dwarfshrubs", "legumes"]
F = "et ~ " + " + ".join(X)
ex10_14_pooling = sp.regress(F, data=ev)
W = np.kron(np.eye(ev.period.nunique()), read_matrix("etw"))
sem = sp.sem(W, ev, F, row_normalize=False)
ex10_14_sem = subset(sem, ["const"] + X)
print(pd.DataFrame({"OLS": ex10_14_pooling.params.values, "SEM": ex10_14_sem.params.values},
                   index=["const"] + X))
print("lambda", sem.params["lambda"], sem.std_errors["lambda"])

# %%
PARITY_NOTES = {
    "ex10_14_sem": "same estimates (lambda 0.8614642 in both); standard errors from the expected "
    "information matrix in sp.sem (coefficients equal splm's, the book's: prec 0.153350) and from "
    "the observed Hessian in Stata's spregress, ml (0.153456), at most 0.25% apart; lambda's se "
    "0.025400 (expected) vs 0.025482 (observed, Stata and splm). sp.sem has no vce='oim' option",
}
