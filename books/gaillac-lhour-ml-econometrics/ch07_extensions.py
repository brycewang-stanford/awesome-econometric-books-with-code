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
# # Chapter 7 — Extensions: IV in a panel with many instruments (crime in North Carolina)
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Chapter 7, from
# the authors' R program
# [`ch07_extensions/CrimeIV.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch07_extensions/CrimeIV.R).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# Cornwell and Trumbull's (1994) panel of 90 North Carolina counties,
# 1981–1987 (`plm::Crime`): the log crime rate on the log number of police
# per capita, instrumented by the tax revenue per capita and the
# face-to-face offence mix, with 16 controls and county fixed effects
# (`plm(..., model = "within")`; `sp.xtivreg(..., method="fe")`; Stata
# `xtivreg, fe`).
#
# The book then enlarges the model: squares and products of the controls,
# and the instruments multiplied by the controls and their powers, and
# selects among them with `rlassoIV` on county-demeaned data. **The posted
# program stops before that step**: it builds 96 instrument columns (each
# control times each instrument, to the powers 1, 2 and 3) but names only
# 64 (`colnames(polyIV) <- npolyIV` fails in R). Here the columns are named
# as built and the selection is run. The control list of the program also
# repeats columns (`x_i x_j` for every ordered pair, and `x_i x_i` beside
# the squares); here each product appears once: the 16 controls, their
# squares and fourth powers, and the 120 products `x_i x_j` and 120 products
# `x_i² x_j²` (i < j), 288 in all, with 98 instruments. The large within
# 2SLS of the program (its second row) is not run: 289 regressors for 540
# within-county degrees of freedom, many of them collinear.
#
# Original code for this chapter:
# [`ch07_extensions/`](original/ch07_extensions/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import gl_data
from glfit import pick, scalars

crime = gl_data.load("crime")
CONT = ["lprbarr", "lprbconv", "lprbpris", "lavgsen", "ldensity", "lwcon", "lwtuc", "lwtrd", "lwfir",
        "lwser", "lwmfg", "lwfed", "lwsta", "lwloc", "lpctymle", "lpctmin"]
IV = ["ltaxpc", "lmix"]
gl_data.csv("crime", crime)

# %% [markdown]
# ## Within 2SLS
# ```stata
# xtset county year
# xtivreg lcrmrte $cont (lpolpc = ltaxpc lmix), fe
# ```

# %%
fe = sp.xtivreg(crime, y="lcrmrte", x=CONT, endog="lpolpc", instruments=IV, id="county", method="fe")
ex7_1_within = pick(fe, ["lpolpc"])
print(f"within 2SLS: {fe.params['lpolpc']:.4f} ({fe.std_errors['lpolpc']:.4f})")

# %% [markdown]
# ## Selection among many controls and instruments
#
# Every variable is demeaned within county, then `rlassoIV` selects the
# controls and the instruments (post-lasso):
# ```stata
# ivlasso lcrmrte ($x) (lpolpc = $z), robust post(plasso)
# ```
# on the same demeaned data.
#
# **No instrument is selected.** The lasso of police per capita on the 288
# controls and 98 instruments keeps two controls and no instrument, in
# StatsPAI (`sp.rlasso`, either loading iteration), in R's hdm and in
# Stata's `rlasso`. The "optimal instrument" is then a combination of
# controls, and its residual on the controls is zero up to rounding: the
# effect is not identified. Stata says so (`lpolpc` omitted, "some
# coefficients unidentified"). `sp.rlasso_iv` and `hdm::rlassoIV` both return
# a number computed from the rounding noise (0.74 with a standard error of
# 5.2, and -0.17 with 0.29, on these data); it is printed but not compared.
# What is compared is the selection of the first step.

# %%
X = {c: crime[c] for c in CONT}
for c in CONT:
    X[f"{c}2"] = crime[c] ** 2
for c in CONT:
    X[f"{c}4"] = crime[c] ** 4
for i, a in enumerate(CONT):
    for b in CONT[i + 1:]:
        X[f"{a}_{b}"] = crime[a] * crime[b]
for i, a in enumerate(CONT):
    for b in CONT[i + 1:]:
        X[f"{a}_{b}_2"] = crime[a] ** 2 * crime[b] ** 2
Zd = {z: crime[z] for z in IV}
for z in IV:
    for c in CONT:
        for k in (1, 2, 3):
            Zd[f"{c}_{z}_{k}"] = crime[c] ** k * crime[z]
big = pd.concat([crime[["county", "year", "lcrmrte", "lpolpc"]], pd.DataFrame(X), pd.DataFrame(Zd)], axis=1)
cols = big.columns[2:]
dm = big.copy()
dm[cols] = big[cols] - big.groupby("county")[cols].transform("mean")
xcols, zcols = list(X), list(Zd)
dm.columns = ["county", "year", "lcrmrte", "lpolpc"] + [f"x{j}" for j in range(1, len(xcols) + 1)] + \
    [f"z{j}" for j in range(1, len(zcols) + 1)]
gl_data.csv("sim/ch07_crime_demeaned", dm)
print(f"{len(xcols)} controls, {len(zcols)} instruments")
yv, dv = dm["lcrmrte"].to_numpy(), dm["lpolpc"].to_numpy()
xm = dm[[f"x{j}" for j in range(1, len(xcols) + 1)]].to_numpy()
zm = dm[[f"z{j}" for j in range(1, len(zcols) + 1)]].to_numpy()
first = sp.rlasso(np.c_[zm, xm], dv, post=True, control={"iteration": "lassopack"},
                  colnames=[f"z{j}" for j in range(1, zm.shape[1] + 1)] + [f"x{j}" for j in range(1, xm.shape[1] + 1)])
kept = [c for c, b in zip(first.colnames, np.asarray(first.beta)) if b != 0]
print("kept in the lasso of lpolpc on (z, x):", kept)
ex7_1_first_step = scalars(instruments=sum(c[0] == "z" for c in kept), controls=sum(c[0] == "x" for c in kept))
book = sp.rlasso_iv(yv, dv, zm, x=xm, select_X=True, select_Z=True)
print(f"rlassoIV (not identified): {book.coef[0]:.4f} ({book.se[0]:.4f})")
