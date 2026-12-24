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
# # Chapter 5 — Robust inference and estimation for non-spherical errors
#
# Croissant and Millo, *Panel Data Econometrics with R*, Chapter 5, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch05.do`](stata/ch05.do). Code from `?RDSpillovers`.
#
# | R (`plm`) | StatsPAI | Stata |
# |---|---|---|
# | `phtest(formula, method = "aux")` | the auxiliary regression with `sp.regress` + `sp.test` | `regress` + `test` |
# | `phtest(formula, method = "aux", vcov = vcovHC)` | `sp.xtoverid(cluster=)` | `xtreg, re vce(cluster id)` + `xtoverid` |
#
# Not compared: Example 5-15, `pggls` (feasible GLS with an unrestricted
# T × T covariance of the errors within a unit, on pooled, within and first-
# differenced data) and the AR(2) regressions of its residuals. `sp.pggls` is
# plm's estimator, but Stata has none to check it against (`xtgls` allows
# AR(1), not an unrestricted serial covariance), and on this unbalanced
# panel (11 to 26 years) it need not estimate the covariance as plm does.
#
# Original code for this chapter: [`Ch5.R`](original/Codes/Ch5.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cm_data import read_data
from cmfit import scalars

rds = read_data("RDSpillovers")
XS = ["lnl", "lnk", "lnrd"]

# %% [markdown]
# ## Example 5-10 — The regression-based Hausman test
#
# Wooldridge's auxiliary regression: the random-effects quasi-demeaned
# outcome on the quasi-demeaned regressors and their within (unit-demeaned)
# versions; the Hausman test is the Wald test that the coefficients of the
# within versions are zero. θᵢ = 1 − √(σ²ₑ / (σ²ₑ + Tᵢσ²ᵤ)) comes from the
# random-effects fit (unbalanced panel: 11 to 26 years per unit).
#
# The book's statistics (53.28 classical, 2.306 robust) are `plm`'s, which
# fits the augmented model with its own unbalanced Swamy–Arora variance
# components; here θ comes from `sp.panel(method="re")` (Stata's `xtreg, re`).

# %%
re = sp.panel(rds, "lny ~ lnl + lnk + lnrd", entity="id", time="year", method="re")
s2u, s2e = re.model_info["sigma_u"] ** 2, re.model_info["sigma_e"] ** 2
Ti = rds.groupby("id").id.transform("size")
th = 1 - np.sqrt(s2e / (s2e + Ti * s2u))
aux = pd.DataFrame({"y": rds.lny - th * rds.groupby("id").lny.transform("mean"), "c": 1 - th,
                    "id": rds.id})
for v in XS:
    m = rds.groupby("id")[v].transform("mean")
    aux[v], aux["w_" + v] = rds[v] - th * m, rds[v] - m
AUX = "y ~ c + lnl + lnk + lnrd + w_lnl + w_lnk + w_lnrd - 1"
ex5_10_aux = sp.regress(AUX, data=aux)
W = ["w_lnl = 0", "w_lnk = 0", "w_lnrd = 0"]
t_cl = sp.test(ex5_10_aux, W)
ex5_10_aux_test = scalars(chi2=t_cl["statistic"] * 3)

# %% [markdown]
# The robust version: StatsPAI's `xtoverid` (cluster-robust by unit) is the
# same Wald test with the clustered variance of the auxiliary regression.

# %%
ex5_10_xtoverid = scalars(chi2=sp.xtoverid(rds, "lny", XS, id="id", cluster="id")["statistic"])
t_r = sp.test(sp.regress(AUX, data=aux, cluster="id"), W)
ex5_10_aux_robust = scalars(chi2=t_r["statistic"] * 3)
print(ex5_10_aux_test.params["chi2"], ex5_10_xtoverid.params["chi2"], ex5_10_aux_robust.params["chi2"])
