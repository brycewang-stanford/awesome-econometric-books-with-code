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
# # Chapter 10 — Random Regressors
#
# Colonescu, *Principles of Econometrics with R*, Chapter 10, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# `AER::ivreg(y ~ x + w | z + w)` is `sp.iv("y ~ w + (x ~ z)", small=True)`
# (`ivregress 2sls, small`: t statistics and the degrees-of-freedom
# correction of `ivreg`). The three diagnostics of `summary(...,
# diagnostics=TRUE)` are `sp.estat(iv, "firststage")` (weak
# instruments), `"endogenous"` (Wu–Hausman) and `"overid"` (Sargan).
#
# Original code for this chapter:
# [`ch10_random-regressors.R`](original/ch10_random-regressors.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data
from rpfit import exog_first, scalars

mroz = read_data("mroz")
mroz1 = mroz[mroz.lfp == 1].copy()

# %% [markdown]
# ## 10.1 The instrumental-variables method
#
# Two-stage least squares by hand: the first stage `educ ~ exper +
# I(exper^2) + mothereduc` and the second stage on the fitted `educ` (its
# standard errors are not the 2SLS ones); then OLS, and `ivreg` with
# `mothereduc` and with both parents' education as instruments.

# %%
first = sp.regress("educ ~ exper + I(exper**2) + mothereduc", data=mroz1)
sec10_1_first = first
mroz1["educHat"] = np.asarray(first.fitted_values())
sec10_1_second = sp.regress("np.log(wage) ~ educHat + exper + I(exper**2)", data=mroz1)
sec10_1_ols = sp.regress("np.log(wage) ~ educ + exper + I(exper**2)", data=mroz1)
iv1 = sp.iv("np.log(wage) ~ exper + I(exper**2) + (educ ~ mothereduc)", data=mroz1, small=True)
iv2 = sp.iv("np.log(wage) ~ exper + I(exper**2) + (educ ~ mothereduc + fathereduc)", data=mroz1, small=True)
sec10_1_iv, sec10_1_iv2 = exog_first(iv1, ["educ"]), exog_first(iv2, ["educ"])
print(sp.regtable(sec10_1_ols, sec10_1_second, iv1, iv2))

# %% [markdown]
# ## 10.2 Specification tests
#
# The first stage with both instruments and the joint test that they are
# irrelevant, then the diagnostics of `summary(mroz1.iv1,
# diagnostics=TRUE)`.

# %%
sec10_2_first = sp.regress("educ ~ exper + I(exper**2) + mothereduc + fathereduc", data=mroz1)
sec10_2_f = sp.test(sec10_2_first, ["mothereduc = 0", "fathereduc = 0"])
fs = sp.estat(iv2, "firststage", print_results=False)
en = sp.estat(iv2, "endogenous", print_results=False)
ov = sp.estat(iv2, "overid", print_results=False)
sec10_2_diag = scalars(weak=fs["statistic"], wu_hausman=en["statistic"], sargan=ov["iid_errors"]["sargan"])
print(sec10_2_diag.params)

# %% [markdown]
# The Cragg–Donald statistic for the labour-supply model with two
# endogenous regressors (`mtr`, `educ`), two instruments (`mothereduc`,
# `fathereduc`) and two exogenous regressors (`kidsl6`, `nwifeinc`). The
# book takes the smallest canonical correlation between the endogenous
# regressors and the instruments, both net of the exogenous regressors,
# and computes `((N - G - L)/L) / ((1 - r^2)/r^2)`. The residuals come from
# `sp.regress`; `sp.estat(..., "firststage")` reports Stata's minimum
# eigenvalue statistic, which uses `N - G - L - 1` (the constant counts
# as an exogenous regressor).

# %%
m2 = mroz[mroz.wage > 0].copy()
m2["nwifeinc"] = (m2.faminc - m2.wage * m2.hours) / 1000
res = {v: np.asarray(sp.regress(f"{v} ~ kidsl6 + nwifeinc", data=m2).residuals())
       for v in ("mtr", "educ", "mothereduc", "fathereduc")}
Xr, Zr = np.column_stack([res["mtr"], res["educ"]]), np.column_stack([res["mothereduc"], res["fathereduc"]])
qx, qz = np.linalg.qr(Xr)[0], np.linalg.qr(Zr)[0]
rB = np.linalg.svd(qx.T @ qz, compute_uv=False).min()
N, G, L = len(m2), 2, 2
iv_cd = sp.iv("hours ~ kidsl6 + nwifeinc + (mtr + educ ~ mothereduc + fathereduc)", data=m2, small=True)
sec10_2_cd = scalars(rB=rB, cragg_donald_book=((N - G - L) / L) / ((1 - rB ** 2) / rB ** 2),
                     min_eigenvalue=sp.estat(iv_cd, "firststage", print_results=False)["minimum_eigenvalue"])
print(sec10_2_cd.params)
