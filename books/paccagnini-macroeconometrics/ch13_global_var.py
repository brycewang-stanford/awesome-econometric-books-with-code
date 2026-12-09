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
# # Chapter 13 — Global VAR: the country models
#
# Paccagnini, *Macroeconometrics*, Chapter 13 (Section 13.7.2), the
# author's `empirical_example_GlobalVAR.py`, on the simulated eight-country
# panel the author publishes (`gvar_simulated_data.csv`, GDP growth,
# inflation and a short rate, 162 quarters). The United States is a VAR(1);
# every other country a VARX*(1,1) in its own lag and the current and
# lagged trade-weighted foreign variables $y^*_{it} = \sum_j w_{ij} y_{jt}$;
# Table 13.7 tests the weak exogeneity of the foreign variables. Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | Book (numpy) | StatsPAI | Stata |
# |---|---|---|
# | `estimate_var_usa` (OLS VAR(1)) | `sp.var(..., lags=1)` | `var ..., lags(1)` |
# | `estimate_varx` (OLS, equation by equation) | `sp.regress` | `regress` |
# | `test_weak_exog` ($F$ test of the lagged residual) | `sp.regress` + $F = t^2$ | `regress` + `test` |
#
# **Not ported.** The stacked global model's generalised impulse responses
# and their bootstrap bands, and the generalised FEVD, are computed by the
# book's own code from these estimates (no StatsPAI or Stata GVAR
# command). The Panel VAR of Section 13.7.1 (`empirical_example_PanelVAR.py`)
# simulates its panel inside the script and estimates it with the book's
# own within-transformation code. StatsPAI 1.48.0's `sp.panel_var` is the
# GMM panel VAR of R `panelvar`, a different estimator, and its Stata
# counterpart (`pvar`, SSC) is not used in this repository.
#
# Original code for this chapter: [`Chapter_13/`](original/Chapter_13/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import gvar
from pafit import Fit, scalars, ols_fit, eq_fit

COUNTRIES = ["USA", "Euro_Area", "UK", "Japan", "China", "Canada", "Korea", "Brazil"]
VARS = ["gdp", "inf", "rs"]
W = np.array([
    [0.00, 0.18, 0.10, 0.12, 0.14, 0.22, 0.13, 0.11],
    [0.26, 0.00, 0.18, 0.10, 0.14, 0.08, 0.12, 0.12],
    [0.22, 0.36, 0.00, 0.08, 0.10, 0.07, 0.08, 0.09],
    [0.28, 0.14, 0.07, 0.00, 0.21, 0.08, 0.13, 0.09],
    [0.20, 0.18, 0.08, 0.18, 0.00, 0.08, 0.18, 0.10],
    [0.55, 0.09, 0.07, 0.07, 0.08, 0.00, 0.07, 0.07],
    [0.25, 0.14, 0.08, 0.20, 0.18, 0.07, 0.00, 0.08],
    [0.22, 0.20, 0.10, 0.08, 0.14, 0.08, 0.08, 0.00]])
W = W / W.sum(1, keepdims=True)
raw = gvar()
data = {c: raw[raw.country == c][VARS].reset_index(drop=True) for c in COUNTRIES}
T = len(data["USA"])

# %% [markdown]
# ## Country models

# %%
v = sp.var(data["USA"], VARS, lags=1)
for e in VARS:
    globals()[f"ex13_1_USA_{e}"] = eq_fit(v, e)
resid = {}
for i, c in enumerate(COUNTRIES[1:], start=1):
    star = sum(W[i, j] * data[c2][VARS].to_numpy() for j, c2 in enumerate(COUNTRIES) if j != i)
    d = data[c].copy()
    for k, x in enumerate(VARS):
        d[f"{x}_l1"] = d[x].shift(1)
        d[f"{x}s"] = star[:, k]
        d[f"{x}s_l1"] = d[f"{x}s"].shift(1)
    d = d.iloc[1:].reset_index(drop=True)
    X = [f"{x}_l1" for x in VARS] + [f"{x}s" for x in VARS] + [f"{x}s_l1" for x in VARS]
    U = []
    for e in VARS:
        r = sp.regress(f"{e} ~ " + " + ".join(X), data=d)
        globals()[f"ex13_1_{c}_{e}"] = ols_fit(r, X)
        U.append(np.asarray(r.data_info["residuals"]))
    resid[c] = (np.column_stack(U), d[[f"{x}s" for x in VARS]].to_numpy(), star)
print(pd.DataFrame({c: globals()[f"ex13_1_{c}_gdp"].params for c in COUNTRIES[1:]}).round(3))

# %% [markdown]
# ## Table 13.7 — weak exogeneity of the foreign variables
#
# For each foreign variable, its first difference on a constant, its own
# lag (set to zero in the first row, as in the book) and the lagged
# GDP-equation residual; $F$ for the residual's coefficient.

# %%
rows = {}
for c in COUNTRIES[1:]:
    U, _, star = resid[c]
    Te = len(U)
    dys = np.diff(star[-Te - 1:], axis=0)[-Te:][1:]
    ec = U[:-1, 0]
    out = {}
    for k, x in enumerate(VARS):
        y = dys[:, k]
        lag = np.r_[0.0, y[:-1]]
        r = sp.regress("y ~ lag + ec", data=pd.DataFrame({"y": y, "lag": lag, "ec": ec}))
        out[f"F_{x}"] = (r.params["ec"] / r.std_errors["ec"]) ** 2
    globals()[f"ex13_2_weakexog_{c}"] = scalars(**out)
    rows[c] = out
print(pd.DataFrame(rows).T.round(2))
