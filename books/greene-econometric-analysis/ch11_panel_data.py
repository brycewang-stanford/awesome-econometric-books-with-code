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
# # Chapter 11 — Models for panel data
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 11, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# Greene publishes no code for this chapter. The examples use the
# Cornwell–Rupert wage panel (Table F8.1; the file has no id or year
# column, its rows run person by person, 7 years each), the airline cost
# panel (F6.1) and Munnell's state production data (F10.1); the ids number
# the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `regress y x, vce(cluster id)` | `sp.regress(..., cluster="id")` |
# | `xtreg y x, fe` / `re` / `be` | `sp.panel(df, f, entity="id", time="t", method="fe"/"re"/"be")` |
# | `xtreg y x, fe vce(cluster id)` | `sp.panel(..., method="fe", cluster="id")` |
# | `hausman fe re` | `sp.hausman(fe, re)` |
# | `xtreg y x xbar, re` (Mundlak) | `sp.panel(..., method="mundlak")` |
# | `xthtaylor y x z, endog(...)` | `sp.xthtaylor(f, df, id="id", endog=[...])` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import scalars, table

# %% [markdown]
# ## 11.1 — Cornwell and Rupert's wage equation: pooled, fixed, random and between (Table F8.1)
#
# ln wage on experience and its square, weeks worked, occupation,
# industry, south, SMSA, married, union, education, female and black.
# The time-invariant education, female and black drop out of the within
# estimator. Stata: `regress ..., vce(cluster id)`, `xtreg ..., fe`,
# `xtreg ..., re`, `xtreg ..., be`.

# %%
cr = read("F8.1")
cr["id"] = np.repeat(np.arange(1, len(cr) // 7 + 1), 7)
cr["t"] = np.tile(np.arange(1, 8), len(cr) // 7)
cr["EXP2"] = cr["EXP"] ** 2
xv = ["EXP", "EXP2", "WKS", "OCC", "IND", "SOUTH", "SMSA", "MS", "UNION"]
f = "LWAGE ~ " + " + ".join(xv + ["ED", "FEM", "BLK"])
sec11_1_pooled = sp.regress(f, data=cr, cluster="id")
sec11_1_fe = sp.panel(cr, f, entity="id", time="t", method="fe")
sec11_1_re = sp.panel(cr, f, entity="id", time="t", method="re")
be = sp.panel(cr, f, entity="id", time="t", method="be")
# the between result's nobs is the 595 person means; Stata's e(N) counts the
# 4,165 observations, which StatsPAI 1.48.0 reports as model_info["n_rows"]
sec11_1_be = table(dict(be.params), dict(be.std_errors), nobs=be.model_info["n_rows"])
print(sec11_1_fe.params, sec11_1_re.params, sep="\n\n")

# %% [markdown]
# ## 11.2 — Fixed effects with cluster-robust standard errors
#
# Stata: `xtreg ..., fe vce(cluster id)`.

# %%
sec11_2 = sp.panel(cr, f, entity="id", time="t", method="fe", cluster="id")
print(sec11_2.std_errors)

# %% [markdown]
# ## 11.3 — Hausman test, fixed against random effects
#
# The nine time-varying coefficients. Here the difference of the two
# covariance matrices is not positive definite, as Stata also warns; both
# use the generalized inverse. Stata: `hausman fe re`.

# %%
h = sp.hausman(sec11_1_fe, sec11_1_re)
sec11_3 = h["statistic"]
print(h["statistic"], h["df"])

# %% [markdown]
# ## 11.4 — Mundlak's correlated random effects
#
# The random effects model with the person means of the nine time-varying
# regressors added; the Wald test that the means' coefficients are zero is
# a robust form of the Hausman test. Stata: `xtreg LWAGE ... m_EXP ... m_UNION, re`,
# `test m_EXP ... m_UNION`.

# %%
for v in xv:
    cr["m_" + v] = cr.groupby("id")[v].transform("mean")
fm = f + " + " + " + ".join("m_" + v for v in xv)
sec11_4 = sp.panel(cr, fm, entity="id", time="t", method="re")
sec11_4_test = sp.test(sec11_4, [f"m_{v} = 0" for v in xv])
print(sec11_4.params, sec11_4_test["statistic"])

# %% [markdown]
# ## 11.5 — Hausman and Taylor's estimator
#
# Time-varying exogenous: occupation, south, SMSA, industry; time-varying
# endogenous: experience, its square, weeks worked, married, union;
# time-invariant exogenous: female, black; time-invariant endogenous:
# education. Stata: `xthtaylor LWAGE OCC SOUTH SMSA IND EXP EXP2 WKS MS UNION FEM BLK ED, endog(EXP EXP2 WKS MS UNION ED)`.

# %%
ht = "LWAGE ~ OCC + SOUTH + SMSA + IND + EXP + EXP2 + WKS + MS + UNION + FEM + BLK + ED"
sec11_5 = sp.xthtaylor(ht, cr, id="id", endog=["EXP", "EXP2", "WKS", "MS", "UNION", "ED"])
print(sec11_5.summary())

# %% [markdown]
# ## 11.6 — Airline costs: two-way fixed and random effects (Table F6.1)
#
# ln cost on ln output, ln fuel price and load factor with firm effects
# and year dummies: within and random effects. Stata:
# `xtreg lnC t2-t15 lnQ lnPF LF, fe`, `xtreg ..., re`.

# %%
air = read("F6.1")
air["lnC"], air["lnQ"], air["lnPF"] = np.log(air["C"]), np.log(air["Q"]), np.log(air["PF"])
for t in range(2, 16):
    air[f"t{t}"] = (air["T"] == t).astype(float)
fa = "lnC ~ " + " + ".join(f"t{t}" for t in range(2, 16)) + " + lnQ + lnPF + LF"
sec11_6_fe = sp.panel(air, fa, entity="I", time="T", method="fe")
sec11_6_re = sp.panel(air, fa, entity="I", time="T", method="re")
print(sec11_6_fe.params[["lnQ", "lnPF", "LF"]], sec11_6_re.params[["lnQ", "lnPF", "LF"]])

# %% [markdown]
# ## 11.7 — Munnell's public capital and state output (Table F10.1)
#
# ln gross state product on ln public capital, ln private capital, ln
# employment and unemployment, 48 states × 17 years: pooled, fixed and
# random effects. Stata: `regress`, `xtreg ..., fe`, `xtreg ..., re`.

# %%
mu = read("F10.1")
mu["sid"] = mu["STATE"].astype("category").cat.codes + 1
for v in ["GSP", "P_CAP", "PC", "EMP"]:
    mu["ln" + v] = np.log(mu[v])
fmu = "lnGSP ~ lnP_CAP + lnPC + lnEMP + UNEMP"
sec11_7_ols = sp.regress(fmu, data=mu)
sec11_7_fe = sp.panel(mu, fmu, entity="sid", time="YR", method="fe")
sec11_7_re = sp.panel(mu, fmu, entity="sid", time="YR", method="re")
print(sp.esttab(sec11_7_ols, sec11_7_fe, sec11_7_re))
