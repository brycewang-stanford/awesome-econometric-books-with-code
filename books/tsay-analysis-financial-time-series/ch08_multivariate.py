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
# # Chapter 8 — Multivariate time series analysis and its applications
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 8,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Book (SCA, R urca/fUnitRoots) | StatsPAI | Stata |
# |---|---|---|
# | VAR order by AIC (`miden ..., arfits 1 to 8`) | `sp.varsoc` | `varsoc` |
# | VAR(p) by least squares | `sp.var(z, lags=p)` | `var ..., lags(1/p)` |
# | `ca.jo(x, K=p)` (Johansen) | `sp.johansen(..., lags=p-1)` | `vecrank ..., lags(p) max` |
# | ECM / VECM | `sp.vec(..., lags=p-1, rank=1)` | `vec ..., lags(p) rank(1)` |
# | `lm`, `adfTest` | `sp.regress`, `sp.unitroot` | `regress`, `dfuller` |
#
# **How these numbers compare with the book's.** The book fits its VAR and
# VARMA models with SCA by exact ML; the VAR here is the least-squares fit
# (Stata's `var`, equal to conditional ML), so the estimates equal the book's
# only up to the treatment of the first p observations. StatsPAI's `lags` in
# `sp.johansen` and `sp.vec` counts the lagged differences (p − 1), Stata's
# `lags()` the order of the VAR in levels (p).
#
# **Not covered.** The VARMA(2,1) of the interest rates (Example 8.6) and the
# VMA models, which StatsPAI 1.48.0 does not fit; the multivariate Ljung–Box
# statistics Q_k(m) (`sp.mq` in StatsPAI 1.48.0, but Stata has no
# multivariate portmanteau test to compare with) and the sample
# cross-correlation matrices; the threshold cointegration of the S&P 500
# futures and spot prices. Plots.
#
# Original code for this chapter: [`sca-ex-ch8.txt`](original/sca-ex-ch8.txt),
# [`sca-ex8-6.txt`](original/sca-ex8-6.txt) and the Fortran program
# [`qstat.f`](original/qstat.f)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import eq_fit, johansen_fit, scalars, varsoc_fit, vec_beta, vec_eq

PARITY_NOTES = {}

# %% [markdown]
# ## 8.2 — VAR model of the monthly IBM and S&P 500 log returns (Example 8.4)
#
# Monthly log returns of IBM and the S&P 500 index in percent, 1926–2008
# (`m-ibmsp2608.txt`). The order criteria over lags 0–6 on the common
# sample; AIC picks VAR(5), which is then fitted.

# %%
m = read("m-ibmsp2608")
z = pd.DataFrame({"ibm": 100 * np.log1p(m.ibm), "sp": 100 * np.log1p(m.sp)})
soc = sp.varsoc(z, ["ibm", "sp"], maxlag=6)
ex8_4_varsoc = varsoc_fit(soc)
print(soc)

# %%
v5 = sp.var(z, ["ibm", "sp"], lags=5)
ex8_4_var_ibm = eq_fit(v5, "ibm")
ex8_4_var_sp = eq_fit(v5, "sp")
print(ex8_4_var_ibm, ex8_4_var_sp, sep="\n\n")

# %% [markdown]
# ## 8.2 — Monthly 1-year and 3-year Treasury rates (Example 8.6)
#
# Log monthly 1-year and 3-year constant-maturity rates, April 1953 to
# January 2001 (`m-gs1n3-5301.txt`). The book identifies the order with
# SCA's M statistic and AIC over VAR(1)–VAR(8) and then fits a VARMA(2,1)
# (not covered); the criteria and the VAR of the AIC order are below.

# %%
g = read("m-gs1n3-5301")
zz = pd.DataFrame({"r1": np.log(g.gs1), "r3": np.log(g.gs3)})
soc2 = sp.varsoc(zz, ["r1", "r3"], maxlag=8)
ex8_6_varsoc = varsoc_fit(soc2)
p_aic = int(soc2["AIC"].idxmin())
v4 = sp.var(zz, ["r1", "r3"], lags=p_aic)
ex8_6_var_r1 = eq_fit(v4, "r1")
ex8_6_var_r3 = eq_fit(v4, "r3")
print(soc2, "AIC order:", p_aic, ex8_6_var_r1, sep="\n")

# %% [markdown]
# ## 8.6 — Cointegration of the 3-month and 6-month Treasury bill rates
#
# Weekly 3-month and 6-month Treasury bill rates, December 1958 to 2004
# (`w-tb3n6ms.txt`): Johansen's trace and maximum-eigenvalue statistics for a
# VAR(3) in levels with an unrestricted constant, and the rank-one ECM.

# %%
w = read("w-tb3n6ms")
tb = pd.DataFrame({"tb3": w.v3m, "tb6": w.v6m})
sec8_6_tb_cajo = johansen_fit(sp.johansen(tb, ["tb3", "tb6"], lags=2, trend="c", test="trace"),
                              sp.johansen(tb, ["tb3", "tb6"], lags=2, trend="c", test="maxeig"))
vt = sp.vec(tb, ["tb3", "tb6"], lags=2, rank=1, trend="c")
sec8_6_tb_vec_D_tb3 = vec_eq(vt, "D_tb3")
sec8_6_tb_vec_D_tb6 = vec_eq(vt, "D_tb6")
sec8_6_tb_vec_beta = vec_beta(vt)
print(sec8_6_tb_cajo, vt.beta, sec8_6_tb_vec_D_tb3, sep="\n\n")

# %% [markdown]
# ## 8.8 — Pairs trading: BHP Billiton and Vale (`d-bhp0206.txt`, `d-vale0206.txt`)
#
# Daily log adjusted closing prices, July 2002 to March 2006: the regression
# of the BHP price on the Vale price, and the augmented Dickey–Fuller test of
# its residual (the spread), with one lagged difference and a constant.

# %%
bhp, vale = read("d-bhp0206"), read("d-vale0206")
px = pd.DataFrame({"bhp": np.log(bhp.adjclose), "vale": np.log(vale.adjclose)})
sec8_8_pairs = sp.regress("bhp ~ vale", data=px)
b = sec8_8_pairs.params
spread = px.bhp - (b["Intercept"] + b["vale"] * px.vale)
sec8_8_spread_adf = float(sp.unitroot(spread, test="adf", trend="c", lags=1).statistic)
print(sec8_8_pairs.summary(), sec8_8_spread_adf, sep="\n")
