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
# # Chapter 9 — Multivariate time series models
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# **Data.** `spurious` (two independent random walks, T = 200) and
# `money` (US money demand, quarterly 1954–1994, Hoffman and Rasche) are
# the same in the 2nd and the 5th edition. The PPP illustration uses the
# 2nd edition's `ppp` (Italy and France, monthly 1981:1–1996:6), because
# the 5th edition's `ppp2` (euro area and UK) has no open copy; its numbers
# therefore differ from the 5th edition's tables.
#
# **`money`'s variable names are permuted.** The Stata file names its
# columns `quarter m infl cpr y tbr`, but the values are in the order
# quarter, inflation, log real M1, log real GDP, commercial paper rate,
# T-bill rate (the column named `m` has mean 4.3 and negative values, an
# inflation rate; the one named `infl` lies between 6.28 and 6.81, the log
# of M1; the one named `cpr` between 7.41 and 8.60, log GDP). R's code renames them in this order
# (`colnames(df) = c("date", "infl", "m", "y", "cpr", "tbr")`), and so do
# the script and the do-file.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `ur.df(x, type="none", lags=k)` | `sp.unitroot(x, test="adf", trend="n", lags=k)` | `dfuller x, noconstant lags(k)` |
# | `ca.jo(Y, type="eigen", ecdet="const", K=K)` | `sp.johansen(d, vars, lags=K-1, trend="rc", test="maxeig")` | `vecrank vars, lags(K) trend(rconstant) max` |
# | `ca.jo(..., type="trace")` | `test="trace"` | `vecrank` (trace) |
# | `joci@V[, 1]` | `.eigenvectors[:, 0]` | `vec vars, rank(1) lags(K) trend(rconstant)`, `e(beta)` |
#
# Negash's code gives no table numbers for this chapter; the example ids
# number the examples in order.
#
# **Not covered.** The last regression of R's code (the lagged error
# correction term on the differences, which reverses the error-correction
# equation the book estimates); plots.
#
# Original code for this chapter:
# [`negash-r/chapter09.R`](original/negash-r/chapter09.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from vb_data import read
from vbfit import Fit, scalars


def adf(x, trend, lags):
    """ADF t statistics at each number of lags (``dfuller``'s r(Zt))."""
    x = np.asarray(x, float)
    return scalars(**{f"t{k}": sp.unitroot(x, test="adf", trend=trend, lags=k).statistic for k in lags})


def johansen(d, variables, K, test):
    """Eigenvalues and test statistics of ``ca.jo(K=K, ecdet="const")``."""
    r = sp.johansen(d, variables, lags=K - 1, trend="rc", test=test)
    vals = {f"lambda{j + 1}": v for j, v in enumerate(r.eigenvalues)}
    vals.update({f"stat{j}": v for j, v in enumerate(r.test_stats)})
    return r, scalars(**vals)


def beta1(r, variables):
    """The first cointegrating vector, normalised on the first variable."""
    v = np.asarray(r.eigenvectors)[:, 0]
    v = v / v[0]
    names = list(variables[1:]) + ["_cons"]
    return Fit(pd.Series(v[1:], index=names), pd.Series(0.0, index=names))


# %% [markdown]
# ## A spurious regression
#
# Stata: `regress y x`

# %%
spur = read("spurious")
ex9_2 = sp.regress("y ~ x", data=spur)
print(ex9_2.summary())

# %% [markdown]
# ## Unit root tests for the log price ratio
#
# p − p* = `lnp` (log Italian minus log French prices), without and with a
# trend, lags 0–6, 12, 24 and 36. Stata: `dfuller lnp, lags(k)` and
# `dfuller lnp, trend lags(k)`

# %%
ppp = read("ppp")
lags = [0, 1, 2, 3, 4, 5, 6, 12, 24, 36]
ex9_1_c = adf(ppp["lnp"], "c", lags)
ex9_1_ct = adf(ppp["lnp"], "ct", lags)
ex9_1_ct

# %% [markdown]
# ## Engle–Granger: the exchange rate on the price ratio
#
# OLS of `lnx` on `lnp`, then the ADF test without deterministic terms on
# the residuals, 0–6 lags. Stata: `regress lnx lnp`, `predict e, resid`,
# `dfuller e, noconstant lags(k)`

# %%
ex9_2_eg = sp.regress("lnx ~ lnp", data=ppp)
ex9_2_adf = adf(ex9_2_eg.residuals(), "n", range(7))
ex9_2_adf

# %% [markdown]
# ## Engle–Granger with unrestricted price coefficients
#
# Stata: `regress lnx lnit lnfr`, then the ADF test on the residuals.

# %%
ex9_3_eg = sp.regress("lnx ~ lnit + lnfr", data=ppp)
ex9_3_adf = adf(ex9_3_eg.residuals(), "n", range(7))
print(ex9_3_eg.summary())

# %% [markdown]
# ## Johansen tests for PPP
#
# The maximum eigenvalue test for (lnx, lnit, lnfr) with the constant
# restricted to the cointegrating space, VAR orders 3 and 13, and the
# first cointegrating vector of the order-13 model. Stata: `vecrank lnx
# lnit lnfr, lags(3) trend(rconstant) max`; `vec lnx lnit lnfr, rank(1)
# lags(13) trend(rconstant)`

# %%
pvars = ["lnx", "lnit", "lnfr"]
_, ex9_4_k3 = johansen(ppp, pvars, 3, "maxeig")
j13, ex9_4_k13 = johansen(ppp, pvars, 13, "maxeig")
print(j13.summary())
ex9_5_beta = beta1(j13, pvars)
ex9_5_beta

# %% [markdown]
# ## Money demand: Engle–Granger regressions
#
# Three long-run relations (money demand m on y and tbr; the Fisher
# relation infl on tbr; the risk premium cpr on tbr), each with the ADF
# test (constant, 6 lags) on its residuals, as R's code does it. Stata:
# `regress m y tbr`, `predict e, resid`, `dfuller e, lags(6)`

# %%
money = read("money")
money.columns = ["quarter", "infl", "m", "y", "cpr", "tbr"]
ex9_6_md = sp.regress("m ~ y + tbr", data=money)
ex9_6_md_adf = sp.unitroot(np.asarray(ex9_6_md.residuals(), float), test="adf", trend="c", lags=6).statistic
ex9_6_fe = sp.regress("infl ~ tbr", data=money)
ex9_6_fe_adf = sp.unitroot(np.asarray(ex9_6_fe.residuals(), float), test="adf", trend="c", lags=6).statistic
ex9_6_rp = sp.regress("cpr ~ tbr", data=money)
ex9_6_rp_adf = sp.unitroot(np.asarray(ex9_6_rp.residuals(), float), test="adf", trend="c", lags=6).statistic
print(ex9_6_md.summary())

# %% [markdown]
# ## Johansen tests for the five money-demand variables
#
# Trace and maximum eigenvalue tests, VAR orders 5 and 6, constant
# restricted. Stata: `vecrank m infl cpr y tbr, lags(5) trend(rconstant)`
# (and `max`)

# %%
mvars = ["m", "infl", "cpr", "y", "tbr"]
_, ex9_6_trace5 = johansen(money, mvars, 5, "trace")
_, ex9_6_trace6 = johansen(money, mvars, 6, "trace")
_, ex9_6_max5 = johansen(money, mvars, 5, "maxeig")
_, ex9_6_max6 = johansen(money, mvars, 6, "maxeig")
ex9_6_trace6

# %% [markdown]
# ## Cointegrating vectors of the money demand and risk premium systems
#
# Four-variable systems (m, infl, y, tbr) and (cpr, infl, y, tbr), VAR
# order 6: the maximum eigenvalue tests and the first cointegrating vector.
# Stata: `vecrank ..., lags(6) trend(rconstant) max` and `vec ..., rank(1)
# lags(6) trend(rconstant)`

# %%
md_vars, rp_vars = ["m", "infl", "y", "tbr"], ["cpr", "infl", "y", "tbr"]
jmd, ex9_7_md = johansen(money, md_vars, 6, "maxeig")
jrp, ex9_7_rp = johansen(money, rp_vars, 6, "maxeig")
ex9_7_md_beta = beta1(jmd, md_vars)
ex9_7_rp_beta = beta1(jrp, rp_vars)
ex9_7_md_beta
