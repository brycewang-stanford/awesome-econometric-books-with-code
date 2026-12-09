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
# # Chapter 12 — Time-Series: Nonstationarity
#
# Colonescu, *Principles of Econometrics with R*, Chapter 12, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `tseries::adf.test(x, k)` (constant and trend) | `sp.unitroot(x, test="adf", trend="ct", lags=k)` | `dfuller x, trend lags(k)` |
# | `forecast::ndiffs(x)` (KPSS) | `sp.ndiffs(x)`; statistic `sp.unitroot(x, test="kpss", lags=trunc(3√n/13))` | `rpkpss.ado` (Mata) |
# | `tseries::po.test(cbind(b, f))` | `sp.phillips_ouliaris(test="Zalpha")` | `pperron e, noconstant` on the residuals |
# | `nls(...)` | `sp.nls` | `nl` |
#
# `adf.test` reports a p-value interpolated from its own table; Stata and
# StatsPAI use MacKinnon's response surface, so only the statistic is
# compared. `tseries::po.test` (Phillips–Ouliaris) is
# `sp.phillips_ouliaris(test="Zalpha")`; Stata has no such command, but the
# statistic is the Phillips–Perron Z(ρ) of the cointegrating residuals
# without a constant (`pperron e, noconstant lags(1)`).
#
# Original code for this chapter:
# [`ch12_time-series-nonstationarity.R`](original/ch12_time-series-nonstationarity.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from rp_data import read_data, sim
from rpfit import scalars

usa = read_data("usa")


def lagged(s: pd.Series, name: str) -> pd.DataFrame:
    """The series, its first lag, difference and lagged difference."""
    d = pd.DataFrame({name: s})
    d[f"L{name}"] = s.shift(1)
    d[f"D{name}"] = s.diff()
    d[f"LD{name}"] = d[f"D{name}"].shift(1)
    d[f"DD{name}"] = d[f"D{name}"].diff()
    return d


# %% [markdown]
# ## 12.2 Spurious regression
#
# Two independent random walks of 1,000 steps; the book regresses the
# last 701 values of one on the other. The steps come from `rp_data.py`.

# %%
s = sim("sim_ch12")
rw = pd.DataFrame({"y": np.cumsum(np.r_[0, s.vy.to_numpy()[1:]]), "x": np.cumsum(np.r_[0, s.vx.to_numpy()[1:]])})
sec12_2 = sp.regress("y ~ x", data=rw.iloc[299:1000])
print(sec12_2.summary())

# %% [markdown]
# ## 12.3 Unit root tests
#
# ADF tests with 10 lags for the federal funds rate `f` and the bond rate
# `b`, the Dickey–Fuller regressions `d(f) ~ L(f) + L(d(f))`, the ADF
# tests of the differences (2 and 1 lags), the regressions `d(df) ~
# L(df) - 1`, and the number of differences `ndiffs` finds.

# %%
f, b = lagged(usa.f, "f"), lagged(usa.b, "b")
sec12_3_adf = scalars(f=sp.unitroot(usa.f, test="adf", trend="ct", lags=10).statistic,
                      b=sp.unitroot(usa.b, test="adf", trend="ct", lags=10).statistic,
                      df=sp.unitroot(usa.f.diff().dropna(), test="adf", trend="ct", lags=2).statistic,
                      db=sp.unitroot(usa.b.diff().dropna(), test="adf", trend="ct", lags=1).statistic)
sec12_3_fdyn = sp.regress("Df ~ Lf + LDf", data=f)
sec12_3_bdyn = sp.regress("Db ~ Lb + LDb", data=b)
f["LDf2"] = f.Df.shift(1)
b["LDb2"] = b.Db.shift(1)
sec12_3_dfdyn = sp.regress("DDf ~ LDf2 - 1", data=f)
sec12_3_dbdyn = sp.regress("DDb ~ LDb2 - 1", data=b)
print(sec12_3_adf.params)


def kpss(x):
    x = pd.Series(x).dropna()
    return sp.unitroot(x, test="kpss", trend="c", lags=int(3 * np.sqrt(len(x)) / 13)).statistic


fb = sp.regress("b ~ f", data=usa)
ehat_fb = pd.Series(np.asarray(fb.residuals()))
sec12_3_ndiffs = scalars(nd_f=sp.ndiffs(usa.f.to_numpy()), nd_b=sp.ndiffs(usa.b.to_numpy()),
                         nd_e=sp.ndiffs(ehat_fb.to_numpy()),
                         kpss_f=kpss(usa.f), kpss_df=kpss(usa.f.diff()), kpss_b=kpss(usa.b),
                         kpss_db=kpss(usa.b.diff()), kpss_e=kpss(ehat_fb), kpss_de=kpss(ehat_fb.diff()))
print(sec12_3_ndiffs.params)

# %% [markdown]
# ## 12.4 Cointegration
#
# `b ~ f` and the Dickey–Fuller regression of its residuals without a
# constant, `d(e) ~ L(e) + L(d(e)) - 1`.

# %%
sec12_4_fb = fb
e = lagged(ehat_fb, "e")
sec12_4_adf = sp.regress("De ~ Le + LDe - 1", data=e)
print(sec12_4_adf.params)

# %% [markdown]
# The Phillips–Ouliaris test, `po.test(bfx)`: the Z(α) statistic of the
# residuals of `b ~ f` (`demean=TRUE`, so `trend="c"`), with the Bartlett
# lag `trunc(n/100)` of `lshort=TRUE`. The book prints −20.508.
#
# ```r
# bfx <- as.matrix(cbind(b,f), demean=FALSE)
# po.test(bfx)
# ```

# %%
po = sp.phillips_ouliaris(usa, ["b", "f"], trend="c", test="Zalpha", lags="short")
sec12_4_po = po.statistic
print(po)

# %% [markdown]
# ## 12.5 The error correction model
#
# `Db = -a (Lb - b1 - b2 Lf) + d0 Df + d1 LDf` by non-linear least squares,
# with the book's starting values from two OLS regressions; then the
# Dickey–Fuller regression of the implied equilibrium error `Lb - b1 - b2
# Lf`.

# %%
bf = pd.concat([b[["b", "Lb", "Db"]], f[["f", "Lf", "Df", "LDf"]]], axis=1)
ols1 = sp.regress("Lb ~ Lf", data=bf)
ols2 = sp.regress("b ~ Lb + f + Lf", data=bf)
start = {"a": 1 - ols2.params["Lb"], "b1": ols1.params["Intercept"], "b2": ols1.params["Lf"],
         "d0": ols2.params["f"], "d1": ols2.params["Lf"]}
sec12_5_ecm = sp.nls("Db ~ -{a}*(Lb - {b1} - {b2}*Lf) + {d0}*Df + {d1}*LDf", data=bf.dropna(), start=start)
c = sec12_5_ecm.params
eq = lagged(bf.Lb - c["b1"] - c["b2"] * bf.Lf, "e")
sec12_5_adf = sp.regress("De ~ Le + LDe - 1", data=eq)
print(sec12_5_ecm.params, sec12_5_adf.params)
