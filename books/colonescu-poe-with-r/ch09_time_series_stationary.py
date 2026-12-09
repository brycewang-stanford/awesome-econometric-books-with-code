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
# # Chapter 9 — Time-Series: Stationary Variables
#
# Colonescu, *Principles of Econometrics with R*, Chapter 9, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `dynlm(d(u) ~ L(g, 0:3))` | `sp.regress` on lagged columns | `regress D.u L(0/3).g` |
# | `acf(x)` | `sp.corrgram(x)` | `corrgram` |
# | `bgtest(m, order, type, fill)` | `sp.estat(m, "bgodfrey", lags=, version=, fill=)` | `estat bgodfrey` / the auxiliary regression |
# | `dwtest(m)` | `sp.estat(m, "dwatson")` | `estat dwatson` |
# | `vcovHAC`, `NeweyWest`, `kernHAC` | `sp.regress(robust="hac", hac_kernel=, hac_bandwidth=, hac_prewhite=)` | `rphac.ado` (Mata) |
# | `nls(...)` | `sp.nls` | `nl` |
# | `nlWaldtest(m, "b[4]=-b[2]*b[3]")` | `sp.nlcom` (Wald χ² = (est/se)²) | `testnl` |
# | `forecast::ets(y)` | `sp.ets(y)` | — |
# | `HoltWinters(y, beta=FALSE, gamma=FALSE)` | `sp.tssmooth(y, s0=y[0])` | `tssmooth exponential, s0()` |
#
# AIC and BIC follow Stata's convention (see Chapter 6): R's are larger by
# 2 and by `log(N)`.
#
# Original code for this chapter:
# [`ch09_time-series-stationary-variables.R`](original/ch09_time-series-stationary-variables.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from rp_data import read_data
from rpfit import scalars

okun = read_data("okun")
okun["du"] = okun.u.diff()
for j in range(1, 6):
    okun[f"g{j}"] = okun.g.shift(j)

# %% [markdown]
# ## 9.2 Finite distributed lags
#
# Okun's law with three and with two lags of growth, and their R², F, AIC
# and BIC (`broom::glance`).

# %%
sec9_2_L3 = sp.regress("du ~ g + g1 + g2 + g3", data=okun)
sec9_2_L2 = sp.regress("du ~ g + g1 + g2", data=okun)
rows = {}
for name, m in (("L3", sec9_2_L3), ("L2", sec9_2_L2)):
    g = m.glance().iloc[0]
    rows.update({f"r2_{name}": m.r2, f"F_{name}": g["f_statistic"], f"aic_{name}": g["aic"], f"bic_{name}": g["bic"]})
sec9_2_fit = scalars(**rows)
print(sp.regtable(sec9_2_L3, sec9_2_L2))

# %% [markdown]
# The autocorrelations of the growth rate (`acf(growth_rate)`, first 12 lags).

# %%
ac = sp.corrgram(okun["g"], lags=12)
sec9_2_acf = scalars(**{f"ac{j}": v for j, v in ac["AC"].items()})
print(ac)

# %% [markdown]
# ## 9.3 Serial correlation
#
# The Phillips curve for Australia, `inf ~ diff(u)`, the first five
# autocorrelations of its residuals, the Breusch–Godfrey tests
# `bgtest(order=1, type="F", fill=0)`, `fill=NA`, `order=4, type="Chisq",
# fill=0` and `fill=NA`, and the Durbin–Watson statistic.

# %%
ph = read_data("phillips_aus")
ph["du"] = ph.u.diff()
ph["linf"] = ph.inf.shift(1)
ph["ldu"] = ph.du.shift(1)
d = ph.dropna(subset=["du"]).reset_index(drop=True)
phill = sp.regress("inf ~ du", data=d)
sec9_3 = phill
sec9_3_acf = scalars(**{f"ac{j}": v for j, v in sp.corrgram(pd.Series(np.asarray(phill.residuals())), lags=5)["AC"].items()})
bg = lambda lags, version, fill: sp.estat(phill, "bgodfrey", lags=lags, version=version, fill=fill, print_results=False)["statistic"]
sec9_3_bg_f1_fill0 = bg(1, "fstat", "zero")
sec9_3_bg_f1_fillna = bg(1, "fstat", "drop")
sec9_3_bg_chi4_fill0 = bg(4, "iid", "zero")
sec9_3_bg_chi4_fillna = bg(4, "iid", "drop")
sec9_3_dw = sp.estat(phill, "dwatson", print_results=False)["statistic"]
print(sec9_3_bg_f1_fill0, sec9_3_bg_f1_fillna, sec9_3_bg_chi4_fill0, sec9_3_bg_chi4_fillna, sec9_3_dw)

# %% [markdown]
# ## 9.4 Estimation with serially correlated errors
#
# Standard errors of the Phillips curve: the usual ones, `vcovHAC`
# (quadratic-spectral kernel, Andrews bandwidth), `NeweyWest` (Bartlett
# kernel, Newey–West bandwidth, VAR(1) prewhitening) and `kernHAC`
# (quadratic-spectral, prewhitened). `sp.regress(robust="hac")` takes the
# kernel, the bandwidth rule (`"andrews"`; `hac_lags="nw1994"` is
# `NeweyWest(lag=NULL)`), VAR(1) prewhitening and `hac_small=True` for
# sandwich's `adjust=TRUE`. Stata has no such options; the do-file computes
# the three estimators in Mata (`rphac.ado`).

# %%
sec9_4_vcovhac = sp.regress("inf ~ du", data=d, robust="hac", hac_kernel="qs",
                            hac_bandwidth="andrews", hac_small=True)
sec9_4_neweywest = sp.regress("inf ~ du", data=d, robust="hac", hac_lags="nw1994", hac_prewhite=1)
sec9_4_kernhac = sp.regress("inf ~ du", data=d, robust="hac", hac_kernel="qs",
                            hac_bandwidth="andrews", hac_prewhite=1, hac_small=True)
print(pd.DataFrame({"Incorrect": phill.std_errors, "vcovHAC": sec9_4_vcovhac.std_errors,
                    "NeweyWest": sec9_4_neweywest.std_errors, "kernHAC": sec9_4_kernhac.std_errors}))

# %% [markdown]
# The AR(1) error model estimated by non-linear least squares,
# `inf = b1(1 - rho) + b2 Du + rho Linf - rho b2 LDu`, and the general
# ARDL model `inf ~ L(inf) + d(u) + L(d(u))` with the Wald test of the
# restriction `b4 = -b2 b3` that turns it into the AR(1) model.

# %%
dd = ph.dropna()
sec9_4_nls = sp.nls("inf ~ {b1}*(1-{r1}) + {b2}*du + {r1}*linf - {r1}*{b2}*ldu", data=dd,
                    start={"r1": 0.5, "b1": 0.5, "b2": -0.5})
sec9_4_gen = sp.regress("inf ~ linf + du + ldu", data=dd)
w = sp.nlcom(sec9_4_gen, "_b[ldu] + _b[linf]*_b[du]")
sec9_4_nlwald = (w["estimate"] / w["se"]) ** 2
print(sec9_4_nls.params, sec9_4_nlwald)

# %% [markdown]
# ## 9.7 Autoregressive models
#
# The AR(2) model of growth, and the AIC and BIC of AR(1) … AR(5), each on
# all the observations its lags allow.

# %%
sec9_7_ar2 = sp.regress("g ~ g1 + g2", data=okun)
rows = {}
for i in range(1, 6):
    g = sp.regress("g ~ " + " + ".join(f"g{j}" for j in range(1, i + 1)), data=okun).glance().iloc[0]
    rows.update({f"aic{i}": g["aic"], f"bic{i}": g["bic"]})
sec9_7_ic = scalars(**rows)
print(pd.Series(rows).values.reshape(5, 2).T)

# %% [markdown]
# ## 9.8 Forecasting
#
# `forecast(ar(y, aic=FALSE, order.max=2, method="ols"), 3)`: the AR(2)
# forecasts for three quarters and their standard errors,
# `sqrt(var.pred * cumsum(psi^2))`, where `ar.ols`'s `var.pred` is the sum
# of squared residuals over the number of residuals (no degrees-of-freedom
# correction).

# %%
b = sec9_7_ar2.params
e = np.asarray(sec9_7_ar2.residuals())
var_pred = float(e @ e / len(e))
hist = list(okun.g.to_numpy())
psi = [1.0, b["g1"]]
psi.append(b["g1"] * psi[1] + b["g2"])
fc = []
for h in range(3):
    fc.append(b["Intercept"] + b["g1"] * hist[-1] + b["g2"] * hist[-2])
    hist.append(fc[-1])
se = np.sqrt(var_pred * np.cumsum(np.square(psi)))
sec9_8_fcst = scalars(f1=fc[0], f2=fc[1], f3=fc[2], se1=se[0], se2=se[1], se3=se[2],
                      lo95_1=fc[0] - stats.norm.ppf(0.975) * se[0], hi95_1=fc[0] + stats.norm.ppf(0.975) * se[0])
print(sec9_8_fcst.params)

# %% [markdown]
# Exponential smoothing: `forecast::ets(y)` chooses ETS(A,N,N) with
# `alpha` = 0.380 and an initial level of 1.53. `sp.ets` gives the same
# model and likelihood (AIC 342.87, as R). Stata has no ETS estimator, so
# this result is not part of the Stata comparison.

# %%
okun_ets = sp.ets(okun.g.to_numpy())
print(okun_ets)

# %% [markdown]
# `HoltWinters(y, beta=FALSE, gamma=FALSE)` is simple exponential smoothing
# with `alpha` chosen by least squares and the level starting at the first
# observation; `forecast(okun.HW, 1)` is the last level. `sp.tssmooth` is
# Stata's `tssmooth exponential` (`s0=` the first observation).
#
# ```r
# okun.HW <- HoltWinters(y, beta=FALSE, gamma=FALSE)
# okunf.HW <- forecast(okun.HW,1)
# ```

# %%
g = okun.g.to_numpy()
hw = sp.tssmooth(g, method="exponential", s0=g[0], forecast=1)
sec9_8_hw = scalars(a=hw.params["alpha"], sse=hw.rss, fc1=hw.final["level"])
print(hw.summary())
