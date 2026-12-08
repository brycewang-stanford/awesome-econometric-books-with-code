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
# # Chapter 10 — Cointegration: the US money demand function
#
# Hayashi, *Econometrics* (2000), Chapter 10, on the annual US money
# demand data of Stock and Watson (1993), 1900–1989: log real M1
# $m - p$, log NNP $y$ and the commercial paper rate $R$ (percent). With
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `dfuller x, trend lags(p)` (p by BIC) | `sp.unitroot(df, "x", trend="ct", lags="bic")` |
# | `regress mp y R` | `sp.regress("mp ~ y + R", data=df)` |
# | `dfuller e, noconstant lags(1)` on the residuals | `sp.engle_granger(df, ["mp", "y", "R"], lags=1)` |
# | `newey mp y R <leads and lags of Δy, ΔR>, lag(2)` (DOLS) | `sp.regress(..., robust="hac", hac_lags=2, hac_small=True)` |
# | `vecrank mp y R, lags(2)` | `sp.johansen(df, ["mp", "y", "R"], lags=1)` |
# | `vec mp y R, lags(2) rank(1)` | `sp.vec(df, ["mp", "y", "R"], lags=1, rank=1)` |
#
# **What is computed.** hayashir has no code for this chapter. The
# examples apply the chapter's tools to the money demand data:
# unit-root tests of the three series, the static cointegrating
# regression and the Engle–Granger test, dynamic OLS with two leads and
# two lags of the differenced regressors (Newey–West standard errors with
# 2 lags; Hayashi corrects the OLS standard errors by a long-run variance
# instead, which is not reproduced; StatsPAI has no DOLS / FMOLS
# estimator, so the regression is written out for `sp.regress`), Johansen's trace test and the VECM
# with one cointegrating relation. The specifications are ours; the
# book's tables are not reproduced. Note that StatsPAI counts lagged
# *differences* (`lags=1`) where Stata counts lags of the levels
# (`lags(2)`).
#
# Original data: `MPYR.ASC` in Hayashi's zip, as read by hayashir
# ([`data-raw/moneydemand.R`](original/data-raw/moneydemand.R);
# [sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import Fit, scalars, summ

m = read("moneydemand")
m["mp"] = m["log_m1"] - m["log_p"]
m["y"] = m["log_nnp"]
m["R"] = m["interest_rate"]
T = len(m)
PMAX = int(12 * (T / 100) ** 0.25)
PMAX

# %% [markdown]
# ## The data and unit-root tests (constant and trend, lag order by BIC)
# Stata: `summarize mp y R`; the BIC loop on the common sample, then
# `dfuller x, trend lags(p)`

# %%
sec10_5_summ = summ(m, ["mp", "y", "R"])


def ur(r):
    return scalars(stat=r.statistic, lags=r.lags, b_lag=r.rho, se_lag=r.se)


sec10_5_ur_mp = ur(sp.unitroot(m, "mp", trend="ct", lags="bic", max_lags=PMAX))
sec10_5_ur_y = ur(sp.unitroot(m, "y", trend="ct", lags="bic", max_lags=PMAX))
sec10_5_ur_R = ur(sp.unitroot(m, "R", trend="ct", lags="bic", max_lags=PMAX))
sec10_5_ur_mp, sec10_5_ur_y, sec10_5_ur_R

# %% [markdown]
# ## The static cointegrating regression and the Engle–Granger test
# Stata: `regress mp y R`; `predict e, resid`; `dfuller e, noconstant lags(1)`

# %%
sec10_5_ols = sp.regress("mp ~ y + R", data=m)
print(sec10_5_ols.summary())
sec10_5_eg = sp.engle_granger(m, ["mp", "y", "R"], lags=1).test_stats
sec10_5_eg

# %% [markdown]
# ## Dynamic OLS with two leads and two lags
# $m_t - p_t = \beta_0 + \beta_1 y_t + \beta_2 R_t + \sum_{j=-2}^{2}
# (\gamma_j \Delta y_{t-j} + \delta_j \Delta R_{t-j}) + u_t$.
# Stata: `newey mp y R F2.dy F.dy dy L.dy L2.dy F2.dR F.dR dR L.dR L2.dR, lag(2)`

# %%
m["dy"] = m["y"].diff()
m["dR"] = m["R"].diff()
leads = []
for j, tag in ((-2, "f2"), (-1, "f1"), (0, "l0"), (1, "l1"), (2, "l2")):
    for v in ("dy", "dR"):
        m[f"{v}_{tag}"] = m[v].shift(j)
order = [f"dy_{t}" for t in ("f2", "f1", "l0", "l1", "l2")] + \
        [f"dR_{t}" for t in ("f2", "f1", "l0", "l1", "l2")]
dols_data = m.dropna(subset=order).reset_index(drop=True)
sec10_5_dols = sp.regress("mp ~ y + R + " + " + ".join(order), data=dols_data,
                          robust="hac", hac_lags=2, hac_small=True)
sec10_5_dols.params[["y", "R"]]

# %% [markdown]
# ## Johansen's trace test
# VAR(2) in levels (one lagged difference), unrestricted constant.
# Stata: `vecrank mp y R, lags(2) trend(constant)`

# %%
jo = sp.johansen(m, ["mp", "y", "R"], lags=1, trend="c")
sec10_5_trace = scalars(**{f"trace{r}": jo.test_stats[r] for r in range(3)},
                        **{f"lambda{r + 1}": jo.eigenvalues[r] for r in range(3)})
sec10_5_trace

# %% [markdown]
# ## The VECM with one cointegrating relation
# The cointegrating vector normalised on $m - p$ (Johansen's
# normalisation) with its standard errors, and the three short-run
# equations. Stata: `vec mp y R, lags(2) rank(1) trend(constant)`

# %%
ve = sp.vec(m, ["mp", "y", "R"], lags=1, rank=1, trend="c")
sec10_5_beta = Fit(ve.beta.loc[["y", "R"], "_ce1"], ve.beta_se.loc[["y", "R"], "_ce1"], nobs=ve.n_obs)
sec10_5_vec_mp = Fit(ve.coefs["D_mp"]["coef"], ve.coefs["D_mp"]["se"], nobs=ve.n_obs)
sec10_5_vec_y = Fit(ve.coefs["D_y"]["coef"], ve.coefs["D_y"]["se"], nobs=ve.n_obs)
sec10_5_vec_R = Fit(ve.coefs["D_R"]["coef"], ve.coefs["D_R"]["se"], nobs=ve.n_obs)
sec10_5_vec_ll = ve.log_likelihood
sec10_5_beta
