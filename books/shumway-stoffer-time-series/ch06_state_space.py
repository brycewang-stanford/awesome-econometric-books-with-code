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
# # Chapter 6 — State space models
#
# Shumway and Stoffer (5th ed.), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `Ksmooth(y, A, mu0, Sigma0, Phi, sQ, sR)` | the recursions in Mata | `sp.kalman_filter(y, F=, G=, Q=, R=, x0=, P0=)` |
# | `optim` over `Kfilter(...)$like` | `sspace (x L.x, state noconstant) (y x, noconstant)` | `sp.statespace(y, build, start)` |
# | `sarima(y, p,0,0, xreg=X)` | `arima y X, ar(1/p)` | `sp.arima(y, order=(p, 0, 0), exog=X)` |
# | `msmFit(lm(y~1), k=2, p=2, sw=rep(TRUE,4))` (MSwM) | `mswitch dr y, switch(L.y L2.y) varswitch` | `sp.mswitch(y, model="dr", ar=2, switch_ar=True, switch_variance=True)` |
#
# The simulated data of Examples 6.5 and 6.6 are NumPy draws, written to
# the cache for the do-file.
#
# Left out: Examples 6.1–6.2 (pictures); 6.7–6.11, 6.14 and 6.15, whose
# models are estimated by `optim` or EM over `Kfilter` with fixed
# initial states, bounds or time-varying inputs that neither StatsPAI's
# `statespace` nor Stata's `sspace` reproduces line for line (Example 6.8,
# the EM fit of Example 6.6's model, gives the same maximum as 6.6); the
# hidden Markov models of 6.17–6.18 (`HmmFit`, Poisson and Gaussian
# mixtures without regression structure); the switching Kalman filter of
# 6.22; and the bootstrap and Bayesian (MCMC) examples from 6.24 on.
#
# Original code for this chapter:
# [`textRcode.md`, Chapter 6](original/textRcode.md#chapter-6)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ss_data import series, sim_path
from ssfit import Fit, arima_fit, join, scalars

# %% [markdown]
# ## Example 6.5 — Filtering and smoothing a random walk observed with noise
#
# ```r
# num = 50
# w = rnorm(num+1); v = rnorm(num)
# mu = cumsum(w)       # states mu[0], ..., mu[50]
# y = mu[-1] + v       # observations y[1], ..., y[50]
# ks = Ksmooth(y, A=1, mu0=0, Sigma0=1, Phi=1, sQ=1, sR=1)
# ```
# The filtered and smoothed states, with standard errors
# $\sqrt{P_t^t}$ and $\sqrt{P_t^n}$.

# %%
rng = np.random.default_rng(1)
w, v = rng.standard_normal(51), rng.standard_normal(50)
y65 = np.cumsum(w)[1:] + v
pd.DataFrame({"y": y65}).to_csv(sim_path("ex6_5"), index=False, float_format="%.17g")
ks = sp.kalman_filter(y65, F=1, G=1, Q=1, R=1, x0=0, P0=1)


def path(state, cov, prefix):
    names = [f"{prefix}{t}" for t in range(1, len(y65) + 1)]
    return Fit(pd.Series(np.ravel(state), index=names), pd.Series(np.sqrt(np.ravel(cov)), index=names))


ex6_5_pred = path(ks.predicted_state, ks.predicted_cov, "p")
ex6_5_filt = path(ks.filtered_state, ks.filtered_cov, "f")
ex6_5_smooth = path(ks.smoothed_state, ks.smoothed_cov, "s")
print(pd.DataFrame({"y": y65, "filter": ex6_5_filt.params.values, "smooth": ex6_5_smooth.params.values}).head())

# %% [markdown]
# ## Example 6.6 — Maximum likelihood for an AR(1) observed with noise
#
# ```r
# x = sarima.sim(n = num+1, ar = .8)
# y = ts( x[-1] + rnorm(num) )
# Linn = function(para){
#   phi = para[1]; sigw = para[2]; sigv = para[3]
#   Sigma0 = (sigw^2)/(1-phi^2)
#   kf = Kfilter(y, A=1, mu0=0, Sigma0, phi, sigw, sigv)
#   return(kf$like) }
# est = optim(init.par, Linn, gr=NULL, method="BFGS", hessian=TRUE)
# ```
# $x_t = \phi x_{t-1} + w_t$, $y_t = x_t + v_t$, with $x_0$ drawn from
# the stationary distribution. Stata's `sspace` starts from the same
# distribution and reports the variances $\sigma_w^2$ and $\sigma_v^2$, so
# the model is written in them here too (the book reports $\sigma_w$ and
# $\sigma_v$: take square roots).

# %%
rng = np.random.default_rng(90210)
x = np.empty(101)
x[0] = rng.standard_normal() / np.sqrt(1 - .8 ** 2)
for t in range(1, 101):
    x[t] = .8 * x[t - 1] + rng.standard_normal()
y66 = x[1:] + rng.standard_normal(100)
pd.DataFrame({"y": y66}).to_csv(sim_path("ex6_6"), index=False, float_format="%.17g")


def build(th):
    phi, q, r = th
    return {"F": [[phi]], "G": [[1.0]], "Q": [[q]], "R": [[r]], "x0": [0.0], "P0": [[q / (1 - phi ** 2)]]}


ss66 = sp.statespace(y66, build, start=[.5, 1.0, 1.0], param_names=["phi", "sigw2", "sigv2"])
ex6_6 = Fit(ss66.params, ss66.se, nobs=100)
print(ex6_6.summary())

# %% [markdown]
# ## Example 6.13 — Mortality, temperature and pollution: regressions with autocorrelated errors
#
# ```r
# fit1 = sarima(cmort, 2,0,0, xreg=time(cmort))
# dcmort = detrend(cmort)
# ded = ts.intersect(dM=dcmort, dM1=lag(dcmort,-1), dM2=lag(dcmort,-2),
#                    T1=lag(tempr,-1), P=part, P4=lag(part,-4), dframe=TRUE)
# sarima(ded$dM, xreg=ded[,2:6])
# ded = ts.intersect(M=cmort, M1=lag(cmort,-1), M2=lag(cmort,-2), T1=lag(tempr,-1),
#                    P=part, P4=lag(part,-4), trend=time(cmort), dframe=TRUE)
# sarima(ded$M, xreg=ded[,2:7])
# ```
# The last two are regressions with white-noise errors fitted by maximum
# likelihood: least squares coefficients, $\hat\sigma^2 = RSS/n$. The
# state space fit by `optim` with bounds in between is left out.

# %%
cm = series("cmort")
mort = pd.DataFrame({"M": cm.to_numpy(), "time": cm.index.to_numpy(),
                     "tempr": series("tempr").to_numpy(), "part": series("part").to_numpy()})
ex6_13_prelim = arima_fit(sp.arima(mort.M.to_numpy(), order=(2, 0, 0), exog=mort[["time"]].to_numpy()), exog=["x1"])
trend_fit = sp.regress("M ~ time", data=mort)
mort["dM"] = np.asarray(trend_fit.residuals())
for k in (1, 2):
    mort[f"dM{k}"], mort[f"M{k}"] = mort.dM.shift(k), mort.M.shift(k)
mort["T1"], mort["P"], mort["P4"] = mort.tempr.shift(1), mort.part, mort.part.shift(4)
ded = mort.dropna().reset_index(drop=True)
X1 = ["dM1", "dM2", "T1", "P", "P4"]
X2 = ["M1", "M2", "T1", "P", "P4", "time"]
ex6_13_detr = arima_fit(sp.arima(ded.dM.to_numpy(), order=(0, 0, 0), exog=ded[X1].to_numpy()),
                        exog=[f"x{j}" for j in range(1, 6)])
ex6_13 = arima_fit(sp.arima(ded.M.to_numpy(), order=(0, 0, 0), exog=ded[X2].to_numpy()),
                   exog=[f"x{j}" for j in range(1, 7)])
print(ex6_13_prelim.summary(), ex6_13_detr.summary(), ex6_13.summary(), sep="\n")

# %% [markdown]
# ## Example 6.19 — Markov switching AR(2) for influenza mortality
#
# ```r
# library(MSwM)
# dflu = diff(flu)
# mod = msmFit(lm(dflu~ 1), k=2, p=2, sw=rep(TRUE,4))
# summary(mod)
# ```
# Two regimes, each with its own intercept, AR(2) coefficients and
# variance; the lags are regressors (a dynamic regression), conditioning
# on the first two observations.

# %%
dflu = np.diff(series("flu").to_numpy())
ms = sp.mswitch(dflu, states=2, model="dr", ar=2, switch_ar=True, switch_variance=True, seed=1)
print(ms.summary())

# %% [markdown]
# `sp.mswitch` tries five starting values and keeps the highest of the two
# maxima they reach (log likelihood 225.19). Stata's `mswitch`, from its
# default start, stops at the lower one (160.90); the do-file starts it near
# the higher one. Below: per state the constant and AR coefficients, then
# the two standard deviations, $p_{11}$ and $p_{21}$, and the log
# likelihood.

# %%
pt = ms.params.set_index(["state", "term"])
tt = ms.transition_table.set_index(["from", "to"])
keys = [(f"state{k}", t) for k in (1, 2) for t in ("const", "ar.L1", "ar.L2")] + [("state1", "sigma"), ("state2", "sigma")]
names = [f"{t.replace('const', 'cons').replace('ar.L', 'ar')}_s{k[-1]}" for k, t in keys]
b = [pt.loc[k, "estimate"] for k in keys] + [tt.loc[("state1", "state1"), "estimate"], tt.loc[("state2", "state1"), "estimate"],
                                              ms.log_likelihood]
se = [pt.loc[k, "se"] for k in keys] + [tt.loc[("state1", "state1"), "se"], tt.loc[("state2", "state1"), "se"], 0.0]
names += ["p11", "p21", "ll"]
ex6_19 = Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(ms.n_obs))
print(ex6_19.summary())
