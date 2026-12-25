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
# # Chapter 2 — Univariate parametric nonlinear models
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 2
# (`rcommands_ch2.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `arima(x, order=c(p,0,q))` | `sp.arima(x, order=(p,0,q), vce="oim")` | `arima x, ar(1/p) ma(1/q) vce(oim)` |
# | `arima(x, order=c(12,0,0), fixed=c1)` (subset AR) | `sp.arima(x, order=([1, 2, 6, 11, 12], 0, 0), trend="n", vce="oim")` | `arima x, ar(1 2 6 11 12) noconstant vce(oim)` |
# | `Keenan.test(x, m)` (TSA) | `sp.keenan_test(x, order=m, constant=False)` | `regress`, `test` (see Chapter 1) |
# | `tar(x, p1, p2, d)` (TSA) | `sp.threshold("y ~ L1 + ...", threshold="Ld", vce="ols")` | `threshold x, threshvar(Ld.x) regionvars(L(1/p).x)` |
# | `msmFit(lm, k, p, sw)` (MSwM) | `sp.mswitch(y, switch=..., model="dr", ar=p, switch_ar=True, switch_variance=True)` | `mswitch dr y, switch(z L(1/p).y) varswitch` |
# | `lstar(x, m=8, thDelay=4)` (tsDyn) | `sp.nls` with the logistic transition | `nl` |
# | `lm(y ~ -1 + Z)` | `sp.regress` | `regress` |
# | `tvAR(x, lags=NULL)` (NTS, local level by `dlm`) | `sp.statespace` | `sspace` |
#
# **How the numbers compare with the book's.**
#
# - The ARIMA fits are exact Gaussian maximum likelihood on both sides, as R's
#   `arima`; StatsPAI and Stata reproduce the book's AR(12) and ARMA(3,2) of
#   the copper prices and the seasonal ARIMA of industrial production.
# - TSA's `tar` chooses each regime's AR order by minimum AIC and searches
#   the threshold over its own grid; `sp.threshold` and Stata's
#   `threshold` fit the same regressors in both regimes and search all
#   observed values of the threshold variable between the 10% trimming
#   points (by least squares). They are compared with each other, at fixed
#   orders, not with the book's TAR models. Standard errors: OLS within the
#   regimes given the threshold (`vce="ols"`, Stata's default).
# - MSwM's `msmFit(..., p=)` adds lagged y as switching regressors: Stata's
#   dynamic regression `mswitch dr` with the lags in `switch()`. The
#   simulated data are a NumPy draw of the book's design (R's draws cannot be
#   reproduced), so the estimates differ from the book's, not between
#   StatsPAI and Stata.
# - The LSTAR model of tsDyn is y = (c_L + φ_L'x) + (c_H + φ_H'x) G(z), with
#   G(z) = 1/(1 + exp(−γ (z − c))) and z = y lagged 5 periods (tsDyn's
#   `thDelay=4` counts from the first lag). With the book's estimates as
#   starting values `sp.nls` reaches the book's sum of squares (147.069).
#
# **Not covered.** `auto.arima`'s order search: `sp.arima(auto=True)`
# follows `forecast::auto.arima`, but Stata has no automatic order search
# (only its chosen ARMA(3,2) is compared). NTS's `thr.test`. The
# Markov-switching AR(3) refitted on the lagged regressors (`m2` after the
# linear AR(3)): in Stata's and StatsPAI's form it is the same model as the
# MSwM `p=3` fit above. `cvlm` cross-validation (random subsamples). NTS's
# `tvAR` with time-varying AR coefficients and `rcAR` (random-coefficient
# AR): no StatsPAI function, and Stata's `sspace` cannot let regressors
# multiply the states. Plots and loess.
#
# Original code for this chapter:
# [`rcommands_ch2.txt`](original/rcommands_ch2.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read, scan, simulate_ms
from ntsfit import Fit, arima_fit, lagmat, lb, ms_fit, scalars, thr_fit

PARITY_NOTES = {
    "ex2_8_ms_gdp3": "Stata starts from StatsPAI's estimates here, so the row checks that the point is a maximum of "
                     "Stata's likelihood too, with the same standard errors, not that Stata finds it. With a variance "
                     "for each state the likelihood has many local maxima and is unbounded: other Stata starts end "
                     "lower (933 to 943) or higher (from 949, with one state fitted to a few quarters). "
                     "Two transition probabilities are on the boundary (about 1e-7). Stata runs only with "
                     "their parameters held at StatsPAI's values (constraints) and then reports no standard "
                     "errors for the transition probabilities, so those are not compared; every other "
                     "estimate and its standard error is. p11 and p32 are zero at the optimum and the "
                     "likelihood is flat there: their values (1e-7 on one machine, 3e-8 on another) are "
                     "rounding noise, so they are compared as absolute differences of probabilities "
                     "(`PARITY_ZERO`).",
}
# The two transition probabilities on the boundary: compared on the probability scale.
PARITY_ZERO = {"ex2_8_ms_gdp3": {"p11": 1, "p32": 1}}

# %% [markdown]
# ## 2.2 AR(12) and ARMA(3,2) for the annual copper prices, 1800–1996
#
# ```r
# m1 <- arima(copper, order=c(12,0,0))
# m2 <- arima(copper, order=c(3,0,2), include.mean=F)
# Box.test(m2$residuals, lag=10, type='Ljung')   # p-value with 10 - 5 df
# ```

# %%
copper = scan("copper1800t1996")
m1 = sp.arima(copper, order=(12, 0, 0), vce="oim")
ex2_1_copper_ar12 = arima_fit(m1)
print(ex2_1_copper_ar12)

m2 = sp.arima(copper, order=(3, 0, 2), trend="n", vce="oim")
ex2_3_copper_arma32 = arima_fit(m2)
print(ex2_3_copper_arma32)
ex2_3_copper_lb = lb(np.asarray(m2.residuals), [10], model_df=5)
print(ex2_3_copper_lb)

# %% [markdown]
# ## 2.2 The AR(12) with coefficients fixed at zero: lags 1, 2, 6, 11 and 12
#
# ```r
# c1 <- c(NA,NA,0,0,0,NA,0,0,0,0,NA,NA,0)    # the intercept is fixed at 0 too
# m1a <- arima(copper, order=c(12,0,0), fixed=c1)
# ```

# %%
m1a = sp.arima(copper, order=([1, 2, 6, 11, 12], 0, 0), trend="n", vce="oim")
ex2_1_copper_subset = arima_fit(m1a)
ex2_1_copper_subset_ll = float(m1a.log_likelihood)
print(ex2_1_copper_subset, ex2_1_copper_subset_ll, sep="\n")

# %% [markdown]
# ## 2.2 Threshold AR(2) for the copper prices, threshold variable x(t-1)
#
# ```r
# m4 <- tar(copper, 2, 2, 1)      # TSA
# ```

# %%
cu = lagmat(copper, [1, 2])
tar_cu = sp.threshold("y ~ L1 + L2", data=cu, threshold="L1", vce="ols")
ex2_4_copper_tar = thr_fit(tar_cu, ["L1", "L2"])
ex2_4_copper_thd = scalars(thd=tar_cu.model_info["threshold"], ssr=tar_cu.diagnostics["Residual SS"])
print(ex2_4_copper_tar, ex2_4_copper_thd, sep="\n")

# %% [markdown]
# ## 2.2 London precipitation: Keenan's test and a TAR(4) with delay 4
#
# ```r
# Keenan.test(pr, 4)
# m5 <- tar(pr, 4, 4, d=4)
# ```

# %%
precip = scan("m-precipitationLondon")
kp = sp.keenan_test(precip, order=4, constant=False)     # TSA's form: AR without a constant
ex2_5_precip_keenan = scalars(F=kp.statistic, p=kp.pvalue, N=kp.n_obs)
print(ex2_5_precip_keenan)

pr = lagmat(precip, [1, 2, 3, 4])
tar_pr = sp.threshold("y ~ L1 + L2 + L3 + L4", data=pr, threshold="L4", vce="ols")
ex2_6_precip_tar = thr_fit(tar_pr, ["L1", "L2", "L3", "L4"])
ex2_6_precip_thd = scalars(thd=tar_pr.model_info["threshold"], ssr=tar_pr.diagnostics["Residual SS"])
print(ex2_6_precip_tar, ex2_6_precip_thd, sep="\n")

# %% [markdown]
# ## 2.3 Markov switching: simulated two-regime model
#
# ```r
# m1 <- lm(xt ~ -1 + cnst + zt, data=X)
# m2 <- msmFit(m1, k=2, p=1, sw=c(T,T,T,T))
# ```
# Per state: the coefficient of z_t, of x(t-1) and the constant.

# %%
sim = simulate_ms()
ms_sim = sp.mswitch(sim.xt.to_numpy(), switch=sim[["zt"]].to_numpy(), model="dr", ar=1,
                    switch_ar=True, switch_variance=True, seed=1)
ex2_7_ms_sim = ms_fit(ms_sim, ["z1", "ar.L1", "const"])
print(ex2_7_ms_sim)

# %% [markdown]
# ## 2.3 Markov switching: three regimes for U.S. GDP growth
#
# ```r
# gdp <- diff(log(da[,4]))
# m2 <- msmFit(lm(gdp ~ -1 + cnst), k=3, p=3, sw=c(T,T,T,T,T))
# ```
# Three states, each with its constant, AR(3) coefficients and standard
# deviation; 270 observations after conditioning on the first three. The
# likelihood has several local maxima: `sp.mswitch` tries 20 starting values
# and keeps the best; the do-file starts Stata from its estimates.

# %%
gdp = np.diff(np.log(read("GDPC1").rgdp.to_numpy()))
ms_gdp = sp.mswitch(gdp, states=3, model="dr", ar=3, switch_ar=True, switch_variance=True,
                    starts=20, seed=7)
ex2_8_ms_gdp3 = ms_fit(ms_gdp, ["ar.L1", "ar.L2", "ar.L3", "const"], transition_se=False)
print(ex2_8_ms_gdp3)

# %% [markdown]
# ## 2.4 Seasonal ARIMA for the monthly changes in industrial production
#
# ```r
# m4 <- arima(dip, order=c(4,0,2), seasonal=list(order=c(1,0,1), period=12))
# ```

# %%
dip = np.diff(read("INDPRO").VALUE.to_numpy(float))
m4 = sp.arima(dip, order=(4, 0, 2), seasonal_order=(1, 0, 1, 12), vce="oim")
ex2_10_indpro_sarima = arima_fit(m4)
print(ex2_10_indpro_sarima)

# %% [markdown]
# ## 2.4 LSTAR(8) for the adjusted industrial production changes
#
# ```r
# n5 <- lstar(adip, m=8, mL=8, mH=8, thDelay=4)    # tsDyn
# ```
# Nonlinear least squares from the book's estimates.

# %%
adip = scan("m-adip")
ad = lagmat(adip, range(1, 9))
lo = "{cL} + " + " + ".join(f"{{l{k}}}*L{k}" for k in range(1, 9))
hi = "{cH} + " + " + ".join(f"{{h{k}}}*L{k}" for k in range(1, 9))
book_L = [0.3115624, 0.6870931, -0.4545742, 0.2301197, 0.2654436, 0.2460963, -0.2653893, -0.2528939, 0.0281774]
book_H = [-0.3474566, -0.6539442, 0.7211033, -0.0691959, -0.2485699, -0.1878756, 0.3911484, 0.2913649, 0.0579544]
start = {"cL": book_L[0], "cH": book_H[0], "g": 2.7217, "th": -0.48605,
         **{f"l{k}": book_L[k] for k in range(1, 9)}, **{f"h{k}": book_H[k] for k in range(1, 9)}}
lstar = sp.nls(f"y ~ {lo} + ({hi})/(1 + exp(-{{g}}*(L5 - {{th}})))", ad, start=start)
ex2_11_lstar = lstar
print(lstar.summary())
print("SSE", float(np.sum(np.asarray(lstar.residuals()) ** 2)))

# %% [markdown]
# ## 2.4 Linear models with interactions of lags (adjusted IP changes)
#
# ```r
# Z <- model.matrix(y ~ lag1*(lag2+lag3+lag4+lag6+lag7+lag8), data=...)
# m1 <- lm(y ~ -1 + Z); Box.test(m1$residuals, lag=24, type="Ljung")
# Z <- model.matrix(y ~ lag6+lag8+lag4*(lag1+lag2+lag3+lag7), data=...)
# m2 <- lm(y ~ -1 + Z)
# ```
# The book rebuilds the adjusted series from `INDPRO.txt`; the posted
# `m-adip.txt` is that series.

# %%
for j in (2, 3, 4, 6, 7, 8):
    ad[f"L1x{j}"] = ad["L1"] * ad[f"L{j}"]
for j in (1, 2, 3, 7):
    ad[f"L4x{j}"] = ad["L4"] * ad[f"L{j}"]
f1 = "y ~ L1 + L2 + L3 + L4 + L6 + L7 + L8 + " + " + ".join(f"L1x{j}" for j in (2, 3, 4, 6, 7, 8))
ex2_12_lm1 = sp.regress(f1, data=ad)
ex2_12_lm1_lb = lb(np.asarray(ex2_12_lm1.residuals()), [24])
f2 = "y ~ L6 + L8 + L4 + L1 + L2 + L3 + L7 + " + " + ".join(f"L4x{j}" for j in (1, 2, 3, 7))
ex2_12_lm2 = sp.regress(f2, data=ad)
ex2_12_lm2_lb = lb(np.asarray(ex2_12_lm2.residuals()), [24])
print(ex2_12_lm1.summary(), ex2_12_lm1_lb, ex2_12_lm2_lb, sep="\n")

# %% [markdown]
# ## 2.5 Local-level model for the log realized volatility of Alcoa
#
# ```r
# xt <- log(da[,2]); m1 <- tvAR(xt, lags=NULL)    # NTS, by dlm
# sqrt(exp(m1$par))      # 0.480 (observation sd), 0.0736 (level sd)
# ```
# x_t = μ_t + e_t, μ_t = μ_{t−1} + η_t, estimated by maximum likelihood
# with a diffuse initial level. Reported: the two standard deviations and
# the exact diffuse log likelihood (`init="exact"`; Stata's
# `method(dejong)`). `dlm` instead starts the level with variance 1e7, whose
# likelihood carries an extra -0.5 ln(1e7) = -8.06 from the first
# observation; the estimates are the same.

# %%
rv = np.log(read("aa-3rv").V2.to_numpy())


def build(th):
    return {"F": [[1.0]], "G": [[1.0]], "Q": [[th[1] ** 2]], "R": [[th[0] ** 2]]}


ll_rv = sp.statespace(rv, build, start=[0.5, 0.1], param_names=["sd_obs", "sd_level"], init="exact")
ex2_13_rv_level = Fit(pd.Series(np.abs(ll_rv.params.to_numpy(float)), index=["sd_obs", "sd_level"]),
                      pd.Series(ll_rv.se.to_numpy(float), index=["sd_obs", "sd_level"]),
                      nobs=len(rv))
ex2_13_rv_ll = float(ll_rv.log_likelihood)
print(ex2_13_rv_level, ex2_13_rv_ll)
