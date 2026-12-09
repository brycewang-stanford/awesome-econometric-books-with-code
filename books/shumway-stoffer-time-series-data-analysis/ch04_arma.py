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
# # Chapter 4 — ARMA models
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `sarima(x, p, d, q)` | `arima x, arima(p,d,q)` | `sp.arima(x, order=(p, d, q))` |
# | `sarima(..., no.constant=TRUE)` | `arima ..., noconstant` | `sp.arima(..., trend="n")` |
# | `sarima.for(x, h, p, d, q)` | `predict, y dynamic()`, `predict, mse` | `.forecast(h)` |
# | `ar.ols(x, 2, demean=FALSE, intercept=TRUE)` | `regress x L.x L2.x` | `sp.regress` |
# | `ar.yw(x, order=2)` | `corrgram` + Mata | `sp.ar_yw(x, order_max=2, aic=False)` |
# | `ARMAtoMA`, `ARMAtoAR` | `arima` with every ARMA coefficient fixed by `constraint`, then `irf` ([`stata/parmaw.ado`](stata/parmaw.ado)) | `sp.arma_to_ma`, `sp.arma_to_ar` |
# | `ARMAacf(..., pacf=)` | the same `irf` ψ-weights: ρ(h) = Σψⱼψⱼ₊ₕ / Σψⱼ², PACF by Durbin–Levinson in Mata | `sp.arma_acf(..., pacf=)` |
# | Gauss–Newton conditional least squares | `arima, condition` | `sp.arima(..., method="condition")` |
# | `acf2(x, H)` | `corrgram`, `pac x, yw` | `sp.corrgram(x, lags=H, pac="yw")` |
# | `polyroot(c(1, -.3, -.4))` | Mata `polyroots()` | `np.roots` |
#
# All ARIMA fits are exact maximum likelihood with OPG standard errors (the
# default of both `sp.arima` and Stata's `arima`); the do-file uses
# Newton–Raphson with tight tolerances because `arima`'s default stopping
# rule ends a little short of the maximum. `sarima` fits by conditional
# sum of squares followed by exact likelihood and reports Hessian standard
# errors, so the book's numbers agree with these to three or four digits.
# Simulated series are drawn in NumPy with the book's seed numbers (R's
# generator gives other numbers) and written to CSV for Stata, so
# StatsPAI and Stata fit the same data.
#
# Stata has no command for the $\psi$- and $\pi$-weights or the theoretical
# ACF of a given ARMA model. The do-file fits `arima` to a dummy series with
# every ARMA coefficient fixed by `constraint` (only σ is free) and reads the
# ψ-weights from `irf` (the simple impulse response); the π-weights are the
# ψ-weights of the inverted model, and the ACF and PACF follow from the
# ψ-weights ([`stata/parmaw.ado`](stata/parmaw.ado)).
#
# **Not covered.** Example 4.31's `auto.arima` (forecast package) runs
# as `sp.arima(auto=True)` but is not compared: Stata has no automatic
# order search.
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 4](original/Rcode.md#L576-L809)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm as normal

PARITY_NOTES = {
    "ex4_30": "StatsPAI 1.48.0: estimates agree to 3.5e-5 and the log likelihoods to 6e-9 (Stata restarted "
              "from StatsPAI's estimates; from its own start Stata stops at a lower maximum, ll -1411.30 vs "
              "-1404.45). The maximum has an MA root of modulus 1.00001, where the OPG matrix is nearly "
              "singular: the AR and constant standard errors are within 2.1% of Stata's, but StatsPAI gives 0.96, 0.52 "
              "and 1.44 for the MA terms (Stata .039, .039 and 0) and 0.72 for sigma (Stata 0.026); "
              "StatsPAI now warns that these standard errors are not a guide",
}

from tsda_data import series, sim_path
from tsdafit import Fit, acf_fit, arima_fit, scalars, vector, yule_walker


def save(name, **cols):
    pd.DataFrame(cols).to_csv(sim_path(name), index=False, float_format="%.17g")


def sim_arma(rng, n, ar=(), ma=(), burnin=50):
    """An ARMA path with N(0, 1) innovations after `burnin` draws (as astsa's sarima.sim)."""
    e = rng.standard_normal(n + burnin)
    x = np.zeros(n + burnin)
    for t in range(n + burnin):
        x[t] = e[t] + sum(a * x[t - 1 - j] for j, a in enumerate(ar) if t - 1 - j >= 0) \
            + sum(b * e[t - 1 - j] for j, b in enumerate(ma) if t - 1 - j >= 0)
    return x[burnin:]


def fcast_fit(fc, h):
    idx = [f"h{j}" for j in range(1, h + 1)]
    se = (fc["upper"] - fc["forecast"]) / normal.ppf(0.975)
    return Fit(pd.Series(fc["forecast"].to_numpy(), index=idx), pd.Series(se.to_numpy(), index=idx))


# %% [markdown]
# ## Example 4.3 — The ψ-weights of an AR(2)
#
# ```r
# psi = ts(c(1, ARMAtoMA(ar=c(1.5, -.75), ma=0, 50)), start=0, freq=12)
# ```

# %%
ex4_3_psi = vector("psi", sp.arma_to_ma(ar=[1.5, -.75], lag_max=50))
print(ex4_3_psi.params.head(12).round(4).to_dict())

# %% [markdown]
# ## Example 4.10 — Parameter redundancy
#
# ```r
# set.seed(8675309)
# x = rnorm(150, mean=5)
# sarima(x, p=1, q=1, details=FALSE)
# ```

# %%
rng = np.random.default_rng(8675309)
x410 = 5 + rng.standard_normal(150)
save("ex4_10", x=x410)
ex4_10 = arima_fit(sp.arima(x410, order=(1, 0, 1)))
print(ex4_10.summary())

# %% [markdown]
# ## Example 4.11 — Roots of the AR and MA polynomials
#
# ```r
# polyroot(c(1, -.3, -.4)); polyroot(c(1, .5))
# ```

# %%
ar_roots = np.sort(np.roots([-.4, -.3, 1]).real)
ex4_11 = scalars(ar_root1=ar_roots[0], ar_root2=ar_roots[1], ma_root=np.roots([.5, 1])[0].real)
print(ex4_11.params)

# %% [markdown]
# ## Example 4.12 — ψ- and π-weights of an ARMA(1,1), and of a random walk
#
# ```r
# round( ARMAtoMA(ar=.8, ma=-.5, 10), 2) # first 10 psi-weights
# round( ARMAtoAR(ar=.8, ma=-.5, 10), 2) # first 10 pi-weights
# ARMAtoMA(ar=1, ma=0, 20)
# ```

# %%
ex4_12_psi = vector("psi", sp.arma_to_ma(ar=.8, ma=-.5, lag_max=10))
ex4_12_pi = vector("pi", sp.arma_to_ar(ar=.8, ma=-.5, lag_max=10))
ex4_12_rw = vector("psi", sp.arma_to_ma(ar=1, lag_max=20))
print(ex4_12_psi.params.round(2).to_dict(), ex4_12_pi.params.round(2).to_dict(), sep="\n")

# %% [markdown]
# ## Example 4.19 — ACF and PACF of an AR(2)
#
# ```r
# ACF  = ARMAacf(ar=c(1.5,-.75), ma=0, 24)[-1]
# PACF = ARMAacf(ar=c(1.5,-.75), ma=0, 24, pacf=TRUE)
# ```
# The PACF of an AR(2) is zero beyond lag 2: StatsPAI returns about 1e-15
# there and Stata's Durbin–Levinson recursion 1e-14, so only lags 1 and 2
# are compared.

# %%
ex4_19_acf = vector("acf", sp.arma_acf(ar=[1.5, -.75], lag_max=24).iloc[1:])
pacf419 = sp.arma_acf(ar=[1.5, -.75], lag_max=24, pacf=True)
ex4_19_pacf = vector("pacf", pacf419.iloc[:2])
print(ex4_19_acf.params.round(3).to_dict(), pacf419.round(3).to_dict(), sep="\n")

# %% [markdown]
# ## Example 4.22 — Recruitment: ACF/PACF and AR(2) by least squares
#
# ```r
# acf2(rec, 48)
# (regr = ar.ols(rec, order=2, demean=FALSE, intercept=TRUE))
# ```

# %%
rec = series("rec")
ex4_22_acf = acf_fit(rec, 48, pacf=True)
drec = pd.DataFrame({"rec": rec.to_numpy()})
drec["L1"], drec["L2"] = drec.rec.shift(1), drec.rec.shift(2)
ex4_22 = sp.regress("rec ~ L1 + L2", data=drec.dropna())
print(ex4_22.summary())

# %% [markdown]
# ## Example 4.25 — Yule–Walker estimation for the Recruitment series
#
# ```r
# rec.yw = ar.yw(rec, order=2)
# rec.yw$x.mean; rec.yw$ar; sqrt(diag(rec.yw$asy.var.coef)); rec.yw$var.pred
# ```
# `sp.ar_yw(rec, order_max=2, aic=False)` (through `tsdafit.yule_walker`).

# %%
ex4_25, ex4_25_var = yule_walker(rec, 2)
print(ex4_25.summary(), ex4_25_var.params, sep="\n")

# %% [markdown]
# ## Example 4.26 — How often is the lag-one sample ACF of an MA(1) beyond .5?
#
# ```r
# set.seed(1)
# r = replicate(10^4, acf1(sarima.sim(ma=.9, n=100), max.lag=1, plot=FALSE))
# mean(abs(r) >= .5)
# ```
# The 10,000 series are drawn once in NumPy; StatsPAI's `corrgram` and the
# do-file compute the same 10,000 sample autocorrelations.

# %%
rng = np.random.default_rng(1)
E = rng.standard_normal((10_000, 101))
M = E[:, 1:] + .9 * E[:, :-1]
pd.DataFrame({"rep": np.repeat(np.arange(1, 10_001), 100), "x": M.ravel()}).to_csv(
    sim_path("ex4_26"), index=False, float_format="%.17g")
r1 = np.array([sp.corrgram(m, lags=1)["AC"].iloc[0] for m in M])
ex4_26 = scalars(first=r1[0], mean_r1=r1.mean(), p_exceed=np.mean(np.abs(r1) >= .5))
print(ex4_26.params)

# %% [markdown]
# ## Example 4.28 — Gauss–Newton for an MA(1) of the varve series
#
# ```r
# acf2(diff(log(varve)))
# x = diff(log(varve)); r = acf1(x, 1, plot=FALSE)
# para[1] = (1-sqrt(1-4*(r^2)))/(2*r)       # method of moments start
# for (j in 1:niter){ ... w[t] = x[t] - para[j]*w[t-1]; z[t] = w[t-1] - para[j]*z[t-1] ...
#                     para[j+1] = para[j] + Szw[j]/Sz[j] }
# ```
# The book's algorithm minimises the conditional sum of squares:
# `sp.arima(..., method="condition")` (Stata's `arima, condition`) finds the
# same minimiser. The book's Gauss–Newton steps are printed beside it.

# %%
lv = np.log(series("varve").to_numpy())
dlv = np.diff(lv)
ex4_28_acf = acf_fit(dlv, 36, pacf=True)
r = sp.corrgram(dlv, lags=1)["AC"].iloc[0]
th = (1 - np.sqrt(1 - 4 * r ** 2)) / (2 * r)
for _ in range(100):
    w, z = np.zeros_like(dlv), np.zeros_like(dlv)
    w[0] = dlv[0]
    for t in range(1, len(dlv)):
        w[t] = dlv[t] - th * w[t - 1]
        z[t] = w[t - 1] - th * z[t - 1]
    th = th + (z @ w) / (z @ z)
css428 = sp.arima(dlv, order=(0, 0, 1), trend="n", method="condition")
ex4_28_css = scalars(theta=css428.params["ma.L1"])  # x_t = w_t + theta w_(t-1), the sign of Stata and sp.arima
print(f"sp.arima(method='condition'): theta = {css428.params['ma.L1']:.6f}; book's Gauss-Newton: {th:.6f}")

# %% [markdown]
# ## Example 4.29 — MA(1) for the differenced log varve, by maximum likelihood
#
# ```r
# sarima(diff(log(varve)), q=1, no.constant=TRUE)
# ```

# %%
ex4_29 = arima_fit(sp.arima(dlv, order=(0, 0, 1), trend="n"))
print(ex4_29.summary())

# %% [markdown]
# ## Example 4.30 — Overfitting white noise
#
# ```r
# set.seed(666)
# sarima(rnorm(1000), p=3, q=3)
# ```
# The likelihood of an ARMA(3,3) fitted to white noise is nearly flat, and
# the AR and MA roots almost cancel. Here the maximum lies on the edge of
# the invertible region: one MA root has modulus 1.0000 (StatsPAI warns).
# Stata's `arima` from its own start stops, "not concave", at a lower local
# maximum (log likelihood −1411.30 against −1404.45); restarted from
# StatsPAI's estimates it stays there, and the estimates agree. The
# standard errors do not: on the boundary the OPG matrix is near singular,
# Stata reports 0 for the third MA term and StatsPAI standard errors of
# 0.4–1.4 for every MA term and 0.72 for $\sigma$ (Stata 0.026).

# %%
rng = np.random.default_rng(666)
x430 = rng.standard_normal(1000)
save("ex4_30", x=x430)
fit430 = sp.arima(x430, order=(3, 0, 3))
ex4_30 = arima_fit(fit430)
ex4_30_ll = scalars(ll=fit430.log_likelihood)
# StatsPAI's estimates, for the do-file to restart Stata's arima from them
# (from its default start Stata stops at a lower local maximum, see below)
p430 = fit430.params
pd.DataFrame([[p430["const"], *p430[["ar.L1", "ar.L2", "ar.L3", "ma.L1", "ma.L2", "ma.L3"]],
               np.sqrt(p430["sigma2"])]]).to_csv(sim_path("ex4_30_start"), index=False, header=False,
                                                 float_format="%.17g")
print(ex4_30.summary())

# %% [markdown]
# ## Example 4.31 — Automatic order selection (not compared)
#
# ```r
# auto.arima(x); auto.arima(x, stepwise=FALSE); ar(x)
# ```

# %%
auto431 = sp.arima(x430, auto=True)
print(auto431.params.index.tolist())

# %% [markdown]
# ## Example 4.33 — Fitting and overfitting an AR(1)
#
# ```r
# set.seed(1)
# x = sarima.sim(ar=.9, n=100)
# sarima(x,1,0,0, no.constant=TRUE); sarima(x,2,0,0, no.constant=TRUE)
# ```

# %%
x433 = sim_arma(np.random.default_rng(1), 100, ar=(.9,))
save("ex4_33", x=x433)
ex4_33_ar1 = arima_fit(sp.arima(x433, order=(1, 0, 0), trend="n"))
ex4_33_ar2 = arima_fit(sp.arima(x433, order=(2, 0, 0), trend="n"))
print(ex4_33_ar1.summary(), ex4_33_ar2.summary(), sep="\n")

# %% [markdown]
# ## Example 4.34 — AR(2) for Recruitment and 24 forecasts
#
# ```r
# fish = sarima(rec, p=2)
# sarima.for(rec, n.ahead=24, p=2)
# ```

# %%
fit434 = sp.arima(rec.to_numpy(), order=(2, 0, 0))
ex4_34 = arima_fit(fit434)
ex4_34_fcast = fcast_fit(fit434.forecast(24), 24)
print(ex4_34.summary())

# %% [markdown]
# ## Example 4.42 — The period of a complex root
#
# ```r
# z = c(1,-1.5,.75); (z1 = polyroot(z)[1]); arg = Arg(z1)/(2*pi); 1/arg
# ```

# %%
z1 = np.roots([.75, -1.5, 1])
z1 = z1[z1.imag > 0][0]
arg = np.angle(z1) / (2 * np.pi)
ex4_42 = scalars(re=z1.real, im=z1.imag, arg=arg, period=1 / arg)
print(ex4_42.params)
