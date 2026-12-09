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
# # Chapter 5 — ARIMA models
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `sarima(x, p, d, q)` | `arima x, arima(p,d,q)` | `sp.arima(x, order=(p, d, q))` |
# | `sarima(x, p,d,q, P,D,Q,S)` | `arima x, arima(p,d,q) sarima(P,D,Q,S)` | `sp.arima(x, order=..., seasonal_order=...)` |
# | `sarima(y, p,0,q, xreg=X)` | `arima y X, arima(p,0,q)` | `sp.arima(y, order=..., exog=X)` |
# | `sarima.for(x, h, ...)` | `predict, y dynamic()` and the $\psi$-weights | `.forecast(h)` |
# | `HoltWinters(x, beta=FALSE, gamma=FALSE)` | `tssmooth exponential, s0(x1)` | `sp.tssmooth(x, method="exponential", s0=x1)` |
# | `ARMAtoMA`, `ARMAacf(..., pacf=)` | `arima` with the coefficients fixed by `constraint`, then `irf` ([`stata/parmaw.ado`](stata/parmaw.ado), see Chapter 4) | `sp.arma_to_ma`, `sp.arma_acf` |
# | `acf2(x, H)` | `corrgram`, `pac x, yw` | `sp.corrgram(x, lags=H, pac="yw")` |
#
# `sarima` includes a constant (a drift after one difference) unless
# `no.constant=TRUE` or $d + D > 1$; so do the do-file and the script. The
# fits are exact maximum likelihood with OPG standard errors on both sides
# (see Chapter 4). `sarima`'s information criteria are R's AIC and BIC
# divided by the number of observations. After differencing, Stata's `e(N)`
# counts the differenced series and `sp.arima`'s `n` the undifferenced one,
# so the script subtracts the observations differencing removes. Forecast
# standard errors of a differenced model come from the $\psi$-weights of the
# fitted model in the do-file (Stata's `predict, mse` gives the MSE of the
# differenced series).
#
# **Not covered.** The STL "seasonal persistence" picture (Stata has no STL).
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 5](original/Rcode.md#L810-L1038)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm as normal

from tsda_data import series, sim_path
from tsdafit import Fit, acf_fit, arima_fit, scalars, vector

PARITY_NOTES = {
    "ex5_5": "Stata's search for alpha stops at .3317292; sp.tssmooth's .3317013 is the minimiser of the "
             "one-step sum of squares to 1e-8 (sum of squares 1.4e-7 lower), hence the 8e-5 difference",
}


def save(name, **cols):
    pd.DataFrame(cols).to_csv(sim_path(name), index=False, float_format="%.17g")


def fcast_fit(fc, h):
    idx = [f"h{j}" for j in range(1, h + 1)]
    se = (fc["upper"] - fc["forecast"]) / normal.ppf(0.975)
    return Fit(pd.Series(fc["forecast"].to_numpy(), index=idx), pd.Series(se.to_numpy(), index=idx))


def book_ic(r, n):
    """sarima's AIC, AICc and BIC: R's AIC and BIC divided by n."""
    k = len(r.params)          # the ARMA terms, the constant and sigma^2: R counts sigma^2 too
    ll = r.log_likelihood
    aic = (-2 * ll + 2 * k) / n
    kk = k - 1                 # sarima's AICc uses the coefficients without sigma^2
    return scalars(aic=aic, aicc=(n * aic + (2 * kk ** 2 + 2 * kk) / (n - kk - 1)) / n,
                   bic=(-2 * ll + np.log(n) * k) / n)


lv = np.log(series("varve").to_numpy())
dlv = np.diff(lv)

# %% [markdown]
# ## Example 5.2 — IMA(1,1) for the log varve series, two ways
#
# ```r
# sarima(diff(log(varve)), q=1, no.constant=TRUE)
# sarima(log(varve), d=1, q=1, no.constant=TRUE)
# ```

# %%
ex5_2_diff = arima_fit(sp.arima(dlv, order=(0, 0, 1), trend="n"))
ex5_2 = arima_fit(sp.arima(lv, order=(0, 1, 1), trend="n"), lost=1)
print(ex5_2.summary())

# %% [markdown]
# ## Example 5.3 — The ψ-weights of a random walk
#
# ```r
# ARMAtoMA(ar=1, ma=0, 20) # psi-weights for rw
# ```

# %%
ex5_3_psi = vector("psi", sp.arma_to_ma(ar=1, lag_max=20))
print(ex5_3_psi.params.to_numpy())

# %% [markdown]
# ## Example 5.4 — ψ-weights of an AR(2) with a unit root ("ain't no AR(2)")
#
# ```r
# round( ARMAtoMA(ar=c(1.9,-.9), ma=0, 60), 1 )
# ```

# %%
ex5_4_psi = vector("psi", sp.arma_to_ma(ar=[1.9, -.9], lag_max=60))
print(ex5_4_psi.params.round(1).to_numpy())

# %% [markdown]
# ## Example 5.4 — Forecasting an ARIMA(1,1,0)
#
# ```r
# set.seed(12345)
# x <- sarima.sim(ar=.9, d=1, n=150)
# y <- window(x, start=1, end=100)
# sarima.for(y, n.ahead=50, p=1, d=1)
# ```
# `sarima.for` fits a drift. The path is drawn in NumPy (burn-in 50).

# %%
rng = np.random.default_rng(12345)
e = rng.standard_normal(200)
u = np.zeros(200)
for t in range(1, 200):
    u[t] = .9 * u[t - 1] + e[t]
y54 = np.cumsum(u[50:])[:100]
save("ex5_4", y=y54)
fit54 = sp.arima(y54, order=(1, 1, 0), trend="c")
ex5_4 = arima_fit(fit54, lost=1)
ex5_4_fcast = fcast_fit(fit54.forecast(50), 50)
print(ex5_4.summary())

# %% [markdown]
# ## Example 5.5 — Exponentially weighted moving average
#
# ```r
# set.seed(666)
# x = sarima.sim(ma = -.8, d=1, n = 100)
# (x.ima = HoltWinters(x, beta=FALSE, gamma=FALSE))
# ```
# `HoltWinters` starts the level at $x_1$ and chooses $\alpha$ by the sum of
# squared one-step errors; `sp.tssmooth(method="exponential", s0=x1)` and
# Stata's `tssmooth exponential` with `s0(x1)` do the same. (`sp.ets("ANN")`
# would estimate the initial level with $\alpha$ by maximum likelihood, a
# different estimator.)

# %%
rng = np.random.default_rng(666)
e = rng.standard_normal(151)
x55 = np.cumsum(e[1:] - .8 * e[:-1])[50:]
save("ex5_5", x=x55)
ewma = sp.tssmooth(x55, method="exponential", s0=x55[0])
ex5_5 = scalars(a=ewma.params["alpha"])   # "alpha" is a name compare.py skips
print(ewma.summary())
print(ex5_5.params)

# %% [markdown]
# ## Example 5.6 — U.S. GNP: MA(2) and AR(1) for the growth rate
#
# ```r
# acf1(gnp, 48)
# acf2(diff(log(gnp)))
# sarima(diff(log(gnp)), q=2)
# sarima(diff(log(gnp)), p=1)
# ```

# %%
gnp = series("gnp").to_numpy()
dlg = np.diff(np.log(gnp))
ex5_6_acf = acf_fit(gnp, 48)
ex5_6_acf_growth = acf_fit(dlg, 25, pacf=True)   # acf2's default: ceiling(10 + sqrt(222))
fit_ma2 = sp.arima(dlg, order=(0, 0, 2))
fit_ar1 = sp.arima(dlg, order=(1, 0, 0))
ex5_6_ma2 = arima_fit(fit_ma2)
ex5_6_ar1 = arima_fit(fit_ar1)
print(ex5_6_ma2.summary(), ex5_6_ar1.summary(), sep="\n")

# %% [markdown]
# The ψ-weights of the AR(1) (the book rounds φ̂ to .35):
#
# ```r
# round( ARMAtoMA(ar=.35, ma=0, 10), 3)
# ```

# %%
ex5_6_psi = vector("psi", sp.arma_to_ma(ar=.35, lag_max=10))
print(ex5_6_psi.params.round(3).to_numpy())

# %% [markdown]
# ## Example 5.11 — ACF and PACF of a seasonal AR(1)
#
# ```r
# phi  = c(rep(0,11),.95)
# ACF  = ARMAacf(ar=phi, ma=0, 100)
# PACF = ARMAacf(ar=phi, ma=0, 100, pacf=TRUE)
# ```
# The PACF is .95 at lag 12 and zero elsewhere; beyond lag 23 the zeros come
# out as rounding noise (1e-15 in StatsPAI, 5e-14 in Stata), so lags 1–23
# are compared.

# %%
phi511 = [0] * 11 + [.95]
ex5_11_acf = vector("acf", sp.arma_acf(ar=phi511, lag_max=100).iloc[1:])
ex5_11_pacf = vector("pacf", sp.arma_acf(ar=phi511, lag_max=100, pacf=True).iloc[:23])
print(ex5_11_acf.params[ex5_11_acf.params != 0].round(3).to_dict())

# %% [markdown]
# ## Example 5.12 — ACF and PACF of a mixed seasonal model
#
# ```r
# phi = c(rep(0,11),.8)
# ACF = ARMAacf(ar=phi, ma=-.5, 50)[-1]
# PACF = ARMAacf(ar=phi, ma=-.5, 50, pacf=TRUE)
# ```
# The PACF halves at each lag and is below 4e-8 after lag 36; there the
# two Durbin–Levinson recursions differ by rounding (6e-16, absolute), which
# is a large relative difference, so lags 1–36 of the PACF are compared.

# %%
phi512 = [0] * 11 + [.8]
ex5_12_model_acf = vector("acf", sp.arma_acf(ar=phi512, ma=-.5, lag_max=50).iloc[1:])
pacf512 = sp.arma_acf(ar=phi512, ma=-.5, lag_max=50, pacf=True)
ex5_12_model_pacf = vector("pacf", pacf512.iloc[:36])
print(ex5_12_model_acf.params.round(3).head(14).to_dict())

# %% [markdown]
# ## Example 5.7 — Overfitting: MA(3) and AR(2)
#
# ```r
# sarima(diff(log(gnp)), q=3, details=FALSE)
# sarima(diff(log(gnp)), p=2, details=FALSE)
# ```

# %%
ex5_7_ma3 = arima_fit(sp.arima(dlg, order=(0, 0, 3)))
ex5_7_ar2 = arima_fit(sp.arima(dlg, order=(2, 0, 0)))

# %% [markdown]
# ## Example 5.8 — Information criteria of the MA(2) and the AR(1)
#
# ```r
# ma2 = sarima(diff(log(gnp)), q=2, details=FALSE)
# ar1 = sarima(diff(log(gnp)), p=1, details=FALSE)
# rbind(ma2=ma2[[5]], ar1=ar1[[5]])
# ```

# %%
ex5_8_ma2 = book_ic(fit_ma2, len(dlg))
ex5_8_ar1 = book_ic(fit_ar1, len(dlg))
print(ex5_8_ma2.params, ex5_8_ar1.params, sep="\n")

# %% [markdown]
# ## Example 5.9 — ARIMA(0,1,1) and ARIMA(1,1,1) for log varve
#
# ```r
# sarima(log(varve), 0, 1, 1, no.constant=TRUE)
# sarima(log(varve), 1, 1, 1, no.constant=TRUE)
# ```

# %%
ex5_9_ima = arima_fit(sp.arima(lv, order=(0, 1, 1), trend="n"), lost=1)
ex5_9_arima = arima_fit(sp.arima(lv, order=(1, 1, 1), trend="n"), lost=1)
print(ex5_9_arima.summary())

# %% [markdown]
# ## Example 5.10 — A degree-10 polynomial for the U.S. population
#
# ```r
# t   = time(USpop20) - 1960
# reg = lm( USpop20~ poly(t, 10, raw=TRUE) )
# ```
# Thirteen census counts and eleven coefficients: the raw powers of
# $t - 1960$ (up to $60^{10}$) make the design matrix numerically singular,
# so the comparison is of the fitted values.

# %%
pop = series("USpop20")
dpop = pd.DataFrame({"pop": pop.to_numpy(), "t": pop.index.to_numpy() - 1960})
for k in range(1, 11):
    dpop[f"t{k}"] = dpop.t ** k
reg510 = sp.regress("pop ~ " + " + ".join(f"t{k}" for k in range(1, 11)), data=dpop)
ex5_10 = vector("fit", dpop["pop"].to_numpy() - np.asarray(reg510.residuals()))
print(ex5_10.params.round(2).to_string())

# %% [markdown]
# ## Example 5.12 — ACF and PACF of the differenced birth series
#
# ```r
# acf2(diff(birth))
# ```

# %%
ex5_12_acf = acf_fit(np.diff(series("birth").to_numpy()), 48, pacf=True)

# %% [markdown]
# ## Example 5.15 — Carbon dioxide: two seasonal ARIMA models and forecasts
#
# ```r
# acf2(diff(diff(cardox,12)))
# sarima(cardox, 0,1,1, 0,1,1,12)
# sarima(cardox, 1,1,1, 0,1,1,12)
# sarima.for(cardox, 60, 1,1,1, 0,1,1,12)
# ```
# With $d + D = 2$ there is no constant.

# %%
cardox = series("cardox").to_numpy()
dd = pd.Series(cardox).diff(12).diff().dropna().to_numpy()
ex5_15_acf = acf_fit(dd, 48, pacf=True)
ex5_15_ima = arima_fit(sp.arima(cardox, order=(0, 1, 1), seasonal_order=(0, 1, 1, 12)), lost=13)
fit515 = sp.arima(cardox, order=(1, 1, 1), seasonal_order=(0, 1, 1, 12))
ex5_15 = arima_fit(fit515, lost=13)
ex5_15_fcast = fcast_fit(fit515.forecast(60), 60)
print(ex5_15.summary())

# %% [markdown]
# ## Example 5.16 — Lynx regression with AR(2) errors
#
# ```r
# pp = ts.intersect(L=Lynx, L1=lag(Lynx,-1), H1=lag(Hare,-1), dframe=TRUE)
# ttable( fit <- lm(L~ L1 + L1:H1, data=pp, na.action=NULL) )
# acf2(resid(fit))
# sarima(pp$L, p=2, xreg=cbind(L1=pp$L1, LH1=pp$L1*pp$H1))
# ```

# %%
lynx = pd.DataFrame({"L": series("Lynx").to_numpy(), "H": series("Hare").to_numpy()})
lynx["L1"], lynx["H1"] = lynx.L.shift(1), lynx.H.shift(1)
lynx["LH1"] = lynx.L1 * lynx.H1
lynx = lynx.dropna().reset_index(drop=True)
ex5_16_ols = sp.regress("L ~ L1 + LH1", data=lynx)
ex5_16_acf = acf_fit(np.asarray(ex5_16_ols.residuals()), 20, pacf=True)
ex5_16 = arima_fit(sp.arima(lynx.L.to_numpy(), order=(2, 0, 0), exog=lynx[["L1", "LH1"]].to_numpy()),
                   exog=["x1", "x2"])
print(ex5_16.summary())
