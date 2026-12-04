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
# # Chapter 2 — Linear models for financial time series
#
# Tsay, *An Introduction to Analysis of Financial Data with R* (2012),
# Chapter 2 (`ch2rscripts.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `cor(x, y, method=...)` | `sp.pwcorr(df, method=...)` | `correlate`, `spearman`, `ktau` |
# | `acf`, `pacf` | `sp.corrgram` | `corrgram` |
# | `Box.test(x, lag, type="Ljung")` | `sp.ljungbox` | `wntestq` |
# | `arima(x, order=c(p,d,q))` | `sp.arima(x, order=(p, d, q))` | `arima x, arima(p,d,q)` |
# | `arima(..., seasonal=list(order=c(P,D,Q), period=s))` | `seasonal_order=(P, D, Q, s)` | `sarima(P,D,Q,s)` |
# | `arima(..., xreg=z)` | `exog=z` | `arima x z, ...` |
# | `predict(m, h)` | `.forecast(h)` | `predict ..., y dynamic()` and `mse` |
# | `adfTest(x, lags, type)` (fUnitRoots) | `sp.unitroot(test="adf", lags=, trend=)` | `dfuller x, lags() [trend]` |
# | `lm(y ~ x)` | `sp.regress` | `regress` |
#
# Every ARIMA model is fitted by exact maximum likelihood (R's default
# `CSS-ML` ends with it); Stata's `arima` runs Newton–Raphson with tight
# tolerances so that both stop at the maximum. Standard errors are the
# inverse of the observed information (the Hessian), what R's `arima`
# reports: `sp.arima(vce="oim")` (its default is OPG) and Stata's
# `arima, vce(oim)`.
#
# **Subset ARMA models.** `sp.arima` takes the orders as integers: it cannot
# fit an AR(3) with the lag-2 coefficient fixed at zero or an MA(9) with
# lags 1, 3 and 9 only (R's `fixed=`; Stata `ar(1 3)`, `ma(1 3 9)`). Those
# three models are fitted with statsmodels' `SARIMAX` (on which `sp.arima`
# runs), the mean entered as a regressor, and checked against Stata the
# same way.
#
# **Not covered.** `eacf` (package TSA) and the long-memory estimates
# (`fdGPH`, `fracdiff`): neither StatsPAI nor Stata has them. Plots.
#
# Original code for this chapter: [`backtest.r`](original/backtest.r) and
# [`ch2rscripts.txt`](original/ch2rscripts.txt)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from statsmodels.tools.sm_exceptions import ConvergenceWarning
from statsmodels.tsa.statespace.sarimax import SARIMAX
from ts_data import read
from tsfit import Fit, scalars, arima_fit, sm_fit, fcast_fit, lb

PARITY_NOTES = {
    "sec2_6_dsp5_ar2": "StatsPAI difference: with the time trend 1..14661 as a regressor sp.arima stops before the "
                       "maximum (trend -7.166e-9 vs -7.204e-9); with the trend divided by 1000 it matches Stata",
    "sec2_6_vix": "estimates and standard errors match; sp.arima's n counts the 496 undifferenced observations, "
                  "Stata's e(N) the 495 that enter the likelihood",
    "sec2_8_ko": "estimates and standard errors match; sp.arima's n counts the 107 undifferenced observations, "
                 "Stata's e(N) the 102 left after the regular and the seasonal difference",
    "sec2_8_ko100": "estimates and standard errors match; sp.arima's n is 100, Stata's e(N) the 95 differenced "
                    "observations",
    "sec2_8_dec_sar": "estimates match; observed-information standard errors from two numerical Hessians "
                      "differ by about 1e-3 (relative)",
    "sec2_8_dec_sar_nomean": "estimates match; observed-information standard errors from two numerical Hessians "
                             "differ by about 1e-3 (relative)",
}


def corrgram_fit(x, lags, pac=False) -> Fit:
    """Sample ACF (``ac1``, ...) and, with ``pac``, PACF (``pac1``, ...)."""
    cg = sp.corrgram(pd.DataFrame({"x": np.asarray(x, float)}), "x", lags=lags)
    out = {f"ac{k}": v for k, v in zip(range(1, lags + 1), cg["AC"])}
    if pac:
        out.update({f"pac{k}": v for k, v in zip(range(1, lags + 1), cg["PAC"])})
    return scalars(**out)


def sarimax(y, order, exog=None, seasonal_order=(0, 0, 0, 0), mean=True):
    """Exact ML, observed-information (Hessian) standard errors, the mean as a regressor (statsmodels)."""
    y = np.asarray(y, float)
    X = np.ones((len(y), 1)) if mean else None
    names = ["const"] if mean else []
    if exog is not None:
        X = np.column_stack([exog] + ([X] if X is not None else []))
        names = ["x1"] + names
    m = SARIMAX(pd.Series(y), exog=None if X is None else pd.DataFrame(X, columns=names), order=order,
                seasonal_order=seasonal_order, trend="n")
    r = m.fit(disp=False, method="lbfgs", maxiter=2000, cov_type="none",
              optim_score="harvey", optim_complex_step=False)
    # L-BFGS stops early (1e-4 relative); BFGS from there reaches the maximum
    # cov_type="approx": the Hessian by complex-step differences (statsmodels' "oim" is Harvey's
    # approximation to it). BFGS reports that it cannot meet gtol=1e-12
    # exactly: the warning is silenced, the estimates are at the maximum.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        return m.fit(start_params=r.params, disp=False, method="bfgs", gtol=1e-12, maxiter=2000,
                     cov_type="approx")


# %% [markdown]
# ## 2.2 — Correlations of IBM and S&P returns (`m-ibmsp6709.txt`)
#
# ```r
# cor(sp5,ibm); cor(sp5,ibm,method='spearman'); cor(sp5,ibm,method='kendall')
# ```
#
# Kendall's tau with ties corrected (tau-b), as R and Stata's `ktau` report it.

# %%
ibmsp = read("m-ibmsp6709")
corr = {m: float(sp.pwcorr(ibmsp, ["ibm", "sp"], method=m, output="dataframe", stars=False).loc["ibm", "sp"])
        for m in ("pearson", "spearman", "kendall")}
sec2_2_corr = scalars(**corr)
print(corr)

# %% [markdown]
# ## 2.3 — Sample ACF and Ljung–Box statistics
#
# ```r
# d10=read.table("m-dec12910.txt",header=T)$dec10
# f1=acf(d10,lag=24); tt=f1$acf[13]*sqrt(516)
# Box.test(ibm,lag=12,type='Ljung'); Box.test(log(ibm+1),lag=12,type='Ljung')
# ```

# %%
d10 = read("m-dec12910").dec10.to_numpy()
sec2_3_acf = corrgram_fit(d10, 24)
sec2_3_tt = float(sec2_3_acf.params["ac12"] * np.sqrt(len(d10)))
sec2_3_lb_ibm = lb(ibmsp.ibm, 12)
sec2_3_lb_lnibm = lb(np.log(ibmsp.ibm + 1), 12)
print(sec2_3_tt, sec2_3_lb_ibm, sec2_3_lb_lnibm, sep="\n")

# %% [markdown]
# ## 2.4 — AR models
#
# ### Quarterly growth of US GNP (`q-gnp4710.txt`)
#
# ```r
# gnp=diff(log(da$VALUE)); acf(gnp,lag=12); pacf(gnp,lag=12)
# m1=arima(gnp,order=c(3,0,0)); p1=c(1,-m1$coef[1:3]); r1=polyroot(p1); Mod(r1)
# k=2*pi/acos(1.616116/1.832674)
# mm1=ar(gnp,method='mle'); mm1$aic
# ```
#
# The PACF is the coefficient of the last lag in the OLS regression on
# lags 1, ..., k (`sp.corrgram`'s default, as Stata's `corrgram`); R's
# `pacf` uses the Durbin–Levinson recursion on the sample ACF instead.

# %%
gnp = np.diff(np.log(read("q-gnp4710").VALUE.to_numpy()))
sec2_4_gnp_acf = corrgram_fit(gnp, 12, pac=True)
gnp_ar3 = sp.arima(gnp, order=(3, 0, 0), vce="oim")
sec2_4_gnp_ar3 = arima_fit(gnp_ar3)
print(gnp_ar3.summary())

# %%
phi = gnp_ar3.params[["ar.L1", "ar.L2", "ar.L3"]].to_numpy()
roots = np.roots(np.r_[-phi[::-1], 1.0])           # 1 - phi1 z - phi2 z^2 - phi3 z^3 = 0
cpx = roots[np.abs(roots.imag) > 1e-12]
real = roots[np.abs(roots.imag) <= 1e-12].real[0]
z = cpx[0]
sec2_4_gnp_roots = scalars(real=real, re_cpx=z.real, mod_cpx=abs(z),
                           period=2 * np.pi / np.arccos(z.real / abs(z)))
print(roots, sec2_4_gnp_roots, sep="\n")

# %% [markdown]
# Order selection by AIC over AR(0) to AR(12), each fitted by exact ML on the
# whole series (R's `ar(method="mle")` reports the AIC differences from the
# minimum; Stata: `arima gnp, ar(1/p)` and `estat ic`).

# %%
aic = {f"p{p}": (sp.arima(gnp, order=(p, 0, 0), vce="oim").aic) for p in range(0, 13)}
sec2_4_gnp_aic = scalars(**aic)
print(pd.Series(aic) - min(aic.values()))
print("chosen order:", min(aic, key=aic.get))

# %% [markdown]
# ### Monthly value-weighted index returns (`m-ibm3dx2608.txt`)
#
# ```r
# vw=read.table('m-ibm3dx2608.txt',header=T)[,3]
# m3=arima(vw,order=c(3,0,0)); Box.test(m3$residuals,lag=12,type='Ljung')
# pv=1-pchisq(16.35,9)
# m3=arima(vw,order=c(3,0,0),fixed=c(NA,0,NA,NA))
# ```
#
# The Ljung–Box p-value of residuals uses 12 − 3 degrees of freedom (12 − 2
# for the subset model), as the book does by hand.

# %%
m3d = read("m-ibm3dx2608")
vw = m3d.vwrtn.to_numpy()
vw_ar3 = sp.arima(vw, order=(3, 0, 0), vce="oim")
sec2_4_vw_ar3 = arima_fit(vw_ar3)
sec2_4_vw_ar3_phi0 = float((1 - vw_ar3.params[["ar.L1", "ar.L2", "ar.L3"]].sum()) * vw_ar3.params["const"])
sec2_4_vw_ar3_lb = lb(vw_ar3.residuals, 12, model_df=3)
print(vw_ar3.summary(), sec2_4_vw_ar3_phi0, sec2_4_vw_ar3_lb, sep="\n")

# %%
vw_ar13 = sarimax(vw, ([1, 3], 0, 0))
sec2_4_vw_ar13 = sm_fit(vw_ar13)
sec2_4_vw_ar13_lb = lb(vw_ar13.resid, 12, model_df=2)
print(sec2_4_vw_ar13.summary(), sec2_4_vw_ar13_lb, sep="\n")

# %% [markdown]
# ## 2.5 — MA models: monthly equal-weighted index returns
#
# ```r
# m1=arima(ew,order=c(0,0,9))
# m1=arima(ew,order=c(0,0,9),fixed=c(NA,0,NA,0,0,0,0,0,NA,NA))
# Box.test(m1$residuals,lag=12,type='Ljung'); pv=1-pchisq(17.6,9)
# m1=arima(ew[1:986],order=c(0,0,9),fixed=c(NA,0,NA,0,0,0,0,0,NA,NA)); predict(m1,10)
# ```

# %%
ew = m3d.ewrtn.to_numpy()
ew_ma9 = sp.arima(ew, order=(0, 0, 9), vce="oim")
sec2_5_ew_ma9 = arima_fit(ew_ma9)
ew_ma139 = sarimax(ew, (0, 0, [1, 3, 9]))
sec2_5_ew_ma139 = sm_fit(ew_ma139)
sec2_5_ew_ma139_lb = lb(ew_ma139.resid, 12, model_df=3)
print(sec2_5_ew_ma9.summary(), sec2_5_ew_ma139.summary(), sec2_5_ew_ma139_lb, sep="\n\n")

# %%
ew_986 = sarimax(ew[:986], (0, 0, [1, 3, 9]))
sec2_5_ew_986 = sm_fit(ew_986)
fc = ew_986.get_forecast(10, exog=np.ones((10, 1)))
names = [f"f{j}" for j in range(1, 11)]
sec2_5_ew_forecast = Fit(pd.Series(fc.predicted_mean.to_numpy(), index=names),
                         pd.Series(fc.se_mean.to_numpy(), index=names))
print(sec2_5_ew_forecast)

# %% [markdown]
# ## 2.6 — Unit-root tests
#
# ```r
# gdp=log(read.table("q-gdp4708.txt",header=T)[,4]); adfTest(gdp,lags=10,type=c("c"))
# sp5=log(read.table("d-sp55008.txt",header=T)[,7])
# adfTest(sp5,lags=2,type=("ct")); adfTest(sp5,lags=15,type=("ct"))
# m3=arima(diff(sp5),order=c(2,0,0),xreg=1:length(dsp5))
# ```
#
# `lags` is the number of lagged differences in the Dickey–Fuller
# regression, as in Stata's `dfuller, lags()`.

# %%
gdp = np.log(read("q-gdp4708").gdp.to_numpy())
adf_gdp = sp.unitroot(pd.Series(gdp), test="adf", trend="c", lags=10)
sec2_6_adf_gdp = float(adf_gdp.statistic)
sp5 = np.log(read("d-sp55008").close.to_numpy())
sec2_6_adf_sp5_l2 = float(sp.unitroot(pd.Series(sp5), test="adf", trend="ct", lags=2).statistic)
sec2_6_adf_sp5_l15 = float(sp.unitroot(pd.Series(sp5), test="adf", trend="ct", lags=15).statistic)
print(sec2_6_adf_gdp, sec2_6_adf_sp5_l2, sec2_6_adf_sp5_l15)

# %%
dsp5 = np.diff(sp5)
tdx = np.arange(1, len(dsp5) + 1, dtype=float)
dsp5_ar2 = sp.arima(dsp5, order=(2, 0, 0), exog=pd.DataFrame({"tdx": tdx}), vce="oim")
sec2_6_dsp5_ar2 = arima_fit(dsp5_ar2)
print(dsp5_ar2.summary())

# %% [markdown]
# ### Daily VIX index, 2008–2010 (`d-vix0810.txt`)
#
# ```r
# vix=log(da$Close); m1=arima(vix,order=c(0,1,1))
# Box.test(m1$residuals,lag=10,type='Ljung'); pp=1-pchisq(14.25,9)
# ```
#
# R's residuals of an integrated model start with the first observation
# (its residual is the observation itself, scaled by a diffuse prior); the
# Ljung–Box test here uses the residuals of the differenced series, as
# Stata's `predict, residuals` gives them.

# %%
vix = np.log(read("d-vix0810").Close.to_numpy())
vix_ima = sp.arima(vix, order=(0, 1, 1), vce="oim")
sec2_6_vix = arima_fit(vix_ima)
sec2_6_vix_lb = lb(np.asarray(vix_ima.residuals)[1:], 10, model_df=1)
print(vix_ima.summary(), sec2_6_vix_lb, sep="\n")

# %% [markdown]
# ## 2.8 — Seasonal models
#
# ### Quarterly earnings of Coca-Cola (`q-ko-earns8309.txt`)
#
# ```r
# koeps=log(da$value)
# m1=arima(koeps,order=c(0,1,1),seasonal=list(order=c(0,1,1),period=4))
# Box.test(m1$residuals,lag=12,type='Ljung')
# m1=arima(koeps[1:100],...); pm1=predict(m1,7)
# fore=exp(pred+se^2/2); v1=exp(2*pred+se^2)*(exp(se^2)-1)
# ```

# %%
koeps = np.log(read("q-ko-earns8309").value.to_numpy())
ko_air = sp.arima(koeps, order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
sec2_8_ko = arima_fit(ko_air)
sec2_8_ko_lb = lb(np.asarray(ko_air.residuals)[5:], 12, model_df=2)
print(ko_air.summary(), sec2_8_ko_lb, sep="\n")

# %%
ko100 = sp.arima(koeps[:100], order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
sec2_8_ko100 = arima_fit(ko100)
sec2_8_ko_forecast = fcast_fit(ko100.forecast(7))
pred, se = sec2_8_ko_forecast.params.to_numpy(), sec2_8_ko_forecast.std_errors.to_numpy()
fore = np.exp(pred + se ** 2 / 2)
s1 = np.sqrt(np.exp(2 * pred + se ** 2) * (np.exp(se ** 2) - 1))
sec2_8_ko_earnings = scalars(**{f"fore{j + 1}": v for j, v in enumerate(fore)},
                             **{f"sd{j + 1}": v for j, v in enumerate(s1)})
print(pd.DataFrame({"pred": pred, "se": se, "fore": fore, "sd": s1}))

# %% [markdown]
# ### January effect in the returns of the lowest decile (`m-deciles08.txt`)
#
# ```r
# d1=da[,2]; jan=rep(c(1,rep(0,11)),39); m1=lm(d1~jan)
# m2=arima(d1,order=c(1,0,0),seasonal=list(order=c(1,0,1),period=12))
# m2=arima(d1,...,include.mean=F)
# ```

# %%
dec = read("m-deciles08")
dec["jan"] = np.tile(np.r_[1.0, np.zeros(11)], 39)
sec2_8_jan = sp.regress("CAP1RET ~ jan", data=dec)
d1 = dec.CAP1RET.to_numpy()
sec2_8_dec_sar = arima_fit(sp.arima(d1, order=(1, 0, 0), seasonal_order=(1, 0, 1, 12), vce="oim"))
sec2_8_dec_sar_nomean = arima_fit(sp.arima(d1, order=(1, 0, 0), seasonal_order=(1, 0, 1, 12), trend="n", vce="oim"))
print(sec2_8_jan.summary(), sec2_8_dec_sar, sec2_8_dec_sar_nomean, sep="\n\n")

# %% [markdown]
# ## 2.9 — Regression with time-series errors: 1-year and 3-year Treasury rates
#
# ```r
# m1=lm(r3~r1); m2=lm(c3~-1+c1)
# m3=arima(c3,order=c(0,0,1),xreg=c1,include.mean=F)
# rsq=(sum(c3^2)-sum(m3$residuals^2))/sum(c3^2)
# ```

# %%
rates = pd.DataFrame({"r1": read("w-gs1yr").rate, "r3": read("w-gs3yr").rate})
sec2_9_levels = sp.regress("r3 ~ r1", data=rates)
chg = rates.diff().dropna().rename(columns={"r1": "c1", "r3": "c3"})
sec2_9_changes = sp.regress("c3 ~ c1 - 1", data=chg)
c3_ma1 = sp.arima(chg.c3.to_numpy(), order=(0, 0, 1), exog=chg[["c1"]].reset_index(drop=True), trend="n", vce="oim")
sec2_9_c3_ma1 = arima_fit(c3_ma1)
c3 = chg.c3.to_numpy()
sec2_9_rsq = float((np.sum(c3 ** 2) - np.sum(np.asarray(c3_ma1.residuals) ** 2)) / np.sum(c3 ** 2))
print(sec2_9_levels.summary(), sec2_9_changes.summary(), c3_ma1.summary(), sec2_9_rsq, sep="\n")

# %% [markdown]
# ## 2.11 — Model comparison by back-testing: growth of US real GDP (`q-gdpc96.txt`)
#
# ```r
# dgdp=diff(log(da$gdp)); m2=arima(dgdp,order=c(3,0,0))
# m3=arima(dgdp,order=c(3,0,0),season=list(order=c(1,0,1),period=4))
# source("backtest.R"); mm2=backtest(m2,dgdp,215,1); mm3=backtest(m3,dgdp,215,1)
# ```
#
# `backtest` re-estimates the model at each forecast origin n = 215, ...,
# T − 1 on the first n observations and forecasts observation n + 1; it
# reports the root mean squared and the mean absolute forecast error.

# %%
dgdp = np.diff(np.log(read("q-gdpc96").gdp.to_numpy()))
sec2_11_ar3 = arima_fit(sp.arima(dgdp, order=(3, 0, 0), vce="oim"))
sec2_11_sar = arima_fit(sp.arima(dgdp, order=(3, 0, 0), seasonal_order=(1, 0, 1, 4), vce="oim"))
print(sec2_11_ar3, sec2_11_sar, sep="\n\n")


def backtest(y, order, seasonal_order=None, orig=215):
    err = []
    for n in range(orig, len(y)):
        r = sp.arima(y[:n], order=order, seasonal_order=seasonal_order, vce="oim")
        err.append(y[n] - float(r.forecast(1)["forecast"].iloc[0]))
    err = np.asarray(err)
    return scalars(rmse=np.sqrt(np.mean(err ** 2)), mae=np.mean(np.abs(err)))


sec2_11_backtest_ar3 = backtest(dgdp, (3, 0, 0))
sec2_11_backtest_sar = backtest(dgdp, (3, 0, 0), (1, 0, 1, 4))
print(sec2_11_backtest_ar3, sec2_11_backtest_sar, sep="\n\n")
