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
# # Chapter 2 — Linear time series analysis and its applications
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 2,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `acf`, `pacf` | `sp.corrgram` | `corrgram` |
# | `Box.test(x, lag, type="Ljung")` | `sp.ljungbox` | `wntestq` |
# | `arima(x, order=c(p,d,q))` | `sp.arima(x, order=(p, d, q), vce="oim")` | `arima x, arima(p,d,q)` |
# | `arima(..., seasonal=list(order=c(P,D,Q), period=s))` | `sp.arima(..., seasonal_order=(P, D, Q, s))` | `arima ..., sarima(P,D,Q,s)` |
# | `arima(y, order=c(0,0,1), xreg=x)` | `sp.arima(y, order=(0, 0, 1), exog=x)` | `arima y x, ma(1)` |
# | `adfTest(x, lags, type)` (fUnitRoots) | `sp.unitroot(test="adf", lags=, trend=)` | `dfuller x, lags() [trend]` |
# | `lm` | `sp.regress` | `regress` |
#
# **How these numbers compare with the book's.** R's `arima` maximises the
# exact Gaussian likelihood, as `sp.arima` and Stata's `arima` do, and reports
# the inverse of the observed information as standard errors:
# `sp.arima(vce="oim")` (its default is OPG) and Stata's `arima, vce(oim)`.
# R reports the mean of a stationary model ("intercept"); Stata and
# `sp.arima` report the same mean as `_cons`.
#
# **Not covered.** The subset models of the book (the AR(3) of the
# value-weighted index with the lag-2 coefficient fixed at zero, the MA model
# of the equal-weighted index with lags 1, 3 and 9 only): `sp.arima` takes
# the orders as integers and cannot fix coefficients. Long-memory models
# (`fdGPH`, ARFIMA), which StatsPAI does not fit. Plots.
#
# Chapter 2 has no code on the book's page; the data are listed there
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import Fit, arima_fit, lb, scalars

PARITY_NOTES = {
    "sec2_8_jnj": "estimates and standard errors match; sp.arima's n counts the 84 undifferenced observations, "
                  "Stata's e(N) the 79 left after the regular and the seasonal difference",
    "sec2_8_dec_sar": "estimates match to 4e-6; observed-information standard errors from two numerical Hessians "
                      "differ by about 1e-3 (relative)",
    "sec2_8_dec_sar_nomean": "estimates match to 1e-6; observed-information standard errors from two numerical "
                             "Hessians differ by about 1e-3 (relative)",
}


def corrgram_fit(x, lags, pac=False) -> Fit:
    """Sample ACF (``ac1``, ...) and, with ``pac``, PACF (``pac1``, ...)."""
    cg = sp.corrgram(pd.DataFrame({"x": np.asarray(x, float)}), "x", lags=lags)
    out = {f"ac{k}": v for k, v in zip(range(1, lags + 1), cg["AC"])}
    if pac:
        out.update({f"pac{k}": v for k, v in zip(range(1, lags + 1), cg["PAC"])})
    return scalars(**out)


# %% [markdown]
# ## 2.2 — Ljung–Box tests of the monthly IBM and value-weighted returns
#
# Monthly simple and log returns of IBM and of the CRSP value-weighted index,
# January 1926 to December 2008 (`m-ibm3dx2608.txt`): Q(5) and Q(10).

# %%
m = read("m-ibm3dx2608")
sec2_2_lb_ibm = lb(m.ibmrtn, [5, 10])
sec2_2_lb_lnibm = lb(np.log1p(m.ibmrtn), [5, 10])
sec2_2_lb_vw = lb(m.vwrtn, [5, 10])
sec2_2_lb_lnvw = lb(np.log1p(m.vwrtn), [5, 10])
print(sec2_2_lb_ibm, sec2_2_lb_vw, sep="\n\n")

# %% [markdown]
# ## 2.4 — AR(3) model of the quarterly growth of US real GNP (Example 2.1)
#
# Quarterly growth rates of US real GNP, 1947.II to 1991.I (`dgnp82.txt`).
# The PACF is the coefficient of the last lag in the OLS regression on
# lags 1, ..., k (`sp.corrgram`'s default, as Stata's `corrgram`); R's
# `pacf` uses the Durbin–Levinson recursion on the sample ACF instead.
#
# ```r
# m1=arima(gnp,order=c(3,0,0)); p1=c(1,-m1$coef[1:3]); r1=polyroot(p1); Mod(r1)
# ```

# %%
gnp = read("dgnp82").gnp.to_numpy()
sec2_4_gnp_acf = corrgram_fit(gnp, 12, pac=True)
gnp_ar3 = sp.arima(gnp, order=(3, 0, 0), vce="oim")
sec2_4_gnp_ar3 = arima_fit(gnp_ar3)
print(gnp_ar3.summary())

# %% [markdown]
# The characteristic roots of the fitted AR(3) polynomial, the modulus of the
# complex pair and the average length of the business cycle,
# k = 2π / cos⁻¹(a / |z|).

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
# Order selection by AIC over AR(1) to AR(12), each fitted by exact ML on the
# whole series (Stata: `arima gnp, ar(1/p)` and `estat ic`).

# %%
aic = {f"p{p}": sp.arima(gnp, order=(p, 0, 0), vce="oim").aic for p in range(1, 13)}
sec2_4_gnp_aic = scalars(**aic)
print(pd.Series(aic) - min(aic.values()))
print("chosen order:", min(aic, key=aic.get))

# %% [markdown]
# ### AR(3) of the monthly value-weighted index returns
#
# Monthly simple returns of the CRSP value-weighted index, 1926–2008. The
# Ljung–Box test of the residuals uses 12 − 3 degrees of freedom, as the book
# does by hand; φ₀ = (1 − φ₁ − φ₂ − φ₃) μ is the intercept of the AR form.

# %%
vw = m.vwrtn.to_numpy()
vw_ar3 = sp.arima(vw, order=(3, 0, 0), vce="oim")
sec2_4_vw_ar3 = arima_fit(vw_ar3)
sec2_4_vw_ar3_phi0 = float((1 - vw_ar3.params[["ar.L1", "ar.L2", "ar.L3"]].sum()) * vw_ar3.params["const"])
sec2_4_vw_ar3_lb = lb(vw_ar3.residuals, 12, model_df=3)
print(vw_ar3.summary(), sec2_4_vw_ar3_phi0, sec2_4_vw_ar3_lb, sep="\n")

# %% [markdown]
# ## 2.5 — MA(9) of the monthly equal-weighted index returns
#
# The full MA(9) the book starts from; its subset MA model is not covered.

# %%
ew = m.ewrtn.to_numpy()
ew_ma9 = sp.arima(ew, order=(0, 0, 9), vce="oim")
sec2_5_ew_ma9 = arima_fit(ew_ma9)
sec2_5_ew_ma9_lb = lb(ew_ma9.residuals, 12, model_df=9)
print(ew_ma9.summary(), sec2_5_ew_ma9_lb, sep="\n")

# %% [markdown]
# ## 2.7 — Unit-root tests
#
# Log of US quarterly GDP, 1947–2008 (`q-gdp4708.txt`), and the log of the
# daily S&P 500 index, 1950–2008 (`d-sp55008.txt`). `lags` is the number of
# lagged differences in the Dickey–Fuller regression, as in Stata's
# `dfuller, lags()` and fUnitRoots' `adfTest(lags=)`.

# %%
gdp = np.log(read("q-gdp4708").gdp.to_numpy())
sec2_7_adf_gdp = float(sp.unitroot(pd.Series(gdp), test="adf", trend="c", lags=10).statistic)
sp5 = np.log(read("d-sp55008").adjclose.to_numpy())
sec2_7_adf_sp5_l2 = float(sp.unitroot(pd.Series(sp5), test="adf", trend="ct", lags=2).statistic)
sec2_7_adf_sp5_l15 = float(sp.unitroot(pd.Series(sp5), test="adf", trend="ct", lags=15).statistic)
print(sec2_7_adf_gdp, sec2_7_adf_sp5_l2, sec2_7_adf_sp5_l15)

# %% [markdown]
# ## 2.8 — Seasonal models
#
# ### Quarterly earnings of Johnson & Johnson, 1960–1980 (`q-jnj.txt`)
#
# The airline model of the log earnings, (0,1,1)×(0,1,1)₄, as in the book.
# The Ljung–Box test uses the residuals of the differenced series (the first
# five observations are lost to the two differences).

# %%
jnj = np.log(read("q-jnj").earn.to_numpy())
jnj_air = sp.arima(jnj, order=(0, 1, 1), seasonal_order=(0, 1, 1, 4), vce="oim")
sec2_8_jnj = arima_fit(jnj_air)
sec2_8_jnj_lb = lb(np.asarray(jnj_air.residuals)[5:], 12, model_df=2)
print(jnj_air.summary(), sec2_8_jnj_lb, sep="\n")

# %% [markdown]
# ### January effect in the returns of the lowest decile (`m-deciles08.txt`)
#
# Monthly simple returns of the CRSP decile 1 portfolio, 1970–2008:
# regression on a January dummy, then the seasonal model
# (1,0,0)×(1,0,1)₁₂ with and without a mean.

# %%
dec = read("m-deciles08")
dec["jan"] = np.tile(np.r_[1.0, np.zeros(11)], len(dec) // 12)
sec2_8_jan = sp.regress("cap1ret ~ jan", data=dec)
d1 = dec.cap1ret.to_numpy()
sec2_8_dec_sar = arima_fit(sp.arima(d1, order=(1, 0, 0), seasonal_order=(1, 0, 1, 12), vce="oim"))
sec2_8_dec_sar_nomean = arima_fit(sp.arima(d1, order=(1, 0, 0), seasonal_order=(1, 0, 1, 12), trend="n",
                                           vce="oim"))
print(sec2_8_jan.summary(), sec2_8_dec_sar, sec2_8_dec_sar_nomean, sep="\n\n")

# %% [markdown]
# ## 2.9 — Regression with time-series errors: 1-year and 3-year Treasury rates
#
# Weekly 1-year and 3-year constant-maturity rates, January 1962 to
# 2009 (`w-gs1yr.txt`, `w-gs3yr.txt`): the regression in levels, the
# regression of the changes (without a constant), and the regression of the
# changes with MA(1) errors.

# %%
rates = pd.DataFrame({"r1": read("w-gs1yr").rate, "r3": read("w-gs3yr").rate})
sec2_9_levels = sp.regress("r3 ~ r1", data=rates)
chg = rates.diff().dropna().rename(columns={"r1": "c1", "r3": "c3"}).reset_index(drop=True)
sec2_9_changes = sp.regress("c3 ~ c1 - 1", data=chg)
c3_ma1 = sp.arima(chg.c3.to_numpy(), order=(0, 0, 1), exog=chg[["c1"]], trend="n", vce="oim")
sec2_9_c3_ma1 = arima_fit(c3_ma1)
print(sec2_9_levels.summary(), sec2_9_changes.summary(), c3_ma1.summary(), sep="\n")
