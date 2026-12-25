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
# # Chapter 12 — Time series models of heteroscedasticity
#
# Cryer and Chan (2nd ed.), Chapter 12, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# | R (TSA, tseries) | Stata | StatsPAI |
# |---|---|---|
# | `McLeod.Li.test(y=r)` | `wntestq r2, lags(k)`, k = 1..K | `sp.ljungbox(r**2, lags=range(1, K+1))` |
# | `skewness(r)`, `kurtosis(r)`, JB | `summarize r, detail` | moments in NumPy (`moments`, `tsafit.py`) |
# | `garch(x, order=c(1,1))` (tseries: no mean) | `arch x, noconstant arch(1) garch(1)` | `sp.garch(x, p=1, q=1, mean=False)` |
# | `garch(x, order=c(1,2))` (GARCH 1, ARCH 2) | `arch x, noconstant arch(1/2) garch(1)` | `sp.garch(x, p=1, q=2, mean=False)` |
# | `gBox(m1, method="squared")` | `wntestq` of the squared standardized residuals | `sp.ljungbox(m.std_residuals**2, ...)` |
# | `shapiro.test(z)` | `swilk z` | `sp.swilk` |
# | `arima(hkrate, order=c(1,0,0), xreg=outlier1)` | `arima hkrate outlier1, ar(1)` | `sp.arima(..., exog=...)` |
# | SAS `proc autoreg`: `model hkrate=outlier1 /noint nlag=1 garch=(p=3,q=1)` | `arch hkrate outlier1, noconstant ar(1) arch(1) garch(1/3)` | `sp.garch(hkrate, p=3, q=1, mean=False, ar=1, exog=outlier1)` |
#
# **GARCH.** tseries' `order=c(p, q)` is (GARCH, ARCH), the order of
# `sp.garch(p=, q=)`. tseries starts the variance recursion differently and
# reports outer-product standard errors, so the book's numbers differ from
# these in the third digit; `sp.garch` (`presample="stata"`, observed
# information) and Stata's `arch` (`technique(nr)`) start alike. Stata's
# `arch` does not restrict the signs of the coefficients; tseries and
# `sp.garch`'s default keep them non-negative. Where that matters (the
# GARCH(1,2) and GARCH(2,2) overfits, the Hong Kong model) the fits here use
# `constraints="positive_variance"`, which asks only that every conditional
# variance be positive, as Stata does. McLeod–Li
# shows $\lfloor 10 \log_{10} n \rfloor$ lags; `gBox` is compared as the
# Ljung–Box statistics of the squared and absolute standardized residuals
# (its degrees-of-freedom adjustment is not reproduced).
#
# The GARCH(1,1) series of Exhibits 12.12–12.24 (`garch.sim`, with R's
# `set.seed(1234567)`) is drawn here with NumPy by the same recursion and
# written to the cache for Stata, so its numbers differ from the book's.
#
# **SAS's GARCH(3,1).** In SAS `garch=(p=3,q=1)` means three GARCH and one
# ARCH term, and `nlag=1` puts an AR(1) on the regression disturbance; Stata's
# `arch ..., ar(1)` and `sp.garch(ar=1, exog=...)` write the same model. SAS
# starts the recursions differently, so the book's numbers differ from these.
#
# Not covered: the extended ACF (`eacf`; StatsPAI 1.48.0 has `sp.eacf`, but
# Stata has no counterpart), the ARCH(1) simulation of Exhibit 12.11 (a
# picture) and the plots.
#
# Original code for this chapter: [`chap12.R`](original/chap12.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import read, series, sim_path
from tsafit import acf_fit, arch_fit, arima_fit, join, lb_fit, moments, scalars

r = 100 * np.diff(np.log(series("CREF")))

# The standard errors of these two fits are checked against R (r/ch12.R), not
# Stata, whose numerical Hessian is unreliable here (see the notes); the log
# likelihoods are still compared with Stata's.
PARITY_REF = {"ex12_23_g22": "r", "ex12_35_hk_garch": "r"}
PARITY_NOTES = {
    "ex12_23_g22": "a GARCH(2,2) of a simulated GARCH(1,1), nearly not identified. Stata's arch finds the same maximum "
                   "(log likelihood -467.8365; ex12_23_g22_ll), but its numerical second derivatives are too rough for "
                   "this ridge: standard errors up to 35% larger. The reference is the same likelihood in R "
                   "(r/ch12.R), its exact score differentiated once",
    "ex12_30_m2": "alpha1 = -0.00449 is close to zero. The do-file takes the last Newton steps from Stata's own "
                    "estimates with smaller difference steps (stata/tsfine.ado)",
    "ex12_35_hk_garch": "Stata's arch finds the same maximum (log likelihood 1044.13033; ex12_35_hk_garch_ll), but its "
                        "standard errors are not reproducible: alpha1 .0954, .0909 after one more Newton-Raphson run "
                        "from its own estimate, .0763 with the series in other units (times 10). The reference is the "
                        "same likelihood in R (r/ch12.R), its exact score differentiated once: .0761",
}

# %% [markdown]
# ## Exhibits 12.3–12.8 — ACF and PACF of the CREF returns, their absolute values and squares
#
# ```r
# r.cref = diff(log(CREF))*100; acf(r.cref); pacf(r.cref); acf(abs(r.cref)); ...
# ```

# %%
ex12_3_r = acf_fit(r, 26, pacf=True)
ex12_5_abs = acf_fit(np.abs(r), 26, pacf=True)
ex12_7_sq = acf_fit(r**2, 26, pacf=True)

# %% [markdown]
# ## Exhibits 12.9–12.10 — McLeod–Li test; skewness, kurtosis and Jarque–Bera
#
# ```r
# McLeod.Li.test(y=r.cref); skewness(r.cref); kurtosis(r.cref); jarque.bera.test(r.cref)
# ```

# %%
ex12_9_mcleodli = lb_fit(r**2, range(1, 27))
ex12_10_moments = moments(r)
print(ex12_10_moments.params.to_string())

# %% [markdown]
# ## Exhibits 12.12–12.24 — A simulated GARCH(1,1) process
#
# ```r
# set.seed(1234567); garch11.sim = garch.sim(alpha=c(0.02, 0.05), beta=.9, n=500)
# acf(garch11.sim); ...; arima(abs(garch11.sim), order=c(1,0,1))
# g1 = garch(garch11.sim, order=c(2,2)); g2 = garch(garch11.sim, order=c(1,1))
# ```

# %%
rng = np.random.default_rng(1234567)
omega, alpha, beta, ntrans, n = 0.02, 0.05, 0.9, 100, 500
s2 = omega / (1 - alpha - beta)
e = rng.standard_normal(n + ntrans)
x = np.zeros(n + ntrans)
sig = np.zeros(n + ntrans)
x[0], sig[0] = rng.normal(0, np.sqrt(s2)), s2
for i in range(1, n + ntrans):
    sig[i] = omega + alpha * x[i - 1] ** 2 + beta * sig[i - 1]
    x[i] = e[i] * np.sqrt(sig[i])
g11 = x[ntrans:]
pd.DataFrame({"x": g11}).to_csv(sim_path("garch11"), index=False, float_format="%.17g")
ex12_13_sim = acf_fit(g11, 26, pacf=True)
ex12_15_sim_abs = acf_fit(np.abs(g11), 26, pacf=True)
ex12_17_sim_sq = acf_fit(g11**2, 26, pacf=True)
ex12_22_abs_arma11 = arima_fit(sp.arima(np.abs(g11), order=(1, 0, 1), vce="oim"))
ex12_24_g11 = arch_fit(sp.garch(g11, p=1, q=1, mean=False))
g22 = sp.garch(g11, p=2, q=2, mean=False, constraints="positive_variance")
ex12_23_g22 = arch_fit(g22)
ex12_23_g22_ll = g22.log_likelihood
print(ex12_24_g11.summary(), ex12_23_g22.summary(), ex12_23_g22_ll, sep="\n\n")

# %% [markdown]
# ## Exhibits 12.25–12.31 — GARCH(1,1) and GARCH(1,2) for the CREF returns
#
# ```r
# m1 = garch(x=r.cref, order=c(1,1)); gBox(m1, method='squared'); gBox(m1, method='absolute')
# m2 = garch(x=r.cref, order=c(1,2)); AIC(m1); AIC(m2)
# shapiro.test(na.omit(residuals(m1))); jarque.bera.test(na.omit(residuals(m1)))
# ```

# %%
m1 = sp.garch(r, p=1, q=1, mean=False)
m2 = sp.garch(r, p=1, q=2, mean=False, constraints="positive_variance")   # alpha1 < 0, as Stata
ex12_25_m1 = arch_fit(m1)
ex12_25_m1_ll = m1.log_likelihood
ex12_30_m2 = arch_fit(m2)
ex12_30_m2_ll = m2.log_likelihood
z = np.asarray(m1.std_residuals, float)
ex12_28_gbox_sq = lb_fit(z**2, [5, 10, 15, 20])
ex12_31_gbox_abs = lb_fit(np.abs(z), [5, 10, 15, 20])
sw = sp.swilk(pd.DataFrame({"z": z}))
ex12_31_normality = join(scalars(W=sw.loc["z", "W"]), moments(z))
print(ex12_25_m1.summary(), ex12_25_m1_ll, ex12_30_m2_ll, ex12_31_normality.params.to_string(), sep="\n")

# %% [markdown]
# ## Exhibit 12.34 — Hong Kong dollar: AR(1) with an outlier, McLeod–Li test
#
# ```r
# McLeod.Li.test(arima(hkrate, order=c(1,0,0), xreg=data.frame(outlier1)))
# ```

# %%
hk = read("usd.hkd")
mh = sp.arima(hk["hkrate"].to_numpy(float), order=(1, 0, 0), exog=hk[["outlier1"]].astype(float), vce="oim")
ex12_34_hk = arima_fit(mh, exog=["outlier1"])
ex12_34_mcleodli = lb_fit(np.asarray(mh.residuals, float) ** 2, range(1, 27))
print(ex12_34_hk.summary())

# %% [markdown]
# ## Exhibit 12.35 — Hong Kong dollar: AR(1) errors and GARCH(3,1), with the outlier in the mean
#
# ```sas
# proc autoreg data=hkex;
#   model hkrate=outlier1 /noint nlag=1 garch=(p=3,q=1) maxiter=200 archtest;
# ```

# %%
hkg = sp.garch(hk["hkrate"].to_numpy(float), p=3, q=1, mean=False, ar=1, exog=hk[["outlier1"]].astype(float),
               constraints="positive_variance")
ex12_35_hk_garch = arch_fit(hkg, exog=["outlier1"])
ex12_35_hk_garch_ll = hkg.log_likelihood
print(ex12_35_hk_garch.summary(), ex12_35_hk_garch_ll, sep="\n")
