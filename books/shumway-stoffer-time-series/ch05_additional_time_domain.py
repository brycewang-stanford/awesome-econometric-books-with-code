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
# # Chapter 5 — Additional time domain topics
#
# Shumway and Stoffer (5th ed.), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `adf.test(x, k=0)` (tseries) | `dfuller x, trend lags(0)` | `sp.unitroot(x, test="adf", trend="ct", lags=0)` |
# | `pp.test(x)` | `pperron x, trend lags(6)` | `sp.unitroot(x, test="pp", trend="ct", lags=6)` |
# | `garchFit(~arma(2,0)+garch(1,0), cond.dist='std')` (fGarch) | `arch y, ar(1/2) arch(1) distribution(t)` | `sp.garch(y, p=0, q=1, ar=2, dist="t")` |
# | `VAR(x, p=1, type='both')` (vars) | `var x, lags(1) exog(trend)` | `sp.var(x, lags=1, trend="ct")` |
# | `VARselect(x, lag.max=10, type="both")` | `varsoc x, maxlag(10) exog(trend)` | `sp.varsoc(x, maxlag=10, trend="ct")` |
# | `predict(fit, n.ahead=24)` | `fcast compute f_, step(24)` | `.forecast(24)` |
# | `arfima(x, order=c(0,0,q))` (arfima) | `arfima x, ma(1/q)` | `sp.arfima(x, ma=q)` |
# | `uTAR(x, p1=4, p2=4)` (NTS) | `threshold`, `regress if` | `sp.threshold`, `sp.regress` |
#
# Left out: the Whittle likelihood of Example 5.3 (`sp.arfima(method="whittle")`
# fits it, but Stata has no Whittle estimator; the log-periodogram regression
# is here); the Keenan and Tsay nonlinearity tests of Example 5.6
# (`sp.keenan_test`, `sp.tsay_test` in StatsPAI 1.48.0; Stata has neither
# test, and the book detrends the SOI with R's robust lowess); the APARCH
# model of Example 5.8 (`sp.garch(model="aparch")` fits it, but Stata's
# `arch, aparch` does not maximise the likelihood of its own predicted
# variances, so it is not a reference); the multivariate portmanteau
# (`serial.test`, `type="PT.adjusted"`) of Example 5.11:
# `VARResult.portmanteau(adjusted=True)` computes it, but Stata has none, so
# the LM test that StatsPAI and Stata (`varlmar`) share is compared instead;
# and the VARMA fit of Example 5.12 (`marima`, no StatsPAI function).
#
# **GARCH likelihoods.** fGarch starts the variance recursion at the
# sample variance and conditions on the first observations of the AR
# part; Stata's `arch` and `sp.garch(presample="stata")` share their own
# start, so their estimates agree with each other and differ slightly
# from the book's.
#
# Original code for this chapter:
# [`textRcode.md`, Chapter 5](original/textRcode.md#chapter-5)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ss_data import series
from ssfit import Fit, acf_fit, join, scalars, vector

# %% [markdown]
# ## Section 5.1 — Long memory: the ACF of the log varves
#
# ```r
# acf1(log(varve), 100)
# ```

# %%
lv = np.log(series("varve").to_numpy())
sec5_1_acf = acf_fit(lv, 100)
print(sec5_1_acf.params.iloc[[0, 49, 99]])

# %% [markdown]
# ## Examples 5.1 and 5.2 — Fractionally differenced models for the log varves
#
# ```r
# library(arfima)
# summary(varve.fd <- arfima(log(varve)))
# summary(varve1.fd <- arfima(log(varve), order=c(0,0,1)))
# ```
# Exact Gaussian maximum likelihood with the mean estimated, on all three
# sides (R's `arfima`, Stata's `arfima`, `sp.arfima`). The book's π(d)
# weights are a formula in d̂.

# %%
def arfima_fit(r):
    """sp.arfima estimates in the order of Stata's e(b) (constant, MA terms, d,
    sigma2), named as stata/pall.ado writes them."""
    names = [{"const": "lv__cons", "d": "ARFIMA_d", "sigma2": "/_sigma2"}.get(k, "ARFIMA_L.ma")
             for k in r.params.index]
    return Fit(pd.Series(r.params.to_numpy(), index=names), pd.Series(r.se.to_numpy(), index=names),
               nobs=int(r.n))


fd51, fd52 = sp.arfima(lv), sp.arfima(lv, ma=1)
ex5_1, ex5_1_ll = arfima_fit(fd51), scalars(ll=fd51.log_likelihood)
ex5_2, ex5_2_ll = arfima_fit(fd52), scalars(ll=fd52.log_likelihood)
print(ex5_1.summary(), ex5_2.summary(), sep="\n")

# %% [markdown]
# ## Example 5.3 — The log-periodogram (GPH) regression
#
# ```r
# dog = mvspec(log(varve), fast=FALSE, demean=TRUE, plot=FALSE)
# n = length(varve); lper = log(dog$spec); freq = dog$freq
# z = -2*log(2*sin(pi*freq));  m = floor(n^.8)
# summary(lm(lper[1:m]~ z[1:m]))
# ```
# The slope on $z$ estimates $d$ (the book: .383).

# %%
per = sp.periodogram(lv, method="raw", taper=0, detrend="mean", fast=False).table
m = int(np.floor(len(lv) ** 0.8))
gph = pd.DataFrame({"lper": np.log(per["spectrum"].to_numpy()[:m]),
                    "z": -2 * np.log(2 * np.sin(np.pi * per["freq"].to_numpy()[:m]))})
ex5_3_gph = sp.regress("lper ~ z", data=gph)
print(ex5_3_gph.summary())

# %% [markdown]
# ## Example 5.4 — Unit-root tests for the log varves
#
# ```r
# adf.test(log(varve), k=0)   # DF test
# adf.test(log(varve))        # ADF test, k = trunc((n-1)^(1/3)) = 8
# pp.test(log(varve))         # PP test, 6 lags
# ```
# All three include a constant and a trend. `pp.test` reports $Z(\alpha)$,
# which Stata calls $Z(\rho)$.

# %%
def unitroot(test, lags, z_rho=False):
    r = sp.unitroot(lv, test=test, trend="ct", lags=lags)
    return scalars(stat=r.statistic, **({"z_rho": r.z_rho} if z_rho else {}))


ex5_4_df, ex5_4_adf, ex5_4_pp = unitroot("adf", 0), unitroot("adf", 8), unitroot("pp", 6, z_rho=True)
print(ex5_4_df.params, ex5_4_adf.params, ex5_4_pp.params, sep="\n")

# %% [markdown]
# ## Example 5.5 — AR(2)–ARCH(1) for U.S. GNP growth
#
# ```r
# acf2(diff(log(GNP)))
# summary(gnp.g <- garchFit(~arma(2,0)+garch(1,0), data=diff(log(GNP)), cond.dist='std'))
# ```
# The estimates are listed in the order of Stata's `e(b)`: the mean, the
# AR terms, the ARCH and GARCH terms, $\omega$, then the $t$ degrees of
# freedom.

# %%
def garch_fit(r) -> Fit:
    p, s = r.params, r.std_errors
    names = (["mu"] + [k for k in p.index if k.startswith("ar[")] + [k for k in p.index if k.startswith("alpha[")]
             + [k for k in p.index if k.startswith("beta[")] + ["omega", "nu"])
    return Fit(p[names], s[names], nobs=int(r.n))


gnpgr = np.diff(np.log(series("GNP").to_numpy()))
ex5_5_acf = acf_fit(gnpgr, int(np.ceil(10 + np.sqrt(len(gnpgr)))), pacf=True)
ex5_5 = garch_fit(sp.garch(gnpgr, p=0, q=1, ar=2, dist="t"))
print(ex5_5.summary())

# %% [markdown]
# ## Example 5.7 — AR(1)–GARCH(1,1) for DJIA returns
#
# ```r
# djiar = diff(log(djia$Close))[-1]
# acf2(djiar); acf2(djiar^2)
# summary(djia.g <- garchFit(~arma(1,0)+garch(1,1), data=djiar, cond.dist='std'))
# ```

# %%
djiar = np.diff(np.log(series("djia", "Close").to_numpy()))
H = int(np.ceil(10 + np.sqrt(len(djiar))))
ex5_7_acf = acf_fit(djiar, H, pacf=True)
ex5_7_acf2 = acf_fit(djiar ** 2, H, pacf=True)
ex5_7 = garch_fit(sp.garch(djiar, p=1, q=1, ar=1, dist="t"))
print(ex5_7.summary())

# %% [markdown]
# On these returns $\omega$ is about $1.6\times10^{-6}$; with the returns in
# percent it is $10^4$ times larger. Both fits agree with Stata's
# (StatsPAI 1.47.0's numerical Hessian broke on the small $\omega$).

# %%
ex5_7_pct = garch_fit(sp.garch(100 * djiar, p=1, q=1, ar=1, dist="t"))
print(ex5_7_pct.summary())

# %% [markdown]
# ## Example 5.9 — A threshold model for influenza mortality
#
# ```r
# dflu = diff(flu); thrsh = .05
# Z = ts.intersect(dflu, lag(dflu,-1), lag(dflu,-2), lag(dflu,-3), lag(dflu,-4))
# ind1 = ifelse(Z[,2] < thrsh, 1, NA); ind2 = ifelse(Z[,2] < thrsh, NA, 1)
# summary(fit1 <- lm(Z[,1]*ind1 ~ Z[,2:5]))
# summary(fit2 <- lm(Z[,1]*ind2 ~ Z[,2:5]))
# ```

# %%
dflu = pd.DataFrame({"d": np.diff(series("flu").to_numpy())})
for k in range(1, 5):
    dflu[f"L{k}"] = dflu.d.shift(k)
dflu = dflu.dropna()
ex5_9_low = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 < .05])
ex5_9_high = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 >= .05])
print(ex5_9_low.summary(), ex5_9_high.summary(), sep="\n")

# %% [markdown]
# The example ends with the estimated threshold:
#
# ```r
# library(NTS)
# flutar = uTAR(diff(flu), p1=4, p2=4)
# ```
# `uTAR` searches the threshold of $\nabla flu_{t-1}$ over a trimmed grid and
# fits each regime by least squares. `sp.threshold` and Stata's `threshold`
# search the observed values with 10% trimming; the regimes at the
# estimated threshold are then fitted separately, as `uTAR` reports them.

# %%
tar = sp.threshold("d ~ L1 + L2 + L3 + L4", data=dflu.reset_index(drop=True), threshold="L1", vce="ols")
thr = tar.model_info["threshold"]
ex5_9_tar_low = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 <= thr])
ex5_9_tar_high = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 > thr])
ssr = sum(float(np.sum(np.asarray(r.residuals()) ** 2)) for r in (ex5_9_tar_low, ex5_9_tar_high))
ex5_9_tar = scalars(threshold=thr, ssr=ssr)
print(ex5_9_tar.params)

# %% [markdown]
# ## Examples 5.10 and 5.11 — Vector autoregressions for mortality, temperature and pollution
#
# ```r
# library(vars)
# x = cbind(cmort, tempr, part)
# summary( VAR(x, p=1, type='both') )
# VARselect(x, lag.max=10, type="both")
# fit <- VAR(x, p=2, type="both")
# (fit.pr = predict(fit, n.ahead = 24, ci = 0.95))
# ```
# `type="both"` adds a constant and a trend $t$ that equals $p + 1$ at the
# first observation used, as in Stata with `exog(trend)` and `trend = t`.
# `sp.var(trend="ct")` starts its trend at 1 instead, which moves each
# constant by $p\hat\beta_{trend}$ (73.213 rather than the book's 73.227 in
# the VAR(1)); the trend is therefore passed as an exogenous column. The
# forecasts, which `.forecast` gives only without exogenous columns, come
# from the `trend="ct"` fit, the same model written differently. The
# coefficients are listed in the order of Stata's `e(b)`: by equation, then
# by variable and lag, then the trend and the constant. `VARselect` and Stata's `varsoc` write
# the criteria differently; StatsPAI follows Stata (log likelihood, AIC,
# HQIC and SBIC per lag, on a common sample).

# %%
x = pd.DataFrame({k: series(k).to_numpy() for k in ("cmort", "tempr", "part")})
names = list(x.columns)
x["trend"] = np.arange(1.0, len(x) + 1)


def var_fit(r, p) -> Fit:
    order = [k for e in names for k in [f"{e}:L{j}.{v}" for v in names for j in range(1, p + 1)]
             + [f"{e}:trend", f"{e}:_cons"]]
    out = [k.replace(":", "_").replace(".", "_").replace("__", "_") for k in order]
    return Fit(pd.Series(r.params[order].to_numpy(), index=out),
               pd.Series(r.std_errors[order].to_numpy(), index=out), nobs=int(r.n_obs))


v1 = sp.var(x, names, lags=1, trend="c", exog=["trend"])
ex5_10 = var_fit(v1, 1)
soc = sp.varsoc(x, names, maxlag=10, trend="c", exog=["trend"])
ex5_10_varsoc = join(*[vector(c.lower(), soc[c].to_numpy(), start=0) for c in ("LL", "AIC", "HQIC", "SBIC")])
print(ex5_10.summary(), soc, sep="\n")

# %%
v2 = sp.var(x, names, lags=2, trend="c", exog=["trend"])
ex5_11 = var_fit(v2, 2)
ex5_11_lm = vector("chi2_", v2.lm_test(lags=2)["chi2"].to_numpy())
fc = sp.var(x, names, lags=2, trend="ct").forecast(24)
ex5_11_fcast = join(*[Fit(pd.Series(fc[v].to_numpy(), index=[f"{v}_h{h}" for h in range(1, 25)]),
                          pd.Series(fc[f"{v}_se"].to_numpy(), index=[f"{v}_h{h}" for h in range(1, 25)]))
                      for v in names])
print(ex5_11.summary(), ex5_11_lm.params, fc.iloc[[0, 23]], sep="\n")
