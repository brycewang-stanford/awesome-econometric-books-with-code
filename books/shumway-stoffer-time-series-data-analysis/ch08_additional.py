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
# # Chapter 8 — Additional topics
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `garchFit(~arma(1,0)+garch(1,0))` (fGarch) | `arch y, ar(1) arch(1)` | `sp.garch(y, p=0, q=1, ar=1)` |
# | `garchFit(~arma(1,0)+garch(1,1), cond.dist="std")` | `arch y, ar(1) arch(1) garch(1) distribution(t)` | `sp.garch(y, p=1, q=1, ar=1, dist="t")` |
# | `adf.test(x, k)`, `pp.test(x)` (tseries) | `dfuller x, trend lags(k)`, `pperron x, trend lags(l)` | `sp.unitroot(x, test=..., trend="ct", lags=...)` |
# | `ssm(y, A=1, alpha, phi=1, sigw, sigv, fixphi=TRUE)` | Kalman filter likelihood in Mata, `optimize()` | `sp.statespace(y, build, start)` |
# | `pre.white(x, y, diff=TRUE)`, `ccf2` | `corrgram` + Mata, `xcorr` | `sp.corrgram` (Yule–Walker), `sp.xcorr` |
# | `ar.yw(x, order=1)`, `ar.boot(x, 1)` | `corrgram` + Mata | `sp.ar_yw(x, order_max=1, aic=False)` |
# | `arfima(x, order=c(0,0,q))` (arfima) | `arfima x, ma(1/q)` | `sp.arfima(x, ma=q)` |
# | `uTAR(x, p1=4, p2=4)` (NTS) | `threshold`, `regress if` | `sp.threshold`, `sp.regress` |
#
# **GARCH.** fGarch starts the variance recursion differently from Stata's
# `arch` (and from `sp.garch(presample="stata")`), so the book's estimates
# differ from both in the third or fourth digit; StatsPAI and Stata are
# compared with OIM standard errors. On the raw returns the constant of the
# variance equation $\omega$ is of order $10^{-5}$–$10^{-6}$; each model is
# also fitted to the returns in percent, where $\omega$ is $10^4$ times
# larger, and both agree with Stata.
#
# **Example 8.10.** `ssm` starts the filter at $x_0 \sim N(\bar y_{1:5},
# \operatorname{var}(\text{jitter}(y_{1:5})))$; the random `jitter` is left
# out here (it moves the variance in the fifth digit), on both sides. The
# drift $\alpha$ enters as a second state that never changes.
#
# **Simulations (Section 8.6).** The double-exponential innovations, the
# 1,000 Monte Carlo series and the 500 bootstrap resamples are drawn once
# in NumPy and written to CSV; StatsPAI and the do-file compute the same
# Yule–Walker estimates from them, so the comparison is exact (the book's
# numbers come from R's generator and differ).
#
# **ARFIMA.** R's `arfima` package and Stata's `arfima` both maximise the
# exact Gaussian likelihood with the mean estimated; `sp.arfima` does the
# same. The book's π(d) weights of Example 8.6 are a formula in d̂.
#
# **Not covered.** The APARCH model of Example 8.3: `sp.garch(model="aparch")`
# (StatsPAI 1.48.0) fits it, but Stata's `arch, aparch` does not maximise the
# likelihood its own predicted variances give (see the StatsPAI changelog),
# so there is no Stata reference to check it against. The plots.
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 8](original/Rcode.md#L1343-L1560)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsda_data import read, series, sim_path
from tsdafit import Fit, acf_fit, ccf_fit, garch_fit, join, scalars, vector, yule_walker


def save(name, **cols):
    pd.DataFrame(cols).to_csv(sim_path(name), index=False, float_format="%.17g")


# %% [markdown]
# ## Example 8.1 — ARCH(1) for U.S. GNP growth
#
# ```r
# res = resid( sarima(diff(log(gnp)), 1,0,0, details=FALSE)[[1]] )
# acf2(res^2, 20)
# gnpr = diff(log(gnp))
# summary( garchFit(~arma(1,0) + garch(1,0), data = gnpr) )
# ```

# %%
gnpr = np.diff(np.log(series("gnp").to_numpy()))
res = np.asarray(sp.arima(gnpr, order=(1, 0, 0)).residuals)
ex8_1_acf = acf_fit(res ** 2, 20, pacf=True)
ex8_1 = garch_fit(sp.garch(gnpr, p=0, q=1, ar=1, vce="oim"))
ex8_1_pct = garch_fit(sp.garch(100 * gnpr, p=0, q=1, ar=1, vce="oim"))
print(ex8_1.summary(), ex8_1_pct.summary(), sep="\n")

# %% [markdown]
# ## Example 8.2 — AR(1)–GARCH(1,1) with $t$ errors for the DJIA
#
# ```r
# djiar = diff(log(djia$Close))[-1]
# acf2(djiar)
# u = resid( sarima(djiar, 1,0,0, details=FALSE)$fit )
# acf2(u^2)
# summary(djia.g <- garchFit(~arma(1,0)+garch(1,1), data=djiar, cond.dist="std"))
# ```

# %%
djiar = np.diff(np.log(read("djia")["Close"].to_numpy(float)))
ex8_2_acf = acf_fit(djiar, 61, pacf=True)       # acf2's default: ceiling(10 + sqrt(2517))
u = np.asarray(sp.arima(djiar, order=(1, 0, 0)).residuals)
ex8_2_acf_u2 = acf_fit(u ** 2, 61, pacf=True)
ex8_2 = garch_fit(sp.garch(djiar, p=1, q=1, ar=1, dist="t", vce="oim"))
ex8_2_pct = garch_fit(sp.garch(100 * djiar, p=1, q=1, ar=1, dist="t", vce="oim"))
print(ex8_2.summary(), ex8_2_pct.summary(), sep="\n")

# %% [markdown]
# ## Example 8.5 — Unit root tests for the log varve series
#
# ```r
# library(tseries)
# adf.test(log(varve), k=0)   # DF test
# adf.test(log(varve))        # ADF test, k = trunc((n-1)^(1/3)) = 8
# pp.test(log(varve))         # PP test, lag trunc(4 (n/100)^(1/4)) = 6
# ```
# All three include a constant and a trend; `pp.test` reports $Z(\alpha)$,
# which Stata calls $Z(\rho)$.

# %%
lv = np.log(series("varve").to_numpy())


def unitroot(test, lags, z_rho=False):
    r = sp.unitroot(lv, test=test, trend="ct", lags=lags)
    return scalars(stat=r.statistic, **({"z_rho": r.z_rho} if z_rho else {}))


ex8_5_df, ex8_5_adf, ex8_5_pp = unitroot("adf", 0), unitroot("adf", 8), unitroot("pp", 6, z_rho=True)
print(ex8_5_df.params, ex8_5_adf.params, ex8_5_pp.params, sep="\n")

# %% [markdown]
# ## Examples 8.6 and 8.7 — Fractionally differenced models for the log varve series
#
# ```r
# library(arfima)
# summary(varve.fd <- arfima(log(varve), order = c(0,0,0)))
# summary(varve1.fd <- arfima(log(varve), order=c(0,0,1)))
# ```

# %%
lvarve = np.log(series("varve").to_numpy())


def arfima_fit(r):
    """sp.arfima estimates in the order of Stata's e(b) (constant, MA terms, d,
    sigma2), named as stata/pall.ado writes them."""
    names = [{"const": "lv__cons", "d": "ARFIMA_d", "sigma2": "/_sigma2"}.get(k, "ARFIMA_L.ma")
             for k in r.params.index]
    return Fit(pd.Series(r.params.to_numpy(), index=names), pd.Series(r.se.to_numpy(), index=names),
               nobs=int(r.n))


fd86 = sp.arfima(lvarve)
fd87 = sp.arfima(lvarve, ma=1)
ex8_6 = arfima_fit(fd86)
ex8_6_ll = scalars(ll=fd86.log_likelihood)
ex8_7 = arfima_fit(fd87)
ex8_7_ll = scalars(ll=fd87.log_likelihood)
print(ex8_6.summary(), ex8_7.summary(), sep="\n")

# %% [markdown]
# ## Example 8.10 — Global land temperature as a random walk with drift plus noise
#
# ```r
# fit = ssm(gtemp_land, A=1, alpha=.01, phi=1, sigw=.01, sigv=.1, fixphi=TRUE)
# ```
# $x_t = \alpha + x_{t-1} + w_t$, $y_t = x_t + v_t$, with $\sigma_w$ and
# $\sigma_v$ as parameters (as `ssm` has them) and Hessian standard errors.

# %%
gl = series("gtemp_land").to_numpy()
x00, P00 = gl[:5].mean(), gl[:5].var(ddof=1)


def build(th):
    a, sw, sv = th
    return dict(F=np.array([[1.0, 1.0], [0.0, 1.0]]), G=np.array([[1.0, 0.0]]),
                Q=np.diag([sw ** 2, 0.0]), R=np.array([[sv ** 2]]),
                x0=np.array([x00, a]), P0=np.diag([P00, 0.0]))


ss810 = sp.statespace(gl, build, start=[.01, .01, .1], param_names=["alpha", "sigw", "sigv"])
ex8_10 = Fit(pd.Series(ss810.params.to_numpy(), index=["drift", "sigw", "sigv"]),
             pd.Series(ss810.se.to_numpy(), index=["drift", "sigw", "sigv"]))
ex8_10_ll = scalars(ll=ss810.loglik)
print(ex8_10.summary(), ss810.loglik)

# %% [markdown]
# ## Example 8.11 — Mortality and particulates, prewhitened
#
# ```r
# ccf2(cmort, part)
# acf2(diff(cmort))
# pre.white(cmort, part, diff=TRUE, max.lag=110)
# ```
# `pre.white` differences both series, fits an AR to the first by
# Yule–Walker with the order chosen by AIC (`ar`, at most 30 lags), filters
# both with it and shows their cross-correlations. The AIC rule of `ar.yw`
# is $n \log \hat\sigma^2_p + 2p$, with $\hat\sigma^2_p = c_0
# \prod_{k \le p}(1 - \phi_{kk}^2)$.

# %%
cmort, part = series("cmort").to_numpy(), series("part").to_numpy()
ex8_11_ccf = ccf_fit(cmort, part, 156)        # ccf2's default: max(ceiling(10 + sqrt(508)), 3 * 52)
dm, dp = np.diff(cmort), np.diff(part)
ex8_11_acf = acf_fit(dm, 208)      # acf2's default lag: 4 * 52 (the ACF only: Stata's pac stops beyond 100 lags)
cg = sp.corrgram(dm, lags=30, pac="yw")
c0 = np.mean((dm - dm.mean()) ** 2)
aic = len(dm) * np.log(c0 * np.r_[1.0, np.cumprod(1 - cg["PAC"].to_numpy() ** 2)]) + 2 * np.arange(31)
p811 = int(np.argmin(aic))
phi = yule_walker(dm, p811)[0].params.to_numpy()
x1 = np.array([(dm[t] - dm.mean()) - phi @ (dm[t - p811:t][::-1] - dm.mean()) for t in range(p811, len(dm))])
x2 = np.array([dp[t] - phi @ dp[t - p811:t][::-1] for t in range(p811, len(dp))])
ex8_11_order = scalars(p=p811)
ex8_11 = ccf_fit(x1, x2, 110)
print("AR order:", p811)

# %% [markdown]
# ## Section 8.6 — Yule–Walker, its finite-sample distribution and the bootstrap
#
# ```r
# set.seed(101010)
# e = rexp(150, rate=.5); u = runif(150,-1,1); de = e*sign(u)
# dex = 50 + sarima.sim(n=100, ar=.95, innov=de, burnin=50)
# fit = ar.yw(dex, aic=FALSE, order=1)
# c(mean=fit$x.mean, ar1=fit$ar, se=sqrt(fit$asy.var.coef), var=fit$var.pred)
# ```

# %%
rng = np.random.default_rng(101010)


def dex_draw():
    de = rng.exponential(2.0, 150) * np.sign(rng.uniform(-1, 1, 150))
    x = np.zeros(150)
    for t in range(1, 150):
        x[t] = .95 * x[t - 1] + de[t]
    return 50 + x[50:]


dex = dex_draw()
save("sec8_6", x=dex)
sec8_6_yw, sec8_6_yw_var = yule_walker(dex, 1)
print(sec8_6_yw.summary(), sec8_6_yw_var.params, sep="\n")

# %% [markdown]
# The finite-sample distribution of $\hat\phi$ from 1,000 new series:
#
# ```r
# for (i in 1:1000){ ...; phi.yw[i] = ar.yw(x, order=1)$ar }
# quantile(phi.yw, probs=c(.025, .975))
# ```

# %%
X = np.array([dex_draw() for _ in range(1000)])
pd.DataFrame({"rep": np.repeat(np.arange(1, 1001), 100), "x": X.ravel()}).to_csv(
    sim_path("sec8_6_mc"), index=False, float_format="%.17g")
phi_mc = np.array([yule_walker(x, 1)[0].params.iloc[0] for x in X])
q = np.quantile(phi_mc, [.025, .975])
sec8_6_mc = scalars(mean=phi_mc.mean(), sd=phi_mc.std(ddof=1), q025=q[0], q975=q[1])
print(sec8_6_mc.params)

# %% [markdown]
# The bootstrap (`ar.boot`, 500 resamples): resample the Yule–Walker
# residuals, rebuild the centred series from its first value with the
# estimated $\hat\phi$, and refit.
#
# ```r
# boots = ar.boot(dex, order=1, plot=FALSE)
# quantile(phi.star.yw, probs=c(.025, .975))
# ```

# %%
m, phi1 = dex.mean(), sec8_6_yw.params.iloc[0]
xc = dex - m
resid = xc[1:] - phi1 * xc[:-1]
idx = rng.integers(0, len(resid), size=(500, len(dex) - 1))
pd.DataFrame({"rep": np.repeat(np.arange(1, 501), len(dex) - 1), "i": idx.ravel() + 1}).to_csv(
    sim_path("sec8_6_boot"), index=False)
phi_star = []
for b in range(500):
    xs = xc.copy()
    for t in range(1, len(dex)):
        xs[t] = phi1 * xs[t - 1] + resid[idx[b, t - 1]]
    phi_star.append(yule_walker(xs + m, 1)[0].params.iloc[0])
phi_star = np.array(phi_star)
q = np.quantile(phi_star, [.025, .975])
sec8_6_boot = scalars(mean=phi_star.mean(), sd=phi_star.std(ddof=1), q025=q[0], q975=q[1])
print(sec8_6_boot.params)

# %% [markdown]
# ## Example 8.12 — A threshold autoregression for influenza mortality
#
# ```r
# library(NTS)
# flutar = uTAR(diff(flu), p1=4, p2=4)
# ```
# `uTAR` searches the threshold of $\nabla flu_{t-1}$ over a trimmed grid
# and fits each regime by least squares. `sp.threshold` and Stata's
# `threshold` search the observed values with 10% trimming and least
# squares; the regimes at the estimated threshold are then fitted
# separately, as `uTAR` reports them.

# %%
dflu = pd.DataFrame({"d": np.diff(series("flu").to_numpy())})
for k in range(1, 5):
    dflu[f"L{k}"] = dflu.d.shift(k)
dflu = dflu.dropna().reset_index(drop=True)
tar = sp.threshold("d ~ L1 + L2 + L3 + L4", data=dflu, threshold="L1", vce="ols")
thr = tar.model_info["threshold"]
ex8_12_low = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 <= thr])
ex8_12_high = sp.regress("d ~ L1 + L2 + L3 + L4", data=dflu[dflu.L1 > thr])
ssr = sum(float(np.sum(np.asarray(r.residuals()) ** 2)) for r in (ex8_12_low, ex8_12_high))
ex8_12_thr = scalars(threshold=thr, ssr=ssr)
print(thr, ex8_12_low.summary(), ex8_12_high.summary(), sep="\n")
