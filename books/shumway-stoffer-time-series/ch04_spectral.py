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
# # Chapter 4 — Spectral analysis and filtering
#
# Shumway and Stoffer (5th ed.), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `mvspec(x)` | Mata port of `mvspec` (below) | `sp.periodogram(x, method="raw", taper=0, fast=True)` |
# | `mvspec(x, spans=c(7,7), taper=.5)` | the same, with the modified Daniell kernel | `sp.periodogram(x, method="smoothed", spans=[7, 7], taper=.5, fast=True)` |
# | `mvspec(x, kernel=kernel("daniell", 4))` | the same, with flat Daniell weights | `sp.periodogram(x, method="smoothed", spans=9, kernel="daniell", taper=0, fast=True)` |
# | `spec.ic(x)`, `spec.ic(x, BIC=TRUE)` | Levinson–Durbin in Mata on the detrended series | `sp.periodogram(xd, method="ar", max_order=K, ic="aic" \| "bic")` |
# | `mvspec(cbind(x, y), kernel=kernel("daniell", 9))` | the Mata port for two series, squared coherence | `sp.cross_spectrum(x, y, spans=19, kernel="daniell", taper=0, fast=True)` |
# | `Mod(fft(x))^2/n` | the same, without detrending | `sp.periodogram(x, method="raw", taper=0, detrend="none")` |
# | `sarima(R, 1,0,0, xreg=X)` | `arima R X, ar(1)` | `sp.arima(R, order=(1, 0, 0), exog=X)` |
#
# **The periodogram.** `mvspec` (astsa's version of `spec.pgram`) removes a
# linear trend, applies a split cosine taper (none by default), pads the
# series with zeros to a length with no prime factors above 5
# (`fast=TRUE`), divides $|d(\omega_k)|^2$ by the original length *and by
# the frequency of the series* (12 for monthly data), replaces frequency 0
# by the mean of its neighbours, and smooths circularly. `sp.periodogram`
# does the same with `taper=0, fast=True` but reads a plain array, which
# has frequency 1. Below, its spectrum is divided by the series' frequency
# and its frequencies are multiplied by it. Stata has `pergram`, which
# neither detrends, pads nor smooths, so the do-file reproduces `mvspec`
# in Mata. Each example exports the whole spectrum and its degrees of
# freedom.
#
# Left out: pictures (4.1, the aliasing figure, 4.4, 4.9, 4.17, 4.20,
# 4.26) and astsa's `LagReg` and `SigExtract` (Examples 4.28–4.29; no
# StatsPAI function; the regression that ends Example 4.28 is here).
#
# Original code for this chapter:
# [`textRcode.md`, Chapter 4](original/textRcode.md#chapter-4)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import chi2
from scipy.stats import f as f_dist

from ss_data import series
from ssfit import Fit, arima_fit, join, scalars, vector


def spec_fit(r, xfreq=1.0) -> Fit:
    """The spectrum on R's scale (divided by the series' frequency), then its df."""
    return join(vector("s", r.table["spectrum"].to_numpy() / xfreq), scalars(df=r.df))


# %% [markdown]
# ## Example 4.2 — The scaled periodogram
#
# ```r
# x1 = 2*cos(2*pi*1:100*6/100)  + 3*sin(2*pi*1:100*6/100)
# x2 = 4*cos(2*pi*1:100*10/100) + 5*sin(2*pi*1:100*10/100)
# x3 = 6*cos(2*pi*1:100*40/100) + 7*sin(2*pi*1:100*40/100)
# x  = x1 + x2 + x3
# P = (4/100)*Mod(fft(x)/sqrt(100))^2
# ```
# $P(\omega)$ is $(4/n) I(\omega)$: 13, 41 and 85 at $\omega$ = 6, 10 and
# 40 /100, and zero elsewhere.

# %%
t = np.arange(1, 101)
x = sum(a * np.cos(2 * np.pi * t * w / 100) + b * np.sin(2 * np.pi * t * w / 100)
        for a, b, w in [(2, 3, 6), (4, 5, 10), (6, 7, 40)])
r42 = sp.periodogram(x, method="raw", taper=0, detrend="none")
ex4_2 = vector("P", 4 / 100 * r42.table["spectrum"].to_numpy())
print(ex4_2.params.iloc[[5, 9, 39]])

# %% [markdown]
# ## Example 4.5 — The star magnitudes
#
# ```r
# Pstar = mvspec(star)
# Pstar$details[19:26,]
# ```

# %%
r45 = sp.periodogram(series("star").to_numpy(), method="raw", taper=0, fast=True)
ex4_5 = spec_fit(r45)
print(r45.table.iloc[18:26, :4])  # the 29-day (.0345) and 24-day (.0417) peaks

# %% [markdown]
# ## Example 4.12 — The periodogram of 1, 2, 3, 2, 1
#
# ```r
# Mod(fft(x))^2/5
# ( Izero = 5*mean(x)^2 )
# ```

# %%
x412 = np.array([1.0, 2, 3, 2, 1])
r412 = sp.periodogram(x412, method="raw", taper=0, detrend="none")
ex4_12 = join(vector("I", r412.table["spectrum"].to_numpy()), scalars(Izero=5 * x412.mean() ** 2))
print(ex4_12.params)  # book: 1.3708, .0292; 16.2

# %% [markdown]
# ## Example 4.15 — The periodogram of the SOI
#
# ```r
# P = mvspec(ENSO, lowess=TRUE)
# c(2*P$spec[18]/qchisq(.975, 2),  2*P$spec[18]/qchisq(.025, 2))
# ```
# The SOI is monthly and has 862 observations, so `mvspec` pads it to 864
# and frequency 18/864 per month is 0.25 cycles per year (the El Niño
# cycle). The book passes `lowess=TRUE`, which removes a lowess trend
# instead of a straight line; StatsPAI and the do-file remove a line, so
# the values are those of `mvspec(ENSO)`: .2682 with the interval .0727 to
# 10.59 (the book, with the lowess trend: .2741, .0743 to 10.83). The same
# holds for Examples 4.18 and 4.19.

# %%
enso = series("ENSO").to_numpy()
r415 = sp.periodogram(enso, method="raw", taper=0, fast=True)
ex4_15 = spec_fit(r415, 12)
s18 = r415.table["spectrum"].iloc[17] / 12
ex4_15_ci = scalars(spec=s18, lower=2 * s18 / chi2.ppf(.975, 2), upper=2 * s18 / chi2.ppf(.025, 2))
print(ex4_15_ci.params)

# %% [markdown]
# ## Examples 4.18 and 4.19 — Smoothed and tapered SOI spectra
#
# ```r
# ENSO.sm = mvspec(ENSO, spans=c(7,7))
# ## Bandwidth: 0.128 | Degrees of Freedom: 18.42 | split taper: 0%
# mvspec(ENSO, spans=c(7,7,7), taper=.5)
# s0 = mvspec(ENSO, spans=c(7,7,7), plot=FALSE)
# ```

# %%
ex4_18 = spec_fit(sp.periodogram(enso, method="smoothed", spans=[7, 7], taper=0, fast=True), 12)
ex4_19 = spec_fit(sp.periodogram(enso, method="smoothed", spans=[7, 7, 7], taper=.5, fast=True), 12)
ex4_19_notaper = spec_fit(sp.periodogram(enso, method="smoothed", spans=[7, 7, 7], taper=0, fast=True), 12)
print(ex4_18.params.iloc[[17, -1]], ex4_19.params.iloc[[17, -1]], sep="\n")

# %% [markdown]
# ## Example 4.16 — The averaged periodogram of the SOI (flat Daniell, L = 9)
#
# ```r
# kd = kernel("daniell", 4)  # nine 1/9s
# ENSO.av = mvspec(ENSO, lowess=TRUE, kernel=kd)
# ##  Bandwidth: 0.125 | Degrees of Freedom: 17.96 | split taper: 0%
# ```
# `kernel("daniell", 4)` gives equal weights to nine frequencies:
# `spans=9, kernel="daniell"`. As in Example 4.15, a straight line is
# removed instead of the book's lowess trend.

# %%
r416 = sp.periodogram(enso, method="smoothed", spans=9, kernel="daniell", taper=0, fast=True)
ex4_16 = spec_fit(r416, 12)
print(f"df {r416.df:.2f}")

# %% [markdown]
# ## Example 4.21 — Earthquake and explosion spectra
#
# ```r
# mvspec(ts(scale(EQ5), freq=40), spans=c(21,21), taper=.1)
# mvspec(ts(scale(EXP6), freq=40), spans=c(21,21), taper=.1)
# #  Bandwidth: 0.587 | Degrees of Freedom: 53.88 | split taper: 10%
# ```

# %%
def scaled(name):
    v = series(name).to_numpy()
    return (v - v.mean()) / v.std(ddof=1)


ex4_21_eq5 = spec_fit(sp.periodogram(scaled("EQ5"), method="smoothed", spans=[21, 21], taper=.1, fast=True), 40)
ex4_21_exp6 = spec_fit(sp.periodogram(scaled("EXP6"), method="smoothed", spans=[21, 21], taper=.1, fast=True), 40)
print(ex4_21_eq5.params.iloc[-1])

# %% [markdown]
# ## Example 4.28 — Recruitment on lagged SOI
#
# ```r
# fish = ts.intersect(R=rec, RL1=lag(rec,-1), SL5=lag(soi,-5), dframe=TRUE)
# (u = lm(R~ RL1 + SL5, data=fish, na.action=NULL))
# acf2(resid(u))
# sarima(fish$R, 1, 0, 0, xreg=fish[,2:3])
# ```

# %%
fish = pd.DataFrame({"R": series("rec").to_numpy(), "S": series("soi").to_numpy()})
fish["RL1"], fish["SL5"] = fish.R.shift(1), fish.S.shift(5)
fish = fish.dropna().reset_index(drop=True)
ex4_28_ols = sp.regress("R ~ RL1 + SL5", data=fish)
ex4_28 = arima_fit(sp.arima(fish.R.to_numpy(), order=(1, 0, 0), exog=fish[["RL1", "SL5"]].to_numpy()),
                   exog=["x1", "x2"])
print(ex4_28_ols.summary(), ex4_28.summary(), sep="\n")

# %% [markdown]
# ## Example 4.22 — Parametric (AR) spectral estimation of the SOI
#
# ```r
# spec.ic(ENSO, lowess=TRUE)
# ```
# `spec.ic` detrends the series, fits Yule–Walker autoregressions of orders
# 0 to $\lceil .1 n\rceil = 87$ and keeps the one with the smallest AIC (or,
# with `BIC=TRUE`, BIC). Here a straight line is removed (the book: a lowess
# trend); `sp.periodogram(method="ar", ic=...)` chooses the order on the
# detrended series. The AIC spectrum is compared at 500 frequencies.

# %%
n = len(enso)
K = int(np.ceil(.1 * n))
xd = np.asarray(sp.regress("y ~ t", data=pd.DataFrame({"y": enso, "t": np.arange(1, n + 1)})).residuals())
r_aic = sp.periodogram(xd, method="ar", max_order=K)
r_bic = sp.periodogram(xd, method="ar", max_order=K, ic="bic")
ex4_22_order = scalars(aic=r_aic.order, bic=r_bic.order)
ex4_22_aic = Fit(*(lambda v: (pd.Series(v, index=[f"s{k}" for k in range(1, len(v) + 1)]),
                              pd.Series(0.0, index=[f"s{k}" for k in range(1, len(v) + 1)])))(
    r_aic.table["spectrum"].to_numpy() / 12))
print(ex4_22_order.params)

# %% [markdown]
# ## Example 4.25 — Squared coherence of SOI and Recruitment
#
# ```r
# sr = mvspec(cbind(soi,rec), kernel=kernel("daniell",9), plot.type='coh')
# f = qf(.999, 2, sr$df-2)
# abline(h = f/(18+f), col=8)
# ```
# `kernel("daniell", 9)` gives equal weights to 19 frequencies. The squared
# coherence at the 240 Fourier frequencies and the degrees of freedom are
# compared; Stata has no cross-spectrum, so the do-file extends the Mata port
# of `mvspec` to two series. The 0.1% threshold is printed, not compared: the
# book's F/(18 + F) takes L = 19, `coherence_threshold` takes L = df/2, which
# padding from 453 to 480 observations makes 17.9.

# %%
soi, rec = series("soi").to_numpy(), series("rec").to_numpy()
coh425 = sp.cross_spectrum(soi, rec, spans=19, kernel="daniell", taper=0, fast=True, frequency=12)
ex4_25 = join(vector("coh", coh425.table["coherence"]), scalars(df=coh425.df))
F = f_dist.ppf(.999, 2, coh425.df - 2)
print(f"df = {coh425.df:.4f}; C = {coh425.coherence_threshold(0.001):.4f} (L = df/2), "
      f"{F / (18 + F):.4f} (the book's L = 19)")
