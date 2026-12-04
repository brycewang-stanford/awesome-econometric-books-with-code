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
# # Chapter 1 — Characteristics of time series
#
# Shumway and Stoffer, *Time Series Analysis and Its Applications: With R
# Examples* (5th ed., 2025), Chapter 1, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The book's R
# code is in [`original/textRcode.md`](original/textRcode.md#chapter-1); the
# Stata reference run is
# [`stata/ch01.do`](stata/ch01.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `acf1(x, H)` | `corrgram x, lags(H)` | `sp.corrgram(x, lags=H)["AC"]` |
# | `ccf2(x, y, H)` | `xcorr x y, lags(H)` (lags reversed) | `sp.xcorr(x, y, lags=H).table` |
# | `detrend(y)` | `regress y t; predict, resid` | `sp.regress("y ~ t")` residuals |
#
# R's `ccf(x, y)` at lag $k$ is the correlation of $x_{t+k}$ with $y_t$, and
# so is `sp.xcorr`; Stata's `xcorr x y` reports it at lag $-k$.
#
# The examples that only draw a picture (1.1–1.8, 1.10–1.13, 1.31) are left
# out, as are the two-dimensional ACF of Example 1.32 and the linear
# congruential generators at the end of the chapter. Where the book draws
# random numbers, NumPy draws them here and the do-file reads the same draws
# (`<cache>/sim/`), so the two programs see the same data; the numbers differ
# from the book's, which come from R's generator.

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ss_data import series, sim_path
from ssfit import acf_fit, ccf_fit, scalars

soi, rec = series("soi"), series("rec")

# %% [markdown]
# ## Example 1.26 — Sample ACF of the SOI
#
# ```r
# (r = format(acf1(soi, 6, plot=FALSE), digits=2))
# ```
# ```stata
# corrgram soi, lags(6)
# ```

# %%
ex1_26 = acf_fit(soi, 6)
print(ex1_26.params.round(4).to_string())  # book: .60 .37 .21 .05 -.11 -.19

# %% [markdown]
# ## Property 1.2 — The sample ACF of white noise
#
# 1000 samples of 100 standard normal (then gamma) draws; the mean and
# standard deviation of their sample autocorrelations at lags 1–20 (`acf1`'s
# default, $10 + \sqrt{n}$) should be near 0 and $1/\sqrt{n} = 0.1$.

# %%
rng = np.random.default_rng(12021)
norm = rng.standard_normal((100, 1000))
gam = rng.gamma(4.0, size=(100, 1000))
pd.DataFrame(norm).to_csv(sim_path("prop12_norm"), index=False, header=[f"v{j}" for j in range(1, 1001)],
                          float_format="%.17g")
pd.DataFrame(gam).to_csv(sim_path("prop12_gamma"), index=False, header=[f"v{j}" for j in range(1, 1001)],
                         float_format="%.17g")


def acf_draws(m):
    return np.concatenate([sp.corrgram(m[:, j], lags=20)["AC"].to_numpy() for j in range(m.shape[1])])


a_norm, a_gam = acf_draws(norm), acf_draws(gam)
sec1_2_white = scalars(mean_norm=a_norm.mean(), sd_norm=a_norm.std(ddof=1),
                      mean_gamma=a_gam.mean(), sd_gamma=a_gam.std(ddof=1))
print(sec1_2_white.params.round(3).to_string())

# %% [markdown]
# ## Example 1.27 — The ACF of a moving average of coin tosses
#
# $y_t = 5 + x_t - 0.5 x_{t-1}$ with $x_t = \pm 2$; the sample ACF of the
# first 10 values and of all 100 (the theoretical $\rho(1) = -0.4$).
#
# ```r
# x    = sample(c(-2,2), 101, replace=TRUE)
# y100 = 5 + filter(x, sides=1, filter=c(1,-.5))[-1]
# round( acf1(y10, 4, plot=FALSE), 2)
# round( acf1(y100, 4, plot=FALSE), 2)
# ```

# %%
coin = rng.choice([-2.0, 2.0], size=101)
pd.DataFrame({"x": coin}).to_csv(sim_path("coin"), index=False, float_format="%.17g")
y100 = 5 + coin[1:] - 0.5 * coin[:-1]
ex1_27_y10 = acf_fit(y100[:10], 4)
ex1_27_y100 = acf_fit(y100, 4)
print(ex1_27_y10.params.round(2).to_string(), ex1_27_y100.params.round(2).to_string(), sep="\n")

# %% [markdown]
# ## Example 1.29 — ACF of the SOI and Recruitment, and their CCF
#
# ```r
# acf1(soi, 48); acf1(rec, 48); ccf2(soi, rec, 48)
# ```
# ```stata
# corrgram soi, lags(48)
# corrgram rec, lags(48)
# xcorr soi rec, lags(48)
# ```

# %%
ex1_29_soi = acf_fit(soi, 48)
ex1_29_rec = acf_fit(rec, 48)
ex1_29_ccf = ccf_fit(soi, rec, 48)
print(ex1_29_ccf.params.loc[["m6", "m5", "l0", "p6"]].round(4).to_string())  # strongest at lag -6

# %% [markdown]
# ## Example 1.30 — Prewhitening and cross correlation
#
# Two independent series with linear trends are spuriously cross
# correlated; after detrending one of them the CCF is flat.
#
# ```r
# t = 1:250; X = .02*t + rnorm(250,0,2); Y = .01*t + rnorm(250)
# ccf2(X, Y); ccf2(X, detrend(Y))
# ```

# %%
t = np.arange(1, 251, dtype=float)
e1, e2 = rng.standard_normal(250), rng.standard_normal(250)
pd.DataFrame({"t": t, "e1": e1, "e2": e2}).to_csv(sim_path("ex1_30"), index=False, float_format="%.17g")
X = 0.02 * t + 2 * e1
Y = 0.01 * t + e2
d = pd.DataFrame({"t": t, "Y": Y})
dY = sp.regress("Y ~ t", data=d).residuals()
ex1_30_xy = ccf_fit(X, Y, 20)
ex1_30_xdy = ccf_fit(X, np.asarray(dY), 20)
print(ex1_30_xy.params.iloc[18:23].round(3).to_string(), ex1_30_xdy.params.iloc[18:23].round(3).to_string(), sep="\n")
