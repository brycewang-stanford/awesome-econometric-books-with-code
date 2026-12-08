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
# # Chapter 2 — Correlation and stationary time series
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `acf1(x, K)` | `corrgram x, lags(K)` | `sp.corrgram(x, lags=K)["AC"]` |
# | `ccf2(x, y, K)` = `ccf(x, y)`: $\operatorname{cor}(x_{t+k}, y_t)$ | `xcorr x y, lags(K)` at lag $-k$ | `sp.xcorr(x, y, lags=K)` |
# | `detrend(y)` | `regress y t`, `predict, residuals` | `sp.regress("y ~ t")` residuals |
#
# `acf1` shows $\lceil 10 + \sqrt n\rceil$ lags when $n > 59$ and
# $\lfloor 6 \log_{10} n\rfloor$ otherwise; `ccf2` shows
# $\lceil 10 + \sqrt n\rceil$ lags when $n > 49$.
#
# **Simulations.** The gamma draws, coin tosses and noise are drawn in NumPy
# with the book's seed numbers and written to CSV; the do-file reads the
# same draws, so the comparison is exact (R's generator gives the book's
# numbers, which differ).
#
# **Not covered.** The plots (`tsplot`, `QQnorm`, the lag scatterplots).
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 2](original/Rcode.md#L198-L298)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsda_data import series, sim_path
from tsdafit import Fit, acf_fit, ccf_fit, scalars


def save(name, **cols):
    pd.DataFrame(cols).to_csv(sim_path(name), index=False, float_format="%.17g")


soi, rec = series("soi").to_numpy(), series("rec").to_numpy()

# %% [markdown]
# ## Example 2.27 — The SOI autocorrelations
#
# ```r
# ( r = round( acf1(soi, 6, plot=FALSE), 2) )  # .60 .37 .21 .05 -.11 -.19
# ```

# %%
ex2_27_acf = acf_fit(soi, 6)
print(ex2_27_acf.params.round(2))

# %% [markdown]
# ## Large-sample distribution of the ACF
#
# ```r
# set.seed(101010)
# ACF = replicate(1000, acf1(rgamma(100, shape=4), plot=FALSE))  # H = 20
# round(c(mean(ACF), sd(ACF)), 3)  # -.010 .098
# ```
# For white noise the sample ACF is approximately $N(-1/n, 1/n)$:
# mean $-.01$ and sd $.1$.

# %%
rng = np.random.default_rng(101010)
g = rng.gamma(4.0, size=(1000, 100))
save("sec2_1_gamma", rep=np.repeat(np.arange(1, 1001), 100), x=g.ravel())
ACF = np.vstack([sp.corrgram(row, lags=20)["AC"].to_numpy() for row in g])
sec2_1_large_sample = scalars(mean=ACF.mean(), sd=ACF.std(ddof=1))
print(sec2_1_large_sample.params.round(3))

# %% [markdown]
# ## Example 2.29 — A moving average of coin tosses
#
# ```r
# set.seed(101011)
# x    = sample(c(-2,2), 101, replace=TRUE)
# y100 = 5 + filter(x, sides=1, filter=c(1,-.5))[-1]   # 5 + x_t - .5 x_{t-1}
# y10  = y100[1:10]
# round( acf1(y10, 4, plot=FALSE), 2)
# round( acf1(y100, 4, plot=FALSE), 2)
# ```
# The theoretical $\rho(1)$ is $-.5/(1 + .25) = -.4$, and zero beyond.

# %%
rng = np.random.default_rng(101011)
x = rng.choice([-2.0, 2.0], size=101)
y100 = 5 + x[1:] - 0.5 * x[:-1]
save("ex2_29", y=y100)
ex2_29_y10 = acf_fit(y100[:10], 4)
ex2_29_y100 = acf_fit(y100, 4)
print(ex2_29_y10.params.round(2), ex2_29_y100.params.round(2), sep="\n")

# %% [markdown]
# ## Example 2.32 — $x$ leads $y$ by five periods
#
# ```r
# x = cos(2*pi*.1*1:100) + rnorm(100)
# y = lag(x,-5) + rnorm(100)
# ccf2(y, x)
# ```
# `lag(x, -5)` moves $x$ five periods later, so on the 95 common time points
# $y_t = x_{t-5} + \text{noise}$, and the CCF peaks at lag $+5$ ($x$ leads).

# %%
rng = np.random.default_rng(232)
t = np.arange(1, 101)
x = np.cos(2 * np.pi * 0.1 * t) + rng.standard_normal(100)
e = rng.standard_normal(100)
xx, yy = x[5:], x[:95] + e[:95]                  # times 6..100
save("ex2_32", x=xx, y=yy)
ex2_32_ccf = ccf_fit(yy, xx, 20)                 # ceiling(10 + sqrt(95)) = 20
print(ex2_32_ccf.params.idxmax(), ex2_32_ccf.params.max().round(2))

# %% [markdown]
# ## Example 2.33 — SOI and Recruitment
#
# ```r
# acf1(soi, 48); acf1(rec, 48); ccf2(soi, rec, 48)
# ```
# The CCF peaks (negatively) at lag $-6$: the SOI leads Recruitment by
# six months.

# %%
ex2_33_soi = acf_fit(soi, 48)
ex2_33_rec = acf_fit(rec, 48)
ex2_33_ccf = ccf_fit(soi, rec, 48)
print(ex2_33_ccf.params.idxmin(), ex2_33_ccf.params.min().round(2))

# %% [markdown]
# ## Example 2.34 — Spurious cross-correlation of two trending series
#
# ```r
# set.seed(90210)
# num = 250; t = 1:num
# X = .01*t + rnorm(num,0,2)
# Y = .01*t + rnorm(num)
# ccf2(X, Y)
# ccf2(X, detrend(Y))
# ```
# $X$ and $Y$ are independent apart from their trends; removing the trend
# from $Y$ removes the spurious correlation.

# %%
rng = np.random.default_rng(90210)
t = np.arange(1, 251)
X = 0.01 * t + rng.normal(0, 2, 250)
Y = 0.01 * t + rng.standard_normal(250)
save("ex2_34", X=X, Y=Y)
Yd = np.asarray(sp.regress("Y ~ t", data=pd.DataFrame({"Y": Y, "t": t})).residuals())
ex2_34_ccf = ccf_fit(X, Y, 26)                   # ceiling(10 + sqrt(250)) = 26
ex2_34_detrend = ccf_fit(X, Yd, 26)
print(ex2_34_ccf.params.abs().max().round(3), ex2_34_detrend.params.abs().max().round(3))
