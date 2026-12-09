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
# # Chapter 13 — Introduction to spectral analysis
#
# Cryer and Chan (2nd ed.), Chapter 13, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `periodogram(y)` | Mata port of `spec.pgram` (`stata/tsa_mvspec.do`), doubled | `2 * sp.periodogram(y, method="raw", taper=0, detrend="mean", fast=True)` |
# | `ARMAspec(model=list(ar=, ma=))` | `psdensity, pspectrum` after `arima` held at the parameters, times $2\pi$ | `sp.arma_spectrum(ar=, ma=)` |
#
# **TSA's periodogram.** TSA's `periodogram()` calls its own `spec()`, whose
# defaults differ from R's `spectrum()`: no taper, no detrending, the mean
# removed. It doubles the estimate (the value at frequency 1/2 excepted), so
# that it is the book's $I(f) = n(\hat A_f^2 + \hat B_f^2)/2$. Stata's
# `pergram` uses yet another scale and shows no numbers, so the do-file uses
# the Mata port of `spec.pgram` written for the Shumway–Stoffer port.
#
# **ARMA spectra.** TSA's `ARMAspec` gives $\sigma^2 |\theta(e^{-2\pi i f})|^2
# / |\phi(e^{-2\pi i f})|^2$ with $\sigma^2 = 1$ at 500 frequencies from 0 to
# 1/2, as `sp.arma_spectrum`. Stata's `psdensity, pspectrum` after an `arima`
# held at the book's parameters (`armaat` in
# [`stata/tsa_setup.do`](stata/tsa_setup.do)) is the same spectrum per radian,
# at $\omega = 2\pi f$: the do-file multiplies it by $2\pi$. R writes the MA
# terms with a plus sign, the book with a minus sign (`ma=-theta`). The
# seasonal AR of Exhibit 13.18 has `peroid=12`, a typo, in the authors'
# script; the period is 12.
#
# Not covered: the periodogram of a random sum of cosines (Exhibit 13.3) and
# of a simulated AR(1) (R draws), the Monte Carlo study of the periodogram's
# sampling distribution (Exhibits 13.21–13.26) and the plots.
#
# Original code for this chapter: [`chap13.R`](original/chap13.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import series, sim_path
from tsafit import vector


def arma_spec(ar=None, ma=None):
    """TSA's ARMAspec (sigma^2 = 1) at 500 frequencies from 0 to 1/2: terms s1..s500."""
    return vector("s", sp.arma_spectrum(ar=ar, ma=ma, n_freq=500)["spectrum"].to_numpy())


def tsa_periodogram(x):
    """TSA's periodogram(): twice spec.pgram(taper=0, detrend=FALSE, demean=TRUE),
    the value at frequency 1/2 not doubled."""
    r = sp.periodogram(np.asarray(x, float), method="raw", taper=0, detrend="mean", fast=True)
    s = 2 * r.table["spectrum"].to_numpy(float)
    if np.isclose(r.table["freq"].to_numpy()[-1], 0.5):
        s[-1] /= 2
    return vector("P", s)


# %% [markdown]
# ## Exhibit 13.2 — Periodogram of the sum of two cosines
#
# ```r
# t = 1:96; cos1 = cos(2*pi*t*4/96); cos2 = cos(2*pi*(t*14/96 + .3))
# y = 2*cos1 + 3*cos2; periodogram(y)
# ```

# %%
t = np.arange(1, 97)
y = 2 * np.cos(2 * np.pi * t * 4 / 96) + 3 * np.cos(2 * np.pi * (t * 14 / 96 + 0.3))
pd.DataFrame({"y": y}).to_csv(sim_path("ex13_2"), index=False, float_format="%.17g")
ex13_2_pgram = tsa_periodogram(y)
print(ex13_2_pgram.params.nlargest(2).to_string())   # n A^2 / 2: 192 at f = 4/96, 432 at f = 14/96

# %% [markdown]
# ## Exhibit 13.7 — Periodogram of the variable star
#
# ```r
# periodogram(star)
# ```

# %%
ex13_7_star = tsa_periodogram(series("star"))
print(ex13_7_star.params.nlargest(3).to_string())

# %% [markdown]
# ## Exhibits 13.9–13.19 — Spectral densities of MA, AR, ARMA and seasonal models
#
# ```r
# ARMAspec(model=list(ma=-0.9)); ARMAspec(model=list(ma=-c(1, -0.6)))
# ARMAspec(model=list(ar=0.9)); ARMAspec(model=list(ar=c(1.5, -.75)))
# ARMAspec(model=list(ar=0.5, ma=-0.8))
# ARMAspec(model=list(ar=.5, seasonal=list(sar=.9, period=12)))
# ARMAspec(model=list(ma=-.4, seasonal=list(sma=-.9, period=12)))
# ```

# %%
z10 = [0.0] * 10
ex13_9_ma1 = arma_spec(ma=[-0.9])
ex13_11_ma2 = arma_spec(ma=[-1.0, 0.6])
ex13_12_ar1 = arma_spec(ar=[0.9])
ex13_14_ar2 = arma_spec(ar=[1.5, -0.75])
ex13_17_arma11 = arma_spec(ar=[0.5], ma=[-0.8])
ex13_18_sar = arma_spec(ar=[0.5] + z10 + [0.9, -0.45])       # (1 - .5B)(1 - .9B^12)
ex13_19_sma = arma_spec(ma=[-0.4] + z10 + [-0.9, 0.36])      # (1 - .4B)(1 - .9B^12)
print(ex13_12_ar1.params.iloc[[0, 1, 499]].round(4).to_dict())
