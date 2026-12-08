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
#
# **TSA's periodogram.** TSA's `periodogram()` calls its own `spec()`, whose
# defaults differ from R's `spectrum()`: no taper, no detrending, the mean
# removed. It doubles the estimate (the value at frequency 1/2 excepted), so
# that it is the book's $I(f) = n(\hat A_f^2 + \hat B_f^2)/2$. Stata's
# `pergram` uses yet another scale and shows no numbers, so the do-file uses
# the Mata port of `spec.pgram` written for the Shumway–Stoffer port.
#
# Not covered: the theoretical ARMA spectra (`ARMAspec`, Exhibits 13.9–13.17;
# StatsPAI 1.47.0 has no such function), the periodogram of a random sum of
# cosines (Exhibit 13.3) and of a simulated AR(1) (Exhibit 13.18; R draws),
# the Monte Carlo study of the periodogram's sampling distribution
# (Exhibits 13.19–13.22) and the plots.
#
# Original code for this chapter: [`chap13.R`](original/chap13.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import series, sim_path
from tsafit import vector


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
