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
# # Chapter 6 — Spectral analysis
#
# Hamilton, *Time Series Analysis* (1994), Chapter 6: the sample spectrum of
# the Federal Reserve Board index of manufacturing production, not
# seasonally adjusted, 1947:1–1989:11 (Figures 6.3–6.6, pp. 167–171), as
# RcompHam94's `p167.R` computes it, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `s.Y.omega`: (1/2π)[γ̂₀ + 2 Σ γ̂ⱼ cos(ωj)] over all T − 1 autocovariances [6.2.5] | `sp.periodogram(x, method="raw", taper=0, detrend="mean", scale="radians")` | Mata port of `spec.pgram` ([`stata/ham_mvspec.do`](stata/ham_mvspec.do)), demeaned, untapered, divided by 2π |
# | `s.Y.omega.Bartlett`, q = 12 [6.3.15] | `sp.periodogram(x, method="lagwindow", window="bartlett", window_lags=12, taper=0, detrend="mean", scale="radians")` | [6.3.15] in Mata from the sample autocovariances |
# | `spectrum(x, span=10)` and the like | `sp.periodogram(x, method="smoothed", spans=10, taper=0.1, fast=True)` | the same Mata port with `spans(10) taper(0.1)` |
#
# **The sample spectrum.** Hamilton's [6.2.5] with all T − 1 sample
# autocovariances is the periodogram of the demeaned series divided by 2π,
# evaluated at ωⱼ = 2πj/T, j = 1, …, (T − 1)/2. T = 515 months, so
# j = 1, …, 257, the frequencies `sp.periodogram` returns.
#
# **`spectrum()`.** R's `spectrum(x, span=s)` is `spec.pgram` with a
# modified Daniell kernel of half-width s %/% 2, a 10% split cosine taper,
# a fitted line removed and the series padded to a length with no prime
# factor above 5 (`fast=TRUE`): 540 for the level, so the frequencies are
# j/540 and not the Fourier frequencies of the sample. The spectrum is per
# cycle (R's scale), not per radian. Stata has no smoothed periodogram
# (`pergram` gives the raw log periodogram only), so the do-file uses a Mata
# port of `spec.pgram`.
#
# **Bartlett window.** `sp.periodogram(method="lagwindow")` evaluates the
# lag-window estimate on its own grid of 500 frequencies, ω = πk/499,
# k = 0, …, 499, not at the Fourier frequencies 2πj/T where `p167.R`
# evaluates it; the estimate is the same function of ω, so both sides are
# compared on StatsPAI's grid. Stata has no lag-window spectral estimator:
# the do-file evaluates [6.3.15] in Mata from the sample autocovariances.
#
# **Not covered.** The plots.
#
# Original code for this chapter:
# [`p167.R`](original/RcompHam94/demo/p167.R), explained in
# [`p167.H`](original/RcompHam94/doc/p167.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import join, scalars, vector

ip = read("indprod")
month = pd.to_datetime(ip.Month, unit="D")
raw = ip.IPMFG6[(month >= "1947-01-01") & (month <= "1989-11-01")].to_numpy()
logdiff = 100 * np.diff(np.log(raw))
yeardiff = 100 * (np.log(raw[12:]) - np.log(raw[:-12]))
T = len(raw)
print(T, len(logdiff), len(yeardiff))


def spec_fit(r):
    """The spectrum, then its degrees of freedom."""
    return join(vector("s", r.table["spectrum"].to_numpy()), scalars(df=r.df))


# %% [markdown]
# ## The sample spectrum of the level, Figure 6.4 ([6.2.5])
#
# ```r
# acf.covariance <- acf(values, lag.max = T - 1, type = "covariance", demean = TRUE)
# sapply(2 * pi / T * 1:((T - 1)/2), s.Y.omega, as.vector(acf.covariance$acf))
# ```
#
# Stata: `pspec IPMFG6, taper(0) demean nofast scale(1/(2π))` (the Mata port)

# %%
r_raw = sp.periodogram(raw, method="raw", taper=0, detrend="mean", scale="radians")
ex6_167_raw = spec_fit(r_raw)

# the same ordinates from the autocovariances, as p167.R computes them
xc = raw - raw.mean()
gam = np.array([xc[k:] @ xc[:T - k] / T for k in range(T)])
omega = 2 * np.pi / T * np.arange(1, (T - 1) // 2 + 1)
s_acov = np.array([(gam[0] + 2 * gam[1:] @ np.cos(np.arange(1, T) * w)) / (2 * np.pi) for w in omega])
print("largest relative difference from [6.2.5]:",
      np.max(np.abs(s_acov / r_raw.table["spectrum"].to_numpy() - 1)))
print(r_raw.table[["freq", "omega", "spectrum"]].head(8))

# %% [markdown]
# ## Bartlett-window estimates of growth and yearly growth, Figures 6.5 and 6.6 ([6.3.15], q = 12)
#
# ```r
# s.Y.omega.Bartlett <- function(omega, gammas, params)
#   1/(2*pi) * (gammas[[1]] + 2*sum((1 - 1:params/(params+1)) * gammas[2:(params+1)] * cos(1:params*omega)))
# ```
#
#
# Stata: [6.3.15] in Mata at the same 500 frequencies (`pbartlett` in the do-file)


# %%
def bartlett(x, q=12):
    r = sp.periodogram(x, method="lagwindow", window="bartlett", window_lags=q, taper=0, detrend="mean",
                       scale="radians")
    return vector("s", r.table["spectrum"].to_numpy())


ex6_167_bartlett_growth = bartlett(logdiff)
ex6_167_bartlett_year = bartlett(yeardiff)
print(ex6_167_bartlett_growth.params.head(8).round(4), ex6_167_bartlett_year.params.head(8).round(4), sep="\n")

# %% [markdown]
# ## `spectrum()` with modified Daniell smoothing
#
# ```r
# sp  <- spectrum(raw.data, span=10)
# sp2 <- spectrum(100*diff(log(raw.data)), span=6)
# sp3 <- spectrum(100*diff(log(raw.data), lag=12), span=20)
# ```
#
# Stata: `pspec x, spans(10) taper(0.1)` and the like (the Mata port)

# %%
ex6_167_daniell_level = spec_fit(sp.periodogram(raw, method="smoothed", spans=10, taper=0.1, fast=True))
ex6_167_daniell_growth = spec_fit(sp.periodogram(logdiff, method="smoothed", spans=6, taper=0.1, fast=True))
ex6_167_daniell_year = spec_fit(sp.periodogram(yeardiff, method="smoothed", spans=20, taper=0.1, fast=True))
for f in (ex6_167_daniell_level, ex6_167_daniell_growth, ex6_167_daniell_year):
    print(len(f.params) - 1, "frequencies, df =", round(f.params["df"], 4))
