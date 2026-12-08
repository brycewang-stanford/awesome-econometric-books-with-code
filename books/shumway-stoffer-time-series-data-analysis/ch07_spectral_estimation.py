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
# # Chapter 7 — Spectral estimation
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `mvspec(x)` | Mata port of `mvspec` ([`stata/tsda_mvspec.do`](stata/tsda_mvspec.do)) | `sp.periodogram(x, method="raw", taper=0, fast=True)` |
# | `mvspec(x, spans=c(7,7), taper=.1)` | the same, with modified Daniell kernels | `sp.periodogram(x, method="smoothed", spans=[7, 7], taper=.1, fast=True)` |
# | `spec.ic(x)`, `spec.ic(x, BIC=TRUE)` | Levinson–Durbin in Mata on the detrended series | `sp.periodogram(xd, method="ar", max_order=46)`; BIC from the innovation variances |
#
# `mvspec` detrends linearly, does not taper by default, pads to a length
# with no prime factor above 5 (`fast`), and divides the spectrum by the
# series' frequency (12 for the monthly `soi` and `rec`); StatsPAI's
# spectrum is divided by the same number here. The bandwidth is reported in
# cycles per year, as in the book.
#
# **Not covered.** The squared coherence of SOI and Recruitment
# (Example 7.13): StatsPAI 1.47 has no cross-spectrum or coherence, and no
# flat Daniell kernel. The "periodogram is bad" illustration with
# `rnorm(1000)` (a picture). The plots, including the kernel weights of
# Example 7.7 and the tapers of Example 7.8.
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 7](original/Rcode.md#L1153-L1342)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsda_data import series
from tsdafit import scalars, spec_fit

soi, rec = series("soi").to_numpy(), series("rec").to_numpy()


# %% [markdown]
# ## Example 7.4 — Periodograms of SOI and Recruitment
#
# ```r
# mvspec(soi); mvspec(rec)
# ```
# The peaks are at one cycle per year and at about one cycle every four
# years (frequency 1/4 per year), the El Niño cycle.

# %%
r_soi = sp.periodogram(soi, method="raw", taper=0, fast=True)
ex7_4_soi = spec_fit(r_soi, 12)
ex7_4_rec = spec_fit(sp.periodogram(rec, method="raw", taper=0, fast=True), 12)
top = r_soi.table.assign(freq=12 * r_soi.table.freq).nlargest(2, "spectrum")
print(top[["freq", "spectrum"]].assign(spectrum=top.spectrum / 12))

# %% [markdown]
# ## Example 7.5 — Averaged periodograms (modified Daniell, $L = 9$)
#
# ```r
# soi_ave = mvspec(soi, spans=9)
# rec_ave = mvspec(rec, spans=9)
# ```

# %%
ex7_5_soi = spec_fit(sp.periodogram(soi, method="smoothed", spans=9, taper=0, fast=True), 12)
ex7_5_rec = spec_fit(sp.periodogram(rec, method="smoothed", spans=9, taper=0, fast=True), 12)
print(ex7_5_soi.params["df"])  # 2 / sum(h_k^2) = 17.07, times 453/480 for the padding

# %% [markdown]
# ## Example 7.6 — A sawtooth signal
#
# ```r
# y = ts(100:1 %% 20, freq=20)
# mvspec(y)
# ```
# A period of 20 points has harmonics at 1, 2, 3, ... cycles per 20 points.

# %%
saw = (np.arange(100, 0, -1) % 20).astype(float)
ex7_6 = spec_fit(sp.periodogram(saw, method="raw", taper=0, fast=True), 20)

# %% [markdown]
# ## Example 7.7 — Smoothed spectra, $\text{mDaniell}(7,7)$ with a 10% taper
#
# ```r
# sois = mvspec(soi, spans=c(7,7), taper=.1)
# recs = mvspec(rec, spans=c(7,7), taper=.1)
# sois$details[1:45,]; sois$df; sois$bandwidth
# ```

# %%
s77 = sp.periodogram(soi, method="smoothed", spans=[7, 7], taper=0.1, fast=True)
ex7_7_soi = spec_fit(s77, 12)
ex7_7_rec = spec_fit(sp.periodogram(rec, method="smoothed", spans=[7, 7], taper=0.1, fast=True), 12)
ex7_7_bw = scalars(bandwidth=12 * s77.bandwidth)
print(ex7_7_soi.params["df"], ex7_7_bw.params["bandwidth"])

# %% [markdown]
# ## Example 7.8 — Tapering
#
# ```r
# s0  = mvspec(soi, spans=c(7,7), plot=FALSE)             # no taper
# s10 = mvspec(soi, spans=c(7,7), taper=.2,  plot=FALSE)  # 20%
# s50 = mvspec(soi, spans=c(7,7), taper=.5, plot=FALSE)   # full taper
# ```

# %%
ex7_8_t0, ex7_8_t20, ex7_8_t50 = (
    spec_fit(sp.periodogram(soi, method="smoothed", spans=[7, 7], taper=tp, fast=True), 12)
    for tp in (0.0, 0.2, 0.5))

# %% [markdown]
# ## Example 7.11 — AR spectral estimation of the SOI
#
# ```r
# spec.ic(soi)              # min AIC spectrum
# spec.ic(soi, BIC=TRUE)    # min BIC spectrum
# ```
# `spec.ic` detrends the series, fits Yule–Walker autoregressions of orders
# 0 to $\lceil .1 n\rceil = 46$ and keeps the one with the smallest AIC (or
# BIC); `sp.periodogram(method="ar")` chooses by AIC. BIC is
# $\text{AIC} - 2p + p\log n$, from the innovation variances of the fits.

# %%
n = len(soi)
tt = np.arange(1, n + 1)
xd = sp.regress("y ~ t", data=pd.DataFrame({"y": soi, "t": tt})).residuals()
fits = [sp.periodogram(xd, method="ar", order=p) for p in range(47)]
v = np.array([f.var_pred * (n - p - 1) / n for p, f in enumerate(fits)])
aic = n * np.log(v) + 2 * np.arange(47)
bic = aic - 2 * np.arange(47) + np.arange(47) * np.log(n)
r_aic = sp.periodogram(xd, method="ar", max_order=46)
p_bic = int(np.argmin(bic))
ex7_11_order = scalars(aic=r_aic.order, bic=p_bic)
ex7_11_aic = spec_fit(r_aic, 12, df=False)
print(ex7_11_order.params)  # both choose p = 15, so the BIC spectrum is the AIC one
