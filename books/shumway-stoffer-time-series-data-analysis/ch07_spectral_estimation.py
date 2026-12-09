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
# | `mvspec(cbind(x, y), kernel=kernel("daniell", 9))` | the Mata port, two series, flat Daniell weights, squared coherence | `sp.cross_spectrum(x, y, spans=19, kernel="daniell", taper=0, fast=True)` |
# | `spec.ic(x)`, `spec.ic(x, BIC=TRUE)` | Levinson–Durbin in Mata on the detrended series | `sp.periodogram(xd, method="ar", max_order=46, ic="aic" \| "bic")` |
#
# `mvspec` detrends linearly, does not taper by default, pads to a length
# with no prime factor above 5 (`fast`), and divides the spectrum by the
# series' frequency (12 for the monthly `soi` and `rec`); StatsPAI's
# spectrum is divided by the same number here. The bandwidth is reported in
# cycles per year, as in the book.
#
# **Not covered.** The "periodogram is bad" illustration with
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
from scipy import stats
from tsdafit import join, scalars, spec_fit, vector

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
# BIC): `sp.periodogram(method="ar", ic="aic" | "bic")` on the detrended series.

# %%
n = len(soi)
tt = np.arange(1, n + 1)
xd = sp.regress("y ~ t", data=pd.DataFrame({"y": soi, "t": tt})).residuals()
r_aic = sp.periodogram(xd, method="ar", max_order=46)
p_bic = sp.periodogram(xd, method="ar", max_order=46, ic="bic").order
ex7_11_order = scalars(aic=r_aic.order, bic=p_bic)
ex7_11_aic = spec_fit(r_aic, 12, df=False)
print(ex7_11_order.params)  # both choose p = 15, so the BIC spectrum is the AIC one

# %% [markdown]
# ## Example 7.13 — Squared coherence of SOI and Recruitment
#
# ```r
# sr = mvspec(cbind(soi,rec), kernel=kernel("daniell",9), plot.type="coh")
# ( f = qf(.999, 2, sr$df-2) )
# ( C = f/(18+f) )
# ```
# `kernel("daniell", 9)` gives equal weights to 19 frequencies:
# `spans=19, kernel="daniell"`. The squared coherence at the 240 Fourier
# frequencies and the degrees of freedom are compared; Stata has no
# cross-spectrum, so the do-file extends the Mata port of `mvspec` to two
# series. The 0.1% threshold is printed, not compared: the book's
# C = F/(18 + F) takes L = 19, `coherence_threshold` takes L = df/2, which
# padding from 453 to 480 observations makes 17.9.

# %%
coh713 = sp.cross_spectrum(soi, rec, spans=19, kernel="daniell", taper=0, fast=True, frequency=12)
ex7_13 = join(vector("coh", coh713.table["coherence"]), scalars(df=coh713.df))
F = stats.f.ppf(.999, 2, coh713.df - 2)
print(f"df = {coh713.df:.4f}; C = {coh713.coherence_threshold(0.001):.4f} (L = df/2), "
      f"{F / (18 + F):.4f} (the book's L = 19)")
coh713.table[["freq", "coherence"]].head(12)
