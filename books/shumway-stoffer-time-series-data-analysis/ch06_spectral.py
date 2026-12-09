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
# # Chapter 6 — Spectral analysis and filtering
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `lm(x ~ cbind(c1,s1,...))` | `regress x c1 s1 ...` | `sp.regress("x ~ c1 + s1 + ...", coef_only=True)` |
# | `Mod(fft(x)/sqrt(n))^2` | Mata port of `mvspec` ([`stata/tsda_mvspec.do`](stata/tsda_mvspec.do)), no detrending | `sp.periodogram(x, method="raw", taper=0, detrend="none")` |
# | `mvspec(x)` (astsa) | the same Mata port | `sp.periodogram(x, method="raw", taper=0, fast=True)` |
# | `arma.spec(ar=, ma=)` (astsa) | `psdensity, pspectrum` after `arima` with the coefficients fixed by `constraint` ([`stata/parmaw.ado`](stata/parmaw.ado)) | `sp.arma_spectrum(ar=, ma=)` |
#
# Stata's `pergram` neither detrends nor pads, so the do-file uses a Mata
# port of `mvspec` (linear detrending, split cosine taper, padding to a
# length with no prime factor above 5, modified Daniell smoothing), the one
# written for the 5th-edition port. `mvspec`'s spectrum is divided by the
# series' frequency; so is StatsPAI's here.
#
# **Not covered.** The filters of
# Example 6.12: the 13-term seasonal moving average of the SOI is the one of
# Example 3.18 (compared there), and its frequency response is a formula
# with no StatsPAI or Stata function. The plots.
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 6](original/Rcode.md#L1039-L1152)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsda_data import read, sim_path
from tsdafit import Fit, scalars, spec_fit, vector

# %% [markdown]
# ## Example 6.2 — Seven numbers are a sum of three sinusoids
#
# ```r
# set.seed(1)
# x = rnorm(7)
# t = 1:7
# c1 = cos(2*pi*t*1/7); s1 = sin(2*pi*t*1/7)    # and so on for 2/7, 3/7
# reg = lm(x~ cbind(c1,s1,c2,s2,c3,s3))
# rbind(x, xhat = fitted(reg))
# ```
# Seven coefficients for seven observations: the fit is exact, and no
# standard errors exist (`coef_only=True`). The draw is NumPy's, written to
# CSV for Stata.

# %%
rng = np.random.default_rng(1)
t = np.arange(1, 8)
d = pd.DataFrame({"x": rng.standard_normal(7)})
for k in (1, 2, 3):
    d[f"c{k}"] = np.cos(2 * np.pi * t * k / 7)
    d[f"s{k}"] = np.sin(2 * np.pi * t * k / 7)
d[["x"]].to_csv(sim_path("ex6_2"), index=False, float_format="%.17g")
r62 = sp.regress("x ~ c1 + s1 + c2 + s2 + c3 + s3", data=d, coef_only=True)
b = r62.params
ex6_2 = scalars(**{k: b[k] for k in ["c1", "s1", "c2", "s2", "c3", "s3"]}, b0=b["Intercept"])
xhat = d[["c1", "s1", "c2", "s2", "c3", "s3"]].to_numpy() @ b.iloc[1:].to_numpy() + b["Intercept"]
print(pd.DataFrame({"x": d.x, "xhat": xhat}).T.round(4))

# %% [markdown]
# ## Example 6.4 — The scaled periodogram of Example 6.1
#
# ```r
# x1 = 2*cos(2*pi*1:100*6/100)  + 3*sin(2*pi*1:100*6/100)
# x2 = 4*cos(2*pi*1:100*10/100) + 5*sin(2*pi*1:100*10/100)
# x3 = 6*cos(2*pi*1:100*40/100) + 7*sin(2*pi*1:100*40/100)
# x  = x1 + x2 + x3
# P  = (4/100)*Mod(fft(x)/sqrt(100))^2
# ```
# $P(j/100)$ is $A^2 = a^2 + b^2$ of the sinusoid at frequency $j/100$: 13,
# 41 and 85 at $j$ = 6, 10, 40 and zero elsewhere (StatsPAI and the do-file
# give $j = 1, \dots, 50$; the rest is the mirror image).

# %%
t = np.arange(1, 101)
x = sum(a * np.cos(2 * np.pi * t * w / 100) + c * np.sin(2 * np.pi * t * w / 100)
        for a, c, w in [(2, 3, 6), (4, 5, 10), (6, 7, 40)])
r64 = sp.periodogram(x, method="raw", taper=0, detrend="none")
ex6_4 = vector("P", 4 / 100 * r64.table["spectrum"].to_numpy())
print(ex6_4.params.iloc[[5, 9, 39]])

# %% [markdown]
# ## Example 6.5 — Periodograms of six fMRI series
#
# ```r
# for(i in 4:9) mvspec(fmri1[,i])   # cort3, cort4, thal1, thal2, cere1, cere2
# ```
# The stimulus is on and off for 32 seconds each, and the series are
# sampled every 2 seconds: one cycle every 32 points, the line at 1/32 in
# the book. Four of the six series (not `thal2`, `cere1`) peak there.

# %%
fmri1 = read("fmri1")
cols = ["cort3", "cort4", "thal1", "thal2", "cere1", "cere2"]
for c in cols:
    globals()[f"ex6_5_{c}"] = spec_fit(sp.periodogram(fmri1[c].to_numpy(float), method="raw", taper=0, fast=True))
print({c: float(sp.periodogram(fmri1[c].to_numpy(float), method="raw", taper=0, fast=True)
                .table.set_index("freq")["spectrum"].idxmax()) for c in cols})

# %% [markdown]
# ## Examples 6.7, 6.9 and 6.10 — Spectra of white noise, an MA(1) and an AR(2)
#
# ```r
# arma.spec(main="White Noise")
# arma.spec(ma=.5, main="Moving Average")
# arma.spec(ar=c(1,-.9), main="Autoregression")
# ```
# `arma.spec` evaluates σ²|θ(e^(−2πiν))|² / |φ(e^(−2πiν))|² with σ² = 1 at
# 500 frequencies ν from 0 to 1/2. Stata's `psdensity, pspectrum` gives
# σ̂²/(2π) times the same ratio at ω = 2πν; the do-file fixes the ARMA
# coefficients by `constraint`, multiplies by 2π and divides by σ̂².

# %%
ex6_7_wn = vector("spec", sp.arma_spectrum()["spectrum"])
ex6_9_ma = vector("spec", sp.arma_spectrum(ma=.5)["spectrum"])
spec610 = sp.arma_spectrum(ar=[1, -.9])
ex6_10_ar = vector("spec", spec610["spectrum"])
print(f"AR(2) spectrum peaks at frequency {spec610.loc[spec610.spectrum.idxmax(), 'freq']:.3f}")
