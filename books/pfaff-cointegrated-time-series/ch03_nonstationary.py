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
# # Chapter 3 — Non-stationary time series
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# trend- and difference-stationary series, and long memory — the
# autocorrelations of a fractionally integrated series, the rescaled range
# and the Geweke–Porter-Hudak (GPH) regression (listings 3-1 to 3-4).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `fracdiff.sim(n=1000, ar=0.4, d=0.4)` | NumPy (MA(∞) weights of (1 − L)^−d) | the same draw, read from CSV |
# | `acf(y, lag.max=100)` | `sp.corrgram(y, lags=100)` | `corrgram y, lags(100)` |
# | `spectrum(y)` | `sp.periodogram(y)` | Mata: detrend, 10 % split-cosine taper, `fft()` |
# | `lm(log(spec) ~ log(4 sin²(freq/2)))` | `sp.regress` | `regress` |
#
# **The book's numbers.** `fracdiff.sim` and `arima.sim` draw with R's
# random numbers, which NumPy cannot reproduce. The series here are NumPy
# draws (seed 123456), written to CSV files that the do-file reads.
#
# **R's `spectrum()` defaults.** `spec.pgram` removes a linear trend, tapers
# 10 % of each end with a split cosine bell and divides by the taper's
# power; with n = 1000 its `fast=TRUE` adds no padding. `sp.periodogram`'s
# defaults are the same. Stata's `pergram` neither detrends nor tapers, so
# the do-file builds the same periodogram in Mata.
#
# **As in the book.** Listing 3-4 regresses on log(4 sin²(f/2)) with f the
# frequency in cycles per observation, as `spectrum()` returns it, where
# GPH's regressor uses the angular frequency 2πf; and it computes the
# standard error as √(π/6 · (X'X)⁻¹₂₂) rather than √(π²/6 · (X'X)⁻¹₂₂).
# Both are kept as the book writes them: they change the scale of the
# estimate, not the comparison with Stata.
#
# **Not covered.** The figures of listings 3-1 and 3-2 (the three trending
# series; time plots and spectra of a long- and a short-memory series).
# The rescaled range of listing 3-3 is a few lines of NumPy: StatsPAI has no
# R/S estimator, and its GPH estimator (`sp.gph`, new in 1.48.0) has no
# built-in Stata counterpart, so the R/S numbers are printed, not compared.
#
# Original code for this chapter: [`Rcode-3-1.R`](original/inst/book-ex/Rcode-3-1.R),
# [`Rcode-3-2.R`](original/inst/book-ex/Rcode-3-2.R),
# [`Rcode-3-3.R`](original/inst/book-ex/Rcode-3-3.R) and
# [`Rcode-3-4.R`](original/inst/book-ex/Rcode-3-4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from urca_data import sim_path
from pffit import reg, scalars

# %% [markdown]
# ## 3.1 — Trend- and difference-stationary series (listing 3-1)
#
# A random walk, a random walk with drift 0.5 and a deterministic trend plus
# noise, from the same 500 shocks (the book plots them).

# %%
rng = np.random.default_rng(123456)
e = rng.standard_normal(500)
trd = np.arange(1, 501)
paths = pd.DataFrame({"rw_nd": np.cumsum(e), "rw_wd": 0.5 * trd + np.cumsum(e), "dt": e + 0.5 * trd})
print(paths.describe().round(3))

# %% [markdown]
# ## 3.2 — Long memory: autocorrelations (listing 3-2)
#
# An ARFIMA(0.4, 0.4, 0) and an AR(1) with φ = 0.4, 1000 observations each.
# The fractional noise is the MA(∞) form of (1 − L)^−d e_t, with weights
# ψ_k = ψ_{k−1}(k − 1 + d)/k, over 2000 extra shocks that are then dropped.
#
# ```stata
# corrgram y1, lags(100)
# corrgram y2, lags(100)
# ```

# %%
def fracdiff_sim(n, d, ar=0.0, burn=2000, rng=None):
    e = rng.standard_normal(n + burn)
    psi = np.ones(n + burn)
    for k in range(1, n + burn):
        psi[k] = psi[k - 1] * (k - 1 + d) / k
    x = np.convolve(e, psi)[: n + burn]
    y = np.zeros(n + burn)
    for t in range(n + burn):
        y[t] = x[t] + (ar * y[t - 1] if t else 0.0)
    return y[burn:]


def ar1_sim(n, phi, burn=100, rng=None):
    e = rng.standard_normal(n + burn)
    y = np.zeros(n + burn)
    for t in range(1, n + burn):
        y[t] = phi * y[t - 1] + e[t]
    return y[burn:]


rng = np.random.default_rng(123456)
lm = pd.DataFrame({"y1": fracdiff_sim(1000, 0.4, ar=0.4, rng=rng), "y2": ar1_sim(1000, 0.4, rng=rng)})
lm.to_csv(sim_path("ch03_longmem"), index=False, float_format="%.17g")
K = [1, 2, 5, 10, 20, 50, 100]
for x in ["y1", "y2"]:
    cg = sp.corrgram(lm[x], lags=100)
    globals()[f"ex3_2_acf_{x}"] = scalars(**{f"ac{k}": cg.loc[k, "AC"] for k in K},
                                         **{f"pac{k}": cg.loc[k, "PAC"] for k in K},
                                         **{f"Q{k}": cg.loc[k, "Q"] for k in K})
    print(x, cg.loc[K, ["AC", "PAC", "Q"]].round(4), sep="\n")

# %% [markdown]
# ## 3.3 — The rescaled range (listing 3-3)
#
# Fractional noise with d = 0.3. R/S = (max − min of the partial sums) / sd,
# H = log(R/S)/log(n), d = H − 0.5. The book does not demean before the
# partial sums (the simulated series has mean zero).

# %%
rng = np.random.default_rng(123456)
y = fracdiff_sim(1000, 0.3, rng=rng)
pd.DataFrame({"y": y}).to_csv(sim_path("ch03_d03"), index=False, float_format="%.17g")
cs = np.cumsum(y)
RS = (cs.max() - cs.min()) / y.std(ddof=1)
H = np.log(RS) / np.log(1000)
print(f"R/S = {RS:.4f}, H = {H:.4f}, d = {H - 0.5:.4f}")

# %% [markdown]
# ## 3.4 — The GPH regression (listing 3-4)
#
# The periodogram of the same series, then the regression of its logarithm
# on log(4 sin²(f/2)) over all 500 Fourier frequencies.
#
# ```stata
# * Mata: linear detrend, split-cosine taper (10 %), |fft|^2 / (n u2)
# generate double lhs = ln(spec)
# generate double rhs = ln(4*sin(freq/2)^2)
# regress lhs rhs
# ```

# %%
pg = sp.periodogram(y)
spec = pg.table
ex3_4_spec = scalars(**{f"j{j}": spec.spectrum.iloc[j - 1] for j in (1, 2, 10, 100, 250, 500)})
gph = pd.DataFrame({"lhs": np.log(spec.spectrum), "rhs": np.log(4 * np.sin(spec.freq / 2) ** 2)})
gr = sp.regress("lhs ~ rhs", data=gph)
ex3_4_gph = reg(gr, ["rhs"])
xtx22 = 1 / ((gph.rhs - gph.rhs.mean()) ** 2).sum()
ex3_4_gph_se = scalars(se_book=np.sqrt(xtx22 * np.pi / 6), d=-gr.params["rhs"])
print(gr.summary())
print(f"book's standard error: {np.sqrt(xtx22 * np.pi / 6):.4f}")
