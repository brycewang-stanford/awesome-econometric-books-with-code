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
# # Chapter 14 — Estimating the spectrum
#
# Cryer and Chan (2nd ed.), Chapter 14, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `spec(x, spans=c(7,7), taper=.1)` | Mata port of `spec.pgram` (`stata/tsa_mvspec.do`) | `sp.periodogram(x, method="smoothed", spans=[7, 7], taper=.1, detrend="mean", fast=True)` |
# | `spec(x, taper=p)` | the same, no smoothing | `sp.periodogram(x, method="raw", taper=p, detrend="mean", fast=True)` |
# | `spec(x, kernel=kernel("daniell", m))` | the same with the flat kernel (`pspec ..., daniell`) | `sp.periodogram(x, method="smoothed", spans=[2*m+1], kernel="daniell", ...)` |
# | `spec(x, method="ar")` | Yule–Walker AR spectrum in Mata (`parspec`) | `sp.periodogram(x, method="ar")` |
#
# **TSA's `spec`.** Its defaults are not those of R's `spectrum()`: no
# taper, no detrending, the mean removed (`detrend=T` for the milk series
# removes a line). `spec.pgram` pads the series to a length with no prime
# factor above 5 (`fast=TRUE`), and so do `fast=True` and the Mata port.
# Each estimate is compared at every frequency, with its degrees of freedom
# (`df`, the basis of the confidence limits).
#
# **AR spectra.** `spec(method="ar")` picks the order by AIC among the
# Yule–Walker fits; `sp.periodogram(method="ar")` does the same, and Stata
# evaluates the spectrum of the Yule–Walker AR model of that order on the
# same 500 frequencies.
#
# The simulated AR(1), AR(2) and ARMA(1,1) series (R draws) are drawn with
# NumPy and written to the cache for Stata.
#
# **Flat Daniell kernel.** `kernel("daniell", m)` gives the $2m + 1$
# ordinates the same weight, where `spans` (the modified Daniell kernel)
# halves the two outer ones; `sp.periodogram(kernel="daniell", spans=[2m+1])`
# is the flat one, and the Mata port takes the option `daniell`.
#
# Not covered: the kernels, windows and tapers drawn in Exhibits 14.3–14.7,
# the seasonal MA simulation of Exhibits 14.15–14.19, and the plots.
#
# Original code for this chapter: [`chap14.R`](original/chap14.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import series, sim_path
from tsafit import join, scalars, spec_fit, vector


def spec(x, spans=None, taper=0.0, detrend="mean"):
    """TSA's spec(): spec.pgram with taper 0, demeaned, fast padding."""
    x = np.asarray(x, float)
    if spans is None:
        return sp.periodogram(x, method="raw", taper=taper, detrend=detrend, fast=True)
    return sp.periodogram(x, method="smoothed", spans=list(spans), taper=taper, detrend=detrend, fast=True)


def ar_spec(x):
    r = sp.periodogram(np.asarray(x, float), method="ar")
    return r, join(vector("a", r.table["spectrum"].to_numpy(float)), scalars(order=r.order))


def arma_sim(rng, n, ar=(), ma=(), burn=200):
    e = rng.standard_normal(n + burn)
    x = np.zeros(n + burn)
    for t in range(n + burn):
        x[t] = e[t] + sum(a * x[t - 1 - j] for j, a in enumerate(ar) if t - 1 - j >= 0) \
               + sum(b * e[t - 1 - j] for j, b in enumerate(ma) if t - 1 - j >= 0)
    return x[burn:]


rng = np.random.default_rng(271435)
y_ar1 = arma_sim(rng, 200, ar=[-0.6])
y_ar2 = arma_sim(rng, 100, ar=[1.5, -0.75])
y_arma = arma_sim(rng, 500, ar=[0.5], ma=[-0.8])
pd.DataFrame({"y": y_ar1}).to_csv(sim_path("ch14_ar1"), index=False, float_format="%.17g")
pd.DataFrame({"y": y_ar2}).to_csv(sim_path("ch14_ar2"), index=False, float_format="%.17g")
pd.DataFrame({"y": y_arma}).to_csv(sim_path("ch14_arma"), index=False, float_format="%.17g")

# %% [markdown]
# ## Exhibits 14.1–14.2 — Simulated AR(1): smoothing with the flat Daniell kernel, $m = 5$ and $m = 15$
#
# ```r
# set.seed(271435); y = arima.sim(model=list(ar=-0.6), n=200)
# sp = spec(y, kernel=kernel('daniell', m=5)); sp = spec(y, kernel=kernel('daniell', m=15))
# ```

# %%
def spec_daniell(x, m):
    """TSA's spec(x, kernel=kernel("daniell", m)): the flat kernel of 2m + 1 ordinates."""
    return sp.periodogram(np.asarray(x, float), method="smoothed", spans=[2 * m + 1], kernel="daniell",
                          taper=0.0, detrend="mean", fast=True)


ex14_1_daniell5 = spec_fit(spec_daniell(y_ar1, 5))
ex14_2_daniell15 = spec_fit(spec_daniell(y_ar1, 15))
print(ex14_1_daniell5.params[["df"]].to_dict(), ex14_2_daniell15.params[["df"]].to_dict())

# %% [markdown]
# ## Exhibit 14.9 — Tapered spectra of the variable star
#
# ```r
# for (taper in c(0, 0.1, 0.2, 0.5)) sp = spec(star, taper=taper)
# ```

# %%
star = series("star")
ex14_9_star_t0 = spec_fit(spec(star, taper=0))
ex14_9_star_t10 = spec_fit(spec(star, taper=0.1))
ex14_9_star_t20 = spec_fit(spec(star, taper=0.2))
ex14_9_star_t50 = spec_fit(spec(star, taper=0.5))

# %% [markdown]
# ## Exhibits 14.10–14.14 — Smoothed spectra of simulated AR(2) and ARMA(1,1) series; an AR spectrum
#
# ```r
# y = arima.sim(model=list(ar=c(1.5,-.75)), n=100); spec(y, spans=9); spec(y, spans=15)
# y = arima.sim(model=list(ar=.5, ma=-.8), n=500); spec(y, spans=22); spec(y, spans=44)
# y = arima.sim(model=list(ar=-0.6), n=200); spec(y, method='ar')
# ```

# %%
ex14_11_ar2_s9 = spec_fit(spec(y_ar2, spans=[9]))
ex14_11_ar2_s15 = spec_fit(spec(y_ar2, spans=[15]))
ex14_13_arma_s22 = spec_fit(spec(y_arma, spans=[22]))
ex14_13_arma_s44 = spec_fit(spec(y_arma, spans=[44]))
r_ar1, ex14_10_ar1_ar = ar_spec(y_ar1)
print("AR order chosen by AIC:", r_ar1.order)

# %% [markdown]
# ## Exhibits 14.20–14.24 — Robot, river flow and milk production
#
# ```r
# spec(robot, spans=c(7,7), taper=.1); spec(robot, method='ar')
# spec(log(flow), spans=c(7,7)); spec(log(flow), method='ar')
# spec(milk, spans=c(3,3), detrend=T)
# ```

# %%
ex14_21_robot = spec_fit(spec(series("robot"), spans=[7, 7], taper=0.1))
r_robot, ex14_21_robot_ar = ar_spec(series("robot"))
lflow = np.log(series("flow"))
ex14_23_flow = spec_fit(spec(lflow, spans=[7, 7]))
r_flow, ex14_23_flow_ar = ar_spec(lflow)
ex14_24_milk = spec_fit(spec(series("milk"), spans=[3, 3], detrend="linear"))
print("AR orders:", r_robot.order, r_flow.order)

# %% [markdown]
# ## Exhibit 14.26 — Euphonium and trombone
#
# ```r
# trombone = (tbone - mean(tbone))/sd(tbone); euphonium = (euph - mean(euph))/sd(euph)
# spec(euphonium, spans=c(11,11)); spec(trombone, spans=c(11,11))
# ```

# %%
def standardize(x):
    return (x - x.mean()) / x.std(ddof=1)


ex14_26_euph = spec_fit(spec(standardize(series("euph")), spans=[11, 11]))
ex14_26_tbone = spec_fit(spec(standardize(series("tbone")), spans=[11, 11]))
