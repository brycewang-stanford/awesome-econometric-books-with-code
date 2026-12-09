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
# # Chapter 3 — Stationary ARMA processes: theoretical autocorrelations
#
# Hamilton, *Time Series Analysis* (1994), Chapter 3 (Figure 3.2, p. 50):
# the autocorrelation functions of white noise, an MA(1), an MA(4) and two
# AR(1) processes, as RcompHam94's `p50.R` computes them from [3.3.10],
# [3.3.12] and [3.4.36] and checks with `ARMAacf`, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | γⱼ from [3.3.10], [3.3.12] (MA) and [3.4.36] (AR); `ARMAacf(ar, ma, lag.max)` | `sp.arma_acf(ar=, ma=, lag_max=19)` | ψ-weights from `arima` with fixed coefficients and `irf`, ρ(h) = Σψⱼψⱼ₊ₕ / Σψⱼ² ([`stata/parmaw.ado`](stata/parmaw.ado)) |
#
# **The book's numbers.** ρ₀ = 1 is not compared; lags 1–19 are (R's
# T = 20 values). For the AR(1) processes Stata's sum runs over 1,000
# ψ-weights, which leaves 0.8²⁰⁰⁰ of the tail out. White noise has ρⱼ = 0
# and is not compared.
#
# **Not covered.** The plots.
#
# Original code for this chapter:
# [`p50.R`](original/RcompHam94/demo/p50.R), explained in
# [`p50.H`](original/RcompHam94/doc/p50.H)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from hamfit import vector

# %% [markdown]
# ## Autocorrelations of MA and AR processes, Figure 3.2 (p. 50)
#
# ```r
# list( label="MA(1)", MA=c(.8), AR=vector(mode="numeric") ),
# list( label="MA(4)", MA=c(-.6,.5,-.5,.3), AR=vector(mode="numeric") ),
# list( label="AR(1) with 0.8", MA=vector(mode="numeric"), AR=c(.8) ),
# list( label="AR(1) with -0.8", MA=vector(mode="numeric"), AR=c(-.8) )
# g3 <- ARMAacf(ar = numeric(0), ma = specifications[[3]]$MA, lag.max = T, pacf = FALSE)
# ```
#
# Stata: `parmaw ex3_50_ma1, ma(.8) lags(19) what(acf)` and the like

# %%
def acf(**kw):
    return vector("acf", sp.arma_acf(lag_max=19, **kw).iloc[1:])


ex3_50_ma1 = acf(ma=0.8)
ex3_50_ma4 = acf(ma=[-0.6, 0.5, -0.5, 0.3])
ex3_50_ar08 = acf(ar=0.8)
ex3_50_arm08 = acf(ar=-0.8)
for f in (ex3_50_ma1, ex3_50_ma4, ex3_50_ar08, ex3_50_arm08):
    print(f.params.iloc[:6].round(4).to_numpy())
