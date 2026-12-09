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
# # Chapter 6 — Model specification
#
# Cryer and Chan (2nd ed.), Chapter 6, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (TSA, uroot) | Stata | StatsPAI |
# |---|---|---|
# | `acf(x)` | `corrgram x` | `sp.corrgram(x, lags=K)["AC"]` |
# | `pacf(x)` | `pac x, yw` | `sp.corrgram(x, lags=K, pac="yw")["PAC"]` |
# | `acf(x, ci.type="ma")` (Bartlett bands) | from `corrgram`'s autocorrelations (`pbartlett.ado`) | `sp.corrgram(x, lags=K, se=True)["se_AC"]` |
# | `ar(x)` (Yule–Walker, order by AIC) | `pac, yw` and the Yule–Walker equations (`pywaic.ado`) | `sp.ar_yw(x)` |
# | `BoxCox.ar(y)` | `arima` fits over the grid of $\lambda$ (`pboxcox.ado`) | `sp.boxcox_ar(y)` |
# | `ADF.test(x, selectlags=list(Pmax=0), itsd=c(1,0,0))` | `dfuller x, lags(0)` | `sp.unitroot(x, test="adf", trend="c", lags=0)` |
# | the same with `itsd=c(1,1,0)` | `dfuller x, trend lags(0)` | `trend="ct"` |
#
# R's `acf` and `pacf` show $\lfloor 10 \log_{10} n \rfloor$ lags; the book's
# `xaxp` option only changes the axis. `pacf` is the Durbin–Levinson (Yule–
# Walker) partial autocorrelation, Stata's `pac, yw`.
#
# **Augmented Dickey–Fuller.** The book's first `ADF.test` lets uroot pick
# the lags among 1–8 by their significance; that rule has no StatsPAI or
# Stata counterpart, so the tests are compared with no lags (the book's second
# call) and with 8 lags.
#
# **Bartlett bands.** `acf(x, ci.type="ma")` draws $\pm 1.96\,
# \mathrm{se}_k$ with $\mathrm{se}_k = \sqrt{(1 + 2\sum_{j<k} r_j^2)/n}$, the
# bands of Stata's `ac` graph. Stata does not return them, so the do-file
# computes them from `corrgram`'s autocorrelations.
#
# **`ar()`.** R's `ar(x)` fits Yule–Walker autoregressions of order 0 to
# $\min(n-1, \lfloor 10 \log_{10} n \rfloor)$ and keeps the smallest
# $n \log \hat v_k + 2k$; `sp.ar_yw` does the same. Stata has no such
# command: the do-file takes Stata's Yule–Walker partial autocorrelations
# (`pac, yw`) and solves the Yule–Walker equations at the chosen order.
#
# **`BoxCox.ar`.** See Chapter 5: for each $\lambda$ on the grid, exact
# maximum likelihood AR fits with the order chosen by AIC; Stata runs the
# same `arima` fits in a loop.
#
# Not covered: the extended ACF (`eacf`, Exhibits 6.17 and 6.30) and the best
# subset ARMA search (`armasubsets`, Exhibits 6.22 and 6.31). StatsPAI 1.48.0
# has `sp.eacf`, but Stata has no counterpart to check it against; StatsPAI
# has no best subset ARMA search. The simulated series of Exhibit 6.22 and
# the plots.
#
# Original code for this chapter: [`chap6.R`](original/chap6.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

from tsa_data import series
from tsafit import acf_fit, boxcox_fit, join, scalars, vector

# %% [markdown]
# ## Exhibits 6.5–6.16 — ACF and PACF of the simulated MA, AR and ARMA series
#
# ```r
# acf(ma1.1.s); acf(ma1.2.s); acf(ma2.s)
# acf(ar1.s); pacf(ar1.s); acf(ar2.s); pacf(ar2.s); acf(arma11.s); pacf(arma11.s)
# ```

# %%
ex6_5_ma1_1 = acf_fit(series("ma1.1.s"), 20)
ex6_6_ma1_2 = acf_fit(series("ma1.2.s"), 20)
ex6_8_ma2 = acf_fit(series("ma2.s"), 20)
ex6_9_ar1 = acf_fit(series("ar1.s"), 20, pacf=True)
ex6_11_ar2 = acf_fit(series("ar2.s"), 20, pacf=True)
ex6_13_arma11 = acf_fit(series("arma11.s"), 20, pacf=True)
print(ex6_5_ma1_1.params.head(3).to_string(), ex6_9_ar1.params.head(3).to_string(), sep="\n")

# %% [markdown]
# ## Exhibits 6.6 and 6.9 — Bartlett bands for the MA(1) and MA(2) series
#
# ```r
# acf(ma1.1.s, ci.type='ma'); acf(ma2.s, ci.type='ma')
# ```

# %%
def bartlett_se(x, lags):
    """The standard errors behind acf(x, ci.type='ma'): se1..seK."""
    return vector("se", sp.corrgram(np.asarray(x, float), lags=lags, se=True)["se_AC"].to_numpy())


ex6_6_ma1_1_se = bartlett_se(series("ma1.1.s"), 20)
ex6_9_ma2_se = bartlett_se(series("ma2.s"), 20)
print(ex6_9_ma2_se.params.head(4).round(4).to_dict())

# %% [markdown]
# ## Exhibits 6.18–6.20 — Oil price and the random walk
#
# ```r
# acf(as.vector(oil.price)); acf(diff(as.vector(log(oil.price))))
# acf(diff(rwalk, difference=2)); acf(diff(rwalk))
# ```

# %%
oil = series("oil.price")
dlo = np.diff(np.log(oil))
rw = series("rwalk")
ex6_18_oil = acf_fit(oil, 23)
ex6_19_dloil = acf_fit(dlo, 23)
ex6_20_d2rwalk = acf_fit(np.diff(rw, 2), 17)
ex6_21_drwalk = acf_fit(np.diff(rw), 17)
ex6_21_drwalk_se = bartlett_se(np.diff(rw), 17)   # acf(diff(rwalk), ci.type='ma')

# %% [markdown]
# ## Section 6.4 — Augmented Dickey–Fuller tests of the random walk
#
# ```r
# ADF.test(rwalk, selectlags=list(Pmax=0), itsd=c(1,0,0))   # constant
# ADF.test(rwalk, selectlags=list(Pmax=0), itsd=c(1,1,0))   # constant and trend
# ```

# %%
def adf(x, trend, k):
    u = sp.unitroot(x, test="adf", trend=trend, lags=k)
    return float(u.statistic)


sec6_4_adf_c0 = adf(rw, "c", 0)
sec6_4_adf_ct0 = adf(rw, "ct", 0)
sec6_4_adf_c8 = adf(rw, "c", 8)
sec6_4_adf_ct8 = adf(rw, "ct", 8)
print(sec6_4_adf_c0, sec6_4_adf_ct0, sec6_4_adf_c8, sec6_4_adf_ct8)

# %% [markdown]
# The book picks the lag order of the test from `ar(diff(rwalk))`, which
# chooses 8 by AIC.
#
# ```r
# ar(diff(rwalk))
# ```

# %%
arw = sp.ar_yw(np.diff(rw))
sec6_4_ar_aic = join(scalars(order=arw.order), vector("ar", arw.params.to_numpy()),
                     scalars(var_pred=arw.var_pred))
print(sec6_4_ar_aic.params.round(4).to_dict())

# %% [markdown]
# ## Exhibits 6.26–6.32 — Los Angeles rainfall, color property, hare, oil
#
# ```r
# acf(log(larain)); acf(color); pacf(color); acf(hare^.5); pacf(hare^.5)
# acf(as.vector(diff(log(oil.price)))); pacf(as.vector(diff(log(oil.price))))
# ```

# %%
ex6_26_larain = acf_fit(np.log(series("larain")), 20)
ex6_28_color = acf_fit(series("color"), 15, pacf=True)
ex6_29_hare = acf_fit(np.sqrt(series("hare")), 12, pacf=True)  # R shows 14 lags; Stata's pac stops at 12 for n = 31
ex6_32_dloil = acf_fit(dlo, 22, pacf=True)
ex6_25_color_se = bartlett_se(series("color"), 15)   # acf(color, ci.type='ma')

# %% [markdown]
# ## Exhibit 6.27 — Box–Cox power transformation of the hare series
#
# ```r
# bxh = BoxCox.ar(hare); bxh$mle; bxh$ci
# ```

# %%
bxh = sp.boxcox_ar(series("hare"))
ex6_27_boxcox = boxcox_fit(bxh)
print("MLE of lambda:", bxh.mle, " 95% interval:", bxh.ci)
