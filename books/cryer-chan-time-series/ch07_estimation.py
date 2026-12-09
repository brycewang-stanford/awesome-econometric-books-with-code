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
# # Chapter 7 — Parameter estimation
#
# Cryer and Chan (2nd ed.), Chapter 7, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `estimate.ma1.mom(x)` (the book's function) | `corrgram`, then the formula | `sp.corrgram`, then the formula |
# | `ar(x, order.max=p, AIC=F, method="yw")` | Yule–Walker equations from `corrgram` (`pyw.ado`) | `sp.ar_yw(x, order_max=p, aic=False)` |
# | `ar(x, order.max=p, AIC=F, method="ols")` | `regress xd L(1/p).xd` | `sp.regress` on the demeaned series |
# | `ar(x, ..., method="mle")`, `arima(x, order=c(p,0,q))` | `arima x, arima(p,0,q)` | `sp.arima(x, order=(p, 0, q), vce="oim")` |
# | `arima(log(oil.price), order=c(0,1,1))` | `arima D.lo, ma(1) noconstant` | `sp.arima(lo, order=(0, 1, 1))` |
# | `arima(x, order=c(0,0,1), method="CSS", include.mean=F)` | `arima x, ma(1) noconstant condition` | `sp.arima(x, order=(0, 0, 1), method="css", trend="n")` |
# | conditional likelihood with a mean (Stata's convention) | `arima x, ar(1) ma(1) condition` | `sp.arima(x, order=(1, 0, 1), method="condition")` |
#
# **Conventions.** The book writes MA terms with a minus sign, R, Stata and
# StatsPAI with a plus: the book's $\theta$ is minus the MA coefficient below.
# `ar.ols` demeans the series and then fits an intercept; regressing the
# demeaned series on its lags gives the same numbers in all three. `ar.mle`
# divides the innovation variance by $n$ and reports no standard errors; the
# maximum likelihood fits here are `arima`'s, with observed-information
# standard errors (`vce="oim"`, Stata's `technique(nr)`), as R's `arima`.
# Stata has no Yule–Walker AR fit: the do-file solves the Yule–Walker
# equations from `corrgram`'s autocorrelations.
#
# The simulated series `ma1.3.s` and `ma1.4.s` (R's `arima.sim` with
# `set.seed(1234)`) cannot be redrawn outside R: they are drawn here with
# NumPy and written to the cache for Stata, so their estimates differ from
# the book's.
#
# **Conditional sum of squares.** R's `method="CSS"` (`sp.arima(method="css")`)
# sets the presample errors to zero and drops the first $p$ observations;
# Stata's `arima, condition` (`sp.arima(method="condition")`) keeps every
# observation and sets the presample values of the demeaned series to zero
# as well. For a pure MA model without a mean (the MA(1) of `ma1.4.s` and
# the IMA(1,1) of the log oil price) the two are the same estimator and are
# compared directly. For the ARMA(1,1) with a mean they differ, so the book's
# CSS fit is printed and Stata's conditional fit is the one compared. With
# `condition` Stata reports the innovation variance $\sigma^2$, not $\sigma$.
#
# Not covered: the model-based bootstrap of the hare AR(3) (`arima.boot`,
# Exhibits 7.10–7.11; `sp.bootstrap_series` resamples the series, not the
# model's innovations).
#
# Original code for this chapter: [`chap7.R`](original/chap7.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import series, sim_path
from tsafit import arima_fit, scalars, yule_walker


def ma1_mom(x):
    """The book's estimate.ma1.mom: theta from r1 (book's sign), NaN if |r1| >= .5."""
    r = sp.corrgram(np.asarray(x, float), lags=1)["AC"].iloc[0]
    return (-1 + np.sqrt(1 - 4 * r**2)) / (2 * r) if abs(r) < 0.5 else np.nan


def ar_ols(x, p):
    """ar.ols: the demeaned series on its first p lags, with an intercept."""
    xd = np.asarray(x, float) - np.mean(x)
    d = pd.DataFrame({"x": xd})
    for j in range(1, p + 1):
        d[f"L{j}"] = d.x.shift(j)
    return sp.regress("x ~ " + " + ".join(f"L{j}" for j in range(1, p + 1)), data=d.dropna())


# %% [markdown]
# ## Exhibit 7.1 — Method-of-moments estimates of MA(1) models
#
# ```r
# estimate.ma1.mom(ma1.2.s); estimate.ma1.mom(ma1.1.s)
# set.seed(1234); ma1.3.s = arima.sim(list(ma=c(.9)), n=60); ma1.4.s = arima.sim(list(ma=c(-0.5)), n=60)
# ```

# %%
rng = np.random.default_rng(1234)
sims = {}
for name, theta in (("ma1_3_s", 0.9), ("ma1_4_s", -0.5)):
    e = rng.standard_normal(61)
    sims[name] = e[1:] + theta * e[:-1]
    pd.DataFrame({name: sims[name]}).to_csv(sim_path(name), index=False, float_format="%.17g")
ex7_1_mom = scalars(ma1_2=ma1_mom(series("ma1.2.s")), ma1_1=ma1_mom(series("ma1.1.s")),
                    ma1_4=ma1_mom(sims["ma1_4_s"]))
print(ex7_1_mom.params.to_string())
print("ma1.3.s:", ma1_mom(sims["ma1_3_s"]))  # |r1| >= .5 gives NA in the book's function too

# %% [markdown]
# The same MA(1) by conditional sum of squares:
#
# ```r
# arima(ma1.4.s, order=c(0,0,1), method='CSS', include.mean=F)
# ```

# %%
ex7_1_css_ma1_4 = arima_fit(sp.arima(sims["ma1_4_s"], order=(0, 0, 1), method="css", trend="n", vce="oim"), variance=True)
print(ex7_1_css_ma1_4.summary())

# %% [markdown]
# ## Exhibits 7.2–7.5 — Yule–Walker, least squares and maximum likelihood for AR models
#
# ```r
# ar(ar1.s, order.max=1, AIC=F, method='yw')   # also 'ols', 'mle'; ar1.2.s, ar2.s, color
# ```

# %%
for nm, x, p in (("ar1", series("ar1.s"), 1), ("ar1_2", series("ar1.2.s"), 1),
                 ("ar2", series("ar2.s"), 2), ("color", series("color"), 1)):
    globals()[f"ex7_2_yw_{nm}"] = yule_walker(x, p)
    globals()[f"ex7_3_ols_{nm}"] = ar_ols(x, p)
    globals()[f"ex7_4_mle_{nm}"] = arima_fit(sp.arima(x, order=(p, 0, 0), vce="oim"))
    print(nm, globals()[f"ex7_2_yw_{nm}"].params.round(4).to_dict(),
          globals()[f"ex7_4_mle_{nm}"].params.round(4).to_dict())

# %% [markdown]
# ## Exhibit 7.6 — ARMA(1,1) by conditional sum of squares and maximum likelihood
#
# ```r
# arima(arma11.s, order=c(1,0,1), method='CSS'); arima(arma11.s, order=c(1,0,1), method='ML')
# ```

# %%
arma11 = series("arma11.s")
print(sp.arima(arma11, order=(1, 0, 1), method="css", vce="oim").params.round(4).to_dict())  # R's CSS
ex7_6_arma11_cond = arima_fit(sp.arima(arma11, order=(1, 0, 1), method="condition", vce="oim"), variance=True)
ex7_6_arma11 = arima_fit(sp.arima(arma11, order=(1, 0, 1), vce="oim"))
print(ex7_6_arma11_cond.summary(), ex7_6_arma11.summary(), sep="\n\n")

# %% [markdown]
# ## Exhibit 7.8 — AR(3) for the square root of the hare abundance
#
# ```r
# arima(sqrt(hare), order=c(3,0,0))
# ```

# %%
ex7_7_hare_ar3 = arima_fit(sp.arima(np.sqrt(series("hare")), order=(3, 0, 0), vce="oim"))
print(ex7_7_hare_ar3.summary())

# %% [markdown]
# ## Exhibit 7.9 — IMA(1,1) for the log oil price by conditional sum of squares and maximum likelihood
#
# ```r
# arima(log(oil.price), order=c(0,1,1), method='CSS'); arima(log(oil.price), order=c(0,1,1), method='ML')
# ```

# %%
lo = np.log(series("oil.price"))
ex7_9_oil_css = arima_fit(sp.arima(lo, order=(0, 1, 1), method="css", vce="oim"), lost=1, variance=True)
ex7_9_oil_ima = arima_fit(sp.arima(lo, order=(0, 1, 1), vce="oim"), lost=1)
print(ex7_9_oil_css.summary(), ex7_9_oil_ima.summary(), sep="\n\n")
