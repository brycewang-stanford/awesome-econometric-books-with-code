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
# # Chapter 8 — Backtesting and stress testing
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R (book) | StatsPAI / Python | Stata |
# |---|---|---|
# | EWMA, moving-window `sd`, historical simulation | `sp.rolling_var(method="ewma" \| "normal" \| "historical")` | Mata |
# | `ugarchfit` GARCH(1,1) on each window | `sp.garch(100*window, mean=False, constraints="positive_variance")`, `.forecast(1)` | `arch ... in t1/t2, noconstant arch(1) garch(1)`, `predict, variance` |
# | violation ratio, `bern_test`, `ind_test`, normalised ES (Listings 8.7–8.17) | `sp.var_backtest` | the book's functions in Mata |
#
# The data are the index log returns of Listing 8.1 (N = 5676), an
# estimation window of WE = 1000 days, p = 0.01, so 4676 forecast days.
# `sp.rolling_var` forecasts day t from the returns up to day t − 1, as the
# book's loop does, and reports the VaR on the scale of the returns (the
# book's VaR is its negative, the portfolio value being 1).
#
# **The GARCH backtest is thinned.** The book refits the GARCH model on each
# of the 4676 windows. `sp.garch` takes about 0.25 s per fit here, so the
# full loop would take some 20 minutes on every run of this script. The script fits
# every 50th window (94 forecasts, days 1001, 1051, …, 5651) and compares
# those VaR forecasts one by one with Stata's; the violation ratio and the
# coverage tests of the GARCH model, which need all 4676 forecasts, are not
# computed. Each window is fitted to the returns in percent on both sides
# and the VaR converted back. Stata fits each window on its own (`keep in
# t1/t2`), as the book does: `arch ... in t1/t2` on the full data starts the
# variance recursion differently. EWMA, MA and HS use all 4676 days.
#
# **The GARCH constraint.** Stata's `arch` maximises the likelihood without
# a stationarity constraint. In 13 of the 94 windows (days 3201–3951) its
# maximum has α + β between 1.0002 and 1.0045. `sp.garch` keeps α + β < 1 by
# default, as rugarch (the book's package) does, and would stop on that
# boundary there; `constraints="positive_variance"` drops the constraint, as
# Stata does, and only asks that every variance be positive. StatsPAI warns
# on each such window; the script counts them.
#
# Listing 8.15 does not restart the EWMA variance: it continues from the
# value the loop of Listing 8.5 left in `s11`. This is reproduced as written.
#
# Original code for this chapter: [`ch08.R`](original/ch08.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from scipy.stats import norm
from frf_data import read
from frffit import scalars, vec

# %% [markdown]
# ## Listing 8.3 — Set the backtest up: the EWMA variance after the first window
#
# ```r
# p = read.csv('index.csv'); y = diff(log(p$Index)); WE = 1000; p = 0.01; l1 = ceiling(WE*p)
# portfolio_value = 1; lambda = 0.94; s11 = var(y); for(t in 2:WE) s11=lambda*s11+(1-lambda)*y[t-1]^2
# ```
#
# `init="full"` starts the EWMA at `var(y)` of the whole series, as the book
# does. `window=1` gives the EWMA variance of every day from day 2 on; the
# book's `s11` after this loop is that of day WE.

# %%
y = np.diff(np.log(read("index")["Index"].to_numpy()))
n, WE, p, value, lam = len(y), 1000, 0.01, 1, 0.94
z = norm.ppf(p)
ewma_all = sp.rolling_var(y, window=1, alpha=p, method="ewma", lam=lam, init="full").forecasts
ex8_3_init = ewma_all["sigma"].loc[WE - 1] ** 2    # 0-based row of day WE
print(ex8_3_init)

# %% [markdown]
# ## Listing 8.5 — Running the backtest: EWMA, MA and HS on every day
#
# ```r
# for (t in (WE+1):length(y)){ t1 = t-WE; t2 = t-1; window = y[t1:t2]
#   s11 = lambda*s11 + (1-lambda)*y[t-1]^2
#   VaR[t,1] = -qnorm(p) * sqrt(s11) * portfolio_value          # EWMA
#   VaR[t,2] = - sd(window) * qnorm(p)*portfolio_value          # MA
#   ys = sort(window); VaR[t,3] = -ys[l1]*portfolio_value       # HS
#   ... GARCH(1,1) ... }
# ```
#
# MA: the normal VaR with mean zero, `sd(window) * qnorm(p)`
# (`zero_mean=True`); HS: the `ceiling(WE*p)`-th smallest return of the
# window (`type=1`), and with `es_rule="order"` the ES of Listing 8.15, the
# mean of those `ceiling(WE*p)` returns.

# %%
fc = {
    "ewma": sp.rolling_var(y, window=WE, alpha=p, method="ewma", lam=lam, init="full").forecasts,
    "ma": sp.rolling_var(y, window=WE, alpha=p, method="normal", zero_mean=True).forecasts,
    "hs": sp.rolling_var(y, window=WE, alpha=p, method="historical", type=1, es_rule="order").forecasts,
}
s11_after_backtest = fc["ewma"]["sigma"].iloc[-1] ** 2

# %% [markdown]
# The GARCH(1,1) forecast on every 50th window (see the top of the chapter).

# %%
garch_days = list(range(WE + 1, n + 1, 50))
garch_var, garch_ll, garch_ab = [], [], []
for t in garch_days:
    window = y[t - WE - 1:t - 1]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # alpha + beta >= 1: counted below
        g = sp.garch(100 * window, mean=False, vce="oim", constraints="positive_variance")
    garch_var.append(-np.sqrt(float(g.forecast(1)[0])) / 100 * z * value)
    garch_ll.append(g.log_likelihood)
    garch_ab.append(g.persistence)
ex8_5_garch_var = vec("v", garch_var)
ex8_5_garch_ll = vec("ll", garch_ll)          # log likelihood of each window
ex8_5_garch_persist = vec("ab", garch_ab)     # alpha + beta of each window
print(len(garch_days), "GARCH forecasts; first and last:", garch_var[0], garch_var[-1])
print(sum(a >= 1 for a in garch_ab), "windows with alpha + beta >= 1, the largest", max(garch_ab))

# %% [markdown]
# ## Listing 8.7 — Violation ratios and the volatility of the VaR forecasts
#
# ```r
# for (i in 1:4){ VR = sum(y[(WE+1):length(y)]< -VaR[(WE+1):length(y),i])/(p*(length(y)-WE))
#   s = sd(VaR[(WE+1):length(y),i]); cat(i,"VR",VR,"VaR vol",s,"\n") }
# ```
#
# `sp.var_backtest` counts a violation when the return is below the VaR;
# its `violation_ratio` is the book's VR. The volatility of the VaR is the
# standard deviation of the forecasts.

# %%
names = ["ewma", "ma", "hs"]
bt = {m: sp.var_backtest(fc[m]["return"], fc[m]["var"], alpha=p) for m in names}
vr = {m: scalars(VR=bt[m].violation_ratio, vol=fc[m]["var"].std(ddof=1)) for m in names}
ex8_7_vr_ewma, ex8_7_vr_ma, ex8_7_vr_hs = vr["ewma"], vr["ma"], vr["hs"]
for m in names:
    print(m, vr[m].params.to_dict())

# %% [markdown]
# ## Listings 8.9–8.13 — Bernoulli coverage and independence tests
#
# ```r
# bern_test=function(p,v){ lv=length(v); sv=sum(v); al=log(p)*sv+log(1-p)*(lv-sv)
#   bl=log(sv/lv)*sv +log(1-sv/lv)*(lv-sv); return(-2*(al-bl)) }
# ind_test=function(V){ ... transition counts V_00, V_01, V_10, V_11 ... return(-2*(al-bl)) }
# for (i in 1:4){ q = y[W1:length(y)] < -VaR[W1:length(y),i]; v = VaRa*0; v[q,i] = 1
#   ber = bern_test(p,v[,i]); ind = ind_test(v[,i]) ... 1-pchisq(ber,1) ... }
# ```
#
# `lr_uc` is the book's `bern_test` (Kupiec) and `lr_ind` its `ind_test`
# (Christoffersen), each with a χ²(1) p-value.

# %%
tests = {m: scalars(bern=bt[m].lr_uc, bern_p=bt[m].p_uc, ind=bt[m].lr_ind, ind_p=bt[m].p_ind)
         for m in names}
ex8_13_ewma, ex8_13_ma, ex8_13_hs = tests["ewma"], tests["ma"], tests["hs"]
for m in names:
    print(m, tests[m].params.to_dict())

# %% [markdown]
# ## Listings 8.15–8.17 — Backtesting ES: the normalised ES test
#
# ```r
# for (t in (WE+1):length(y)){ t1 = t-WE; t2 = t-1; window = y[t1:t2]
#   s11 = lambda * s11 + (1-lambda) * y[t-1]^2
#   VaR2[t,1] = -qnorm(p) * sqrt(s11) * portfolio_value; ES[t,1] = sqrt(s11) * dnorm(qnorm(p)) / p
#   ys = sort(window); VaR2[t,2] = -ys[l1] * portfolio_value; ES[t,2] = -mean(ys[1:l1]) * portfolio_value }
# for (i in 1:2){ q = ya <= -VaRa[,i]; nES = mean(ya[q] / -ESa[q,i]) }
# ```
#
# The book's second loop does not restart the EWMA: it starts from the
# variance the first loop ended with (that of the last day). `init=` sets
# that variance for day WE, the first row of `y[WE-1:]`, and the recursion
# then runs over days WE + 1, ..., n as in the book. `var_backtest(es=)`
# gives the normalised ES, the mean of return / ES over the violations.

# %%
ewma_es = sp.rolling_var(y[WE - 1:], window=1, alpha=p, method="ewma", lam=lam,
                         init=s11_after_backtest).forecasts
nes = [sp.var_backtest(f["return"], f["var"], alpha=p, es=f["es"]).nes
       for f in (ewma_es, fc["hs"])]
ex8_17_nes = scalars(ewma=nes[0], hs=nes[1])
print(ex8_17_nes)
