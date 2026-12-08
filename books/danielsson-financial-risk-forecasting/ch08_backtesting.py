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
# | EWMA, moving-window `sd`, historical simulation | NumPy | Mata |
# | `ugarchfit` GARCH(1,1) on each window | `sp.garch(100*window, mean=False)`, `.forecast(1)` | `arch ... in t1/t2, noconstant arch(1) garch(1)`, `predict, variance` |
# | `bern_test`, `ind_test` (Listings 8.9, 8.11) | NumPy ports of the book's functions | the same in Mata |
#
# The data are the index log returns of Listing 8.1 (N = 5676), an
# estimation window of WE = 1000 days, p = 0.01, so 4676 forecast days.
# StatsPAI has no VaR backtesting functions (violation ratio, the Kupiec
# Bernoulli coverage test, the Christoffersen independence test, the ES
# backtest); they are NumPy here, compared with Stata as plain numbers.
#
# **The GARCH backtest is thinned.** The book refits the GARCH model on each
# of the 4676 windows. `sp.garch` takes about 0.35 s per fit on returns in
# percent (1.3 s on the raw returns), so the full loop would take almost
# half an hour on every run of this script. The script fits
# every 50th window (94 forecasts, days 1001, 1051, …, 5651) and compares
# those VaR forecasts one by one with Stata's; the violation ratio and the
# coverage tests of the GARCH model, which need all 4676 forecasts, are not
# computed. Each window is fitted to the returns in percent on both sides
# and the VaR converted back. Stata fits each window on its own (`keep in
# t1/t2`), as the book does: `arch ... in t1/t2` on the full data starts the
# variance recursion differently. EWMA, MA and HS use all 4676 days.
#
# Listing 8.15 does not restart the EWMA variance: it continues from the
# value the loop of Listing 8.5 left in `s11`. This is reproduced as written.
#
# Original code for this chapter: [`ch08.R`](original/ch08.R)
# ([sources and licence](original/README.md)).

# %%
import math

import numpy as np
import statspai as sp
from scipy.stats import chi2, norm
from frf_data import read
from frffit import scalars, vec

_BOUNDARY = ("in 13 of the 94 windows (days 3201-3951) Stata's maximum has alpha + beta > 1 (up to 1.0045); "
             "sp.garch keeps alpha + beta < 1 and stops on the boundary, with a log likelihood 0.001-0.40 lower "
             "(rugarch, the book's package, imposes the same stationarity constraint by default); "
             "the other 81 windows match to 1e-6")
PARITY_NOTES = {
    "ex8_5_garch_var": "StatsPAI difference: " + _BOUNDARY + "; the VaR forecasts of the 13 windows differ by up to 3.2%",
    "ex8_5_garch_ll": "StatsPAI difference: " + _BOUNDARY,
    "ex8_5_garch_persist": "StatsPAI difference: " + _BOUNDARY,
}

# %% [markdown]
# ## Listing 8.3 — Set the backtest up: the EWMA variance after the first window
#
# ```r
# p = read.csv('index.csv'); y = diff(log(p$Index)); WE = 1000; p = 0.01; l1 = ceiling(WE*p)
# portfolio_value = 1; lambda = 0.94; s11 = var(y); for(t in 2:WE) s11=lambda*s11+(1-lambda)*y[t-1]^2
# ```

# %%
y = np.diff(np.log(read("index")["Index"].to_numpy()))
n, WE, p, value, lam = len(y), 1000, 0.01, 1, 0.94
l1 = math.ceil(WE * p)
z = norm.ppf(p)
s11 = np.var(y, ddof=1)
for t in range(2, WE + 1):                  # R's t = 2..WE
    s11 = lam * s11 + (1 - lam) * y[t - 2] ** 2
ex8_3_init = s11
print(s11)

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

# %%
days = range(WE + 1, n + 1)                 # R's t
VaR = np.full((n, 3), np.nan)
for t in days:
    window = y[t - WE - 1:t - 1]
    s11 = lam * s11 + (1 - lam) * y[t - 2] ** 2
    VaR[t - 1, 0] = -z * np.sqrt(s11) * value
    VaR[t - 1, 1] = -np.std(window, ddof=1) * z * value
    VaR[t - 1, 2] = -np.sort(window)[l1 - 1] * value
s11_after_backtest = s11

# %% [markdown]
# The GARCH(1,1) forecast on every 50th window (see the top of the chapter).

# %%
garch_days = list(range(WE + 1, n + 1, 50))
garch_var, garch_ll, garch_ab = [], [], []
for t in garch_days:
    window = y[t - WE - 1:t - 1]
    g = sp.garch(100 * window, mean=False, vce="oim")
    garch_var.append(-np.sqrt(float(g.forecast(1)[0])) / 100 * z * value)
    garch_ll.append(g.log_likelihood)
    garch_ab.append(g.persistence)
ex8_5_garch_var = vec("v", garch_var)
ex8_5_garch_ll = vec("ll", garch_ll)          # log likelihood of each window
ex8_5_garch_persist = vec("ab", garch_ab)     # alpha + beta of each window
print(len(garch_days), "GARCH forecasts; first and last:", garch_var[0], garch_var[-1])

# %% [markdown]
# ## Listing 8.7 — Violation ratios and the volatility of the VaR forecasts
#
# ```r
# for (i in 1:4){ VR = sum(y[(WE+1):length(y)]< -VaR[(WE+1):length(y),i])/(p*(length(y)-WE))
#   s = sd(VaR[(WE+1):length(y),i]); cat(i,"VR",VR,"VaR vol",s,"\n") }
# ```

# %%
ya = y[WE:]
VaRa = VaR[WE:]
names = ["ewma", "ma", "hs"]
vr = {}
for i, m in enumerate(names):
    vr[m] = scalars(VR=np.sum(ya < -VaRa[:, i]) / (p * (n - WE)), vol=np.std(VaRa[:, i], ddof=1))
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


# %%
def bern_test(p, v):
    lv, sv = len(v), v.sum()
    al = np.log(p) * sv + np.log(1 - p) * (lv - sv)
    bl = np.log(sv / lv) * sv + np.log(1 - sv / lv) * (lv - sv)
    return -2 * (al - bl)


def ind_test(V):
    a, b = V[:-1], V[1:]
    v00 = np.sum((a == 0) & (b == 0)); v01 = np.sum((a == 0) & (b == 1))
    v10 = np.sum((a == 1) & (b == 0)); v11 = np.sum((a == 1) & (b == 1))
    p00, p01 = v00 / (v00 + v01), v01 / (v00 + v01)
    p10, p11 = v10 / (v10 + v11), v11 / (v10 + v11)
    hat_p = (v01 + v11) / (v00 + v01 + v10 + v11)
    al = np.log(1 - hat_p) * (v00 + v10) + np.log(hat_p) * (v01 + v11)
    bl = np.log(p00) * v00 + np.log(p01) * v01 + np.log(p10) * v10 + np.log(p11) * v11
    return -2 * (al - bl)


tests = {}
for i, m in enumerate(names):
    v = (ya < -VaRa[:, i]).astype(float)
    ber, ind = bern_test(p, v), ind_test(v)
    tests[m] = scalars(bern=ber, bern_p=1 - chi2.cdf(ber, 1), ind=ind, ind_p=1 - chi2.cdf(ind, 1))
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

# %%
s11 = s11_after_backtest
VaR2 = np.full((n, 2), np.nan)
ES = np.full((n, 2), np.nan)
for t in days:
    window = y[t - WE - 1:t - 1]
    s11 = lam * s11 + (1 - lam) * y[t - 2] ** 2
    VaR2[t - 1, 0] = -z * np.sqrt(s11) * value
    ES[t - 1, 0] = np.sqrt(s11) * norm.pdf(z) / p
    ys = np.sort(window)
    VaR2[t - 1, 1] = -ys[l1 - 1] * value
    ES[t - 1, 1] = -ys[:l1].mean() * value
nes = []
for i in range(2):
    q = ya <= -VaR2[WE:, i]
    nes.append(np.mean(ya[q] / -ES[WE:, i][q]))
ex8_17_nes = scalars(ewma=nes[0], hs=nes[1])
print(ex8_17_nes)
