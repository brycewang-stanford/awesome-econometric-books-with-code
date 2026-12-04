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
# # Chapter 4 — A first pass at forecasting
#
# Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020),
# Chapter 4: `forecast-1.do` and `forecast-1a.do` (smoothing forecasts of
# the unemployment rate), with the Holt–Winters forecasts of log real GDP
# that `gdp-1.do` and `gdp-4.do` add in Chapter 6. Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# As in Chapter 3, StatsPAI has no `tssmooth`; the smoothers come from
# [`bk_smooth.py`](bk_smooth.py).
#
# **Not covered.** `forecast-2b.do` forecasts weekly currency with the
# seasonal Holt–Winters smoother (`tssmooth shwinters`, 52 seasons, three
# coefficients chosen by Stata's optimiser), which `bk_smooth` does not
# implement; `forecast-2a.do` only shows the `tsset` error that the
# duplicated weeks cause.
#
# Original code for this chapter: [`forecast-1.do`](original/forecast-1.do),
# [`forecast-1a.do`](original/forecast-1a.do),
# [`forecast-2a.do`](original/forecast-2a.do),
# [`forecast-2b.do`](original/forecast-2b.do), [`gdp-1.do`](original/gdp-1.do)
# and [`gdp-4.do`](original/gdp-4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from bk_data import read_data, tm, tq
from bk_smooth import dexponential, exponential, hwinters
from bkfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
PARITY_NOTES = {
    k: "coefficients chosen by optimisation: Stata's search stops on its own tolerance where the criterion is flat"
    for k in ["sec4_3_gdp1_parms", "sec4_3_gdp1", "sec4_3_gdp4_parms", "sec4_3_gdp4"]
}

# %% [markdown]
# ## 4.1 — EWMA, DEWMA and no-change forecasts (`forecast-1.do`, `forecast-1a.do`)
#
# ```stata
# tssmooth exponential ewma = unrate, parms(0.9)
# generate apr = ewma[736] if _n>736              // April 2009 forecast
# generate dec = ewma[744] if _n>744              // December 2009 forecast
# generate oneewma = ewma - unrate
# generate onenoch = unrate[_n-1] - unrate
# tssmooth dexponential dewma = unrate if date<tm(2009m5), parms(0.5) forecast(35)
# tssmooth dexponential dewma = unrate if date<tm(2010m1), parms(0.5) forecast(27)
# tssmooth dexponential dewma = unrate, parms(0.5)
# generate onedewma = dewma - unrate
# generate int etenth = 10*oneewma
# count if sqewma < 0.04
# quietly summarize sqewma
# display "RMSE(EWMA) = " %6.2f = sqrt(`r(mean)')
# tssmooth hwinters hw = unrate if date<tm(2009m5), parms(0.8 0.3) forecast(35)
# tssmooth hwinters hw = unrate if date<tm(2010m1), parms(0.8 0.3) forecast(27)
# ```
#
# `ewma` at date $t$ is the forecast of $x_t$ made at $t-1$, so
# `ewma - unrate` is a one-step forecast error. `generate int` truncates
# toward zero, as `np.trunc` does.

# %%
m = read_data("monthly")
m = m.dropna(subset=["unrate"]).reset_index(drop=True)
u = f32(m.unrate)
N = len(u)
ewma, _ = exponential(u, 0.9)
apr = np.where(np.arange(N) >= 736, ewma[735], np.nan)
dec = np.where(np.arange(N) >= 744, ewma[743], np.nan)
oneewma = f32(ewma) - u
onenoch = np.r_[np.nan, u[:-1] - u[1:]]
k_apr = int((m.date < tm(2009, 5)).sum())
k_dec = int((m.date < tm(2010, 1)).sum())
d_apr = dexponential(u[:k_apr], 0.5, forecast=35)[0][k_apr:]
d_dec = dexponential(u[:k_dec], 0.5, forecast=27)[0][k_dec:]
dewma, _ = dexponential(u, 0.5)
onedewma = f32(dewma) - u
h_apr = hwinters(u[:k_apr], 0.8, 0.3, forecast=35)[0][k_apr:]
h_dec = hwinters(u[:k_dec], 0.8, 0.3, forecast=27)[0][k_dec:]


def err_stats(e):
    e = e[~np.isnan(e)]
    return {"mean": e.mean(), "rmse": np.sqrt((e ** 2).mean()), "N": len(e)}


sec4_1_apr = scalars(**err_stats(f32(apr) - u))
sec4_1_dec = scalars(**err_stats(f32(dec) - u))
sec4_1_dapr = scalars(**err_stats(f32(d_apr) - u[k_apr:]), first=d_apr[0], last=d_apr[-1])
sec4_1_ddec = scalars(**err_stats(f32(d_dec) - u[k_dec:]), first=d_dec[0], last=d_dec[-1])
sec4_1_hapr = scalars(first=h_apr[0], last=h_apr[-1], mean=h_apr.mean())
sec4_1_hdec = scalars(first=h_dec[0], last=h_dec[-1], mean=h_dec.mean())
sq = {"ewma": oneewma ** 2, "dewma": onedewma ** 2, "noch": onenoch ** 2}
sec4_1_rmse = scalars(**{k: np.sqrt(np.nanmean(v)) for k, v in sq.items()})
sec4_1_share_small = scalars(**{k: 100 * np.sum(v < 0.04) / N for k, v in sq.items()})
tenth = {"e": np.trunc(10 * oneewma), "d": np.trunc(10 * onedewma), "n": np.trunc(10 * onenoch)}
sec4_1_share_tenth = scalars(**{k: 100 * np.sum(np.abs(v) < 2) / N for k, v in tenth.items()})
sec4_1_tenth = scalars(**{f"{k}_{s}": getattr(pd.Series(v), s)() for k, v in tenth.items() for s in ("mean", "std", "min", "max")})
print(sec4_1_rmse.params.round(4))

# %% [markdown]
# ## 4.2 — Holt–Winters forecasts of GDP (`gdp-1.do`, `gdp-4.do`)
#
# ```stata
# generate lrgdp = log(gdp2005)
# tssmooth hwinters hw = lrgdp, forecast(12)
# tssmooth hwinters hw = lrgdp if date<tq(2002q2), forecast(40)
# ```

# %%
q = read_data("quarterly")
lrgdp = f32(np.log(q.gdp2005))
hw1, i1 = hwinters(lrgdp, forecast=12)
sec4_3_gdp1_parms = scalars(a=i1["alpha"], b=i1["beta"])
sec4_3_gdp1 = scalars(**{f"h{h}": hw1[len(lrgdp) + h - 1] for h in (1, 4, 8, 12)})
k = int((q.date < tq(2002, 2)).sum())
hw4, i4 = hwinters(lrgdp[:k], forecast=40)
sec4_3_gdp4_parms = scalars(a=i4["alpha"], b=i4["beta"])
sec4_3_gdp4 = scalars(**{f"h{h}": hw4[k + h - 1] for h in (1, 4, 8, 20, 40)})
print(sec4_3_gdp1_parms.params, sec4_3_gdp4_parms.params)
