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
# the unemployment rate), `forecast-2b.do` (seasonal Holt–Winters forecasts
# of the currency component of M1), with the Holt–Winters forecasts of log
# real GDP that `gdp-1.do` and `gdp-4.do` add in Chapter 6. Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# As in Chapter 3, the smoothers are `sp.tssmooth`, Stata's `tssmooth`
# with its start-up rules. `forecast-2a.do` only shows the `tsset` error
# that the duplicated weeks cause, and is not run. Where Stata chooses the
# smoothing constants, the do-file carries its search on to the minimum
# ([`stata/tsspolish.ado`](stata/tsspolish.ado)).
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
import statspai as sp
from bk_data import mdy, read_data, tm, tq
from bk_smooth import hwinters
from bkfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)


def smooth(x, method, **kw):
    """tssmooth through sp.tssmooth: the new variable and its estimated
    parameters (`r(alpha)`, `r(beta)`)."""
    r = sp.tssmooth(np.asarray(x, float), method=method, **kw)
    return r.smoothed.to_numpy(), r.params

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
ewma, _ = smooth(u, "exponential", alpha=0.9)
apr = np.where(np.arange(N) >= 736, ewma[735], np.nan)
dec = np.where(np.arange(N) >= 744, ewma[743], np.nan)
oneewma = f32(ewma) - u
onenoch = np.r_[np.nan, u[:-1] - u[1:]]
k_apr = int((m.date < tm(2009, 5)).sum())
k_dec = int((m.date < tm(2010, 1)).sum())
d_apr = smooth(u[:k_apr], "dexponential", alpha=0.5, forecast=35)[0][k_apr:]
d_dec = smooth(u[:k_dec], "dexponential", alpha=0.5, forecast=27)[0][k_dec:]
dewma, _ = smooth(u, "dexponential", alpha=0.5)
onedewma = f32(dewma) - u
h_apr = smooth(u[:k_apr], "hwinters", alpha=0.8, beta=0.3, forecast=35)[0][k_apr:]
h_dec = smooth(u[:k_dec], "hwinters", alpha=0.8, beta=0.3, forecast=27)[0][k_dec:]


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
# ## 4.2 — Seasonal Holt–Winters forecasts of currency (`forecast-2b.do`)
#
# ```stata
# use currcomp
# generate lcc = log(currcomp)
# generate wdate = wofd(date)
# drop if wdate==wdate[_n-1]
# tsset wdate, weekly
# tssmooth shwinters shw = lcc, forecast(104)
# tssmooth shwinters backtest = lcc if wdate<=tw(2000w17), forecast(500)
# ```
#
# Stata's weeks (`wofd`) put the last 8 or 9 days of a year in week 52, so
# a few years have two observations in that week; the book keeps the first.
# With 52 seasons (`period=52`), the seasonal model is multiplicative and
# its start values come from the first half of the years (`samp0`), as in
# Stata. The three coefficients are chosen by minimising the sum of squared
# one-step forecast errors; the reference run uses tight tolerances for the
# full sample.

# %%
cc = read_data("currcomp")
doy = cc.date - np.array([mdy(1, 1, int(y)) for y in cc.year])
cc["wdate"] = 52 * (cc.year - 1960) + np.minimum(doy // 7, 51)   # Stata's wofd()
cc = cc[cc.wdate != cc.wdate.shift()].reset_index(drop=True)
lcc = f32(np.log(cc.currcomp))
shw_fit = sp.tssmooth(lcc, method="shwinters", period=52, forecast=104)
shw = f32(shw_fit.smoothed)
T = len(lcc)
p = shw_fit.params
sec4_2_shw_parms = scalars(a=p["alpha"], b=p["beta"], g=p["gamma"])
sec4_2_shw_state = scalars(s1_0=shw_fit.initial["s1_0"], s2_0=shw_fit.initial["s2_0"],
                           level=shw_fit.final["level"], slope=shw_fit.final["slope"], rmse=shw_fit.rmse)
sec4_2_shw = scalars(t1=shw[0], t2=shw[1], tT=shw[T - 1], **{f"h{h}": shw[T + h - 1] for h in (1, 26, 52, 104)})
print(sec4_2_shw_parms.params)

# %%
kb = int((cc.wdate <= 52 * (2000 - 1960) + 16).sum())     # wdate <= tw(2000w17)
bt_fit = sp.tssmooth(lcc[:kb], method="shwinters", period=52, forecast=500)
bt = f32(bt_fit.smoothed)
p = bt_fit.params
sec4_2_backtest_parms = scalars(a=p["alpha"], b=p["beta"], g=p["gamma"])
sec4_2_backtest = scalars(**{f"h{h}": bt[kb + h - 1] for h in (1, 100, 250, 500)})
print(sec4_2_backtest_parms.params, "rss", bt_fit.rss)


# %% [markdown]
# ## 4.3 — Holt–Winters forecasts of GDP (`gdp-1.do`, `gdp-4.do`)
#
# ```stata
# generate lrgdp = log(gdp2005)
# tssmooth hwinters hw = lrgdp, forecast(12)
# tssmooth hwinters hw = lrgdp if date<tq(2002q2), forecast(40)
# ```
#
# Both programs choose α and β by minimising the sum of squared one-step
# errors, and α goes to its bound of 1. On the full sample that sum has
# two local minima in β: Stata stops at the one near β = 0.295, while
# `sp.tssmooth` finds the lower one near β = 0.019 (printed below, not
# compared). To reproduce the book's forecasts, `gdp-1.do` is run with
# [`bk_smooth.hwinters`](bk_smooth.py), whose bounded search lands where
# Stata's does. The shorter sample of `gdp-4.do` has a single minimum and
# uses `sp.tssmooth`.

# %%
q = read_data("quarterly")
lrgdp = f32(np.log(q.gdp2005))
hw1, i1 = hwinters(lrgdp, forecast=12)
glob = sp.tssmooth(lrgdp, method="hwinters")
print("bk_smooth:", i1["alpha"], i1["beta"], "SSE", i1["rss"], "| sp.tssmooth:", glob.params, "SSE", glob.rss)
sec4_3_gdp1_parms = scalars(a=i1["alpha"], b=i1["beta"])
sec4_3_gdp1 = scalars(**{f"h{h}": hw1[len(lrgdp) + h - 1] for h in (1, 4, 8, 12)})
k = int((q.date < tq(2002, 2)).sum())
hw4, i4 = smooth(lrgdp[:k], "hwinters", forecast=40)
sec4_3_gdp4_parms = scalars(a=i4["alpha"], b=i4["beta"])
sec4_3_gdp4 = scalars(**{f"h{h}": hw4[k + h - 1] for h in (1, 4, 8, 20, 40)})
print(sec4_3_gdp1_parms.params, sec4_3_gdp4_parms.params)

# %%
_POLISH = ("Stata settings: tsspolish.ado carries tssmooth's own search, on the logit scale that cannot reach a "
           "bound, on to the minimum of its sum of squares; the default command stops at ")
PARITY_NOTES = {
    **{k: _POLISH + "alpha = 0.999990, beta = 0.293604 instead of 1, 0.294709. The sum of squares has a second, lower "
                    "minimum near beta = 0.019, which sp.tssmooth finds by default; bk_smooth.py stays at Stata's"
       for k in ("sec4_3_gdp1_parms", "sec4_3_gdp1")},
    **{k: _POLISH + "alpha = 0.999992, beta = 0.006258 instead of 1, 0.006179"
       for k in ("sec4_3_gdp4_parms", "sec4_3_gdp4")},
    **{k: _POLISH + "alpha = 0.422173, beta = 6.5e-6, gamma = 0.384869 instead of 0.421674, 0, 0.385086"
       for k in ("sec4_2_backtest_parms", "sec4_2_backtest")},
    "sec4_2_shw_parms": "Stata settings: tolerances of 1e-12; the default command stops at beta = 0.00302445 instead "
                        "of 0.00302442, with alpha and gamma equal to 6 digits",
}
