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
# # Chapter 3 — Time series regression and exploratory data analysis
#
# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R*
# (2nd ed., 2026), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (astsa) | Stata | StatsPAI |
# |---|---|---|
# | `trend(x, results=TRUE)`, `lm`, `ttable(fit, vif=TRUE)` | `regress`, `estat vif` | `sp.regress`, `sp.vif` |
# | `summary(aov(y ~ Z))` | `regress` (`e(mss)`, `e(rss)`, `e(F)`) | residuals of `sp.regress` |
# | `acf1(x, H)` | `corrgram x, lags(H)` | `sp.corrgram(x, lags=H)` |
# | `nls(x ~ A*cos(2*pi*omega*t + phi))` | `nl` | `sp.nls` |
# | `ksmooth(t, x, "normal", bandwidth=b)` | `lpoly x t, degree(0) kernel(gaussian) bwidth()` | `sp.lpoly(degree=0, kernel="gaussian")` |
#
# `ttable` prints the coefficients of `lm`, so the book's numbers are those
# of `regress`. The simulated examples (after eq. 3.3, 3.16, 3.17) draw
# their noise in NumPy with the book's seed numbers; R's generator gives
# other numbers, so the estimates differ from the printed ones, but Stata
# reads the same draws from a CSV file and the comparison is exact.
#
# `ksmooth` with `kernel="normal"` scales the normal kernel so that its
# quartiles are at $\pm b/4$: its standard deviation is $0.3706506\,b$.
# StatsPAI and Stata take the standard deviation as the bandwidth.
#
# **Not covered.** The lowess trends of Examples 3.20 and 3.21 run with
# `sp.lowess(convention="r")` below (R's `lowess`, with its three robustness
# iterations) but are not compared: Stata's `lowess` has no robustness
# iterations, so it computes another smoother. The STL decomposition of
# Example 3.22 (`stl(x, s.window=15)`) runs with `sp.stl` below but is not
# compared: Stata has no STL. The scatterplot matrices, lag plots and Q-Q
# plots of Examples 3.6, 3.14 and 3.15 are graphics only.
#
# Original code for this chapter:
# [`Rcode.md`, Chapter 3](original/Rcode.md#L299-L575)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsda_data import read, series, sim_path
from tsdafit import acf_fit, scalars, vector


def anova(r, y):
    """aov(y ~ Z) with one matrix term Z: model and residual sums of squares, F."""
    e = np.asarray(r.residuals())
    rss = float(e @ e)
    tss = float(((y - y.mean()) ** 2).sum())
    return scalars(mss=tss - rss, rss=rss, F=r.diagnostics["F-statistic"])


def vif(d, xs):
    return vector("vif", sp.vif(d, xs)["VIF"])


# %% [markdown]
# ## Example 3.1 — A linear trend for salmon prices
#
# ```r
# trend(salmon, lwd=2, results=TRUE, ci=FALSE)   # lm(salmon ~ time(salmon))
# ```

# %%
salmon = series("salmon")
dsal = pd.DataFrame({"salmon": salmon.to_numpy(), "time": salmon.index.to_numpy()})
ex3_1 = sp.regress("salmon ~ time", data=dsal)
print(ex3_1.summary())

# %% [markdown]
# ## $R^2$ is not a measure of linearity (after eq. 3.3)
#
# ```r
# set.seed(1984)
# t = 1:10;  w = rnorm(10)
# x = t + w;   summary(lm(x ~ t))$r.sq
# x = t + 3*w; summary(lm(x ~ t))$r.sq
# ```

# %%
rng = np.random.default_rng(1984)
dr2 = pd.DataFrame({"t": np.arange(1, 11, dtype=float), "w": rng.standard_normal(10)})
dr2.to_csv(sim_path("sec3_1"), index=False, float_format="%.17g")
r2 = [sp.regress("x ~ t", data=dr2.assign(x=dr2.t + k * dr2.w)).diagnostics["R-squared"] for k in (1, 3)]
sec3_1_r2 = scalars(r2_w=r2[0], r2_3w=r2[1])
print(sec3_1_r2.params)

# %% [markdown]
# ## Example 3.2 — Unemployment and the economy (`econ5`)
#
# ```r
# gecon5 = diff(log(econ5))
# ttable( lm(unemp~ time(unemp) + . , data=econ5), vif=TRUE)
# ttable( lm(unemp~ . , data=econ5), vif=TRUE)  # not shown
# ttable( lm(unemp~ . , data=gecon5), vif=TRUE)
# gnpp = resid( lm(gnp~ consum + govinv + prinv, data=gecon5) )
# ttable(lm(unemp~ gnpp + consum + govinv + prinv, data=gecon5), vif=TRUE)
# res = resid( lm(unemp~ gnpp + consum + govinv + prinv, data=gecon5, na.action=NULL) )
# acf1(res)
# ```

# %%
econ5 = read("econ5").astype(float)
e5 = econ5.reset_index()
X5 = ["gnp", "consum", "govinv", "prinv"]
ex3_2 = sp.regress("unemp ~ time + gnp + consum + govinv + prinv", data=e5)
ex3_2_vif = vif(e5, ["time"] + X5)
ex3_2_notrend = sp.regress("unemp ~ gnp + consum + govinv + prinv", data=e5)
ex3_2_notrend_vif = vif(e5, X5)
g5 = np.log(econ5).diff().dropna().reset_index(drop=True)
ex3_2_growth = sp.regress("unemp ~ gnp + consum + govinv + prinv", data=g5)
ex3_2_growth_vif = vif(g5, X5)
g5["gnpp"] = np.asarray(sp.regress("gnp ~ consum + govinv + prinv", data=g5).residuals())
ex3_2_gnpp = sp.regress("unemp ~ gnpp + consum + govinv + prinv", data=g5)
ex3_2_gnpp_vif = vif(g5, ["gnpp", "consum", "govinv", "prinv"])
ex3_2_acf = acf_fit(np.asarray(ex3_2_gnpp.residuals()), 23)   # acf1's default: ceiling(10 + sqrt(160))
print(ex3_2.summary(), ex3_2_gnpp.summary(), sep="\n")

# %% [markdown]
# ## Example 3.6 — Pollution, temperature and mortality
#
# ```r
# Z = cbind(trnd=time(cmort), tempr, tempr^2, part)
# ttable( lm(cmort~ Z, na.action=NULL), vif=TRUE )
# summary( aov(cmort~ Z) ) # Table 3.1
# ```

# %%
lap = read("lap")
mort = pd.DataFrame({"cmort": series("cmort").to_numpy(), "trnd": lap.index.to_numpy(),
                     "tempr": series("tempr").to_numpy(), "part": series("part").to_numpy(),
                     "co": lap["co"].to_numpy(float)})
mort["tempr2"] = mort.tempr ** 2
ex3_6 = sp.regress("cmort ~ trnd + tempr + tempr2 + part", data=mort)
ex3_6_vif = vif(mort, ["trnd", "tempr", "tempr2", "part"])
ex3_6_anova = anova(ex3_6, mort.cmort)
print(ex3_6.summary())

# %% [markdown]
# ## Example 3.7 — Adding carbon monoxide
#
# ```r
# ttable( lm(cmort~ Z + co, data=lap), vif=TRUE )
# cop  = resid(lm(co~ part, data=lap))  # partial out particulates from co
# temp = tempr - mean(tempr)            # center temperature
# Z    = cbind(trnd=time(cmort), temp, temp^2, part, cop)
# ttable( lm(cmort~ Z), vif=TRUE)
# ```

# %%
ex3_7_co = sp.regress("cmort ~ trnd + tempr + tempr2 + part + co", data=mort)
ex3_7_co_vif = vif(mort, ["trnd", "tempr", "tempr2", "part", "co"])
mort["cop"] = np.asarray(sp.regress("co ~ part", data=mort).residuals())
mort["temp"] = mort.tempr - mort.tempr.mean()
mort["temp2"] = mort.temp ** 2
ex3_7 = sp.regress("cmort ~ trnd + temp + temp2 + part + cop", data=mort)
ex3_7_vif = vif(mort, ["trnd", "temp", "temp2", "part", "cop"])
print(ex3_7.summary())

# %% [markdown]
# ## Example 3.8 — Predator and prey (Lotka–Volterra)
#
# ```r
# prdpry = ts.intersect(L=Lynx, L1=lag(Lynx,-1), H1=lag(Hare,-1), dframe=TRUE)
# fit    = lm(L~ L1 + L1:H1, data=prdpry, na.action=NULL)
# ttable(fit); acf1(resid(fit))
# ```

# %%
lynx = pd.DataFrame({"L": series("Lynx").to_numpy(), "H": series("Hare").to_numpy()})
lynx["L1"], lynx["H1"] = lynx.L.shift(1), lynx.H.shift(1)
lynx["L1H1"] = lynx.L1 * lynx.H1
lynx = lynx.dropna().reset_index(drop=True)
ex3_8 = sp.regress("L ~ L1 + L1H1", data=lynx)
ex3_8_acf = acf_fit(np.asarray(ex3_8.residuals()), 20)   # acf1's default for n = 90
print(ex3_8.summary())

# %% [markdown]
# ## Example 3.12 — Detrending and differencing salmon prices
#
# ```r
# acf1(detrend(salmon), 48)   # residuals of lm(salmon ~ time(salmon))
# acf1(diff(salmon), 48)
# ```

# %%
ex3_12_detrended = acf_fit(np.asarray(ex3_1.residuals()), 48)
ex3_12_diff = acf_fit(np.diff(salmon.to_numpy()), 48)

# %% [markdown]
# ## Example 3.13 — Drift in global land temperature
#
# ```r
# acf1(diff(gtemp_land))
# mean(window(diff(gtemp_land), end=1979))   # drift before 1980
# mean(window(diff(gtemp_land), start=1980)) # drift after 1980
# ```

# %%
gl = series("gtemp_land")
dg = gl.diff().dropna()
ex3_13_acf = acf_fit(dg.to_numpy(), 24)   # acf1's default: ceiling(10 + sqrt(173))
ex3_13 = scalars(before=dg[dg.index <= 1979].mean(), after=dg[dg.index >= 1980].mean())
print(ex3_13.params)

# %% [markdown]
# ## Example 3.16 — Estimating a sinusoid by regression
#
# ```r
# set.seed(90210)
# x  = 2*cos(2*pi*1:500/50 + .6*pi) + rnorm(500,0,5)
# z1 = cos(2*pi*1:500/50); z2 = sin(2*pi*1:500/50)
# ttable(fit <- lm(x~ 0 + z1 + z2))
# ```

# %%
rng = np.random.default_rng(90210)
t = np.arange(1, 501, dtype=float)
w16 = 5 * rng.standard_normal(500)
pd.DataFrame({"t": t, "w": w16}).to_csv(sim_path("ex3_16"), index=False, float_format="%.17g")
s16 = pd.DataFrame({"x": 2 * np.cos(2 * np.pi * t / 50 + .6 * np.pi) + w16,
                    "z1": np.cos(2 * np.pi * t / 50), "z2": np.sin(2 * np.pi * t / 50)})
ex3_16 = sp.regress("x ~ 0 + z1 + z2", data=s16)
print(ex3_16.summary())

# %% [markdown]
# ## Example 3.17 — Nonlinear regression for a sinusoid
#
# ```r
# set.seed(90210)
# t = 1:500
# x = 2*cos(2*pi*(t+15)/50) + rnorm(500,0,5)
# summary(fit <- nls(x~ A*cos(2*pi*omega*t + phi), start=list(A=10, omega=1/55, phi=0)))
# ```
# The noise is the same draw as in Example 3.16 (the book resets the seed).

# %%
s17 = pd.DataFrame({"t": t, "x": 2 * np.cos(2 * np.pi * (t + 15) / 50) + w16})
ex3_17 = sp.nls("x ~ {A} * cos(2 * 3.141592653589793 * {omega} * t + {phi})", data=s17,
                start={"A": 10, "omega": 1 / 55, "phi": 0})
print(ex3_17.summary())

# %% [markdown]
# ## Example 3.18 — A moving average of the SOI
#
# ```r
# w = c(.5, rep(1,11), .5)/12
# soif = filter(soi, sides=2, filter=w)
# ```
# `sp.tssmooth(method="ma", weights=..., center=6)` is Stata's
# `tssmooth ma, weights(.5 1 ... <1> ... 1 .5)`; at the ends both average
# the terms that exist, where `filter` gives NA, so the 441 values with the
# full window are compared.

# %%
soi = series("soi")
ma318 = sp.tssmooth(soi.to_numpy(), method="ma", weights=[.5] + [1] * 11 + [.5], center=6)
ex3_18 = vector("f", np.asarray(ma318.smoothed)[6:-6])

# %% [markdown]
# ## Example 3.19 — Kernel smoothing of the SOI
#
# ```r
# lines(ksmooth(time(soi), soi, "normal", bandwidth=1))
# ```
# `ksmooth` evaluates the smoother at `max(100, n)` evenly spaced points,
# which are the 453 monthly time points here, with a normal kernel of
# standard deviation $0.3706506 \times 1$ year.

# %%
dsoi = pd.DataFrame({"soi": soi.to_numpy(), "time": soi.index.to_numpy()})
ks = sp.lpoly(dsoi, y="soi", x="time", bandwidth=0.3706506, degree=0, kernel="gaussian",
              grid=dsoi.time.to_numpy(), ci=False)
ex3_19 = vector("k", np.asarray(ks.fitted))
print(ex3_19.params.head())

# %% [markdown]
# ## Examples 3.20 and 3.21 — Lowess trends (not compared)
#
# ```r
# trend(soi, lowess=TRUE)                  # trend (with default span)
# lines(lowess(soi, f=.05), lwd=2, col=6)  # El Niño cycle
# lines(lowess(tempr, cmort), col=6, lwd=2)
# ```

# %%
soi_t = pd.DataFrame({"soi": series("soi").to_numpy()})
soi_t["time"] = series("soi").index.to_numpy(float)
lw_trend = sp.lowess(soi_t, "soi", "time", convention="r")
lw_cycle = sp.lowess(soi_t, "soi", "time", convention="r", bwidth=.05)
mort = pd.DataFrame({"cmort": series("cmort").to_numpy(), "tempr": series("tempr").to_numpy()})
lw_mort = sp.lowess(mort, "cmort", "tempr", convention="r")
print(lw_trend.fitted.iloc[[0, -1]].round(4).to_numpy(), lw_mort.table.iloc[[0, -1]])

# %% [markdown]
# ## Example 3.22 — Seasonal decomposition (not compared)
#
# ```r
# x = window(hor, start=2002)
# plot(stl(x, s.window=15))
# ```

# %%
hor = series("hor")
stl22 = sp.stl(hor[hor.index >= 2002].to_numpy(), period=4, seasonal=15)
print(type(stl22).__name__)
