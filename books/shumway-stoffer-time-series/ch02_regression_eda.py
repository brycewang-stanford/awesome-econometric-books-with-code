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
# # Chapter 2 — Time series regression and exploratory data analysis
#
# Shumway and Stoffer (5th ed.), Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R | Stata | StatsPAI |
# |---|---|---|
# | `lm(y ~ x)`, `ttable(fit, vif=TRUE)` | `regress y x`, `estat vif` | `sp.regress("y ~ x")`, `sp.vif` |
# | `summary(aov(y ~ Z))` | `regress` (`e(mss)`, `e(rss)`, `e(F)`) | residuals of `sp.regress` |
# | `AIC(fit)/n - log(2*pi)` | from `e(ll)` | from `.diagnostics["Log-Likelihood"]` |
# | `nls(x ~ A*cos(2*pi*omega*t + phi))` | `nl` | `sp.nls` |
# | `decompose(x)` | moving average and seasonal means | `sp.classical_decompose` |
# | `filter(x, sides=2, filter=w)` | `tssmooth ma, weights()` | `sp.tssmooth(x, method="ma", weights=, center=)` |
# | `ksmooth(t, x, "normal", bandwidth=b)` | `lpoly, degree(0) kernel(gaussian) bwidth(0.3706506 b)` | `sp.lpoly(degree=0, kernel="gaussian", bandwidth=0.3706506 b)` |
#
# R's `AIC` counts the error variance as a parameter ($k + 1$ in all);
# Stata's `estat ic` and StatsPAI's `AIC` do not. The book's information
# criteria are therefore computed from the log likelihood, which is what
# is compared.
#
# Left out: the plots of Examples 2.8 and 2.9; the lowess trends of
# Example 2.15, which run with `sp.lowess(convention="r")` (R's `lowess`,
# with its robustness iterations) but are not compared, because Stata's
# `lowess` has no robustness iterations; the smoothing splines of Example
# 2.16 (`smooth.spline`), for which StatsPAI has no function; and `stl`
# (Example 2.17), which has no Stata counterpart.
#
# Original code for this chapter:
# [`textRcode.md`, Chapter 2](original/textRcode.md#chapter-2)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from ss_data import frame, series, sim_path
from ssfit import Fit, acf_fit, join, scalars, vector


def book_ic(r, n):
    """The book's AIC and BIC per observation: (AIC, BIC)/n - log(2 pi), with R's AIC (k + 1 parameters)."""
    ll = r.diagnostics["Log-Likelihood"]
    k = len(r.params) + 1
    return scalars(ll=ll, aic=(-2 * ll + 2 * k) / n - np.log(2 * np.pi), bic=(-2 * ll + np.log(n) * k) / n - np.log(2 * np.pi))


def anova(r, y):
    e = np.asarray(r.residuals())
    rss = float(e @ e)
    tss = float(((y - y.mean()) ** 2).sum())
    return scalars(mss=tss - rss, rss=rss, F=r.diagnostics["F-statistic"])


# %% [markdown]
# ## Example 2.1 — A linear trend for the price of chicken
#
# ```r
# trend(chicken, lwd=2, results=TRUE)   # lm(chicken ~ time(chicken))
# ```

# %%
chicken = series("chicken")
dch = pd.DataFrame({"chicken": chicken.to_numpy(), "time": chicken.index.to_numpy()})
ex2_1 = sp.regress("chicken ~ time", data=dch)
print(ex2_1.summary())

# %% [markdown]
# ## Example 2.2 — Pollution, temperature and mortality
#
# ```r
# Z = cbind(trnd=time(cmort), tempr, tempr^2, part)
# ttable( lm(cmort~ Z, na.action=NULL), vif=TRUE )
# temp = tempr - mean(tempr)
# Z = cbind(trnd=time(cmort), temp, temp^2, part)
# ttable( fit <- lm(cmort~ Z, na.action=NULL), vif=TRUE )
# summary( aov(cmort~ Z) )
# ```

# %%
mort = pd.DataFrame({"cmort": series("cmort").to_numpy(), "trnd": series("cmort").index.to_numpy(),
                     "tempr": series("tempr").to_numpy(), "part": series("part").to_numpy(),
                     "co": frame("lap")["co"].to_numpy()})
mort["tempr2"] = mort.tempr ** 2
mort["temp"] = mort.tempr - mort.tempr.mean()
mort["temp2"] = mort.temp ** 2
n = len(mort)
ex2_2_raw = sp.regress("cmort ~ trnd + tempr + tempr2 + part", data=mort)
ex2_2_raw_vif = vector("vif", sp.vif(mort, ["trnd", "tempr", "tempr2", "part"])["VIF"])
ex2_2 = sp.regress("cmort ~ trnd + temp + temp2 + part", data=mort)
ex2_2_vif = vector("vif", sp.vif(mort, ["trnd", "temp", "temp2", "part"])["VIF"])
ex2_2_anova = anova(ex2_2, mort.cmort)
ex2_2_ic = book_ic(ex2_2, n)
print(ex2_2.summary())
print(ex2_2_vif.params.round(2).to_string(), ex2_2_anova.params.round(2).to_string(), sep="\n")

# %% [markdown]
# ## Example 2.3 — Adding carbon monoxide
#
# ```r
# ttable(fit2 <- lm(cmort~ Z + co, data=lap, na.action=NULL), vif=TRUE)
# c( AIC(fit),  BIC(fit))/num - log(2*pi)
# c( AIC(fit2), BIC(fit2))/num - log(2*pi)
# ```

# %%
ex2_3 = sp.regress("cmort ~ trnd + temp + temp2 + part + co", data=mort)
ex2_3_vif = vector("vif", sp.vif(mort, ["trnd", "temp", "temp2", "part", "co"])["VIF"])
ex2_3_ic = book_ic(ex2_3, n)
print(ex2_3.summary())
print(pd.concat([ex2_2_ic.params, ex2_3_ic.params], axis=1, keys=["without co", "with co"]).round(4))

# %% [markdown]
# ## Example 2.4 — Predator and prey
#
# The lynx equation of the Lotka–Volterra model:
# $L_t = \beta_1 L_{t-1} + \beta_2 L_{t-1} H_{t-1} + w_t$, with a constant.
#
# ```r
# prdtr = ts.intersect(L=Lynx, L1=lag(Lynx,-1), H1=lag(Hare,-1), dframe=TRUE)
# ttable( fit <- lm(L~ L1 + L1:H1, data=prdtr, na.action=NULL) )
# ```

# %%
lynx = pd.DataFrame({"L": series("Lynx").to_numpy(), "H": series("Hare").to_numpy()})
lynx["L1"], lynx["H1"] = lynx.L.shift(1), lynx.H.shift(1)
lynx["L1H1"] = lynx.L1 * lynx.H1
ex2_4 = sp.regress("L ~ L1 + L1H1", data=lynx.dropna())
print(ex2_4.summary())

# %% [markdown]
# ## Example 2.6 — Detrending versus differencing chicken prices
#
# ```r
# acf1(chicken); acf1(detrend(chicken)); acf1(diff(chicken))
# ```
# `acf1` shows lags 1 to $10 + \sqrt{n}$, here 24.

# %%
detr = np.asarray(ex2_1.residuals())
ex2_6_level = acf_fit(chicken, 24)
ex2_6_detrended = acf_fit(detr, 24)
ex2_6_diff = acf_fit(np.diff(chicken.to_numpy()), 24)
print(pd.DataFrame({"level": ex2_6_level.params.to_numpy(), "detrended": ex2_6_detrended.params.to_numpy(),
                    "diff": ex2_6_diff.params.to_numpy()}, index=range(1, 25)).head(6).round(3))

# %% [markdown]
# ## Example 2.7 — Differencing global temperature
#
# ```r
# mean(diff(window(gtemp_land, end=1979)))   # drift before 1980
# mean(diff(window(gtemp_land, start=1980))) # drift since 1980
# ```

# %%
gl = series("gtemp_land")
dg = gl.diff()
ex2_7 = scalars(before=dg[(dg.index > 1850) & (dg.index <= 1979)].mean(), since=dg[dg.index >= 1981].mean())
ex2_7_acf = acf_fit(dg.dropna(), 20)
print(ex2_7.params.round(4).to_string())

# %% [markdown]
# ## Example 2.10 — Regression with lagged variables (SOI and Recruitment)
#
# $R_t = \beta_0 + \beta_1 S_{t-6} + \beta_2 D_{t-6} + \beta_3 D_{t-6} S_{t-6} + w_t$,
# $D_t = 1$ when $S_t \ge 0$.
#
# ```r
# dummy = ifelse(soi<0, 0, 1)
# fish = ts.intersect(R=rec, SL6=lag(soi,-6), DL6=lag(dummy,-6), dframe=TRUE)
# ttable(fit <- lm(R~ SL6*DL6, data=fish, na.action=NULL))
# ```

# %%
fish = pd.DataFrame({"R": series("rec").to_numpy(), "S": series("soi").to_numpy()})
fish["D"] = (fish.S >= 0).astype(float)
fish["SL6"], fish["DL6"] = fish.S.shift(6), fish.D.shift(6)
fish["SL6DL6"] = fish.SL6 * fish.DL6
ex2_10 = sp.regress("R ~ SL6 + DL6 + SL6DL6", data=fish.dropna())
print(ex2_10.summary())

# %% [markdown]
# ## Examples 2.11 and 2.12 — A sinusoid in noise
#
# $x_t = 2\cos(2\pi (t + 15)/50) + w_t$, $w_t \sim N(0, 25)$, $t = 1, \dots, 500$.
# Example 2.11 regresses on $\cos(2\pi t/50)$ and $\sin(2\pi t/50)$ (no
# constant); Example 2.12 fits amplitude, frequency and phase by nonlinear
# least squares.
#
# ```r
# ttable(fit <- lm(x~ 0+z1+z2))
# summary(fit <- nls(x~ A*cos(2*pi*omega*t + phi), start=list(A=10, omega=1/55, phi=0)))
# ```
# ```stata
# regress x z1 z2, noconstant
# nl (x = {A}*cos(2*_pi*{omega}*t + {phi})), initial(A 10 omega `=1/55' phi 0)
# ```

# %%
rng = np.random.default_rng(90210)
t = np.arange(1, 501, dtype=float)
w = 5 * rng.standard_normal(500)
pd.DataFrame({"t": t, "w": w}).to_csv(sim_path("ex2_11"), index=False, float_format="%.17g")
sw = pd.DataFrame({"t": t, "x": 2 * np.cos(2 * np.pi * (t + 15) / 50) + w,
                   "z1": np.cos(2 * np.pi * t / 50), "z2": np.sin(2 * np.pi * t / 50)})
ex2_11 = sp.regress("x ~ 0 + z1 + z2", data=sw)
ex2_12 = sp.nls("x ~ {A} * cos(2 * 3.141592653589793 * {omega} * t + {phi})", data=sw,
                start={"A": 10, "omega": 1 / 55, "phi": 0})
print(ex2_11.summary())
print(ex2_12.summary())

# %% [markdown]
# ## Example 2.13 — A moving average of the SOI
#
# ```r
# wgts  = c(.5, rep(1,11), .5)/12
# ENSOf = filter(ENSO, sides=2, filter=wgts)
# ```
# `sp.tssmooth(method="ma", weights=..., center=6)` is Stata's
# `tssmooth ma, weights(.5 1 ... <1> ... 1 .5)`; at the ends both average the
# terms that exist, where `filter` gives NA, so the 850 values with the full
# window are compared.

# %%
enso = series("ENSO")
ma213 = sp.tssmooth(enso.to_numpy(), method="ma", weights=[.5] + [1] * 11 + [.5], center=6)
ex2_13 = vector("f", np.asarray(ma213.smoothed)[6:-6])

# %% [markdown]
# ## Example 2.14 — Kernel smoothing of the SOI
#
# ```r
# lines(ksmooth(time(ENSO), ENSO, "normal", bandwidth=1))
# ```
# `ksmooth` evaluates the smoother at `max(100, n)` evenly spaced points,
# which are the 862 monthly time points here, with a normal kernel whose
# quartiles are at ±b/4, a standard deviation of $0.3706506 \times 1$ year.

# %%
dens = pd.DataFrame({"ENSO": enso.to_numpy(), "time": enso.index.to_numpy()})
ks214 = sp.lpoly(dens, y="ENSO", x="time", bandwidth=0.3706506, degree=0, kernel="gaussian",
                 grid=dens.time.to_numpy(), ci=False)
ex2_14 = vector("k", np.asarray(ks214.fitted))

# %% [markdown]
# ## Example 2.15 — Lowess trends (not compared)
#
# ```r
# trend(ENSO, lowess=TRUE)
# lines(lowess(ENSO, f=.03), lwd=2, col=4)  # El Niño cycle
# ```

# %%
lw_trend = sp.lowess(dens, "ENSO", "time", convention="r")
lw_cycle = sp.lowess(dens, "ENSO", "time", convention="r", bwidth=.03)
print(lw_trend.fitted.iloc[[0, -1]].round(4).to_numpy(), lw_cycle.fitted.iloc[[0, -1]].round(4).to_numpy())

# %% [markdown]
# ## Example 2.17 — Classical decomposition of Hawaiian hotel occupancy
#
# ```r
# x = window(hor, start=2002)
# plot(decompose(x))
# ```
# The trend is the centred $2 \times 4$ moving average, the seasonal figure
# the quarter means of the detrended series, centred to sum to zero.

# %%
hor = series("hor")
hx = hor[hor.index >= 2002]
dec = sp.classical_decompose(hx.to_numpy(), period=4)
ex2_17_seasonal = vector("s", np.asarray(dec.seasonal)[:4])
ex2_17_trend = vector("tr", pd.Series(np.asarray(dec.trend)).dropna().to_numpy())
print(ex2_17_seasonal.params.round(3).to_string())
