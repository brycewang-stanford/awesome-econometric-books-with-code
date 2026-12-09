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
# # Chapter 3 — Univariate nonparametric models
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 3
# (`rcommands_ch3.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `arima(dy, order=c(1,0,0), include.mean=F)` | `sp.arima(dy, order=(1,0,0), trend="n", vce="oim")` | `arima dy, ar(1) noconstant vce(oim)` |
# | `lowess(y ~ x)` | `sp.lowess(data, "y", "x", bwidth=2/3)` (Stata's convention) | `lowess y x, bwidth(.6667) generate()` |
# | `npreg(txdat=X, tydat=Y)` (np, local constant, Gaussian kernel) | `sp.lpoly(degree=0, kernel="gaussian", bandwidth=h)` | `lpoly y x, degree(0) kernel(gaussian) bwidth(h) at()` |
# | `locpoly(x, y, degree=k, bandwidth=0.5*s)` (KernSmooth) | `sp.lpoly(degree=k, kernel="gaussian", bandwidth=0.5*s)` | `lpoly y x, degree(k) kernel(gaussian) bwidth() at()` |
# | `lm(gm ~ bs(sp, degree=3))` | `sp.regress` on sp, sp², sp³ | `regress` |
# | `lm(pcgas ~ -1 + ...)` | `sp.regress("... ~ 0 + ...")` | `regress ..., noconstant` |
#
# **How the numbers compare with the book's.**
#
# - The local polynomial fits are compared at five fixed points of the
#   regressor (`a1` ... `a5`, listed in the code), not along the plotted
#   curves. KernSmooth's `locpoly` evaluates a binned approximation on its
#   own grid; StatsPAI and Stata compute the exact local fits, so they agree
#   with each other, and with `locpoly` only up to the binning.
# - `npreg` chooses its bandwidth by least-squares cross-validation (0.4163
#   in the book). `sp.lpoly(bandwidth="cv")` has that selector, but Stata's
#   `lpoly` has none, so the book's bandwidth is given to both sides.
# - R's `lowess` adds three robustness iterations and interpolates between
#   points closer than 1% of the range of x; Stata's `lowess` does neither.
#   The comparison uses Stata's form with R's span (2/3):
#   `sp.lowess(..., convention="stata")`. R's own fit,
#   `sp.lowess(..., convention="r")`, is printed beside it.
# - `bs(sp, degree=3)` with no interior knots spans the cubic polynomials:
#   the regression on sp, sp² and sp³ has the same fitted values; the
#   coefficients are in a different basis.
#
# **Not covered.** `faithful` (an R data set, not among the book's files);
# R's robust `lowess` (no Stata counterpart; shown, not compared);
# `smooth.spline` and the spline fits to
# simulated data (no R-style smoothing spline in StatsPAI, NumPy's draws are
# not R's); wavelets, `bruto`, `gam` with `s(x, 4)` backfitting, and sliced
# inverse regression (`dr`): no StatsPAI or Stata counterpart. Plots.
#
# Original code for this chapter:
# [`rcommands_ch3.txt`](original/rcommands_ch3.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read
from ntsfit import arima_fit, scalars



def lpoly_at(x, y, degree, h, grid):
    """``sp.lpoly`` (Gaussian kernel, bandwidth h) evaluated at the points
    ``grid``, named ``a1``, ``a2``, ..."""
    grid = np.asarray(grid, float)
    r = sp.lpoly(pd.DataFrame({"y": y, "x": x}), y="y", x="x", degree=degree, kernel="gaussian",
                 bandwidth=h, grid=grid, ci=False)
    fit = np.asarray(r.fitted, float)
    return scalars(**{f"a{k}": v for k, v in enumerate(fit, 1)})


# %% [markdown]
# ## 3.1 Quarterly changes in the mean duration of unemployment: AR(1)
#
# ```r
# dy <- diff(y); m1 <- arima(dy, order=c(1,0,0), include.mean=F)
# ```

# %%
dur = read("q-unempdur").unempdur.to_numpy()
dy = np.diff(dur)
m1 = sp.arima(dy, order=(1, 0, 0), trend="n", vce="oim")
ex3_2_unempdur_ar1 = arima_fit(m1)
print(ex3_2_unempdur_ar1)

# %% [markdown]
# ## 3.1 Lowess of dy(t) on dy(t−1)
#
# ```r
# k1 <- lowess(dy[2:277] ~ dy[1:276])     # span f = 2/3
# ```
#
# The smoothed values at five rows (`s3` is the first row with a lag, t = 3)
# and their mean over the 276 rows.

# %%
lw_d = pd.DataFrame({"y": dy[1:], "x": dy[:-1]})
lw = sp.lowess(lw_d, "y", "x", bwidth=2 / 3)
lw_fit = lw.fitted.to_numpy(float)
ex3_3_lowess = scalars(**{f"s{i + 3}": lw_fit[i] for i in (0, 69, 138, 207, 275)}, mean=lw_fit.mean())
print(ex3_3_lowess)
lw_r = sp.lowess(lw_d, "y", "x", convention="r")    # R's lowess: f = 2/3, iter = 3
print(lw_r.fitted.to_numpy(float)[[0, 69, 138, 207, 275]])

# %% [markdown]
# ## 3.1 Local-constant (Nadaraya–Watson) regression of dy(t) on dy(t−1)
#
# ```r
# m2 <- npreg(txdat=X, tydat=Y, residuals=T)     # bw 0.4163248, Gaussian
# ```

# %%
ex3_4_npreg = lpoly_at(dy[:-1], dy[1:], 0, 0.4163248, [-1, -0.5, 0, 0.5, 1])
print(ex3_4_npreg)

# %% [markdown]
# ## 3.2 Local polynomials of degree 0, 1, 2 for the yearly sunspot numbers
#
# ```r
# s <- sqrt(var(sn)); y <- sn[3:n]; x <- sn[1:(n-2)]
# m3 <- locpoly(x, y, degree=0, bandwidth=0.5*s)   # and degree 1, 2
# ```

# %%
sn = read("SN_y_tot_V2.0").sunspot.to_numpy(float)
h = 0.5 * np.std(sn, ddof=1)
SN_AT = [20, 50, 80, 120, 160]
ex3_5_locpoly0 = lpoly_at(sn[:-2], sn[2:], 0, h, SN_AT)
ex3_5_locpoly1 = lpoly_at(sn[:-2], sn[2:], 1, h, SN_AT)
ex3_5_locpoly2 = lpoly_at(sn[:-2], sn[2:], 2, h, SN_AT)
print(ex3_5_locpoly0, ex3_5_locpoly1, ex3_5_locpoly2, sep="\n")

# %% [markdown]
# ## 3.3 GM excess returns on market excess returns: linear and cubic B-spline
#
# ```r
# rf <- da1[,4]/(100*12); gm <- da$GM - rf; sp <- da$SP - rf
# m1 <- lm(gm ~ sp); m3 <- lm(gm ~ bs(sp, degree=3))
# ```

# %%
gs = read("m-gmsp6708")
rf = read("m-riskfree3m-6708").TMYTM.to_numpy() / (100 * 12)
d = pd.DataFrame({"gm": gs.GM.to_numpy() - rf, "sp": gs.SP.to_numpy() - rf})
d["sp2"], d["sp3"] = d.sp ** 2, d.sp ** 3
ex3_7_lm = sp.regress("gm ~ sp", data=d)
ex3_7_cubic = sp.regress("gm ~ sp + sp2 + sp3", data=d)
print(ex3_7_lm.summary(), ex3_7_cubic.summary(), sep="\n")

# %% [markdown]
# ## 3.4 Weekly gasoline price changes on lagged gasoline and oil changes
#
# ```r
# m2.lm <- lm(pcgas ~ -1 + pcgasm1 + pcgasm2 + pcoil + pcoilm1, data=X)
# ```

# %%
go = read("w-gasoil-pc")
ex3_10_gasoil_lm = sp.regress("pcgas ~ 0 + pcgasm1 + pcgasm2 + pcoil + pcoilm1", data=go)
print(ex3_10_gasoil_lm.summary())
