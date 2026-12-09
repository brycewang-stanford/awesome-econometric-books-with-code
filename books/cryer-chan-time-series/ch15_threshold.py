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
# # Chapter 15 — Threshold models
#
# Cryer and Chan (2nd ed.), Chapter 15, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `Keenan.test(x, order=m)` | three `regress` steps | three `sp.regress` steps (`keenan`, below) |
# | `Tsay.test(x, order=m)` | `regress` on the lags and their products, `test` the products | `sp.tsay_test(x, order=m)` |
# | `tar(y, p1=4, p2=4, d=3, a=.1, b=.9, method="CLS")` | `threshold y, regionvars(L(1/4).y) threshvar(L3.y) trim(20)` | `sp.threshold("y ~ L1 + L2 + L3 + L4", threshold="L3", trim=0.2, vce="ols")` |
# | `tar(y, p1=1, p2=4, d=3, a=.1, b=.9, method="CLS")` | `regress` over the candidate thresholds | `sp.threshold("y ~ L1", threshold="L3", regime=["L1", "L2", "L3", "L4"], vce="ols")` |
#
# **Keenan's test.** TSA's `Keenan.test` regresses the series on its first
# $m$ lags *without* an intercept, regresses the squared fitted values on the
# same lags, and regresses the first residuals on the second (no intercept);
# the statistic is that regression's $F$ times $(n-2m-2)/(n-m-1)$. When the
# order is not given it is `ar()`'s AIC choice; the orders here are those the
# book uses for these series in its threshold likelihood ratio tests (5 for
# the sunspots, 4 for the predator series). TSA's `Tsay.test` adds the
# $m(m+1)/2$ products $Y_{t-i}Y_{t-j}$, $i \le j$, to the AR($m$) regression
# with an intercept and tests them jointly with an $F$ test, the same orders
# here; `sp.tsay_test` computes it, Stata runs the regression and `test`.
#
# **TAR by conditional least squares.** `tar(..., method="CLS")` searches the
# threshold between the 10% and 90% quantiles of $Y_{t-3}$ and fits AR(4)
# with an intercept in each regime. `sp.threshold` and Stata's `threshold`
# search the same sample values of $Y_{t-3}$; the coefficients of each regime
# are compared with their homoskedastic standard errors, and the threshold.
# Stata refuses the book's 10% trimming here, and 15% too ("not enough
# observations at the specified trim level"), so both use 20%: the minimum
# lies well inside (30 of the 53 observations are below it), and
# `sp.threshold` finds the same threshold, 4.6606 (the book's 4.661), with
# 10%, 15% and 20%.
#
# Not covered (no StatsPAI function): the threshold likelihood ratio test
# (`tlrt`, Exhibits 15.10–15.11), the minimum-AIC order selection of `tar()`
# (Exhibits 15.11–15.12), the skeletons, simulations and forecasts of the
# fitted TAR models (`tar.skeleton`, `tar.sim`, `predict`; Exhibits
# 15.13–15.25), and the quadratic AR simulations and plots of
# Exhibits 15.1–15.9.
#
# **Different orders in the two regimes.** `tar(..., p1=1, p2=4,
# method="CLS")` is `sp.threshold("y ~ L1", regime=["L1", "L2", "L3", "L4"])`:
# the lags that are not in the formula enter above the threshold only.
# Stata's `threshold` has no such regressors, so the do-file searches the
# threshold itself: one `regress` per sample value of $Y_{t-3}$ between its
# 10% and 90% quantiles, keeping the smallest residual sum of squares, then
# the regression at that threshold (homoskedastic standard errors, as
# `vce="ols"`).
#
# Original code for this chapter: [`chap15.R`](original/chap15.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import f as fdist

from tsa_data import read, series
from tsafit import Fit, scalars

ver = read("veilleux")
predator = np.log(ver.loc[ver.index >= 7 - 1e-9, "Didinium"].to_numpy(float))
spots = np.sqrt(series("spots"))


def lags(x, m):
    d = pd.DataFrame({"y": np.asarray(x, float)})
    for j in range(1, m + 1):
        d[f"L{j}"] = d.y.shift(j)
    return d


def keenan(x, m):
    """TSA's Keenan.test with order m."""
    n = len(x)
    d = lags(x, m).dropna()
    rhs = " + ".join(f"L{j}" for j in range(1, m + 1))
    s1 = sp.regress(f"y ~ 0 + {rhs}", data=d)
    d["fit2"] = np.asarray(s1.fitted_values(), float) ** 2
    d["res1"] = np.asarray(s1.residuals(), float)
    s2 = sp.regress(f"fit2 ~ 0 + {rhs}", data=d)
    d["res2"] = np.asarray(s2.residuals(), float)
    s3 = sp.regress("res1 ~ 0 + res2", data=d)
    F = float(s3.params["res2"] / s3.std_errors["res2"]) ** 2
    stat = F * (n - 2 * m - 2) / (n - m - 1)
    return scalars(stat=stat, p=fdist.sf(stat, 1, n - 2 * m - 2))


# %% [markdown]
# ## Section 15.2 — Keenan's test for the sunspots and the predator series
#
# ```r
# Keenan.test(sqrt(spots)); Keenan.test(log(predator.eq))
# ```

# %%
sec15_2_keenan_spots = keenan(spots, 5)
sec15_2_keenan_predator = keenan(predator, 4)
print(sec15_2_keenan_spots.params.to_dict(), sec15_2_keenan_predator.params.to_dict())

# %% [markdown]
# ## Section 15.2 — Tsay's test for the sunspots and the predator series
#
# ```r
# Tsay.test(sqrt(spots)); Tsay.test(log(predator.eq))
# ```

# %%
def tsay(x, m):
    t = sp.tsay_test(np.asarray(x, float), order=m)
    return scalars(stat=t.statistic, p=t.pvalue)


sec15_2_tsay_spots = tsay(spots, 5)
sec15_2_tsay_predator = tsay(predator, 4)
print(sec15_2_tsay_spots.params.to_dict(), sec15_2_tsay_predator.params.to_dict())

# %% [markdown]
# ## Exhibit 15.12 — TAR(2; 4, 4) for the predator series by conditional least squares
#
# ```r
# tar(y=log(predator.eq), p1=4, p2=4, d=3, a=.1, b=.9, print=T, method='CLS')
# ```

# %%
d = lags(predator, 4).dropna()
tar = sp.threshold("y ~ L1 + L2 + L3 + L4", data=d, threshold="L3", trim=0.2, vce="ols")
reg = tar.model_info["regimes"]
print(tar.model_info["threshold"])
print(reg)

# Stata's order: regime 1 (Y_{t-3} at or below the threshold), then regime 2
rows = ["L1", "L2", "L3", "L4", "Intercept"]
labels = ["L1", "L2", "L3", "L4", "cons"]
names = [f"r1_{k}" for k in labels] + [f"r2_{k}" for k in labels]
ex15_12_tar = Fit(pd.Series(np.r_[reg.loc[rows, "below"], reg.loc[rows, "above"]], index=names),
                  pd.Series(np.r_[reg.loc[rows, "se_below"], reg.loc[rows, "se_above"]], index=names),
                  nobs=int(tar.nobs) if hasattr(tar, "nobs") else None)
ex15_12_threshold = float(tar.model_info["threshold"])
print(ex15_12_tar.summary(), ex15_12_threshold, sep="\n")

# %% [markdown]
# ## Exhibit 15.12 — TAR(2; 1, 4): AR(1) below the threshold, AR(4) above
#
# ```r
# tar(y=log(predator.eq), p1=1, p2=4, d=3, a=.1, b=.9, print=T, method='CLS')
# ```

# %%
tar14 = sp.threshold("y ~ L1", data=d, threshold="L3", regime=["L1", "L2", "L3", "L4"], trim=0.1, vce="ols")
reg14 = tar14.model_info["regimes"]
terms = [("r1_cons", "Intercept", "below"), ("r1_L1", "L1", "below"), ("r2_cons", "Intercept", "above")] \
    + [(f"r2_L{j}", f"L{j}", "above") for j in range(1, 5)]
ex15_12_tar14 = Fit(pd.Series([reg14.loc[r, c] for _, r, c in terms], index=[t for t, _, _ in terms]),
                    pd.Series([reg14.loc[r, f"se_{c}"] for _, r, c in terms], index=[t for t, _, _ in terms]),
                    nobs=len(d))
ex15_12_tar14_threshold = float(tar14.model_info["threshold"])
print(ex15_12_tar14.summary(), ex15_12_tar14_threshold, sep="\n")
