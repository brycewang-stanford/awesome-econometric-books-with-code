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
# # Chapter 4 — Neural networks, deep learning and tree-based methods
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 4
# (`rcommands_ch4.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# The chapter compares machine-learning forecasts with linear benchmarks.
# The benchmarks are the part StatsPAI and Stata can both run:
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `NNsetting(x, nfore, lags)` (NTS) | helper `nnsetting` below | lag variables and an `if` on the time index |
# | `lm(y ~ -1 + X)`, `lm(y ~ ., data)` | `sp.regress` | `regress` |
# | `polr(y ~ ., method="probit")` (MASS) | `sp.oprobit` | `oprobit` |
# | `Box.test(resid, 400, "Ljung")` | `sp.ljungbox` | `wntestq` |
#
# `NNsetting` builds the lagged design: the response from observation
# max(lags) + 1 on, the last `nfore` rows held out for forecasting. The
# out-of-sample errors of the linear forecasts (mean squared and mean
# absolute) are compared too.
#
# **How the numbers compare with the book's.** The PM2.5 regression, its
# Ljung–Box Q(400) and its forecast errors are the book's (Q = 370.16,
# MAE 15.448, RMSE 20.187). The ordered probit on the Walgreens TAQ data
# reproduces the book's `polr` coefficients and cut points.
#
# **Not covered.** Neural networks (`nnet`, `darch`), regression and
# classification trees (`tree`, `prune.tree`, `cv.tree`), bagging and random
# forests (`randomForest`): StatsPAI 1.48.0 has no CART, bagging-tree or
# neural network regressor that reproduces these R packages, Stata has none
# either, and their fits depend on R's random draws. The Amazon/S&P 500 example (`Amzn.csv`, `GSPC.csv`)
# uses files that are not among the book's data. Plots.
#
# Original code for this chapter:
# [`rcommands_ch4.txt`](original/rcommands_ch4.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read, scan
from ntsfit import Fit, lb, scalars


def nnsetting(z, nfore, lags, locY=0, include_lagY=True):
    """NTS's ``NNsetting``: response z[t, locY] for t > max(lags); the
    regressors are the lags of every column (or of every column but the
    response when ``include_lagY`` is False), lag by lag. Returns the
    training and the hold-out (last ``nfore`` rows) parts."""
    z = np.asarray(z, float)
    z = z[:, None] if z.ndim == 1 else z
    p, n = max(lags), z.shape[0]
    cols = [j for j in range(z.shape[1]) if include_lagY or j != locY]
    X = np.column_stack([z[p - k:n - k, j] for k in lags for j in cols])
    y = z[p:, locY]
    m = len(y) - nfore
    return X[:m], y[:m], X[m:], y[m:]


# %% [markdown]
# ## 4.1 Weekly crude oil price changes: linear AR(13) benchmark
#
# ```r
# yt <- diff(da[,4]); m1 <- NNsetting(yt, nfore=200, lags=c(1:13))
# m2 <- lm(y ~ -1 + X); yhat <- predX %*% coef(m2)
# mean(er1^2); mean(abs(er1))
# ```

# %%
coil = read("ch4/w-coilwti").coil.to_numpy()
X, y, pX, pY = nnsetting(np.diff(coil), 200, range(1, 14))
names = [f"L{k}" for k in range(1, 14)]
d = pd.DataFrame(X, columns=names).assign(y=y)
ex4_1_oil_ar13 = sp.regress("y ~ 0 + " + " + ".join(names), data=d)
er = pX @ ex4_1_oil_ar13.params[names].to_numpy() - pY
ex4_1_oil_fore = scalars(mse=np.mean(er ** 2), mae=np.mean(np.abs(er)))
print(ex4_1_oil_ar13.summary(), ex4_1_oil_fore, sep="\n")

# %% [markdown]
# ## 4.2 Price changes of Walgreens stock (TAQ, 6 February 2017): ordered probit
#
# The response is the price-change category (1–7); the regressors are
# lags 1–3 of the price change, the duration, the size and the category
# dummies c2–c7; the last 2000 trades are held out.
#
# ```r
# n1 <- NNsetting(Z, nfore=2000, lags=c(1:3), include.lagY=F)
# m1 <- polr(y ~ ., data=data.frame(X), method="probit")
# ```

# %%
taq = read("taq-wba-cpch-feb06-2017")
Z = taq.copy()
for c in range(2, 8):
    Z[f"c{c}"] = (taq.cpch == c).astype(float)
X, y, pX, pY = nnsetting(Z.to_numpy(float), 2000, [1, 2, 3], include_lagY=False)
base = ["pr", "dur", "size", "c2", "c3", "c4", "c5", "c6", "c7"]
names = [f"{v}l{k}" for k in (1, 2, 3) for v in base]
d = pd.DataFrame(X, columns=names).assign(y=y.astype(int))
op = sp.oprobit(data=d, y="y", x=names)
is_cut = op.params.index.str.startswith("/")
ex4_3_oprobit = Fit(op.params[~is_cut], op.std_errors[~is_cut], nobs=len(d))
ex4_3_cuts = Fit(op.params[is_cut].rename(lambda s: s[1:]),
                 op.std_errors[is_cut].rename(lambda s: s[1:]), nobs=len(d))
print(ex4_3_oprobit, ex4_3_cuts, sep="\n")

# %% [markdown]
# ## 4.4 Daily PM2.5 in Shanghai: linear model on lags 1–10 and 365–370
#
# ```r
# m1 <- NNsetting(PM2.5, nfore=365, lags=c(1:10,365:370))
# m2 <- lm(y ~ ., data=data.frame(X))
# Box.test(m2$residuals, lag=400, type="Ljung")
# pm2 <- predict(m2, newdata=data.frame(predX)); er <- predY - pm2
# ```

# %%
pm = scan("d-Shanghai-1317")
lags = list(range(1, 11)) + list(range(365, 371))
X, y, pX, pY = nnsetting(pm, 365, lags)
names = [f"L{k}" for k in lags]
d = pd.DataFrame(X, columns=names).assign(y=y)
ex4_5_pm25_lm = sp.regress("y ~ " + " + ".join(names), data=d)
ex4_5_pm25_lb = lb(ex4_5_pm25_lm.residuals(), [400])
b = ex4_5_pm25_lm.params
er = pY - (b["Intercept"] + pX @ b[names].to_numpy())
ex4_5_pm25_fore = scalars(mae=np.mean(np.abs(er)), rmse=np.sqrt(np.mean(er ** 2)))
print(ex4_5_pm25_lm.summary(), ex4_5_pm25_lb, ex4_5_pm25_fore, sep="\n")
