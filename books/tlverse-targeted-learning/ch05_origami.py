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
# # Chapter 5 — Cross-validation (origami)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 5, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (origami, forecast) | StatsPAI / NumPy | Stata |
# |---|---|---|
# | `folds_vfold(n, V)`, `make_folds(data)` | `sp.kfold_split(n, k, seed)` | reads the fold id |
# | `folds_rolling_origin(...)` | index arithmetic (NumPy) | `forvalues` |
# | `lm(whz ~ ., data)` | `sp.regress("whz ~ " + terms)` | `regress whz terms` |
# | `cross_validate(cv_lm, folds, ...)` | loop over folds: `sp.regress`, predict | `regress if fold != k`, `predict` |
# | `arima(log10(y), c(p,1,1), seasonal = c(0,1,1))` | `sp.arima(y, (p,1,1), seasonal_order=(0,1,1,12))` | `arima y, arima(p,1,1) sarima(0,1,1,12) noconstant` |
#
# **How the numbers compare with the book's.** origami draws its folds with
# R's random numbers, which cannot be reproduced; the 10 folds here are
# drawn once with `sp.kfold_split(500, 10, seed=34729)` and Stata reads the
# same fold ids, so the cross-validated MSE matches Stata exactly but not the
# book's printed value. `lm(whz ~ .)` codes each factor with its first
# level (in sorted order) as the base; the design columns `<var>_<k>` are
# built that way (`tlfit.dummies`) and passed to Stata under the same names.
# R's `arima` maximises the exact likelihood after a conditional-sum-of-squares
# start ("CSS-ML"); `sp.arima` and Stata's `arima` maximise the exact
# likelihood too, so the estimates agree where the likelihood has one clear
# maximum.
#
# **Not covered.** The fold displays (`folds_resubstitution`, `folds_loo`,
# `folds_montecarlo`, `folds_bootstrap`: random index sets with nothing to
# estimate; `sp.kfold_split` makes only V-fold splits). The random forest
# CV (`randomForest`): run below with scikit-learn's random forest and
# printed, not compared (random, and Stata has no counterpart). Plots.
#
# Original code for this chapter: [`05-origami.R`](original/R_code/05-origami.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sklearn.ensemble import RandomForestRegressor
from tlv_data import read
from tlfit import ch05_sample, scalars

PARITY_NOTES = {
    "ex5_5_m2": "folds 2-9 of the ARIMA(5,1,1)(0,1,1)12, both sides at the highest maximum (Stata from 21 starts, "
    "sp.arima with boundary='adopt')",
    "ex5_5_m2_ll": "both sides at the highest of several maxima: Stata's arima from 21 starts (stata/arimams.ado); from its "
    "own start alone it stops at a lower one in seven of the nine folds",
    "ex5_5_m2_f1": "fold 1 of the ARIMA(5,1,1)(0,1,1)12 (23 observations after differencing, 8 parameters) and the mean "
    "over the folds, which contains it. The likelihood rises, almost flat, up to the edge of the stationary region and "
    "has no maximum inside it: the forecasts depend on where a program stops. sp.arima stops on the edge (log likelihood "
    "58.010157, MSE 192.6); Stata's arima, which does not impose stationarity, just outside (58.010129, AR coefficients "
    "summing to 1.006, MSE 184.3); R's arima gives 137 to 169 from other starts, at log likelihoods 6e-4 apart",
}
PARITY_OBJECTIVE = {"ex5_5_m2_f1": "ex5_5_m2_ll"}

# %% [markdown]
# ## Example 5.1 — rolling-origin and rolling-window folds of `AirPassengers`
# `folds_rolling_origin(n = 144, first_window = 50, validation_size = 10,
# gap = 5, batch = 20)`, the window version, and the CV design of Section 5.4
# (`first_window = 36, validation_size = 24, batch = 10`). Each fold is
# described by its last training index and its validation range (1-based,
# as in R). Stata: the same arithmetic in a `forvalues` loop.

# %%
def rolling(n, first, valid, gap=0, batch=1, window=False):
    folds, v = [], 0
    while True:
        train_end = first + v * batch
        start = train_end + gap + 1
        stop = start + valid - 1
        if stop > n:
            return folds
        train_start = train_end - first + 1 if window else 1
        folds.append((train_start, train_end, start, stop))
        v += 1


vals = {}
for name, f in [("ro", rolling(144, 50, 10, 5, 20)), ("rw", rolling(144, 50, 10, 5, 20, window=True)),
                ("cv", rolling(144, 36, 24, 0, 10))]:
    vals[f"{name}_nfolds"] = len(f)
    for k, (a, b, c, e) in enumerate(f, start=1):
        vals.update({f"{name}{k}_ta": a, f"{name}{k}_tb": b, f"{name}{k}_va": c, f"{name}{k}_vb": e})
ex5_1 = scalars(**vals)
pd.DataFrame(rolling(144, 36, 24, 0, 10), columns=["train_from", "train_to", "valid_from", "valid_to"])

# %% [markdown]
# ## Example 5.2 — `lm(whz ~ .)` on 500 complete rows
# Stata: `regress whz <design columns>`.

# %%
X, names, fold = ch05_sample()
formula = "whz ~ " + " + ".join(names)
ex5_2 = sp.regress(formula, data=X)
ex5_2.summary()

# %% [markdown]
# ## Example 5.3 — the resubstitution MSE, `mean(resid(lm_mod)^2)`

# %%
resid = X["whz"] - ex5_2.fitted_values() if callable(getattr(ex5_2, "fitted_values", None)) else None
if resid is None:
    resid = X["whz"] - ex5_2.data_info["fitted"]
ex5_3 = float(np.mean(np.asarray(resid) ** 2))
ex5_3

# %% [markdown]
# ## Example 5.4 — 10-fold cross-validated MSE of the linear model
# Each fold: `sp.regress` on the other nine folds, predictions on the
# held-out fold. Stata: `regress ... if fold != k`, `predict if fold == k`.

# %%
def predict(fit, data):
    b = pd.Series(fit.params)
    const = next(t for t in b.index if t in ("Intercept", "const", "_cons"))
    cols = [t for t in b.index if t != const]
    return b[const] + data[cols].to_numpy() @ b[cols].to_numpy()


se = np.empty(len(X))
for k in range(10):
    tr, va = fold != k, fold == k
    fit = sp.regress(formula, data=X[tr].reset_index(drop=True))
    se[va] = (predict(fit, X[va]) - X.loc[va, "whz"]) ** 2
ex5_4 = float(se.mean())
ex5_4

# %% [markdown]
# ## The random forest (printed, not compared)
# `randomForest` in R; scikit-learn's `RandomForestRegressor` (500 trees,
# `max_features = p/3` as `randomForest` uses for regression) on the same
# folds.

# %%
Xm = X[names].to_numpy()
y = X["whz"].to_numpy()
se_rf = np.empty(len(X))
for k in range(10):
    tr, va = fold != k, fold == k
    rf = RandomForestRegressor(n_estimators=500, max_features=1 / 3, random_state=k).fit(Xm[tr], y[tr])
    se_rf[va] = (rf.predict(Xm[va]) - y[va]) ** 2
cvrf_mse = float(se_rf.mean())
cvrf_mse

# %% [markdown]
# ## Example 5.5 — rolling-origin CV of two seasonal ARIMA models
# For each of the 9 folds: fit ARIMA(0,1,1)(0,1,1)₁₂ and ARIMA(5,1,1)(0,1,1)₁₂
# to log10 of the training window, forecast the 24 validation months, and
# take the MSE of `10^forecast` against the passengers. Stata: `arima ...
# if t <= T, noconstant`, `predict, y dynamic(T+1)`.
#
# The ARIMA(5,1,1)(0,1,1)₁₂ likelihood has several maxima on these short
# windows, the highest often with the MA root on the unit circle. Stata's
# `arima`, like R's, stops at a lower one in most folds, so the do-file also
# starts it from 20 random points ([`arimams.ado`](stata/arimams.ado)) and
# keeps the best; `boundary="adopt"` lets `sp.arima` report a maximum on the
# unit circle too. The book's own numbers are those of R's single start.

# %%
ap = read("AirPassengers")["value"].to_numpy(dtype=float)
vals, rows, lls = {}, [], {}
for k, (_, T, a, b) in enumerate(rolling(144, 36, 24, 0, 10), start=1):
    y_tr = np.log10(ap[:T])
    row = {"fold": k}
    for m, order in [("m1", (0, 1, 1)), ("m2", (5, 1, 1))]:
        fit = sp.arima(y_tr, order=order, seasonal_order=(0, 1, 1, 12),
                       boundary="adopt" if m == "m2" else "interior")
        lls[f"{m}_f{k}"] = fit.log_likelihood
        pred = 10 ** fit.forecast(24)["forecast"].to_numpy()
        row[m] = float(np.mean((pred - ap[a - 1:b]) ** 2))
        vals[f"{m}_f{k}"] = row[m]
    rows.append(row)
mses = pd.DataFrame(rows)
vals["m1_mean"], vals["m2_mean"] = mses["m1"].mean(), mses["m2"].mean()
ex5_5 = scalars(**{k: v for k, v in vals.items() if k.startswith("m1")})
ex5_5_m2 = scalars(**{f"m2_f{k}": vals[f"m2_f{k}"] for k in range(2, 10)})
ex5_5_m2_f1 = scalars(m2_f1=vals["m2_f1"], m2_mean=vals["m2_mean"])
ex5_5_m2_ll = scalars(**{f"ll_f{k}": lls[f"m2_f{k}"] for k in range(1, 10)})
mses
