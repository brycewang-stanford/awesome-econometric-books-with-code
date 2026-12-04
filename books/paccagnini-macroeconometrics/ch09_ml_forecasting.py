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
# # Chapter 9 — Forecasting with machine learning: the linear benchmark
#
# Paccagnini, *Macroeconometrics*, Chapter 9, the author's
# `empirical_example_ML_forecasting.py`: direct $h$-step forecasts of GDP
# growth and inflation, 1954Q4–2025Q3, expanding window, the last 60
# targets out of sample, $h = 1$ and $4$. The chapter's data files are the
# same FRED series as Chapter 3's. Stata reference:
# [`stata/ch09.do`](stata/ch09.do).
#
# What is ported is the book's linear benchmark, labelled "VAR": the OLS
# regression of $y_{t+h}$ on four lags of all three variables, with a 90%
# normal prediction interval from the residual standard error (divisor
# $n - k$).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | `VARModel` (OLS, direct forecast) | `sp.regress` | `regress` + `predict` |
# | RMSE, MAE, coverage, interval width | `sp.forecast_accuracy`, numpy | Mata |
#
# **Not ported.** LASSO, ridge and elastic net with five-fold
# cross-validation (`LassoCV`, `RidgeCV`, `ElasticNetCV`) depend on
# scikit-learn's penalty grids, coordinate descent and fold assignment,
# which no StatsPAI or Stata command reproduces; the random forest is
# random; the book's single-equation "BVAR" is its own closed form and is
# covered by Chapter 5. The book's training sets also include targets
# $y_{s+h}$ dated after the forecast origin when $h = 4$; that is kept.
#
# Original code for this chapter: [`Chapter9/`](original/Chapter9/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from pa_data import fred3
from pafit import scalars

pd.set_option("display.width", 160)
VARS = ["gdp_growth", "inflation", "fedfunds"]
f3 = fred3().dropna().reset_index(drop=True)
df = pd.DataFrame({"q": f3.q, "gdp_growth": 400 * np.log(f3.GDPC1).diff(),
                   "inflation": 400 * np.log(f3.GDPDEF).diff(), "fedfunds": f3.FEDFUNDS}).dropna()
df = df[(df.q >= -21) & (df.q <= 262)].reset_index(drop=True)   # 1954Q4-2025Q3
print(len(df), "quarters")
p, n_test = 4, 60


def design(target, h):
    T = len(df)
    X = pd.DataFrame({f"{v}_l{l + 1}": df[v].to_numpy()[p - l - 1:T - h - l] for l in range(p) for v in VARS})
    X["y"] = df[target].to_numpy()[p + h - 1:T]
    return X


for target in ("gdp_growth", "inflation"):
    out = {}
    for h in (1, 4):
        X = design(target, h)
        names = [c for c in X.columns if c != "y"]
        T0 = len(X) - n_test
        fc, lo, hi, act = [], [], [], []
        for t in range(n_test):
            r = sp.regress("y ~ " + " + ".join(names), data=X.iloc[:T0 + t])
            x = X.iloc[T0 + t]
            f = r.params["Intercept"] + x[names] @ r.params[names]
            s = np.sqrt(r.data_info["rss"] / r.data_info["df_resid"])
            fc.append(f), lo.append(f - norm.ppf(0.95) * s), hi.append(f + norm.ppf(0.95) * s), act.append(x.y)
        fc, lo, hi, act = map(np.array, (fc, lo, hi, act))
        a = sp.forecast_accuracy(act, fc)
        out.update({f"rmse_h{h}": a["RMSE"].iloc[0], f"mae_h{h}": a["MAE"].iloc[0],
                    f"cover_h{h}": np.mean((act >= lo) & (act <= hi)), f"width_h{h}": np.mean(hi - lo),
                    f"mean_fc_h{h}": fc.mean()})
    globals()[f"ex9_1_ols_{target}"] = scalars(**out)
    print(target, pd.Series(out).round(4).to_dict())
