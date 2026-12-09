# %% [markdown]
# # Chapter 12 — Forecasting using ARMA models
#
# *Python Guide*, Chapter 12: an AR(2) for `dhp` on the estimation sample
# February 1991 – December 2015, static (one-step-ahead) and dynamic
# (multi-step) forecasts for January 2016 – March 2018, and the RMSE.
# Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `arima dhp if m <= tm(2015m12), ar(1 2)` | `sp.arima(dhp[:"2015-12"], order=(2, 0, 0))` |
# | `predict f, y` / `predict f, y dynamic(tm(2016m1))` | `res.predict()` / `res.predict(dynamic=t0)` (full-sample fit); the AR(2) recursion with the estimates (estimation-sample fit) |
#
# The guide fits the AR(2) on the in-sample data and prints it, but then
# re-fits it on the *whole* sample before predicting, so its "forecasts"
# use the hold-out months in the estimation. Both versions are here: the
# guide's (full-sample fit) and the textbook's (estimation-sample fit).
#
# Original code for this chapter:
# [`ARMA_forecast.py.py`](original/src/chapter-12-ARMA-forecasting/ARMA_forecast.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import arima_fit, scalars, vector

# %%
data = bf_data.ukhp()
dhp = data["dhp"]
insample = dhp[:"2015-12-01"]
outsample = dhp["2016-01-01":"2018-03-01"]
ins = sp.arima(insample.to_numpy(), order=(2, 0, 0))
print(ins.summary())
sec12_1_ar2_insample = arima_fit(ins)
full = sp.arima(dhp.to_numpy(), order=(2, 0, 0))
sec12_1_ar2_full = arima_fit(full)


# %% [markdown]
# ## Static and dynamic forecasts
#
# For an AR(2) with mean μ the one-step forecast is
# μ + φ₁(y₍t−1₎ − μ) + φ₂(y₍t−2₎ − μ); the dynamic forecast feeds its own
# forecasts back in from January 2016 on. After the full-sample fit these
# are Stata's in-sample `predict` and `predict, dynamic()`, which
# `ARIMAResult.predict` gives (StatsPAI 1.48.0). The estimation-sample fit
# has not seen the hold-out months, so its forecasts are written out as
# that recursion with StatsPAI's estimates.

# %%
def forecasts(res, y, start):
    i0 = int(np.searchsorted(dhp.index, pd.Timestamp(start)))
    if res is full:
        return (res.predict()["prediction"].to_numpy()[i0:],
                res.predict(dynamic=i0)["prediction"].to_numpy()[i0:])
    mu, p1, p2 = res.params["const"], res.params["ar.L1"], res.params["ar.L2"]
    y = y.to_numpy()
    static = mu + p1 * (y[i0 - 1:-1] - mu) + p2 * (y[i0 - 2:-2] - mu)
    path = list(y[:i0])
    for _ in range(len(y) - i0):
        path.append(mu + p1 * (path[-1] - mu) + p2 * (path[-2] - mu))
    return static, np.array(path[i0:])


def rmse(f, y):
    return float(np.sqrt(((f - y) ** 2).mean()))


y_out = outsample.to_numpy()
for tag, res in [("full", full), ("insample", ins)]:
    st, dy = forecasts(res, dhp, "2016-01-01")
    globals()[f"sec12_2_static_{tag}"] = vector("f", st)
    globals()[f"sec12_2_dynamic_{tag}"] = vector("f", dy)
    globals()[f"sec12_2_rmse_{tag}"] = scalars(static=rmse(st, y_out), dynamic=rmse(dy, y_out))
    print(tag, "RMSE static", rmse(st, y_out), "dynamic", rmse(dy, y_out))

# %%
st, dy = forecasts(full, dhp, "2016-01-01")
plt.plot(outsample.index, y_out, label="dhp")
plt.plot(outsample.index, st, label="static")
plt.plot(outsample.index, dy, label="dynamic")
plt.legend()
plt.show()
