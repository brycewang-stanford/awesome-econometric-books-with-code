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
# # Chapter 8 — Exponential smoothing
#
# *Forecasting: Principles and Practice, the Pythonic Way*, Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# | Book (statsforecast) | Stata | StatsPAI |
# |---|---|---|
# | `AutoETS(model="ANN")`, `"AAN"`, `damped=True` | `pets` (Mata ML) | `sp.ets(y, model=..., damped=...)` |
# | `AutoETS(season_length=4, model="AAA" / "MAM")` | `pets ..., season(A/M) m(4)` | `sp.ets(y, model, period=4)` |
# | `AutoETS(season_length=4)` | — (the chosen ETS(M,N,M) is fitted) | `sp.ets(y, "ZZZ", period=4)` |
#
# Stata has no exponential smoothing state-space command (`tssmooth`
# smooths with fixed parameters and no likelihood), so `pets.ado` codes
# the ETS likelihood of Hyndman et al. (2008) in Mata and maximises it by
# Nelder–Mead within the same parameter bounds as statsforecast/forecast.
# Compared: the smoothing parameters, the initial states, the
# log-likelihood and the point forecasts.
#
# **Left out.** The prediction intervals (for multiplicative models they
# have no closed form), the www-usage cross-validation (90 refits per
# method), and the daily pedestrian Holt–Winters model (shown run-only).
#
# Original code for this chapter:
# [`08-exponential-smoothing.py`](original/08-exponential-smoothing.py)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import fp_data
from fpfit import Fit, scalars

warnings.filterwarnings("ignore")


def ets_fit(r, h=0):
    """Smoothing parameters, initial states, log-likelihood, point forecasts."""
    p = pd.concat([r.params.rename({"alpha": "alpha_s"}), r.initial_state,
                   pd.Series({"ll": r.log_likelihood})])
    if h:
        p = pd.concat([p, pd.Series(r.forecast(h)["forecast"].to_numpy(),
                                    index=[f"f{j}" for j in range(1, h + 1)])])
    return Fit(p.astype(float), pd.Series(0.0, index=p.index))


# %% [markdown]
# ## 8.1 Simple exponential smoothing — Algerian exports

# %%
algeria = fp_data.read("algeria_exports", parse_dates=["ds"])[["ds", "y"]]
fp_data.save("ch08_algeria", algeria)
ses = sp.ets(algeria["y"].to_numpy(), model="ANN")
sec8_1_algeria_ses = ets_fit(ses, 5)
ses.forecast(5)

# %% [markdown]
# ## 8.2 Methods with trend — Australian population (millions)
#
# Holt's linear method, and the damped method with φ fixed at 0.9, as in
# the book.

# %%
economy = fp_data.read("aus_economy", parse_dates=["ds"])
pop = economy.assign(y=economy["y"] / 1e6)[["ds", "y"]]
fp_data.save("ch08_population", pop)
holt = sp.ets(pop["y"].to_numpy(), model="AAN")
sec8_2_pop_holt = ets_fit(holt, 10)
damped09 = sp.ets(pop["y"].to_numpy(), model="AAN", damped=True, phi=0.9)
sec8_2_pop_damped = ets_fit(damped09, 15)
pd.DataFrame({"Holt": holt.params, "Damped (phi = 0.9)": damped09.params})

# %% [markdown]
# ### Internet usage per minute — damped Holt with φ estimated

# %%
www = fp_data.read("www_usage")[["ds", "y"]]
fp_data.save("ch08_www", www)
damped = sp.ets(www["y"].to_numpy(), model="AAN", damped=True)
sec8_2_www_damped = ets_fit(damped, 10)
damped.params

# %% [markdown]
# ## 8.3 Methods with seasonality — Australian holiday trips (thousands)
#
# ETS(A,A,A) and ETS(M,A,M); then `AutoETS`, which chooses ETS(M,N,M).

# %%
tourism = fp_data.read("tourism", parse_dates=["ds"])
holidays = (tourism.loc[tourism["Purpose"] == "Holiday"].groupby("ds", as_index=False)["y"].sum()
            .assign(y=lambda x: x["y"] / 1e3))
fp_data.save("ch08_holidays", holidays)
hy = holidays["y"].to_numpy()
aaa = sp.ets(hy, model="AAA", period=4)
mam = sp.ets(hy, model="MAM", period=4)
auto = sp.ets(hy, model="ZZZ", period=4)
print("AutoETS:", auto.model)
mnm = sp.ets(hy, model="MNM", period=4)
sec8_3_holidays_aaa = ets_fit(aaa, 12)
sec8_3_holidays_mam = ets_fit(mam, 12)
sec8_6_holidays_mnm = ets_fit(mnm, 8)
pd.DataFrame({"AAA": sec8_3_holidays_aaa.params.iloc[:9], "MAM": sec8_3_holidays_mam.params.iloc[:9]})

# %%
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.plot(holidays["ds"], hy, color="black", lw=1)
future = pd.date_range(holidays["ds"].iloc[-1], periods=13, freq="QS")[1:]
ax.plot(future, aaa.forecast(12)["forecast"], label="additive")
ax.plot(future, mam.forecast(12)["forecast"], label="multiplicative")
ax.set(title="Australian domestic tourism", ylabel="Overnight trips (millions)")
ax.legend()
plt.show()

# %% [markdown]
# ### Daily pedestrian counts — damped multiplicative Holt–Winters (run only)

# %%
ped = fp_data.read("pedestrian", parse_dates=["ds"])
sth = (ped.loc[(ped["unique_id"] == "Southern Cross Station") & ped["ds"].between("2016-07", "2016-08-14")]
       .groupby("ds")["y"].sum().div(1e3).reset_index())
train = sth.loc[sth["ds"] < "2016-08"]
hw = sp.ets(train["y"].to_numpy(), model="MAM", damped=True, period=7)
print(hw.params.round(4).to_dict())
hw.forecast(14).head()
