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
# # Chapter 17 — Event Studies
#
# Huntington-Klein, *The Effect*, Chapter 17, in StatsPAI: Google's return
# around the Alphabet announcement of 10 August 2015, and a panel event
# study. [`stata/ch17.do`](stata/ch17.do) runs the chapter's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Original code for this chapter:
# [`EventStudies.do`](original/EventStudies.do),
# [`EventStudies.py`](original/EventStudies.py) and
# [`EventStudies.R`](original/EventStudies.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data, sim_path
from fxfit import summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
g = read_data("google_stock")
est_window = g.date <= pd.Timestamp("2015-07-31")

# %% [markdown]
# ## 17.2 — Abnormal returns: mean, market and market-model adjusted
#
# ```stata
# summ google_return if date <= date("2015-07-31","YMD")
# g AR_mean = google_return - r(mean)
# g AR_market = google_return - sp500_return
# reg google_return sp500_return if date <= date("2015-07-31","YMD")
# predict risk_predict
# g AR_risk = google_return - risk_predict
# ```

# %%
g["AR_mean"] = f32(g.google_return - g.google_return[est_window].mean())
g["AR_market"] = f32(g.google_return - g.sp500_return)
ex17_1_market = sp.regress("google_return ~ sp500_return", data=g[est_window])
g["AR_risk"] = f32(g.google_return - f32(ex17_1_market.predict(g)))
ex17_2_AR = summ(g, ["AR_mean", "AR_market", "AR_risk"])
window = g[(g.date >= pd.Timestamp("2015-08-06")) & (g.date <= pd.Timestamp("2015-08-24"))]
ex17_3_AR_window = summ(window, ["AR_mean", "AR_market", "AR_risk"])
ex17_4_AR_aug11 = float(g.AR_risk[g.date == pd.Timestamp("2015-08-11")].iloc[0])
print(ex17_1_market.summary())
print(f"abnormal return on 11 August: {ex17_4_AR_aug11:.4f}")

fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(window.date, window.AR_risk)
ax.axvline(pd.Timestamp("2015-08-10"), color="grey", ls="--")
ax.set(title="Abnormal return, market model")
fig.autofmt_xdate()
plt.show()

# %% [markdown]
# ## 17.3 — An event study with several affected groups
#
# Ten groups over ten periods with a one-period effect in period 6; period 5
# is the reference.
#
# ```stata
# reg Y ib5.t, vce(cluster group) nocons
# ```

# %%
s = pd.read_csv(sim_path("ch17_group"))
s["group"] = (s.i - 1) // 10
s["t"] = (s.i - 1) % 10 + 1
s["Y"] = s.e + 1.0 * (s.t == 6)
periods = [1, 2, 3, 4, 6, 7, 8, 9, 10]
for k in periods:
    s[f"t{k}"] = (s.t == k).astype(float)
ex17_5_group = sp.regress("Y ~ -1 + " + " + ".join(f"t{k}" for k in periods), data=s, cluster="group")
print(ex17_5_group.summary())
