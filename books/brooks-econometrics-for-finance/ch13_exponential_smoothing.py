# %% [markdown]
# # Chapter 13 — Simple exponential smoothing
#
# *Python Guide*, Chapter 13: simple exponential smoothing of `dhp` on the
# estimation sample February 1991 – December 2015. Stata reference:
# [`stata/ch13.do`](stata/ch13.do).
#
# | Stata | Python |
# |---|---|
# | `tssmooth exponential sm = dhp` | `sp.tssmooth(dhp, method="exponential")` |
# | — | `sp.ets(dhp, model="ANN")` |
#
# Two versions of the same smoother. Stata's `tssmooth exponential` starts
# the recursion from the mean of the first half of the sample and picks
# the smoothing constant that minimises the sum of squared one-step errors;
# `sp.tssmooth` (StatsPAI 1.48.0) follows the same rules, and it is what the
# parity check compares (the do-file carries Stata's search on to the minimum with
# [`tsspolish.ado`](stata/tsspolish.ado)). The guide's statsmodels `ExponentialSmoothing` estimates the
# starting level together with the constant, which is the simple
# exponential smoothing model of `sp.ets(model="ANN")` (fitted by maximum
# likelihood); Stata has no command for that version, so it is shown but
# not compared.
#
# Original code for this chapter:
# [`ARMA_exponential_smoothing.py.py`](original/src/chapter-13-exponential-smoothing-model/ARMA_exponential_smoothing.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np

import statspai as sp

import bf_data
from bffit import scalars

# %%
data = bf_data.ukhp()
insample = data["dhp"][:"2015-12-01"]
outsample = data["dhp"]["2016-01-01":]
ses = sp.tssmooth(insample, method="exponential", forecast=len(outsample))
print(ses.summary())
sec13_1_ses = scalars(a=ses.params["alpha"], s0=ses.initial["s1_0"], rss=ses.rss, rmse=ses.rmse)
path = ses.smoothed
sec13_1_forecast = float(path.iloc[len(insample)])
print("forecast for 2016-01 onwards:", sec13_1_forecast)

# %%
ann = sp.ets(insample.to_numpy(), model="ANN")
print(ann.summary())

# %%
plt.plot(insample.index, insample, label="in-sample")
plt.plot(outsample.index, outsample, label="out-of-sample")
plt.plot(path.index, path, label="simple exponential smoothing")
plt.legend()
plt.show()

# %%
PARITY_NOTES = {
    k: "Stata settings: tsspolish.ado carries tssmooth's own search on to the minimum of its sum of squares; the "
       "default command stops at alpha = 0.238364 instead of 0.238339, with the same sum of squares to 1e-8"
    for k in ("sec13_1_ses", "sec13_1_forecast")
}
