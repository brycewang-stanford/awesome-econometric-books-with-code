# %% [markdown]
# # Chapter 13 — Simple exponential smoothing
#
# *Python Guide*, Chapter 13: simple exponential smoothing of `dhp` on the
# estimation sample February 1991 – December 2015. Stata reference:
# [`stata/ch13.do`](stata/ch13.do).
#
# | Stata | Python |
# |---|---|
# | `tssmooth exponential sm = dhp` | `bf_smooth.exponential(dhp)` |
# | — | `sp.ets(dhp, model="ANN")` |
#
# Two versions of the same smoother. Stata's `tssmooth exponential` starts
# the recursion from the mean of the first half of the sample and picks
# the smoothing constant that minimises the sum of squared one-step errors;
# `bf_smooth.py` writes that out in NumPy, and it is what the parity check
# compares. The guide's statsmodels `ExponentialSmoothing` estimates the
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
import bf_smooth
from bffit import scalars

# %%
data = bf_data.ukhp()
insample = data["dhp"][:"2015-12-01"]
outsample = data["dhp"]["2016-01-01":]
path, info = bf_smooth.exponential(insample.to_numpy(), forecast=len(outsample))
print(info)
sec13_1_ses = scalars(a=info["alpha"], s0=info["s1_0"], rss=info["rss"], rmse=info["rmse"])
sec13_1_forecast = path[len(insample)]
print("forecast for 2016-01 onwards:", sec13_1_forecast)

# %%
ann = sp.ets(insample.to_numpy(), model="ANN")
print(ann.summary())

# %%
plt.plot(insample.index, insample, label="in-sample")
plt.plot(outsample.index, outsample, label="out-of-sample")
plt.plot(data.index, path, label="simple exponential smoothing")
plt.legend()
plt.show()

# %%
PARITY_NOTES = {
    "sec13_1_ses": "the sum of squares is flat in the smoothing constant: Stata's search stops 1e-4 (relative) "
                   "from the minimiser; the sums of squares agree to 1e-8 and the forecasts to 5e-5",
}
