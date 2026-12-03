# %% [markdown]
# # Chapter 7 — Matched-pair experiments
#
# The book's R code is [`original/chapter07.R`](original/chapter07.R); the
# Stata reference run is [`stata/ch07.do`](stata/ch07.do). Both FRTs below
# enumerate every assignment, so the p-values are exact and identical in
# the two programs.

# %%
import itertools
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data
from dnfit import scalars

warnings.filterwarnings("ignore")


def mp_signs(n_pairs: int) -> np.ndarray:
    """All 2^n sign vectors, in the order of the book's MP_enumerate(1:2^n)."""
    i = np.arange(2 ** n_pairs)[:, None]
    a = 2 ** np.arange(n_pairs - 1, -1, -1)
    return 2 * ((i % (2 * a)) >= a).astype(int) - 1


# %% [markdown]
# ## 7.5.1 Darwin's Zea mays data
#
# The statistic is the mean of the 15 paired differences; its randomization
# distribution flips the sign of every pair, 2^15 = 32,768 assignments.
#
# Stata: `ttest cross == self` for the mean; the enumeration in Mata

# %%
zea = data("ZeaMays")
diff = zea["diff"].to_numpy()
t_obs = sp.ttest(zea, "cross", other="self", paired=True).estimate
S = mp_signs(len(diff))
t_ran = (S * np.abs(diff)).sum(1) / len(diff)
sec7_5_darwin = scalars(t_obs=t_obs, p=np.mean(t_ran >= t_obs - 1e-9))
print(sec7_5_darwin.params)
plt.hist(t_ran, bins=50, color="grey"); plt.axvline(t_obs, color="k"); plt.show()

# %% [markdown]
# ## 7.5.2 The television experiment (Imbens and Rubin): covariate adjustment in matched pairs
#
# Stata: `regress diffy` · `regress diffy diffx`

# %%
xy = np.array([12.9, 12.0, 54.6, 60.6, 15.1, 12.3, 56.5, 55.5, 16.8, 17.2, 75.2, 84.8,
               15.8, 18.9, 75.6, 101.9, 13.9, 15.3, 55.3, 70.6, 14.5, 16.6, 59.3, 78.4,
               17.0, 16.0, 87.0, 84.2, 15.8, 20.1, 73.7, 108.6]).reshape(8, 4)
tv = pd.DataFrame(xy, columns=["x_control", "x_treatment", "y_control", "y_treatment"])
tv["diffx"] = tv["x_treatment"] - tv["x_control"]
tv["diffy"] = tv["y_treatment"] - tv["y_control"]
sec7_5_unadj = sp.regress("diffy ~ 1", data=tv)
sec7_5_adj = sp.regress("diffy ~ diffx", data=tv)
print(sec7_5_unadj.params, sec7_5_unadj.std_errors)
print(sec7_5_adj.params, sec7_5_adj.std_errors)

# %% [markdown]
# The FRT with the t statistics of the two intercepts, over all 2^8 = 256
# sign flips.

# %%
t_un, t_adj = [], []
for s in mp_signs(8):
    d = pd.DataFrame({"y": tv["diffy"] * s, "x": tv["diffx"] * s})
    f0 = sp.regress("y ~ 1", data=d)
    f1 = sp.regress("y ~ x", data=d)
    t_un.append(f0.tvalues["Intercept"])
    t_adj.append(f1.tvalues["Intercept"])
t_un, t_adj = np.array(t_un), np.array(t_adj)
obs_un = sec7_5_unadj.tvalues["Intercept"]
obs_adj = sec7_5_adj.tvalues["Intercept"]
sec7_5_frt = scalars(p_unadj=np.mean(np.abs(t_un) >= abs(obs_un) - 1e-12),
                     p_adj=np.mean(np.abs(t_adj) >= abs(obs_adj) - 1e-12))
print(sec7_5_frt.params)
