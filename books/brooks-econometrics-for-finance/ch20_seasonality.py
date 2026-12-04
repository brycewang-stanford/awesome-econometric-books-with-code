# %% [markdown]
# # Chapter 20 — Modelling seasonality and regime switching
#
# *Python Guide*, Chapter 20: a January dummy in the APT-style regression
# of Chapter 10, and a two-state Markov-switching model for UK house-price
# changes. Stata reference: [`stata/ch20.do`](stata/ch20.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress ermsoft ... jandum` | `sp.regress("ermsoft ~ ... + JANDUM", data=df)` |
# | `mswitch dr dhp, varswitch` | `sp.mswitch(dhp, states=2, model="dr", switch_variance=True)` |
# | `estat transition`, `estat duration` | `.transition_table`, `.durations` |
#
# Original code for this chapter:
# [`src/chapter-20-modelling-seasonality/`](original/src/chapter-20-modelling-seasonality/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit, scalars

# %% [markdown]
# ## 20.1 Dummy variables for seasonality

# %%
data = bf_data.macro().dropna()
data["JANDUM"] = (data.index.month == 1).astype(float)
data["APR00DUM"] = (data.index == "2000-04-01").astype(float)
data["DEC00DUM"] = (data.index == "2000-12-01").astype(float)
sec20_1_jandum = sp.regress("ermsoft ~ ersandp + dprod + dcredit + dinflation + dmoney + dspread + rterm"
                            " + APR00DUM + DEC00DUM + JANDUM", data=data)
print(sec20_1_jandum.summary())

# %% [markdown]
# ## 20.2 Markov switching
#
# A mean and a variance for each of two regimes. Below: the two means, the
# two standard deviations, the transition probabilities p₁₁ and p₂₁, the
# log likelihood and the expected durations.

# %%
dhp = bf_data.ukhp()["dhp"]
ms = sp.mswitch(dhp.to_numpy(), states=2, model="dr", switch_variance=True)
print(ms.summary())
pt = ms.params.set_index(["state", "term"])
tt = ms.transition_table.set_index(["from", "to"])
keys = [("state1", "const"), ("state2", "const"), ("state1", "sigma"), ("state2", "sigma")]
names = ["cons_s1", "cons_s2", "sigma_s1", "sigma_s2", "p11", "p21"]
b = [pt.loc[k, "estimate"] for k in keys] + [tt.loc[("state1", "state1"), "estimate"],
                                              tt.loc[("state2", "state1"), "estimate"]]
se = [pt.loc[k, "se"] for k in keys] + [tt.loc[("state1", "state1"), "se"], tt.loc[("state2", "state1"), "se"]]
sec20_2_mswitch = Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(ms.n_obs))
sec20_2_mswitch_ll = ms.log_likelihood
print(ms.durations)
dur = ms.durations
sec20_2_duration = scalars(d1=np.asarray(dur["estimate"] if isinstance(dur, pd.DataFrame) else dur, float).ravel()[0],
                           d2=np.asarray(dur["estimate"] if isinstance(dur, pd.DataFrame) else dur, float).ravel()[1])

# %%
sm = ms.smoothed
plt.plot(dhp.index, np.asarray(sm)[:, 1] if np.ndim(sm) == 2 else sm)
plt.title("Smoothed probability of state 2")
plt.show()
