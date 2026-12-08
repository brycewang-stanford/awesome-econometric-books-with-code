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
# # Chapter 3 — Trends
#
# Cryer and Chan, *Time Series Analysis with Applications in R* (2nd ed.),
# Chapter 3, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | R (TSA) | Stata | StatsPAI |
# |---|---|---|
# | `lm(rwalk ~ time(rwalk))` | `regress rwalk t` | `sp.regress("rwalk ~ t", data=d)` |
# | `lm(tempdub ~ season(tempdub) - 1)` | `regress tempdub ibn.month, noconstant` | `sp.regress("tempdub ~ 0 + C(month)", data=d)` |
# | `lm(tempdub ~ harmonic(tempdub, 1))` | `regress tempdub c1 s1` | `sp.regress("tempdub ~ c1 + s1", data=d)` |
# | `acf(rstudent(model))` | `predict r, rstudent`; `corrgram r` | `sp.corrgram` of the studentized residuals |
#
# `harmonic()` uses R's time index (1964, 1964 + 1/12, ...): the cosine and
# sine of $2\pi t$. R's `acf` shows $\lfloor 10 \log_{10} n \rfloor$ lags.
# The studentized residuals come from `sp.influence_measures(fit)["rstudent"]`.
#
# Not covered: the plots (Exhibits 3.1, 3.6–3.11, 3.14, the histogram and
# QQ plot).
#
# Original code for this chapter: [`chap3.R`](original/chap3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from tsa_data import read, series
from tsafit import acf_fit


def rstudent(m):
    """Externally studentized residuals (Stata `predict, rstudent`)."""
    return sp.influence_measures(m)["rstudent"].to_numpy(float)


# %% [markdown]
# ## Exhibit 3.1 — Linear trend of the random walk
#
# ```r
# model1 = lm(rwalk ~ time(rwalk))
# ```

# %%
rw = pd.DataFrame({"rwalk": series("rwalk"), "t": np.arange(1, 61.0)})
ex3_1_rwalk = sp.regress("rwalk ~ t", data=rw)
print(ex3_1_rwalk.summary())

# %% [markdown]
# ## Exhibit 3.3 — Seasonal means (no intercept)
#
# ```r
# month. = season(tempdub); model2 = lm(tempdub ~ month. - 1)
# ```

# %%
td = read("tempdub")
temp = pd.DataFrame({"tempdub": td["tempdub"].to_numpy(float), "time": td.index.to_numpy(float)})
temp["month"] = np.tile(np.arange(1, 13), len(temp) // 12)
ex3_3_month = sp.regress("tempdub ~ 0 + C(month)", data=temp)
print(ex3_3_month.summary())

# %% [markdown]
# ## Exhibit 3.4 — Seasonal means with an intercept (January the base)
#
# ```r
# model3 = lm(tempdub ~ month.)
# ```

# %%
ex3_4_month = sp.regress("tempdub ~ C(month)", data=temp)
print(ex3_4_month.summary())

# %% [markdown]
# ## Exhibit 3.5 — Cosine trend
#
# ```r
# har. = harmonic(tempdub, 1); model4 = lm(tempdub ~ har.)
# ```

# %%
temp["c1"] = np.cos(2 * np.pi * temp["time"])
temp["s1"] = np.sin(2 * np.pi * temp["time"])
ex3_5_cos = sp.regress("tempdub ~ c1 + s1", data=temp)
print(ex3_5_cos.summary())

# %% [markdown]
# ## Exhibits 3.12–3.13 and 3.17 — ACF of the studentized residuals
#
# ```r
# acf(rstudent(model3)); acf(rstudent(model1))
# ```

# %%
ex3_12_rstud_acf = acf_fit(rstudent(ex3_4_month), 21)
ex3_17_rstud_acf = acf_fit(rstudent(ex3_1_rwalk), 17)
print(ex3_12_rstud_acf.params.head(6).to_string())
print(ex3_17_rstud_acf.params.head(6).to_string())
