# %% [markdown]
# # Chapter 17 — Testing for unit roots
#
# *Python Guide*, Chapter 17: augmented Dickey–Fuller tests with 10 lags
# for the average UK house price, its first difference and its percentage
# change, and a DF-GLS test for the price. Stata reference:
# [`stata/ch17.do`](stata/ch17.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `dfuller hp, lags(10)` | `sp.unitroot(hp, test="adf", trend="c", lags=10)` |
# | `dfgls hp, maxlag(10) notrend` | `sp.unitroot(hp, test="dfgls", trend="c", lags=k)` |
#
# The guide's `arch.unitroot.DFGLS` defaults to a constant only (no
# trend), hence `notrend`; it picks the lag by AIC among 0, ..., 10.
# Stata's `dfgls` reports every lag 1, ..., 10, all on the sample of the
# longest lag; `sp.unitroot` runs each lag on all the observations that lag
# allows, so only the 10-lag statistic is compared.
#
# Original code for this chapter:
# [`unit_root.py.py`](original/src/chapter-17-testing-for-unit-roots/unit_root.py.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp

import bf_data
from bffit import scalars

# %%
data = bf_data.ukhp()
data["dhp1"] = data["Average House Price"].diff()
data = data.dropna()
series = {"hp": data["Average House Price"], "dhp1": data["dhp1"], "dhp": data["dhp"]}
for name, x in series.items():
    r = sp.unitroot(x.to_numpy(), test="adf", trend="c", lags=10)
    print(name, r.summary())
    globals()[f"sec17_1_adf_{name}"] = scalars(Zt=r.statistic, p=r.pvalue, N=r.n_obs)

# %%
r = sp.unitroot(series["hp"].to_numpy(), test="dfgls", trend="c", lags=10)
sec17_2_dfgls_hp = r.statistic
print(r.summary())
for k in range(11):
    print(k, round(sp.unitroot(series["hp"].to_numpy(), test="dfgls", trend="c", lags=k).statistic, 4))
