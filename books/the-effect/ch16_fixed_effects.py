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
# # Chapter 16 — Fixed Effects
#
# Huntington-Klein, *The Effect*, Chapter 16, in StatsPAI: life expectancy and
# GDP per capita (gapminder). [`stata/ch16.do`](stata/ch16.do) runs the
# chapter's Stata code; [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Original code for this chapter:
# [`FixedEffects.do`](original/FixedEffects.do),
# [`FixedEffects.py`](original/FixedEffects.py) and
# [`FixedEffects.R`](original/FixedEffects.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import Fit

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
g = read_data("gapminder")
g["logGDPpercap"] = f32(np.log(g.gdppercap))

# %% [markdown]
# ## 16.2 — Within variation by hand, and dummies
#
# ```stata
# by country, sort: egen lifeexp_mean = mean(lifeexp)
# ... regress lifeexp_within logGDPpercap_within
# encode country, g(country_number)
# regress lifeexp logGDPpercap i.country_number
# ```

# %%
w = g.copy()
for v in ["lifeexp", "logGDPpercap"]:
    w[f"{v}_mean"] = f32(w.groupby("country")[v].transform("mean"))
    w[f"{v}_within"] = f32(w[v] - w[f"{v}_mean"])
ex16_1_within = sp.regress("lifeexp_within ~ logGDPpercap_within", data=w)
lsdv = sp.regress("lifeexp ~ logGDPpercap + C(country)", data=g)
ex16_2_lsdv = Fit(lsdv.params[["logGDPpercap"]], lsdv.std_errors[["logGDPpercap"]], nobs=int(lsdv.nobs))
print(ex16_1_within.summary())

# %% [markdown]
# ## Two-way fixed effects and clustering
#
# ```stata
# reghdfe lifeexp logGDPpercap, a(country year)
# reghdfe lifeexp logGDPpercap, a(country) vce(cluster country)
# ```

# %%
ex16_3_twoway = sp.hdfe_ols("lifeexp ~ logGDPpercap | country + year", data=g)
print(ex16_3_twoway.summary())
ex16_3_r2within = float(ex16_3_twoway.r2_within if hasattr(ex16_3_twoway, "r2_within")
                        else ex16_3_twoway.diagnostics["R-squared (within)"])
ex16_4_cluster = sp.hdfe_ols("lifeexp ~ logGDPpercap | country", data=g, cluster="country")
print(ex16_4_cluster.summary())
