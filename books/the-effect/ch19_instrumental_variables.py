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
# # Chapter 19 — Instrumental Variables
#
# Huntington-Klein, *The Effect*, Chapter 19, in StatsPAI: Cai, de Janvry and
# Sadoulet's rice-insurance experiment, where a default option instruments the
# take-up rate among friends' peers. [`stata/ch19.do`](stata/ch19.do) runs the
# chapter's Stata code; [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Original code for this chapter:
# [`InstrumentalVariables.do`](original/InstrumentalVariables.do),
# [`InstrumentalVariables.py`](original/InstrumentalVariables.py) and
# [`InstrumentalVariables.R`](original/InstrumentalVariables.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import Fit

si = read_data("social_insure")
controls = ["male", "age", "agpop", "ricearea_2010", "literacy", "intensive", "risk_averse", "disaster_prob"]
C = "C(village) + " + " + ".join(controls)

# %% [markdown]
# ## 19.2 — 2SLS with village fixed effects, clustered by address
#
# ```stata
# encode village, g(villid)
# ivregress 2sls takeup_survey (pre_takeup_rate = default) male age agpop ///
#     ricearea_2010 literacy intensive risk_averse disaster_prob i.villid, cluster(address) first
# ```

# %%
ex19_1_iv = sp.iv(f"takeup_survey ~ {C} + (pre_takeup_rate ~ default)", data=si, cluster="address", small=False)
print(ex19_1_iv.summary())

# %% [markdown]
# The first stage:

# %%
fs = sp.regress(f"pre_takeup_rate ~ {C} + default", data=si, cluster="address")
names = controls + ["default", "_cons"]
src = controls + ["default", "Intercept"]
ex19_2_firststage = Fit(pd.Series(fs.params[src].to_numpy(), index=names),
                        pd.Series(fs.std_errors[src].to_numpy(), index=names), nobs=int(fs.nobs))
ex19_3_fs_F = float(ex19_1_iv.diagnostics["First-stage F (pre_takeup_rate)"])
print(ex19_2_firststage.params.round(4))
print(f"first-stage F (cluster-robust): {ex19_3_fs_F:.2f}")
