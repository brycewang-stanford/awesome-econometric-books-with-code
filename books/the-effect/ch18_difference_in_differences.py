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
# # Chapter 18 — Difference-in-Differences
#
# Huntington-Klein, *The Effect*, Chapter 18, in StatsPAI: California's
# "active choice" organ-donation question (Kessler and Roth). The do-file
# [`stata/ch18.do`](stata/ch18.do) runs the chapter's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares.
#
# Original code for this chapter:
# [`DifferenceinDifference.do`](original/DifferenceinDifference.do),
# [`DifferenceinDifference.py`](original/DifferenceinDifference.py) and
# [`DifferenceinDifference.R`](original/DifferenceinDifference.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from effect_data import read_data
from fxfit import Fit

od = read_data("organ_donations")

# %% [markdown]
# ## 18.2 — Two-way fixed effects
#
# ```stata
# g Treated = state == "California" & inlist(quarter, "Q32011","Q42011","Q12012")
# reghdfe rate Treated, a(state quarter) vce(cluster state)
# ```

# %%
od["Treated"] = ((od.state == "California") & od.quarter.isin(["Q32011", "Q42011", "Q12012"])).astype(float)
ex18_1_twfe = sp.hdfe_ols("rate ~ Treated | state + quarter", data=od, cluster="state")
print(ex18_1_twfe.summary())

# %% [markdown]
# ## 18.2.3 — Placebo treatments before the policy

# %%
pre = od[od.quarter_num <= 3].copy()
pre["FakeTreat1"] = ((pre.state == "California") & pre.quarter.isin(["Q12011", "Q22011"])).astype(float)
pre["FakeTreat2"] = ((pre.state == "California") & (pre.quarter == "Q22011")).astype(float)
ex18_2_fake1 = sp.hdfe_ols("rate ~ FakeTreat1 | state + quarter", data=pre, cluster="state")
ex18_3_fake2 = sp.hdfe_ols("rate ~ FakeTreat2 | state + quarter", data=pre, cluster="state")

# %% [markdown]
# ## 18.2.4 — Effects by quarter
#
# ```stata
# reghdfe rate California##ib3.quarter_num, a(state quarter_num) vce(cluster state)
# ```

# %%
es = od.copy()
quarters = [1, 2, 4, 5, 6]
for q in quarters:
    es[f"ca_q{q}"] = ((es.state == "California") & (es.quarter_num == q)).astype(float)
m = sp.hdfe_ols("rate ~ " + " + ".join(f"ca_q{q}" for q in quarters) + " | state + quarter_num", data=es,
                cluster="state")
ex18_4_eventstudy = Fit(pd.Series(m.params[[f"ca_q{q}" for q in quarters]].to_numpy(),
                                  index=[f"q{q}" for q in quarters]),
                        pd.Series(m.std_errors[[f"ca_q{q}" for q in quarters]].to_numpy(),
                                  index=[f"q{q}" for q in quarters]))
coef = pd.Series(0.0, index=range(1, 7))
se = pd.Series(0.0, index=range(1, 7))
coef[quarters], se[quarters] = ex18_4_eventstudy.params.to_numpy(), ex18_4_eventstudy.std_errors.to_numpy()
fig, ax = plt.subplots(figsize=(6, 3.5))
ax.errorbar(coef.index, coef, yerr=1.96 * se, marker="o", capsize=3)
ax.axhline(0, color="grey", lw=1)
ax.set(xlabel="quarter", title="California relative to other states, quarter 3 = 0")
plt.show()
