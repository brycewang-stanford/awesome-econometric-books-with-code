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
# # Chapter 14 — Interaction
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 14
# (a draft chapter), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# When the effect differs across groups whose make-up differs between the
# exposed and the unexposed, the ATE, ATT and ATU differ. Here the effect of
# Extra Magic Mornings varies with the ticket season, and g-computation with
# an exposure × season interaction and the ATE, ATT and ATC weights each
# recover the three estimands. The chapter's DAGs of interaction are
# diagrams only.
#
# Original code for this chapter:
# [`14-interaction.qmd`](original/chapters/14-interaction.qmd)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import statspai as sp
from cirfit import comp, seven_dwarfs

warnings.filterwarnings("ignore")
PARITY_NOTES = {}
d = seven_dwarfs(9)
t = "park_extra_magic_morning"

# %% [markdown]
# ## G-computation with an interaction
#
# ```stata
# regress wait_minutes_posted_avg i.park_extra_magic_morning##(c.regular c.value) park_close park_temperature_high
# margins, dydx(park_extra_magic_morning)
# margins if park_extra_magic_morning == 1, dydx(park_extra_magic_morning)
# margins if park_extra_magic_morning == 0, dydx(park_extra_magic_morning)
# ```

# %%
mi = sp.regress("wait_minutes_posted_avg ~ park_extra_magic_morning + regular + value + park_close"
                " + park_temperature_high + park_extra_magic_morning:regular + park_extra_magic_morning:value",
                data=d)
ex14_1 = comp(sp.avg_comparisons(mi, variables=t),
              sp.avg_comparisons(mi, variables={t: [0, 1]}, newdata=d[d[t] == 1]),
              sp.avg_comparisons(mi, variables={t: [0, 1]}, newdata=d[d[t] == 0]))
print(ex14_1.params.to_dict())

# %% [markdown]
# ## Weighting for each estimand
#
# ```stata
# regress wait_minutes_posted_avg park_extra_magic_morning [aweight = w_ate]   // w_att, w_atc
# ```

# %%
fit = sp.logit("park_extra_magic_morning ~ regular + value + park_close + park_temperature_high", data=d)
ps = np.asarray(fit.predict(d), float)
for est in ("ATE", "ATT", "ATC"):
    d[f"w_{est.lower()}"] = np.asarray(sp.ps_weights(ps, d[t], est))
ex14_2 = sp.regress(f"wait_minutes_posted_avg ~ {t}", data=d, weights="w_ate")
ex14_3 = sp.regress(f"wait_minutes_posted_avg ~ {t}", data=d, weights="w_att")
ex14_4 = sp.regress(f"wait_minutes_posted_avg ~ {t}", data=d, weights="w_atc")
print(ex14_2.params[t], ex14_3.params[t], ex14_4.params[t])
