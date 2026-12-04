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
# # Chapter 3 — Graphical Causal Models
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# Most of the chapter draws causal graphs (graphviz) and queries
# d-separation (networkx, not in this repository's requirements); those
# have no number to compare. Two examples
# have data: adjusting for past profits in a toy consultancy example, and a
# simulation of selection bias when only customers who answer a survey are
# observed.
#
# Original code for this chapter:
# [`03-Graphical-Models.ipynb`](original/causal-inference-in-python/03-Graphical-Models.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cip_data import save_sim
from cipfit import scalars

# %% [markdown]
# ## An identification example with data
#
# Six firms: the naive difference in next-semester profits between firms
# that hired the consultancy and firms that did not, and the difference
# within each level of past profits. Regressing on the treatment with
# past-profit dummies and their interaction gives the within-group
# differences as coefficients.
#
# ```stata
# regress profits_next_6m consultancy
# regress profits_next_6m i.profits_prev_6m##i.consultancy
# ```

# %%
df = pd.DataFrame(dict(
    profits_prev_6m=[1.0, 1.0, 1.0, 5.0, 5.0, 5.0],
    consultancy=[0, 0, 1, 0, 1, 1],
    profits_next_6m=[1, 1.1, 1.2, 5.5, 5.7, 5.7],
))
ex3_1 = sp.regress("profits_next_6m ~ consultancy", data=df)
print(ex3_1.params)
by_group = sp.regress("profits_next_6m ~ C(profits_prev_6m) * consultancy", data=df)
avg_df = df.groupby(["consultancy", "profits_prev_6m"])["profits_next_6m"].mean()
print(avg_df.loc[1] - avg_df.loc[0])
ex3_2 = scalars(effect_prev1=by_group.params["consultancy"],
                effect_prev5=by_group.params["consultancy"]
                + by_group.params["C(profits_prev_6m)[T.5.0]:consultancy"])
print(ex3_2.params)

# %% [markdown]
# ## Selection bias
#
# The book's simulation (seed 2, n = 100,000): a new feature raises
# satisfaction by 0.4 and NPS with it, but only customers who answer the
# survey are observed, and answering depends on both the feature and
# satisfaction. The draws are written to the cache for the do-file.
#
# ```stata
# regress nps new_feature                     // all customers
# regress nps new_feature if responded == 1   // the survey answers
# ```

# %%
np.random.seed(2)
n = 100000
new_feature = np.random.binomial(1, 0.5, n)
satisfaction_0 = np.random.normal(0, 0.5, n)
satisfaction_1 = satisfaction_0 + 0.4
satisfaction = new_feature * satisfaction_1 + (1 - new_feature) * satisfaction_0
nps_0 = np.random.normal(satisfaction_0, 1)
nps_1 = np.random.normal(satisfaction_1, 1)
nps = new_feature * nps_1 + (1 - new_feature) * nps_0
responded = (np.random.normal(0 + new_feature + satisfaction, 1) > 1).astype(int)
tr_df = pd.DataFrame(dict(new_feature=new_feature, responded=responded, nps_0=nps_0, nps_1=nps_1,
                          nps=nps))
save_sim(tr_df, "ch03_nps.csv")
print(tr_df.groupby("new_feature").mean())
print(tr_df.groupby(["responded", "new_feature"]).mean())

ex3_3 = sp.regress("nps ~ new_feature", data=tr_df)
ex3_4 = sp.regress("nps ~ new_feature", data=tr_df.query("responded == 1"))
means = tr_df.groupby(["responded", "new_feature"]).mean()
ex3_5 = scalars(**{f"{c}_r{r}_t{t}": means.loc[(r, t), c] for r in [0, 1] for t in [0, 1]
                   for c in ["nps_0", "nps_1"]},
                **{f"responded_t{t}": tr_df.groupby("new_feature")["responded"].mean()[t] for t in [0, 1]})
print(ex3_4.summary())
