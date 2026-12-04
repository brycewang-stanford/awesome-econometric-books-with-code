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
# # Chapter 3 — Potential outcomes and counterfactuals
#
# Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*, Chapter 3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# Ten people, each with a known happiness after chocolate and after vanilla
# ice cream. The chapter assigns flavours in several ways and compares the
# observed group means with the true average effect, to show what
# exchangeability, positivity, consistency and no interference buy. The
# assignments are the book's: they come from R's `rbinom` after the book's
# `set.seed()` calls and are written out below, so the numbers are the
# book's.
#
# Original code for this chapter:
# [`03-po-counterfactuals.qmd`](original/chapters/03-po-counterfactuals.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from cirfit import scalars

y_chocolate = np.array([4, 4, 6, 5, 6, 5, 6, 7, 5, 6], float)
y_vanilla = np.array([1, 3, 4, 5, 5, 6, 8, 6, 3, 5], float)
data = pd.DataFrame({"id": range(1, 11), "y_chocolate": y_chocolate, "y_vanilla": y_vanilla})
data["causal_effect"] = data["y_chocolate"] - data["y_vanilla"]
print(data)

# %% [markdown]
# ## The average causal effect, known because both potential outcomes are
#
# ```stata
# summarize y_chocolate y_vanilla causal_effect
# ```

# %%
ex3_1 = scalars(avg_chocolate=data["y_chocolate"].mean(), avg_vanilla=data["y_vanilla"].mean(),
                avg_causal_effect=data["causal_effect"].mean())
print(ex3_1.params)


def observed(exposure, outcome=None):
    d = data.assign(exposure=exposure)
    d["observed_outcome"] = np.where(d["exposure"] == "chocolate", d["y_chocolate"], d["y_vanilla"]) \
        if outcome is None else outcome
    return d


def by_flavour(d, col="exposure"):
    m = d.groupby(col)["observed_outcome"].mean()
    print(m)
    return m


C, V = "chocolate", "vanilla"

# %% [markdown]
# ## Randomized flavours
#
# ```stata
# tabstat observed_outcome, by(exposure) stat(mean)
# ```

# %%
data_observed = observed([C, C, V, C, C, V, C, C, V, C])
m = by_flavour(data_observed)
ex3_2 = scalars(chocolate=m[C], vanilla=m[V])

# %% [markdown]
# ## Exchangeability violated: people mostly get the flavour they prefer

# %%
data_observed_exch = observed([C, C, V, V, C, C, V, C, C, C])
m = by_flavour(data_observed_exch)
ex3_3 = scalars(chocolate=m[C], vanilla=m[V])

# %% [markdown]
# ## Positivity: who got which flavour, by preference

# %%
data_observed_pos = observed([C, C, C, V, C, V, V, C, C, C])
data_observed_pos["prefer_chocolate"] = data_observed_pos["y_chocolate"] > data_observed_pos["y_vanilla"]
tab = data_observed_pos.groupby(["prefer_chocolate", "exposure"]).size()
print(tab)
ex3_4 = scalars(n_f_c=tab.get((False, C), 0), n_f_v=tab.get((False, V), 0),
                n_t_c=tab.get((True, C), 0), n_t_v=tab.get((True, V), 0))

# %% [markdown]
# ## Positivity violated by a structural zero: an allergy forces chocolate

# %%
data_observed_struc = observed([V, V, C, C, V, C, C, V, C, V])
m = by_flavour(data_observed_struc)
ex3_5 = scalars(chocolate=m[C], vanilla=m[V])

# %% [markdown]
# ## Consistency violated: a poorly defined exposure (spoiled chocolate gives 0)

# %%
unobs = [V, V, C, C, V, "chocolate (spoiled)", V, V, "chocolate (spoiled)", V]
out = np.where(np.array(unobs) == C, y_chocolate, np.where(np.array(unobs) == V, y_vanilla, 0.0))
data_observed_poorly_defined = observed([V if u == V else C for u in unobs], out)
data_observed_poorly_defined["exposure_unobserved"] = unobs
m = by_flavour(data_observed_poorly_defined)
m2 = by_flavour(data_observed_poorly_defined, "exposure_unobserved")
ex3_6 = scalars(chocolate=m[C], vanilla=m[V], u_chocolate=m2[C], u_spoiled=m2["chocolate (spoiled)"],
                u_vanilla=m2[V])

# %% [markdown]
# ## Interference: a partner's flavour changes my happiness

# %%
pairs = pd.DataFrame({
    "y_chocolate_chocolate": y_chocolate, "y_vanilla_vanilla": y_vanilla,
    "y_chocolate_vanilla": y_chocolate + 2, "y_vanilla_chocolate": [3, 5, 6, 7, 7, 8, 10, 8, 5, 7]})
exposure = [C, V, C, V, C, C, V, V, V, V]
partner = [V, C, V, V, C, C, C, V, C, C]
interf = pairs.assign(exposure=exposure, exposure_partner=partner)
interf["observed_outcome"] = [interf.loc[i, f"y_{e}_{p}"] for i, (e, p) in enumerate(zip(exposure, partner))]
m = by_flavour(interf)
m2 = interf.groupby(["exposure", "exposure_partner"])["observed_outcome"].mean()
print(m2)
ex3_7 = scalars(chocolate=m[C], vanilla=m[V], cc=m2[(C, C)], cv=m2[(C, V)], vc=m2[(V, C)], vv=m2[(V, V)])

# %% [markdown]
# ## No interference within partners: each pair shares one flavour

# %%
shared = [V, V, V, V, C, C, V, V, V, V]
partners_observed = pairs.assign(exposure=shared)
partners_observed["observed_outcome"] = np.where(partners_observed["exposure"] == C,
                                                 partners_observed["y_chocolate_chocolate"],
                                                 partners_observed["y_vanilla_vanilla"])
m = by_flavour(partners_observed)
ex3_8 = scalars(chocolate=m[C], vanilla=m[V])
