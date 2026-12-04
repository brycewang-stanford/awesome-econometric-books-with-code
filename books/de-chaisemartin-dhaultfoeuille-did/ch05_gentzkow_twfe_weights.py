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
# # Gentzkow, Shapiro and Sinkinson (2011): TWFE regressions with a non-binary treatment
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), Chapter 5
# part of the authors' solution file `Solutions/Gentzkow et al 2011/solution.do`
# (SSC package `cc_xd_didtextbook`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# 1,195 US counties, 16 presidential elections (1868–1928): does turnout
# (`prestout`) rise with the number of daily newspapers (`numdailies`)? The
# treatment takes many values and changes several times, so the TWFE, the
# TWFE with state-specific year effects and the first-difference regressions
# are each decomposed into weighted sums of county-year effects
# (`twowayfeweights`), many of them negative.
#
# Original code for this chapter:
# [`gentzkow et al 2011/solution.do`](original/cc_xd_didtextbook/Solutions/gentzkow%20et%20al%202011/solution.do)
# and [`did_book/chapters/ch05.qmd`](original/did_book/chapters/ch05.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import coef, twfw

gk = read("gentzkow")
print(gk.shape, gk["cnty90"].nunique(), gk["styr"].nunique())

# %% [markdown]
# ## 1. TWFE regression
#
# `areg` charges the 1,195 county effects to the clustered variance (unlike
# `reghdfe`); `absorb_dof="areg"` does the same.
#
# ```stata
# areg prestout i.year numdailies, absorb(cnty90) cluster(cnty90)
# twowayfeweights prestout cnty90 year numdailies, type(feTR)
# ```

# %%
twfe = sp.hdfe_ols("prestout ~ numdailies | cnty90 + year", data=gk, cluster="cnty90",
                   absorb_dof="areg", drop_singletons=False)
ex5_1_twfe = coef(twfe, ["numdailies"])
w1 = sp.twowayfeweights(gk, "prestout", "cnty90", "year", "numdailies", type="feTR")
ex5_1_weights = twfw(w1)
print(twfe.params["numdailies"], twfe.std_errors["numdailies"])
print(ex5_1_weights.params)

# %% [markdown]
# ## 2. TWFE with state-specific year effects
#
# `styr` indexes the 683 state × year cells.
#
# ```stata
# qui tab styr, gen(styr)
# qui areg prestout i.year i.styr numdailies, absorb(cnty90) cluster(cnty90)
# twowayfeweights prestout cnty90 year numdailies, type(feTR) controls(styr1-styr683)
# ```

# %%
styr = pd.get_dummies(gk["styr"], prefix="styr", dtype=float)
styr.columns = [f"styr{k}" for k in range(1, styr.shape[1] + 1)]
gk_s = pd.concat([gk, styr], axis=1)
twfe_tr = sp.hdfe_ols("prestout ~ numdailies | cnty90 + styr", data=gk, cluster="cnty90",
                      absorb_dof="areg", drop_singletons=False)
ex5_2_twfe_trends = coef(twfe_tr, ["numdailies"])
w2 = sp.twowayfeweights(gk_s, "prestout", "cnty90", "year", "numdailies", type="feTR",
                        covariates=list(styr.columns))
ex5_2_weights = twfw(w2)
print(twfe_tr.params["numdailies"], twfe_tr.std_errors["numdailies"])
print(ex5_2_weights.params)

# %% [markdown]
# ## 3. First-difference regression with state-specific year effects
#
# ```stata
# areg changeprestout changedailies, absorb(styr) cluster(cnty90)
# twowayfeweights changeprestout cnty90 year changedailies numdailies, type(fdTR) controls(styr1-styr683)
# twowayfeweights ..., type(fdTR) controls(styr1-styr683) test_random_weights(year)
# ```

# %%
fd = sp.hdfe_ols("changeprestout ~ changedailies | styr", data=gk, cluster="cnty90",
                 absorb_dof="areg", drop_singletons=False)
ex5_3_fd = coef(fd, ["changedailies"])
w3 = sp.twowayfeweights(gk_s, "changeprestout", "cnty90", "year", "changedailies", type="fdTR",
                        treat_level="numdailies", covariates=list(styr.columns))
ex5_3_weights = twfw(w3)
w3y = sp.twowayfeweights(gk_s, "changeprestout", "cnty90", "year", "changedailies", type="fdTR",
                         treat_level="numdailies", covariates=list(styr.columns),
                         test_random_weights=["year"])
ex5_3_weights_year = twfw(w3y)
print(fd.params["changedailies"], fd.std_errors["changedailies"])
print(ex5_3_weights_year.params)

# %% [markdown]
# ## The three coefficients and their negative weights

# %%
tab = pd.DataFrame({
    "coefficient": [ex5_1_twfe.params.iloc[0], ex5_2_twfe_trends.params.iloc[0], ex5_3_fd.params.iloc[0]],
    "negative weights": [w.model_info["n_negative"] for w in (w1, w2, w3)],
    "sum of negative weights": [w.model_info["sum_negative"] for w in (w1, w2, w3)],
}, index=["TWFE", "TWFE + state x year", "FD + state x year"])
print(tab.round(4))
fig, ax = plt.subplots(figsize=(6, 3))
tab["sum of negative weights"].plot.barh(ax=ax)
ax.set_xlabel("Sum of the negative weights")
plt.show()
