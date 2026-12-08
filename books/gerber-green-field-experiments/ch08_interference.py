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
# # Chapter 8 — Interference between experimental units
#
# Gerber and Green, *Field Experiments* (2012), Chapter 8: the spatial
# spillover simulation behind Figures 8.2–8.4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# Thirty experimental units are scattered on a plane, ten of them treated;
# a unit is exposed to spillovers when a treated unit lies within 0.5 of it.
# Each unit is in one of four conditions: 00 (untreated, unexposed),
# 01 (treated, unexposed), 10 (untreated, exposed), 11 (treated, exposed).
# Because units differ in their probability of each condition, the
# comparisons weight each unit by the inverse of the probability of its
# condition, estimated from 10,000 re-randomizations. A hundred
# non-experimental units can only be exposed.
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `mean(Y[cond==01]) - mean(Y[cond==0])` | `sp.regress("Y ~ C(cond)", d)` (each coefficient is a difference in means) | `regress Y i.cond` |
# | `weighted.mean(..., weights=weight)` differences | `sp.regress("Y ~ C(cond)", d, weights="weight")` | `regress Y i.cond [aw=weight]` |
# | `pmat`: exposure probabilities over 10,000 randomizations | NumPy, as in the R code | read from the shared file |
# | (the same probabilities computed exactly) | `sp.network_exposure(..., mapping="as4", design="complete")` | hypergeometric probabilities with `comb()` |
#
# **Book's numbers.** The R code draws the coordinates and the assignment
# with `set.seed(1337)`; Python cannot reproduce R's draws, so this is the
# same design with NumPy's draws. The unit-level data (outcomes, conditions,
# weights) are written once and Stata reads them.
#
# **Not covered.** The randomization distributions of the estimators (lines
# 158–250 and 384–441 of the R code) are rerun in Python with 2,000 draws
# and printed, not compared (Monte Carlo summaries of NumPy draws); the maps
# are plots. The non-experimental units are not on the network, so their
# exposure probabilities come from the simulation only.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter8_Code_Figures_8_2_8_3_8_4.R`](original/GerberGreenBook_Chapter8_Code_Figures_8_2_8_3_8_4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ggfit import scalars, sim_path

# %% [markdown]
# ## The design

# %%
rng = np.random.default_rng(1337)
NS, ntreated, radius, radiusW, radiusB, numrands = 30, 10, 0.5, 0.25, 0.75, 10_000
coords = rng.standard_normal(2 * NS).reshape(2, NS).T
coordsNon = np.column_stack([rng.standard_normal(100), rng.standard_normal(100)])
dist = np.sqrt(((coords[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
distNon = np.sqrt(((coords[:, None, :] - coordsNon[None, :, :]) ** 2).sum(-1))     # 30 x 100

numnear = (dist < radius).sum(1) - 1
numnearB = (dist < radiusB).sum(1) - 1
numnearNon = (distNon < radius).sum(0)
numnearNonB = (distNon < radiusB).sum(0)

Y00 = 10 + numnearB * 10.0
t01, t10, t11 = -5, 5, -7
Y01, Y10, Y11 = Y00 + t01, Y00 + t10, Y00 + t11
Y00Non = 0 + numnearNonB * 1.0
Y10Non = Y00Non + t10

treat = rng.permutation(np.r_[np.zeros(NS - ntreated, int), np.ones(ntreated, int)])


def condition(z, r=radius):
    """10 * exposed + treated, as in the R code."""
    near = (dist < r).astype(int)
    numtreat = near.T @ z - z
    return 10 * (numtreat > 0) + z


cond = condition(treat)
condNon = 10 * (((distNon < radius).astype(int).T @ treat) > 0)
Y = np.select([cond == 1, cond == 11, cond == 10], [Y01, Y11, Y10], Y00)
YNon = np.where(condNon == 10, Y10Non, Y00Non)
print(pd.crosstab(numnear > 0, cond, rownames=["exposure-eligible"], colnames=["condition"]))

# %% [markdown]
# ## Exposure probabilities from 10,000 randomizations

# %%
codes = {0: 0, 1: 1, 10: 2, 11: 3}
pmat = np.zeros((NS, 4))
pNon = np.zeros(100)
for _ in range(numrands):
    z = rng.permutation(treat)
    c = condition(z)
    for k, j in codes.items():
        pmat[:, j] += c == k
    pNon += ((distNon < radius).astype(int).T @ z) > 0
pmat /= numrands
pNon /= numrands
weight = 1 / pmat[np.arange(NS), [codes[c] for c in cond]]
with np.errstate(divide="ignore"):        # a probability of 0 belongs to a condition the unit is never in
    wNon = np.where(condNon == 10, 1 / pNon, 1 / (1 - pNon))

units = pd.DataFrame({"Y": Y, "cond": cond, "numnear": numnear, "weight": weight,
                      "Y00": Y00, "Y01": Y01, "Y10": Y10, "Y11": Y11})
nonexp = pd.DataFrame({"Y": YNon, "exposed": condNon // 10, "numnear": numnearNon, "weight": wNon,
                       "Y00": Y00Non, "Y10": Y10Non, "p": pNon})
units.to_csv(sim_path("ch08_units.csv"), index=False, float_format="%.17g")
nonexp.to_csv(sim_path("ch08_nonexp.csv"), index=False, float_format="%.17g")

# %% [markdown]
# ## The true effects among the exposure-eligible units
#
# ```r
# mean(Y01[numnear>0]-Y00[numnear>0]); mean(Y10[numnear>0]-Y00[numnear>0]); ...
# ```

# %%
el = numnear > 0
ex8_2_true = scalars(t01=(Y01 - Y00)[el].mean(), t10=(Y10 - Y00)[el].mean(), t11=(Y11 - Y00)[el].mean(),
                     t10_non=(Y10Non - Y00Non)[numnearNon > 0].mean())
print(ex8_2_true)

# %% [markdown]
# ## The naive differences in means
#
# ```r
# mean(Y[cond==01]) - mean(Y[cond==0]); mean(Y[cond==10]) - mean(Y[cond==0]); ...
# ```
#
# Units near others have higher untreated outcomes and are more likely to be
# exposed, so the naive comparisons are biased.

# %%
ex8_3_naive = sp.regress("Y ~ C(cond)", units)
print(ex8_3_naive.params)

# %% [markdown]
# ## Inverse-probability-weighted differences in means
#
# Among the units that could be exposed (`numnear > 0`), and among the
# isolated units (who can only be in 00 or 01).

# %%
ex8_3_ipw = sp.regress("Y ~ C(cond)", units[units.numnear > 0], weights="weight", weights_as="analytic")
ex8_3_ipw_isolated = sp.regress("Y ~ C(cond)", units[units.numnear == 0], weights="weight",
                                weights_as="analytic")
ex8_3_nonexp = sp.regress("Y ~ exposed", nonexp[nonexp.numnear > 0], weights="weight", weights_as="analytic")
print(ex8_3_ipw.params, ex8_3_ipw_isolated.params, ex8_3_nonexp.params, sep="\n")

# %% [markdown]
# ## The same comparison with exact exposure probabilities
#
# The R code estimates each unit's probability of each condition from
# 10,000 re-randomizations. Under complete randomization (10 of 30 treated)
# they have a closed form: a unit with d neighbours within 0.5 has no
# treated neighbour with the hypergeometric probability
# C(29 − d, 10 − z) / C(29, 10 − z). `sp.network_exposure` with
# `mapping="as4"` (own treatment by any treated neighbour) and
# `design="complete"` uses these exact probabilities and returns the Hájek
# (weighted-mean) contrasts among the 17 units that can be exposed. Its
# labels put the unit's own treatment first: `c10` is the book's condition
# 01 (treated, not exposed) and `c01` the book's 10. Its standard errors
# (a dependency-graph HAC variance) have no Stata counterpart; the
# estimates are compared.

# %%
ne = sp.network_exposure(Y, treat, (dist < radius).astype(int), mapping="as4", design="complete",
                         estimator="hajek")
print(ne.estimates[["exposure", "mean_Y(d)", "n_at_level", "min_prob"]])
print(ne.contrasts[["contrast", "estimate"]])
est = ne.estimates.set_index("exposure")["mean_Y(d)"]
con = ne.contrasts.set_index("contrast")["estimate"]
ex8_3_exact = scalars(mean00=est["c00"], mean01=est["c10"], mean10=est["c01"], mean11=est["c11"],
                      t01=con["direct (c10 - c00)"], t10=con["spillover (c01 - c00)"],
                      t11=con["composite (c11 - c00)"])
print(ex8_3_exact)

# %% [markdown]
# ## The randomization distributions (Python only, 2,000 draws)
#
# How far each estimator lies from the true effects (−5, 5, −7) over
# re-randomizations of this small design. Units that can never be in a
# condition (probability 0) drop out of its comparison, so in a design this
# small the weighted estimators are not centred on the true effects either;
# ignoring spillovers (treated against untreated) mixes all four
# conditions.

# %%
draws = []
for _ in range(2000):
    z = rng.permutation(treat)
    c = condition(z)
    yri = np.select([c == 1, c == 11, c == 10], [Y01, Y11, Y10], Y00)
    w = 1 / pmat[np.arange(NS), [codes[k] for k in c]]
    m = {}
    for k in (0, 1, 10, 11):
        s = el & (c == k)
        m[k] = np.average(yri[s], weights=w[s]) if s.any() else np.nan
    draws.append([m[1] - m[0], m[10] - m[0], m[11] - m[0], yri[z == 1].mean() - yri[z == 0].mean()])
draws = pd.DataFrame(draws, columns=["01-00", "10-00", "11-00", "treated-untreated"])
print(draws.describe().loc[["mean", "std"]].round(3))
