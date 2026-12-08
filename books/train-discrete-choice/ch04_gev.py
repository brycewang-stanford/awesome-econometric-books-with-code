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
# # Chapter 4 — GEV (Exercise 2: heating and cooling, nested logit)
#
# Kenneth Train, *Discrete Choice Methods with Simulation* (2nd ed., 2009),
# Chapter 4, through Train's Exercise 2 as written up in R by Train and
# Croissant (package mlogit), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (mlogit) | StatsPAI | Stata |
# |---|---|---|
# | `mlogit(..., nests = list(...), un.nest.el = TRUE)` | `sp.nlogit(..., nests=, constants=False, common_lambda=True)` | `nlogitgen`; `nlogit chosen ... \|\| type:, \|\| alt:, noconstant case(id)` with a constraint equating the τ's |
# | `un.nest.el = FALSE` | `common_lambda=False` | the same `nlogit` without the constraint |
# | `update(nl, nests = NULL)` (logit) | `sp.clogit` | `clogit` |
# | `lrtest` | `sp.lrtest` | `lrtest` / `2*(ll1-ll0)` |
#
# The data are `HC`: 250 newly built houses in California choosing among
# seven heating and cooling systems — gas central, electric central,
# electric room and heat pump, each with cooling (`gcc ecc erc hpc`), and
# gas central, electric central, electric room without cooling
# (`gc ec er`). `ich` and `och` are the installation and operating costs
# of the heating part, `icca` and `occa` those of central air (zero for
# the systems without cooling); `inc_room` and `inc_cooling` are income
# for room systems and for systems with cooling, `int_cooling` a constant
# for cooling. Both mlogit and Stata's `nlogit` fit the
# random-utility-consistent nested logit, and the estimates reproduce the
# book's: log-sum coefficient 0.59, log likelihood −178.12.
#
# `sp.nlogit` reports the number of houses (250) as its sample size; the
# Stata side writes `e(N_case)`.
#
# Original code for this chapter: [`e2.nlogit.R`](original/mlogit/inst/doc/e2.nlogit.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from dcm_data import read
from dcfit import scalars, to_long

hc = read("HC")
hc["id"] = np.arange(1, len(hc) + 1)
HC = to_long(hc, ["ich", "och"], case="id", choice="depvar")
cooling = HC["alt"].isin(["gcc", "ecc", "erc", "hpc"])
room = HC["alt"].isin(["erc", "er"])
HC.loc[~cooling, ["icca", "occa"]] = 0
HC["inc_room"] = np.where(room, HC["income"], 0.0)
HC["inc_cooling"] = np.where(cooling, HC["income"], 0.0)
HC["int_cooling"] = cooling.astype(float)
X = ["ich", "och", "icca", "occa", "inc_room", "inc_cooling", "int_cooling"]
NESTS = {"cooling": ["gcc", "ecc", "erc", "hpc"], "other": ["gc", "ec", "er"]}


def nlogit(nests, common=True):
    return sp.nlogit(HC, y="chosen", x=X, chid="id", alt="alt", nests=nests,
                     constants=False, common_lambda=common)


def ll(fit):
    return fit.model_info["log_likelihood"]


# %% [markdown]
# ## Exercise 2(a) — cooling and non-cooling nests, one log-sum coefficient
#
# The log-sum coefficient λ is 0.59: the correlation of the unobserved
# utility within a nest is about 1 − 0.59 = 0.41.

# %%
ex4_1 = nlogit(NESTS)
print(ex4_1.params, ex4_1.std_errors, sep="\n")

# %% [markdown]
# ## Exercise 2(b) — is λ = 1?
#
# The t statistic of λ = 1 is −2.48, and the likelihood-ratio test against
# the logit (λ = 1) rejects too.

# %%
ex4_1_t = (ex4_1.params["lambda"] - 1) / ex4_1.std_errors["lambda"]
ex4_2 = sp.clogit("chosen ~ " + " + ".join(X), data=HC, group="id")
ex4_2_lr = 2 * (ll(ex4_1) - ex4_2.model_info["log_likelihood"])
print(ex4_1_t, ex4_2_lr)

# %% [markdown]
# ## Exercise 2(c) — other nests: central systems and room systems
#
# λ is now 1.36, above 1, which is not consistent with random utility
# maximisation for all values of the regressors (`sp.nlogit` warns): more
# substitution across nests than within. It is not significantly
# different from 1 (t = 0.65), and the fit is worse than in (a).

# %%
NESTS2 = {"central": ["ec", "ecc", "gc", "gcc", "hpc"], "room": ["er", "erc"]}
ex4_3 = nlogit(NESTS2)
print(ex4_3.params, ex4_3.std_errors, sep="\n")
ex4_3_t = (ex4_3.params["lambda"] - 1) / ex4_3.std_errors["lambda"]
ex4_3_lr = 2 * (ll(ex4_3) - ex4_2.model_info["log_likelihood"])
ex4_4_ll = scalars(ll1=ll(ex4_1), ll2=ll(ex4_3))
print(ex4_3_t, ex4_3_lr, ex4_4_ll.params, sep="\n")

# %% [markdown]
# ## Exercise 2(d) — a separate λ in each nest
#
# λ is 0.60 for cooling and 0.45 for the others; the likelihood-ratio test
# does not reject the common λ (statistic 0.63).

# %%
ex4_5 = nlogit(NESTS, common=False)
print(ex4_5.params, ex4_5.std_errors, sep="\n")
ex4_5_lr = 2 * (ll(ex4_5) - ll(ex4_1))
print(ex4_5_lr)

# %% [markdown]
# ## Exercise 2(e) — three nests, the heat pump alone
#
# A nest with one alternative has no correlation to capture: its λ drops
# out of the likelihood. The log likelihood is −180.26, lower than the
# −178.12 of the two nests in (a).

# %%
NESTS3 = {"n1": ["gcc", "ecc", "erc"], "n2": ["hpc"], "n3": ["gc", "ec", "er"]}
ex4_6 = nlogit(NESTS3)
ex4_6_ll = ll(ex4_6)
print(ex4_6.params, ex4_6_ll, sep="\n")
