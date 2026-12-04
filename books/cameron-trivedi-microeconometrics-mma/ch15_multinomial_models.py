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
# # Chapter 15 — Multinomial Models
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Sections 15.2 and 15.6 (`mma15p1mnl.do`, `mma15p2gev.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch15.do`](stata/ch15.do). The LIMDEP programs
# `mma15p3mnl.lim` and `mma15p4gev.lim` are not repeated.
#
# Fishing mode choice (Herriges and Kling): 1 beach, 2 pier, 3 private boat,
# 4 charter boat, with each alternative's price and catch rate and the
# angler's income.
#
# Original code for this chapter: [`mma15p1mnl.do`](original/mma15p1mnl.do),
# [`mma15p2gev.do`](original/mma15p2gev.do),
# [`mma15p3mnl.lim`](original/mma15p3mnl.lim) and
# [`mma15p4gev.lim`](original/mma15p4gev.lim)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, mg, scalars

FISH = ("mode price crate dbeach dpier dprivate dcharter pbeach ppier pprivate pcharter "
        "qbeach qpier qprivate qcharter income").split()
fish = read("Nldata.asc", names=FISH)
fish["ydiv1000"] = fish.income / 1000
print(fish.groupby("mode")[["pbeach", "ppier", "pprivate", "pcharter", "ydiv1000"]].mean().round(2))

# %% [markdown]
# ## 15.2.1 Table 15.2 — multinomial logit on income
#
# Stata: `mlogit mode ydiv1000, baseoutcome(1)`; in `sp.mlogit`, `base` is
# the index of the base category in sorted order (0 = beach).

# %%
mnl = sp.mlogit("mode ~ ydiv1000", data=fish, base=0)
print(mnl.summary())


def by_equation(fit, eqs, var):
    """Stata's order: per equation the slope, then the constant."""
    idx = [t for e in eqs for t in (f"[{e}]{var}", f"[{e}]_cons")]
    return Fit(fit.params[idx], fit.std_errors[idx], int(fit.nobs))


ex15_2_mlogit = by_equation(mnl, ["2.0", "3.0", "4.0"], "ydiv1000")
ex15_2_mlogit_ll = mnl.model_info["ll"] if "ll" in mnl.model_info else mnl.diagnostics["Log-Likelihood"]
P = mnl.predict(fish)
sec15_2_mlogit_pbar = scalars(**{f"p{j}": P.iloc[:, j - 1].mean() for j in range(1, 5)})

# marginal effects of income at the mean of income, one per outcome
sec15_2_mlogit_mem = mg(sp.margins(mnl, fish, variables=["ydiv1000"], method="mem"))
# average marginal effects by a finite difference of 0.0001
P1 = mnl.predict(fish.assign(ydiv1000=fish.ydiv1000 + 0.0001))
sec15_2_mlogit_ame_fd = scalars(**{f"o{j}": (10000 * (P1.iloc[:, j - 1] - P.iloc[:, j - 1])).mean()
                                   for j in range(1, 5)})
print(pd.DataFrame({"mean probability": sec15_2_mlogit_pbar.params.values,
                    "ME at mean": sec15_2_mlogit_mem.params.values,
                    "AME (finite difference)": sec15_2_mlogit_ame_fd.params.values},
                   index=["beach", "pier", "private", "charter"]).round(4))

# beach versus pier only. Stata's mlogit accepts two outcomes (a binary
# logit); sp.mlogit requires at least three, so this is sp.logit of pier.
bp = fish[fish["mode"].isin([1, 2])].assign(pier=lambda z: (z["mode"] == 2).astype(float))
ex15_2_mlogit_beach_pier = sp.logit("pier ~ ydiv1000", data=bp)

# %% [markdown]
# ## 15.2.2 — conditional logit on price and catch rate
#
# The data are reshaped to one row per angler and alternative. Stata:
# `clogit d p q, group(id)`.

# %%
long = pd.DataFrame({
    "id": np.repeat(np.arange(1, len(fish) + 1), 4),
    "alterntv": np.tile([1, 2, 3, 4], len(fish)),
    "d": fish[["dbeach", "dpier", "dprivate", "dcharter"]].to_numpy().ravel(),
    "p": fish[["pbeach", "ppier", "pprivate", "pcharter"]].to_numpy().ravel(),
    "q": fish[["qbeach", "qpier", "qprivate", "qcharter"]].to_numpy().ravel(),
    "ydiv1000": np.repeat(fish.ydiv1000.to_numpy(), 4)})

ex15_2_clogit_q = sp.clogit("d ~ q", data=long, group="id")
ex15_2_clogit_p = sp.clogit("d ~ p", data=long, group="id")
ex15_2_clogit_pq = sp.clogit("d ~ p + q", data=long, group="id")
ex15_2_clogit_pq_ll = ex15_2_clogit_pq.model_info.get("ll", ex15_2_clogit_pq.diagnostics.get("Log-Likelihood"))
print(ex15_2_clogit_pq.summary())


def clogit_prob(fit, data, cols):
    """Conditional logit probabilities within each choice set (Stata's predict, pc1)."""
    v = np.exp(data[cols].to_numpy() @ fit.params[cols].to_numpy())
    return v / pd.Series(v).groupby(data["id"].to_numpy()).transform("sum").to_numpy()


p0 = clogit_prob(ex15_2_clogit_pq, long, ["p", "q"])
me = pd.DataFrame({"p0": p0})
for k in range(1, 5):
    shift = (long.alterntv == k).to_numpy()
    me[f"mep{k}"] = 100 * (clogit_prob(ex15_2_clogit_pq, long.assign(p=long.p + shift), ["p", "q"]) - p0)
    me[f"meq{k}"] = 1000 * (clogit_prob(ex15_2_clogit_pq, long.assign(q=long.q + 0.001 * shift), ["p", "q"]) - p0)
me["alterntv"] = long.alterntv.to_numpy()
cols = ["p0"] + [f"mep{k}" for k in range(1, 5)] + [f"meq{k}" for k in range(1, 5)]
tab = me.groupby("alterntv")[cols].mean()
for j in range(1, 5):
    globals()[f"sec15_2_clogit_me_alt{j}"] = scalars(**tab.loc[j].to_dict())
print("effect of a price rise of 1 (x 100) and catch rate rise (x 1000), by alternative:")
print(tab.round(4))

# %% [markdown]
# ## 15.2.3 — conditional logit with alternative dummies and income
#
# Alternative dummies interacted with income reproduce the multinomial logit
# exactly; the mixed model has both alternative-specific (price, catch rate)
# and case-specific (income) regressors.

# %%
for j in (2, 3, 4):
    long[f"dum{j}"] = (long.alterntv == j).astype(float)
    long[f"d{j}y"] = long[f"dum{j}"] * long.ydiv1000
ex15_2_clogit_income = sp.clogit("d ~ dum2 + dum3 + dum4 + d2y + d3y + d4y", data=long, group="id")
ex15_2_clogit_dummies_pq = sp.clogit("d ~ dum2 + dum3 + dum4 + p + q", data=long, group="id")
ex15_2_clogit_mixed = sp.clogit("d ~ p + q + dum2 + dum3 + dum4 + d2y + d3y + d4y", data=long, group="id")
ex15_2_clogit_mixed_ll = ex15_2_clogit_mixed.model_info.get("ll", ex15_2_clogit_mixed.diagnostics.get("Log-Likelihood"))
print(ex15_2_clogit_mixed.summary())

# %% [markdown]
# ## 15.6.3 — nested logit: shore (beach, pier) and boat (private, charter)
#
# The book's nested logit does not converge: its own log
# (`mma15p2gev.txt`, Stata 8) ends in repeated "BFGS stepping has
# contracted", and Stata 18's `nlogit` stops at log L = −1211.44 with "flat
# region encountered". Only the restricted model with both dissimilarity
# parameters equal to 1, a conditional logit, is compared; `sp.nlogit` is
# shown for the record.

# %%
long["dshore"] = long.alterntv.isin([1, 2]).astype(float)
long["dshorey"] = long.dshore * long.ydiv1000
ex15_6_clogit = sp.clogit("d ~ p + q + dshore + dshorey", data=long, group="id")
ex15_6_clogit_ll = ex15_6_clogit.model_info.get("ll", ex15_6_clogit.diagnostics.get("Log-Likelihood"))
try:
    nl = sp.nlogit(long, y="d", x=["p", "q", "dshore", "dshorey"], chid="id", alt="alterntv",
                   nests={"shore": [1, 2], "boat": [3, 4]}, constants=False)
    print(nl.params.round(4), "log L:", round(nl.model_info.get("ll", np.nan), 4))
except Exception as err:  # the model is not well identified
    print("sp.nlogit:", type(err).__name__, err)
