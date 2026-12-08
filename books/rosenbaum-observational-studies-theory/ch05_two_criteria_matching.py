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
# # Chapter 5 — Two distances: pairing and balancing (Section 5.4)
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025), the distance matrices of two-criteria matching (the examples of
# `startcost`, `addMahal`, `addNearExact`, `addcaliper`, `addinteger`,
# `addquantile` and `makematch` in the author's R package iTOS 1.0.3), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do), the same formulas in Mata.
#
# | R | StatsPAI | Stata (Mata) |
# |---|---|---|
# | `addMahal(dist, z, x)` | `rank_mahalanobis(x, treated)` | ranks, `variance`, `pinv` |
# | `addNearExact(dist, z, x, penalty)` | `{"type": "near_exact", "on": x, "penalty": p}` | `(xt :!= xc') * p` |
# | `addcaliper(dist, z, p, caliper, penalty, twostep)` | `{"type": "caliper", "on": p, "width": w, "penalty": p, "two_step": b}` | outer differences |
# | `addinteger(dist, z, x, penalty)` | `{"type": "integer", ...}` | `abs(xt :- xc') * p` |
# | `addquantile(dist, z, x, pct, penalty)` | `{"type": "quantile", "probs": pct, ...}` | R's type-7 quantiles |
# | `makematch(dt, left, right)` | `sp.two_criteria_match(dt, "z", pair=[...], balance=[...])` | — |
#
# **StatsPAI's distance terms are not exported.** `sp.two_criteria_match`
# takes the terms as dicts and builds the matrices inside; it does not
# return them. To show the matrices of the help pages, this script calls
# the functions that build them, `statspai.matching.two_criteria.
# rank_mahalanobis` and the private `_term_cost` (listed as a gap in the
# StatsPAI problems file).
#
# **Rebuilding `bingeM`.** The B–N half of the published matched sample
# (`matchNever` on the help page of `makematch`) is rebuilt with the same
# distances; the match is not compared with Stata (no command), and the
# controls it picks are set against the published ones. The B–P half needs
# `controlcosts` and a 3-group assembly and is not rebuilt.
#
# Original code: [`addMahal.Rd`](original/iTOS/man/addMahal.Rd),
# [`addNearExact.Rd`](original/iTOS/man/addNearExact.Rd),
# [`addcaliper.Rd`](original/iTOS/man/addcaliper.Rd),
# [`addinteger.Rd`](original/iTOS/man/addinteger.Rd),
# [`addquantile.Rd`](original/iTOS/man/addquantile.Rd),
# [`makematch.Rd`](original/iTOS/man/makematch.Rd).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from statspai.matching.two_criteria import _term_cost, rank_mahalanobis

import itos_data
from itfit import scalars

binge = itos_data.read("binge")


def cells(mat, prefix):
    """A treated-by-control matrix as named numbers prefix<i>_<j>."""
    mat = np.asarray(mat, dtype=float)
    return {f"{prefix}{i + 1}_{j + 1}": mat[i, j] for i in range(mat.shape[0]) for j in range(mat.shape[1])}


def show(mat, d, tr):
    return pd.DataFrame(mat, index=d["SEQN"][tr].to_numpy(), columns=d["SEQN"][~tr].to_numpy())


# two treated (B) and three controls, in the data's order
d = binge[binge["SEQN"].isin([109315, 109365, 109266, 109273, 109290])].reset_index(drop=True)
tr = (d["AlcGroup"] == "B").to_numpy()
d[["SEQN", "AlcGroup", "age", "female", "education"]]

# %% [markdown]
# ## Rank-based Mahalanobis distance on age and female

# %%
mah = rank_mahalanobis(d[["age", "female"]].to_numpy(float), tr)
ex5_4_mahal = scalars(**cells(mah, "d"))
show(mah, d, tr)

# %% [markdown]
# ## Near-exact matching penalties

# %%
d["age40"], d["age60"] = (d["age"] < 40).astype(int), (d["age"] < 60).astype(int)
ne1 = _term_cost({"type": "near_exact", "on": "female", "penalty": 1000}, d, tr)
ne2 = _term_cost({"type": "near_exact", "on": "age40", "penalty": 10}, d, tr)
ne3 = _term_cost({"type": "near_exact", "on": "age60", "penalty": 5}, d, tr)
ex5_4_nearexact = scalars(**cells(ne1, "f"), **cells(ne2, "a40_"), **cells(ne1 + ne2 + ne3, "all"))
show(ne1 + ne2 + ne3, d, tr)

# %% [markdown]
# ## Calipers on age: ten years with and without the second step, and an
# asymmetric caliper (−2, 10)

# %%
cal = {
    "c1_": _term_cost({"type": "caliper", "on": "age", "width": 10, "penalty": 1000, "two_step": False}, d, tr),
    "c2_": _term_cost({"type": "caliper", "on": "age", "width": 10, "penalty": 1000}, d, tr),
    "c3_": _term_cost({"type": "caliper", "on": "age", "width": (-10, 10), "penalty": 1000}, d, tr),
    "c4_": _term_cost({"type": "caliper", "on": "age", "width": (-2, 10), "penalty": 1000}, d, tr),
}
ex5_4_caliper = scalars(**{k2: v for k, m in cal.items() for k2, v in cells(m, k).items()})
show(cal["c4_"], d, tr)

# %% [markdown]
# ## An integer penalty on education (one more control, 109332)

# %%
d6 = binge[binge["SEQN"].isin([109315, 109365, 109266, 109273, 109290, 109332])].reset_index(drop=True)
tr6 = (d6["AlcGroup"] == "B").to_numpy()
ig = _term_cost({"type": "integer", "on": "education", "penalty": 3}, d6, tr6)
ex5_4_integer = scalars(**cells(ig, "e"))
show(ig, d6, tr6)

# %% [markdown]
# ## A penalty on the quartiles of age, B against P (first 5 treated, 7 controls)

# %%
dq = binge[binge["AlcGroup"] != "N"].reset_index(drop=True)
trq = (dq["AlcGroup"] == "B").to_numpy()
print(np.quantile(dq["age"], [.25, .5, .75]))
qc = _term_cost({"type": "quantile", "on": "age", "probs": (.25, .5, .75), "penalty": 5}, dq, trq)[:5, :7]
ex5_4_quantile = scalars(**cells(qc, "q"))
pd.DataFrame(qc, index=dq["SEQN"][trq][:5].to_numpy(), columns=dq["SEQN"][~trq][:7].to_numpy())

# %% [markdown]
# ## Rebuilding the B–N half of `bingeM` (`matchNever`)

# %%
dt = binge[binge["AlcGroup"].isin(["B", "N"])].copy()
dt["z"] = (dt["AlcGroup"] == "B").astype(int)
dt = dt.sort_values(["z", "SEQN"], ascending=[False, True]).reset_index(drop=True)
ps = sp.logit("z ~ age + female + education + smokenow + smokeQuit + bpRX + bmi + vigor + waisthip", data=dt)
dt["p"] = np.asarray(ps.predict(dt), dtype=float)
dt["ageCi"] = dt["ageC"].cat.codes + 1
left = [{"type": "integer", "on": "ageCi", "penalty": 100},
        {"type": "near_exact", "on": "female", "penalty": 10000},
        {"type": "near_exact", "on": "bpRX", "penalty": 10000},
        {"type": "near_exact", "on": "vigor", "penalty": 10},
        {"type": "integer", "on": "smokenow", "penalty": 10},
        {"type": "mahalanobis", "on": ["age", "bpRX", "female", "education", "smokenow", "smokeQuit",
                                       "bmi", "vigor", "waisthip"]}]
right = [{"type": "mahalanobis", "on": ["female", "age", "p"]},
         {"type": "integer", "on": "education", "penalty": 10},
         {"type": "integer", "on": "smokenow", "penalty": 1000},
         {"type": "integer", "on": "smokeQuit", "penalty": 10},
         {"type": "caliper", "on": "p", "width": (-1, .03), "penalty": 10}]
mN = sp.two_criteria_match(dt, "z", pair=left, balance=right)
print("pair cost", round(mN.pair_cost, 4), " balance cost", round(mN.balance_cost, 4))
bingeM = itos_data.read("bingeM")
pubN = set(bingeM.loc[bingeM["AlcGroup"] == "N", "SEQN"])
ownN = set(mN.matched.loc[mN.matched["z"] == 0, "SEQN"])
print(len(ownN & pubN), "of", len(pubN), "never-binge controls are the published ones")
covs = ["age", "female", "education", "bmi", "waisthip", "vigor", "smokenow", "bpRX", "smokeQuit"]
pd.DataFrame({"B": bingeM[bingeM.AlcGroup == "B"][covs].mean(),
              "N (bingeM)": bingeM[bingeM.AlcGroup == "N"][covs].mean(),
              "N (StatsPAI)": mN.matched[mN.matched.z == 0][covs].mean()})

# %% [markdown]
# **Why the controls differ.** `makematch` hands the costs to
# `rcbalance::callrelax`, which passes them to the solver with
# `as.integer()`: R minimizes the costs *truncated to integers*, StatsPAI the
# exact ones. Evaluated on the exact costs (pair cost plus the cheapest
# assignment of the chosen controls under the balance distance), StatsPAI's
# match is cheaper than the published one; with truncated costs, given to
# `sp.two_criteria_match` as matrices, both reach the same minimum, which
# is not unique.

# %%
from scipy.optimize import linear_sum_assignment

trN = dt["z"].to_numpy() == 1
L = sum(_term_cost(t, dt, trN) for t in left)
R = sum(_term_cost(t, dt, trN) for t in right)
ti = {s: i for i, s in enumerate(dt["SEQN"][trN])}
ci = {s: j for j, s in enumerate(dt["SEQN"][~trN])}


def objective(pairs, Lm, Rm):
    cols = [ci[c] for _, c in pairs]
    r, c = linear_sum_assignment(Rm[:, cols])
    return sum(Lm[ti[t], ci[c]] for t, c in pairs) + Rm[:, cols][r, c].sum()


def pairs_of(m, grp, treat, ctrl):
    return [(g.loc[g[grp] == treat, "SEQN"].iloc[0], g.loc[g[grp] == ctrl, "SEQN"].iloc[0])
            for _, g in m.groupby("mset")]


pub = pairs_of(bingeM[bingeM["AlcGroup"].isin(["B", "N"])], "AlcGroup", "B", "N")
own = pairs_of(mN.matched, "z", 1, 0)
mT = sp.two_criteria_match(dt, "z", pair=np.trunc(L), balance=np.trunc(R))
pd.DataFrame({"exact costs": [objective(pub, L, R), objective(own, L, R)],
              "costs truncated to integers": [objective(pub, np.trunc(L), np.trunc(R)),
                                              mT.pair_cost + mT.balance_cost]},
             index=["published bingeM (R)", "StatsPAI"])
