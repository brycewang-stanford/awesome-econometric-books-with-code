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
# # Chapter 4 — An elementary match (Section 4.3, Table 4.3)
#
# Rosenbaum, *An Introduction to the Theory of Observational Studies*
# (2025), Section 4.3: binge drinkers (B) matched to never binge drinkers
# (N) in NHANES 2017–2020 (the example `matchPropensity` of the help page
# of `binge` in the author's R package iTOS 1.0.3), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `table(AlcGroup, ageC)` | `pd.crosstab` | `count if` |
# | `glm(z ~ ..., family=binomial)` | `sp.logit("z ~ ...", data=)` | `logit z ...` |
# | `addcaliper(left, z, p, penalty=10)`; `addinteger(right, z, pcat)`; `makematch(dt, left, right)` | `sp.two_criteria_match(dt, "z", pair=[{"type": "caliper", "on": "p", "penalty": 10}], balance=[{"type": "integer", "on": "pcat", "penalty": 1000}])` | — |
# | `t.test(x ~ z)` | `sp.ttest(m, y=x, by="z", paired=False, unequal=True)` | `ttest x, by(z) unequal` |
#
# **The match.** The pair distance is a caliper on the propensity score p
# (0.2 standard deviations, penalty 10, doubled beyond twice the caliper);
# the balance distance asks for fine balance on p cut at .05, .1, .15 and
# .2. Both R (`makematch`, min-cost flow by rlemon) and StatsPAI reach the
# minimum total cost, 0, but the minimum is not unique and the two pick
# different controls. Table 4.3 is therefore computed on StatsPAI's
# matched sample, which this script writes to the data cache
# (`derived/match43.csv`) for Stata to read; the p-values of R's own match
# are in the notes. The match itself is not compared (no Stata command).
#
# Original code: [`binge.Rd`](original/iTOS/man/binge.Rd) (examples;
# `matchPropensity` and the Table 4.3 block).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import itos_data
from itfit import Fit, scalars

binge = itos_data.read("binge")
binge["AlcGroup"].value_counts().sort_index()

# %% [markdown]
# ## Counts: group by age and by current smoking

# %%
cnt = {f"n_{g}": n for g, n in binge["AlcGroup"].value_counts().sort_index().items()}
for var, tag in [("ageC", "age"), ("smokenowf", "smoke")]:
    tb = pd.crosstab(binge["AlcGroup"], binge[var])
    print(tb, "\n")
    for g in tb.index:
        for j, c in enumerate(tb.columns, 1):
            cnt[f"{tag}{j}_{g}"] = tb.loc[g, c]
ex4_3_counts = scalars(**cnt)

# %% [markdown]
# ## The propensity score, B against N

# %%
dt = binge[binge["AlcGroup"].isin(["B", "N"])].copy()
dt["z"] = (dt["AlcGroup"] == "B").astype(int)
# R's order: treated first, then by SEQN
dt = dt.sort_values(["z", "SEQN"], ascending=[False, True]).reset_index(drop=True)
ex4_3_ps = sp.logit("z ~ age + female + education + smokenow + smokeQuit + bpRX + bmi + vigor + waisthip",
                    data=dt)
dt["p"] = np.asarray(ex4_3_ps.predict(dt), dtype=float)  # fitted probabilities
dt["pcat"] = (dt["p"] > .05).astype(int) + (dt["p"] > .1) + (dt["p"] > .15) + (dt["p"] > .2)
ex4_3_ps.params

# %% [markdown]
# ## The match: a caliper on p for pairing, fine balance on p's categories

# %%
m = sp.two_criteria_match(dt, "z", pair=[{"type": "caliper", "on": "p", "penalty": 10}],
                          balance=[{"type": "integer", "on": "pcat", "penalty": 1000}])
print("pair cost", m.pair_cost, " balance cost", m.balance_cost, " total", m.total_cost)
mt = m.matched
print(pd.crosstab(mt["z"], mt["pcat"]))

out = itos_data.CACHE / "derived"
out.mkdir(parents=True, exist_ok=True)
mt[["SEQN", "z", "mset", "age", "female", "education", "bmi", "waisthip", "vigor", "smokenow",
    "smokeQuit", "bpRX", "p"]].to_csv(out / "match43.csv", index=False, float_format="%.17g")

# %% [markdown]
# ## Table 4.3: two-sample t-tests in the matched sample

# %%
tvars = ["age", "female", "education", "bmi", "waisthip", "vigor", "smokenow", "smokeQuit", "bpRX", "p"]
ex4_3_tab = scalars(**{v: sp.ttest(mt, y=v, by="z", paired=False, unequal=True).pvalue for v in tvars})
pd.DataFrame({"mean B": mt[mt.z == 1][tvars].mean(), "mean N": mt[mt.z == 0][tvars].mean(),
              "p (Welch)": ex4_3_tab.params})

# %%
PARITY_NOTES = {
    "ex4_3_ps": "R glm coefficients: (Intercept) 0.17342421, age -0.02485186, female -0.87982974; identical.",
    "ex4_3_tab": "On StatsPAI's match (the optimum, total cost 0, is not unique). On R's match: "
                 "age 0.7509, female 0.3402, education 0.3683, bmi 0.6336, waisthip 0.9524, "
                 "vigor 0.7679, smokenow 0.8791, smokeQuit 0.4518, bpRX 0.7352, p 0.9711.",
}
