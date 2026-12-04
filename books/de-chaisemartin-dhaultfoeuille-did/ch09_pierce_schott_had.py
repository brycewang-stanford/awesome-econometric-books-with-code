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
# # Pierce and Schott (2016): a heterogeneous adoption design
#
# de Chaisemartin and D'Haultfœuille, *Causal Inference with
# Differences-in-Differences* (Princeton University Press, 2026), the
# authors' solution file `Solutions/Pierce and Schott 2016/solution.do`
# (SSC package `cc_xd_didtextbook`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# In 2001 the US granted China permanent normal trade relations, removing the
# threat of tariff hikes. Every one of the 103 manufacturing industries is
# exposed, with intensity `ntrgap` (the gap between the non-NTR and NTR tariff
# rates); no industry is untreated, but some have a gap close to zero. The
# chapter runs the first-difference regressions of log employment changes on
# the gap, decomposes them, tests that the gap is as good as random, and
# estimates the effect on the quasi-untreated industries' neighbours with the
# DID-RD estimator `did_had` (de Chaisemartin, D'Haultfœuille, Pasquier, Sow
# and Vazquez-Bare, 2025).
#
# The do-file carries no chapter number; this script is numbered 9 because
# heterogeneous adoption designs come after general designs (Chapter 8).
#
# Original code for this chapter:
# [`Pierce and Schott 2016/solution.do`](original/cc_xd_didtextbook/Solutions/Pierce%20and%20Schott%202016/solution.do)
# and [`did_book/chapters/ch07.qmd`](original/did_book/chapters/ch07.qmd)
# ([sources and licence](original/README.md)). `did_book` follows an earlier
# chapter order, in which this design is Chapter 7.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dd_data import read
from ddfit import Fit, scalars, twfw

ps = read("pierce_schott")
print(ps.shape, ps["ntrgap"].describe().round(3).to_dict())

# %% [markdown]
# ## 1. First-difference regressions
#
# One industry per cluster, so `vce(hc2 indusid, dfadjust)` is HC2 with the
# Bell–McCaffrey degrees of freedom; `sp.regress(..., robust="hc2",
# dfadjust=True)` gives the same standard error and degrees of freedom.
#
# ```stata
# reg delta2001 ntrgap, vce(hc2 indusid, dfadjust)   // also 2002, 2004, 2005
# ```

# %%
fd = {}
for y in (2001, 2002, 2004, 2005):
    m = sp.regress(f"delta{y} ~ ntrgap", data=ps, robust="hc2", dfadjust=True)
    fd[y] = m
    globals()[f"ex9_1_fd_{y}"] = m
    # p-value with the Bell-McCaffrey degrees of freedom
    globals()[f"ex9_1_fd_{y}_test"] = scalars(p=m.pvalues["ntrgap"])
    print(y, round(m.params["ntrgap"], 4), round(m.std_errors["ntrgap"], 4), round(m.pvalues["ntrgap"], 4))

# %% [markdown]
# ## 2. Weights of the first-difference regression
#
# ```stata
# twowayfeweights delta2001 indusid cons ntrgap ntrgap, type(fdTR)
# ```

# %%
w = sp.twowayfeweights(ps, "delta2001", "indusid", "cons", "ntrgap", type="fdTR", treat_level="ntrgap")
ex9_2_weights = twfw(w)
print(ex9_2_weights.params)

# %% [markdown]
# ## 3. Is the NTR gap as good as random?
#
# ```stata
# reg ntrgap lemp1997 lemp1998 lemp1999 lemp2000, vce(hc2 indusid, dfadjust)
# test lemp1997 lemp1998 lemp1999 lemp2000
# ```

# %%
ex9_3_balance = sp.regress("ntrgap ~ lemp1997 + lemp1998 + lemp1999 + lemp2000", data=ps,
                           robust="hc2", dfadjust=True)
t = sp.test(ex9_3_balance, ["lemp1997 = 0", "lemp1998 = 0", "lemp1999 = 0", "lemp2000 = 0"])
ex9_3_test = scalars(F=t["statistic"], p=t["pvalue"])
print(ex9_3_balance.params.round(4).to_dict(), t)

# %% [markdown]
# ## 4. The DID-RD estimator
#
# The effects 1 to 4 (2001, 2002, 2004, 2005) and placebos 1 to 3 (1999,
# 1998, 1997) relative to 2000, as local-linear regressions of the outcome
# change on the gap near zero, with a bias-corrected confidence interval (not
# centred on the estimate) and the test that the quasi-untreated group exists
# (QUG).
#
# ```stata
# reshape long lemp, i(indusid) j(year)
# replace ntrgap=0 if year<=2000
# did_had lemp indusid year ntrgap, effects(4) placebo(3)
# ```

# %%
long = ps.melt(id_vars=["indusid", "ntrgap"], value_vars=[c for c in ps if c.startswith("lemp")],
               var_name="year", value_name="lemp")
long["year"] = long["year"].str[4:].astype(int)
long.loc[long["year"] <= 2000, "ntrgap"] = 0.0
had = sp.did_had(long, "lemp", "indusid", "year", "ntrgap", effects=4, placebo=3)
det = had.detail
print(det.round(4).to_string())

# Stata e(b): Placebo_1..3 then Effect_1..4
rows = [("Placebo", k) for k in (1, 2, 3)] + [("Effect", k) for k in (1, 2, 3, 4)]


def pick(kind: str, k: int) -> pd.Series:
    h = -k if kind == "Placebo" else k
    return det.set_index("relative_time").loc[h]


names = [f"{a}_{k}" for a, k in rows]
ex9_4_had = Fit(pd.Series([pick(*r)["estimate"] for r in rows], index=names),
                pd.Series([pick(*r)["se"] for r in rows], index=names))
ci = {}
for i, r in enumerate(rows, start=1):
    ci[f"lb{i}"], ci[f"ub{i}"] = pick(*r)["ci_lower"], pick(*r)["ci_upper"]
ex9_4_had_ci = scalars(**ci)
e1 = pick("Effect", 1)
ex9_4_had_bw = scalars(bw=e1["bandwidth"], n_bw=e1["n_in_bw"], qug_T=e1["qug_statistic"], qug_p=e1["qug_pvalue"])

# %%
fig, ax = plt.subplots(figsize=(7, 4))
d = det.sort_values("relative_time")
ax.plot(d["relative_time"], d["estimate"], "o-")
ax.vlines(d["relative_time"], d["ci_lower"], d["ci_upper"], color="grey")
ax.axhline(0, color="grey", lw=0.8)
ax.set_xlabel("Placebos (< 0) and effects (> 0)")
ax.set_ylabel("Effect on log employment of a small NTR gap")
plt.show()
