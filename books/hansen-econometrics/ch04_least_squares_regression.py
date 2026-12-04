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
# # Chapter 4 — Least Squares Regression: Standard Errors
#
# Hansen, *Econometrics*, Chapter 4 (Tables 4.1 and 4.2), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch04.do`](stata/ch04.do) runs the author's `chapter4.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `robust="hc1"`, `"hc2"` and `"hc3"` are Stata's `r`, `vce(hc2)` and
# `vce(hc3)`.
#
# Original code for this chapter: [`chapter4.do`](original/chapter4.do),
# [`chapter4.m`](original/chapter4.m), [`chapter4.R`](original/chapter4.R) and
# the figure programs [`figure4_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32

cps = read_data("cps09mar")
cps["wage"] = f32(np.log(cps.earnings / (cps.hours * cps.week)))
cps["experience"] = cps.age - cps.education - 6
cps["exp2"] = f32(cps.experience ** 2 / 100)
mbf = (cps.race == 2) & (cps.marital <= 2) & (cps.female == 1)
sam = (cps.race == 4) & (cps.marital == 7) & (cps.female == 0)

# %% [markdown]
# ## Table 4.1 — Four standard errors on two small samples

# %%
rows = {}
for name, data, f in [("mbf", cps[mbf & (cps.experience == 12)], "wage ~ education"),
                      ("sam", cps[sam], "wage ~ education + experience + exp2")]:
    for tag, kw in [("ols", {}), ("hc1", {"robust": "hc1"}), ("hc2", {"robust": "hc2"}),
                    ("hc3", {"robust": "hc3"})]:
        m = sp.regress(f, data=data, **kw)
        globals()[f"sec4_15_{name}_{tag}"] = m
        rows[(name, tag)] = m.std_errors["education"]
print(pd.Series(rows).unstack().round(4))

# %% [markdown]
# ## Table 4.2 — The wage regression, full-time workers with 12+ years of school

# %%
m = cps.marital
fem = cps.female == 1
cps["marriedF"] = ((m <= 3) & fem).astype(float)
cps["marriedM"] = ((m <= 3) & ~fem).astype(float)
cps["unionF"] = ((cps.union == 1) & fem).astype(float)
cps["unionM"] = ((cps.union == 1) & ~fem).astype(float)
cps["fmarriedF"] = ((m <= 6) & (m > 3) & fem).astype(float)
cps["fmarriedM"] = ((m <= 6) & (m > 3) & ~fem).astype(float)
cps["black"] = (cps.race == 2).astype(float)
cps["american_indian"] = (cps.race == 3).astype(float)
cps["asian"] = (cps.race == 4).astype(float)
cps["mixed"] = (cps.race >= 6).astype(float)
sec4_19_table42 = sp.regress(
    "wage ~ education + experience + exp2 + female + unionF + unionM + marriedF + marriedM + fmarriedF"
    " + fmarriedM + hisp + black + american_indian + asian + mixed",
    data=cps[cps.education > 11], robust="hc2")
print(sec4_19_table42.summary())

# %% [markdown]
# ## Section 4.23 — Clustered standard errors: tracking in Kenyan schools
#
# ```stata
# egen testscore = std(totalscore)
# reg testscore tracking, cluster(schoolid)
# ```

# %%
ddk = read_data("DDK2011")
ddk["testscore"] = f32((ddk.totalscore - ddk.totalscore.mean()) / ddk.totalscore.std(ddof=1))
sec4_23_tracking = sp.regress("testscore ~ tracking", data=ddk, cluster="schoolid")
print(sec4_23_tracking.summary())
