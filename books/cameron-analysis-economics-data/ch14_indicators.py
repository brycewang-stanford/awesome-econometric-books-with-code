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
# # Chapter 14 — Regression with indicator variables
#
# Cameron, *Analysis of Economics Data* (2022), Chapter 14, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI): earnings of
# 872 full-time workers on a gender indicator, its interactions with
# education, age and hours, separate regressions by gender, and three
# type-of-worker indicators with and without an intercept, with the joint
# tests and the one-way analysis of variance. The Stata reference run is
# [`stata/ch14.do`](stata/ch14.do).
#
# | Book (Stata) | StatsPAI |
# |---|---|
# | `regress earnings gender, vce(robust)` | `sp.regress("earnings ~ gender", data=d, robust="hc1")` |
# | `ttest earnings, by(gender) [unequal]` | `sp.ttest(d, "earnings", by="gender"[, unequal=True])` |
# | `test gender genderbyeduc` | `sp.test(m, ["gender = 0", "genderbyeduc = 0"])` |
# | `test (dself=dprivate) (dself=dgovt)` | `sp.test(m, ["dself = dprivate", "dself = dgovt"])` |
# | `regress ..., noconstant` | `sp.regress("earnings ~ dself + dprivate + dgovt - 1", ...)` |
# | `anova earnings typeworker` | `sp.oneway(d, "earnings", "typeworker")` |
#
# The numbers are the book's (Table 14.3: gender gap −16,396 with robust
# standard error 2,709 in the regression on gender alone).
#
# **Not covered.** Figure 14.1 and the formatting of `estimates table`.
#
# Original code for this chapter: [`aed_ch14.do`](original/stata/aed_ch14.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from aed_data import read
from aedfit import fitstats, scalars, summ, test_dict, tt

d = read("earnings_complete")

# %% [markdown]
# ## 14.1 The data (Table 14.1)

# %%
T = ["earnings", "gender", "education", "genderbyeduc", "age", "genderbyage", "hours",
     "genderbyhours", "dself", "dprivate", "dgovt"]
sec14_1_summ = summ(d, T)

# %% [markdown]
# ## 14.2 Regression on a single indicator (Table 14.2)
#
# The slope on `gender` is the difference in mean earnings; with robust
# standard errors the t test equals the unequal-variance t test.

# %%
sec14_2_female = summ(d[d["gender"] == 1], ["earnings"])
sec14_2_male = summ(d[d["gender"] == 0], ["earnings"])
sec14_2_rob = sp.regress("earnings ~ gender", data=d, robust="hc1")
sec14_2_ttest_uneq = tt(sp.ttest(d, "earnings", by="gender", unequal=True))
sec14_2_ols = sp.regress("earnings ~ gender", data=d)
sec14_2_ttest = tt(sp.ttest(d, "earnings", by="gender"))
print(sec14_2_rob.summary())

# %% [markdown]
# ## 14.3 Indicators and interactions (Table 14.3)

# %%
specs = {
    "d_only": ["gender"],
    "d_ed": ["gender", "education"],
    "d_ed_dbyed": ["gender", "education", "genderbyeduc"],
    "d_controls": ["gender", "education", "genderbyeduc", "age", "hours"],
    "d_full_int": ["gender", "genderbyeduc", "education", "age", "hours", "genderbyage", "genderbyhours"],
}
tests = {
    "d_only": ["gender"],
    "d_ed": ["gender"],
    "d_ed_dbyed": ["gender", "genderbyeduc"],
    "d_controls": ["gender", "genderbyeduc"],
    "d_full_int": ["gender", "genderbyeduc", "genderbyage", "genderbyhours"],
}
for k, xs in specs.items():
    m = sp.regress("earnings ~ " + " + ".join(xs), data=d, robust="hc1")
    globals()[f"sec14_3_{k}"] = m
    globals()[f"sec14_3_{k}_fit"] = fitstats(m)
    globals()[f"sec14_3_{k}_test"] = test_dict(sp.test(m, [f"{x} = 0" for x in tests[k]]))
print(sp.regtable(*[globals()[f"sec14_3_{k}"] for k in specs]))

# %% [markdown]
# Separate regressions for women and men: `gender` is constant within each
# subsample and is dropped, as Stata omits it.

# %%
xs = "gender + education + age + hours"
sec14_3_women = sp.regress("earnings ~ " + xs, data=d[d["gender"] == 1], robust="hc1")
sec14_3_men = sp.regress("earnings ~ " + xs, data=d[d["gender"] == 0], robust="hc1")
print(sp.regtable(sec14_3_women, sec14_3_men))

# %% [markdown]
# ## 14.4 Sets of indicators: type of worker (Table 14.4)
#
# Self-employed, private sector and government: all three without an
# intercept give the three group means; any two with an intercept give
# differences from the omitted group.

# %%
sec14_4_noint_rob = sp.regress("earnings ~ dself + dprivate + dgovt - 1", data=d, robust="hc1")
sec14_4_noint = sp.regress("earnings ~ dself + dprivate + dgovt - 1", data=d)
sec14_4_means = scalars(**{v: d.loc[d[v] == 1, "earnings"].mean() for v in ("dself", "dprivate", "dgovt")})
sec14_4_noindic = sp.regress("earnings ~ age + education", data=d, robust="hc1")
sec14_4_noself = sp.regress("earnings ~ age + education + dprivate + dgovt", data=d, robust="hc1")
sec14_4_noself_test = test_dict(sp.test(sec14_4_noself, ["dprivate = 0", "dgovt = 0"]))
sec14_4_noprivate = sp.regress("earnings ~ age + education + dself + dgovt", data=d, robust="hc1")
sec14_4_noprivate_test = test_dict(sp.test(sec14_4_noprivate, ["dself = 0", "dgovt = 0"]))
sec14_4_nogovt = sp.regress("earnings ~ age + education + dself + dprivate", data=d, robust="hc1")
sec14_4_nogovt_test = test_dict(sp.test(sec14_4_nogovt, ["dself = 0", "dprivate = 0"]))
sec14_4_noint2 = sp.regress("earnings ~ age + education + dself + dprivate + dgovt - 1", data=d, robust="hc1")
sec14_4_noint2_test1 = test_dict(sp.test(sec14_4_noint2, ["dself = dprivate", "dself = dgovt"]))
sec14_4_noint2_test2 = test_dict(sp.test(sec14_4_noint2, ["dself = dprivate", "dprivate = dgovt"]))
for k in ("noindic", "noself", "noprivate", "nogovt"):
    globals()[f"sec14_4_{k}_fit"] = fitstats(globals()[f"sec14_4_{k}"])
print(sp.regtable(sec14_4_noindic, sec14_4_noself, sec14_4_noprivate, sec14_4_nogovt, sec14_4_noint2))

# %%
sec14_4_noreg1 = sp.regress("earnings ~ dprivate + dgovt", data=d, robust="hc1")
sec14_4_noreg2 = sp.regress("earnings ~ dself + dprivate + dgovt - 1", data=d, robust="hc1")

# %% [markdown]
# One-way analysis of variance of earnings by type of worker.

# %%
d["typeworker"] = 1 * d["dself"] + 2 * d["dprivate"] + 3 * d["dgovt"]
for t in (1, 2, 3):
    globals()[f"sec14_4_type{t}"] = summ(d[d["typeworker"] == t], ["earnings"])
a = sp.oneway(d, "earnings", "typeworker")
print(a)
sec14_4_anova = scalars(F=a.statistic, p=a.pvalue)
