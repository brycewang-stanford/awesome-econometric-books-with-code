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
# # Chapter 8 — Statistical inference
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Standard errors and confidence intervals of a mean, the GSOEP's complex
# sample design (`svyset`), t tests and tests of proportions, chi-squared
# tests, and the Titanic data the chapter uses to discuss causal inference.
# The Stata reference run is [`stata/ch08.do`](stata/ch08.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `mean y`, `ci means y` | `sp.ci(d, ["y"])` |
# | `svyset psu [pw=w], strata(s)`; `svy: mean y` | `sp.svydesign(d, weights="w", strata="s", cluster="psu")`; `sp.survey.svymean("y", des)` |
# | `svy: mean y, over(g)` | `sp.survey.svymean("y", des, subpop=d.g == k)` |
# | `svy: regress y x` | `sp.svyglm("y ~ x", des)` |
# | `ttest y, by(g)` [`unequal`] | `sp.ttest(d, "y", by="g"[, unequal=True])` |
# | `prtest x == .5`, `prtest x, by(g)` | `sp.prtest(d, "x", p=.5)`, `sp.prtest(d, "x", by="g")` |
# | `tabulate a b, chi2` | `sp.tab(d, "a", "b").attrs["test"]` |
#
# **Survey design.** One stratum of `data1` has a single PSU, so Stata's
# default reports no standard error for `svy:` estimates. The reference
# run uses `singleunit(certainty)` (StatsPAI's default, `lonely_psu="certainty"`),
# and shows `centered` and `scaled` as well. Stata's `svy:` drops
# observations with a missing value; `sp.survey.svymean` refuses them
# instead, so the design is built on the complete cases.
#
# **Not covered.** The simulations of sampling distributions
# ([`ansamples.do`](original/daus4/ansamples.do), which needs the SSC
# command `gsample`, and [`grci.do`](original/daus4/grci.do)) draw figures
# only.
#
# Original code for this chapter: [`ansamples.do`](original/daus4/ansamples.do),
# [`grci.do`](original/daus4/grci.do), [`crtitanic.do`](original/daus4/crtitanic.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import Fit, ordered, scalars

warnings.filterwarnings("ignore", message="PSU ids")
data1 = read("data1")
data1.loc[data1["income"] == 0, "income"] = np.nan
data1["men"] = (data1["sex"] == 1).astype(float)
data1["owner"] = (data1["renttype"] == 1).astype(float).where(data1["renttype"].notna())

# %% [markdown]
# ## Standard error and confidence interval of a mean

# %%
# Stata: mean ybirth
c = sp.ci(data1, ["ybirth"])
print(c)
sec8_1_mean = Fit(c["mean"], c["se"], int(c["n"].iloc[0]))
# Stata: ci means income
c = sp.ci(data1, ["income"]).loc["income"]
sec8_1_ci = scalars(mean=c["mean"], se=c["se"], lb=c["ci_lower"], ub=c["ci_upper"])

# %% [markdown]
# ## The GSOEP's sample design


# %%
def design(d, lonely="certainty"):
    d = d[d["xweights"].notna()]
    return sp.svydesign(d, weights="xweights", strata="strata", cluster="psu", lonely_psu=lonely)


def svyfit(r, n):
    return Fit(pd.Series(r.estimate, dtype=float), pd.Series(r.std_error, dtype=float), n)


# Stata: svyset psu [pweight=xweights], strata(strata); svy: mean ybirth
des = design(data1)
r = sp.survey.svymean("ybirth", des)
print(r.summary() if hasattr(r, "summary") else r)
sec8_2_svy_ybirth = svyfit(r, int(data1["xweights"].notna().sum()))
# Stata: svy: mean income   (complete cases)
inc = data1[data1["income"].notna() & data1["xweights"].notna()]
des_inc = design(inc)
sec8_2_svy_income = svyfit(sp.survey.svymean("income", des_inc), len(inc))
# Stata: svy: mean income, over(sex)
over = [sp.survey.svymean("income", des_inc, subpop=(inc["sex"] == s)) for s in (1, 2)]
sec8_2_svy_over = Fit(pd.Series([float(o.estimate.iloc[0]) for o in over], index=["men", "women"]),
                      pd.Series([float(o.std_error.iloc[0]) for o in over], index=["men", "women"]), len(inc))

# %%
# Stata: svy: regress income men yedu
reg = inc[inc["yedu"].notna()]
g = sp.svyglm("income ~ men + yedu", design(reg))
print(g.summary() if hasattr(g, "summary") else g)
sec8_2_svy_reg = Fit(pd.Series(g.params, dtype=float), pd.Series(g.std_errors, dtype=float), len(reg))

# %%
# Stata: svyset ..., singleunit(centered) / singleunit(scaled); svy: mean ybirth
nx = int(data1["xweights"].notna().sum())
sec8_2_svy_centered = svyfit(sp.survey.svymean("ybirth", design(data1, "adjust")), nx)
sec8_2_svy_scaled = svyfit(sp.survey.svymean("ybirth", design(data1, "average")), nx)

# %% [markdown]
# ## t tests and tests of proportions

# %%
# Stata: ttest income, by(sex)  /  ttest income, by(sex) unequal
for name, kw in (("sec8_3_ttest", {}), ("sec8_3_ttest_uneq", {"unequal": True})):
    t = sp.ttest(data1, "income", by="sex", **kw)
    print(t)
    globals()[name] = scalars(diff=t.estimate, se=t.se, t=t.statistic, df=t.df, p=t.pvalue)
# Stata: ttest ybirth == 1965
t = sp.ttest(data1, "ybirth", mu=1965)
sec8_3_ttest1 = scalars(mean=t.estimate, se=t.se, t=t.statistic, p=t.pvalue)

# %%
# Stata: prtest men == .5
p = sp.prtest(data1, "men", p=0.5)
sec8_3_prtest1 = scalars(p=p.estimate, z=p.statistic, pval=p.pvalue)
# Stata: prtest owner, by(sex)
p = sp.prtest(data1, "owner", by="sex")
print(p, p.groups)
grp = data1.groupby("sex")["owner"].mean()
sec8_3_prtest2 = scalars(p1=grp[1], p2=grp[2], z=p.statistic, pval=p.pvalue)
# Stata: tabulate owner sex, chi2 lrchi2
test = sp.tab(data1, "owner", "sex", output="dataframe").attrs["test"]
sec8_3_chi2 = scalars(chi2=test["chi2"], p=test["pvalue"], lr=test["chi2_lr"])

# %% [markdown]
# ## The Titanic: who survived?
#
# Survival by class, and within class by sex among adults ("women and
# children first").

# %%
titanic = read("titanic")
t = sp.tab(titanic, "class", "survived", output="dataframe")
print(sp.tab(titanic, "class", "survived", normalize="index"))
test = t.attrs["test"]
sec8_4_class_chi2 = scalars(chi2=test["chi2"], p=test["pvalue"], N=test["n"])
rate = titanic.groupby("class")["survived"].mean()
sec8_4_class_rate = scalars(**{f"c{c}": rate[c] for c in range(4)})
adults = titanic[titanic["adult"] == 1]
mc = adults.groupby(["men", "class"])["survived"].mean()
sec8_4_men_class = scalars(**{f"m{m}_c{c}": mc[(m, c)] for m in (0, 1) for c in range(4)})
kids = titanic[titanic["adult"] == 0]
sec8_4_children = scalars(rate=kids["survived"].mean(), N=len(kids))
print(mc.unstack())
