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
# # Chapter 9 — Difference-in-Differences
#
# Scott Cunningham, *Causal Inference: The Remix* (2026;
# [online](https://mixtape.scunning.com/09-Difference_in_Differences.html)),
# Chapter 9, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch09.do`](stata/ch09.do) runs the book's Stata code;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (Stata) | StatsPAI | Stata reference |
# |---|---|---|
# | `reg y post##treat, cluster(c)` | `sp.regress("y ~ post * treat", cluster="c")` | same |
# | `xtreg y c.treat#c.post i.year, fe vce(cluster sid)` | `sp.panel(..., method="fe", cluster="sid")` | same |
# | `reg y group##post, robust` | `sp.regress("y ~ group * post", robust="hc1")` | same |
#
# **How the numbers compare with the book's.** The no-anticipation
# simulation draws with Stata's random number generator, which NumPy cannot
# reproduce. The same process is drawn once with NumPy
# ([`rmx_data.py`](rmx_data.py)) and the do-file reads those draws.
#
# Original code for this chapter:
# [`09-Difference_in_Differences.do`](original/09-Difference_in_Differences.do)
# and [`.R`](original/09-Difference_in_Differences.R)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp
from rmx_data import draws_no_anticipation, read
from rmxfit import nums

# %% [markdown]
# ## 9.2 — Four averages and three subtractions (`equivalence.do`)
#
# Cheng and Hoekstra (2013): castle-doctrine laws and homicides. Keep the
# states that adopted in 2006 and those that never did. The 2×2
# difference-in-differences is a difference of four means, and the
# coefficient on the interaction in a regression with the two dummies is the
# same number.

# %%
castle = read("castle.dta")
castle = castle[~castle["effyear"].isin([2005, 2007, 2008, 2009])].copy()
castle["l_homicide"] = castle["l_homicide"].astype(float)
castle["post"] = (castle["year"] >= 2006).astype(float)
castle["treat"] = (castle["effyear"] == 2006).astype(float)
m = castle.groupby(["treat", "post"])["l_homicide"].mean()
sec9_2_four = nums(ey11=m[1, 1], ey10=m[1, 0], ey01=m[0, 1], ey00=m[0, 0],
                   did=(m[1, 1] - m[1, 0]) - (m[0, 1] - m[0, 0]))
sec9_2_reg = sp.regress("l_homicide ~ post + treat + post:treat", data=castle, cluster="state")
print(sec9_2_four.params)
print(sec9_2_reg.summary())

# %% [markdown]
# ### The same number three ways (`equivalence2.do`)
#
# With only 2005 and 2006, the interaction regression, two-way fixed effects
# and a regression of the long difference on the treatment dummy all give the
# same coefficient.

# %%
two = castle[castle["year"].isin([2005, 2006])].copy()
two["treat_post"] = two["treat"] * two["post"]
two["y2006"] = (two["year"] == 2006).astype(float)
sec9_2_eq_ols = sp.regress("l_homicide ~ post + treat + post:treat", data=two, cluster="sid")
sec9_2_eq_twfe = sp.panel(two, "l_homicide ~ treat_post + y2006", entity="sid", time="year",
                          method="fe", cluster="sid")
wide = two.pivot(index="sid", columns="year", values="l_homicide")
wide["diff"] = wide[2006] - wide[2005]
wide["treat"] = two.groupby("sid")["treat"].first()
sec9_2_eq_diff = sp.regress("diff ~ treat", data=wide.reset_index(), cluster="sid")
print(sp.regtable(sec9_2_eq_ols, sec9_2_eq_twfe, sec9_2_eq_diff,
                  model_labels=["Interaction", "TWFE", "Long difference"]))

# %% [markdown]
# ## 9.3 — The no-anticipation assumption (`na.do`)
#
# 1,000 firms in 40 states over 1990–1993; the upper half are treated from
# 1991. With a constant effect of 10 or a dynamic effect (10, 20, 30), the
# 2×2 regression with the correct start date recovers the ATT (10 and 20).
# Dating treatment a year late (1992) and dropping 1990 makes 1991 a
# treated "pre-period": the estimate is 0 for the constant effect and 15 for
# the dynamic one.

# %%
na = draws_no_anticipation()
treated = (na["year"] >= 1991) & (na["group"] == 1)
sec9_3_att = nums(att_c=(na["y1_c"] - na["y0"])[treated].mean(),
                  att_d=(na["y1_d"] - na["y0"])[treated].mean())
late = na[na["year"] >= 1991]
sec9_3_c = sp.regress("y_c ~ group * post", data=na, robust="hc1")
sec9_3_d = sp.regress("y_d ~ group * post", data=na, robust="hc1")
sec9_3_c_na = sp.regress("y_c ~ group * post_na", data=late, robust="hc1")
sec9_3_d_na = sp.regress("y_d ~ group * post_na", data=late, robust="hc1")
print(sp.regtable(sec9_3_c, sec9_3_d, sec9_3_c_na, sec9_3_d_na,
                  keep=["group:post", "group:post_na"],
                  model_labels=["constant", "dynamic", "constant, late", "dynamic, late"]))

# %%
PARITY_NOTES = {
    "sec9_2_eq_twfe": "the 2006 dummy written out (Stata: i.year); xtreg's _cons is not compared",
}
