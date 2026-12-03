# %% [markdown]
# # Chapter 1 — Correlation, association and the Yule–Simpson paradox
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 1, redone
# with StatsPAI. The book's R code is
# [`original/chapter01.R`](original/chapter01.R); the Stata reference run is
# [`stata/ch01.do`](stata/ch01.do).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data
from dnfit import scalars, vector

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 1.2.1 LaLonde's observational data
#
# `lm(re78 ~ ., data = dat)` regresses the 1978 earnings on every other
# column, in the order of the file, after the two unemployment dummies are
# added at the end.
#
# Stata: `regress re78 treat age educ black hispan married nodegree re74 re75 u74 u75`

# %%
dat = data("cps1re74")
dat["u74"] = (dat["re74"] == 0).astype(float)
dat["u75"] = (dat["re75"] == 0).astype(float)
rhs = [c for c in dat.columns if c != "re78"]
sec1_2_all = sp.regress("re78 ~ " + " + ".join(rhs), data=dat)
sec1_2_treat = sp.regress("re78 ~ treat", data=dat)
print(sec1_2_all.summary())
print(sec1_2_treat.params["treat"], sec1_2_treat.std_errors["treat"])

# %% [markdown]
# ## 1.2.2 The résumé experiment: Fisher's exact test
#
# Stata: `tabulate race call, exact chi2`

# %%
resume = data("resume")
tab = sp.tab(resume, "race", "call", output="dataframe")
print(tab)
sec1_2_resume = scalars(chi2=tab.attrs["test"]["chi2"],
                        p_fisher=tab.attrs["test"]["fisher_pvalue"])
print(tab.attrs["test"]["fisher_pvalue"])

# %% [markdown]
# ## 1.4 The Berkeley admissions data
#
# Admission rate of men minus that of women, overall and by department, with
# the p-value of the χ² test of independence. R's `chisq.test` applies Yates'
# continuity correction to a 2×2 table, Stata's `tabulate, chi2` does not;
# both p-values are given and both are compared (the corrected one is
# computed from the table by the textbook formula in both programs).
#
# Stata: `tabulate gender admit [fweight = freq], chi2`

# %%
ucb = data("UCBAdmissions")


def risk_difference(t: pd.DataFrame):
    """t: the rows of one table, columns Admit, Gender, Freq."""
    w = t.loc[t.index.repeat(t["Freq"])].reset_index(drop=True)
    w["male"] = (w["Gender"] == "Male").astype(int)
    w["admit"] = (w["Admit"] == "Admitted").astype(int)
    tb = sp.tab(w, "male", "admit", output="dataframe")
    p1 = w.loc[w.male == 1, "admit"].mean()
    p2 = w.loc[w.male == 0, "admit"].mean()
    # Yates-corrected chi2 of the 2x2 table, as R's chisq.test(correct = TRUE)
    o = pd.crosstab(w.male, w.admit).to_numpy(float)
    e = o.sum(1, keepdims=True) * o.sum(0, keepdims=True) / o.sum()
    yates = (((np.abs(o - e) - 0.5).clip(min=0)) ** 2 / e).sum()
    from scipy.stats import chi2
    return p1 - p2, tb.attrs["test"]["pvalue"], chi2.sf(yates, 1)


overall = risk_difference(ucb.groupby(["Admit", "Gender"], as_index=False)["Freq"].sum())
by_dept = [risk_difference(ucb[ucb.Dept == d]) for d in "ABCDEF"]
sec1_4_overall = scalars(diff=overall[0], p=overall[1], p_yates=overall[2])
sec1_4_dept_diff = vector("d", [r[0] for r in by_dept])
sec1_4_dept_p = vector("p", [r[1] for r in by_dept])
sec1_4_dept_p_yates = vector("p", [r[2] for r in by_dept])
print(np.round(overall, 4))
print(pd.DataFrame(by_dept, index=list("ABCDEF"), columns=["diff", "p", "p_yates"]).round(2))
