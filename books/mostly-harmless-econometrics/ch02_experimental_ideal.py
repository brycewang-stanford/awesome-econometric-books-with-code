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
# # Chapter 2 — The Experimental Ideal
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 2, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch02.do`](stata/ch02.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Data: the NHIS extract behind the table on p. 13 (`nhis_13.dta`,
# `page13.do`) and the public Tennessee STAR file (`webstar.dta`) from the
# [MHE Data Archive](https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive).
#
# Original code for this chapter: [`page13.do`](original/page13.do)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from mhe_data import read_data
from star import krueger_kindergarten

# %% [markdown]
# ## Section 2.1 — Do hospitals make people healthier? (the table on p. 13)
#
# Self-reported health (1 = poor … 5 = excellent) of people who were and were
# not hospitalized in the past year. Stata (`page13.do`):
# ```stata
# keep if phstat <= 5 & phospy <= 2
# gen health = 6 - phstat
# ttest health, by(phospy)
# ```
# The do-file writes `phospy`; the variable is `phospyr`, which Stata accepts
# as an abbreviation.

# %%
nhis = read_data("nhis_13.dta")
nhis = nhis[(nhis.phstat <= 5) & (nhis.phospyr <= 2)].copy()
nhis["health"] = 6 - nhis.phstat
tt = sp.ttest(nhis, "health", by="phospyr")
print(tt.groups.round(3))
print(tt)

g = tt.groups.iloc[:2]  # rows "1" (hospitalized) and "2"
sec2_1_n_hosp, sec2_1_n_nohosp = int(g.n.iloc[0]), int(g.n.iloc[1])
sec2_1_mean_hosp, sec2_1_mean_nohosp = g["mean"].iloc[0], g["mean"].iloc[1]
sec2_1_sd_hosp, sec2_1_sd_nohosp = g.sd.iloc[0], g.sd.iloc[1]
sec2_1_diff = tt.estimate
sec2_1_se = tt.se
sec2_1_t = tt.statistic

# %% [markdown]
# The hospitalized are *less* healthy (3.21 against 3.93, t = 58.9): people
# who go to hospital were sicker to begin with. Selection bias swamps
# whatever good hospitals do, which is the point of the chapter.
#
# ## The STAR kindergarten sample
#
# STAR assigned kindergarten pupils at random to small classes (13–17),
# regular classes (22–25) and regular classes with a teacher's aide. The
# outcome is Krueger's percentile score: each reading and math score is
# converted to its percentile among pupils in regular classes, and the two
# are averaged. The public file has no class identifiers, so `krueger.do`
# imputes them from the school, the class type and the teacher's experience,
# degree and career-ladder level (see [`star.py`](star.py) and
# [`stata/star_prep.do`](stata/star_prep.do)).

# %%
k = krueger_kindergarten(read_data("webstar.dta"))
k["small"] = (k.cltypek == 1).astype(float)
k["regaide"] = (k.cltypek == 3).astype(float)
k["whiteasian"] = k.srace.isin([1, 3]).astype(float).where(k.srace.notna())
k["freelunch"] = (k.sesk == 1).astype(float).where(k.sesk.notna())
k["age85"] = 1985 + 8 / 12 - (k.sbirthy + (k.sbirthq - 0.5) / 4)
k["attrit"] = (k.star3 != 1).astype(float)
k["whitetch"] = (k.tracek == 1).astype(float).where(k.tracek.notna())
k["masters"] = (k.hdegk >= 3).astype(float).where(k.hdegk.notna())
k[["age85", "whiteasian", "freelunch", "attrit", "small", "regaide"]] = (
    k[["age85", "whiteasian", "freelunch", "attrit", "small", "regaide"]].astype("float32").astype(float)
)
print(len(k), "kindergarten pupils;", k.classid.nunique(), "imputed classes")

# %% [markdown]
# ## Table 2.2.1 — Comparison of treatment and control characteristics
#
# Means by class type, and the p-value of the F test that the three means
# are equal. Stata:
# ```stata
# foreach v in freelunch whiteasian age85 attrit cs pscore {
#     forvalues c = 1/3 {
#         sum `v' if cltypek == `c'
#     }
#     reg `v' i.cltypek
#     testparm i.cltypek
# }
# ```
# Age is measured on 1 September 1985, with the birth date at the middle of
# the birth quarter; attrition is "not in a STAR class in third grade"; class
# size is the size of the imputed class.

# %%
labels = {1: "Small", 2: "Regular", 3: "Regular/Aide"}
rows = {}
for v in ["freelunch", "whiteasian", "age85", "attrit", "cs", "pscore"]:
    means = k.groupby("cltypek")[v].mean()
    for c in (1, 2, 3):
        globals()[f"ex2_2_1_{v}_{c}"] = means[c]
    m = sp.regress(f"{v} ~ small + regaide", data=k)  # same F test as i.cltypek
    p = sp.test(m, ["small = 0", "regaide = 0"])["pvalue"]
    globals()[f"ex2_2_1_{v}_p"] = p
    rows[v] = [means[1], means[2], means[3], p]
import pandas as pd

print(pd.DataFrame(rows, index=[*labels.values(), "P-value"]).T.round(2))

# %% [markdown]
# The groups look alike, as randomization promises: the only big
# differences are in class size (the treatment) and test scores (the
# outcome). The book's numbers come from the restricted-use STAR file with
# true class identifiers; with the imputed classes the means are within a
# few hundredths of the book (class size 15.4 / 22.8 / 23.2 here, 15.1 /
# 22.4 / 22.8 in the book).
#
# ## Table 2.2.2 — Experimental estimates of the effect of class-size assignment on test scores
#
# Standard errors clustered by class. Stata:
# ```stata
# reg pscore small regaide, cluster(classid)
# reg pscore i.schidkn small regaide, cluster(classid)
# reg pscore i.schidkn small regaide whiteasian female freelunch, cluster(classid)
# reg pscore i.schidkn small regaide whiteasian female freelunch whitetch totexpk masters, cluster(classid)
# ```

# %%
cl = dict(data=k, cluster="classid")
ex2_2_2_c1 = sp.regress("pscore ~ small + regaide", **cl)
ex2_2_2_c2 = sp.regress("pscore ~ small + regaide + C(schidkn)", **cl)
ex2_2_2_c3 = sp.regress("pscore ~ small + regaide + whiteasian + female + freelunch + C(schidkn)", **cl)
ex2_2_2_c4 = sp.regress(
    "pscore ~ small + regaide + whiteasian + female + freelunch + whitetch + totexpk + masters + C(schidkn)", **cl
)
keep = ["small", "regaide", "whiteasian", "female", "freelunch", "whitetch", "totexpk", "masters"]
print(sp.regtable([ex2_2_2_c1, ex2_2_2_c2, ex2_2_2_c3, ex2_2_2_c4], keep=keep))

# %% [markdown]
# Small classes raise scores by about 5 percentile points; a teacher's aide
# does nothing. Because assignment was random within schools, adding pupil
# and teacher characteristics barely moves the estimate (book: 4.82, 5.37,
# 5.36, 5.37; here 4.75, 5.38, 5.42, 5.33), while school effects shrink the
# standard error by almost half.
