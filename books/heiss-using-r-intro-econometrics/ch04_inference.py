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
# # Chapter 4 — Multiple regression analysis: inference
#
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# `sp.test(model, [...])` is Stata's `test`: it takes the same list of
# restrictions as the book's `car::linearHypothesis(...)` and returns the F
# statistic and its p-value.
#
# Original code for this chapter:
# [`URfIE-downloads/04/`](original/URfIE-downloads/04/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hr_data import data
from hrfit import scalars, vector

# %% [markdown]
# ## 4.1 The t test
#
# ### `Example-4-1-cv.R`, `Example-4-1.R` — hourly wage equation
#
# Critical values of the t distribution with 522 d.f. and of the normal,
# for one-sided tests at 5% and 1%.
#
# Stata: `display invttail(522, 0.05)`, `regress lwage educ exper tenure`.

# %%
alpha = np.array([0.05, 0.01])
ex4_1_cv = scalars(t5=stats.t.ppf(1 - alpha[0], 522), t1=stats.t.ppf(1 - alpha[1], 522),
                   n5=stats.norm.ppf(1 - alpha[0]), n1=stats.norm.ppf(1 - alpha[1]))
print(ex4_1_cv.params)

wage1 = data("wage1")
ex4_1 = sp.regress("np.log(wage) ~ educ + exper + tenure", data=wage1)
print(ex4_1.summary())

# %% [markdown]
# ### `Example-4-3-cv.R`, `Example-4-3.R` — determinants of college GPA
#
# Two-sided critical values with 137 d.f.; then the t statistics and
# p-values by hand.
#
# Stata: `regress colGPA hsGPA ACT skipped`, `display 2*ttail(137, abs(_b[x]/_se[x]))`.

# %%
ex4_3_cv = scalars(t5=stats.t.ppf(1 - alpha[0] / 2, 137), t1=stats.t.ppf(1 - alpha[1] / 2, 137),
                   n5=stats.norm.ppf(1 - alpha[0] / 2), n1=stats.norm.ppf(1 - alpha[1] / 2))

gpa1 = data("gpa1")
ex4_3 = sp.regress("colGPA ~ hsGPA + ACT + skipped", data=gpa1)
tstat = ex4_3.params / ex4_3.std_errors
pval = 2 * stats.t.cdf(-abs(tstat), 137)
ex4_3_t = vector("t", tstat)
ex4_3_p = vector("p", pval)
print(pd.DataFrame({"t": tstat, "pval": pval, "sp t": ex4_3.tvalues, "sp p": ex4_3.pvalues}))

# %% [markdown]
# ## 4.3 Confidence intervals
#
# ### `Example-4-8.R` — model of R&D expenditures
#
# Stata: `regress lrd lsales profmarg`, `regress ..., level(99)`.

# %%
rdchem = data("rdchem")
ex4_8 = sp.regress("np.log(rd) ~ np.log(sales) + profmarg", data=rdchem)
CI95 = ex4_8.conf_int(alpha=0.05)
CI99 = ex4_8.conf_int(alpha=0.01)
print(CI95, CI99, sep="\n")
ex4_8_ci95 = vector("ci", CI95.to_numpy())
ex4_8_ci99 = vector("ci", CI99.to_numpy())

# %% [markdown]
# ## 4.4 Linear restrictions: F tests
#
# ### `F-Test-MLB.R`, `F-Test-MLB-restr.R`, `F-Test-MLB-unrestr.R`, `Fex-CV.R` — major league baseball salaries, by hand
#
# $F = \frac{R^2_{ur} - R^2_r}{1 - R^2_{ur}} \cdot \frac{n - 6}{3}$.
#
# Stata: the two regressions and `display Ftail(3, 347, F)`.

# %%
mlb1 = data("mlb1")
n = mlb1.shape[0]
fit_ur = sp.regress("np.log(salary) ~ years + gamesyr + bavg + hrunsyr + rbisyr", data=mlb1)
fit_r = sp.regress("np.log(salary) ~ years + gamesyr", data=mlb1)
fstat = (fit_ur.r2 - fit_r.r2) / (1 - fit_ur.r2) * (n - 6) / 3
sec4_1_ftest = scalars(r2_ur=fit_ur.r2, r2_r=fit_r.r2, fstat=fstat, cv=stats.f.ppf(1 - 0.01, 3, 347),
                       fpval=1 - stats.f.cdf(fstat, 3, 347))
print(sec4_1_ftest.params)

# %% [markdown]
# ### `F-Test-MLB-auto.R`, `F-Test-MLB-auto2.R`, `F-Test-MLB-auto3.R`
#
# The book's `linearHypothesis` is `sp.test`. `F-Test-MLB-auto3.R` tests
# every coefficient whose name contains "yr" (`matchCoefs(res.ur, "yr")`):
# `gamesyr`, `hrunsyr` and `rbisyr`.
#
# Stata: `test bavg hrunsyr rbisyr`; `test (bavg = 0) (hrunsyr = 2*rbisyr)`;
# `test gamesyr hrunsyr rbisyr`.

# %%
sec4_2_ftest_auto = sp.test(fit_ur, ["bavg = 0", "hrunsyr = 0", "rbisyr = 0"])
sec4_3_ftest_auto2 = sp.test(fit_ur, ["bavg = 0", "hrunsyr = 2*rbisyr"])
print(sec4_2_ftest_auto, sec4_3_ftest_auto2, sep="\n")
sec4_2_fpval = sec4_2_ftest_auto["pvalue"]
sec4_3_fpval = sec4_3_ftest_auto2["pvalue"]
yr = [k for k in fit_ur.params.index if "yr" in k]
sec4_4_ftest_auto3 = sp.test(fit_ur, [f"{k} = 0" for k in yr])
sec4_4_fpval = sec4_4_ftest_auto3["pvalue"]
print(yr, sec4_4_ftest_auto3, sep="\n")

# %% [markdown]
# ## 4.5 Reporting regression results
#
# ### `Example-4-10.R` — salary–benefits tradeoff for teachers
#
# Three nested models in one table (the book uses `stargazer`; StatsPAI has
# `sp.regtable`).
#
# Stata: `regress lsalary b_s`, then with `lenroll lstaff`, then with
# `droprate gradrate`.

# %%
meap93 = data("meap93")
meap93["b_s"] = meap93["benefits"] / meap93["salary"]
ex4_10_m1 = sp.regress("np.log(salary) ~ b_s", data=meap93)
ex4_10_m2 = sp.regress("np.log(salary) ~ b_s + np.log(enroll) + np.log(staff)", data=meap93)
ex4_10_m3 = sp.regress("np.log(salary) ~ b_s + np.log(enroll) + np.log(staff) + droprate + gradrate",
                       data=meap93)
print(sp.regtable(ex4_10_m1, ex4_10_m2, ex4_10_m3))
