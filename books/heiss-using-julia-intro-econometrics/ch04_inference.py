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
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 4, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# `sp.test(model, [...])` is Stata's `test`: it takes a list of linear
# restrictions and returns the F statistic and its p-value. The book gets
# the same F statistics with GLM.jl's `ftest(restricted, unrestricted)`,
# which compares two nested models.
#
# Original code for this chapter: [`04/`](original/JlSource/04/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hj_data import data
from hjfit import scalars, vector

# %% [markdown]
# ## 4.1 The t test
#
# ### `Example-4-1-cv.jl`, `Example-4-1.jl` — hourly wage equation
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
# ### `Example-4-3-cv.jl`, `Example-4-3.jl` — determinants of college GPA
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
# ## 4.2 Confidence intervals
#
# ### `Example-4-8.jl` — model of R&D expenditures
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
# ### `Example-4-8-2.jl` — the overall F test of the same model
#
# The book compares the model with the constant-only model (`ftest`);
# that is the F test that both slopes are zero.
#
# Stata: `test ln_sales profmarg`.

# %%
ex4_8_ftest = sp.test(ex4_8, ["np.log(sales) = 0", "profmarg = 0"])
ex4_8_fpval = ex4_8_ftest["pvalue"]
print(ex4_8_ftest)

# %% [markdown]
# ## 4.3 Linear restrictions: F tests
#
# ### `F-Test.jl` — major league baseball salaries, by hand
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
# ### `F-Test-Automatic.jl`, `F-Test-Automatic2.jl`
#
# Stata: `test bavg hrunsyr rbisyr`; `test (bavg = 0) (hrunsyr = 2*rbisyr)`.

# %%
sec4_2_ftest_auto = sp.test(fit_ur, ["bavg = 0", "hrunsyr = 0", "rbisyr = 0"])
sec4_3_ftest_auto2 = sp.test(fit_ur, ["bavg = 0", "hrunsyr = 2*rbisyr"])
print(sec4_2_ftest_auto, sec4_3_ftest_auto2, sep="\n")
sec4_2_fpval = sec4_2_ftest_auto["pvalue"]
sec4_3_fpval = sec4_3_ftest_auto2["pvalue"]

# %% [markdown]
# ## 4.4 Reporting regression results
#
# ### `Example-4-10.jl` — salary–benefits tradeoff for teachers
#
# Three nested models in one table (the book uses RegressionTables.jl's
# `regtable`; StatsPAI has `sp.regtable`).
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
