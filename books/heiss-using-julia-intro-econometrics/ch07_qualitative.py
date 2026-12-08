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
# # Chapter 7 — Multiple regression analysis with qualitative regressors
#
# Heiss and Brunner, *Using Julia for Introductory Econometrics*,
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# `sp.regress` reads patsy formulas: `C(x)` and `C(x, Treatment("ref"))`
# are the book's categorical regressors with `DummyCoding(base="ref")`,
# `a*b` expands to both main effects and the interaction as in Julia's
# `@formula`, and boolean columns enter as dummies.
#
# Original code for this chapter: [`07/`](original/JlSource/07/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hj_data import data
from hjfit import scalars

# %% [markdown]
# ## 7.1 Linear regression with dummy variables as regressors
#
# ### `Example-7-1.jl` — hourly wage equation
#
# Stata: `regress wage female educ exper tenure`.

# %%
wage1 = data("wage1")
ex7_1 = sp.regress("wage ~ female + educ + exper + tenure", data=wage1)
print(pd.DataFrame({"b": ex7_1.params, "se": ex7_1.std_errors, "t": ex7_1.tvalues,
                    "pval": ex7_1.pvalues}).round(4))

# %% [markdown]
# ### `Example-7-6.jl` — log hourly wage equation with an interaction
#
# Stata: `regress lwage i.married##i.female educ exper c.exper#c.exper tenure c.tenure#c.tenure`.

# %%
ex7_6 = sp.regress("np.log(wage) ~ married*female + educ + exper + I(exper**2) + tenure + I(tenure**2)",
                   data=wage1)
print(pd.DataFrame({"b": ex7_6.params, "se": ex7_6.std_errors}).round(4))

# %% [markdown]
# ## 7.2 Boolean variables
#
# ### `Example-7-1-Boolean.jl`
#
# A `True`/`False` column enters as a dummy.

# %%
wage1["isfemale"] = wage1["female"] == 1
ex7_1_boolean = sp.regress("wage ~ isfemale + educ + exper + tenure", data=wage1)
print(ex7_1_boolean.params)

# %% [markdown]
# ## 7.3 Categorical variables
#
# ### `Regr-Categorical.jl` — wages by gender and occupation (CPS1985)
#
# `C(x)` takes the first category in alphabetical order as the reference
# (`female`, `management`); `Treatment("...")` picks another one.
#
# Stata: `regress lwage education experience i.gender i.oc` (the do-file
# encodes the strings in alphabetical order), then with `ib(...)`.

# %%
CPS1985 = data("CPS1985")
CPS1985["oc"] = CPS1985["occupation"]
print(sp.tab(CPS1985, "gender", output="dataframe"))
print(sp.tab(CPS1985, "oc", output="dataframe"))
sec7_1_categorical = sp.regress("np.log(wage) ~ education + experience + C(gender) + C(oc)",
                                data=CPS1985)
print(pd.DataFrame({"b": sec7_1_categorical.params, "se": sec7_1_categorical.std_errors}).round(4))
sec7_1_newref = sp.regress('np.log(wage) ~ education + experience + C(gender, Treatment("male")) + '
                           'C(oc, Treatment("technical"))', data=CPS1985)
print(pd.DataFrame({"b": sec7_1_newref.params, "se": sec7_1_newref.std_errors}).round(4))

# %% [markdown]
# ## 7.4 Breaking a numeric variable into categories
#
# ### `Example-7-8.jl` — effects of law school rankings on starting salaries
#
# `rank` cut into six groups at 1, 11, 26, 41, 61, 101 and 176
# (intervals closed on the left, as the book's `cut`); the reference group
# is ranks 101–175.
#
# Stata: `egen rc = cut(rank), at(1 11 26 41 61 101 176)`,
# `regress lsalary ib6.rc LSAT GPA llibvol lcost`.

# %%
lawsch85 = data("lawsch85")
labels = ["[1,11)", "[11,26)", "[26,41)", "[41,61)", "[61,101)", "[101,176)"]
lawsch85["rc"] = pd.cut(lawsch85["rank"], bins=[1, 11, 26, 41, 61, 101, 176], labels=labels,
                        right=False)
print(sp.tab(lawsch85, "rc", output="dataframe"))
ex7_8 = sp.regress('np.log(salary) ~ C(rc, Treatment("[101,176)")) + LSAT + GPA + np.log(libvol) + '
                   'np.log(cost)', data=lawsch85)
print(pd.DataFrame({"b": ex7_8.params, "se": ex7_8.std_errors}).round(4))

# %% [markdown]
# ## 7.5 Interactions and differences in regression functions across groups
#
# ### `Dummy-Interact.jl` — GPA equations of men and women
#
# All coefficients differ by gender: `female*(sat + hsperc + tothrs)`; the
# Chow-type F test of the four female terms (the book compares the
# restricted and unrestricted models with `ftest`).
#
# Stata: `regress cumgpa i.female##c.(sat hsperc tothrs) if spring == 1`, `testparm i.female i.female#c.(...)`.

# %%
gpa3 = data("gpa3")
spring = gpa3[gpa3["spring"] == 1]
sec7_3_interact = sp.regress("cumgpa ~ female * (sat + hsperc + tothrs)", data=spring)
print(pd.DataFrame({"b": sec7_3_interact.params, "se": sec7_3_interact.std_errors}).round(4))
sec7_3_ftest = sp.test(sec7_3_interact, ["female = 0", "female:sat = 0", "female:hsperc = 0",
                                         "female:tothrs = 0"])
sec7_3_fpval = sec7_3_ftest["pvalue"]
print(sec7_3_ftest)

# %% [markdown]
# ### `Dummy-Interact-Sep.jl` — the same as two separate regressions
#
# Stata: `regress cumgpa sat hsperc tothrs if spring == 1 & female == 0`, then `female == 1`.

# %%
sec7_4_men = sp.regress("cumgpa ~ sat + hsperc + tothrs", data=spring[spring["female"] == 0])
sec7_4_women = sp.regress("cumgpa ~ sat + hsperc + tothrs", data=spring[spring["female"] == 1])
print(sp.regtable(sec7_4_men, sec7_4_women, model_labels=["men", "women"]))
