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
# Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.),
# Chapter 7, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# `sp.regress` reads patsy formulas, so `C(x)`,
# `C(x, Treatment("ref"))`, `a*b` and boolean columns work as in the book.
# The book's `car::Anova(reg)` (type II ANOVA table) is StatsPAI 1.48.0's
# `sp.anova(fit, data, typ=2)` (Stata: `anova`, whose partial sums of
# squares equal the type II ones in a model without interactions); for
# such a model the F statistic of a term is also the joint F test of that
# term's coefficients, `sp.test` (Stata: `testparm`).
#
# Original code for this chapter:
# [`URfIE-downloads/07/`](original/URfIE-downloads/07/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hr_data import data
from hrfit import scalars

# %% [markdown]
# ## 7.1 Linear regression with dummy variables as regressors
#
# ### `Example-7-1.R` — hourly wage equation
#
# Stata: `regress wage female educ exper tenure`.

# %%
wage1 = data("wage1")
ex7_1 = sp.regress("wage ~ female + educ + exper + tenure", data=wage1)
print(pd.DataFrame({"b": ex7_1.params, "se": ex7_1.std_errors, "t": ex7_1.tvalues,
                    "pval": ex7_1.pvalues}).round(4))

# %% [markdown]
# ### `Example-7-6.R` — log hourly wage equation with an interaction
#
# Stata: `regress lwage i.married##i.female educ exper c.exper#c.exper tenure c.tenure#c.tenure`.

# %%
ex7_6 = sp.regress("np.log(wage) ~ married*female + educ + exper + I(exper**2) + tenure + I(tenure**2)",
                   data=wage1)
print(pd.DataFrame({"b": ex7_6.params, "se": ex7_6.std_errors}).round(4))

# %% [markdown]
# ## 7.2 Boolean variables
#
# ### `Example-7-1-logical.R`
#
# A `True`/`False` column enters as a dummy.

# %%
wage1["isfemale"] = wage1["female"] == 1
ex7_1_boolean = sp.regress("wage ~ isfemale + educ + exper + tenure", data=wage1)
print(ex7_1_boolean.params)

# %% [markdown]
# ### `Example-7-5.R` — log hourly wage equation
#
# Stata: `regress lwage female educ exper expersq tenure tenursq`.

# %%
ex7_5 = sp.regress("np.log(wage) ~ female + educ + exper + I(exper**2) + tenure + I(tenure**2)",
                   data=wage1)
print(ex7_5.summary())

# %% [markdown]
# ## 7.3 Categorical variables
#
# ### `Regr-Factors.R` — wages by gender and occupation (CPS1985)
#
# In R the reference categories of the factors are their first levels in
# AER's order, `male` and `worker`; after `relevel()` they are `female` and
# `management`. `C(x)` takes the first category in alphabetical order
# (`female`, `management`), and `Treatment("...")` picks another one.
#
# Stata: `regress lwage i.gender i.oc education experience` with `ib()` for
# the reference categories (the do-file encodes the strings in alphabetical
# order).

# %%
CPS1985 = data("CPS1985")
CPS1985["oc"] = CPS1985["occupation"]
print(sp.tab(CPS1985, "gender", output="dataframe"))
print(sp.tab(CPS1985, "oc", output="dataframe"))
sec7_1_categorical = sp.regress('np.log(wage) ~ education + experience + C(gender, Treatment("male")) + '
                                'C(oc, Treatment("worker"))', data=CPS1985)
print(pd.DataFrame({"b": sec7_1_categorical.params, "se": sec7_1_categorical.std_errors}).round(4))
sec7_1_newref = sp.regress("np.log(wage) ~ education + experience + C(gender) + C(oc)", data=CPS1985)
print(pd.DataFrame({"b": sec7_1_newref.params, "se": sec7_1_newref.std_errors}).round(4))

# %% [markdown]
# ### `Regr-Factors-Anova.R` — ANOVA table (`car::Anova`)
#
# The type-II F statistic of each term (without interactions, the joint F
# test of its coefficients).
#
# Stata: `testparm education`, `testparm i.gender`, `testparm i.oc`.

# %%
sec7_2_anova_model = sp.regress("np.log(wage) ~ education + experience + gender + occupation",
                                data=CPS1985)
terms = {"education": ["education"], "experience": ["experience"],
         "gender": [c for c in sec7_2_anova_model.params.index if c.startswith("gender")],
         "occupation": [c for c in sec7_2_anova_model.params.index if c.startswith("occupation")]}
anova = {k: sp.test(sec7_2_anova_model, [f"{c} = 0" for c in v]) for k, v in terms.items()}
sec7_2_anova = scalars(**{f"F_{k}": v["statistic"] for k, v in anova.items()})
print(pd.DataFrame({k: {"df": v["df"][0], "F": v["statistic"], "PR(>F)": v["pvalue"]}
                    for k, v in anova.items()}).T)

# %% [markdown]
# The table itself, `sp.anova(..., typ=2)`: the sum of squares and F of each
# term, and the residual sum of squares.
#
# Stata: `anova ln_wage c.education c.experience i.gen i.oc`.

# %%
tab = sp.anova(sec7_2_anova_model, data=CPS1985, typ=2)
sec7_2_anova_table = scalars(**{f"ss_{k}": tab.loc[k, "sum_sq"] for k in terms},
                             **{f"F_{k}": tab.loc[k, "F"] for k in terms},
                             ss_resid=tab.loc["Residual", "sum_sq"])
tab

# %% [markdown]
# ### `Example-7-8.R` — effects of law school rankings on starting salaries
#
# `rank` cut into six groups; the reference group is ranks 101–175.
#
# Stata: `egen rc = cut(rank), at(0 11 26 41 61 101 176)`,
# `regress lsalary ib6.rc LSAT GPA llibvol lcost`, `testparm i.rc`.

# %%
lawsch85 = data("lawsch85")
labels = ["(0,10]", "(10,25]", "(25,40]", "(40,60]", "(60,100]", "(100,175]"]
lawsch85["rc"] = pd.cut(lawsch85["rank"], bins=[0, 10, 25, 40, 60, 100, 175], labels=labels)
print(sp.tab(lawsch85, "rc", output="dataframe"))
ex7_8 = sp.regress('np.log(salary) ~ C(rc, Treatment("(100,175]")) + LSAT + GPA + np.log(libvol) + '
                   'np.log(cost)', data=lawsch85)
print(pd.DataFrame({"b": ex7_8.params, "se": ex7_8.std_errors}).round(4))
rc_terms = [c for c in ex7_8.params.index if c.startswith("C(rc")]
ex7_8_anova_rc = sp.test(ex7_8, [f"{c} = 0" for c in rc_terms])
print(ex7_8_anova_rc)

# %% [markdown]
# ## 7.4 Interactions and differences in regression functions across groups
#
# ### `Dummy-Interact.R` — GPA equations of men and women
#
# All coefficients differ by gender: `female*(sat + hsperc + tothrs)`; the
# Chow-type F test of the four female terms.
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
# ### `Dummy-Interact-Sep.R` — the same as two separate regressions
#
# Stata: `regress cumgpa sat hsperc tothrs if spring == 1 & female == 0`, then `female == 1`.

# %%
sec7_4_men = sp.regress("cumgpa ~ sat + hsperc + tothrs", data=spring[spring["female"] == 0])
sec7_4_women = sp.regress("cumgpa ~ sat + hsperc + tothrs", data=spring[spring["female"] == 1])
print(sp.regtable(sec7_4_men, sec7_4_women, model_labels=["men", "women"]))
