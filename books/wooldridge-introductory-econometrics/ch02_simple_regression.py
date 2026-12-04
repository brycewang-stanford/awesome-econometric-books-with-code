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
# # Chapter 2 — The Simple Regression Model
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 2,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch02.do`](stata/ch02.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`.
#
# Original code for this chapter:
# [`upfie/Python/02/`](original/upfie/Python/02/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import wooldridge as woo
import pandas as pd


def textbook_data(name):
    """Read the textbook's own data file, the one Stata's `bcuse` loads.

    A few files in the `wooldridge` package differ slightly from it (401k,
    jtrain, mlb1, rdchem, vote1, ...), so those are read from the source.
    """
    url = f"http://fmwww.bc.edu/ec-p/data/wooldridge/{name}.dta"
    df = pd.read_stata(url, convert_categoricals=False)
    return df.astype({c: "float64" for c in df.columns if df[c].dtype == "float32"})

# %% [markdown]
# ## Example 2.3 — CEO salary and return on equity
#
# Stata: `regress salary roe`

# %%
ceosal1 = woo.data("ceosal1")
ex2_3 = sp.regress("salary ~ roe", data=ceosal1)
print(ex2_3.summary())

# %% [markdown]
# The textbook reports $\widehat{salary} = 963.191 + 18.501\, roe$: one more
# percentage point of return on equity predicts \$18,501 more salary.
#
# The OLS formulas by hand give the same numbers:
# $\hat\beta_1 = \widehat{\mathrm{Cov}}(x,y)/\widehat{\mathrm{Var}}(x)$ and
# $\hat\beta_0 = \bar y - \hat\beta_1 \bar x$.

# %%
x, y = ceosal1["roe"], ceosal1["salary"]
b1 = np.cov(x, y)[0, 1] / np.var(x, ddof=1)
b0 = y.mean() - b1 * x.mean()
print(f"b0 = {b0:.3f}, b1 = {b1:.3f}")

# %% [markdown]
# ## Example 2.4 — Wage and education
#
# Stata: `regress wage educ`

# %%
wage1 = woo.data("wage1")
ex2_4 = sp.regress("wage ~ educ", data=wage1)
print(ex2_4.summary())

# %% [markdown]
# ## Example 2.5 — Voting outcomes and campaign expenditures
#
# Stata: `regress voteA shareA`

# %%
vote1 = textbook_data("vote1")
ex2_5 = sp.regress("voteA ~ shareA", data=vote1)
print(ex2_5.summary())

# %% [markdown]
# ## Example 2.6 — Fitted values and residuals (CEO salary)
#
# Stata: `predict salaryhat, xb` and `predict uhat, residuals` after Example 2.3.

# %%
table = ceosal1[["roe", "salary"]].copy()
table["salaryhat"] = ex2_3.fitted_values()
table["uhat"] = ex2_3.residuals()
print(table.head(15))

# %% [markdown]
# ## Example 2.7 — Wage and education: the algebra of OLS
#
# Residuals average zero, and the regression line passes through the means:
# $\bar{wage} = \hat\beta_0 + \hat\beta_1 \overline{educ}$.

# %%
b = ex2_4.params
print(f"mean residual          : {ex2_4.residuals().mean():.2e}")
print(f"mean wage              : {wage1['wage'].mean():.4f}")
print(f"b0 + b1 * mean(educ)   : {b['Intercept'] + b['educ'] * wage1['educ'].mean():.4f}")

# %% [markdown]
# ## Examples 2.8 and 2.9 — Goodness of fit
#
# Stata: `display e(r2)` after each regression.

# %%
ex2_8_r2 = ex2_3.r2
ex2_9_r2 = ex2_5.r2
print(f"R-squared, CEO salary on ROE : {ex2_8_r2:.4f}")
print(f"R-squared, vote share        : {ex2_9_r2:.4f}")

# %% [markdown]
# ## Example 2.10 — A log wage equation
#
# Stata: `regress lwage educ`

# %%
ex2_10 = sp.regress("np.log(wage) ~ educ", data=wage1)
print(ex2_10.summary())

# %% [markdown]
# One more year of education raises the wage by about
# $100 \times 0.083 = 8.3$ percent.
#
# ## Example 2.11 — CEO salary and firm sales (constant elasticity)
#
# Stata: `regress lsalary lsales`

# %%
ex2_11 = sp.regress("np.log(salary) ~ np.log(sales)", data=ceosal1)
print(ex2_11.summary())

# %% [markdown]
# ## Example 2.12 — Student math performance and the school lunch program
#
# Stata: `regress math10 lnchprg`

# %%
meap93 = textbook_data("meap93")
ex2_12 = sp.regress("math10 ~ lnchprg", data=meap93)
print(ex2_12.summary())

# %% [markdown]
# The negative slope does not mean the lunch program lowers scores:
# `lnchprg` is a proxy for poverty, which sits in the error term.
#
# ## Example 2.14 — Evaluating a job training program
#
# With a binary regressor, the slope is the difference in group means.
#
# Stata: `regress re78 train`

# %%
jtrain2 = woo.data("jtrain2")
ex2_14 = sp.regress("re78 ~ train", data=jtrain2)
print(ex2_14.summary())
print(jtrain2.groupby("train")["re78"].mean())

# %% [markdown]
# ## Section 2.6 — Regression through the origin
#
# Stata: `regress salary roe, noconstant`

# %%
sec2_6_origin = sp.regress("salary ~ 0 + roe", data=ceosal1)
print(sec2_6_origin.summary())
