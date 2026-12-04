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
# # Chapter 3 — Multiple Regression Analysis: Estimation
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 3,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch03.do`](stata/ch03.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Data come from the [`wooldridge`](https://pypi.org/project/wooldridge/) package,
# the same files as Stata's `bcuse`.
#
# Original code for this chapter:
# [`upfie/Python/03/`](original/upfie/Python/03/)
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
# ## Example 3.1 — Determinants of college GPA
#
# Stata: `regress colGPA hsGPA ACT`

# %%
gpa1 = woo.data("gpa1")
ex3_1 = sp.regress("colGPA ~ hsGPA + ACT", data=gpa1)
print(ex3_1.summary())

# %% [markdown]
# Holding high school GPA fixed, ten more ACT points predict only
# $10 \times 0.0094 \approx 0.09$ more college GPA points. Alone, ACT looks more
# important, because it partly stands in for high school GPA:
#
# Stata: `regress colGPA ACT`

# %%
ex3_1_simple = sp.regress("colGPA ~ ACT", data=gpa1)
print(ex3_1_simple.summary())

# %% [markdown]
# ## Example 3.2 — Hourly wage equation
#
# Stata: `regress lwage educ exper tenure`

# %%
wage1 = woo.data("wage1")
ex3_2 = sp.regress("np.log(wage) ~ educ + exper + tenure", data=wage1)
print(ex3_2.summary())

# %% [markdown]
# Holding experience and tenure fixed, one more year of education raises the
# predicted wage by about 9.2 percent.
#
# ## Example 3.3 — Participation in 401(k) pension plans
#
# Stata: `regress prate mrate age`

# %%
k401 = textbook_data("401k")
ex3_3 = sp.regress("prate ~ mrate + age", data=k401)
print(ex3_3.summary())

# %% [markdown]
# ## Example 3.4 — Determinants of college GPA: goodness of fit
#
# Stata: `display e(r2)` after Example 3.1.

# %%
ex3_4_r2 = ex3_1.r2
print(f"R-squared: {ex3_4_r2:.4f}")

# %% [markdown]
# High school GPA and ACT together explain about 17.6 percent of the variation
# in college GPA.
#
# ## Example 3.5 — Explaining arrest records
#
# Stata: `regress narr86 pcnv ptime86 qemp86`, then add `avgsen`.

# %%
crime1 = woo.data("crime1")
ex3_5a = sp.regress("narr86 ~ pcnv + ptime86 + qemp86", data=crime1)
ex3_5b = sp.regress("narr86 ~ pcnv + avgsen + ptime86 + qemp86", data=crime1)
print(sp.regtable(ex3_5a, ex3_5b, model_labels=["(1)", "(2) + avgsen"]))

# %% [markdown]
# Adding average sentence length barely raises the R-squared (from 0.0413 to
# 0.0422), and its coefficient is small and imprecise.
#
# ## Example 3.6 — Hourly wage equation, simple regression
#
# Stata: `regress lwage educ`

# %%
ex3_6 = sp.regress("np.log(wage) ~ educ", data=wage1)
print(ex3_6.summary())

# %% [markdown]
# The simple regression gives a larger return to education (8.3 percent here,
# against 9.2 percent with experience and tenure held fixed in Example 3.2),
# but with `abil` unobserved neither estimate is free of omitted variable bias.
#
# ## Example 3.7 — Evaluating a job training program
#
# Stata: `regress earn98 train`, then `regress earn98 train earn96 educ age married`

# %%
jtrain98 = woo.data("jtrain98")
ex3_7a = sp.regress("earn98 ~ train", data=jtrain98)
ex3_7b = sp.regress("earn98 ~ train + earn96 + educ + age + married", data=jtrain98)
print(sp.regtable(ex3_7a, ex3_7b, model_labels=["simple", "with controls"]))

# %% [markdown]
# Training was not randomly assigned: men with low earnings were more likely to
# take part. The simple difference is negative ($-2.05$, in thousands of
# dollars); once 1996 earnings and the other controls are held fixed, the
# estimate turns positive ($+2.41$).
#
# ## Section 3.2 — The "partialling out" interpretation (Frisch–Waugh)
#
# The coefficient on `educ` in Example 3.2 equals the slope of a simple
# regression of `lwage` on the part of `educ` that `exper` and `tenure` do not
# explain.
#
# Stata: `regress educ exper tenure`, `predict r1, residuals`, `regress lwage r1`

# %%
first = sp.regress("educ ~ exper + tenure", data=wage1)
wage1["r1"] = first.residuals()
sec3_2_fwl = sp.regress("np.log(wage) ~ r1", data=wage1)
print(f"educ in the full regression : {ex3_2.params['educ']:.6f}")
print(f"slope on the residuals      : {sec3_2_fwl.params['r1']:.6f}")

# %% [markdown]
# ## Section 3.3 — Omitted variable bias, in-sample
#
# With $\tilde\delta_1$ the slope from regressing the omitted `hsGPA` on `ACT`,
# the simple and the multiple regression estimates are tied by
# $\tilde\beta_1 = \hat\beta_1 + \hat\beta_2 \tilde\delta_1$.
#
# Stata: `regress hsGPA ACT`

# %%
sec3_3_delta = sp.regress("hsGPA ~ ACT", data=gpa1)
b = ex3_1.params
delta = sec3_3_delta.params["ACT"]
print(f"simple regression slope          : {ex3_1_simple.params['ACT']:.6f}")
print(f"b_ACT + b_hsGPA * delta          : {b['ACT'] + b['hsGPA'] * delta:.6f}")

# %% [markdown]
# `ACT` and `hsGPA` are positively correlated and `hsGPA` raises college GPA, so
# leaving it out biases the `ACT` coefficient upward.
#
# ## Section 3.4 — The variance of the OLS estimators
#
# $\mathrm{Var}(\hat\beta_j) = \sigma^2 / [SST_j (1 - R_j^2)]$. Computing the
# standard error of `hsGPA` in Example 3.1 by hand:

# %%
n, k = ex3_1.nobs, 2
sigma2 = (ex3_1.residuals() ** 2).sum() / (n - k - 1)
sst_hs = ((gpa1["hsGPA"] - gpa1["hsGPA"].mean()) ** 2).sum()
r2_hs = sp.regress("hsGPA ~ ACT", data=gpa1).r2
se_hs = np.sqrt(sigma2 / (sst_hs * (1 - r2_hs)))
print(f"by hand  : {se_hs:.6f}")
print(f"StatsPAI : {ex3_1.std_errors['hsGPA']:.6f}")

# %% [markdown]
# $1/(1-R_j^2)$ is the variance inflation factor (Stata: `estat vif`):

# %%
print(sp.vif(crime1, ["pcnv", "avgsen", "ptime86", "qemp86"]))
