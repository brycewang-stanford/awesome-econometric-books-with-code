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
# # Chapter 3 — The two-way error component regression model
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 3,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch03.do`](stata/ch03.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtreg y x i.year, fe` | `sp.panel(d, "y ~ x + C(year)", entity=i, time=t, method="fe")` |
# | (two-way within transformation) | `sp.panel(d, "y ~ x", entity=i, time=t, method="twoway")` |
# | `regress y x i.firm i.year` + `testparm` | `sp.regress("y ~ x + C(firm) + C(year)", data=d).test(...)` |
#
# **Two-way random effects by ML.** The ML column of Table 3.1 is a linear
# mixed model with crossed firm and year effects: Stata's `mixed` with
# `|| _all: R.firm || year:`, `sp.mixed(..., crossed=True)`.
#
# **Not covered.** The other two-way random effects estimators of Table
# 3.1 (Wallace–Hussain, Amemiya, Swamy–Arora, Nerlove): Stata's `xtreg`
# fits no two-way random effects model, so there is no reference to
# check. StatsPAI 1.48.0 fits them on a balanced panel
# (`sp.panel(method="re", effect="twoways", random_method=...)`, plm's
# formulas). Negash's Chapter 3
# code repeats the one-way random effects fits of Chapter 2 under the
# two-way heading; they are in [Chapter 2](ch02_one_way.py).
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 681–884](original/negash-stata/baltagi_panel_data_stata.txt#L681-L884)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import scalars

grunfeld = bd.grunfeld()

PARITY_NOTES = {"ex3_1_ml_var": "the likelihood is flat in the year variance (14.94, standard error 118): the two "
                                "programs stop at 14.9418 (StatsPAI) and 14.9352 (Stata, also with nrtolerance(1e-12) "
                                "ltolerance(1e-14)); the log likelihoods agree to 2e-12 relative, StatsPAI's 1.8e-9 "
                                "higher, and the coefficients and the other two variances to 1e-5"}

# %% [markdown]
# ## Table 3.1 — Two-way within estimator, Grunfeld's data
#
# ```stata
# xtreg invest value cap i.year, fe
# testparm i.year
# ```

# %%
ex3_1_fe = sp.panel(grunfeld, "invest ~ value + cap + C(year)", entity="firm", time="year",
                    method="fe")
years = [k for k in ex3_1_fe.params.index if "year" in k]     # year[1936] or C(year)[T.1936]
ex3_1_year_F = ex3_1_fe.test(" = ".join(years) + " = 0")["statistic"]
print(ex3_1_fe.summary())
print("F test of the year effects:", ex3_1_year_F)

# %% [markdown]
# The same slopes from the two-way within transformation, without the year
# dummies in the output:

# %%
ex3_1_twoway = sp.panel(grunfeld, "invest ~ value + cap", entity="firm", time="year",
                        method="twoway")
print(ex3_1_twoway.summary())

# %% [markdown]
# ## Table 3.1 — Two-way random effects by maximum likelihood
#
# Crossed random effects for firm and year (not part of Negash's code).
#
# ```stata
# mixed invest value cap || _all: R.firm || year:, mle
# ```

# %%
ex3_1_ml = sp.mixed(grunfeld, y="invest", x_fixed=["value", "cap"], group=["firm", "year"],
                    crossed=True, method="ml")
vc = ex3_1_ml.variance_components
ex3_1_ml_var = scalars(firm=vc["var(_cons|firm)"], year=vc["var(_cons|year)"], resid=vc["var(Residual)"])
ex3_1_ml_ll = ex3_1_ml.log_likelihood
print(ex3_1_ml.summary())

# %% [markdown]
# ## Tests of the firm and year effects (Section 4.2 of the book)
#
# F tests in the least squares dummy variable regression: firm and year
# effects jointly, and firm effects given the year effects.
#
# ```stata
# regress invest value cap i.firm i.year
# testparm i.firm i.year
# testparm i.firm
# ```

# %%
lsdv = sp.regress("invest ~ value + cap + C(firm) + C(year)", data=grunfeld)
both = [k for k in lsdv.params.index if "firm" in k or "year" in k]
firms = [k for k in both if "firm" in k]
ex3_1_joint_F = lsdv.test(" = ".join(both) + " = 0")["statistic"]
ex3_1_firm_F = lsdv.test(" = ".join(firms) + " = 0")["statistic"]
print(ex3_1_joint_F, ex3_1_firm_F)
