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
# # Chapter 8 — Instrumental Variables
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 8](https://matheusfacure.github.io/python-causality-handbook/08-Instrumental-Variables.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# Angrist and Krueger (1991): quarter of birth as an instrument for years of
# schooling. The book's `IV2SLS` from `linearmodels` reports
# heteroskedasticity-robust standard errors without a small-sample factor
# (HC0) by default; that is `sp.ivreg(..., robust="hc0")` and Stata's
# `ivregress 2sls ..., vce(robust)`.
#
# Original code for this chapter:
# [`08-Instrumental-Variables.ipynb`](original/causal-inference-for-the-brave-and-true/08-Instrumental-Variables.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read, save_sim
from fbfit import Fit, scalars

# %%
data = read("ak91.csv")
print(data.head())

group_data = (data.groupby(["year_of_birth", "quarter_of_birth"])
              [["log_wage", "years_of_schooling"]].mean().reset_index()
              .assign(time_of_birth=lambda d: d["year_of_birth"] + d["quarter_of_birth"] / 4))

fig, axs = plt.subplots(2, 1, figsize=(15, 10))
for ax, col, title in ((axs[0], "years_of_schooling", "Years of Education by Quarter of Birth (first stage)"),
                       (axs[1], "log_wage", "Average Weekly Wage by Quarter of Birth (reduced form)")):
    ax.plot(group_data["time_of_birth"], group_data[col], zorder=-1)
    for q in range(1, 5):
        sub = group_data.query(f"quarter_of_birth=={q}")
        ax.scatter(sub["time_of_birth"], sub[col], marker="s", s=200, c=f"C{q}")
        ax.scatter(sub["time_of_birth"], sub[col], marker=f"${q}$", s=100, c="white")
    ax.set_title(title)
plt.show()

# %% [markdown]
# ## First stage and reduced form
#
# ```stata
# gen q4 = quarter_of_birth == 4
# regress years_of_schooling i.year_of_birth i.state_of_birth q4
# regress log_wage i.year_of_birth i.state_of_birth q4
# ```

# %%
factor_data = data.assign(**{f"q{int(q)}": (data["quarter_of_birth"] == q).astype(int)
                             for q in sorted(data["quarter_of_birth"].unique())})
fe = "C(year_of_birth) + C(state_of_birth)"
ex8_1 = sp.regress(f"years_of_schooling ~ {fe} + q4", data=factor_data)
print("q4 parameter estimate:", ex8_1.params["q4"], " p-value:", ex8_1.pvalues["q4"])
ex8_2 = sp.regress(f"log_wage ~ {fe} + q4", data=factor_data)
print("q4 parameter estimate:", ex8_2.params["q4"], " p-value:", ex8_2.pvalues["q4"])

# %% [markdown]
# The Wald estimator, reduced form over first stage, and the same number
# from a regression on the first-stage fitted values (two-stage least
# squares by hand; its standard errors are not the 2SLS ones).
#
# ```stata
# display _b[q4] / first-stage _b[q4]
# predict years_of_schooling_fitted     // after the first stage
# regress log_wage i.year_of_birth i.state_of_birth years_of_schooling_fitted
# ```

# %%
ex8_3 = scalars(wald=ex8_2.params["q4"] / ex8_1.params["q4"])
print(ex8_3.params)
ex8_4 = sp.regress(f"log_wage ~ {fe} + years_of_schooling_fitted",
                   data=factor_data.assign(years_of_schooling_fitted=ex8_1.fitted_values()))
print(ex8_4.params["years_of_schooling_fitted"])

# %% [markdown]
# ## Instrumental variables with `sp.ivreg`
#
# ```stata
# ivregress 2sls log_wage i.year_of_birth i.state_of_birth (years_of_schooling = q4), vce(robust)
# ivregress 2sls log_wage i.year_of_birth i.state_of_birth (years_of_schooling = q1 q2 q3), vce(robust)
# ```


# %%
def parse(model, exog="years_of_schooling"):
    param, se = model.params[exog], model.std_errors[exog]
    print(f"Parameter: {param}")
    print(f"SE: {se}")
    print(f"95 CI: {(-1.96 * se + param, 1.96 * se + param)}")
    print(f"P-value: {model.pvalues[exog]}")


def endog_last(r, endog="years_of_schooling"):
    """The coefficients with the instrumented regressor last, as Stata lists
    them here (StatsPAI after 1.47.0 puts it right after the constant)."""
    idx = [t for t in r.params.index if t != endog] + [endog]
    return Fit(pd.Series(r.params)[idx], pd.Series(r.std_errors)[idx], int(r.nobs))


iv_q4 = sp.ivreg(f"log_wage ~ {fe} + (years_of_schooling ~ q4)", data=factor_data, robust="hc0")
parse(iv_q4)
ex8_5 = endog_last(iv_q4)
iv_q123 = sp.ivreg(f"log_wage ~ {fe} + (years_of_schooling ~ q1 + q2 + q3)", data=factor_data, robust="hc0")
parse(iv_q123)
ex8_6 = endog_last(iv_q123)

# %% [markdown]
# OLS for comparison, with the same HC0 standard errors (`IV2SLS` without
# an endogenous variable). Stata's `regress, vce(robust)` multiplies by
# n/(n − k); the do-file takes that factor out.
#
# ```stata
# regress log_wage i.state_of_birth i.year_of_birth i.quarter_of_birth years_of_schooling, vce(robust)
# ```
#
# StatsPAI, like patsy, lists the formula's factor terms before
# `years_of_schooling`; the do-file lists them in that order.

# %%
ex8_7 = sp.regress("log_wage ~ years_of_schooling + C(state_of_birth) + C(year_of_birth) + C(quarter_of_birth)",
                   data=data, robust="hc0")
parse(ex8_7)

# %% [markdown]
# ## Weak instruments
#
# Fifty instruments, each the treatment plus noise of increasing variance.
# The draws are written to the data cache for the do-file.
#
# ```stata
# forvalues z = 0/49 {
#     ivregress 2sls Y X (T = Z_`z'), vce(robust)
# }
# ```

# %%
np.random.seed(12)
n = 10000
X = np.random.normal(0, 2, n)  # observable variable
U = np.random.normal(0, 2, n)  # unobservable (omitted) variable
T = np.random.normal(1 + 0.5 * U, 5, n)  # treatment
Y = np.random.normal(2 + X - 0.5 * U + 2 * T, 5, n)  # outcome

stddevs = np.linspace(0.1, 100, 50)
Zs = {f"Z_{z}": np.random.normal(T, s, n) for z, s in enumerate(stddevs)}
# the book's formula picks X up from the notebook's namespace; here it is a column
sim_data = pd.DataFrame(dict(U=U, T=T, Y=Y, X=X)).assign(**Zs)
save_sim(sim_data, "ch08_weak_iv.csv")

corr = sim_data.corr()["T"][lambda d: d.index.str.startswith("Z")]
print(corr.head())

se, ate = [], []
for z in range(len(Zs)):
    iv = sp.ivreg(f"Y ~ X + (T ~ Z_{z})", data=sim_data, robust="hc0")
    se.append(iv.std_errors["T"])
    ate.append(iv.params["T"])
names = [f"z{z}" for z in range(len(Zs))]
ex8_8 = Fit(pd.Series(ate, index=names), pd.Series(se, index=names))
ex8_8_corr = scalars(**{f"z{z}": c for z, c in enumerate(corr)})

# %%
plot_data = pd.DataFrame(dict(se=se, ate=ate, corr=corr.values)).sort_values(by="corr")
plt.scatter(plot_data["corr"], plot_data["se"])
plt.xlabel("Corr(Z, T)")
plt.ylabel("IV Standard Error")
plt.title("Variance of the IV Estimates by 1st Stage Strength")
plt.show()

plt.scatter(plot_data["corr"], plot_data["ate"])
plt.fill_between(plot_data["corr"], plot_data["ate"] + 1.96 * plot_data["se"],
                 plot_data["ate"] - 1.96 * plot_data["se"], alpha=.5)
plt.xlabel("Corr(Z, T)")
plt.ylabel(r"$\hat{ATE}$")
plt.title("IV ATE Estimates by 1st Stage Strength")
plt.show()
