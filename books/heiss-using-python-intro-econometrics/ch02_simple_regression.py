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
# # Chapter 2 — The simple regression model
#
# Heiss and Brunner, *Using Python for Introductory Econometrics* (2nd ed.),
# Chapter 2, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# The book fits every regression with `statsmodels.formula.api.ols`; here
# `sp.regress` takes the same formula (`np.log(...)` works inside it) and
# returns coefficients, standard errors, fitted values and residuals.
#
# Original code for this chapter: [`02/`](original/02/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from hp_data import data, save_draws
from hpfit import ols_slr, scalars, vector

# %% [markdown]
# ## 2.1 Simple OLS regression
#
# ### `Example-2-3.py` — CEO salary and return on equity, by hand
#
# $\hat\beta_1 = \widehat{\mathrm{Cov}}(x,y)/\widehat{\mathrm{Var}}(x)$ and
# $\hat\beta_0 = \bar y - \hat\beta_1 \bar x$.
#
# Stata: `correlate salary roe, covariance`, `summarize`.

# %%
ceosal1 = data("ceosal1")
x, y = ceosal1["roe"], ceosal1["salary"]
b1 = np.cov(x, y)[1, 0] / np.var(x, ddof=1)
b0 = np.mean(y) - b1 * np.mean(x)
ex2_3_manual = scalars(b1=b1, b0=b0)
print(f"b1: {b1}\nb0: {b0}")

# %% [markdown]
# ### `Example-2-3-2.py`, `Example-2-3-3.py` — the same with `sp.regress`
#
# Stata: `regress salary roe`.

# %%
ex2_3 = sp.regress("salary ~ roe", data=ceosal1)
print(ex2_3.params)

plt.plot(ceosal1["roe"], ceosal1["salary"], color="grey", marker="o", linestyle="")
xr = np.linspace(ceosal1["roe"].min(), ceosal1["roe"].max())
plt.plot(xr, ex2_3.params["Intercept"] + ex2_3.params["roe"] * xr, color="black")
plt.xlabel("roe")
plt.ylabel("salary")
plt.show()

# %% [markdown]
# ### `Example-2-4.py` — wage and education; `Example-2-5.py` — voting outcomes and campaign expenditures
#
# Stata: `regress wage educ`; `regress voteA shareA`.

# %%
wage1 = data("wage1")
ex2_4 = sp.regress("wage ~ educ", data=wage1)
vote1 = data("vote1")
ex2_5 = sp.regress("voteA ~ shareA", data=vote1)
print(sp.regtable(ex2_4, ex2_5))

# %% [markdown]
# ## 2.2 Coefficients, fitted values, and residuals
#
# ### `Example-2-6.py` — fitted values and residuals of the first 15 CEOs
#
# Stata: `predict salary_hat, xb`, `predict u_hat, residuals`.

# %%
salary_hat = ex2_3.fitted_values()
u_hat = ex2_3.residuals()
table = pd.DataFrame({"roe": ceosal1["roe"], "salary": ceosal1["salary"],
                      "salary_hat": salary_hat, "u_hat": u_hat})
print(table.head(15))
ex2_6 = scalars(**{f"salary_hat{i + 1}": v for i, v in enumerate(np.asarray(salary_hat)[:15])},
                **{f"u_hat{i + 1}": v for i, v in enumerate(np.asarray(u_hat)[:15])})

# %% [markdown]
# ### `Example-2-7.py` — wage and education: algebraic properties of OLS
#
# The residuals have mean zero and are uncorrelated with `educ`, and the
# regression line passes through the means. (The first two are zero up to
# rounding error, about 1e-15, and are printed but not compared.)

# %%
b = ex2_4.params
u_hat = ex2_4.residuals()
print(f"u_hat_mean: {np.mean(u_hat)}")
print(f"educ_u_cov: {np.cov(wage1['educ'], u_hat)[1, 0]}")
wage_pred = b["Intercept"] + b["educ"] * np.mean(wage1["educ"])
ex2_7 = scalars(wage_pred=wage_pred, wage_mean=np.mean(wage1["wage"]))
print(ex2_7.params)

# %% [markdown]
# ### `Example-2-8.py` — CEO salary: three ways to compute R²
#
# Stata: `display e(r2)`, and the variances of the fitted values and residuals.

# %%
sal = ceosal1["salary"]
sal_hat, u_hat = ex2_3.fitted_values(), ex2_3.residuals()
ex2_8 = scalars(R2_a=np.var(sal_hat, ddof=1) / np.var(sal, ddof=1),
                R2_b=1 - np.var(u_hat, ddof=1) / np.var(sal, ddof=1),
                R2_c=np.corrcoef(sal, sal_hat)[1, 0] ** 2,
                R2=ex2_3.r2)
print(ex2_8.params)

# %% [markdown]
# ### `Example-2-9.py` — voting outcomes: the full regression output
#
# Stata: `regress voteA shareA`.

# %%
ex2_9 = sp.regress("voteA ~ shareA", data=vote1)
print(ex2_9.summary())
print(pd.DataFrame({"b": ex2_9.params, "se": ex2_9.std_errors, "t": ex2_9.tvalues,
                    "pval": ex2_9.pvalues}).round(4))

# %% [markdown]
# ## 2.4 Logarithmic forms
#
# ### `Example-2-10.py` — a log wage equation; `Example-2-11.py` — CEO salary and firm sales
#
# Stata: `regress lwage educ`; `regress lsalary lsales`.

# %%
ex2_10 = sp.regress("np.log(wage) ~ educ", data=wage1)
ex2_11 = sp.regress("np.log(salary) ~ np.log(sales)", data=ceosal1)
print(sp.regtable(ex2_10, ex2_11))

# %% [markdown]
# ## 2.5 Regression through the origin and on a constant
#
# ### `SLR-Origin-Const.py`
#
# Stata: `regress salary roe`, `regress salary roe, noconstant`, `regress salary`.

# %%
sec2_1_full = sp.regress("salary ~ roe", data=ceosal1)
sec2_1_origin = sp.regress("salary ~ 0 + roe", data=ceosal1)
sec2_1_const = sp.regress("salary ~ 1", data=ceosal1)
sec2_1_sal_mean = float(np.mean(ceosal1["salary"]))
print(sec2_1_full.params, sec2_1_origin.params, sec2_1_const.params, sec2_1_sal_mean, sep="\n")

# %%
plt.plot(ceosal1["roe"], ceosal1["salary"], color="grey", marker="o", linestyle="")
plt.plot(xr, sec2_1_full.params["Intercept"] + sec2_1_full.params["roe"] * xr,
         color="black", label="full")
plt.plot(xr, sec2_1_origin.params["roe"] * xr, color="black", linestyle=":",
         label="through origin")
plt.plot(xr, np.full_like(xr, sec2_1_const.params["Intercept"]), color="black",
         linestyle="-.", label="const only")
plt.legend()
plt.show()

# %% [markdown]
# ## 2.6 Expected values, variances, and standard errors
#
# ### `Example-2-12.py` — student math performance and the school lunch program
#
# The standard error of the regression and the standard errors of the
# coefficients by hand (the book's names `b1_se` and `b0_se`: the first is
# the formula of the intercept's standard error, the second the slope's),
# then with `sp.regress`.
#
# Stata: `regress math10 lnchprg`.

# %%
meap93 = data("meap93")
ex2_12 = sp.regress("math10 ~ lnchprg", data=meap93)
n = ex2_12.nobs
SER = np.sqrt(np.var(ex2_12.residuals(), ddof=1)) * np.sqrt((n - 1) / (n - 2))
lnchprg_var = np.var(meap93["lnchprg"], ddof=1)
b1_se = SER / (np.sqrt(lnchprg_var) * np.sqrt(n - 1)) * np.sqrt(np.mean(meap93["lnchprg"] ** 2))
b0_se = SER / (np.sqrt(lnchprg_var) * np.sqrt(n - 1))
ex2_12_manual = scalars(SER=SER, b1_se=b1_se, b0_se=b0_se)
print(ex2_12_manual.params)
print(ex2_12.summary())

# %% [markdown]
# ## 2.7 Monte Carlo simulations
#
# The draws are the book's (same seeds, same order) and are saved for the
# Stata run, which repeats the calculations on them. A replication is a
# simple regression; over 10,000 replications the scripts below use its
# closed form (`ols_slr`), which gives the same numbers as `sp.regress` on
# each replication, as the first replication shows.
#
# ### `SLR-Sim-Sample.py` — one sample from the population $y = 1 + 0.5x + u$
#
# Stata: `regress y x` on the saved draws.

# %%
np.random.seed(1234567)
n, beta0, beta1, su = 1000, 1, 0.5, 2
x = stats.norm.rvs(4, 1, size=n)
u = stats.norm.rvs(0, su, size=n)
y = beta0 + beta1 * x + u
save_draws("ch02_sample", x, u)
sim = pd.DataFrame({"y": y, "x": x})
sec2_2_sim_sample = sp.regress("y ~ x", data=sim)
sec2_2_sim_moments = scalars(x_sq_mean=np.mean(x ** 2), x_var=np.sum((x - np.mean(x)) ** 2))
print(sec2_2_sim_sample.params, sec2_2_sim_moments.params, sep="\n")

x_range = np.linspace(0, 8, num=100)
plt.ylim([-2, 10])
plt.plot(x, y, color="lightgrey", marker="o", linestyle="")
plt.plot(x_range, beta0 + beta1 * x_range, color="black", linewidth=2, label="pop. regr. fct.")
plt.plot(x_range, sec2_2_sim_sample.params["Intercept"] + sec2_2_sim_sample.params["x"] * x_range,
         color="grey", linewidth=2, label="OLS regr. fct.")
plt.legend()
plt.show()

# %% [markdown]
# ### `SLR-Sim-Model.py` — 10,000 samples: unbiasedness of OLS
#
# A new sample of `x` and `u` in every replication. The book's script
# stores the estimates; their means and variances follow.

# %%
r, ex, sx = 10000, 4, 1
np.random.seed(1234567)
X = np.empty((r, n))
U = np.empty((r, n))
for i in range(r):
    X[i] = stats.norm.rvs(ex, sx, size=n)
    U[i] = stats.norm.rvs(0, su, size=n)
save_draws("ch02_model", np.stack([X, U], axis=1))  # per replication: x then u
b0, b1 = ols_slr(beta0 + beta1 * X + U, X)
print(sp.regress("y ~ x", data=pd.DataFrame({"y": beta0 + beta1 * X[0] + U[0], "x": X[0]})).params)
print("closed form, replication 1:", b0[0], b1[0])
sec2_3_sim_model = scalars(b0_mean=np.mean(b0), b1_mean=np.mean(b1),
                           b0_var=np.var(b0, ddof=1), b1_var=np.var(b1, ddof=1))
print(sec2_3_sim_model.params)

# %% [markdown]
# ### `SLR-Sim-Model-Condx.py` — the same, conditional on one sample of `x`

# %%
np.random.seed(1234567)
x = stats.norm.rvs(4, 1, size=n)
U = np.empty((r, n))
for i in range(r):
    U[i] = stats.norm.rvs(0, su, size=n)
save_draws("ch02_condx", x, U)
b0, b1 = ols_slr(beta0 + beta1 * x + U, x)
sec2_4_sim_condx = scalars(b0_mean=np.mean(b0), b1_mean=np.mean(b1),
                           b0_var=np.var(b0, ddof=1), b1_var=np.var(b1, ddof=1))
print(sec2_4_sim_condx.params)

# %%
plt.ylim([0, 6])
plt.plot(x_range, beta0 + beta1 * x_range, color="black", linewidth=2, label="Population")
for i in range(10):
    plt.plot(x_range, b0[i] + b1[i] * x_range, color="grey", linewidth=0.5,
             label="OLS regressions" if i == 0 else None)
plt.legend()
plt.show()

# %% [markdown]
# ### `SLR-Sim-Model-ViolSLR4.py` — violating SLR.4: $E(u|x) = (x - 4)/5$
#
# OLS is biased: the slope converges to $0.5 + 1/5 = 0.7$.

# %%
np.random.seed(1234567)
x = stats.norm.rvs(4, 1, size=n)
U = np.empty((r, n))
for i in range(r):
    U[i] = stats.norm.rvs(np.array((x - 4) / 5), su, size=n)
save_draws("ch02_viol4", x, U)
b0, b1 = ols_slr(beta0 + beta1 * x + U, x)
sec2_5_sim_viol4 = scalars(b0_mean=np.mean(b0), b1_mean=np.mean(b1),
                           b0_var=np.var(b0, ddof=1), b1_var=np.var(b1, ddof=1))
print(sec2_5_sim_viol4.params)

# %% [markdown]
# ### `SLR-Sim-Model-ViolSLR5.py` — violating SLR.5: $\mathrm{Var}(u|x) = 4 e^{x - 4.5}$
#
# OLS stays unbiased; its variance differs from the homoskedastic formula.

# %%
np.random.seed(1234567)
x = stats.norm.rvs(4, 1, size=n)
U = np.empty((r, n))
u_sd = np.sqrt(np.array(4 / np.exp(4.5) * np.exp(x)))
for i in range(r):
    U[i] = stats.norm.rvs(0, u_sd, size=n)
save_draws("ch02_viol5", x, U)
b0, b1 = ols_slr(beta0 + beta1 * x + U, x)
sec2_6_sim_viol5 = scalars(b0_mean=np.mean(b0), b1_mean=np.mean(b1),
                           b0_var=np.var(b0, ddof=1), b1_var=np.var(b1, ddof=1))
print(sec2_6_sim_viol5.params)

# %% [markdown]
# ### `SLR-Sim-Model-tests.py` — conditional and unconditional variances, n = 10
#
# $y = 1 + 2x + u$ with $\sigma_u = 0.2$: the unconditional replications
# draw a new `x` each time, the conditional ones keep one sample `xc`. The
# theoretical variances follow Wooldridge's formulas with
# $E(x^2) = \sigma_x^2 + \mu_x^2$.

# %%
np.random.seed(123456)
n, r, beta0, beta1, su, sx, ex = 10, 10000, 1, 2, 0.2, 1, 5
xc = stats.norm.rvs(ex, sx, size=n)
X = np.empty((r, n))
U = np.empty((r, n))
for i in range(r):
    X[i] = stats.norm.rvs(ex, sx, size=n)
    U[i] = stats.norm.rvs(0, su, size=n)
save_draws("ch02_tests", xc, np.stack([X, U], axis=1))
b0_uc, b1_uc = ols_slr(beta0 + beta1 * X + U, X)
b0_c, b1_c = ols_slr(beta0 + beta1 * xc + U, xc)
sec2_7_sim_tests = scalars(b0_uc_mean=np.mean(b0_uc), b0_c_mean=np.mean(b0_c),
                           b1_uc_mean=np.mean(b1_uc), b1_c_mean=np.mean(b1_c),
                           b0_uc_var=np.var(b0_uc, ddof=1), b0_c_var=np.var(b0_c, ddof=1),
                           b1_uc_var=np.var(b1_uc, ddof=1), b1_c_var=np.var(b1_c, ddof=1))
print(sec2_7_sim_tests.params)
print("theory: Var(b0) =", 1 / (n - 1) * su ** 2 / sx ** 2 * (sx ** 2 + ex ** 2),
      " Var(b1) =", 1 / (n - 1) * su ** 2 / sx ** 2)
