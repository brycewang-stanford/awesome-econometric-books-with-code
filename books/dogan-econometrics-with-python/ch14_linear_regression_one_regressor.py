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
# # Chapter 14 — Linear Regression with One Regressor
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*,
# [Chapter 14](https://osmdogan.github.io/Python_Book/Chapter4-LinearRegressionOneRegressor.html)
# (Stock and Watson, Chapter 4): test scores and the student–teacher ratio
# in 420 California school districts, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch14.do`](stata/ch14.do).
#
# The book fits the model twice, with `smf.ols` (a formula) and `sm.OLS`
# (a design matrix with a constant column); both give the same numbers, so
# the second fit is not repeated here.
#
# Original code for this chapter:
# [`Chapter4-LinearRegressionOneRegressor.qmd`](original/Chapter4-LinearRegressionOneRegressor.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from dg_data import CACHE, read
from dgfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Estimating the relationship between test scores and the student–teacher ratio
#
# ### Data

# %%
# Stata: import delimited caschool.csv, asdouble
CAschool = read("caschool.csv")
print(CAschool.columns.tolist())

# Stata: summarize str testscr, detail
# (the book's describe() uses linear interpolation for the quartiles; Stata's
# rule is percentile_method="stata", which the parity check uses)
print(sp.sumstats(CAschool, vars=["str", "testscr"], output="numeric",
                  stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"]))
sec14_1_summ = summ(CAschool, ["str", "testscr"])

# %%
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(CAschool["str"], CAschool.testscr, color="steelblue", s=15)
ax.set(xlabel="STR", ylabel="Test Score")
plt.show()

# %% [markdown]
# ### Estimation results

# %%
# Stata: regress testscr str
sec14_2_ols = sp.regress("testscr ~ str", data=CAschool)
print(sec14_2_ols.summary())
print("N =", sec14_2_ols.nobs)
print(sec14_2_ols.params)

# %%
# Stata: predict e, resid / predict yhat, xb (first five rows)
resid = np.asarray(sec14_2_ols.residuals())
fitted = np.asarray(sec14_2_ols.fitted_values())
sec14_2_resid = scalars(**{f"e{i + 1}": resid[i] for i in range(5)})
sec14_2_fitted = scalars(**{f"yhat{i + 1}": fitted[i] for i in range(5)})
print(pd.DataFrame({"residual": resid[:5], "fitted": fitted[:5]}))

# %%
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(CAschool["str"], CAschool.testscr, color="black", alpha=0.7, s=15, label="Data Points")
ax.plot(CAschool["str"], fitted, color="steelblue", linewidth=1, label="Fitted Line")
ax.set(xlabel="Student-teacher ratio", ylabel="Test score")
ax.legend(frameon=False)
plt.show()

# %% [markdown]
# ## Measures of fit and prediction accuracy
#
# $R^2$ and the standard error of the regression,
# $SER = \sqrt{SSR/(n-2)}$ (Stata's `e(rmse)`).

# %%
n = sec14_2_ols.nobs
ser = np.sqrt((resid ** 2).sum() / sec14_2_ols.df_resid)
sec14_3_fit = scalars(r2=sec14_2_ols.r2, ser=ser)
print(pd.Series({"R^2": sec14_2_ols.r2, "SER": ser}).round(2))

fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(CAschool["str"], CAschool.testscr, color="black", alpha=0.7, s=15)
ax.plot(CAschool["str"], fitted, color="steelblue", linewidth=1, label=r"$\hat{Y}$")
ax.plot(CAschool["str"], fitted + ser, color="red", linewidth=1, label=r"$\hat{Y}+s_{\hat{u}}$")
ax.plot(CAschool["str"], fitted - ser, color="green", linewidth=1, label=r"$\hat{Y}-s_{\hat{u}}$")
ax.set(xlabel="Student-teacher ratio", ylabel="Test score")
ax.legend(frameon=False)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## The least squares assumptions
#
# The zero-conditional-mean assumption: $u$ drawn independently of $X$ (left)
# and with a mean that rises with $X$ (right). An illustration only; the
# book draws it with seaborn, here with matplotlib.

# %%
def generate_data(seed, size, zero_conditional_mean=True):
    np.random.seed(seed)
    x = np.random.randint(low=-4, high=5, size=size)
    u = np.random.normal(size=size)
    if not zero_conditional_mean:
        u = u + 0.5 * x
    return pd.DataFrame({"x": x, "u": u})


fig, axs = plt.subplots(1, 2, figsize=(9, 4), sharey=True)
for ax, holds in zip(axs, [True, False]):
    df = generate_data(45, 2000, holds)
    levels = sorted(df.x.unique())
    ax.boxplot([df.u[df.x == v] for v in levels], orientation="horizontal", tick_labels=levels, widths=0.6)
    ax.set(xlabel="u", ylabel="X", xlim=(-5, 5),
           title="assumption holds" if holds else "assumption does not hold")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Asymptotic distributions of the OLS estimators
#
# The book draws a population of 5,000 from $Y = 1.5 + 3X + u$ and takes
# 1,000 samples (with replacement) of size 50, 100, 200 and 500. The draws
# below follow the book's seed and calls exactly, so the histograms are the
# book's. The population and the row indices of every sample are written to
# the data cache, where the Stata run reads them; the parity check compares
# the mean and standard deviation of the 1,000 estimates for each $n$.

# %%
np.random.seed(45)
reps, sizes, N = 1000, [50, 100, 200, 500], 5000
X = np.random.normal(size=N)
Y = 1.5 + 3 * X + np.random.normal(size=N)
population = pd.DataFrame({"X": X, "Y": Y})
population.rename_axis("idx").reset_index().assign(idx=lambda d: d.idx + 1).to_csv(
    SIM / "ch14_population.csv", index=False, float_format="%.17g")

draws, estimates = [], {}
for size in sizes:
    fit = np.zeros((reps, 2))
    for i in range(reps):
        sample = population.sample(size, replace=True)
        # Stata: regress Y X (inside mcrun14, one replication at a time)
        fit[i] = sp.regress("Y ~ X", data=sample).params[["Intercept", "X"]].to_numpy()
        draws.append(pd.DataFrame({"n": size, "rep": i + 1, "idx": sample.index + 1}))
    estimates[size] = fit
pd.concat(draws).to_csv(SIM / "ch14_draws.csv", index=False)

for size in sizes:
    b = estimates[size]
    globals()[f"sec14_5_sim_n{size}"] = scalars(
        mean_b0=b[:, 0].mean(), sd_b0=b[:, 0].std(ddof=1),
        mean_b1=b[:, 1].mean(), sd_b1=b[:, 1].std(ddof=1))

fig, axs = plt.subplots(2, 2, figsize=(7.5, 5.5))
for ax, size in zip(axs.flatten(), sizes):
    ax.hist(estimates[size][:, 1], bins=30, density=True, alpha=0.6, color="steelblue", edgecolor="black")
    ax.set(xlim=(2.6, 3.4), title=f"n = {size}", xlabel=r"$\hat{\beta}_1$")
plt.tight_layout()
plt.show()
print(pd.DataFrame({size: {"mean b1": b[:, 1].mean(), "sd b1": b[:, 1].std(ddof=1)}
                    for size, b in estimates.items()}).round(4))
