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
# # Chapter 14 — Uncertainty
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/uncertainty.html)),
# Chapter 14, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The do-file
# [`stata/ch14.do`](stata/ch14.do) computes the delta-method and sandwich
# numbers in Stata 18; [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(Y ~ X + Z)`, `hypotheses(mod, "log(b2) = 0")` | `sp.regress`, `sp.hypotheses(mod, "log(b2) = 0")` | `regress`, `nlcom log(_b[X])` |
# | `hypotheses(mod, "b2 - b3 = 0")` | `sp.hypotheses(mod, "b2 - b3 = 0")` | `lincom X - Z` |
# | `sandwich::vcovHC(mod, type = "HC0")`, `avg_comparisons(mod, vcov = "HC0")` | `sp.regress(..., robust="hc0")`, `sp.avg_comparisons` | the sandwich in Mata |
# | `inferences(method = "boot")`, a bootstrap by hand | `sp.bootstrap(data, statistic, n_boot=1000, seed=...)` | not compared |
# | `inferences(method = "simulation")`, `mvtnorm::rmvnorm` | NumPy draws from N(b, V) | not compared |
# | `inferences(method = "conformal_split")` | the book's split conformal interval by hand, after `sp.regress` | not compared |
#
# **How the numbers compare with the book's.** Section 14.1 begins with a
# simulated sample of 100 observations drawn with R's random numbers; it is
# drawn once with NumPy in [`m2m_data.py`](m2m_data.py) and the do-file reads
# the same draws, so the numbers are close to the book's, not equal. The
# Thornton examples use the book's data and reproduce its numbers.
#
# **Not covered / not compared.**
#
# - The bootstrap, simulation-based intervals, the coverage simulation and
#   the split conformal interval are random: each program draws its own
#   numbers. They are run in Python only.
# - `inferences(method = "conformal_cv+")` (cross-validation+ conformal
#   intervals) and the conformal prediction sets of a multinomial logit
#   (`conformal_score = "softmax"`): StatsPAI's `sp.conformal_regression`
#   offers split, jackknife+ and full conformal intervals for least squares,
#   not CV+ or classification sets; `inferences()` itself has no counterpart.
#
# Original code for this chapter: [`uncertainty.R`](original/r/uncertainty.R)
# (the online edition prints no Python for this chapter)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from m2m_data import draws_delta, read
from m2mfit import nums, tab

# %% [markdown]
# ## 14.1.1 — Univariate delta method
#
# The standard error of log(b2) is sqrt(V / b2²).

# %%
sim = draws_delta()
mod = sp.regress("Y ~ X + Z", data=sim)
sec14_1_lm = mod
b2 = mod.params["X"]
v = np.asarray(mod.vcov())[1, 1]
sec14_1_1_byhand = nums(b2=b2, v=v, logb2=np.log(b2), se_log=np.sqrt(v / b2 ** 2))
print(sec14_1_1_byhand.params)
sec14_1_1_log = tab(sp.hypotheses(mod, "log(b2) = 0"))
print(sp.hypotheses(mod, "log(b2) = 0"))

# %% [markdown]
# ## 14.1.2 — Multivariate delta method
#
# The difference b2 - b3 and its standard error sqrt(J' V J), J = (0, 1, -1).

# %%
b = mod.params.to_numpy()
V = np.asarray(mod.vcov())
J = np.array([0, 1, -1])
sec14_1_2_byhand = nums(diff=b[1] - b[2], se=np.sqrt(J @ V @ J))
print(V)
print(sec14_1_2_byhand.params)
sec14_1_2_diff = tab(sp.hypotheses(mod, "b2 - b3 = 0"))
print(sp.hypotheses(mod, "b2 - b3 = 0"))

# %% [markdown]
# ## 14.1.3 — Robust standard errors
#
# The classical and the heteroskedasticity-consistent (HC0) variance of the
# difference in means, by hand and with StatsPAI.

# %%
dat = read("thornton").dropna(subset=["incentive", "outcome"])
mod = sp.regress("outcome ~ incentive", data=dat)
sec14_1_3_ols = mod
X = np.column_stack([np.ones(len(dat)), dat["incentive"].to_numpy()])
Y = dat["outcome"].to_numpy()
print(np.linalg.solve(X.T @ X, X.T @ Y))
e = Y - X @ mod.params.to_numpy()
bread = np.linalg.inv(X.T @ X)
var_e = ((e - e.mean()) ** 2).sum() / (len(Y) - 2)
print(bread @ (var_e * X.T @ X) @ bread, np.asarray(mod.vcov()), sep="\n")
V0 = bread @ (X.T * e ** 2) @ X @ bread
mod_hc0 = sp.regress("outcome ~ incentive", data=dat, robust="hc0")
sec14_1_3_hc0 = mod_hc0
print(V0, np.asarray(mod_hc0.vcov()), sep="\n")
sec14_1_3_hc0_ame = tab(sp.avg_comparisons(mod_hc0, "incentive"))
print(sp.avg_comparisons(mod_hc0, "incentive"))

# %% [markdown]
# ## 14.2 — Bootstrap (not compared)
#
# The difference between the two older age groups, resampled 1,000 times.
# The percentile interval depends on the draws.

# %%
dat = read("thornton")
mod = sp.regress("outcome ~ C(agecat) - 1", data=dat)
print(mod.params.iloc[2] - mod.params.iloc[1])
boot = sp.bootstrap(dat, lambda d: (lambda m: m.params.iloc[2] - m.params.iloc[1])(
    sp.regress("outcome ~ C(agecat) - 1", data=d)), n_boot=1000, seed=48103)
print(boot)

# %% [markdown]
# ## 14.3 — Simulation (not compared)
#
# Draw the coefficients from their estimated sampling distribution and take
# quantiles of b3 - b2.

# %%
rng = np.random.default_rng(48103)
draws = rng.multivariate_normal(mod.params.to_numpy(), np.asarray(mod.vcov()), size=1000)
print(np.quantile(draws[:, 2] - draws[:, 1], [0.025, 0.975]))

# %% [markdown]
# ## 14.4 — Conformal prediction (not compared)
#
# Confidence intervals cover the mean, not new observations: a small
# simulation of an intercept-only model.

# %%
def simulation(rng):
    y_train = rng.normal(3.141593, size=25)
    y_test = rng.normal(3.141593, size=25)
    train = pd.DataFrame({"y": y_train})
    m = sp.regress("y ~ 1", data=train)
    p = sp.predictions(m, newdata=train, conf_level=0.90)
    lo, hi = p["conf_low"].to_numpy(), p["conf_high"].to_numpy()
    return [np.mean((lo < 3.141593) & (hi > 3.141593)), np.mean((lo < y_test) & (hi > y_test))]


rng = np.random.default_rng(48103)
coverage = np.mean([simulation(rng) for _ in range(200)], axis=0)
print(dict(zip(["Mean coverage", "Out-of-sample coverage"], coverage.round(3))))

# %% [markdown]
# ### 14.4.1 — Split conformal interval for a numeric outcome
#
# Military personnel: rank on grade, branch, gender and race, fitted on a
# random third of the data; the 95% quantile of the absolute residuals in a
# calibration third gives the width of the prediction interval in the test
# third.

# %%
mil = read("military")
rng = np.random.default_rng(48103)
idx = rng.choice(["train", "calibration", "test"], size=len(mil))
train, calib, test = (mil[idx == k] for k in ("train", "calibration", "test"))
mod = sp.regress("rank ~ C(grade) + C(branch) + C(gender) + C(race)", data=train)
yhat_calib = sp.predictions(mod, newdata=calib, vcov=False)["estimate"].to_numpy()
resid_calib = np.abs(calib["rank"].to_numpy() - yhat_calib)
q95 = np.quantile(resid_calib, 0.95)
d = resid_calib[resid_calib > q95].min()
yhat_test = sp.predictions(mod, newdata=test, vcov=False)["estimate"].to_numpy()
covered = (test["rank"].to_numpy() > yhat_test - d) & (test["rank"].to_numpy() < yhat_test + d)
print("half-width", d, "coverage", covered.mean())
