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
# # Chapter 5 — Multiple Regression Analysis: OLS Asymptotics
#
# Wooldridge, *Introductory Econometrics: A Modern Approach* (7th ed.), Chapter 5,
# re-estimated with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Each example lists the Stata command it replaces; the do-file
# [`stata/ch05.do`](stata/ch05.do) runs the same examples, and
# [`parity/PARITY.md`](parity/PARITY.md) compares the two number by number.
#
# Original code for this chapter:
# [`upfie/Python/05/`](original/upfie/Python/05/)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
import wooldridge as woo
from scipy import stats

# %% [markdown]
# ## Asymptotic normality of OLS: a simulation
#
# The errors below come from a centred $\chi^2_1$ distribution, far from normal.
# The OLS slope is still approximately normal once $n$ is moderate: the
# histograms of the standardised slope approach the standard normal density
# as $n$ grows. (A simulation; there is no Stata counterpart in the parity check.)

# %%
rng = np.random.default_rng(20201)
reps, beta0, beta1 = 10_000, 1.0, 0.5
grid = np.linspace(-4, 4, 200)
fig, axes = plt.subplots(1, 3, figsize=(12, 3.2), sharey=True)
for ax, n in zip(axes, (5, 50, 1000)):
    x = rng.normal(4, 1, size=n)  # regressors fixed across replications
    sxx = ((x - x.mean()) ** 2).sum()
    u = rng.chisquare(1, size=(reps, n)) - 1  # mean 0, variance 2
    y = beta0 + beta1 * x + u
    b1 = ((x - x.mean()) * (y - y.mean(axis=1, keepdims=True))).sum(axis=1) / sxx
    z = (b1 - beta1) / np.sqrt(2 / sxx)  # standardise with the true variance
    ax.hist(z, bins=60, density=True, color="#8aa9c8")
    ax.plot(grid, np.exp(-grid**2 / 2) / np.sqrt(2 * np.pi), color="black")
    ax.set_title(f"n = {n}")
fig.tight_layout()
plt.show()

# %% [markdown]
# A single draw estimated with StatsPAI, for reference:

# %%
n = 1000
x = rng.normal(4, 1, size=n)
y = beta0 + beta1 * x + (rng.chisquare(1, size=n) - 1)
sim = sp.regress("y ~ x", data=pd.DataFrame({"y": y, "x": x}))
print(sim.summary())

# %% [markdown]
# ## Example 5.2 — Standard errors in a birth weight equation
#
# Standard errors shrink at the rate $1/\sqrt{n}$: with half the sample, the
# standard error of `cigs` should grow by about $\sqrt{2} \approx 1.41$.
#
# Stata: `regress lbwght cigs lfaminc` and `regress lbwght cigs lfaminc in 1/694`

# %%
bwght = woo.data("bwght")
ex5_2_full = sp.regress("lbwght ~ cigs + lfaminc", data=bwght)
ex5_2_half = sp.regress("lbwght ~ cigs + lfaminc", data=bwght.iloc[:694])
se_full = ex5_2_full.std_errors["cigs"]
se_half = ex5_2_half.std_errors["cigs"]
print(f"se(cigs), n = {ex5_2_full.nobs}: {se_full:.5f}")
print(f"se(cigs), n = {ex5_2_half.nobs}: {se_half:.5f}")
print(f"ratio: {se_half / se_full:.3f}  (sqrt(1388/694) = {np.sqrt(1388 / 694):.3f})")

# %% [markdown]
# ## Example 5.3 — Economic model of crime: the LM statistic
#
# Test $H_0$: `avgsen` and `tottime` have no effect on `narr86`.
# The LM ($nR^2$) statistic regresses the residuals of the restricted model on
# all the regressors of the unrestricted one.
#
# Stata:
# ```stata
# regress narr86 pcnv ptime86 qemp86
# predict uhat, residuals
# regress uhat pcnv avgsen tottime ptime86 qemp86
# display e(N) * e(r2)
# ```

# %%
crime1 = woo.data("crime1")
ex5_3_restricted = sp.regress("narr86 ~ pcnv + ptime86 + qemp86", data=crime1)
crime1["uhat"] = ex5_3_restricted.residuals()
ex5_3_aux = sp.regress("uhat ~ pcnv + avgsen + tottime + ptime86 + qemp86", data=crime1)
ex5_3_lm = ex5_3_aux.nobs * ex5_3_aux.r2

print(f"LM = n * R^2 = {ex5_3_aux.nobs} * {ex5_3_aux.r2:.4f} = {ex5_3_lm:.3f}")
print(f"p-value (chi2 with 2 df) = {stats.chi2.sf(ex5_3_lm, 2):.3f}")

# %% [markdown]
# The LM statistic is 4.07 with a p-value of about 0.13: `avgsen` and
# `tottime` are jointly insignificant at the 10% level. The F test of the same
# hypothesis agrees:

# %%
unrestricted = sp.regress("narr86 ~ pcnv + avgsen + tottime + ptime86 + qemp86", data=crime1)
ex5_3_f = sp.test(unrestricted, ["avgsen = 0", "tottime = 0"])
print(f"F = {ex5_3_f['statistic']:.3f}, p = {ex5_3_f['pvalue']:.3f}")
