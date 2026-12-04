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
# # Chapter 16 — Regression Discontinuity Design
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 16](https://matheusfacure.github.io/python-causality-handbook/16-Regression-Discontinuity-Design.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# Carpenter and Dobkin's minimum legal drinking age data (death rates by
# age cell around 21), and Clark and Martorell's "sheepskin" data (earnings
# by exit-exam score around the passing line). The book fits local linear
# regressions by weighted least squares with a triangular kernel; the same
# fits are `sp.regress(..., weights=...)` (Stata `[aweight=]`), and, in one
# call, `sp.rdrobust` with the bandwidth fixed (Stata `rdrobust, h()`).
#
# **Standard errors of the kernel-weighted fits.** `smf.wls` keeps the
# observations whose kernel weight is zero, which only inflates the degrees
# of freedom; Stata and StatsPAI drop them, so their standard errors are a
# little larger than the book's. The coefficients are the same.
#
# Original code for this chapter:
# [`16-Regression-Discontinuity-Design.ipynb`](original/causal-inference-for-the-brave-and-true/16-Regression-Discontinuity-Design.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars

PARITY_NOTES = {
    "ex16_5": "estimates identical; the nearest-neighbour standard errors follow rdrobust 4.0.0 "
              "(R rdrobust 4.0.0 gives StatsPAI's 2.394330 and 3.682623 to 1e-11), Stata's rdrobust "
              "11.1.1 gives 2.393801 and 3.673425 (see the problem report)",
}

# %%
drinking = read("drinking.csv")
print(drinking.head()[["agecell", "all", "mva", "suicide"]])
drinking["agecell"] -= 21

fig, axs = plt.subplots(3, 1, sharex=True, figsize=(8, 8))
for ax, cause in zip(axs, ["all", "mva", "suicide"]):
    drinking.plot.scatter(x="agecell", y=cause, ax=ax)
plt.show()

# %% [markdown]
# ## Linear regression on both sides of the cutoff
#
# ```stata
# gen threshold = agecell > 0
# regress all c.agecell##c.threshold
# ```

# %%
rdd_df = drinking.assign(threshold=(drinking["agecell"] > 0).astype(int))
ex16_1 = sp.regress("all ~ agecell * threshold", data=rdd_df)
print(ex16_1.summary())

# %%
fig, axs = plt.subplots(3, 1, sharex=True, figsize=(8, 8))
pct = {}
for ax, cause in zip(axs, ["all", "mva", "suicide"]):
    m = sp.regress(f"{cause} ~ agecell * threshold", data=rdd_df)
    globals()[f"ex16_2_{cause}"] = m
    ate_pct = 100 * ((m.params["threshold"] + m.params["Intercept"]) / m.params["Intercept"] - 1)
    pct[cause] = ate_pct
    rdd_df.plot.scatter(x="agecell", y=cause, ax=ax)
    ax.plot(rdd_df["agecell"], m.predict(rdd_df), color="C1")
    ax.set_title(f"Impact of Alcohol on Death: {np.round(ate_pct, 2)}%")
plt.show()
ex16_2_pct = scalars(**pct)

# %% [markdown]
# ## Kernel weighting
#
# Triangular kernel, bandwidth 1 year.
#
# ```stata
# gen w = (abs(agecell) <= 1)*(1 - abs(agecell))
# regress all c.agecell##c.threshold [aweight=w]
# ```


# %%
def kernel(R, c, h):
    indicator = (np.abs(R - c) <= h).astype(float)
    return indicator * (1 - np.abs(R - c) / h)


rdd_df["w"] = kernel(rdd_df["agecell"], c=0, h=1)
ex16_3 = sp.regress("all ~ agecell * threshold", data=rdd_df, weights="w")
print(ex16_3.summary())

pct = {}
fig, axs = plt.subplots(3, 1, sharex=True, figsize=(8, 8))
for ax, cause in zip(axs, ["all", "mva", "suicide"]):
    m = sp.regress(f"{cause} ~ agecell * threshold", data=rdd_df, weights="w")
    globals()[f"ex16_4_{cause}"] = m
    pct[cause] = 100 * ((m.params["threshold"] + m.params["Intercept"]) / m.params["Intercept"] - 1)
    rdd_df.plot.scatter(x="agecell", y=cause, ax=ax)
    sub = rdd_df[rdd_df["w"] > 0]
    ax.plot(sub["agecell"], m.predict(sub), color="C1")
    ax.set_title(f"Impact of Alcohol on Death: {np.round(pct[cause], 2)}%")
plt.show()
ex16_4_pct = scalars(**pct)

# %% [markdown]
# `sp.rdrobust` with `h=1` fits the same local linear regression: its
# conventional estimate is the coefficient above. It adds the
# nearest-neighbour standard error and the bias-corrected (robust)
# estimate, with the pilot bandwidth `b` equal to `h`.
#
# ```stata
# rdrobust all agecell, c(0) h(1)
# ```

# %%
rd = sp.rdrobust(rdd_df, y="all", x="agecell", c=0, h=1, manipulation_test=False)
print(rd.summary())
conv = rd.model_info["conventional"]
ex16_5 = scalars(tau_cl=conv["estimate"], se_tau_cl=conv["se"], tau_bc=rd.estimate, se_tau_rb=rd.se)
print(ex16_5.params)

# %% [markdown]
# ## Sheepskin effect and fuzzy RDD
#
# Score cells weighted by the kernel (bandwidth 15) times the number of
# students in the cell.
#
# ```stata
# gen threshold = minscore > 0
# gen w = (abs(minscore) <= 15)*(1 - abs(minscore)/15)*n
# regress avgearnings c.minscore##c.threshold [aweight=w]
# regress receivehsd c.minscore##c.threshold [aweight=w]
# ```

# %%
sheepskin = read("sheepskin.csv")[["avgearnings", "minscore", "receivehsd", "n"]]
print(sheepskin.head())
sheepskin_rdd = sheepskin.assign(threshold=(sheepskin["minscore"] > 0).astype(int))
sheepskin_rdd["w"] = kernel(sheepskin_rdd["minscore"], c=0, h=15) * sheepskin_rdd["n"]
ex16_6 = sp.regress("avgearnings ~ minscore * threshold", data=sheepskin_rdd, weights="w")
print(ex16_6.summary())

ax = sheepskin.plot.scatter(x="minscore", y="avgearnings", color="C0")
sub = sheepskin_rdd[sheepskin_rdd["w"] > 0]
ax.plot(sub["minscore"], ex16_6.predict(sub), color="C1")
plt.show()

# %% [markdown]
# The Wald estimator: the jump in earnings over the jump in the probability
# of receiving the diploma. The book bootstraps it (random resamples, not
# compared).

# %%
ex16_7 = sp.regress("receivehsd ~ minscore * threshold", data=sheepskin_rdd, weights="w")
wald = ex16_6.params["threshold"] / ex16_7.params["threshold"]
ex16_8 = scalars(wald=wald)
print("Wald RDD estimate:", wald)

# %% [markdown]
# `sp.rdrobust(fuzzy=...)` with the cell sizes as weights gives the same
# ratio as its conventional estimate.
#
# ```stata
# rdrobust avgearnings minscore, c(0) fuzzy(receivehsd) h(15) weights(n)
# ```

# %%
fz = sp.rdrobust(sheepskin, y="avgearnings", x="minscore", c=0, h=15, fuzzy="receivehsd",
                 weights="n", manipulation_test=False)
print(fz.summary())
conv = fz.model_info["conventional"]
ex16_9 = scalars(tau_cl=conv["estimate"], se_tau_cl=conv["se"], tau_bc=fz.estimate, se_tau_rb=fz.se)
print(ex16_9.params)
