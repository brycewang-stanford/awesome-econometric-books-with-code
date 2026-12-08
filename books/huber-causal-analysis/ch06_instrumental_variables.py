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
# # Chapter 6 — Instrumental Variables
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 6, R examples
# 33–37, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) is the author's Stata version
# of the examples, adjusted where it computes something other than the R
# code (see its header); [`parity/PARITY.md`](parity/PARITY.md) compares the
# two.
#
# | Book (R) | StatsPAI | Stata reference |
# |---|---|---|
# | mean differences, `ITT / first` | pandas means | `summarize` |
# | `summary(ivreg(Y ~ D \| Z), vcov = vcovHC)` | `sp.ivreg("Y ~ (D ~ Z)", robust="hc3")` | `ivregress 2sls`, HC3 in Mata |
# | `lateweight(y, d, z, x, boot = 299)` (causalweight) | `sp.probit` score of $Z$, `sp.ipw(..., propensity=)` for the ITT and the first stage | `probit`, weighted means |
# | `ivlate(y, a, z, x)` (npcausal) | `sp.dml(..., model="iivm")` | `ddml interactiveiv` |
# | `mte(selection, outcome)` (localIV) | `sp.mte(...)` | `mtefe` |
#
# **How the numbers compare with the book's.** The bootstrap of example 35
# draws its 299 resamples once with NumPy, shared with the do-file.
#
# **Not covered (shown without a Stata check).**
# - Example 36: double machine learning of the LATE rests on random folds
#   and learners (`npcausal` stacks SuperLearner learners).
# - Example 37: `localIV::mte` estimates the MTE semiparametrically (local
#   IV with a local polynomial in the score). `sp.mte` fits polynomial
#   marginal treatment response functions whose $u$-terms are interacted
#   with the covariates (Brinch, Mogstad and Wiswall 2017); `mtefe`'s
#   polynomial model keeps the covariates out of the $u$-terms. The three
#   are different models, so the curves are close, not equal.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L328-L374),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L344-L401)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from hca_data import read
from hcafit import boot_indices, est, nums

# %% [markdown]
# ## Example 33 — The Wald estimator
#
# Job Corps: random assignment (`assignment`) as the instrument for
# training in the first year (`trainy1`), earnings in year four (`earny4`).

# %%
jc = read("JC")
Z, D, Y = jc["assignment"], jc["trainy1"], jc["earny4"]
itt = Y[Z == 1].mean() - Y[Z == 0].mean()
first = D[Z == 1].mean() - D[Z == 0].mean()
ex6_33 = nums(itt=itt, first=first, late=itt / first)
print(ex6_33.params.round(4))

# %% [markdown]
# ## Example 34 — Two-stage least squares
#
# `vcovHC` gives HC3 standard errors; the author's Stata code uses
# `vce(robust)` (HC0), which is compared as well.

# %%
ex6_34 = sp.ivreg("earny4 ~ (trainy1 ~ assignment)", data=jc, robust="hc3")
ex6_34_hc0 = sp.ivreg("earny4 ~ (trainy1 ~ assignment)", data=jc, robust="hc0")
print(ex6_34.summary())

# %% [markdown]
# ## Example 35 — The LATE with covariates by inverse probability weighting
#
# 401(k) eligibility (`e401k`) as the instrument for participation
# (`p401k`), net financial assets (`nettfa`, \$1,000) as the outcome, seven
# covariates (`c401k`, 9,275 households). `lateweight` estimates a probit
# score of the instrument, drops the units with a score outside
# $[0.05, 0.95]$, and divides the weighted ITT by the weighted first stage;
# its standard errors come from 299 bootstrap samples.

# %%
c4 = read("c401k")
XC = ["inc", "incsq", "marr", "male", "age", "agesq", "fsize"]


def lateweight(d: pd.DataFrame, trim: float = 0.05) -> pd.Series:
    d = d.reset_index(drop=True)
    d["ps"] = sp.probit("e401k ~ " + " + ".join(XC), data=d).predict(d)
    keep = d[(d["ps"] >= trim) & (d["ps"] <= 1 - trim)]
    itt = sp.ipw(keep, y="nettfa", treat="e401k", covariates=XC, propensity="ps", n_bootstrap=0)
    fs = sp.ipw(keep, y="p401k", treat="e401k", covariates=XC, propensity="ps", n_bootstrap=0)
    return pd.Series({"late": itt.estimate / fs.estimate, "first": fs.estimate,
                      "itt": itt.estimate, "ntrimmed": len(d) - len(keep)})


lw = lateweight(c4)
idx = boot_indices("c401k_299", len(c4), 299, seed=35)
boot35 = sp.bootstrap(c4, lambda d: lateweight(d)[["late", "first"]].to_numpy(), n_boot=299,
                      indices=idx)
se35 = pd.Series(np.asarray(boot35.std_errors), index=["late", "first"])
ex6_35 = est(lw["late"], se35["late"])
ex6_35_first = est(lw["first"], se35["first"])
print(pd.DataFrame({"estimate": lw[["late", "first"]], "bootstrap SE": se35,
                    "p": 2 * norm.cdf(-abs(lw[["late", "first"]] / se35))}).round(4))
print(f"{int(lw['ntrimmed'])} households trimmed")

# %% [markdown]
# ## Example 36 — The LATE by double machine learning
#
# The interactive IV model (`iivm`): cross-fitted outcome, treatment and
# instrument regressions, the doubly robust score of the LATE.

# %%
dml36 = sp.dml(c4, y="nettfa", treat="p401k", covariates=XC, model="iivm", instrument="e401k",
               ml_g="rf", ml_m="rf", ml_r="rf", n_folds=5, random_state=1)
print(f"LATE {dml36.estimate:.3f} (SE {dml36.se:.3f})")

# %% [markdown]
# ## Example 37 — Marginal treatment effects
#
# `localIV`'s simulated data (`toydata`): a binary treatment, a continuous
# instrument and one covariate. The MTE at the mean of the covariate, from
# a probit score and quadratic marginal treatment response functions.

# %%
td = read("toydata")
mte37 = sp.mte("y", "d", ["z"], exog=["x"], data=td, poly_degree=2, propensity_model="probit")
print(f"ATE {mte37.ate:.3f}, ATT {mte37.att:.3f}, ATU {mte37.atu:.3f}")
curve = mte37.mte_curve
fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(curve.iloc[:, 0], curve.iloc[:, 1], color="black")
ax.set_xlabel("p(Z, mean X)")
ax.set_ylabel("MTE at mean X")
plt.show()
