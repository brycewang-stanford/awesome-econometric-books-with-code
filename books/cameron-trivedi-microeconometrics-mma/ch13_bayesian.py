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
# # Chapter 13 — Bayesian Methods: Bayes' theorem for a normal mean
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 13.2.2 (`mma13p1bayesthm.do`); Stata reference run
# [`stata/ch13.do`](stata/ch13.do). The Gibbs sampler of Section 13.5
# (`mma13p2bayesgibbs.sas`) is a SAS program and is not repeated.
#
# With $\bar y = 10$ from $N = 50$ observations of variance 100 and a
# $N(5, 3)$ prior, the posterior is normal with variance
# $\tau_1^2 = (N/\sigma^2 + 1/\tau^2)^{-1}$ and mean
# $\tau_1^2(N\bar y/\sigma^2 + \mu/\tau^2)$.
#
# Original code for this chapter:
# [`mma13p1bayesthm.do`](original/mma13p1bayesthm.do) and
# [`mma13p2bayesgibbs.sas`](original/mma13p2bayesgibbs.sas)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from scipy import stats
from mmafit import scalars

nobs, ybar, sigmasq, mu, tausq = 50, 10.0, 100.0, 5.0, 3.0
tau1sq = 1 / (nobs / sigmasq + 1 / tausq)
mu1 = tau1sq * (ybar * nobs / sigmasq + mu / tausq)
sec13_2_posterior = scalars(mean=mu1, var=tau1sq)
xeval = 0.1 * np.arange(1, 151)
curves = pd.DataFrame({
    "likelihood": stats.norm.pdf(xeval, ybar, np.sqrt(sigmasq / nobs)),
    "prior": stats.norm.pdf(xeval, mu, np.sqrt(tausq)),
    "posterior": stats.norm.pdf(xeval, mu1, np.sqrt(tau1sq))}, index=xeval)
for v in curves:
    globals()[f"sec13_2_curve_{v}"] = scalars(sum=curves[v].sum(), max=curves[v].max(), at50=curves[v].iloc[49],
                                        at80=curves[v].iloc[79])
print(f"posterior mean {mu1:.4f}, variance {tau1sq:.4f}")
ax = curves.plot(title="Likelihood, prior and posterior")
