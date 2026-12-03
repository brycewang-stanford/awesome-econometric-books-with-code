# %% [markdown]
# # Chapter 26 — Principal stratification
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 26, redone
# in Python with StatsPAI. The book's R code is
# [`original/chapter26.R`](original/chapter26.R); the Stata reference run is
# [`stata/ch26.do`](stata/ch26.do).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

from dn_data import boot_index, data
from dnfit import logit_coef, scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 26.3 Bounds on the survivor average causal effect
#
# Z: treatment, M: survival, Y: the outcome, observed for survivors only.
# Under monotonicity the always-survivors make up π11 = P(M = 1 | Z = 0); the
# survivors under treatment mix them with the "protected" stratum, and the
# SACE is bounded by putting the protected units at the bottom or the top of
# the binary outcome distribution. Data of Yang and Small (2016); bootstrap
# standard errors from 1000 resamples shared with the Stata run, one-sided
# 95% confidence limits.

# %%
def sace01_fit(Z, M, Y):
    pM1, pM0 = M[Z == 1].mean(), M[Z == 0].mean()
    mu11 = Y[(Z == 1) & (M == 1)].mean()
    mu01 = Y[(Z == 0) & (M == 1)].mean()
    pi11, pi00 = pM0, 1 - pM1
    pi10 = 1 - pi11 - pi00
    lb = ((pi11 + pi10) * mu11 - pi10) / pi11
    ub = (pi11 + pi10) * mu11 / pi11
    return np.array([lb - mu01, ub - mu01])


Z = np.r_[np.ones(322 + 109), np.zeros(277 + 152)]
M = np.r_[np.ones(322), np.zeros(109), np.ones(277), np.zeros(152)]
Y = np.r_[np.ones(54), np.zeros(268), np.full(109, np.nan), np.ones(59), np.zeros(218), np.full(152, np.nan)]
bounds = sace01_fit(Z, M, Y)
idx = boot_index("ch26_sace_boot", 1000, len(Z), seed=26)
b_se = np.array([sace01_fit(Z[i], M[i], Y[i]) for i in idx]).std(0, ddof=1)
cv = norm.ppf(0.95)
print(pd.DataFrame({"est": bounds, "se": b_se, "confidence limit": [bounds[0] - cv * b_se[0], bounds[1] + cv * b_se[1]]},
                   index=["lower", "upper"]).round(3))
sec26_3_sace = scalars(lower=bounds[0], upper=bounds[1], se_lower=b_se[0], se_upper=b_se[1])

# %% [markdown]
# ## 26.4 Principal score weighting: the JOBS II data
#
# M = compliance. Under one-sided noncompliance the compliers (π10) and the
# never-takers (π00) are identified among the treated; the principal score
# P(M = 1 | X) is a logit fitted on the treated (`sp.logit` on the `treat ==
# 1` rows, predicted for everybody), and the control outcomes are reweighted
# by it. Bootstrap: 500 resamples shared with the Stata run.

# %%
jobs = data("jobsdata")
Xdf = pd.get_dummies(jobs[["sex", "age", "marital", "nonwhite", "educ", "income"]],
                     columns=["marital", "nonwhite", "educ", "income"], drop_first=True).astype(float)
xcols = [c.replace("-", "_").replace("+", "p") for c in Xdf.columns]
Xdf.columns = xcols
Zj = jobs["treat"].to_numpy(float)
Mj = jobs["comply"].to_numpy(float)
Yj = jobs["job_seek"].to_numpy(float)
X1 = np.column_stack([np.ones(len(jobs)), Xdf.to_numpy()])
print(pd.crosstab(Zj, Mj))


def psw(Z, M, Y, X1):
    pi10 = M[Z == 1].mean()
    ps10 = 1 / (1 + np.exp(-X1 @ logit_coef(X1[Z == 1], M[Z == 1])))
    tau10 = Y[(Z == 1) & (M == 1)].mean() - np.mean(Y[Z == 0] * ps10[Z == 0]) / pi10
    tau00 = Y[(Z == 1) & (M == 0)].mean() - np.mean(Y[Z == 0] * (1 - ps10[Z == 0])) / (1 - pi10)
    return np.array([tau10, tau00])


dfj = pd.concat([Xdf, jobs[["comply"]]], axis=1)
ps_fit = sp.logit("comply ~ " + " + ".join(xcols), data=dfj[Zj == 1])
assert np.allclose(ps_fit.params.to_numpy(), logit_coef(X1[Zj == 1], Mj[Zj == 1]), atol=1e-6)
est = psw(Zj, Mj, Yj, X1)
idx = boot_index("ch26_psw_boot", 500, len(jobs), seed=2626)
se = np.array([psw(Zj[i], Mj[i], Yj[i], X1[i]) for i in idx]).std(0, ddof=1)
print(pd.DataFrame([est, se], index=["est", "se"], columns=["tau10", "tau00"]).round(3))
sec26_4_psw = scalars(tau10=est[0], tau00=est[1], se10=se[0], se00=se[1])
