# %% [markdown]
# # Chapter 9 — Regression adjustment under the super-population framework
#
# Section 9.2: Lin's estimator with the EHW standard error (HC3, `car::hccm`'s
# default) and with the super-population correction, which adds the
# variance of the fitted treatment-effect heterogeneity. The book's R code is
# [`original/chapter09.R`](original/chapter09.R); the Stata reference run,
# which reads the same random draws, is [`stata/ch09.do`](stata/ch09.do).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import save_draws
from dnfit import scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 9.2 A simulation with true average effect 0
#
# 2,000 samples of 500 units. NumPy draws everything once (seed 9). For the
# first sample the estimate and both standard errors come from
# `sp.lm_lin(..., vce="hc3", superpopulation=True)`; the 2,000 replications
# use the same formulas in closed form.
#
# Stata: `regress y z x1 x2 c.z#c.x1 c.z#c.x2, vce(hc3)` with the covariates standardized

# %%
rng = np.random.default_rng(9)
R, n = 2000, 500
X = rng.standard_normal((R, n, 2))
U1 = rng.uniform(-0.5, 0.5, (R, n))
U0 = rng.uniform(-1, 1, (R, n))
Z = rng.binomial(1, 0.6, (R, n)).astype(float)
save_draws("ch09", X, U1, U0, Z)
Y = Z * (X[..., 0] + X[..., 0] ** 2 + U1) + (1 - Z) * (X[..., 1] + X[..., 1] ** 2 + U0)

first = pd.DataFrame({"y": Y[0], "z": Z[0], "x1": X[0, :, 0], "x2": X[0, :, 1]})
ehw = sp.lm_lin(first, "y", "z", ["x1", "x2"], vce="hc3")
sup = sp.lm_lin(first, "y", "z", ["x1", "x2"], vce="hc3", superpopulation=True)
sec9_2_first = scalars(est=ehw.estimate, se_ehw=ehw.se, se_super=sup.se)
print(sec9_2_first.params)


def lin_super(z, y, x):
    xs = (x - x.mean(0)) / x.std(0, ddof=1)
    D = np.column_stack([np.ones(len(z)), z, xs, z[:, None] * xs])
    XtXi = np.linalg.inv(D.T @ D)
    b = XtXi @ D.T @ y
    e = y - D @ b
    h = np.einsum("ij,jk,ik->i", D, XtXi, D)
    V = XtXi @ (D.T * (e ** 2 / (1 - h) ** 2)) @ D @ XtXi
    inter = b[4:6]
    vsup = V[1, 1] + inter @ np.cov(xs, rowvar=False) @ inter / len(z)
    return b[1], np.sqrt(V[1, 1]), np.sqrt(vsup)


res = np.array([lin_super(Z[r], Y[r], X[r]) for r in range(R)])
est, se_ehw, se_sup = res.T
sec9_2_sim = scalars(bias=est.mean(), sd=est.std(ddof=1), se_ehw=se_ehw.mean(),
                     cover_ehw=np.mean(np.abs(est) <= 1.96 * se_ehw),
                     se_super=se_sup.mean(), cover_super=np.mean(np.abs(est) <= 1.96 * se_sup))
print(sec9_2_sim.params.round(4))
