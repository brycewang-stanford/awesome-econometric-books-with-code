# %% [markdown]
# # Chapter 29 — Time-varying treatment and confounding
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 29, redone
# in Python. The book's R code is
# [`original/chapter29.R`](original/chapter29.R); the Stata reference run is
# [`stata/ch29.do`](stata/ch29.do).
#
# Two treatments in sequence: Z1 at time 1, then a covariate X1 that Z1
# affects, then Z2, then Y. The effect of (1, 1) against (0, 0) is 3 in both
# designs below. Two estimators: the g-formula with linear models
# (`est1` = coefficient of Z2 + coefficient of Z1 + coefficient of X1 ×
# effect of Z1 on X1), and inverse probability weighting with the two
# propensity scores (`est2`, Hájek form). In the second design an unmeasured
# U affects X1 and Y; sequential ignorability still holds, the g-formula with
# linear models does not.
#
# The book runs 10,000 samples of 2,000 units per design; here 500 per
# design, whose draws (48 MB per design) are saved for the Stata run.

# %%
import numpy as np
import pandas as pd

from dn_data import save_draws
from dnfit import logit_ps, scalars

rng = np.random.default_rng(29)
n, R = 2000, 500


def estimates(z1, z2, x0, x1, y):
    one = np.ones(n)
    b_y = np.linalg.lstsq(np.column_stack([one, z2, z1, x1, x0]), y, rcond=None)[0]
    b_x = np.linalg.lstsq(np.column_stack([one, z1, x0]), x1, rcond=None)[0]
    est1 = b_y[1] + b_y[2] + b_y[3] * b_x[1]
    e1 = logit_ps(np.column_stack([one, x0]), z1)
    e2 = logit_ps(np.column_stack([one, z1, x1, x0]), z2)
    w11, w00 = z1 * z2 / e1 / e2, (1 - z1) * (1 - z2) / (1 - e1) / (1 - e2)
    return est1, np.sum(w11 * y) / np.sum(w11) - np.sum(w00 * y) / np.sum(w00)


summary = {}
for lab, um_on in (("no_u", 0.0), ("u", 1.0)):
    x0, u1, ex1, u2, ey, um = rng.standard_normal((6, R, n))
    u1, u2 = rng.random((R, n)), rng.random((R, n))
    save_draws(f"ch29_{lab}", x0, u1, ex1, u2, ey, um)
    est = []
    for r in range(R):
        z1 = (u1[r] < 1 / (1 + np.exp(-x0[r]))).astype(float)
        x1 = z1 + x0[r] + um_on * um[r] + ex1[r]
        z2 = (u2[r] < 1 / (1 + np.exp(-(-0.5 + z1 + x1 + 0.5 * x0[r])))).astype(float)
        y = z2 + z1 + x1 + x0[r] + um_on * um[r] + ey[r]
        est.append(estimates(z1, z2, x0[r], x1, y))
    est = np.array(est)
    summary[lab] = pd.Series({"mean est1": est[:, 0].mean(), "mean est2": est[:, 1].mean(),
                              "sd est1": est[:, 0].std(ddof=1), "sd est2": est[:, 1].std(ddof=1)})
    globals()[f"sec29_3_{lab}"] = scalars(mean1=est[:, 0].mean(), mean2=est[:, 1].mean(),
                                          sd1=est[:, 0].std(ddof=1), sd2=est[:, 1].std(ddof=1))
print(pd.DataFrame(summary).round(3))
