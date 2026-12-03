# %% [markdown]
# # Chapter 18 — Sensitivity analysis for the average causal effect
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 18, redone
# with StatsPAI. The book's R code is
# [`original/chapter18.R`](original/chapter18.R); the Stata reference run is
# [`stata/ch18.do`](stata/ch18.do).
#
# The sensitivity parameters ε1 = E{Y(1) | Z=1, X} / E{Y(1) | Z=0, X} and
# ε0 = E{Y(0) | Z=1, X} / E{Y(0) | Z=0, X} measure how far the treated and the
# control units differ in their potential outcomes beyond X. For each pair
# (ε1, ε0) on a 9 × 9 grid, the book's doubly robust estimator `OS_est_sa`
# corrects the ACE of the NHANES school-meal data. The propensity score is
# `sp.logit`, the outcome models `sp.regress` in each arm.

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data
from dnfit import vector

warnings.filterwarnings("ignore")

nhanes = data("nhanes_bmi")
xcols = [c for c in nhanes.columns if c not in ("School_meal", "BMI")]
df = nhanes[xcols].copy()
df = (df - df.mean()) / df.std(ddof=1)
df["z"] = nhanes["School_meal"].to_numpy(float)
df["y"] = nhanes["BMI"].to_numpy(float)
rhs = " + ".join(xcols)
z, y = df["z"].to_numpy(), df["y"].to_numpy()
e = np.asarray(sp.logit("z ~ " + rhs, data=df).fitted_values(), float)
m1 = np.asarray(sp.regress("y ~ " + rhs, data=df[df.z == 1]).predict(df), float)
m0 = np.asarray(sp.regress("y ~ " + rhs, data=df[df.z == 0]).predict(df), float)


def os_est_sa(e1: float, e0: float, sign: float = 1.0) -> np.ndarray:
    """reg, HT, Hajek and DR estimates under the sensitivity parameters (e1, e0)."""
    reg = np.mean(z * y) + np.mean((1 - z) * m1 / e1) - np.mean(z * m0 * e0) - np.mean((1 - z) * y)
    w1 = e + (1 - e) / e1
    w0 = e * e0 + (1 - e)
    ht = np.mean(z * y * w1 / e) - np.mean((1 - z) * y * w0 / (1 - e))
    hajek = (np.mean(z * y * w1 / e) / np.mean(z / e)
             - np.mean((1 - z) * y * w0 / (1 - e)) / np.mean((1 - z) / (1 - e)))
    aug = m1 / e / e1 + m0 * e0 / (1 - e)
    dr = ht + sign * np.mean((z - e) * aug)
    return np.array([reg, ht, hajek, dr])


eps = [1 / 2, 1 / 1.7, 1 / 1.5, 1 / 1.3, 1, 1.3, 1.5, 1.7, 2]
names = ["1/2", "1/1.7", "1/1.5", "1/1.3", "1", "1.3", "1.5", "1.7", "2"]
est = np.array([[os_est_sa(a, b)[3] for b in eps] for a in eps])
print(pd.DataFrame(est, index=names, columns=names).round(2))
# rows: epsilon1, columns: epsilon0 (row-major in the export)
sec18_3_dr_grid = vector("g", est)

# %% [markdown]
# **A sign in the book's code.** At ε1 = ε0 = 1 the grid should give the
# doubly robust estimate of Chapter 12 (−0.019), but `OS_est_sa` gives −3.01:
# it adds `mean((z - pscore) * aug)` to the HT estimator where the augmentation
# must be subtracted (μ̂1 = mean{zY/e − (z − e) m1/e}, and likewise for μ̂0).
# The grid above follows the book's code; the corrected grid follows, with
# −0.019 in its centre. Both are compared with Stata.

# %%
est_c = np.array([[os_est_sa(a, b, sign=-1.0)[3] for b in eps] for a in eps])
print(pd.DataFrame(est_c, index=names, columns=names).round(2))
sec18_3_dr_grid_corrected = vector("g", est_c)
