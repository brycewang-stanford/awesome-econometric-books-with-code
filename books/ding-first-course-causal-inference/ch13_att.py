# %% [markdown]
# # Chapter 13 — The average causal effect on the treated units
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 13, redone
# with StatsPAI. The book's R code is
# [`original/chapter13.R`](original/chapter13.R); the Stata reference run is
# [`stata/ch13.do`](stata/ch13.do).
#
# Five estimators of the ATT on the NHANES school-meal data: the coefficient
# of `z` in `y ~ z + x` (`reg0`), outcome regression fitted on the controls
# (`reg`), Horvitz–Thompson and Hájek weighting by the odds e/(1 − e), and the
# doubly robust estimator; then the same with the propensity score truncated
# from above at 0.9. Standard errors: 1000 bootstrap resamples, shared with
# the Stata run.

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import boot_index, data
from dnfit import logit_ps, ols_fitted, scalars

warnings.filterwarnings("ignore")

nhanes = data("nhanes_bmi")
xcols = [c for c in nhanes.columns if c not in ("School_meal", "BMI")]
df = nhanes[xcols].copy()
df = (df - df.mean()) / df.std(ddof=1)
df["z"] = nhanes["School_meal"].to_numpy(float)
df["y"] = nhanes["BMI"].to_numpy(float)
z, y = df["z"].to_numpy(), df["y"].to_numpy()
X1 = np.column_stack([np.ones(len(df)), df[xcols].to_numpy()])
rhs = " + ".join(xcols)


def att_est(z, y, X1, upper=1.0):
    """reg0, reg, HT, Hajek, DR, as the book's ATT.est()."""
    n, n1 = len(z), z.sum()
    e = np.minimum(upper, logit_ps(X1, z))
    odds = e / (1 - e)
    m0 = ols_fitted(y, X1, z == 0)
    reg0 = np.linalg.lstsq(np.column_stack([X1[:, 0], z, X1[:, 1:]]), y, rcond=None)[0][1]
    reg = y[z == 1].mean() - m0[z == 1].mean()
    ht = y[z == 1].mean() - np.mean(odds * (1 - z) * y) * n / n1
    hajek = y[z == 1].mean() - np.mean(odds * (1 - z) * y) / np.mean(odds * (1 - z))
    dr = reg - np.mean(odds * (1 - z) * (y - m0)) * n / n1
    return np.array([reg0, reg, ht, hajek, dr])


# %% [markdown]
# With StatsPAI: `sp.regress` for `reg0` and for the control-arm outcome
# model, `sp.ipw(estimand="ATT", normalize=False / True)` and
# `sp.aipw(estimand="ATT", cross_fit=False)`. The truncated propensity score
# is passed to `sp.ipw` and `sp.aipw` with `propensity=` (their `trim=`
# truncates both tails, the book only the upper one).
#
# Stata: `regress y z x*`; `teffects ra`, `teffects ipw`, `teffects aipw` with `atet`; the rest in Mata.

# %%
idx = boot_index("ch13_boot", 1000, len(df), seed=13)
df["e"] = logit_ps(X1, z)
for lab, upper in (("full", 1.0), ("trunc", 0.9)):
    df["e_t"] = np.minimum(upper, df["e"])
    reg0 = sp.regress("y ~ z + " + rhs, data=df).params["z"]
    m0 = sp.regress("y ~ " + rhs, data=df[df.z == 0]).predict(df[df.z == 1])
    reg = df.y[df.z == 1].mean() - np.mean(m0)
    ht = sp.ipw(df, "y", "z", xcols, estimand="ATT", normalize=False, propensity="e_t", n_bootstrap=0).estimate
    hj = sp.ipw(df, "y", "z", xcols, estimand="ATT", normalize=True, propensity="e_t", n_bootstrap=0).estimate
    dr = sp.aipw(df, "y", "z", xcols, estimand="ATT", cross_fit=False, trim=0, propensity="e_t",
                 outcome_model="linear").estimate
    est = np.array([reg0, reg, ht, hj, dr])
    assert np.allclose(est, att_est(z, y, X1, upper), atol=1e-8)
    se = np.array([att_est(z[i], y[i], X1[i], upper) for i in idx]).std(0, ddof=1)
    names = ["reg0", "reg", "HT", "Hajek", "DR"]
    globals()[f"sec13_3_{lab}"] = scalars(**dict(zip(names, est)),
                                          **{f"{c}_se": v for c, v in zip(names, se)})
    print(lab, "\n", pd.DataFrame([est, se], index=["est", "se"], columns=names).round(3))
