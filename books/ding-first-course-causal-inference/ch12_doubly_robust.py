# %% [markdown]
# # Chapter 12 — The doubly robust estimator
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 12, redone
# with StatsPAI. The book's R code is
# [`original/chapter12.R`](original/chapter12.R); the Stata reference run is
# [`stata/ch12.do`](stata/ch12.do).
#
# `OS_est` returns four estimates of the average causal effect: outcome
# regression (`reg`), Horvitz–Thompson (`HT`), Hájek and doubly robust (`DR`).
# The outcome models are linear regressions fitted in each arm, the
# propensity score a logit.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import boot_index, data, save_draws
from dnfit import logit_ps, ols_fitted, scalars

warnings.filterwarnings("ignore")


def os_est(z, y, X1, lo=0.0, hi=1.0):
    """reg, HT, Hajek and DR estimates; X1 holds the constant."""
    e = np.clip(logit_ps(X1, z), lo, hi)
    m1 = ols_fitted(y, X1, z == 1)
    m0 = ols_fitted(y, X1, z == 0)
    reg = np.mean(m1 - m0)
    yt, yc = np.mean(z * y / e), np.mean((1 - z) * y / (1 - e))
    ht = yt - yc
    hajek = yt / np.mean(z / e) - yc / np.mean((1 - z) / (1 - e))
    dr = reg + np.mean(z * (y - m1) / e) - np.mean((1 - z) * (y - m0) / (1 - e))
    return np.array([reg, ht, hajek, dr])


def os_boot(z, y, X1, idx, lo=0.0, hi=1.0):
    reps = np.array([os_est(z[i], y[i], X1[i], lo, hi) for i in idx])
    return reps.std(axis=0, ddof=1)


# %% [markdown]
# ## 12.3.2 Simulation
#
# Four designs, 500 samples of 500 units each: both working models correct
# (`11`), the propensity score model wrong (`01`), the outcome model wrong
# (`10`), both wrong (`00`). The book reports the average bias, the true
# standard error (sd over samples) and the mean of 200-resample bootstrap
# standard errors. The draws of X, of the treatment and of the outcome errors
# are saved for the Stata run, which reproduces the bias and the true
# standard error; the bootstrap standard errors (500 × 200 resamples of each
# design) are computed here only.

# %%
rng = np.random.default_rng(12)
n_sim, n, n_boot = 500, 500, 200
designs = {  # beta.z, beta.y1, beta.y0 on (1, x1, x2, exp(x1), exp(x2)); true ACE
    "11": ([0, 1, 1, 0, 0], [1, 2, 1, 0, 0], [1, 2, 1, 0, 0], 0.0),
    "01": ([-1, 0, 0, 1, -1], [1, 2, 1, 0, 0], [1, 1, 1, 0, 0], 0.0),
    "10": ([0, 1, 1, 0, 0], [1, 0, 0, .2, -.1], [1, 0, 0, -.2, .1], .2 * np.exp(.5)),
    "00": ([-1, 0, 0, 1, -1], [1, 0, 0, .2, -.1], [1, 0, 0, -.2, .1], .2 * np.exp(.5)),
}
sim = {}
for lab, (bz, b1, b0, truth) in designs.items():
    x = rng.standard_normal((n_sim, n, 2))
    u = rng.uniform(size=(n_sim, n))
    e1 = rng.standard_normal((n_sim, n))
    e0 = rng.standard_normal((n_sim, n))
    save_draws(f"ch12_{lab}", x, u, e1, e0)
    est, se = [], []
    for r in range(n_sim):
        xr = np.column_stack([np.ones(n), x[r], np.exp(x[r])])
        z = (u[r] < 1 / (1 + np.exp(-xr @ bz))).astype(float)
        y = z * (xr @ b1 + e1[r]) + (1 - z) * (xr @ b0 + e0[r])
        X1 = xr[:, :3]
        est.append(os_est(z, y, X1))
        se.append(os_boot(z, y, X1, rng.integers(0, n, (n_boot, n))))
    bias = np.array(est) - truth
    sim[lab] = pd.DataFrame([bias.mean(0), bias.std(0, ddof=1), np.mean(se, 0)],
                            index=["ave.bias", "true.se", "est.se"],
                            columns=["reg", "HT", "Hajek", "DR"])
    globals()[f"sec12_3_sim{lab}"] = scalars(
        **{f"bias_{c}": v for c, v in zip(["reg", "HT", "Hajek", "DR"], bias.mean(0))},
        **{f"sd_{c}": v for c, v in zip(["reg", "HT", "Hajek", "DR"], bias.std(0, ddof=1))})
    print(lab, "\n", sim[lab].round(2))

# %% [markdown]
# ## 12.3.3 The NHANES school-meal data
#
# Point estimates with StatsPAI: the outcome regression estimator is Lin's
# estimator (`sp.lm_lin`: separate linear fits in the two arms, averaged over
# the sample), HT and Hájek are `sp.ipw(normalize=False / True)`, DR is
# `sp.aipw(cross_fit=False)` with a linear outcome model; the truncated
# versions clip the propensity score at (0.1, 0.9) (`trim=0.1`). Standard
# errors: 1000 bootstrap resamples, shared with the Stata run.
#
# Stata: `teffects ra`, `teffects ipw`, `teffects aipw`, the rest in Mata.

# %%
nhanes = data("nhanes_bmi")
xcols = [c for c in nhanes.columns if c not in ("School_meal", "BMI")]
df = nhanes[xcols].copy()
df = (df - df.mean()) / df.std(ddof=1)
df["z"] = nhanes["School_meal"].to_numpy(float)
df["y"] = nhanes["BMI"].to_numpy(float)
z, y = df["z"].to_numpy(), df["y"].to_numpy()
X1 = np.column_stack([np.ones(len(df)), df[xcols].to_numpy()])
idx = boot_index("ch12_boot", 1000, len(df), seed=1212)

for lab, t in (("full", 0.0), ("trunc", 0.1)):
    reg = sp.lm_lin(df, "y", "z", xcols).estimate
    ht = sp.ipw(df, "y", "z", xcols, normalize=False, trim=t, cross_fit=False, n_bootstrap=0).estimate
    hj = sp.ipw(df, "y", "z", xcols, normalize=True, trim=t, cross_fit=False, n_bootstrap=0).estimate
    dr = sp.aipw(df, "y", "z", xcols, cross_fit=False, trim=t, outcome_model="linear").estimate
    se = os_boot(z, y, X1, idx, t, 1 - t)
    est = np.array([reg, ht, hj, dr])
    assert np.allclose(est, os_est(z, y, X1, t, 1 - t), atol=1e-8)
    tab = pd.DataFrame([est, se, est - 1.96 * se, est + 1.96 * se],
                       index=["est", "se", "lower", "upper"], columns=["reg", "HT", "Hajek", "DR"])
    globals()[f"sec12_3_nhanes_{lab}"] = scalars(
        **{c: v for c, v in zip(["reg", "HT", "Hajek", "DR"], est)},
        **{f"{c}_se": v for c, v in zip(["reg", "HT", "Hajek", "DR"], se)})
    print(lab, "\n", tab.round(3))

e = logit_ps(X1, z)
plt.hist(e[z == 1], bins=30, density=True, color="grey", label="treated")
plt.hist(e[z == 0], bins=30, density=True, histtype="step", color="k", label="control")
plt.xlabel(r"$\hat e(X)$")
plt.legend()
plt.show()
