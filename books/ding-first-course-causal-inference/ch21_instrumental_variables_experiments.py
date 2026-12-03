# %% [markdown]
# # Chapter 21 — Experiments with noncompliance: the CACE
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 21, redone
# with StatsPAI. The book's R code is
# [`original/chapter21.R`](original/chapter21.R); the Stata reference run is
# [`stata/ch21.do`](stata/ch21.do).
#
# Z is the randomised encouragement, D the treatment received, Y the outcome.
# The Wald estimator of the complier average causal effect is
# τ̂_Y / τ̂_D; its standard error comes from the delta method (Neyman's
# variance of Y − τ̂_c D, divided by |τ̂_D|) or the bootstrap; Lin's
# covariate adjustment can replace both differences in means; and the
# Fieller–Anderson–Rubin (FAR) confidence set inverts the test of
# τ_c = t, which stays valid with a weak instrument.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

from dn_data import boot_index, data, save_draws
from dnfit import lm_coef, scalars

warnings.filterwarnings("ignore")


def wald(z, d, y):
    tau_d = d[z == 1].mean() - d[z == 0].mean()
    tau_y = y[z == 1].mean() - y[z == 0].mean()
    return tau_d, tau_y, tau_y / tau_d


def wald_delta_se(z, d, y):
    tau_d, _, cace = wald(z, d, y)
    a = y - d * cace
    return np.sqrt(a[z == 1].var(ddof=1) / z.sum() + a[z == 0].var(ddof=1) / (1 - z).sum()) / abs(tau_d)


def wald_boot(z, d, y, idx):
    """Wald estimates over resamples idx (B x n), vectorised."""
    Z, D, Y = z[idx], d[idx], y[idx]
    n1 = Z.sum(1)
    n0 = Z.shape[1] - n1
    td = (Z * D).sum(1) / n1 - ((1 - Z) * D).sum(1) / n0
    ty = (Z * Y).sum(1) / n1 - ((1 - Z) * Y).sum(1) / n0
    return ty / td


def scale(X):
    return (X - X.mean(0)) / X.std(0, ddof=1)


def lin_coef(z, v, X):
    """Coefficient of z in v ~ z + X + z:X (X already centred); in a bootstrap
    resample an interaction can be aliased, and is dropped as lm() drops it."""
    A = np.column_stack([np.ones(len(z)), z, X, z[:, None] * X])
    return lm_coef(A, v)[1]


def iv_lin(z, d, y, X):
    Xs = scale(X)
    return lin_coef(z, y, Xs) / lin_coef(z, d, Xs)


def iv_lin_boot(z, d, y, X, idx):
    Xs = scale(X)
    return np.array([iv_lin(z[i], d[i], y[i], Xs[i]) for i in idx])


# %% [markdown]
# ## 21.4 Simulations: strong and weak instruments
#
# 200 units; the share of compliers π_c is 0.5, 0.2 or 0.1; the CACE is 2.
# 2000 samples per design; for each, the Wald estimate, the delta-method
# standard error and a 200-resample bootstrap standard error. The draws of Z
# and of the outcomes are saved for the Stata run, which reproduces the
# estimates and the delta-method standard errors (the per-sample bootstrap,
# 2000 × 200 resamples per design, is run here only).

# %%
rng = np.random.default_rng(21)
n, MC = 200, 2000
shares = {"05": (n // 2, n // 4), "02": (n // 5, 2 * n // 5), "01": (n // 10, 2 * n // 5)}


def design(nc, na, e0, e1, u):
    """compliers 1..nc (Y0 ~ N(1), Y1 ~ N(3)), always-takers (Y ~ N(0)), never-takers (Y ~ N(2))."""
    nn = n - nc - na
    D0 = np.r_[np.zeros(nc), np.ones(na), np.zeros(nn)]
    D1 = np.r_[np.ones(nc), np.ones(na), np.zeros(nn)]
    mu0 = np.r_[np.ones(nc), np.zeros(na), 2 * np.ones(nn)]
    Y0 = mu0 + e0
    Y1 = Y0.copy()
    Y1[:nc] = 3 + e1[:nc]
    Z = (u < 0.5).astype(float)
    return Z, Z * D1 + (1 - Z) * D0, Z * Y1 + (1 - Z) * Y0


fig, axes = plt.subplots(1, 3, figsize=(11, 3.5))
for ax, (lab, (nc, na)) in zip(axes, shares.items()):
    e0, e1, u = rng.standard_normal((MC, n)), rng.standard_normal((MC, n)), rng.random((MC, n))
    save_draws(f"ch21_wald{lab}", e0, e1, u)
    res = []
    for r in range(MC):
        Z, D, Y = design(nc, na, e0[r], e1[r], u[r])
        boot = wald_boot(Z, D, Y, rng.integers(0, n, (200, n)))
        boot = boot[np.isfinite(boot)]
        res.append((wald(Z, D, Y)[2], wald_delta_se(Z, D, Y), boot.std(ddof=1)))
    res = np.array(res)
    ok = np.isfinite(res[:, 0])
    res = res[ok]
    globals()[f"sec21_4_wald{lab}"] = scalars(mean=res[:, 0].mean(), sd=res[:, 0].std(ddof=1),
                                              delta_se=res[:, 1].mean(), n_inf=(~ok).sum())
    print(f"pi_c = 0.{lab[1]}: mean {res[:, 0].mean():.3f}, sd {res[:, 0].std(ddof=1):.3f}, "
          f"delta se {res[:, 1].mean():.3f}, bootstrap se {res[:, 2].mean():.3f}, infinite: {(~ok).sum()}")
    ax.hist(res[:, 0], bins=30, density=True, color="grey")
    ax.axvline(2, color="k")
    ax.set_title(f"pi_c = 0.{lab[1]}")
plt.show()

# %% [markdown]
# ### With two covariates: Lin's adjustment and the bootstrap
#
# 200 samples per design, 200 bootstrap resamples each (Python only; the
# Stata run reproduces the mean and sd of the estimates).

# %%
MC_lin = 200
for lab, (nc, na) in shares.items():
    X = rng.standard_normal((MC_lin, n, 2))
    e0, e1, u = rng.standard_normal((MC_lin, n)), rng.standard_normal((MC_lin, n)), rng.random((MC_lin, n))
    save_draws(f"ch21_lin{lab}", X, e0, e1, u)
    res = []
    for r in range(MC_lin):
        Xr = X[r]
        Z, D, _ = design(nc, na, e0[r], e1[r], u[r])
        Y0 = np.r_[np.ones(nc), np.zeros(na), 2 * np.ones(n - nc - na)] + e0[r] + Xr @ [1, -1]
        Y1 = Y0.copy()
        Y1[:nc] = 3 + e1[r, :nc] + Xr[:nc] @ [-1, 1]
        Y = Z * Y1 + (1 - Z) * Y0
        boot = iv_lin_boot(Z, D, Y, Xr, rng.integers(0, n, (200, n)))
        res.append((iv_lin(Z, D, Y, Xr), boot[np.isfinite(boot)].std(ddof=1)))
    res = np.array(res)
    globals()[f"sec21_4_lin{lab}"] = scalars(mean=res[:, 0].mean(), sd=res[:, 0].std(ddof=1))
    print(f"pi_c = 0.{lab[1]}: mean {res[:, 0].mean():.3f}, sd {res[:, 0].std(ddof=1):.3f}, "
          f"bootstrap se {res[:, 1].mean():.3f}")

# %% [markdown]
# ## 21.5 The FAR confidence set
#
# For every t on a grid, test τ_c = t by Neyman's test of no effect of Z on
# Y − tD; the confidence set collects the t's with p ≥ 0.05. One sample per
# design (draws saved); the book plots the p-value curves, here also the
# end points of the set over the grid.

# %%
def far_p(z, d, y, grid):
    """Two-sided p-values of Neyman's test on Y - t D for every t in grid (vectorised)."""
    A = y[None, :] - grid[:, None] * d[None, :]
    a1, a0 = A[:, z == 1], A[:, z == 0]
    t = (a1.mean(1) - a0.mean(1)) / np.sqrt(a1.var(1, ddof=1) / a1.shape[1] + a0.var(1, ddof=1) / a0.shape[1])
    return 2 * norm.sf(np.abs(t))


fig, axes = plt.subplots(3, 1, figsize=(6, 8))
bounds = {"05": (0, 5), "02": (-4, 30), "01": (-10, 25)}
for ax, (lab, (nc, na)) in zip(axes, shares.items()):
    e0, e1, u = rng.standard_normal((3, n))
    save_draws(f"ch21_far{lab}", e0, e1, u)
    Z, D, Y = design(nc, na, e0, e1, u)
    lo, hi = bounds[lab]
    grid = np.round(np.arange(lo, hi + 1e-9, 0.001), 3)
    p = far_p(Z, D, Y, grid)
    keep = grid[p >= 0.05]
    globals()[f"sec21_5_far{lab}"] = scalars(lower=keep.min(), upper=keep.max())
    print(lab, keep.min(), keep.max())
    ax.plot(grid, p, "k")
    ax.axhline(0.05, ls="--")
    ax.set_title(f"pi_c = 0.{lab[1]}")
plt.tight_layout()
plt.show()

# %% [markdown]
# Check one point of the grid against `sp.difference_in_means`.

# %%
df_chk = pd.DataFrame({"z": Z, "a": Y - 2 * D})
chk = sp.difference_in_means(df_chk, "a", "z")
assert np.isclose(2 * norm.sf(abs(chk.estimate / chk.se)), far_p(Z, D, Y, np.array([2.0]))[0])

# %% [markdown]
# ## 21.6 The JOBS II job-search intervention
#
# Z: assigned to the training workshops; D: attended; Y: job-search
# self-efficacy. Covariates: sex, age, marital status, race, education and
# income, the factors as R's treatment-contrast dummies.
#
# StatsPAI: `sp.ivreg` for the Wald estimate, `sp.difference_in_means` for
# the delta-method standard error, `sp.lm_lin` for the covariate-adjusted
# differences; 1000 bootstrap resamples shared with Stata.
#
# Stata: `ivregress 2sls job_seek (comply = treat)`; the rest in Mata.

# %%
jobs = data("jobsdata")
z, d, y = (jobs[c].to_numpy(float) for c in ("treat", "comply", "job_seek"))
X = pd.get_dummies(jobs[["sex", "age", "marital", "nonwhite", "educ", "income"]],
                   columns=["marital", "nonwhite", "educ", "income"], drop_first=True).astype(float)
X = X.to_numpy()

iv = sp.ivreg("job_seek ~ (comply ~ treat)", data=jobs)
tau_d, tau_y, cace = wald(z, d, y)
assert np.isclose(iv.params["comply"], cace)
jobs["adj"] = y - d * cace
delta_se = sp.difference_in_means(jobs, "adj", "treat").se / abs(tau_d)

idx = boot_index("ch21_jobs_boot", 1000, len(jobs), seed=2121)
boot_se = wald_boot(z, d, y, idx).std(ddof=1)
Xs = scale(X)
xn = [f"x{j}" for j in range(Xs.shape[1])]
dfl = pd.concat([pd.DataFrame(Xs, columns=xn), jobs[["treat", "comply", "job_seek"]]], axis=1)
lin_cace = (sp.lm_lin(dfl, "job_seek", "treat", xn).estimate
            / sp.lm_lin(dfl, "comply", "treat", xn).estimate)
lin_se = iv_lin_boot(z, d, y, X, idx).std(ddof=1)
res = pd.DataFrame([[cace, delta_se], [cace, boot_se], [lin_cace, lin_se]],
                   index=["delta", "bootstrap", "with covariates"], columns=["est", "se"])
res["lower CI"], res["upper CI"] = res.est - 1.96 * res.se, res.est + 1.96 * res.se
print(res.round(3))
sec21_6_jobs = scalars(cace=cace, delta_se=delta_se, boot_se=boot_se, lin_cace=lin_cace, lin_se=lin_se)

# %% [markdown]
# ### FAR confidence sets for the JOBS II data
#
# Without covariates: Neyman's test on Y − tD. With covariates: Lin's
# estimator of the effect of Z on Y − tD, with the super-population standard
# error of Chapter 9 (`sp.lm_lin(vce="hc3", superpopulation=True)`; the
# book's `linestimator` uses `hccm`'s HC3).

# %%
grid = np.round(np.arange(-0.2, 0.4 + 1e-9, 0.001), 3)
p0 = far_p(z, d, y, grid)
px = []
for t in grid:
    dfl["a"] = y - t * d
    r = sp.lm_lin(dfl, "a", "treat", xn, vce="hc3", superpopulation=True)
    px.append(2 * norm.sf(abs(r.estimate / r.se)))
px = np.array(px)
ar, arx = grid[p0 >= 0.05], grid[px >= 0.05]
sec21_6_far = scalars(lower=ar.min(), upper=ar.max(), lower_x=arx.min(), upper_x=arx.max())
print(pd.DataFrame([[ar.min(), ar.max()], [arx.min(), arx.max()]],
                   index=["without covariates", "with covariates"], columns=["lower CI", "upper CI"]))
fig, axes = plt.subplots(2, 1, figsize=(7, 6))
for ax, p, t in zip(axes, (p0, px), ("without covariates", "with covariates")):
    ax.plot(grid, p, "k")
    ax.axhline(0.05, ls="--")
    ax.set_title(t)
plt.tight_layout()
plt.show()
