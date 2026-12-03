# %% [markdown]
# # Chapter 6 — Rerandomization and regression adjustment
#
# The book's R code is [`original/chapter06.R`](original/chapter06.R); the
# Stata reference run is [`stata/ch06.do`](stata/ch06.do).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

from dn_data import data, save_draws
from dnfit import scalars

warnings.filterwarnings("ignore")

# %% [markdown]
# ## 6.4 Angrist et al. (2009): Neyman's and Lin's estimators
#
# The control group and the group offered support services and fellowships
# (`sfsp`); the missing first-year GPAs are replaced by the mean. Lin's
# estimator regresses on the treatment, the centred covariates and their
# interactions; both use HC2 standard errors.
#
# Stata: `regress y z, vce(hc2)` · `regress y z c.x1##c.x2 ... , vce(hc2)` (fully interacted)

# %%
star = data("star")
a2 = star[(star["control"] == 1) | (star["sfsp"] == 1)].copy()
a2["y"] = a2["GPA_year1"].fillna(a2["GPA_year1"].mean())
a2["z"] = a2["sfsp"]
neyman = sp.regress("y ~ z", data=a2, robust="hc2")
lin = sp.lm_lin(a2, "y", "z", ["female", "gpa0"], vce="hc2")
rows = {"Neyman": (neyman.params["z"], neyman.std_errors["z"]), "Lin": (lin.estimate, lin.se)}
res = pd.DataFrame(rows, index=["estimate", "se"]).T
res["t"] = res["estimate"] / res["se"]
res["p"] = 2 * norm.sf(res["t"].abs())
print(res.round(3))
sec6_4_neyman = scalars(**res.loc["Neyman"])
sec6_4_lin = scalars(**res.loc["Lin"])

# %% [markdown]
# ## 6.4 Rerandomization and regression adjustment: a simulation
#
# Potential outcomes are imputed from quadratic regressions in the two arms
# plus noise (scaled by 0.1 and 0.25 of the residual standard deviations).
# The treatment is either completely randomized or rerandomized until the
# Mahalanobis distance between the arms' covariate means is below 0.05; the
# effect is estimated by the difference in means and by Lin's regression,
# 2,000 times. R's `predict(y1lm, data = data2)` ignores `data =` and returns
# the fitted values of the (weighted) fit for every unit, which is what the
# scripts use. The book shows violin plots; the means and standard
# deviations of the four estimators' errors are compared. NumPy draws every
# assignment and noise term (seed 6) and the do-file reads them.

# %%
rng = np.random.default_rng(6)
x = a2[["female", "gpa0"]].to_numpy(float)
x = (x - x.mean(0)) / x.std(0, ddof=1)
y = a2["y"].to_numpy()
z = a2["z"].to_numpy(float)
n, n1 = len(z), int(z.sum())
n0 = n - n1
X2 = np.column_stack([np.ones(n), x, x ** 2])
fits = {}
for arm, w in (("1", z), ("0", 1 - z)):
    sub = w == 1
    b = np.linalg.lstsq(X2[sub], y[sub], rcond=None)[0]
    e = y[sub] - X2[sub] @ b
    fits[arm] = (X2 @ b, np.sqrt(e @ e / (sub.sum() - X2.shape[1])))
covx = np.cov(x, rowvar=False)


def mahalanobis2(zz):
    diff = x[zz == 1].mean(0) - x[zz == 0].mean(0)
    return diff @ np.linalg.solve(n / (n1 * n0) * covx, diff)


def rem(zz):
    zz = rng.permutation(zz)
    while mahalanobis2(zz) > 0.05:
        zz = rng.permutation(zz)
    return zz


Xl = None


def lin_coef(Z, Y):
    """Coefficient of z in y ~ z * x for every row of Z (closed-form OLS)."""
    out = np.empty(len(Z))
    for r in range(len(Z)):
        D = np.column_stack([np.ones(n), Z[r], x, Z[r][:, None] * x])
        out[r] = np.linalg.lstsq(D, Y[r], rcond=None)[0][1]
    return out


MC = 2000
summary = {}
for rescale in (0.1, 0.25):
    e1, e0 = rng.standard_normal(n), rng.standard_normal(n)
    y1 = fits["1"][0] + e1 * fits["1"][1] * rescale
    y0 = fits["0"][0] + e0 * fits["0"][1] * rescale
    tau = (y1 - y0).mean()
    Zc = np.array([rng.permutation(z) for _ in range(MC)])
    Zr = np.array([rem(z) for _ in range(MC)])
    save_draws(f"ch06_{int(rescale * 100)}", e1, e0, Zc, Zr)
    est = {}
    for lab, Z in (("cre", Zc), ("rem", Zr)):
        Y = Z * y1 + (1 - Z) * y0
        est[lab + "_N"] = (Z * Y).sum(1) / n1 - ((1 - Z) * Y).sum(1) / n0 - tau
        est[lab + "_L"] = lin_coef(Z, Y) - tau
    summary[rescale] = est

fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for a, (rs, est) in zip(ax, summary.items()):
    a.violinplot(list(est.values()), showmedians=True)
    a.set_xticks(range(1, 5), list(est.keys()))
    a.axhline(0, color="grey")
    a.set_title(f"rescale = {rs}")
plt.show()
sec6_4_rem10 = scalars(**{f"{k}_{s}": f(v) for k, v in summary[0.1].items()
                          for s, f in (("mean", np.mean), ("sd", lambda u: np.std(u, ddof=1)))})
sec6_4_rem25 = scalars(**{f"{k}_{s}": f(v) for k, v in summary[0.25].items()
                          for s, f in (("mean", np.mean), ("sd", lambda u: np.std(u, ddof=1)))})
print(sec6_4_rem10.params.round(4))
print(sec6_4_rem25.params.round(4))
