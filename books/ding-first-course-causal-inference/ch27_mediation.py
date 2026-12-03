# %% [markdown]
# # Chapter 27 — Mediation analysis: natural direct and indirect effects
#
# Peng Ding, *A First Course in Causal Inference* (2024), Chapter 27, redone
# with StatsPAI. The book's R code is
# [`original/chapter27.R`](original/chapter27.R); the Stata reference run is
# [`stata/ch27.do`](stata/ch27.do).
#
# The Baron–Kenny product method: regress the mediator M on Z and X, the
# outcome Y on Z, M and X; the natural direct effect is the coefficient of Z
# in the outcome model, the natural indirect effect the product of the
# coefficient of Z in the mediator model and that of M in the outcome model.
# Standard errors: HC3 (`hccm`'s default) and the delta method.

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data, save_draws
from dnfit import scalars

warnings.filterwarnings("ignore")


def ols_hc3(y, A):
    """Coefficients and HC3 standard errors (A holds the constant)."""
    XXi = np.linalg.inv(A.T @ A)
    b = XXi @ A.T @ y
    e = y - A @ b
    h = np.einsum("ij,jk,ik->i", A, XXi, A)
    V = XXi @ (A.T * (e / (1 - h)) ** 2) @ A @ XXi
    return b, np.sqrt(np.diag(V))


def bk_mediation(Z, M, Y, X):
    one = np.ones(len(Z))
    a, sa = ols_hc3(M, np.column_stack([one, Z, X]))
    c, sc = ols_hc3(Y, np.column_stack([one, Z, M, X]))
    nde, nie = c[1], c[2] * a[1]
    return np.array([nde, nie, sc[1], np.sqrt(sc[2] ** 2 * a[1] ** 2 + c[2] ** 2 * sa[1] ** 2)])


# %% [markdown]
# ## 27.4 Simulations
#
# 1000 samples of 200 units each, with both, one or none of the paths
# Z → M → Y present. Mean and sd of the NDE and NIE estimates and the mean of
# their standard errors; the draws are saved for the Stata run.

# %%
rng = np.random.default_rng(27)
n, MC = 200, 1000
designs = {"11": (1, 1), "10": (1, 0), "00": (0, 0)}   # (Z -> M, M -> Y)
fig, axes = plt.subplots(3, 2, figsize=(9, 8))
for row, (lab, (zm, my)) in zip(axes, designs.items()):
    u, x, em, ey = rng.random((MC, n)), rng.standard_normal((MC, n)), rng.standard_normal((MC, n)), rng.standard_normal((MC, n))
    save_draws(f"ch27_sim{lab}", u, x, em, ey)
    res = []
    for r in range(MC):
        Z = (u[r] < 0.5).astype(float)
        M = zm * Z + x[r] + em[r]
        Y = Z + my * M + x[r] + ey[r]
        res.append(bk_mediation(Z, M, Y, x[r][:, None]))
    res = np.array(res)
    globals()[f"sec27_4_sim{lab}"] = scalars(
        nde_mean=res[:, 0].mean(), nde_sd=res[:, 0].std(ddof=1), nde_se=res[:, 2].mean(),
        nie_mean=res[:, 1].mean(), nie_sd=res[:, 1].std(ddof=1), nie_se=res[:, 3].mean())
    print(lab, np.round([res[:, 0].mean(), res[:, 0].std(ddof=1), res[:, 2].mean(),
                         res[:, 1].mean(), res[:, 1].std(ddof=1), res[:, 3].mean()], 3))
    row[0].hist(res[:, 0], bins=20, density=True)
    row[0].set_xlabel("NDE")
    row[1].hist(res[:, 1], bins=20, density=True)
    row[1].set_xlabel("NIE")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## 27.5 The JOBS II data
#
# Z = treatment, M = job-search self-efficacy, Y = depression after the
# intervention; covariates with R's treatment-contrast dummies for the
# factors. `sp.regress(robust="hc3")` fits both models; `sp.mediate` gives the
# same two point estimates (its bootstrap inference is not the book's).
#
# Stata: `regress job_seek treat x*, vce(hc3)`; `regress depress2 treat job_seek x*, vce(hc3)`

# %%
jobs = data("jobsdata")
Xdf = pd.get_dummies(jobs[["econ_hard", "depress1", "sex", "age", "occp", "marital", "nonwhite", "educ", "income"]],
                     columns=["occp", "marital", "nonwhite", "educ", "income"], drop_first=True).astype(float)
xcols = [f"x{j}" for j in range(Xdf.shape[1])]
Xdf.columns = xcols
dfj = pd.concat([jobs[["treat", "job_seek", "depress2"]], Xdf], axis=1)
med = sp.regress("job_seek ~ treat + " + " + ".join(xcols), data=dfj, robust="hc3")
out = sp.regress("depress2 ~ treat + job_seek + " + " + ".join(xcols), data=dfj, robust="hc3")
a, sa = med.params["treat"], med.std_errors["treat"]
c, sc = out.params["job_seek"], out.std_errors["job_seek"]
nde, nde_se = out.params["treat"], out.std_errors["treat"]
nie, nie_se = c * a, np.sqrt(sc ** 2 * a ** 2 + c ** 2 * sa ** 2)
res = pd.DataFrame([[nde, nde_se, nde / nde_se], [nie, nie_se, nie / nie_se]],
                   index=["NDE", "NIE"], columns=["est", "se", "t"])
print(res.round(3))
assert np.allclose(bk_mediation(dfj.treat.to_numpy(float), dfj.job_seek.to_numpy(), dfj.depress2.to_numpy(),
                                Xdf.to_numpy()), [nde, nie, nde_se, nie_se])
sec27_5_jobs = scalars(nde=nde, nie=nie, nde_se=nde_se, nie_se=nie_se)
bk = sp.mediate(dfj, "depress2", "treat", "job_seek", xcols, n_boot=200)
assert np.isclose(bk.model_info["acme"], nie) and np.isclose(bk.model_info["ade"], nde)
print(bk.detail)
