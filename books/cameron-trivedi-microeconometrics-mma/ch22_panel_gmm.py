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
# # Chapter 22 — Linear Panel Models: Extensions (panel GMM)
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 22.3 (`mma22p1pangmm.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch22.do`](stata/ch22.do).
#
# The PSID hours equation in first differences (Table 22.2), 1981–1988:
# $\Delta \ln h_{it}$ on $\Delta \ln w_{it}$ and the differenced controls
# (kids, age, age squared, disability), with no intercept. All five
# regressors are instrumented by their levels lagged once and twice (and
# the wage lagged twice): either the nine instruments in every year ("base
# case") or interacted with year dummies (72 "stacked" instruments). The
# two-step GMM estimator with a panel-robust weighting matrix is computed by
# hand, as in the book's `panelgmm` program.
#
# Original code for this chapter:
# [`mma22p1pangmm.do`](original/mma22p1pangmm.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import Fit, scalars

mom = read("MOMprecise.dat", names="lnhr lnwg kids ageh agesq disab id year".split())
g = mom.groupby("id")
for v in ("lnhr", "lnwg", "kids", "ageh", "agesq", "disab"):
    mom[f"d{v}"] = g[v].diff()
for v in ("kids", "ageh", "agesq", "disab"):
    mom[f"{v}l1"], mom[f"{v}l2"] = g[v].shift(1), g[v].shift(2)
mom["lnwgl2"] = g.lnwg.shift(2)
lagvars = ["agehl1", "agesql1", "kidsl1", "disabl1", "agehl2", "agesql2", "kidsl2", "disabl2", "lnwgl2"]
for i in range(1, 9):
    for k, v in enumerate(lagvars, start=1):
        mom[f"z{k}y{i}"] = np.where(mom.year == 1980 + i, mom[v], 0.0)
d = mom[mom.year >= 1981].reset_index(drop=True)

XREG = ["dlnwg", "dkids", "dageh", "dagesq", "ddisab"]
ZBASE = ["kidsl1", "agehl1", "agesql1", "disabl1", "agehl2", "kidsl2", "agesql2", "disabl2", "lnwgl2"]
ZSTACK = [f"z{k}y{i}" for i in range(1, 9) for k in range(1, 10)]
X = " + ".join(XREG)
print(d[["dlnhr"] + XREG].describe().T.round(4))

# %% [markdown]
# ## Table 22.2 — OLS and 2SLS in first differences
#
# Default, heteroskedasticity-robust and panel-robust (cluster on the
# individual) standard errors.

# %%
for suf, kw in (("", {}), ("_het", {"robust": "hc1"}), ("_panel", {"cluster": "id"})):
    globals()[f"sec22_3_ols{suf}"] = sp.regress(f"dlnhr ~ {X} - 1", data=d, **kw)
    for name, Z in (("base", ZBASE), ("stack", ZSTACK)):
        globals()[f"sec22_3_iv_{name}{suf}"] = sp.ivreg(f"dlnhr ~ ({X} ~ {' + '.join(Z)}) - 1", data=d, **kw)
print(pd.DataFrame({k: globals()[f"sec22_3_{k}_panel"].params for k in ("ols", "iv_base", "iv_stack")}).round(4))

# %% [markdown]
# ## Table 22.2 — two-step GMM with a panel-robust weighting matrix
#
# $S = \sum_i Z_i'\hat u_i \hat u_i' Z_i$ from the 2SLS residuals;
# $\hat\beta_{GMM} = (X'Z S^{-1} Z'X)^{-1} X'Z S^{-1} Z'y$; its variance
# $(X'Z \tilde S^{-1} Z'X)^{-1}$ with $\tilde S$ from the GMM residuals, and
# Hansen's test of the overidentifying restrictions
# $\tilde u'Z \tilde S^{-1} Z'\tilde u$. The 2SLS panel-robust variance is
# the sandwich without small-sample factors.

# %%
def cluster_S(Zm, u, ids):
    zu = pd.DataFrame(Zm * u[:, None]).groupby(ids).sum().to_numpy()
    return zu.T @ zu


def panel_gmm(Z):
    Zm, Xm, y, ids = d[Z].to_numpy(), d[XREG].to_numpy(), d.dlnhr.to_numpy(), d.id.to_numpy()
    ZZi = np.linalg.inv(Zm.T @ Zm)
    ZX, Zy = Zm.T @ Xm, Zm.T @ y
    A = np.linalg.inv(ZX.T @ ZZi @ ZX)
    b2sls = A @ ZX.T @ ZZi @ Zy
    u = y - Xm @ b2sls
    S = cluster_S(Zm, u, ids)
    v2sls = A @ ZX.T @ ZZi @ S @ ZZi @ ZX @ A
    Si = np.linalg.inv(S)
    bgmm = np.linalg.solve(ZX.T @ Si @ ZX, ZX.T @ Si @ Zy)
    ug = y - Xm @ bgmm
    S2i = np.linalg.inv(cluster_S(Zm, ug, ids))
    vgmm = np.linalg.inv(ZX.T @ S2i @ ZX)
    uZ = ug @ Zm
    k = len(XREG)
    return (Fit(pd.Series(b2sls, index=XREG), pd.Series(np.sqrt(np.diag(v2sls)), index=XREG), len(d)),
            Fit(pd.Series(bgmm, index=XREG), pd.Series(np.sqrt(np.diag(vgmm)), index=XREG), len(d)),
            scalars(rmse_2sls=np.sqrt(u @ u / (len(d) - k)), rmse_gmm=np.sqrt(ug @ ug / (len(d) - k)),
                    overid=float(uZ @ S2i @ uZ), dof=len(Z) - k))


for name, Z in (("base", ZBASE), ("stack", ZSTACK)):
    a, b, c = panel_gmm(Z)
    globals()[f"sec22_3_2sls_{name}_byhand"], globals()[f"sec22_3_gmm_{name}"] = a, b
    globals()[f"sec22_3_gmm_{name}_stats"] = c
print(pd.DataFrame({"GMM base": sec22_3_gmm_base.params, "s.e.": sec22_3_gmm_base.std_errors,
                    "GMM stacked": sec22_3_gmm_stack.params, "s.e. ": sec22_3_gmm_stack.std_errors}).round(4))
print("overidentification:", sec22_3_gmm_base_stats.params[["overid", "dof"]].round(3).to_dict(),
      sec22_3_gmm_stack_stats.params[["overid", "dof"]].round(3).to_dict())

# %% [markdown]
# For comparison, `sp.iv(method="gmm", cluster="id")`, StatsPAI's
# two-step efficient GMM with a cluster-robust weighting matrix, gives the
# same coefficients; its reported variance is the robust sandwich at the
# first-step weight (Stata's `ivregress gmm, wmatrix(cluster id)`), not the
# book's $(X'Z\tilde S^{-1}Z'X)^{-1}$.

# %%
gm = sp.iv(f"dlnhr ~ ({X} ~ {' + '.join(ZBASE)}) - 1", data=d, method="gmm", cluster="id")
print(pd.DataFrame({"sp.iv gmm": gm.params, "by hand": sec22_3_gmm_base.params}).round(6))

# %% [markdown]
# ## Weak instruments: first-stage fit and Shea's partial $R^2$

# %%
def first_stage(v, Z, **kw):
    f = sp.regress(f"{v} ~ {' + '.join(Z)}", data=d, **kw)
    t = sp.test(f, [f"{z} = 0" for z in Z])
    return scalars(r2=f.r2, F=t["statistic"])


sec22_3_fs_dlnwg_base_panel = first_stage("dlnwg", ZBASE, cluster="id")
sec22_3_fs_dlnwg_base = first_stage("dlnwg", ZBASE)
sec22_3_fs_dlnwg_stack_panel = first_stage("dlnwg", ZSTACK, cluster="id")
sec22_3_fs_dlnwg_stack = first_stage("dlnwg", ZSTACK)
for v in XREG[1:]:
    globals()[f"sec22_3_fs_{v}_stack_panel"] = first_stage(v, ZSTACK, cluster="id")

x1res = sp.regress("dlnwg ~ dkids + dageh + dagesq + ddisab", data=d).residuals()
hat = pd.DataFrame({f"{v}hat": sp.regress(f"{v} ~ {' + '.join(ZBASE)}", data=d).fitted_values() for v in XREG})
x1hatres = sp.regress("dlnwghat ~ dkidshat + dagehhat + dagesqhat + ddisabhat", data=hat).residuals()
sec22_3_shea = np.corrcoef(x1res, x1hatres)[0, 1] ** 2
print("first stage of dlnwg, base case: R2", round(sec22_3_fs_dlnwg_base.params["r2"], 4),
      " F", round(sec22_3_fs_dlnwg_base.params["F"], 3), "  Shea partial R2", round(sec22_3_shea, 4))
