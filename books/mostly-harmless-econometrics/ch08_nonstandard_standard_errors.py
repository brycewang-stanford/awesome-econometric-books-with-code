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
# # Chapter 8 — Nonstandard Standard Error Issues
#
# Joshua Angrist and Jörn-Steffen Pischke, *Mostly Harmless Econometrics*
# (2009), Chapter 8, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch08.do`](stata/ch08.do) runs the same analysis in
# Stata; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Table 8.1.1 follows the design of the authors' `mc_robust.do`. Its normal
# draws are made once by `mhe_data.py` (2,000 replications per panel; the
# authors use 10,000), so Stata and StatsPAI estimate exactly the same
# samples. Table 8.2.1 is the authors' `krueger.do` on the public STAR
# file.
#
# Original code for this chapter: [`brl.ado`](original/BRL_Moulton/brl.ado),
# [`moulton.ado`](original/BRL_Moulton/moulton.ado),
# [`krueger.do`](original/krueger.do) and
# [`mc_robust.do`](original/mc_robust.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import stats
from mhe_data import read_data
from star import krueger_kindergarten

# %% [markdown]
# ## Table 8.1.1 — Monte Carlo results for robust standard error estimates
#
# Thirty observations, three of them with x = 1. The residual standard
# deviation is 1 when x = 1 and 0.5 (panel A, lots of heteroskedasticity),
# 0.85 (B, little) or 1 (C, none) when x = 0; the true coefficient is 0.
# For each replication: the conventional standard error, HC0–HC3, and the
# larger of the conventional one and each HC estimate. Stata:
# ```stata
# gen x = i/30 > .9
# gen y = (1 - a + a*x)*e
# reg y x in `f'/`l'
# reg y x in `f'/`l', robust      // HC1; HC0 = sqrt(28/30) x HC1
# reg y x in `f'/`l', hc2
# reg y x in `f'/`l', hc3
# ```

# %%
mc = read_data("mc_robust.csv").sort_values(["panel", "rep", "i"])
n, df_r = 30, 28
mc["x"] = (mc.i / n > 0.9).astype(float)
mc["a"] = mc.panel.map({1: 0.5, 2: 0.15, 3: 0.0})
mc["y"] = (1 - mc.a + mc.a * mc.x) * mc.e

rows = []
for (p, r), d in mc.groupby(["panel", "rep"], sort=True):
    row = {"panel": p}
    for name, vce in [("conv", "nonrobust"), ("hc0", "hc0"), ("hc1", "hc1"), ("hc2", "hc2"), ("hc3", "hc3")]:
        m = sp.regress("y ~ x", data=d, robust=vce)
        row["b"], row[name] = m.params["x"], m.std_errors["x"]
    rows.append(row)
sims = pd.DataFrame(rows)
for j in range(4):
    sims[f"max{j}"] = np.maximum(sims.conv, sims[f"hc{j}"])

estimators = ["conv", "hc0", "hc1", "hc2", "hc3", "max0", "max1", "max2", "max3"]
labels = {"conv": "Conventional", "hc0": "HC0", "hc1": "HC1", "hc2": "HC2", "hc3": "HC3",
          "max0": "max(Conv, HC0)", "max1": "max(Conv, HC1)", "max2": "max(Conv, HC2)", "max3": "max(Conv, HC3)"}
tables = {}
for p, d in sims.groupby("panel"):
    globals()[f"ex8_1_1_p{p}_b_mean"], globals()[f"ex8_1_1_p{p}_b_sd"] = d.b.mean(), d.b.std()
    out = {"Beta_1": [d.b.mean(), d.b.std(), np.nan, np.nan]}
    for s in estimators:
        t = (d.b / d[s]).abs()
        rz = (stats.norm.cdf(t) > 0.975).mean()
        rt = (stats.t.sf(t, df_r) <= 0.025).mean()
        globals()[f"ex8_1_1_p{p}_{s}_mean"], globals()[f"ex8_1_1_p{p}_{s}_sd"] = d[s].mean(), d[s].std()
        globals()[f"ex8_1_1_p{p}_{s}_rej_z"], globals()[f"ex8_1_1_p{p}_{s}_rej_t"] = rz, rt
        out[labels[s]] = [d[s].mean(), d[s].std(), rz, rt]
    tables[p] = pd.DataFrame(out, index=["Mean", "SD", "Reject (normal)", "Reject (t)"]).T
for p, title in [(1, "A. Lots of heteroskedasticity"), (2, "B. Little heteroskedasticity"), (3, "C. No heteroskedasticity")]:
    print(title)
    print(tables[p].round(3), "\n")

# %% [markdown]
# With heteroskedasticity and an unbalanced design, every standard error is
# too small on average (the estimate's sampling standard deviation is 0.58
# in panel A) and a true null is rejected far more often than 5%; HC0 is
# worst, HC3 least bad. Taking the larger of the conventional and the robust
# standard error helps; without heteroskedasticity (panel C) the robust
# estimators over-reject while the conventional one is right.
#
# ## Table 8.2.1 — Standard errors for class size effects in the STAR data
#
# Kindergarten percentile scores on (imputed) class size: 5,743 pupils in
# 318 classes. Stata (`krueger.do`):
# ```stata
# reg pscore cs, robust
# predict r, res
# loneway r classid
# collapse cs, by(classid)
# local m = 1 + (r(Var)/r(mean) + r(mean) - 1)*`rho'
# moulton pscore cs, cluster(classid) moulton
# moulton pscore cs, cluster(classid)
# reg pscore cs, cluster(classid)
# brl pscore cs, cluster(classid)
# areg pscore, absorb(classid)
# predict hat
# gen ry = pscore - hat + _b[_cons]
# collapse (mean) ry cs (sum) n, by(classid)
# reg ry cs [aw=n]
# ```
# StatsPAI has no Moulton correction; the two versions of Pischke's
# `moulton.ado` are written out below (the default uses `loneway`'s
# intraclass correlations; the `moulton` option uses Moulton's own formula,
# bounded to [0, 1]). The bootstrap row of `krueger.do` is left out: Stata
# and Python draw different resamples.

# %%
k = krueger_kindergarten(read_data("webstar.dta"))
k = k[(k.cs <= 27) & k.pscore.notna()].copy()
k["n"] = 1

ex8_2_1_robust = sp.regress("pscore ~ cs", data=k, robust="hc1")
k["r"] = np.asarray(ex8_2_1_robust.residuals(), dtype=float)
lw = sp.loneway(k, "r", "classid")
rho = lw.to_dict()["estimates"]["icc"]
ex8_2_1_rho_resid = rho
classes = k.groupby("classid")["cs"].mean()
ex8_2_1_nclass = len(classes)
ex8_2_1_cs_mean, ex8_2_1_cs_var = classes.mean(), classes.var()
ex8_2_1_moulton_factor = 1 + (ex8_2_1_cs_var / ex8_2_1_cs_mean + ex8_2_1_cs_mean - 1) * rho
ex8_2_1_moulton_hand = np.sqrt(ex8_2_1_moulton_factor) * ex8_2_1_robust.std_errors["cs"]


class Fit:
    """Coefficients and standard errors, for the parity check."""

    def __init__(self, params, std_errors, nobs):
        self.params, self.std_errors, self.nobs = params, std_errors, nobs


def pischke_moulton(d, y, x, cluster, moulton_icc=False):
    """moulton.ado (Pischke, v2.3) for one regressor."""
    ols = sp.regress(f"{y} ~ {x}", data=d)
    e = np.asarray(ols.residuals(), dtype=float)
    sizes = d.groupby(cluster).size()
    nmean, nvar = sizes.mean(), sizes.var()
    n1sum = float((sizes * (sizes - 1)).sum())

    def cross(v):  # sum over clusters of sum_{i != k} v_i v_k
        s = pd.Series(v, index=d.index).groupby(d[cluster])
        return float((s.sum() ** 2 - s.apply(lambda a: (a**2).sum())).sum())

    if moulton_icc:
        df_r = len(d) - 2
        rvar = (e @ e) / df_r                      # Root MSE squared
        rho_r = min(max(cross(e) / (rvar * n1sum), 0), 1)
        xv = d[x].to_numpy(float)
        xvar = xv.var(ddof=1) * (len(d) - 1) / df_r
        rho_x = min(max(cross(xv - xv.mean()) / (xvar * n1sum), 0), 1)
    else:
        rho_r = sp.loneway(d.assign(_r=e), "_r", cluster).to_dict()["estimates"]["icc"]
        within_sd = d.groupby(cluster)[x].std().fillna(0)
        rho_x = 1.0 if np.allclose(within_sd, 0) else sp.loneway(d, x, cluster).to_dict()["estimates"]["icc"]
    factor = pd.Series({x: 1 + (nvar / nmean + nmean - 1) * rho_r * rho_x,
                        "Intercept": 1 + (nvar / nmean + nmean - 1) * rho_r})
    p = ols.params[[x, "Intercept"]]
    se = ols.std_errors[[x, "Intercept"]] * np.sqrt(factor[[x, "Intercept"]])
    return Fit(p, se, len(d))


ex8_2_1_moulton_param = pischke_moulton(k, "pscore", "cs", "classid", moulton_icc=True)
ex8_2_1_moulton = pischke_moulton(k, "pscore", "cs", "classid")
ex8_2_1_cluster = sp.regress("pscore ~ cs", data=k, cluster="classid")
brl = sp.cr2_se(sp.regress("pscore ~ cs", data=k), data=k, cluster="classid")
ex8_2_1_brl_b = brl.params["cs"]
ex8_2_1_brl_se, ex8_2_1_brl_se_cons = brl.std_errors["cs"], brl.std_errors["Intercept"]

# The two-step estimator. After areg, Stata's `predict` leaves out the
# absorbed class effects, so `hat` is the constant and `ry` is the score
# itself: the second step regresses class means on class size, weighted by
# class size.
cells = k.groupby("classid").agg(ry=("pscore", "mean"), cs=("cs", "mean"), n=("n", "sum")).reset_index()
ex8_2_1_group = sp.regress("ry ~ cs", data=cells, weights="n")

print(f"coefficient on class size: {ex8_2_1_robust.params['cs']:.3f}")
print(pd.Series({
    "Robust (HC1)": ex8_2_1_robust.std_errors["cs"],
    "Parametric Moulton (by hand)": ex8_2_1_moulton_hand,
    "Moulton, Moulton's ICC formula": ex8_2_1_moulton_param.std_errors["cs"],
    "Moulton, loneway ICC": ex8_2_1_moulton.std_errors["cs"],
    "Clustered": ex8_2_1_cluster.std_errors["cs"],
    "BRL (CR2)": ex8_2_1_brl_se,
    "Group means, weighted": ex8_2_1_group.std_errors["cs"],
}, name="standard error").round(3))

# %% [markdown]
# Ignoring the clustering of pupils in classes understates the standard
# error by more than half: 0.090 against 0.22–0.24 for every estimator that
# allows for it (book: .090, .222, .230, .232, .236, .226). The class-size
# intraclass correlation is close to 1 (class size is the same for all
# classmates) and that of the residual is 0.31, with about 18 pupils per
# class: the Moulton factor is 7.
