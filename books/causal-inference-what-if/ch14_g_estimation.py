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
# # Chapter 14 — G-estimation of Structural Nested Models
#
# Hernán and Robins, *Causal Inference: What If*, Programs 14.1–14.3, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch14.do`](stata/ch14.do) runs `chapter14.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.g_estimation` estimates a one-parameter ψ, but without observation
# weights, effect modification or the confidence interval by grid search,
# all of which this chapter uses. So the grid search refits `sp.logit` for
# each value of ψ, and the closed form is written out.
#
# Original code for this chapter:
# [`chapter14.ipynb`](original/python/chapter14.ipynb),
# [`chapter14.R`](original/r/chapter14.R),
# [`chapter14.sas`](original/sas/chapter14.sas) and
# [`chapter14.do`](original/stata/chapter14.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from whatif_data import read_data
from whatiffit import COVARS, COVAR_NAMES, pick, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
nhefs = read_data()
nhefs["cens"] = nhefs.wt82.isna().astype(float)

# %% [markdown]
# ## Program 14.1 — Extreme values of the outcome and censoring weights

# %%
ranked = nhefs.dropna(subset=["wt82_71"]).sort_values("wt82_71", kind="stable")
for j in range(1, 6):
    globals()[f"ex14_1_low{j}"] = float(ranked.wt82_71.iloc[j - 1])
    globals()[f"ex14_1_lowid{j}"] = float(ranked.seqn.iloc[j - 1])
    globals()[f"ex14_1_high{j}"] = float(ranked.wt82_71.iloc[len(ranked) - 5 + j - 1])
    globals()[f"ex14_1_highid{j}"] = float(ranked.seqn.iloc[len(ranked) - 5 + j - 1])
cm = sp.glm(f"cens ~ qsmk + {COVARS}", data=nhefs, family="binomial")
ex14_1_cens = pick(cm, ["qsmk"] + COVAR_NAMES)
pr_cens = f32(cm.predict(nhefs))
nhefs["w_cens"] = np.where(nhefs.cens == 0, f32(1 / (1 - pr_cens)), np.nan)
ex14_1_wcens = summ(nhefs.dropna(subset=["w_cens"]), ["w_cens"])
d = nhefs[nhefs.wt82.notna()].copy()
ex14_1_y = summ(d, ["wt82_71"])

# %% [markdown]
# ## Program 14.2 — G-estimation by grid search
#
# ψ is the value at which H(ψ) = Y − ψA does not predict A given L.
# ```stata
# logit qsmk <covariates> Hpsi [pw = w_cens], cluster(seqn)
# ```

# %%
def hfit(psi):
    d["Hpsi"] = f32(d.wt82_71 - float(np.float32(psi)) * d.qsmk)
    return sp.logit(f"qsmk ~ {COVARS} + Hpsi", data=d, weights="w_cens", cluster="seqn")


m = hfit(3.446)
ex14_2_coef3446 = float(m.params["Hpsi"])
ex14_2_logit3446 = pick(m, COVAR_NAMES + ["Hpsi"])
grid = [2 + 0.1 * k for k in range(31)]
rows = []
for j, psi in enumerate(grid, start=1):
    m = hfit(psi)
    globals()[f"ex14_2_b{j}"] = float(m.params["Hpsi"])
    globals()[f"ex14_2_p{j}"] = float(m.pvalues["Hpsi"])
    rows.append((psi, m.params["Hpsi"], m.pvalues["Hpsi"]))
res = pd.DataFrame(rows, columns=["psi", "B(Hpsi)", "pvalue"])
print(res.loc[res["B(Hpsi)"].abs().idxmin()])
print("95% interval (p > 0.05):", res.psi[res.pvalue > 0.05].min().round(1), "to",
      res.psi[res.pvalue > 0.05].max().round(1))

# %% [markdown]
# ## Program 14.3 — The closed-form estimator

# %%
ps = sp.logit(f"qsmk ~ {COVARS}", data=d, weights="w_cens", cluster="seqn")
ex14_3_logit = pick(ps, COVAR_NAMES)
d["pr_qsmk"] = f32(ps.predict(d))
ex14_3_pr = summ(d, ["pr_qsmk"])
y, a, w, si = (d[v].to_numpy(float) for v in ["wt82_71", "qsmk", "w_cens", "smokeintensity"])
diff = a - d.pr_qsmk.to_numpy()
ex14_3_psi = float((w * y * diff).sum() / (w * a * diff).sum())
dw = w * diff
lhs = np.array([[(a * dw).sum(), (a * si * dw).sum()], [(a * si * dw).sum(), (a * si * si * dw).sum()]])
rhs = np.array([(y * dw).sum(), (y * si * dw).sum()])
ex14_3_psi2_a, ex14_3_psi2_v = (float(v) for v in np.linalg.solve(lhs, rhs))
print(f"one parameter: psi = {ex14_3_psi:.4f}")
print(f"two parameters: effect = {ex14_3_psi2_a:.4f} + {ex14_3_psi2_v:.5f} x smokeintensity")
