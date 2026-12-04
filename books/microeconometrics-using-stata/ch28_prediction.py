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
# # Chapter 28 — Prediction and Model Selection
#
# Cameron and Trivedi, *Microeconometrics Using Stata* (2nd ed.), Chapter 28,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch28.do`](stata/ch28.do) runs the comparable parts of the
# authors' `mus228prediction.do`; [`parity/PARITY.md`](parity/PARITY.md)
# compares the two.
#
# The simulated data, train/test split and folds are shared with Stata
# (`mus_data.py`). Left out: cross-validated, adaptive and plug-in lasso,
# elastic net and ridge (Stata's penalty grid, folds and plug-in rule differ),
# neural networks, random forests, boosting, and the `poregress` /
# `dsregress` / `xporegress` / `poivregress` family.
#
# Original code for this chapter:
# [`mus228prediction.do`](original/mus228prediction.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mus_data import read_data, sim_csv, split_csv
from musfit import Fit, summ

s = pd.read_csv(sim_csv("ch28_sim", 40, {"z1": "normal", "z2": "normal", "z3": "normal", "e": "normal"}, 10117))
s["x1"] = s.z1
s["x2"] = 0.5 * s.z1 + np.sqrt(0.75) * s.z2
s["x3"] = 0.5 * s.z1 + 0.25 / np.sqrt(0.75) * s.z2 + np.sqrt(1 - 0.25 - 0.0625 / 0.75) * s.z3
s["y"] = 2 + s.x1 + 3 * s.e
s = pd.concat([s, pd.read_csv(split_csv("ch28_split", 40, 10118))], axis=1)
sec28_2_summ = summ(s, ["y", "x1", "x2", "x3"])
sec28_2_ols = sp.regress("y ~ x1 + x2 + x3", data=s, robust="hc1")

# %% [markdown]
# ## 28.2 — In-sample criteria for all eight models

# %%
models = {1: [], 2: ["x1"], 3: ["x2"], 4: ["x3"], 5: ["x1", "x2"], 6: ["x2", "x3"], 7: ["x1", "x3"],
          8: ["x1", "x2", "x3"]}


def fit(rhs, data):
    return sp.regress("y ~ " + (" + ".join(rhs) or "1"), data=data)


def sse(m) -> float:
    return float((np.asarray(m.residuals()) ** 2).sum())


full = fit(models[8], s)
s2full = sse(full) / (40 - 4)
rows = {}
for k, rhs in models.items():
    m = fit(rhs, s)
    rss, p = sse(m), len(rhs) + 1
    ll = -20 * (np.log(2 * np.pi * rss / 40) + 1)
    vals = dict(mse=rss / 40, r2adj=float(m.r2_adj), aic=-2 * ll + 2 * p, bic=-2 * ll + p * np.log(40),
                cp=rss / s2full - 40 + 2 * p)
    for name, v in vals.items():
        globals()[f"sec28_2_{name}{k}"] = v
    rows[" ".join(rhs) or "constant"] = vals
print(pd.DataFrame(rows).T.round(3))

# %% [markdown]
# ## 28.3 — Validation: a held-out 20% and 5-fold cross-validation


# %%
def test_mse(rhs, train, test):
    m = fit(rhs, train)
    pred = np.full(len(test), m.params.iloc[0])
    for v in rhs:
        pred += m.params[v] * test[v].to_numpy()
    return float(np.mean((pred - test.y.to_numpy()) ** 2))


for k, rhs in models.items():
    globals()[f"sec28_3_test{k}"] = test_mse(rhs, s[s.dtrain == 1], s[s.dtrain == 0])
    globals()[f"sec28_3_cv{k}"] = float(np.mean([test_mse(rhs, s[s.foldnum != f], s[s.foldnum == f])
                                                for f in range(1, 6)]))

# %% [markdown]
# ## 28.4 — The lasso at given penalties
#
# `lassoselect lambda = 0.1` picks the nearest point of Stata's grid
# (0.098562), and `0.5` gives 0.479269; `sp.glmnet` is fitted at those
# values.

# %%
for tag, lam in [("01", 0.098562261798459), ("05", 0.479269009956001)]:
    r = sp.glmnet(s, "y", ["x1", "x2", "x3"], lambda_=lam, cv=False)
    c = r.coef()
    nz = [v for v in ["x1", "x2", "x3"] if c[v] != 0]
    globals()[f"sec28_4_lasso{tag}"] = Fit(pd.Series([c[v] for v in nz] + [c["intercept"]], index=nz + ["_cons"]),
                                           pd.Series(0.0, index=nz + ["_cons"]))
    print(lam, c.to_dict())

# %% [markdown]
# ## 28.5 — Principal components

# %%
pc = sp.pca(s, ["x1", "x2", "x3"])
ev = pc.eigenvalues.eigenvalue.to_numpy(float)
L = pc.loadings.to_numpy(float)
for j in range(3):
    globals()[f"sec28_5_ev{j + 1}"] = float(ev[j])
    globals()[f"sec28_5_load1_{j + 1}"] = float(abs(L[j, 0]))
z = (s[["x1", "x2", "x3"]] - s[["x1", "x2", "x3"]].mean()) / s[["x1", "x2", "x3"]].std()
pc1 = z.to_numpy() @ L[:, 0]
sec28_5_r2_pc1 = float(sp.regress("y ~ pc1", data=s.assign(pc1=pc1)).r2)

# %% [markdown]
# ## 28.8–28.9 — Expenditure data and the AJR regression

# %%
mep = read_data("mus203mepsmedexp")
mep = mep[mep.ltotexp.notna()]
xc = ["income", "educyr", "age", "famsze", "totchr"]
dd = ["female", "white", "hisp", "marry", "northe", "mwest", "south", "msa", "phylim", "actlim", "injury",
      "priolist", "hvgg"]
small = sp.regress("ltotexp ~ suppins + " + " + ".join(xc + dd), data=mep, robust="hc1")
inter = " + ".join([f"I({a} * {b})" for i, a in enumerate(xc) for b in xc[i:]] + [f"{d}:{x}" for x in xc for d in dd])
fullx = sp.regress("ltotexp ~ suppins + " + " + ".join(xc + dd) + " + " + inter, data=mep, robust="hc1")
sec28_8_small = Fit(small.params[["suppins"]], small.std_errors[["suppins"]], nobs=int(small.nobs))
sec28_8_full = Fit(fullx.params[["suppins"]], fullx.std_errors[["suppins"]], nobs=int(fullx.nobs))
ajr = read_data("mus228ajr")
r = sp.iv("logpgp95 ~ edes1975 + avelf + temp2 + iron + zinc + (avexpr ~ logem4)", data=ajr, robust="hc1",
          small=False)
print(r.summary())
sec28_9_iv = r
