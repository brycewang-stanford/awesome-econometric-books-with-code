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
# # Chapter 15 — Outcome Regression and Propensity Scores
#
# Hernán and Robins, *Causal Inference: What If*, Programs 15.1–15.4, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch15.do`](stata/ch15.do) runs `chapter15.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter:
# [`chapter15.ipynb`](original/python/chapter15.ipynb),
# [`chapter15.R`](original/r/chapter15.R),
# [`chapter15.sas`](original/sas/chapter15.sas) and
# [`chapter15.do`](original/stata/chapter15.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from whatif_data import read_data, boot_samples
from whatiffit import COVARS, COVAR_NAMES, EDUC, Fit, lc, pick, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
nhefs = read_data()

# %% [markdown]
# ## Program 15.1 — Outcome regression with one product term
#
# ```stata
# regress wt82_71 qsmk qsmkintensity <covariates>
# lincom _b[qsmk] + 5*_b[qsmkintensity]
# ```

# %%
d = nhefs.copy()
d["qsmkintensity"] = d.qsmk * d.smokeintensity
# Stata lists smokeintensity before the other covariates here
covs = COVARS.replace("smokeintensity + I(smokeintensity**2) + ", "")
covn = [n for n in COVAR_NAMES if "smokeintensity" not in n]
base = ["smokeintensity", "I(smokeintensity ** 2)"]
inter = sp.regress(f"wt82_71 ~ qsmk + qsmkintensity + smokeintensity + I(smokeintensity**2) + {covs}", data=d)
ex15_1_inter = pick(inter, ["qsmk", "qsmkintensity"] + base + covn)
ex15_1_int5 = lc(sp.lincom(inter, "qsmk + 5*qsmkintensity"))
ex15_1_int40 = lc(sp.lincom(inter, "qsmk + 40*qsmkintensity"))
main = sp.regress(f"wt82_71 ~ qsmk + smokeintensity + I(smokeintensity**2) + {covs}", data=d)
ex15_1_main = pick(main, ["qsmk"] + base + covn)
print(sp.lincom(inter, "qsmk + 40*qsmkintensity"))

# %% [markdown]
# Without product terms, standardization is the coefficient of qsmk;
# `sp.g_computation` returns it in one call.

# %%
design = d.copy()
for k in (1, 2, 3, 4):
    design[f"edu{k}"] = (design.education == k).astype(float)
for k in (0, 1):
    design[f"exercise{k}"] = (design.exercise == k).astype(float)
    design[f"active{k}"] = (design.active == k).astype(float)
for v in ["age", "smokeintensity", "smokeyrs", "wt71"]:
    design[f"{v}_sq"] = design[v] ** 2
columns = (["sex", "race", "age", "age_sq"] + [f"edu{k}" for k in (1, 2, 3, 4)]
           + ["smokeintensity", "smokeintensity_sq", "smokeyrs", "smokeyrs_sq", "exercise0", "exercise1",
              "active0", "active1", "wt71", "wt71_sq"])
gc = sp.g_computation(design.dropna(subset=["wt82_71"]), "wt82_71", "qsmk", columns, n_boot=200, seed=15)
print(gc.summary())
ex15_1_gcomp = float(gc.estimate)

# %% [markdown]
# ## Program 15.2 — The propensity score

# %%
ps_model = sp.logit(f"qsmk ~ {COVARS}", data=nhefs)
ex15_2_logit = pick(ps_model, COVAR_NAMES)
d = nhefs.copy()
d["ps"] = f32(ps_model.predict(d))
for a in (0, 1):
    globals()[f"ex15_2_ps{a}"] = summ(d[d.qsmk == a], ["ps"])
ranked = d.sort_values("ps", kind="stable")
for j in range(1, 6):
    for tag, k in [("low", j - 1), ("high", len(ranked) - 5 + j - 1)]:
        globals()[f"ex15_2_{tag}{j}"] = float(ranked.ps.iloc[k])
        globals()[f"ex15_2_{tag}id{j}"] = float(ranked.seqn.iloc[k])
print(sp.sumstats(d, vars=["ps"], by="qsmk", output="dataframe"))

# %% [markdown]
# ## Program 15.3 — Stratification on deciles of the propensity score
#
# `xtile ps_dec = ps, nq(10)` cuts at Stata's percentiles; values equal to a
# cut point stay in the lower group.

# %%
cuts = np.percentile(d.ps, np.arange(10, 100, 10), method="averaged_inverted_cdf")
d["ps_dec"] = 1 + (d.ps.to_numpy()[:, None] > cuts[None, :]).sum(axis=1)
for k in range(1, 11):
    g = d[d.ps_dec == k]
    globals()[f"ex15_3_n{k}"] = float(len(g))
    globals()[f"ex15_3_meanps{k}"] = float(g.ps.mean())
    gg = g.dropna(subset=["wt82_71"])
    tt = sp.ttest(gg, y="wt82_71", by="qsmk")
    globals()[f"ex15_3_t{k}"] = float(tt.statistic)
    globals()[f"ex15_3_diff{k}"] = float(gg.wt82_71[gg.qsmk == 0].mean() - gg.wt82_71[gg.qsmk == 1].mean())
dec = sp.regress("wt82_71 ~ qsmk + C(ps_dec, Treatment(10))", data=d)
ex15_3_reg = pick(dec, ["qsmk"] + [f"C(ps_dec, Treatment(10))[T.{k}]" for k in range(1, 10)])
print(dec.summary())

# %% [markdown]
# ## Program 15.4 — Standardization on the propensity score
#
# As in Chapter 13, the copies are written out as predictions with qsmk set to
# 0 and 1 over all 1,629 subjects.

# %%
names4 = ["qsmk", "ps", "qsmk:ps"]


def standardize_ps(sample):
    ps = sp.logit(f"qsmk ~ {COVARS}", data=sample)
    s = sample.assign(ps=f32(ps.predict(sample)))
    m = sp.regress("wt82_71 ~ qsmk + ps + qsmk:ps", data=s)
    a0, a1 = (float(np.mean(np.asarray(m.predict(s.assign(qsmk=a))))) for a in (0, 1))
    return m, s, a0, a1


m4, s4, a0, a1 = standardize_ps(nhefs)
ex15_4_reg = pick(m4, names4)
ex15_4_observed = float(np.mean(np.asarray(m4.predict(s4))))
ex15_4_a0, ex15_4_a1, ex15_4_diff = a0, a1, a1 - a0
print(f"E[Y(0)] = {a0:.4f}, E[Y(1)] = {a1:.4f}, difference = {a1 - a0:.4f}")

# %% [markdown]
# ### Bootstrap (500 resamples, as in the book)

# %%
rows = []
with warnings.catch_warnings():
    warnings.simplefilter("ignore")      # the same notices in each of the 500 resamples
    for s in boot_samples("ch15", nhefs):
        _, _, b0, b1 = standardize_ps(s)
        rows.append((b0, b1, b1 - b0))
boot = pd.DataFrame(rows, columns=["a0", "a1", "diff"])
for v in boot:
    globals()[f"ex15_4_mean_{v}"] = float(boot[v].mean())
    globals()[f"ex15_4_se_{v}"] = float(boot[v].std(ddof=1))
    lo, hi = np.percentile(boot[v], [2.5, 97.5], method="averaged_inverted_cdf")
    globals()[f"ex15_4_lo_{v}"], globals()[f"ex15_4_hi_{v}"] = float(lo), float(hi)
pe = pd.Series({"a0": a0, "a1": a1, "diff": a1 - a0})
print(pd.DataFrame({"estimate": pe, "boot se": boot.std(ddof=1),
                    "2.5%": boot.quantile(0.025), "97.5%": boot.quantile(0.975)}).round(4))
