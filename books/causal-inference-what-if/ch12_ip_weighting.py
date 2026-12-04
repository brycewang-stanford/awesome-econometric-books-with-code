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
# # Chapter 12 — IP Weighting and Marginal Structural Models
#
# Hernán and Robins, *Causal Inference: What If*, Programs 12.1–12.7, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI) on the NHEFS
# data. The do-file [`stata/ch12.do`](stata/ch12.do) runs `chapter12.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `pweight=` with `cluster(seqn)` is `weights=` with `cluster="seqn"`.
#
# Original code for this chapter:
# [`chapter12.ipynb`](original/python/chapter12.ipynb),
# [`chapter12.R`](original/r/chapter12.R),
# [`chapter12.sas`](original/sas/chapter12.sas) and
# [`chapter12.do`](original/stata/chapter12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from whatif_data import read_data
from whatiffit import COVARS, COVAR_NAMES, Fit, lc, pick, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)   # Stata's `gen` stores floats
nhefs = read_data()
d = nhefs[nhefs.wt82.notna()].copy()

# %% [markdown]
# ## Program 12.1 — Table 12.1: characteristics by smoking cessation

# %%
for a in (0, 1):
    g = d[d.qsmk == a]
    for name, v in [("age", g.age), ("wt71", g.wt71), ("cigs", g.smokeintensity), ("smkyrs", g.smokeyrs),
                    ("male", 100.0 * (g.sex == 0)), ("white", 100.0 * (g.race == 0)),
                    ("university", 100.0 * (g.education == 5)), ("noexer", 100.0 * (g.exercise == 2)),
                    ("inactive", 100.0 * (g.active == 2))]:
        globals()[f"ex12_1_{name}_a{a}"] = float(v.mean())
print(sp.sumstats(d, vars=["age", "wt71", "smokeintensity", "smokeyrs"], by="qsmk", output="dataframe"))

# %% [markdown]
# ## Program 12.2 — IP weights
#
# ```stata
# logit qsmk sex race c.age##c.age ib(last).education ... c.wt71##c.wt71
# gen w = cond(qsmk==1, 1/p_qsmk, 1/(1-p_qsmk))
# regress wt82_71 qsmk [pweight=w], cluster(seqn)
# ```

# %%
treat = sp.logit(f"qsmk ~ {COVARS}", data=d)
ex12_2_logit = pick(treat, COVAR_NAMES)
p = f32(treat.predict(d))
d["w"] = f32(np.where(d.qsmk == 1, 1 / p, 1 / (1 - p)))
ex12_2_w = summ(d, ["w"])
ex12_2_msm = sp.regress("wt82_71 ~ qsmk", data=d, weights="w", cluster="seqn")
print(ex12_2_msm.summary())

# %% [markdown]
# `sp.ipw` does the two steps in one call (its Hájek-normalized estimator is
# the weighted regression above; standard errors by bootstrap). The covariates
# are passed as columns.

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
one_call = sp.ipw(design, "wt82_71", "qsmk", columns, n_bootstrap=200, seed=12)
print(one_call.summary())
ex12_2_ate = float(one_call.estimate)

# %% [markdown]
# ## Program 12.3 — Stabilized weights

# %%
def stabilized(data, treat_rhs="", numerator_rhs="1"):
    """IP weights f(A) / f(A | L) for qsmk."""
    den = sp.logit(f"qsmk ~ {treat_rhs or COVARS}", data=data)
    pd_ = f32(den.predict(data))
    if numerator_rhs == "1":
        pn = np.full(len(data), f32(data.qsmk.mean()))
    else:
        pn = f32(sp.logit(f"qsmk ~ {numerator_rhs}", data=data).predict(data))
    return f32(np.where(data.qsmk == 1, pn / pd_, (1 - pn) / (1 - pd_)))


d["sw_a"] = stabilized(d)
ex12_3_sw = summ(d, ["sw_a"])
ex12_3_msm = sp.regress("wt82_71 ~ qsmk", data=d, weights="sw_a", cluster="seqn")
print(ex12_3_msm.summary())

# %% [markdown]
# ### Fine point 12.2 — Checking positivity
#
# Counts of quitters and non-quitters by single year of age (white women).

# %%
ww = d[(d.race == 0) & (d.sex == 1)]
tab = pd.crosstab(ww.age, ww.qsmk)
for a, row in tab.iterrows():
    globals()[f"ex12_3_fp_{int(a)}_0"] = int(row.get(0.0, 0))
    globals()[f"ex12_3_fp_{int(a)}_1"] = int(row.get(1.0, 0))
print(tab.head(10))

# %% [markdown]
# ## Program 12.4 — A continuous treatment: change in smoking intensity
#
# Stabilized weights from normal densities, among smokers of at most 25
# cigarettes a day.
# ```stata
# regress smkintensity82_71 <covariates>
# gen dens_den = normalden(smkintensity82_71, p_den, e(rmse))
# regress wt82_71 c.smkintensity82_71##c.smkintensity82_71 [pweight=sw_a], cluster(seqn)
# ```

# %%
s = d[d.smokeintensity <= 25].copy()
den = sp.regress(f"smkintensity82_71 ~ {COVARS}", data=s)
y = s.smkintensity82_71.to_numpy()


def rmse(m):
    e = np.asarray(m.residuals())
    return float(np.sqrt((e ** 2).sum() / (len(e) - len(m.params))))


dens_den = f32(norm.pdf(y, f32(den.predict(s)), rmse(den)))
num = sp.regress("smkintensity82_71 ~ 1", data=s)
dens_num = f32(norm.pdf(y, f32(np.full(len(s), num.params.iloc[0])), rmse(num)))
s["sw_a"] = f32(dens_num / dens_den)
ex12_4_sw = summ(s, ["sw_a"])
msm4 = sp.regress("wt82_71 ~ smkintensity82_71 + I(smkintensity82_71**2)", data=s, weights="sw_a", cluster="seqn")
ex12_4_msm = msm4
print(msm4.summary())
ex12_4_none = lc(sp.lincom(msm4, "_cons"))
ex12_4_plus20 = lc(sp.lincom(msm4, "_cons + 20*smkintensity82_71 + 400*_b[I(smkintensity82_71 ** 2)]"))

# %% [markdown]
# ## Program 12.5 — A marginal structural logistic model
#
# ```stata
# logistic death qsmk [pweight=sw_a], cluster(seqn)
# ```

# %%
d5 = nhefs[nhefs.wt82.notna()].copy()
d5["sw_a"] = stabilized(d5)
msm5 = sp.logit("death ~ qsmk", data=d5, weights="sw_a", cluster="seqn")
print(msm5.summary())
ex12_5_msm = msm5
orr = float(np.exp(msm5.params["qsmk"]))
ex12_5_or = Fit(pd.Series({"qsmk": orr}), pd.Series({"qsmk": orr * msm5.std_errors["qsmk"]}))

# %% [markdown]
# ## Program 12.6 — Effect modification by sex

# %%
num6 = sp.logit("qsmk ~ sex", data=d5)
ex12_6_num = num6
d5["sw_a"] = stabilized(d5, numerator_rhs="sex")
ex12_6_sw = summ(d5, ["sw_a"])
m6 = sp.regress("wt82_71 ~ qsmk + sex + qsmk:sex", data=d5, weights="sw_a", cluster="seqn")
ex12_6_msm = m6
print(m6.summary())

# %% [markdown]
# ## Program 12.7 — IP weights for censoring
#
# All 1,629 subjects; C = 1 if the 1982 weight is missing.

# %%
c = nhefs.copy()
c["cens"] = c.wt82.isna().astype(float)
for a in (0, 1):
    for k in (0, 1):
        globals()[f"ex12_7_tab_c{k}_a{a}"] = float(100 * ((c.cens == k) & (c.qsmk == a)).sum() / (c.qsmk == a).sum())
    globals()[f"ex12_7_wt71_c{a}"] = float(c.wt71[c.cens == a].mean())
sw_a = stabilized(c)
cm = sp.logit(f"cens ~ qsmk + {COVARS}", data=c)
ex12_7_censmodel = pick(cm, ["qsmk"] + COVAR_NAMES)
cn = sp.logit("cens ~ qsmk", data=c)
ex12_7_censnum = cn
pd_cens, pn_cens = f32(cm.predict(c)), f32(cn.predict(c))
sw_c = np.where(c.cens == 0, f32((1 - pn_cens) / (1 - pd_cens)), np.nan)
c["sw"] = f32(sw_a * sw_c)
ex12_7_sw = summ(c.dropna(subset=["sw"]), ["sw"])
ex12_7_msm = sp.regress("wt82_71 ~ qsmk", data=c.dropna(subset=["sw", "wt82_71"]), weights="sw", cluster="seqn")
print(ex12_7_msm.summary())
