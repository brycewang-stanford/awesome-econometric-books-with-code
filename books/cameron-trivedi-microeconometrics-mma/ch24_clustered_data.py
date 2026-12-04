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
# # Chapter 24 — Stratified and Clustered Samples
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 24.7 (`mma24p1olscluster.do`, `mma24p2poiscluster.do`),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference run [`stata/ch24.do`](stata/ch24.do).
#
# Vietnam Living Standards Survey 1997/98, households clustered in 194
# communes. Table 24.2: log annual medical expenditure (OLS with default,
# robust and cluster-robust standard errors; random effects GLS and ML,
# fixed effects and population-averaged estimators with the commune as the
# cluster). Table 24.3: pharmacy visits (Poisson; Poisson with gamma
# random effects and with commune fixed effects). The cluster bootstraps
# (500 and 50 resamples of communes) use the shared draws of `mma_sim.py`.
#
# Original code for this chapter:
# [`mma24p1olscluster.do`](original/mma24p1olscluster.do) and
# [`mma24p2poiscluster.do`](original/mma24p2poiscluster.do)
# ([sources and licence](original/README.md)).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mma_panel import boot_panel, xtpoisson_re
from mma_sim import boot_counts
from mmafit import Fit, coefs, scalars

warnings.simplefilter("ignore")

v1 = read("vietnam_ex1.dta").rename(columns={"sex": "SEX", "age": "AGE", "comped98": "EDUC", "farm": "FARM",
                                             "hhsize": "HHSIZE", "commune": "COMMUNE", "lhhexp1": "LNHHEXP",
                                             "lhhex12m": "LNEXP12M"})
v1 = v1.dropna(subset=["LNEXP12M", "LNHHEXP", "AGE", "SEX", "HHSIZE", "FARM", "EDUC"]).reset_index(drop=True)
v1["t"] = v1.groupby("COMMUNE").cumcount() + 1
XL = ["LNHHEXP", "AGE", "SEX", "HHSIZE", "FARM", "EDUC"]
X = " + ".join(XL)
print(v1[["LNEXP12M"] + XL].describe().T.round(3))

# %% [markdown]
# ## Table 24.2 — log medical expenditure

# %%
P = dict(entity="COMMUNE", time="t")
sec24_7_ols = sp.regress(f"LNEXP12M ~ {X}", data=v1)
sec24_7_ols_het = sp.regress(f"LNEXP12M ~ {X}", data=v1, robust="hc1")
sec24_7_ols_clust = sp.regress(f"LNEXP12M ~ {X}", data=v1, cluster="COMMUNE")
sec24_7_re = sp.panel(v1, f"LNEXP12M ~ {X}", method="re", ssc="stata", **P)
sec24_7_fe = sp.panel(v1, f"LNEXP12M ~ {X}", method="fe", ssc="stata", **P)
sec24_7_remle = sp.panel(v1, f"LNEXP12M ~ {X}", method="mle", **P)
sec24_7_pa = sp.gee(f"LNEXP12M ~ {X}", v1, id="COMMUNE", corstr="exchangeable", vce="model",
                    dof_correction=False)
# Breusch-Pagan LM test of no random effects (xttest0) and Hausman FE vs RE
bp = sec24_7_re.bp_lm_test()
sec24_7_xttest0 = bp["statistic"] if isinstance(bp, dict) else float(bp.statistic)
sec24_7_hausman = sp.hausman(sec24_7_fe, sec24_7_re)["statistic"]
print(pd.DataFrame({k: globals()[f"sec24_7_{k}"].params[XL] for k in ("ols", "re", "fe", "remle", "pa")}).round(4))
print("xttest0:", round(sec24_7_xttest0, 2), " Hausman:", round(sec24_7_hausman, 2))

# %% [markdown]
# Cluster bootstrap standard errors (500 resamples of communes); the book
# prints the bootstrap $t$ statistics.

# %%
W1 = boot_counts("ch24_ols", len(v1), 500, 10004, clusters=v1.COMMUNE)
cols = XL + ["_cons"]


def b_ols(d):
    return coefs(sp.regress(f"LNEXP12M ~ {X}", data=d), cols)


def b_fe(d):
    d = d.assign(t=d.groupby("COMMUNE").cumcount() + 1)
    b = sp.panel(d, f"LNEXP12M ~ {X}", method="fe", **P).params[XL]
    return np.append(b.to_numpy(), d.LNEXP12M.mean() - d[XL].mean().to_numpy() @ b.to_numpy())


def b_re(d):
    d = d.assign(t=d.groupby("COMMUNE").cumcount() + 1)
    return coefs(sp.panel(d, f"LNEXP12M ~ {X}", method="re", **P), cols)


for k, f in (("ols", b_ols), ("fe", b_fe), ("re", b_re)):
    draws = np.array([f(boot_panel(v1, W1[c], id="COMMUNE")) for c in W1.columns])
    globals()[f"sec24_7_bootse_{k}"] = scalars(**dict(zip(cols, draws.std(axis=0, ddof=1))))
print(pd.DataFrame({k: globals()[f"sec24_7_bootse_{k}"].params for k in ("ols", "fe", "re")}).round(4))

# %% [markdown]
# ## Table 24.3 — pharmacy visits

# %%
v2 = read("vietnam_ex2.dta").rename(columns={"COMPED98": "EDUC", "ILLDUM": "ILLNESS", "INJDUM": "INJURY",
                                             "HLTHINS": "INSURANCE", "lnhhinc": "LNHHEXP", "commune": "COMMUNE"})
XP = ["LNHHEXP", "INSURANCE", "SEX", "AGE", "MARRIED", "ILLDAYS", "ACTDAYS", "INJURY", "ILLNESS", "EDUC"]
v2 = v2.dropna(subset=["PHARVIS"] + XP).reset_index(drop=True)
XPf = " + ".join(XP)
sec24_7_pois = sp.poisson(f"PHARVIS ~ {XPf}", data=v2)
sec24_7_pois_het = sp.poisson(f"PHARVIS ~ {XPf}", data=v2, robust="robust")
sec24_7_pois_clust = sp.poisson(f"PHARVIS ~ {XPf}", data=v2, cluster="COMMUNE")
pre = xtpoisson_re(v2, "PHARVIS", XP, "COMMUNE")
sec24_7_pois_re, sec24_7_pois_re_aux = pre.fit, pre.aux
# commune fixed effects as dummies: sp.fepois(vcov="iid") has the same
# coefficients but scales the variance by (n - 1)/(n - K), K counting the
# fixed effects (see Chapter 23)
pos = v2[v2.groupby("COMMUNE").PHARVIS.transform("sum") > 0]
fe = sp.poisson(f"PHARVIS ~ {XPf} + C(COMMUNE)", data=pos)
sec24_7_pois_fe = Fit(fe.params[XP], fe.std_errors[XP], len(pos))
print(pd.DataFrame({"Poisson": sec24_7_pois.params[XP], "RE (gamma)": sec24_7_pois_re.params[XP],
                    "FE": sec24_7_pois_fe.params[XP]}).round(4))

# %%
W2 = boot_counts("ch24_pois", len(v2), 50, 10005, clusters=v2.COMMUNE)
pc = XP + ["_cons"]
BOOT = {
    "pois": lambda d: coefs(sp.poisson(f"PHARVIS ~ {XPf}", data=d), pc),
    "pois_fe": lambda d: sp.fepois(f"PHARVIS ~ {XPf} | COMMUNE", d, vcov="iid").params[XP].to_numpy(),
    "pois_re": lambda d: xtpoisson_re(d, "PHARVIS", XP, "COMMUNE", start=pre.theta).theta[:-1],
}
for k, f in BOOT.items():
    draws = np.array([f(boot_panel(v2, W2[c], id="COMMUNE")) for c in W2.columns])
    names = XP if k == "pois_fe" else pc
    globals()[f"sec24_7_bootse_{k}"] = scalars(**dict(zip(names, draws.std(axis=0, ddof=1))))
print(pd.DataFrame({k: globals()[f"sec24_7_bootse_{k}"].params for k in BOOT}).round(4))
