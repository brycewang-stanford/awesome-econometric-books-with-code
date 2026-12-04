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
# # Chapter 20 — Models of Count Data
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 20.3 (`mma20p1count.do`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata reference
# run [`stata/ch20.do`](stata/ch20.do).
#
# Physician visits (`MDU`) in the RAND Health Insurance Experiment, all
# years (20,186 person-years): Poisson and negative binomial (NB2) models
# with default, robust and cluster-robust (by person, `zper`) standard
# errors (Table 20.5).
#
# Original code for this chapter:
# [`mma20p1count.do`](original/mma20p1count.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mma_data import read
from mmafit import scalars

r = read("randdata.dta")
r = r[r.educdec.notna()].reset_index(drop=True)
r = r.rename(columns={"mdvis": "MDU", "linc": "LINC", "lfam": "LFAM", "educdec": "EDUCDEC", "xage": "AGE",
                      "female": "FEMALE", "child": "CHILD", "fchild": "FEMCHILD", "black": "BLACK",
                      "disea": "NDISEASE", "physlm": "PHYSLIM", "hlthg": "HLTHG", "hlthf": "HLTHF",
                      "hlthp": "HLTHP", "idp": "IDP", "logc": "LC", "lpi": "LPI", "fmde": "FMDE"})
XLIST = ["LC", "IDP", "LPI", "FMDE", "PHYSLIM", "NDISEASE", "HLTHG", "HLTHF", "HLTHP", "LINC", "LFAM",
         "EDUCDEC", "AGE", "FEMALE", "CHILD", "FEMCHILD", "BLACK"]
X = " + ".join(XLIST)
print(r[["MDU"] + XLIST].describe().T.round(3))
freq = r.MDU.value_counts().sort_index()
sec20_3_mdu_freq = scalars(**{f"p{k}": freq.get(k, 0) / len(r) for k in range(0, 6)}, mean=r.MDU.mean(),
                           var=r.MDU.var(ddof=1))
print("share of zeros:", round(freq[0] / len(r), 4), " mean", round(r.MDU.mean(), 3),
      " variance", round(r.MDU.var(), 3))

# %% [markdown]
# ## Table 20.5 — Poisson and negative binomial
#
# The cluster-robust variance of `sp.poisson`/`sp.nbreg` carries Stata's
# $G/(G-1)$ factor (5,908 persons).

# %%
ex20_3_poisson = sp.poisson(f"MDU ~ {X}", data=r)
ex20_3_poisson_robust = sp.poisson(f"MDU ~ {X}", data=r, robust="robust")
ex20_3_poisson_cluster = sp.poisson(f"MDU ~ {X}", data=r, cluster="zper")
k = len(ex20_3_poisson.params)
ll = ex20_3_poisson.model_info["ll"]
ex20_3_poisson_stats = scalars(ll=ll, aic=-2 * ll + 2 * k, bic=-2 * ll + np.log(len(r)) * k)
print(ex20_3_poisson.summary())

# %%
ex20_3_nbreg = sp.nbreg(f"MDU ~ {X}", data=r)
ex20_3_nbreg_robust = sp.nbreg(f"MDU ~ {X}", data=r, robust="robust")
ex20_3_nbreg_cluster = sp.nbreg(f"MDU ~ {X}", data=r, cluster="zper")
print(ex20_3_nbreg.summary())

# %%
# the overdispersion parameter, ln(alpha) as Stata reports it (/lnalpha)
mi = ex20_3_nbreg.model_info
ex20_3_nbreg_lnalpha = scalars(ln_alpha=np.log(mi["dispersion"]), se_ln_alpha=mi["se_lnalpha"])
ll_nb = mi["ll"]
ex20_3_nbreg_stats = scalars(ll=ll_nb, aic=-2 * ll_nb + 2 * (k + 1), bic=-2 * ll_nb + np.log(len(r)) * (k + 1))
print("alpha =", round(mi["dispersion"], 4), " log L: Poisson", round(ll, 2), " NB2", round(ll_nb, 2))
