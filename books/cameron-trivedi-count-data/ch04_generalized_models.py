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
# # Chapter 4 — Generalized count regression: patents in 1979
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 4, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch04.do`](stata/ch04.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Section 4.8.8 fits Poisson, NB1 and NB2 to the 1979 patents of 346 firms
# (Hall, Griliches and Hausman 1986), with the log of total R&D over six
# years as regressor (Table 4.3).
#
# Left out: the two finite mixtures of negative binomials
# (`fmm ..., mixtureof(negbin1 | negbin2)`; `sp.fmm` mixes linear, logit
# and Poisson regressions only), the probabilities of Figure 4.1 (a
# calculation, not an estimate) and the simulated 50/50 mixture of
# Figure 4.2.
#
# Original code for this chapter: [`racd04.do`](original/racd04.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from racd_data import read
from racdfit import nbfull, summ

d = read("racd09data")
d["LOGRandD"] = np.log(np.exp(d[["LOGR", "LOGR1", "LOGR2", "LOGR3", "LOGR4", "LOGR5"]]).sum(axis=1))
d = d[d.YEAR == 5].copy()
X = ["LOGRandD", "LOGK", "SCISECT"]
f = "PAT ~ " + " + ".join(X)
XC = X + ["_cons"]

# %% [markdown]
# ## 4.8.8 Patents: Poisson, NB1 and NB2 (Table 4.3)
#
# ```stata
# poisson PAT $XLIST, vce(robust)
# nbreg PAT $XLIST, dispersion(constant) vce(robust)
# nbreg PAT $XLIST, vce(robust)
# estimates table POISS NB1 NB2, stats(ll aic bic N k)
# ```

# %%
sec4_8_summ = summ(d, ["PAT"] + X)
p = sp.poisson(f, data=d, robust="robust")
sec4_8_poisson = p
nb1 = sp.nbreg(f, data=d, dispersion="constant", robust="robust")
sec4_8_nb1 = nbfull(nb1, "PAT", XC)
nb2 = sp.nbreg(f, data=d, robust="robust")
sec4_8_nb2 = nbfull(nb2, "PAT", XC)
for tag, m in (("poisson", p), ("nb1", nb1), ("nb2", nb2)):
    globals()[f"sec4_8_{tag}_ll"] = m.model_info["ll"]
    globals()[f"sec4_8_{tag}_aic"] = m.model_info["aic"]
    globals()[f"sec4_8_{tag}_bic"] = m.model_info["bic"]
print(nb2.summary())
