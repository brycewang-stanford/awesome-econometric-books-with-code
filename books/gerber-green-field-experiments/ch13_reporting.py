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
# # Chapter 13 — Writing a proposal, research report and journal article
#
# Gerber and Green, *Field Experiments* (2012), Chapter 13: the reporting
# example of Boxes 13.1 and 13.2, Titiunik's (2010) natural experiment in
# which Texas state senators were assigned two- or four-year terms by lot,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do), which follows the Stata code
# at the end of the authors' R script.
#
# | R / Stata | StatsPAI | Stata |
# |---|---|---|
# | `mean(Y[Z==1]) - mean(Y[Z==0])`, `sd(Y[Z==1])` | pandas `groupby` | `summarize` by group |
# | `reg bills_intro dshort_t` | `sp.regress("bills_intro ~ Z", d)` | `regress` |
# | `reg bills_intro dshort_t party usrepvotesh_dem votesh_incumb` | `sp.regress(...)` | `regress` |
# | `resresplot(...)` / `avplot`: residuals of Y on residuals of Z | `sp.regress` on the residuals of two `sp.regress` fits | `predict, resid`, `regress` |
#
# **Treatment.** The R code sets `Z <- as.numeric(dshort_term == "4 years")`:
# the variable's value labels are 0 = "4 years", 1 = "2 years", so Z = 1
# (a four-year term) is `dshort_term == 0`. The do-file at the end of the R
# script regresses on `dshort_term` itself, which only flips the sign of
# the coefficient; both sides here use Z = 1 − `dshort_term`. As in the R
# code, everything uses the 31 senators of 2003.
#
# **Not covered.** The individual-values plot and the added-variable plot
# themselves; the slope of the added-variable plot is compared.
#
# Original code for this chapter:
# [`Titiunik_WorkingPaper_2010_Code_Boxes_13_1_13_2.R`](original/Titiunik_WorkingPaper_2010_Code_Boxes_13_1_13_2.R)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from ffe_data import read
from ggfit import scalars

# %%
term = read("Titiunik_WorkingPaper_2010").astype(float)
d = term[term.year == 2003].assign(Z=lambda x: 1 - x.dshort_term).reset_index(drop=True)
print(len(d), "senators in 2003;", int(d.Z.sum()), "with four-year terms")

# %% [markdown]
# ## Box 13.1 — means and standard deviations by condition

# %%
g = d.groupby("Z").bills_intro.agg(["count", "mean", "std"])
print(g)
ex13_1_dim = scalars(n0=g.loc[0, "count"], mean0=g.loc[0, "mean"], sd0=g.loc[0, "std"],
                     n1=g.loc[1, "count"], mean1=g.loc[1, "mean"], sd1=g.loc[1, "std"],
                     diff=g.loc[1, "mean"] - g.loc[0, "mean"])

# %% [markdown]
# ## Box 13.2 — regression with covariates and the added-variable plot

# %%
ex13_2_reg = sp.regress("bills_intro ~ Z", d)
ex13_2_regx = sp.regress("bills_intro ~ Z + party + usrepvotesh_dem + votesh_incumb", d)
print(ex13_2_reg.summary(), ex13_2_regx.summary(), sep="\n")

# %% [markdown]
# The added-variable plot puts the residuals of the outcome on the
# covariates against the residuals of Z on the covariates; the slope of that
# scatter (through the origin: both residuals have mean 0)
# is the coefficient on Z in the regression with covariates
# (Frisch–Waugh–Lovell). Its standard error differs only by the degrees of
# freedom (the residual regression does not know three covariates were
# partialled out).

# %%
X = "party + usrepvotesh_dem + votesh_incumb"
d["ry"] = sp.regress(f"bills_intro ~ {X}", d).residuals()
d["rz"] = sp.regress(f"Z ~ {X}", d).residuals()
ex13_2_avplot = sp.regress("ry ~ rz - 1", d)          # residuals have mean 0: no constant
print(ex13_2_avplot.params["rz"], "=", ex13_2_regx.params["Z"])
