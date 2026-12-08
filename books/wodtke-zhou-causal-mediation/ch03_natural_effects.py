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
# # Chapter 3 — Natural direct and indirect effects
#
# Wodtke and Zhou, *Causal Mediation Analysis* (2026), Chapter 3, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do), which runs the authors' Stata
# module `cmed` (the pinned copy in [`original/cmed/`](original/cmed/)) and,
# where it applies, Stata 18's own `mediate`.
#
# | Book (`cmed`, Stata) | StatsPAI | Second Stata reference |
# |---|---|---|
# | `reg y i.D##i.X` + `margins, dydx(D)` | `sp.regress` + `sp.margins` | — |
# | `cmed linear Y M D = C, nointer` | `sp.mediate(..., interaction=False, inference="delta")` | — |
# | `cmed linear Y M D = C` | `sp.mediate(..., interaction=True, inference="robust")` | `mediate (Y C) (M C) (D)` |
# | `cmed linear ..., m(0)` (CDE) | `sp.four_way_decomposition(..., m0=0).cde` | — |
# | `cmed sim ((regress) Y) ((logit) M) D = C, nointer` | `sp.mediate(..., mediator_model="logit", interaction=False, inference="robust")` | `mediate (Y C) (M C, logit) (D), nointeraction` |
# | `cmed impute ((regress) Y) M D = C, m(0)` (CDE) | `sp.regress` + `sp.margins(at={M: 0})` | — |
# | `cmed sim ((logit) Y) ((regress) M) D = C` | `sp.mediate(..., outcome_model="logit", mediator_model="linear", inference="robust")` | Gauss–Hermite integral in Mata (Stata's `mediate` refuses this pair) |
# | `cmed impute ((logit) Y) M D = C, m(4)` | `sp.logit` + predictions at M = 4 | — |
#
# **How these numbers compare with the book's.** `cmed` reports point
# estimates and bootstraps (2,000 replications, seeds that depend on the
# number of cores) for its intervals; the parity run compares the point
# estimates only, which do not depend on the bootstrap. `cmed sim` is a Monte
# Carlo estimator (`nsim(2000)` draws), so its printed numbers carry
# simulation error; StatsPAI integrates exactly, and the reference for those
# rows is the exact integral (Stata 18 `mediate`, or Gauss–Hermite
# quadrature in Mata): Table 3.3's `cmed sim` gives NIE −.00863 against the
# exact −.00901, Table 3.7's NIE .00273 against .00202.
#
# **Not covered.**
# - The models with covariate–treatment and covariate–mediator interactions
#   (`cmed linear ..., cxd cxm` and `cmed sim ..., cxd cxm` of Tables 3.2–3.3):
#   `sp.mediate` enters the covariates additively only.
# - The inverse-probability-weighting estimators (`cmed ipw`, Tables 3.4–3.5
#   and 3.7, Figures 3.7–3.8 with their bootstrap distributions): StatsPAI
#   has no IPW mediation estimator.
# - The bootstrap intervals and p-values of every table (2,000 replications
#   on parallel seeds that depend on the core count; not reproducible even
#   in Stata). The contour plots of Figure 3.10 (the grid behind them is
#   compared).
#
# Original code for this chapter: the programs in
# [`original/code/ch3/`](original/code/ch3/) (Tables 3.1–3.5 and 3.7,
# Figures 3.7, 3.8 and 3.10)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cma_data import read
from cmfit import Fit, scalars, mfx, mediation, effects, nlsy, momcol, std, NLSY_C

C = NLSY_C
D, M = "att22", "ever_unemp_age3539"

PARITY_NOTES = {}

# %% [markdown]
# ## Table 3.1 — Nonparametric estimates (NLSY79)
#
# Mother's college (`momcol`, from `recode momedu (0/12=0) (13/20=1)`) is the
# only confounder. Cell means of standardised CES-D by `momcol × att22 ×
# ever_unemp`, then the total effect and the CDEs by regression with full
# interactions and `margins`, and the NDE/NIE by plugging the cell means into
# the mediation formula. Stata: `bysort momcol att22: tabstat`, `reg ... i.att22##i.momcol` + `margins, dydx(att22)`.

# %%
t31 = read("nlsy79BK_ed2")
t31["momcol"] = momcol(t31["momedu"])
t31 = t31.dropna(subset=["cesd_age40", D, M, "momcol"]).reset_index(drop=True)
t31["y"] = std(t31["cesd_age40"])

cells = {}
for (c, d, m), g in t31.groupby(["momcol", D, M])["y"]:
    cells[f"y_c{int(c)}d{int(d)}m{int(m)}"] = g.mean()
    cells[f"n_c{int(c)}d{int(d)}m{int(m)}"] = len(g)
ex3_1_cells = scalars(**cells)
ex3_1_cells

# %%
ate_fit = sp.regress("y ~ att22 * momcol", t31)
ex3_1_ate = mfx(sp.margins(ate_fit, data=t31, variables=[D]))

cde_fit = sp.regress("y ~ att22 * ever_unemp_age3539 * momcol", t31)
ex3_1_cde = mfx(*(sp.margins(cde_fit, data=t31, variables=[D], at={M: m}) for m in (0, 1)))
ex3_1_ate, ex3_1_cde

# %% [markdown]
# The plug-in NDE and NIE (lines 39–70 of `table_3-1.do`): predictions of the
# saturated outcome model at each (D, M), a linear probability model for M
# given `att22 × momcol`, and the mediation formula averaged over the sample.

# %%
def at(df, **values):
    out = df.copy()
    for k, v in values.items():
        out[k] = v
    return out

EY = {(d, m): np.asarray(cde_fit.predict(at(t31, att22=d, ever_unemp_age3539=m)))
      for d in (0, 1) for m in (0, 1)}
m_fit = sp.regress("ever_unemp_age3539 ~ att22 * momcol", t31)
PM = {d: np.asarray(m_fit.predict(at(t31, att22=d))) for d in (0, 1)}
nde_c = (EY[1, 0] - EY[0, 0]) * (1 - PM[0]) + (EY[1, 1] - EY[0, 1]) * PM[0]
nie_c = EY[1, 0] * ((1 - PM[1]) - (1 - PM[0])) + EY[1, 1] * (PM[1] - PM[0])
ex3_1_nde_nie = scalars(NDE=nde_c.mean(), NIE=nie_c.mean())
ex3_1_nde_nie

# %% [markdown]
# ## Table 3.2 — Linear models (NLSY79)
#
# Confounders C = female, black, hispan, paredu, parprof, parinc_prank,
# famsize, afqt3; analytic sample 3,497.
#
# Without the D × M interaction the natural effects are products of
# coefficients: `cmed linear Y M D = C, nointer`.

# %%
nl = nlsy(M)
lin0 = sp.mediate(nl, "y", D, M, C, interaction=False, inference="delta")
e = effects(lin0)
ex3_2_lin_nointer = scalars(ATE=e["TE"], NDE=e["NDE"], NIE=e["NIE"])
# sp.four_way_decomposition always includes D x M, so the CDE of the model
# without it is the coefficient of D in that model
cde0 = sp.regress(f"y ~ att22 + ever_unemp_age3539 + {' + '.join(C)}", nl)
ex3_2_cde_nointer = scalars(CDE=cde0.params["att22"])
ex3_2_lin_nointer, ex3_2_cde_nointer

# %% [markdown]
# With the interaction: `cmed linear Y M D = C` and `m(0)`. `cmed` evaluates
# the effects at the covariate means and `sp.mediate(inference="robust")`
# averages over the sample; with linear models the two are the same number.
# The CDE(0) of a model with D × M is the coefficient of D:
# `sp.four_way_decomposition`.

# %%
lin1 = sp.mediate(nl, "y", D, M, C, interaction=True, inference="robust")
e = effects(lin1)
ex3_2_lin_inter = scalars(ATE=e["TE"], NDE=e["NDE"], NIE=e["NIE"])
ex3_2_cde_inter = scalars(CDE=sp.four_way_decomposition(nl, "y", D, M, C, m0=0).cde)
ex3_2_mediate_inter = mediation(lin1, nobs=len(nl))
ex3_2_lin_inter, ex3_2_cde_inter, ex3_2_mediate_inter

# %% [markdown]
# ## Table 3.3 — Logit model for the mediator; imputation CDEs
#
# `cmed sim ((regress) Y) ((logit) M) D = C, nointer` simulates the
# potential outcomes with 2,000 draws; the exact estimator is Stata 18's
# `mediate ..., nointeraction` (`sp.mediate` with `mediator_model="logit"`).

# %%
ex3_3_sim_nointer = mediation(
    sp.mediate(nl, "y", D, M, C, interaction=False, mediator_model="logit", inference="robust"),
    nobs=len(nl))
ex3_3_sim_nointer

# %% [markdown]
# The CDE by regression imputation, `cmed impute ((regress) Y) M D = C, m(0)`
# (with `nointer`, and with `cxd cxm`: covariate × treatment and covariate ×
# mediator terms): fit the outcome model, then the average change in the
# prediction when D goes from 0 to 1 at M = 0.

# %%
X = " + ".join(C)
imp0 = sp.regress(f"y ~ att22 + ever_unemp_age3539 + {X}", nl)
ex3_3_cde_imp = scalars(CDE=sp.margins(imp0, data=nl, variables=[D], at={M: 0})["dy/dx"].iloc[0])
cx = " + ".join([f"att22:{c}" for c in C] + [f"ever_unemp_age3539:{c}" for c in C])
imp_cx = sp.regress(f"y ~ att22 * ever_unemp_age3539 + {X} + {cx}", nl)
ex3_3_cde_imp_cx = scalars(CDE=sp.margins(imp_cx, data=nl, variables=[D], at={M: 0})["dy/dx"].iloc[0])
ex3_3_cde_imp, ex3_3_cde_imp_cx

# %% [markdown]
# ## Table 3.7 — JOBS II
#
# The job-search experiment: D = `treat`, M = `job_seek` (job-search
# self-efficacy, 1–5), Y = `work1` (employed), C = econ_hard, sex, age,
# nonwhite, educ, income (902 complete cases).

# %%
jobs = read("Jobs-NoMiss-Binary").astype("float64")
CJ = ["econ_hard", "sex", "age", "nonwhite", "educ", "income"]
lj = sp.mediate(jobs, "work1", "treat", "job_seek", CJ, interaction=True, inference="robust")
e = effects(lj)
ex3_7_lin = scalars(ATE=e["TE"], NDE=e["NDE"], NIE=e["NIE"])
ex3_7_lin_cde = scalars(CDE=sp.four_way_decomposition(jobs, "work1", "treat", "job_seek", CJ, m0=4).cde)
ex3_7_lin, ex3_7_lin_cde

# %% [markdown]
# `cmed sim ((logit) Y) ((regress) M) D = C` with a D × M interaction: a
# logit outcome and a normal mediator. Stata's `mediate` does not take this
# pair; `sp.mediate` integrates the mediator out by Gauss–Hermite
# quadrature with the mediator regression's maximum-likelihood residual
# variance, and `ch03.do` computes the same integral in Mata (60 nodes).
# `cmed sim` draws the mediator instead (1,000 draws per unit), so the
# book's numbers differ by simulation error.

# %%
sim7 = sp.mediate(jobs, "work1", "treat", "job_seek", CJ, interaction=True,
                  outcome_model="logit", mediator_model="linear", inference="robust")
e = effects(sim7)
ex3_7_sim = scalars(NIE=e["NIE"], NDE=e["NDE"], TE=e["TE"])
ex3_7_sim

# %% [markdown]
# `cmed impute ((logit) Y) M D = C, m(4)`: the CDE at job_seek = 4 from a
# logit outcome model with D × M, the average change in the predicted
# probability when D goes from 0 to 1.

# %%
jobs["treat_x_job_seek"] = jobs["treat"] * jobs["job_seek"]
lg = sp.logit(f"work1 ~ treat + job_seek + treat_x_job_seek + {' + '.join(CJ)}", jobs)
p1 = np.asarray(lg.predict(at(jobs, treat=1, job_seek=4, treat_x_job_seek=4)))
p0 = np.asarray(lg.predict(at(jobs, treat=0, job_seek=4, treat_x_job_seek=0)))
ex3_7_imp_cde = scalars(CDE=np.mean(p1 - p0))
ex3_7_imp_cde

# %% [markdown]
# ## Figure 3.10 — Sensitivity of the JOBS estimates
#
# Bias-adjusted NDE = NDE − δ_UY · δ_DU and NIE = NIE + δ_UY · δ_DU on a
# 21 × 21 grid of δ ∈ [−0.1, 0.1]; compared through summaries of the grid.

# %%
g = np.round(np.arange(-10, 11) / 100, 2)
prod = np.multiply.outer(g, g)
nde_adj = ex3_7_lin.params["NDE"] - prod
nie_adj = ex3_7_lin.params["NIE"] + prod
ex3_10_sens = scalars(nde_mean=nde_adj.mean(), nie_mean=nie_adj.mean(),
                      nde_absmean=np.abs(nde_adj).mean(), nde_min=nde_adj.min(), nie_max=nie_adj.max())
ex3_10_sens
