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
# # Chapter 5 — Multiple mediators and path-specific effects
#
# Wodtke and Zhou, *Causal Mediation Analysis* (2026), Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (Stata) | StatsPAI | Stata |
# |---|---|---|
# | `cmed linear Y M D = C` (one mediator, Table 5.1) | `sp.mediate` | `cmed linear` |
# | `cmed linear Y (M2 M1) D = C` (joint natural effects, Table 5.2) | `sp.regress` products of coefficients (`cmfit.linmed`) | `cmed linear` |
# | `cmed linear ..., paths` (Tables 5.5, 5.8) | `sp.regress` products of coefficients (`cmfit.linpath`) | `cmed linear, paths` |
# | `cmed impute ..., paths` (pure imputation, Tables 5.6, 5.9) | `sp.mediate_paths(ps=False)` | `rpathimp.ado` (the R/text estimator; see below) |
# | `cmed impute ((regress) Y) (M2 M1) ((logit) D) = C, paths` (weighted imputation, Table 5.6) | `sp.mediate_paths(ps=True)` | `cmed impute, paths` |
# | `reg` (Figure 5.6 sensitivity calibration) | `sp.regress` | `regress` |
#
# **Mediators.** In the NLSY79 the first mediator M1 is unemployment
# (`ever_unemp_age3539`) and the second, M2, log family income
# (`log_faminc_adj_age3539`), affected by M1. In Brader et al. (2008), M1 is
# perceived harm (`p_harm`) and M2 anxiety (`emo`). PSE_DY is the direct
# path, PSE_DM2Y the path D → M2 → Y and PSE_DM1Y the path D → M1 → Y (with
# M1 → M2 → Y), the type I decomposition.
#
# **Not covered.** Inverse probability weighting of the multivariate
# natural effects and the path-specific effects (`cmed ipw ...`, `ipwmed`,
# `ipwpath`; Tables 5.2, 5.5, 5.8), the `cxd`/`cxm` covariate interactions,
# the bootstrap intervals and the plots. The sensitivity analysis of
# Figure 5.6 is only checked through the regressions it is calibrated on.
# Table 5.4 (cell means) is the program of Table 4.1, compared in
# Chapter 4 (`ex4_1_cells`).
#
# Original code: [`original/code/ch5/`](original/code/ch5/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cma_data import read
from cmfit import scalars, effects, std, nlsy, linmed, linpath, NLSY_C

D, M1, M2 = "att22", "ever_unemp_age3539", "log_faminc_adj_age3539"
C = NLSY_C

# %% [markdown]
# Notes for the parity report: the pure-imputation rows are compared with
# the estimator of the book's text and its R package, not with `cmed
# impute`'s own numbers (see Table 5.6 below).

# %%
PARITY_NOTES = {
    "ex5_6_pathimp": "Stata reference is rpathimp.ado, the R/text pure-imputation estimator "
                     "(cmed impute regresses the imputations on D and C instead; see the README)",
    "ex5_9_pathimp_nointer": "as ex5_6_pathimp",
    "ex5_9_pathimp_inter": "as ex5_6_pathimp",
}

# %% [markdown]
# ## Table 5.1 — One mediator at a time (NLSY79)
#
# Each mediator on its own analytic sample (complete on that mediator).
# Without D × M: `sp.mediate(interaction=False)`; with it,
# `sp.mediate(inference="robust")`, whose sample averages equal `cmed`'s
# values at the covariate means for linear models (Chapter 3).

# %%
out = {}
for tag, m in (("m1", M1), ("m2", M2)):
    nl = nlsy(m)
    e0 = effects(sp.mediate(nl, "y", D, m, C, interaction=False, inference="delta"))
    e1 = effects(sp.mediate(nl, "y", D, m, C, interaction=True, inference="robust"))
    out[f"{tag}_nointer"] = scalars(ATE=e0["TE"], NDE=e0["NDE"], NIE=e0["NIE"])
    out[f"{tag}_inter"] = scalars(ATE=e1["TE"], NDE=e1["NDE"], NIE=e1["NIE"])
    print(m, len(nl))
ex5_1_m1_nointer, ex5_1_m1_inter = out["m1_nointer"], out["m1_inter"]
ex5_1_m2_nointer, ex5_1_m2_inter = out["m2_nointer"], out["m2_inter"]
pd.DataFrame({k: v.params for k, v in out.items()})

# %% [markdown]
# ## Table 5.2 — Both mediators as one block: multivariate natural effects
#
# `cmed linear Y (M2 M1) D = C`. `sp.mediate` takes one mediator, so the
# multivariate NDE and NIE are built from `sp.regress` fits with `linmed`'s
# formulas (`cmfit.linmed`): MNDE = γ_D + Σ γ_DMk β0_k and
# MNIE = Σ β_Dk (γ_Mk + γ_DMk), with the covariates centred.

# %%
nl2 = nlsy(M1, M2)
print(len(nl2))
j0 = linmed(nl2, "y", D, [M1, M2], C, interaction=False)
j1 = linmed(nl2, "y", D, [M1, M2], C, interaction=True)
ex5_2_joint_nointer = scalars(ATE=j0["ATE"], MNDE=j0["NDE"], MNIE=j0["NIE"])
ex5_2_joint_inter = scalars(ATE=j1["ATE"], MNDE=j1["NDE"], MNIE=j1["NIE"])
ex5_2_joint_nointer, ex5_2_joint_inter

# %% [markdown]
# ## Table 5.5 — Path-specific effects from linear models
#
# `cmed linear ..., paths` nests `linmed`: PSE_DY is the MNDE of {M1, M2},
# PSE_DM2Y the NDE of {M1} minus that, PSE_DM1Y the NIE of {M1} and the
# ATE the one of the {M1} model (`cmfit.linpath`).

# %%
ex5_5_paths_nointer = scalars(**linpath(nl2, "y", D, [M1, M2], C, interaction=False))
ex5_5_paths_inter = scalars(**linpath(nl2, "y", D, [M1, M2], C, interaction=True))
ex5_5_paths_nointer, ex5_5_paths_inter

# %% [markdown]
# ## Table 5.6 — Imputation estimators of path-specific effects
#
# `sp.mediate_paths` implements the pure imputation estimator as the book
# defines it (and as its R package `cmedR::pathimp` and R `paths` compute
# it): impute E[Y | D = 1, C, M1..Mj] for everyone, regress the imputations
# on C among the D = 0 units and average the fitted values. The Stata module
# `cmed impute ..., paths` regresses the imputations on D and C in the whole
# sample instead and predicts at D = 0, which gives different numbers
# (PSE_DY −0.0233, PSE_DM2Y −0.0404, PSE_DM1Y −0.0063; they equal
# `linpath`'s). The Stata reference for this row is therefore
# [`stata/rpathimp.ado`](stata/rpathimp.ado), the text's estimator written
# in Stata; `cmed`'s own numbers are printed in the log.
#
# The weighted imputation estimator (`((logit) D)`, `ps=True`) is the same
# in all three.

# %%
def pse(r):
    t = r.model_info["type1"]
    return scalars(ATE=r.estimate, PSE_DY=t["direct"], PSE_DM2Y=t["via_M2"], PSE_DM1Y=t["via_M1"])


imp = sp.mediate_paths(nl2, "y", D, [M1, M2], C, interaction=False, n_boot=50, seed=3308004)
impw = sp.mediate_paths(nl2, "y", D, [M1, M2], C, interaction=False, ps=True, n_boot=50, seed=3308004)
ex5_6_pathimp, ex5_6_pathimp_w = pse(imp), pse(impw)
impw.detail

# %% [markdown]
# ## Tables 5.8–5.9 — Brader, Valentino and Suhay (2008)
#
# Treatment `tone_eth` (negative story about a Latino immigrant), outcome
# the standardized opposition to immigration (`4 − immigr`), mediators
# perceived harm (M1) and anxiety (M2), covariates age, female, education
# dummies (`tab ppeducat, gen()`: high school, some college, BA) and income.

# %%
br = read("Brader_et_al2008")
br = br.dropna(subset=["immigr", "emo", "p_harm", "tone_eth", "ppage", "ppeducat", "ppgender", "ppincimp"]).astype(float)
br["std_immigr"] = std(4 - br["immigr"])
br["hs"], br["sc"], br["ba"] = [(br["ppeducat"] == v).astype(float) for v in (4, 5, 6)]
br["female"] = (br["ppgender"] == 4).astype(float)
CB = ["ppage", "female", "hs", "sc", "ba", "ppincimp"]
br = br.reset_index(drop=True)
print(len(br))

# %%
ex5_8_paths_nointer = scalars(**linpath(br, "std_immigr", "tone_eth", ["p_harm", "emo"], CB, interaction=False))
ex5_8_paths_inter = scalars(**linpath(br, "std_immigr", "tone_eth", ["p_harm", "emo"], CB, interaction=True))
bi0 = sp.mediate_paths(br, "std_immigr", "tone_eth", ["p_harm", "emo"], CB, interaction=False, n_boot=50, seed=3308004)
bi1 = sp.mediate_paths(br, "std_immigr", "tone_eth", ["p_harm", "emo"], CB, interaction=True, n_boot=50, seed=3308004)
ex5_9_pathimp_nointer, ex5_9_pathimp_inter = pse(bi0), pse(bi1)
pd.DataFrame({"5.8 linear": ex5_8_paths_nointer.params, "5.8 linear, D×M": ex5_8_paths_inter.params,
              "5.9 imputation": ex5_9_pathimp_nointer.params, "5.9 imputation, D×M": ex5_9_pathimp_inter.params})

# %% [markdown]
# ## Figure 5.6 — Regressions behind the sensitivity analysis
#
# The bias formulas of Figure 5.6 are calibrated on the outcome regression
# and on the regressions of two candidate unobserved confounders (female,
# BA) on the treatment, mediators and the other covariates.

# %%
ex5_6_fig_uy = sp.regress("std_immigr ~ tone_eth + p_harm + emo + ppage + female + hs + sc + ba + ppincimp", br)
ex5_6_fig_du_female = sp.regress("female ~ tone_eth + p_harm + emo + ppage + hs + sc + ba + ppincimp", br)
ex5_6_fig_du_ba = sp.regress("ba ~ tone_eth + p_harm + emo + ppage + female + hs + sc + ppincimp", br)
print(ex5_6_fig_uy.summary())
