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
# # Chapter 4 — Exposure-induced confounding and interventional effects
#
# Wodtke and Zhou, *Causal Mediation Analysis* (2026), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book (Stata) | StatsPAI | Stata |
# |---|---|---|
# | `bysort ... : tabstat` (Table 4.1) | pandas `groupby` | `summarize` by cell |
# | `ologit L D C` (Figure 4.9) | `sp.ologit` | `ologit` |
# | `reg M D C` | `sp.regress` | `regress` |
# | `glm Y i.D##c.M L C, family(binomial) link(logit)` (fractional outcome) | `sp.glm(family="binomial", link="logit")` | `glm` |
#
# **Not covered.** Almost all of this chapter's estimates need estimators
# StatsPAI does not have:
# - regression with residuals (`cmed linear Y M (L) D = C`, `rwrlite`:
#   Tables 4.2, 4.5, Figures 4.9–4.10) for interventional effects and CDEs;
# - inverse probability weighting of interventional effects (`cmed ipw`,
#   `ipwvent`, `ipwcde`: Tables 4.4–4.5, Figure 4.9);
# - the simulation estimator of interventional effects as the book defines
#   it (`cmed sim`, `ventsim`: Table 4.3). `sp.mediate_interventional`
#   exists, but it fits a different model: no D × M interaction in the
#   outcome model, a linear (not logit) model for the exposure-induced
#   confounder L, and a Monte Carlo point estimate where the integral is
#   available in closed form. Its numbers are shown below for illustration
#   and are not compared;
# - the covariate interactions `cxd cxm lxm` (gap of `sp.mediate`);
# - the custom Monte Carlo program `custsim` of Figure 4.9 (only the three
#   models it is built on are compared), the bootstrap intervals, and the
#   plots.
#
# Original code for this chapter: the programs in
# [`original/code/ch4/`](original/code/ch4/) (Table 4.1 and Figure 4.9 for
# the parts compared here) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cma_data import read
from cmfit import scalars, std, momcol, nlsy, NLSY_C

# %% [markdown]
# ## Table 4.1 — Cell means (NLSY79)
#
# Std. CES-D by mother's college, college attendance (`att22`), family income
# above $50,000 (`incgt50k`, the mediator) and unemployment (L), with counts.

# %%
t41 = read("nlsy79BK_ed2")
t41["momcol"] = momcol(t41["momedu"])
inc = t41["faminc_adj_age3539"]
t41["incgt50k"] = np.where((inc >= 0) & (inc <= 49999.99), 0.0,
                           np.where((inc >= 50000) & (inc <= 9999999), 1.0, inc))
t41 = t41.dropna(subset=["cesd_age40", "att22", "ever_unemp_age3539", "momcol", "incgt50k"]).reset_index(drop=True)
t41["y"] = std(t41["cesd_age40"])
cells = {}
for (c, d, i, l), g in t41.groupby(["momcol", "att22", "incgt50k", "ever_unemp_age3539"])["y"]:
    cells[f"y_c{int(c)}d{int(d)}i{int(i)}l{int(l)}"] = g.mean()
    cells[f"n_c{int(c)}d{int(d)}i{int(i)}l{int(l)}"] = len(g)
ex4_1_cells = scalars(**cells)
ex4_1_cells

# %% [markdown]
# ## Figure 4.9 — Plough use, authoritarian government, income and women in politics
#
# Prepared as in `figure_4-9.do`: complete cases on the variables used,
# `plow` rounded, `women_politics` as a share, and `authGov` = `polity2_2000`
# recoded −10…−6 = 1, −5…5 = 2, 6…10 = 3. D = `plow`, L = `authGov`, M =
# `ln_income`, Y = `women_politics`; C = agricultural suitability, tropical
# climate, large animals, ruggedness. The book's Monte Carlo (`custsim`)
# draws from these three models.

# %%
pl = read("plowUse")
pl = pl.dropna(subset=["women_politics", "plow", "ln_income", "agricultural_suitability",
                       "tropical_climate", "large_animals", "rugged", "polity2_2000"]).copy()
pl["plow"] = np.round(pl["plow"])  # Stata round(): halves away from zero; no halves here
pl["women_politics"] = pl["women_politics"] / 100
pl["authGov"] = pd.cut(pl["polity2_2000"], [-10.5, -5.5, 5.5, 10.5], labels=[1, 2, 3]).astype(float)
pl["plow_x_ln_income"] = pl["plow"] * pl["ln_income"]
CP = "agricultural_suitability + tropical_climate + large_animals + rugged"
print(len(pl), pl["authGov"].value_counts().sort_index().to_dict())

# %%
ex4_9_lmodel = sp.ologit(f"authGov ~ plow + {CP}", pl)
ex4_9_mmodel = sp.regress(f"ln_income ~ plow + {CP}", pl)
ex4_9_ymodel = sp.glm(f"women_politics ~ plow + ln_income + plow_x_ln_income + authGov + {CP}",
                      pl, family="binomial", link="logit")
print(ex4_9_lmodel.summary())
print(ex4_9_ymodel.summary())

# %% [markdown]
# ## For illustration: `sp.mediate_interventional` on the NLSY79 (not compared)
#
# Table 4.3's design (L = unemployment, M = log income), fitted with
# StatsPAI's interventional-effects estimator. As said above, its model
# differs from `cmed sim` (no D × M term, linear model for L) and its point
# estimate is itself a Monte Carlo average, so these numbers are not
# compared with Stata.

# %%
nl4 = nlsy("ever_unemp_age3539", "log_faminc_adj_age3539")
vent = sp.mediate_interventional(nl4, "y", "att22", "log_faminc_adj_age3539", NLSY_C,
                                 tv_confounders=["ever_unemp_age3539"], n_mc=2000, n_boot=50, seed=3308004)
vent.detail
