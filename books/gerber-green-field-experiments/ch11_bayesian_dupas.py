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
# # Chapter 11 — Integration of research findings
#
# Gerber and Green, *Field Experiments* (2012), Chapter 11: the Bayesian
# updating of Figure 11.1 and the dose–response curves of Dupas's (2010)
# bed-net pricing experiment (Figures 11.2 and 11.3), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `rnorm(1e6, 8, .89)`: the posterior drawn for a density plot | the normal–normal update in closed form | the same formula |
# | `lm(purchaserate ~ price)`, `lm(logitr ~ price)` | `sp.regress` | `regress` |
# | `lm(purchaserate ~ logprice)`, `lm(logitr ~ logprice)` | `sp.regress` on `np.log(price)` | `regress` on `ln(price)` |
# | R² printed on the figures | `.diagnostics["R-squared"]` | `e(r2)` |
#
# **Not covered.** The figures themselves (density curves and scatter
# plots); the million normal draws of Figure 11.1 only draw the curves.
#
# Original code for this chapter:
# [`GerberGreenBook_Chapter11_Code_Figure_11_1.R`](original/GerberGreenBook_Chapter11_Code_Figure_11_1.R),
# [`Dupas_WorkingPaper_2010_Code_Figures_11_2_11_3.R`](original/Dupas_WorkingPaper_2010_Code_Figures_11_2_11_3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from ffe_data import read
from ggfit import scalars

# %% [markdown]
# ## Figure 11.1 — prior, experimental result and posterior
#
# A prior N(0, 2²) combined with an experimental estimate of 10 with
# standard error 1: the posterior mean is the precision-weighted average and
# the posterior variance the inverse of the summed precisions, which gives
# the N(8, 0.89²) the R code draws from.

# %%
prior_mean, prior_sd, exp_mean, exp_se = 0.0, 2.0, 10.0, 1.0
w_prior, w_exp = 1 / prior_sd**2, 1 / exp_se**2
ex11_1_posterior = scalars(mean=(w_prior * prior_mean + w_exp * exp_mean) / (w_prior + w_exp),
                           sd=np.sqrt(1 / (w_prior + w_exp)))
print(ex11_1_posterior)

# %% [markdown]
# ## Figures 11.2 and 11.3 — bed-net purchase rates by price (Dupas 2010)
#
# Four price points; the purchase rate and its logit, against price and
# against log price.

# %%
bed = read("Dupas_WorkingPaper_2010").astype(float)
bed["logprice"] = np.log(bed.price)
print(bed)
ex11_2_lin = sp.regress("purchaserate ~ price", bed)
ex11_2_logit = sp.regress("logitr ~ price", bed)
ex11_3_lin = sp.regress("purchaserate ~ logprice", bed)
ex11_3_logit = sp.regress("logitr ~ logprice", bed)
ex11_3_r2 = scalars(**{k: m.diagnostics["R-squared"] for k, m in
                     {"fig11_2_lin": ex11_2_lin, "fig11_2_logit": ex11_2_logit,
                      "fig11_3_lin": ex11_3_lin, "fig11_3_logit": ex11_3_logit}.items()})
print(ex11_3_r2)

# %% [markdown]
# The book's figures print R² = 0.897, 0.925, 0.955 and 0.968.
