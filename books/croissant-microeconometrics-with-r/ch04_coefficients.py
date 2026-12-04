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
# # Chapter 4 — Interpretation of the coefficients
#
# Croissant, *Microeconometrics with R* (2025), Chapter 4, re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm()` with `log()`, `I()`, `:` and `*` | `sp.regress` on generated columns | `regress` |
# | factors, `fct_lump`, `fct_relevel` | dummies in R's level order | `ib#.` / dummies |
# | `marginaleffects::slopes()`, `avg_slopes()` | `sp.lincom` (the slopes are linear in the coefficients) | `lincom` |
#
# California wines (`wine`): price and production in different units and
# with logs, dummy and categorical covariates, interactions; Kuznets'
# curve (`kuznets`) and marginal effects. Not compared: `poly()`'s
# orthogonal polynomials (the book shows they give the same fit as the raw
# polynomial, which is compared) and `datagrid()` displays.
#
# Original code for this chapter:
# [`coefficients.qmd`](original/chapters/coefficients.qmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from mx_data import read_data
from mxfit import Fit, scalars, lc, resid, vc

wine = read_data("wine")
wine["score"] = wine.score / 100
wine2 = pd.DataFrame({"x": wine.cases, "y": wine.price})
wine2["w"] = wine2.x * 0.009
wine2["q"] = wine2.y * 1.5
for v in ("x", "w", "y", "q"):
    wine2["l" + v] = np.log(wine2[v])

# %% [markdown]
# ## 4.1 Numerical covariate
#
# Price on production, with the price in dollars (`y`) or 1.5 times dollars
# (`q`) and the production in cases (`x`) or cubic metres (`w`), in levels
# and logs: the units change the coefficients in the ways the text derives.

# %%
sec4_1_nn_yx = sp.regress("y ~ x", data=wine2)
sec4_1_nn_yw = sp.regress("y ~ w", data=wine2)
sec4_1_nn_qx = sp.regress("q ~ x", data=wine2)
sec4_1_nn_qw = sp.regress("q ~ w", data=wine2)
sec4_1_nl_yx = sp.regress("y ~ lx", data=wine2)
sec4_1_nl_yw = sp.regress("y ~ lw", data=wine2)
sec4_1_nl_qx = sp.regress("q ~ lx", data=wine2)
sec4_1_ln_yx = sp.regress("ly ~ x", data=wine2)
sec4_1_ln_yw = sp.regress("ly ~ w", data=wine2)
sec4_1_ln_qw = sp.regress("lq ~ w", data=wine2)
sec4_1_ll_yx = sp.regress("ly ~ lx", data=wine2)
sec4_1_ll_yw = sp.regress("ly ~ lw", data=wine2)
sec4_1_ll_qx = sp.regress("lq ~ lx", data=wine2)
sec4_1_ll_qw = sp.regress("lq ~ lw", data=wine2)
sec4_1_exp_int = float(np.exp(sec4_1_ln_yx.params["Intercept"]))
print(sec4_1_ll_yx.summary())

# %% [markdown]
# Age of the wine as an integer covariate.

# %%
sec4_1_age = sp.regress("price ~ age", data=wine)

# %% [markdown]
# ## 4.2 Categorical covariate
#
# A dummy for a single vineyard, then the regions lumped into the two most
# frequent ones and `Other` (`fct_lump(region, 2)`, levels `napavalley`,
# `sonoma`, `Other`), with and without intercept, with `Other` as the
# reference (`fct_relevel`), in levels and in logs.

# %%
wine["vyd"] = (wine.vineyard == "yes").astype(float)
wine["lprice"] = np.log(wine.price)
wine["vineyardyes"] = wine.vyd
wine["vineyardno"] = 1 - wine.vyd
m = wine.groupby("vineyard", observed=True).price.mean()
sec4_2_means = scalars(no=m["no"], yes=m["yes"])
sec4_2_vyd = sp.regress("price ~ vyd", data=wine)
sec4_2_vyd_noint = sp.regress("price ~ vineyardno + vineyardyes - 1", data=wine)
sec4_2_log_bin = sp.regress("lprice ~ vyd", data=wine)

wine["reg"] = np.where(wine.region.isin(["napavalley", "sonoma"]), wine.region.astype(str), "Other")
for r in ("napavalley", "sonoma", "Other"):
    wine["reg_" + r] = (wine.reg == r).astype(float)
mr = wine.groupby("reg").agg(mprice=("price", "mean"), lprice=("lprice", "mean"))
sec4_2_reg_means = scalars(**{f"{k}_{r}": mr.loc[r, k] for r in ("napavalley", "sonoma", "Other")
                              for k in ("mprice", "lprice")})
sec4_2_lin_1 = sp.regress("price ~ reg_napavalley + reg_sonoma + reg_Other - 1", data=wine)
sec4_2_lin_2 = sp.regress("price ~ reg_sonoma + reg_Other", data=wine)
sec4_2_lin_2b = sp.regress("price ~ reg_napavalley + reg_sonoma", data=wine)
sec4_2_log_3 = sp.regress("lprice ~ reg_napavalley + reg_sonoma + reg_Other - 1", data=wine)
sec4_2_log_2 = sp.regress("lprice ~ reg_napavalley + reg_sonoma", data=wine)
print(sec4_2_lin_2.summary())

# %% [markdown]
# ## 4.3 Several covariates
#
# Log production and region together, then the production in cubic metres
# interacted with the score (only the product, both main effects and the
# product) and with the age.

# %%
wine["lcases"] = np.log(wine.cases)
sec4_3_di_us = sp.regress("lprice ~ lcases + reg_napavalley + reg_sonoma", data=wine)
wine["prodcubm"] = wine.cases * 0.009
wine["prod_score"] = wine.prodcubm * wine.score
wine["prod_age"] = wine.prodcubm * wine.age
sec4_3_mult = sp.regress("price ~ prod_score", data=wine)
sec4_3_add_mult = sp.regress("price ~ prodcubm + score + prod_score", data=wine)
sec4_3_inter_age = sp.regress("price ~ prodcubm + age + prod_age", data=wine)
sec4_3_add_mult.params

# %% [markdown]
# ## 4.4 Marginal effects
#
# Kuznets' curve: the variance of log income on log GNP and its square.

# %%
kuz = read_data("kuznets")
kuz["lgnp"] = np.log(kuz.gnp)
kuz["lgnp2"] = kuz.lgnp ** 2
kc = sp.regress("varlog ~ lgnp + lgnp2", data=kuz)
sec4_4_kuznets = kc
b, V = kc.params, vc(kc)

# %% [markdown]
# The marginal effect of GNP, `b1 / gnp + 2 b2 log(gnp) / gnp`, and its
# standard error for the first three countries; its average over the
# sample (`avg_slopes`) and its value at the mean GNP. Each one is linear
# in the coefficients, so `sp.lincom` gives the estimate and the standard
# error.

# %%
def me_gnp(gnp):
    return sp.lincom(kc, f"{float(1 / gnp)!r}*lgnp + {float(2 * np.log(gnp) / gnp)!r}*lgnp2")


sec4_4_me_1, sec4_4_me_2, sec4_4_me_3 = (lc(me_gnp(g)) for g in kuz.gnp[:3])
a1, a2 = float((1 / kuz.gnp).mean()), float((2 * np.log(kuz.gnp) / kuz.gnp).mean())
sec4_4_ame = lc(sp.lincom(kc, f"{a1!r}*lgnp + {a2!r}*lgnp2"))
sec4_4_mem = lc(me_gnp(kuz.gnp.mean()))

# %% [markdown]
# The general wine model: log price on the region, log score, log
# production in cubic metres and their interaction, the region times log
# score, and the vineyard dummy. The average slopes of `score` and of
# `lprodcubm` (`avg_slopes(u)`): with logs and interactions these are
# averages of linear combinations of the coefficients.

# %%
wine["lscore"] = np.log(wine.score)
wine["lprodcubm"] = np.log(wine.prodcubm)
wine["lscore_lprod"] = wine.lscore * wine.lprodcubm
wine["sonoma_lscore"] = wine.reg_sonoma * wine.lscore
wine["other_lscore"] = wine.reg_Other * wine.lscore
u = sp.regress("lprice ~ reg_sonoma + reg_Other + lscore + lprodcubm + vyd + lscore_lprod"
               " + sonoma_lscore + other_lscore", data=wine)
sec4_4_general = u
inv = 1 / wine.score
sec4_4_ame_score = lc(sp.lincom(u, f"{float(inv.mean())!r}*lscore + {float((wine.lprodcubm * inv).mean())!r}*lscore_lprod"
                                   f" + {float((wine.reg_sonoma * inv).mean())!r}*sonoma_lscore"
                                   f" + {float((wine.reg_Other * inv).mean())!r}*other_lscore"))
sec4_4_ame_lprod = lc(sp.lincom(u, f"lprodcubm + {float(wine.lscore.mean())!r}*lscore_lprod"))
print(u.summary())
