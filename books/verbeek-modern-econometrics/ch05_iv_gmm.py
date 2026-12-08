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
# # Chapter 5 — Endogenous regressors, instrumental variables and GMM
#
# Verbeek, *A Guide to Modern Econometrics*, Chapter 5, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# **Data.** `schooling` (Card's NLSYM extract, 3,010 men) and `pricing`
# (monthly returns on ten size portfolios, the risk-free rate and real
# consumption growth, February 1959 – November 1993); both are the same in
# the 2nd and the 5th edition.
#
# | R (Negash) | StatsPAI | Stata |
# |---|---|---|
# | `ivreg(y ~ x + w \| z + w)` (AER) | `sp.ivreg("y ~ (x ~ z) + w", data=d)` | `ivregress 2sls y (x = z) w, small` |
# | `gmm(g, x, t0, type="iterative")` | `sp.gmm(g, theta0, method="iterative")` | `gmm (...) (...), igmm` |
# | `gmm(g, x, t0, type="cue")` | `sp.gmm(g, theta0, method="cue")` | Mata `optimize()` on the CUE criterion (Stata's `gmm` has no CUE) |
#
# **Not covered.** Tables 5.4–5.6 (institutions and GDP per capita,
# Acemoglu–Johnson–Robinson data in the 5th edition's `institutions`, which
# has no open copy).
#
# Original code for this chapter:
# [`negash-r/chapter05.R`](original/negash-r/chapter05.R),
# [`negash-stata/chapter05.txt`](original/negash-stata/chapter05.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from vb_data import read
from vbfit import scalars

# %% [markdown]
# ## Table 5.1 — Wage equation estimated by OLS
#
# Stata: `regress lwage76 ed76 exp76 exp76sq black smsa76 south76`

# %%
sch = read("schooling")
sch["exp76sq"] = sch["exp76"] ** 2
sch["age76sq"] = sch["age76"] ** 2
ex5_1 = sp.regress("lwage76 ~ ed76 + exp76 + exp76sq + black + smsa76 + south76", data=sch)
print(ex5_1.summary())

# %% [markdown]
# ## Table 5.2 — Reduced form for schooling
#
# Stata: `regress ed76 age76 age76sq black smsa76 south76 nearc4`

# %%
ex5_2 = sp.regress("ed76 ~ age76 + age76sq + black + smsa76 + south76 + nearc4", data=sch)
print(ex5_2.summary())

# %% [markdown]
# ## Table 5.3 — Wage equation estimated by IV
#
# Schooling, and with it experience (age − schooling − 6) and its square,
# are endogenous; age, age squared and living near a four-year college are
# the instruments (R's code; the book's Table 5.3). Stata: `ivregress 2sls
# lwage76 (ed76 exp76 exp76sq = age76 age76sq nearc4) black smsa76
# south76, small`

# %%
ex5_3 = sp.ivreg("lwage76 ~ (ed76 + exp76 + exp76sq ~ age76 + age76sq + nearc4) + black + smsa76 + south76",
                 data=sch)
print(ex5_3.summary())

# %% [markdown]
# Negash's Stata log treats only `ed76` as endogenous and keeps experience
# among the instruments; that regression too. Stata: `ivregress 2sls
# lwage76 (ed76 = age76 age76sq nearc4) exp76 exp76sq black smsa76 south76,
# small`

# %%
ex5_3_ed = sp.ivreg("lwage76 ~ (ed76 ~ age76 + age76sq + nearc4) + exp76 + exp76sq + black + smsa76 + south76",
                    data=sch)
print(ex5_3_ed.params.round(4).to_dict())

# %% [markdown]
# ## Table 5.7 — GMM estimation of the consumption-based asset pricing model
#
# With δ the discount factor, γ the coefficient of relative risk aversion
# and C(t+1)/C(t) = `cons`, the Euler conditions give eleven moments: the
# risk-free asset, δ (C(t+1)/C(t))^(−γ) (1 + rf) − 1, and the ten size
# portfolios' excess returns, δ (C(t+1)/C(t))^(−γ) (rj − rf). Iterated GMM
# from (δ, γ) = (1, 5) as in R's code, the moment covariance not centred
# (Stata's default; R's `gmm` centres it). Stata: `gmm (eq0: {delta}*
# cons^(-{gamma})*(1+rf) - 1) (eq1: ...) ..., igmm`, and `estat overid`
# for the J statistic.

# %%
pr = read("pricing")
P = np.column_stack([pr["cons"], 1 + pr["rf"]] + [pr[f"r{j}"] - pr["rf"] for j in range(1, 11)])


def euler(theta, _d=None):
    m = theta[0] * P[:, 0] ** (-theta[1])
    return np.column_stack([m * P[:, 1] - 1] + [m * P[:, k] for k in range(2, 12)])


ex5_7_igmm = sp.gmm(euler, np.array([1.0, 5.0]), method="iterative", param_names=["delta", "gamma"],
                    maxiter=1000, tol=1e-12)
print(ex5_7_igmm.summary())
ex5_7_igmm_j = float(ex5_7_igmm.diagnostics["J_stat"])
ex5_7_igmm_j

# %% [markdown]
# The continuously updated estimator (R: `type="cue"`) minimises
# n · ḡ(θ)' S(θ)⁻¹ ḡ(θ), the weight re-evaluated at every θ. Stata's `gmm`
# has no CUE; the reference is the same criterion minimised with Mata's
# `optimize()` from the iterated estimate, standard errors
# (D' S⁻¹ D)⁻¹ / n at the optimum (D by numerical derivatives), as R
# reports them.

# %%
ex5_7_cue = sp.gmm(euler, ex5_7_igmm.params.to_numpy(), method="cue", param_names=["delta", "gamma"],
                   maxiter=1000, tol=1e-12)
print(ex5_7_cue.summary())
ex5_7_cue_j = float(ex5_7_cue.diagnostics["J_stat"])
ex5_7_cue_j
