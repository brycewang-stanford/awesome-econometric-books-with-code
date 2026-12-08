# %% [markdown]
# # Chapter 13 — Designing in code
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 13. Stata reference: [`stata/ch13.do`](stata/ch13.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ Z)`, `lm_robust(Y ~ Z + X)` (HC2) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
#
# Declaration 13.1 is the two-arm design of Declaration 10.1 (N = 100, effect
# 0.2, OLS with HC2); its diagnosis is `ex10_1_diag` in Chapter 10. Data are
# NumPy draws shared with Stata (see Chapter 2).
#
# Original code for this chapter: [`declaration_13.1.R`](original/book/scripts_declarations/declaration_13.1.R),
# [`declaration_13.2.R`](original/book/scripts_declarations/declaration_13.2.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress

warnings.simplefilter("ignore")

# %% [markdown]
# ## Declaration 13.2 — a 20% sample of 1,000; unadjusted and covariate-adjusted estimators

# %%
sims13_2 = rs.simulate("d13_2", rs.draw_13_2, 500)
ex13_2 = sp.regress("Y ~ Z + X", data=sims13_2[sims13_2.sim == 1], vce="hc2")
print(ex13_2.summary())

# %%
ex13_2_dim = diagnose(sims13_2, lambda d: from_regress(sp.regress("Y ~ Z", data=d, vce="hc2"), "Z"))
ex13_2_ols = diagnose(sims13_2, lambda d: from_regress(sp.regress("Y ~ Z + X", data=d, vce="hc2"), "Z"))
ex13_2_ols
