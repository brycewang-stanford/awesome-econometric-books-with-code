# %% [markdown]
# # Chapter 5 — Declaring designs
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 5. Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ 1, subset = X == 1)` (HC2) | `sp.regress("Y ~ 1", vce="hc2")` | `regress Y if X == 1, vce(hc2)` |
#
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# Original code for this chapter: [`declaration_5.1.R`](original/book/scripts_declarations/declaration_5.1.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress

warnings.simplefilter("ignore")
S = 500

# %% [markdown]
# ## Declaration 5.1 — mean of a binary outcome among X = 1, 10% simple random sample

# %%
sims5_1 = rs.simulate("d5_1", rs.draw_5_1, S)
d = sims5_1[sims5_1.sim == 1]
ex5_1 = sp.regress("Y ~ 1", data=d[d.X == 1], vce="hc2")
print(ex5_1.summary())

# %%
ex5_1_diag = diagnose(sims5_1, lambda d: from_regress(sp.regress("Y ~ 1", data=d, vce="hc2"), "Intercept"),
                      subset=lambda d: d.X == 1)
ex5_1_diag
