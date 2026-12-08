# %% [markdown]
# # Chapter 4 — Getting started
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 4. Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `difference_in_means(Y ~ Z)` | `sp.difference_in_means` | `regress Y Z, vce(hc2)` |
# | `diagnose_design(declaration_4.1, sims = 100)` | `diagnose()` | `pdiag` |
#
# The book diagnoses this design with 100 simulations; so does this script.
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# Original code for this chapter: [`declaration_4.1.R`](original/book/scripts_declarations/declaration_4.1.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_causal

warnings.simplefilter("ignore")

# %% [markdown]
# ## Declaration 4.1 — sample 50 of 100, assign half, difference in means

# %%
sims4_1 = rs.simulate("d4_1", rs.draw_4_1, 100)
ex4_1 = sp.difference_in_means(sims4_1[sims4_1.sim == 1], "Y", "Z")
print(ex4_1.summary())

# %%
ex4_1_diag = diagnose(sims4_1, lambda d: from_causal(sp.difference_in_means(d, "Y", "Z")))
ex4_1_diag
