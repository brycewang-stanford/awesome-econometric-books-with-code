# %% [markdown]
# # Chapter 23 — Integration (is the design robust to the model?)
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 23, Declaration 23.1.
# Stata reference: [`stata/ch23.do`](stata/ch23.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ Z)` (A), `lm_robust(Y ~ Z + X)` (A′) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
#
# Three models of the world: X is unrelated to treatment (model 1), X is a
# pretreatment confounder (model 2), X is posttreatment (model 3). Each
# answer strategy is diagnosed under each model. Data are NumPy draws shared
# with Stata (see Chapter 2).
#
# Original code for this chapter: [`declaration_23.1a.R`](original/book/scripts_declarations/declaration_23.1a.R) to
# [`declaration_23.1d.R`](original/book/scripts_declarations/declaration_23.1d.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress

warnings.simplefilter("ignore")

# %%
for m in [1, 2, 3]:
    sk = rs.simulate(f"d23_1_m{m}", rs.draw_23_1, 500, model=m)
    globals()[f"ex23_1_m{m}_a"] = diagnose(sk, lambda d: from_regress(sp.regress("Y ~ Z", data=d, vce="hc2"), "Z"))
    globals()[f"ex23_1_m{m}_aprime"] = diagnose(
        sk, lambda d: from_regress(sp.regress("Y ~ Z + X", data=d, vce="hc2"), "Z"))
ex23_1 = sp.regress("Y ~ Z + X", data=sk[sk.sim == 1], vce="hc2")
ex23_1_m3_aprime
