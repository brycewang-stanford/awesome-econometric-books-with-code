# %% [markdown]
# # Chapter 12 — Design example (a cluster-randomized trial in Italian villages)
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 12. Stata reference: [`stata/ch12.do`](stata/ch12.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ Z, clusters = villages, se_type = "stata")` | `sp.regress("Y ~ C(Z)", cluster="villages")` | `regress Y i.Z, vce(cluster villages)` |
#
# 660 villages of 100 citizens; 192 villages are sampled and 48 citizens in
# each; villages are assigned to a neutral, a personal and a social appeal
# (probabilities 0.25, 0.375, 0.375). Data are NumPy draws shared with Stata
# (see Chapter 2); the diagnosis uses 100 simulations.
#
# Original code for this chapter: [`declaration_12.1a.R`](original/book/scripts_declarations/declaration_12.1a.R) to
# [`declaration_12.1d.R`](original/book/scripts_declarations/declaration_12.1d.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_regress

warnings.simplefilter("ignore")

# %% [markdown]
# ## Declaration 12.1 — cluster-randomized three-arm experiment

# %%
sims12_1 = rs.simulate("d12_1", rs.draw_12_1, 100)
ex12_1 = sp.regress("Y ~ C(Z)", data=sims12_1[sims12_1.sim == 1], cluster="villages")
print(ex12_1.summary())


def cr1(term):
    return lambda d: from_regress(sp.regress("Y ~ C(Z)", data=d, cluster="villages"), term)


# %%
ex12_1_personal = diagnose(sims12_1, cr1("C(Z)[T.1]"), inq="inq_p")
ex12_1_social = diagnose(sims12_1, cr1("C(Z)[T.2]"), inq="inq_s")
ex12_1_social
