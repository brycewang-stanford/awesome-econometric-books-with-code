# %% [markdown]
# # Chapter 17 — Experimental designs for descriptive inference
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 17. Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# | Book (R) | StatsPAI | Stata |
# |---|---|---|
# | `lm_robust(Y ~ Z)`, `lm_robust(Y ~ Z * D)` (HC2) | `sp.regress(..., vce="hc2")` | `regress ..., vce(hc2)` |
# | `difference_in_means(Y_list ~ Z)` | `sp.difference_in_means` | `dimwelch` (book-local) |
# | `cjoint::amce(choice ~ gender + party + region, respondent.id = "subject")` | `sp.regress("choice ~ C(gender) + C(party) + C(region)", cluster="subject")` | `regress choice i.gender i.party i.region, vce(cluster subject)` |
#
# Data are NumPy draws shared with Stata (see Chapter 2).
#
# **Notes.**
# * 17.1: the book's code counts "Never-Responder" and "Always-Responder"
#   types but draws the values "Never-responder" and "Always-responder"
#   (lower-case r), so in the printed code every subject responds to both
#   names. This port implements the intended design (30% always respond, 5%
#   respond only to the white name, 65% never respond).
# * 17.4: N and the share hiding are redesign parameters the declaration
#   leaves undefined; this port uses N = 1,000 and 10% hiding.
# * 17.5: with fully randomized attributes the AMCE is the OLS coefficient
#   of each level, with standard errors clustered by respondent (cjoint's
#   estimator); StatsPAI has no conjoint function, so `sp.regress` is used
#   directly (100 simulations).
# * 17.6: the first version of the trust game (no deception).
#
# Original code for this chapter: [`declaration_17.1.R`](original/book/scripts_declarations/declaration_17.1.R) to
# [`declaration_17.6_b.R`](original/book/scripts_declarations/declaration_17.6_b.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_causal, from_regress, one

warnings.simplefilter("ignore")
S = 500


def hc2(formula, term):
    return lambda d: from_regress(sp.regress(formula, data=d, vce="hc2"), term)


# %% [markdown]
# ## Declaration 17.1 — audit experiment: response to a white and a Latino name

# %%
sims17_1 = rs.simulate("d17_1", rs.draw_17_1, S)
ex17_1 = sp.regress("Y ~ Z", data=sims17_1[sims17_1.sim == 1], vce="hc2")
ex17_1_diag = diagnose(sims17_1, hc2("Y ~ Z", "Z"))
ex17_1_diag

# %% [markdown]
# ## Declaration 17.2 — does an intervention reduce discrimination? (`Z × D`, N = 5,000)

# %%
sims17_2 = rs.simulate("d17_2", rs.draw_17_2, 100)
ex17_2 = sp.regress("Y ~ Z * D", data=sims17_2[sims17_2.sim == 1], vce="hc2")
ex17_2_diag = diagnose(sims17_2, hc2("Y ~ Z * D", "Z:D"))
ex17_2_diag

# %% [markdown]
# ## Declaration 17.3 — list experiment, difference in means

# %%
sims17_3 = rs.simulate("d17_3", rs.draw_17_3, S)
ex17_3 = sp.difference_in_means(sims17_3[sims17_3.sim == 1], "Y_list", "Z")
ex17_3_diag = diagnose(sims17_3, lambda d: from_causal(sp.difference_in_means(d, "Y_list", "Z")))
ex17_3_diag

# %% [markdown]
# ## Declaration 17.4 — list experiment against direct question (N = 1,000, 10% hide)

# %%
sims17_4 = rs.simulate("d17_4", rs.draw_17_4, S, N=1000, proportion_hiding=0.1)
ex17_4_list = diagnose(sims17_4, hc2("Y_list ~ Z", "Z"))
ex17_4_direct = diagnose(sims17_4, hc2("Y_direct ~ 1", "Intercept"))
ex17_4_direct

# %% [markdown]
# ## Declaration 17.5 — conjoint experiment: average marginal component effects

# %%
sims17_5 = rs.simulate("d17_5", rs.draw_17_5, 100)
F = "choice ~ C(gender) + C(party) + C(region)"
fit = sp.regress(F, data=sims17_5[sims17_5.sim == 1], cluster="subject")
print(fit.summary())

# %%
ex17_5 = fit
for term, inq in [("C(gender)[T.1]", "inq_genderWoman"), ("C(party)[T.1]", "inq_partyRight"),
                  ("C(region)[T.1]", "inq_regionSouth"), ("C(region)[T.2]", "inq_regionEast"),
                  ("C(region)[T.3]", "inq_regionWest")]:
    globals()[f"ex17_5_{inq[4:].lower()}"] = diagnose(
        sims17_5, lambda d, t=term: from_regress(sp.regress(F, data=d, cluster="subject"), t), inq=inq)
ex17_5_regionwest

# %% [markdown]
# ## Declaration 17.6 — trust game: how much is invested and returned

# %%
sims17_6 = rs.simulate("d17_6", rs.draw_17_6, S)
ex17_6_trusting = diagnose(sims17_6, hc2("invested ~ 1", "Intercept"), inq="inq_t")
ex17_6_trustworthy = diagnose(sims17_6, hc2("returned ~ 1", "Intercept"), inq="inq_w")
ex17_6_trustworthy
