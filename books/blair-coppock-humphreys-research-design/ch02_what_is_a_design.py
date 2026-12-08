# %% [markdown]
# # Chapter 2 — What is a research design?
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences:
# Declaration, Diagnosis, and Redesign* (Princeton, 2023), Chapter 2.
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Book (R, DeclareDesign) | StatsPAI | Stata |
# |---|---|---|
# | `difference_in_means(Y ~ Z)` | `sp.difference_in_means(d, "Y", "Z")` | `regress Y Z, vce(hc2)` |
# | `difference_in_means(Y ~ Z, blocks = history)` | `sp.difference_in_means(d, "Y", "Z", blocks="history")` | `dimblock Y Z, block(history)` (book-local) |
# | `diagnose_design()` (bias, RMSE, power, coverage) | `diagnose()` over the simulated data sets (`rdfit.py`) | `pdiag` (book-local) over the same data sets |
#
# **How these numbers relate to the book's.** DeclareDesign draws its data
# with R's random numbers. Here every simulation is drawn once with NumPy
# (`rdss_sim.py`, fixed seeds) and written to CSV; StatsPAI and Stata analyse
# the same 500 data sets. The diagnosands therefore agree between StatsPAI and
# Stata exactly, and differ from the book's printed diagnosis by Monte Carlo
# error.
#
# **Not covered:** the figures.
#
# Original code for this chapter: [`declaration_2.1.R`](original/book/scripts_declarations/declaration_2.1.R),
# [`declaration_2.2.R`](original/book/scripts_declarations/declaration_2.2.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import statspai as sp

import rdss_sim as rs
from rdfit import diagnose, from_causal

warnings.simplefilter("ignore")
S = 500

# %% [markdown]
# ## Declaration 2.1 — complete random assignment, difference in means
#
# A population of 1,000 with a binary `history`; a sample of 150; half
# assigned to treatment; the inquiry is the population average treatment
# effect (the effect size is drawn from U(0, 0.5) in each simulation).

# %%
sims2_1 = rs.simulate("d2_1", rs.draw_2_1, S)
ex2_1 = sp.difference_in_means(sims2_1[sims2_1.sim == 1], "Y", "Z")
print(ex2_1.summary())

# %%
ex2_1_diag = diagnose(sims2_1, lambda d: from_causal(sp.difference_in_means(d, "Y", "Z")))
ex2_1_diag

# %% [markdown]
# ## Declaration 2.2 — block random assignment on `history`
#
# A sample of 100, assignment blocked on `history`, the blocked difference in
# means (block-size weights, Neyman variances, df = N − 2 × blocks).

# %%
sims2_2 = rs.simulate("d2_2", rs.draw_2_1, S, n=100, blocked=True)
ex2_2 = sp.difference_in_means(sims2_2[sims2_2.sim == 1], "Y", "Z", blocks="history")
print(ex2_2.summary())

# %%
ex2_2_diag = diagnose(sims2_2, lambda d: from_causal(sp.difference_in_means(d, "Y", "Z", blocks="history")))
ex2_2_diag
