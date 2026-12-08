# %% [markdown]
# # Chapter 7 — Defining the inquiry
#
# Blair, Coppock and Humphreys, *Research Design in the Social Sciences*
# (2023), Chapter 7. Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# Declaration 7.1 has inquiries but no estimator: the superpopulation mean
# (1), the population mean of 20 units and the mean of a sample of 10. They
# are plain means, computed with pandas; Stata computes them from the same
# draw with `summarize`.
#
# Original code for this chapter: [`declaration_7.1.R`](original/book/scripts_declarations/declaration_7.1.R)
# ([sources and licence](original/README.md)).

# %%
import rdss_sim as rs
from rdfit import scalars

# %% [markdown]
# ## Declaration 7.1 — three inquiries

# %%
sims7_1 = rs.simulate("d7_1", rs.draw_7_1, 1)
ex7_1 = scalars(superpopulation_mean=1.0, population_mean=sims7_1.Y.mean(),
                sample_mean=sims7_1.loc[sims7_1.S == 1, "Y"].mean())
ex7_1
