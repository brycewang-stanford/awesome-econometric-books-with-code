# %% [markdown]
# # Chapter 6 — Validating the Stata code: an ordinal regression
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 6. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Section 6.2 fits a proportional-odds (ordered logit) model to a 3 × 5
# table (three groups, an ordered outcome with five levels, none in the
# fifth) with the author's sampler, priors α₁ ~ N(0, 1), β ~ N(0, sd 0.5),
# and gamma(5, 0.2) priors on the gaps between the cut-points.
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | the posterior mode under flat priors | `sp.ologit("y ~ g2 + g3", data=d)` | `ologit y g2 g3` |
# | `mcmcrun logpost` (Section 6.2) | `sp.bayes_regress(..., model="ologit")` (printed) | — |
#
# **Why the posterior is not compared.** `sp.bayes_regress(model="ologit")`
# puts its prior on the first cut-point and on the *log* gaps between
# cut-points (`cut_prior_var`); the book puts gamma priors on the gaps
# themselves and Stata's `bayes: ologit` puts its prior on the cut-points.
# No prior is expressible on two of the three sides, so the Bayesian fit is
# printed and only the likelihood's maximum is compared. Section 6.3
# (validation by simulating from the prior, Cook–Gelman–Rubin style) is not
# covered: it is a test of the author's own sampler.
#
# Original code for this chapter: [`chapter6.do`](original/bas/do/chapter6.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import ordinal_table
from basfit import Fit, scalars

d = ordinal_table()
d["g2"] = (d["group"] == 2).astype(float)
d["g3"] = (d["group"] == 3).astype(float)
print(pd.crosstab(d["group"], d["y"]))

# %% [markdown]
# ## Section 6.2 — ordered logit, maximum likelihood
#
# The outcome's fifth level is empty, so there are three cut-points.
# Stata's `ologit` cut-points are compared as scalars (the slopes are
# `e(b)`'s first equation).

# %%
ol = sp.ologit("y ~ g2 + g3", data=d)
print(ol.summary())
b = pd.Series(ol.params, dtype=float)
se = pd.Series(ol.std_errors, dtype=float)
slopes = ["g2", "g3"]
sec6_2_ologit = Fit(b[slopes], se[slopes], int(ol.data_info["nobs"]) if hasattr(ol, "data_info") and "nobs" in ol.data_info else len(d))
cuts = [t for t in b.index if t not in slopes]
sec6_2_cuts = scalars(**{f"cut{k}": b[t] for k, t in enumerate(cuts, 1)},
                      **{f"se_cut{k}": se[t] for k, t in enumerate(cuts, 1)})
print(sec6_2_cuts)

# %% [markdown]
# ## Section 6.2 — the Bayesian fit (printed only)
#
# Normal priors with variance 1 on the slopes and on the log gaps; 20,000
# draws after 5,000 burn-in.

# %%
bo = sp.bayes_regress("y ~ g2 + g3", data=d, model="ologit", prior_var=1, cut_prior_var=1,
                      draws=20000, burnin=5000, seed=60213)
print(bo.summary())
