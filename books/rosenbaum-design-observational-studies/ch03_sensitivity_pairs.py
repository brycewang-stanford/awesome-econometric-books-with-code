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
# # Chapter 3 — Two simple models for observational studies
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Chapter 3:
# the sensitivity analysis for matched pairs (Sections 3.5–3.9), on the
# welding study of Werfel et al. (39 pairs), with the lead example of
# Rosenbaum (2002, Tables 4.3–4.4) that the help page adds, using
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Book (R, DOS2) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `senWilcox(d, gamma=3)` | `sp.rosenbaum_bounds(d, 0, gamma_grid=[3])` | `rbounds d, gamma(3)` (SSC) |
# | `senWilcox(d, gamma, conf.int=TRUE, alternative="twosided")` | `sp.rosenbaum_bounds(..., alternative="two-sided", estimates=True)` | `rbounds` (t-hat±, CI±) |
# | `sensitivitymult::amplify(3, c(5, 5.8, 7))` | `sp.amplify(3, [5, 5.8, 7])` | closed form (ΓΛ − 1)/(Λ − Γ) |
# | `wilcox.test(d, exact=FALSE, correct=FALSE)` | `sp.signrank` | `signrank` |
# | `senWilcoxExact(d, gamma=2)` | `sp.rosenbaum_bounds(..., exact=True)` | Mata: the exact bound by convolution |
#
# **How the numbers compare with the book's.** `senWilcox` and `rbounds`
# use the same large-sample bound, and both rank zero differences with the
# others (none is zero here). The Hodges–Lehmann bounds differ in one
# place: for the lead data at Γ = 2 R prints a lower estimate of 10.49999,
# found by root finding on a continuous approximation, while `rbounds` and
# StatsPAI report 10.25, the middle of the stretch of shifts over which the
# statistic equals its target. The confidence limits agree.
#
# **Not covered.** Nothing else in the help pages has code.
#
# Original code for this chapter: [`senWilcox.Rd`](original/man/senWilcox.Rd),
# [`senWilcox.R`](original/R/senWilcox.R),
# [`senWilcoxExact.Rd`](original/man/senWilcoxExact.Rd),
# [`werfel.Rd`](original/man/werfel.Rd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, rbounds_table

werfel = read("werfel")
d = (werfel["serpc_p"] - werfel["cerpc_p"]).to_numpy()
lead = read("lead")

# %% [markdown]
# ## Section 3.5 — approximate one-sided p-value bound at Γ = 3
# Stata: `rbounds d, gamma(3)` (rbounds always adds the row Γ = 1); R
# `senWilcox(d, gamma=3)` gives 0.0180944

# %%
r, ex3_5_senwilcox = rbounds_table(d, [1, 3])
print(r.detail)
print(ex3_5_senwilcox)

# %% [markdown]
# ## Section 3.6 — amplification of Γ = 3
# Stata: closed form Δ = (ΓΛ − 1)/(Λ − Γ); R gives 7, 5.857143, 5

# %%
amp = sp.amplify(3, [5, 5.8, 7])
print(amp)
ex3_6_amplify = scalars(lam5=amp[0], lam58=amp[1], lam7=amp[2])

# %% [markdown]
# ## Rosenbaum (2002), Tables 4.3–4.4 — lead in children, Γ = 1 and 2
# Two-sided p-value bound, Hodges–Lehmann bounds and 95% interval.
# Stata: `rbounds dif, gamma(1 2)`; R: p 1.0124e-5 and 0.0035798, estimates
# [15, 15] and [10.5, 19.5], intervals [9.5, 20.5] and [4.5, 27.5]

# %%
r, ex3_43_lead = rbounds_table(lead["dif"].to_numpy(), [1, 2])
print(r.detail)
two = sp.rosenbaum_bounds(lead["dif"].to_numpy(), np.zeros(len(lead)), alternative="two-sided",
                          gamma_grid=[1, 2]).detail
print(two)
ex3_43_lead_p2 = scalars(g1=two["p_upper"].iloc[0], g2=two["p_upper"].iloc[1])

# %% [markdown]
# ## At Γ = 1 the bound is the usual signed-rank test
# Stata: `signrank d = 0` and `rbounds d, gamma(1)`; R: p 5.7501e-6, estimate
# 0.51291, interval [0.34000, 0.70246]. The interval agrees; the estimate is
# 0.5125 in `rbounds` and StatsPAI (the middle of the stretch of shifts at
# which the statistic equals its expectation) and 0.51291 in R (root finding
# on the continuous approximation).

# %%
sr = sp.signrank(pd.DataFrame({"d": d}), "d")
print(sr)
ex3_5_g1_signrank = sr.statistic
r, ex3_5_g1_hl = rbounds_table(d, [1])
print(ex3_5_g1_hl)

# %% [markdown]
# ## Section 3.9 — the exact bound (`senWilcoxExact`)
# Under the upper bound each pair is positive with probability Γ/(1 + Γ),
# independently, so the null distribution of the signed-rank statistic is a
# convolution, computed exactly (`exact=True`). Stata: the same convolution
# in Mata. R `senWilcoxExact(d, gamma=2)` gives 0.000637627 and
# 3.1237e-7 at Γ = 1.
#
# Inverting the exact test at Γ = 3 gives the one-sided 95% interval of
# Table 3.3, [0.0935, ∞) in R (`estimates=True` with `alpha=0.10`, since
# StatsPAI's limits are where the bound crosses α/2); shown, not compared.

# %%
ex = sp.rosenbaum_bounds(d, np.zeros(len(d)), gamma_grid=[1, 2, 3], exact=True)
print(ex.detail)
ex3_9_exact = scalars(g1=ex.detail["p_upper"].iloc[0], g2=ex.detail["p_upper"].iloc[1],
                      g3=ex.detail["p_upper"].iloc[2])
ci = sp.rosenbaum_bounds(d, np.zeros(len(d)), gamma_grid=[3], exact=True, estimates=True, alpha=0.10)
print("one-sided 95% interval at Gamma = 3: [", ci.detail["ci_lower"].iloc[0], ", inf)")
