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
# # Chapter 17 and Section 19.2 — DNA adducts in aluminium workers; lead in children
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020): the
# sensitivity analysis for the 25 pairs of Schoket et al. (Chapter 17), the
# U-statistics of Section 19.2, and the lead example of Rosenbaum (2011,
# Table 2) that the help pages add, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch17.do`](stata/ch17.do).
#
# | Book (R, DOS2) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `senWilcox(d, gamma)` | `sp.rosenbaum_bounds(d, 0, gamma_grid=...)` | `rbounds` (SSC) |
# | `senU(d, gamma, m=1, m1=1, m2=1)` (sign test) | `sp.weighted_rank(..., phi=(1, 1, 1))` | closed form in Mata ([`psenu.ado`](stata/psenu.ado)) |
# | exact sign-test bound | `sp.rosenbaum_bounds(..., method="sign")` | `binomialtail(n, k, Γ/(1+Γ))` |
# | `senU(d, gamma, m, m1, m2)` | `sp.weighted_rank(y, gamma, phi=(m, m1, m2))` | closed form in Mata |
#
# **How the numbers compare with the book's.** `senU` has two versions of
# its scores. With `exact=TRUE`, R's default for 50 pairs or fewer and so
# the one behind the book's numbers here, a pair whose |d| has rank i gets
# the exact U-statistic score Σₗ C(i−1, l−1) C(n−i, m−l) / C(n, m). With
# `exact=FALSE` it gets the large-sample score
# Σₗ l·C(m, l)·p^(l−1)·(1−p)^(m−l) evaluated at p = i/n. `sp.weighted_rank`
# reproduces `senU(..., exact=FALSE)` to 1e-15 (the book's numbers for the
# large studies of the next script), and since StatsPAI 1.48.0 the exact
# scores with `exact=True`, the book's printed numbers for these two small
# studies. Both versions are compared below with the same formulas in Mata
# ([`psenu.ado`](stata/psenu.ado), with the option `exact`):
#
# | Data, (m, m1, m2) | Γ | book (`exact=TRUE`) | `exact=FALSE` |
# |---|---:|---:|---:|
# | schoket, (2, 2, 2) | 1 / 1.8 | 0.0075766 / 0.10446 | 0.0092748 / 0.12441 |
# | schoket, (5, 5, 5) | 1 / 1.8 | 0.0077561 / 0.047648 | 0.0062412 / 0.044312 |
# | schoket, (5, 4, 5) | 1.8 | 0.035520 | 0.041037 |
# | lead, (8, 5, 8) | 5.8 | 0.049182 | 0.055267 |
# | lead, (5, 4, 5) | 5 | 0.040964 | 0.042637 |
# | lead, (2, 2, 2) | 5 | 0.069369 | 0.073991 |
#
# With (m, m1, m2) = (1, 1, 1) the U-statistic is the sign test and both
# versions agree (0.158655 at Γ = 1).
#
# **Not covered.** The quantile–quantile plot and boxplot.
#
# Original code for this chapter: [`schoket.Rd`](original/man/schoket.Rd),
# [`senU.Rd`](original/man/senU.Rd), [`senU.R`](original/R/senU.R),
# [`lead.Rd`](original/man/lead.Rd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dos_data import read
from dosfit import scalars, rbounds_table

schoket = read("schoket")
d = (schoket["adductsw"] - schoket["adductsc"]).to_numpy()
lead = read("lead")["dif"].to_numpy(dtype=float)


def senu(dif, phi, gammas, exact=False):
    """sp.weighted_rank on pairs (treated, control) = (d, 0): senU(exact=FALSE), or exact=TRUE."""
    y = np.column_stack([dif, np.zeros(len(dif))])
    res = sp.weighted_rank(y, gamma=list(gammas), phi=phi, exact=exact)
    print(res.detail)
    return scalars(**{f"g{k + 1}": p for k, p in enumerate(res.detail["pvalue"])})


# %% [markdown]
# ## Chapter 17 — Wilcoxon's signed-rank bound at Γ = 1 and 1.5
# Stata: `rbounds d, gamma(1 1.5)`; R: 0.0092748 and 0.065462

# %%
r, ex17_1_senwilcox = rbounds_table(d, [1, 1.5])
print(r.detail)

# %% [markdown]
# ## The sign test, (m, m1, m2) = (1, 1, 1)
# R: `senU(d, gamma=1, m=1, m1=1, m2=1)` = `prop.test(sum(d > 0), 25, correct=FALSE)` = 0.158655.
# Stata: the same normal approximation in Mata; and the exact binomial bound
# `binomialtail(25, 15, Γ/(1+Γ))`

# %%
ex19_2_sign = senu(d, (1, 1, 1), [1, 1.5])
sg = sp.rosenbaum_bounds(d, np.zeros(len(d)), method="sign", gamma_grid=[1, 1.5]).detail
print(sg)
ex19_2_sign_exact = scalars(g1=sg["p_upper"].iloc[0], g2=sg["p_upper"].iloc[1])

# %% [markdown]
# ## Section 19.2 — U-statistics (2, 2, 2), (5, 5, 5) and (5, 4, 5)
# Stata: closed form in Mata (`psenu`)

# %%
ex19_2_u222 = senu(d, (2, 2, 2), [1, 1.5, 1.8, 2])
ex19_2_u555 = senu(d, (5, 5, 5), [1, 1.5, 1.8, 2])
ex19_2_u545 = senu(d, (5, 4, 5), [1, 1.8])

# %% [markdown]
# ## Rosenbaum (2011), Table 2 — lead in children
# Stata: `rbounds dif, gamma(1 5)` (R `senWilcox(dif, gamma=5)` = 0.073991) and
# the U-statistics (8, 5, 8) at Γ = 5.8 and (5, 4, 5), (2, 2, 2) at Γ = 5

# %%
r, ex19_2_lead_senwilcox = rbounds_table(lead, [1, 5])
print(r.detail)
ex19_2_lead_u858 = senu(lead, (8, 5, 8), [5.8])
ex19_2_lead_u545 = senu(lead, (5, 4, 5), [5])
ex19_2_lead_u222 = senu(lead, (2, 2, 2), [5])

# %% [markdown]
# ## The book's numbers: exact U-statistic scores
# `senU(..., exact=TRUE)`, R's default for 50 pairs or fewer (the table
# above). Stata: `psenu ..., exact` in Mata.

# %%
ex19_2_u222_exact = senu(d, (2, 2, 2), [1, 1.8], exact=True)
ex19_2_u555_exact = senu(d, (5, 5, 5), [1, 1.8], exact=True)
ex19_2_u545_exact = senu(d, (5, 4, 5), [1.8], exact=True)
ex19_2_lead_u858_exact = senu(lead, (8, 5, 8), [5.8], exact=True)
ex19_2_lead_u545_exact = senu(lead, (5, 4, 5), [5], exact=True)
ex19_2_lead_u222_exact = senu(lead, (2, 2, 2), [5], exact=True)
