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
# # Chapter 5 — Opportunities, devices and instruments
#
# Rosenbaum, *Design of Observational Studies* (2nd ed., 2020), Chapter 5:
# coherence among several outcomes (Table 5.3, Angrist and Lavy's
# Maimonides' rule pairs) and the painters of Pinto et al. (Table 5.5),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | Book (R, DOS2) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `cohere(cbind(avgmath, avgverb), 1-z, pair, w=c(1,0), gamma)` | `sp.rosenbaum_bounds` on the math differences | `rbounds` |
# | `senWilcox(d, gamma)` (Table 5.5) | `sp.rosenbaum_bounds(d, 0, gamma_grid=...)` | `rbounds d, gamma(...)` |
# | `cohere(..., w=c(1,1))`, `cohere(..., Scheffe=TRUE)`, `planScheffe(2)` | — (gap) | — |
#
# **How the numbers compare with the book's.** With the weights (1, 0) the
# coherent signed-rank statistic is the signed-rank statistic of the first
# outcome alone, so `cohere` and `senWilcox` give the same bound; R prints
# 0.0012084 at Γ = 1 and 0.13757 at Γ = 1.65 for math, and 0.34412 at Γ = 2
# for the upper teeth of the periodontal pairs (96 of the 441 differences
# are zero; `senWilcox`, `rbounds` and StatsPAI rank them and give them no
# weight). `cohere` treats `1 - z` as the treated group: the pairs are
# oriented as the school with the larger cohort (`z = 0`, classes split in
# two by Maimonides' rule) minus the other.
#
# **Not covered.** The coherent test with other weights (Table 5.3 rows
# (1, 1) and (0, 1)), its Scheffé correction for
# weights chosen after looking (`cohere(..., Scheffe=TRUE)`) and the
# critical values of `planScheffe`: StatsPAI has no coherent multi-outcome
# signed-rank test and Stata has none either. `planScheffe(2)` is shown
# below in SciPy only, for the record (R: 1.894915 and 7.077349).
# The boxplots of Figure 1.1 / 5.x are not reproduced.
#
# Original code for this chapter: [`cohere.Rd`](original/man/cohere.Rd),
# [`planScheffe.Rd`](original/man/planScheffe.Rd),
# [`pinto.Rd`](original/man/pinto.Rd),
# [`cohere.R`](original/R/cohere.R), [`planScheffe.R`](original/R/planScheffe.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy import integrate, optimize, stats
from dos_data import read
from dosfit import scalars, pair_diff, rbounds_table

# %% [markdown]
# ## Table 5.3 — Maimonides' rule, math scores, weights (1, 0)
# Stata: `rbounds dmath, gamma(1 1.65)`

# %%
al = read("angristlavy").sort_values(["pair", "z"], kind="stable")
dmath = pair_diff(al.assign(t=1 - al["z"]), "avgmath", "t")
r, ex5_3_math = rbounds_table(dmath, [1, 1.65])
print(r.detail)

# %% [markdown]
# ## Periodontal pairs, upper teeth, weights (1, 0), Γ = 2
# Stata: `rbounds dup, gamma(1 2)`

# %%
teeth = read("teeth")
dup = pair_diff(teeth, "either4up", "smoker")
r, ex5_3_teeth_up = rbounds_table(dup, [1, 2])
print(r.detail)

# %% [markdown]
# ## Table 5.5 — painters and controls, 22 pairs, and the 12 long exposures
# Stata: `rbounds d, gamma(1 2 3.3)`; R: 0.0031561, 0.064172, 0.22113 and,
# for the long exposures at Γ = 3.3, 0.048008

# %%
pinto = read("pinto")
painter = (pinto["group"].astype(str) == "painter").astype(int)
d = pair_diff(pinto.assign(t=painter), "mn", "t")
r, ex5_5_pinto = rbounds_table(d, [1, 2, 3.3])
print(r.detail)
long_ex = pinto.loc[painter == 1, "longEx"].to_numpy(dtype=bool)
r, ex5_5_pinto_long = rbounds_table(d[long_ex], [1, 3.3])
print(r.detail)

# %% [markdown]
# **The interval at Γ = 3.3 has no finite end.** With 12 pairs, even 12
# positive differences give a one-sided bound of 0.046 at Γ = 3.3, above
# 0.025, so no shift is rejected and the two-sided 95% interval is the whole
# line; `rbounds` marks this with −99 and 99. `sp.rosenbaum_bounds` instead
# returns the finite limits −5.84 and 10.68 without a warning (a StatsPAI
# problem, see the report). These two numbers are left out of the
# comparison.

# %%
ci33 = sp.rosenbaum_bounds(d[long_ex], np.zeros(long_ex.sum()), alternative="two-sided",
                           gamma_grid=[3.3], estimates=True).detail
print(ci33[["Gamma", "ci_lower", "ci_upper"]])
ex5_5_pinto_long = scalars(**{k: v for k, v in ex5_5_pinto_long.params.items()
                              if k not in ("cip_2", "cim_2")})

# %% [markdown]
# ## `planScheffe(2)` in SciPy (not compared)
# The critical values a (planned contrast, normal) and c (Scheffé, χ² with
# K = 2 degrees of freedom) that share the level so that the pair has joint
# level 0.05. StatsPAI has no counterpart.

# %%
K, alpha = 2, 0.05
def jcum(av, cv):
    return integrate.quad(lambda x: stats.norm.pdf(x) * stats.chi2.cdf(cv - x * x, K - 1), -np.inf, av)[0]
cv = optimize.brentq(lambda c: jcum(stats.norm.ppf(stats.chi2.cdf(c, K)), c) - (1 - alpha),
                     stats.chi2.ppf(1 - alpha, K), stats.chi2.ppf(1 - alpha / 2, K))
av = stats.norm.ppf(stats.chi2.cdf(cv, K))
print(f"a = {av:.6f}, c = {cv:.6f}")
