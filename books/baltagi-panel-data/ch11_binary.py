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
# # Chapter 11 — Limited dependent variables and panel data
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 11,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch11.do`](stata/ch11.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtprobit y x, re` | `sp.panel_probit(d, y=, x=, id=, time=, method="re", n_quadrature=12)` |
# | `xtprobit y x, re intmethod(ghermite)` | the same with `intmethod="ghermite"` |
#
# **Data.** Table 11.3 uses Vella and Verbeek's union panel (545 young men,
# 1980–1987, Wooldridge's `wagepan`), set up as Wooldridge does for his
# dynamic random effects probit: last year's union status, the status in
# 1980 and the marital status of every year (1981–1987) enter, so that the
# individual effect may depend on the initial condition and on the
# regressors.
#
# **Quadrature.** Stata's `xtprobit, re` and `sp.panel_probit` (from
# StatsPAI 1.48.0) integrate the random effect by adaptive Gauss–Hermite
# quadrature (12 points). Plain Gauss–Hermite quadrature (`intmethod(ghermite)`,
# `intmethod="ghermite"`) is fitted too: with σ_u ≈ 1.1 twelve plain points
# are not enough, and the fit is 0.6 log-likelihood units off the adaptive
# one (−1287.475 against −1288.083), with the larger coefficients up to 2%
# apart. Both programs agree under either method.
#
# **Not covered.** Tables 11.1 and 11.2 (conditional logit and random
# effects probit of female labour force participation): Fernández-Val's
# PSID extract is on openICPSR behind a login and not among the book's files.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 2652–2847](original/negash-stata/baltagi_panel_data_stata.txt#L2652-L2847)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import re_binary

PARITY_NOTES = {}

union = bd.union()
x = ["married", "union_1", "union80"] + [f"marr{y}" for y in range(81, 88)] + [f"d8{k}" for k in range(1, 7)]

# %% [markdown]
# ## Table 11.3 — Union membership: dynamic random effects probit
#
# ```stata
# xtset nr year
# xtprobit union married union_1 union80 marr81-marr87 d81-d86, re
# xtprobit union married union_1 union80 marr81-marr87 d81-d86, re intmethod(ghermite) intpoints(12)
# ```

# %%
r = sp.panel_probit(union, y="union", x=x, id="nr", time="year", method="re", n_quadrature=12)
ex11_3, ex11_3_ll = re_binary(r), r.model_info["log_likelihood"]
print(r.summary())

# plain Gauss-Hermite quadrature
r = sp.panel_probit(union, y="union", x=x, id="nr", time="year", method="re", n_quadrature=12,
                    intmethod="ghermite")
ex11_3_gh, ex11_3_gh_ll = re_binary(r), r.model_info["log_likelihood"]
