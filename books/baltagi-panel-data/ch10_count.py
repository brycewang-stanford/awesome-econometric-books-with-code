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
# # Chapter 10 — Special topics: count panel data
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter
# 10 (count panel data), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `xtpoisson y x, fe` | `sp.poisson("y ~ x + C(id)", data=d)` (or `sp.fepois("y ~ x \| id", data=d)`) |
# | `xtnbreg y x, fe` | `sp.xtnbreg("y ~ x", data=d, entity=id, time=t, model="fe")` |
# | `xtnbreg y x, re` | `sp.xtnbreg(..., model="re")` |
#
# Hall, Griliches and Hausman's patents and R&D data: 346 firms, five
# years; patents applied for on log R&D spending of the year and of the
# five years before, and year dummies.
#
# **Poisson fixed effects.** The conditional likelihood of `xtpoisson, fe`
# and the Poisson likelihood with a dummy per firm give the same estimates
# and the same standard errors; the firms with no patent in any year (22
# firms, 110 observations) carry no information and are left out of both.
# `sp.fepois(vcov="iid")` has the same estimates, but its standard errors
# carry fixest's small-sample factor (n − 1)/(n − K), K counting the 324
# firm effects; they are shown as well.
#
# **Not covered.** Table 10.3 (Poisson with gamma-distributed random
# effects, `xtpoisson, re`): StatsPAI has the Poisson with a normal random
# effect (`sp.mepoisson`), not the gamma one.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 2435–2648](original/negash-stata/baltagi_panel_data_stata.txt#L2435-L2648)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
import bal_data as bd
from bal_fit import keep, with_aux

PARITY_NOTES = {"ex10_1_fepois": "same estimates; sp.fepois(vcov='iid') multiplies the variance by fixest's "
                                 "(n - 1)/(n - K) with K = 334 (the 324 firm effects counted), so its standard "
                                 "errors are sqrt(1619/1286) = 1.122 times Stata's; it has no way to turn the "
                                 "factor off without pyfixest"}

pat = bd.patents()
x = ["LOGR", "LOGR1", "LOGR2", "LOGR3", "LOGR4", "LOGR5", "dyear2", "dyear3", "dyear4", "dyear5"]
fx = "PAT ~ " + " + ".join(x)

# %% [markdown]
# ## Table 10.1 — Poisson fixed effects
#
# ```stata
# xtset obsno year
# xtpoisson pat logr logr1 logr2 logr3 logr4 logr5 dyear2 dyear3 dyear4 dyear5, fe
# ```

# %%
informative = pat[pat.groupby("OBSNO")["PAT"].transform("sum") > 0]
lsdv = sp.poisson(fx + " + C(OBSNO)", data=informative)
ex10_1 = keep(lsdv, x)
ex10_1_fepois = keep(sp.fepois(fx + " | OBSNO", data=pat, vcov="iid"), x)
print(ex10_1)

# %% [markdown]
# ## Table 10.2 — Negative binomial fixed effects (Hausman, Hall and Griliches)
#
# ```stata
# xtnbreg pat `x', fe
# ```

# %%
ex10_2 = sp.xtnbreg(fx, data=pat, entity="OBSNO", time="YEAR", model="fe")
ex10_2_ll = ex10_2.model_info["ll"]
print(ex10_2.summary())

# %% [markdown]
# ## Table 10.4 — Negative binomial random effects
#
# The firm's dispersion 1/(1 + δ_i) is Beta(r, s); the stock of capital
# (`LOGK`) and the science-sector dummy enter as well.
#
# ```stata
# xtnbreg pat `x' logk scisect, re
# ```

# %%
ex10_4 = sp.xtnbreg(fx + " + LOGK + SCISECT", data=pat, entity="OBSNO", time="YEAR", model="re")
ex10_4_ll = ex10_4.model_info["ll"]
print(ex10_4.summary())
