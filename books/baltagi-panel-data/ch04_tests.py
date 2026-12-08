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
# # Chapter 4 — Test of hypotheses with panel data
#
# Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021), Chapter 4,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI), following
# Solomon Negash's Stata companion. Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# | Stata | StatsPAI |
# |---|---|
# | Chow test: `regress` pooled and with firm-specific slopes | two `sp.regress` fits, their residual sums of squares |
# | `xtreg, re` + `xttest0` (Breusch–Pagan LM) | `sp.panel(..., method="re").bp_lm_test()` |
# | `hausman fe re` | `sp.hausman(fe, re)` (or `fe.hausman_test()`) |
# | `hausman be re` | `sp.hausman(be, re)` |
#
# Honda's one-sided test is the signed square root of the Breusch–Pagan
# statistic; it is computed from it on both sides.
#
# **Not covered.** The other LM tests of Table 4.2 (King–Wu, standardized
# Honda and King–Wu, Gourieroux–Holly–Monfort, the two-way versions) and
# Sosa-Escudero and Bera's robust (ALM) tests that Negash runs with the
# user-written `xttest1`: StatsPAI has only the one-way Breusch–Pagan test.
# Negash's Chapter 4 code also runs `xtregar` and `xtgls`; they belong to
# Chapter 5 and are there.
#
# Original code for this chapter:
# [`baltagi_panel_data_stata.txt`, lines 889–1127](original/negash-stata/baltagi_panel_data_stata.txt#L889-L1127)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
import bal_data as bd

grunfeld = bd.grunfeld()
f = "invest ~ value + cap"

# %% [markdown]
# ## Table 4.1 — Chow test of poolability across firms
#
# The restricted model is pooled OLS; the unrestricted one lets every firm
# have its own intercept and slopes. F with (N − 1)K' = 27 and NT − NK' = 170
# degrees of freedom.
#
# ```stata
# regress invest value cap
# regress invest c.value#i.firm c.cap#i.firm i.firm
# ```

# %%
pooled = sp.regress(f, data=grunfeld)
by_firm = sp.regress("invest ~ C(firm) + C(firm):value + C(firm):cap", data=grunfeld)
rrss = float(np.sum(np.asarray(pooled.residuals()) ** 2))
urss = float(np.sum(np.asarray(by_firm.residuals()) ** 2))
ex4_1_chow = ((rrss - urss) / 27) / (urss / (200 - 30))
print(ex4_1_chow)

# %% [markdown]
# ## Breusch–Pagan LM test for random effects, and Honda's one-sided test
#
# ```stata
# xtreg invest value cap, re
# xttest0
# ```

# %%
re = sp.panel(grunfeld, f, entity="firm", time="year", method="re")
ex4_2_bp = re.bp_lm_test()["statistic"]
ex4_2_honda = np.sqrt(ex4_2_bp)
print(ex4_2_bp, ex4_2_honda)

# %% [markdown]
# ## Tables 4.4 and 4.5 — Hausman tests
#
# ```stata
# hausman fe re
# hausman be re
# ```

# %%
fe = sp.panel(grunfeld, f, entity="firm", time="year", method="fe")
be = sp.panel(grunfeld, f, entity="firm", time="year", method="be")
ex4_4_hausman = sp.hausman(fe, re)
ex4_5_hausman = sp.hausman(be, re)
print(ex4_4_hausman["table"])
print(ex4_5_hausman["table"])
