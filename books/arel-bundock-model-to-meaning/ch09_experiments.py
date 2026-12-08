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
# # Chapter 9 — Experiments
#
# Vincent Arel-Bundock, *Model to Meaning* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/experiments.html)), Chapter 9,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch09.do`](stata/ch09.do) computes the same numbers in Stata
# 18; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(outcome ~ incentive)`, `avg_comparisons(mod, variables = "incentive", vcov = "HC2")` | `sp.regress(..., robust="hc2")`, `sp.avg_comparisons(mod, "incentive")` | `regress ..., vce(hc2)`, `margins, dydx(incentive)` |
# | `lm(outcome ~ incentive * (age + distance + hiv2004))` (Lin's estimator) | `sp.regress(..., robust="hc2")` | `regress outcome i.incentive##c.(age distance hiv2004), vce(hc2)` |
# | `lm(Y ~ Ta + Tb + Ta:Tb)` | `sp.regress("Y ~ Ta + Tb + Ta:Tb")` | `regress Y i.Ta##i.Tb` |
# | `avg_comparisons(mod, variables = "Ta", newdata = subset(Tb == 0))` | `sp.avg_comparisons(mod, "Ta", newdata=...)` | `margins if Tb == 0, dydx(Ta)` |
# | `avg_comparisons(mod, variables = c("Ta", "Tb"), cross = TRUE)` | `sp.avg_predictions(mod, variables={"Ta": [0, 1], "Tb": [0, 1]})`, then `sp.hypotheses(..., "b4 - b1 = 0")` | `margins, at(Ta = 0 Tb = 0) at(Ta = 1 Tb = 1)`, `lincom` |
# | `avg_comparisons(mod, variables = "Ta", by = "Tb", hypothesis = "b2 - b1 = 0")` | `sp.hypotheses(sp.avg_comparisons(mod, "Ta", by="Tb"), "b2 - b1 = 0")` | `margins, dydx(Ta) over(Tb) post`, `lincom` |
#
# **How the numbers compare with the book's.** The book's data and models;
# the estimates and standard errors are the book's. The interaction effect
# of the factorial design equals the coefficient of `Ta:Tb`.
#
# **Not covered.** `cross = TRUE` is not an option of `sp.avg_comparisons`:
# the cross-contrast is computed from the counterfactual average predictions.
# Pictures are not compared.
#
# Original code for this chapter: [`experiments.R`](original/r/experiments.R)
# and [`experiments.py`](original/python/experiments.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import statspai as sp
from m2m_data import read
from m2mfit import tab

# %% [markdown]
# ## 9.1 — Regression adjustment
#
# The difference in means and Lin's interacted regression, both with HC2
# standard errors.

# %%
dat = read("thornton")
mod = sp.regress("outcome ~ incentive", data=dat, robust="hc2")
sec9_1_dim = mod
sec9_1_dim_ame = tab(sp.avg_comparisons(mod, "incentive"))
print(mod.params, sp.avg_comparisons(mod, "incentive"))

mod = sp.regress("outcome ~ incentive * (age + distance + hiv2004)", data=dat, robust="hc2")
sec9_1_lin = mod
sec9_1_lin_ame = tab(sp.avg_comparisons(mod, "incentive"))
print(mod.params, sp.avg_comparisons(mod, "incentive"))

# %% [markdown]
# ## 9.2 — Factorial experiments
#
# Two binary treatments, `Ta` and `Tb`, and their interaction.

# %%
fac = read("factorial_01")
mod = sp.regress("Y ~ Ta + Tb + Ta:Tb", data=fac)
sec9_2_lm = mod
print(mod.params)

pd_ = sp.avg_predictions(mod, by=["Ta", "Tb"])
sec9_2_cells = tab(pd_)
print(pd_)
fig, ax = plt.subplots(figsize=(4, 3))
for tb, d in pd_.groupby("Tb"):
    ax.plot(d["Ta"], d["estimate"], "o-", label=f"Tb = {tb}")
ax.set(xticks=[0, 1], xlabel="Ta", ylabel="Y")
ax.legend()
plt.show()

sec9_2_ta_tb0 = tab(sp.avg_comparisons(mod, "Ta", newdata=fac[fac["Tb"] == 0]))
print(sp.avg_comparisons(mod, "Ta", newdata=fac[fac["Tb"] == 0]))

cells = sp.avg_predictions(mod, variables={"Ta": [0, 1], "Tb": [0, 1]})
sec9_2_cross = tab(sp.hypotheses(cells, "b4 - b1 = 0"))
print(sp.hypotheses(cells, "b4 - b1 = 0"))

cmp = sp.avg_comparisons(mod, "Ta", by="Tb")
sec9_2_by_tb = tab(cmp)
sec9_2_interaction = tab(sp.hypotheses(cmp, "b2 - b1 = 0"))
print(cmp)
print(sp.hypotheses(cmp, "b2 - b1 = 0"))
