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
# # Chapter 4 — Hypothesis and equivalence tests
#
# Vincent Arel-Bundock, *Model to Meaning: How to Interpret Statistical
# Models in R and Python* (CRC Press, 2026;
# [online](https://marginaleffects.com/chapters/hypothesis.html)), Chapter 4,
# re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The
# do-file [`stata/ch04.do`](stata/ch04.do) computes the same numbers in
# Stata 18; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# | Book (R `marginaleffects`) | StatsPAI | Stata reference |
# |---|---|---|
# | `lm(outcome ~ agecat - 1)` | `sp.regress("outcome ~ C(agecat) - 1")` | `regress outcome ibn.agecat, noconstant` |
# | `hypotheses(mod, hypothesis = 0.5)` | `sp.hypotheses(mod, ["b1 = 0.5", ...])` | `lincom 1.agecat - 0.5` |
# | `hypotheses(mod, "b3 - b1 = 0")` | `sp.hypotheses(mod, "b3 - b1 = 0")` | `lincom 3.agecat - 1.agecat` |
# | `hypotheses(mod, "b3 / b1 = 1")` | `sp.hypotheses(mod, "b3 / b1 = 1")` | `nlcom _b[3.agecat] / _b[1.agecat] - 1` |
# | `hypotheses(mod, difference ~ reference)` | `sp.hypotheses(mod, ["b2 - b1 = 0", "b3 - b1 = 0"])` | `lincom` |
# | `hypotheses(mod, ratio ~ sequential)` | `sp.hypotheses(mod, ["b2 / b1", "b3 / b2"])` | `nlcom` |
# | `hypotheses(mod, multcomp = "holm")` | `sp.adjust_pvalues(p, "holm")` | `test ..., mtest(holm)` |
#
# **How the numbers compare with the book's.** The data are the book's
# (`thornton`); every estimate and standard error printed in the chapter is
# reproduced. The book's `b1`, `b2`, `b3` are the three coefficients in the
# order of the factor levels `<18`, `18 to 35`, `>35`.
#
# **Not covered.** The equivalence test of Section 4.2
# (`hypotheses(..., equivalence = c(-0.05, 0.05))`, two one-sided tests):
# `sp.hypotheses` has no `equivalence` argument. The Holm-adjusted p-values
# are computed but not compared: all three are 0 to machine precision on both
# sides.
#
# Original code for this chapter: [`hypothesis.R`](original/r/hypothesis.R)
# and [`hypothesis.py`](original/python/hypothesis.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from scipy.stats import norm
from m2m_data import read
from m2mfit import tab

# %% [markdown]
# ## 4.1 — Null hypothesis: the share who learn their HIV status, by age
#
# A linear model without intercept: each coefficient is the share of
# participants in one age category who travel to learn their HIV status.

# %%
dat = read("thornton")
mod = sp.regress("outcome ~ C(agecat) - 1", data=dat)
sec4_1_ols = mod
print(mod.params.round(6))
print(dat.groupby("agecat", observed=True)["outcome"].mean())

# %% [markdown]
# ### 4.1.1 — Choice of null hypothesis
#
# `hypotheses(mod, hypothesis = 0.5)` tests every coefficient against 0.5;
# the estimate is `b - 0.5`.

# %%
h = sp.hypotheses(mod, ["b1 = 0.5", "b2 = 0.5", "b3 = 0.5"])
sec4_1_1_null05 = tab(h)
print(h)

# the Wald test of b1 = 0.5 by hand, as the book does
b, se = mod.params.iloc[0], mod.std_errors.iloc[0]
z = (b - 0.5) / se
print("z =", z, " p =", 2 * norm.cdf(-abs(z)))

# %% [markdown]
# ### 4.1.2 — Linear and non-linear hypothesis tests

# %%
sec4_1_2_diff = tab(sp.hypotheses(mod, "b3 - b1 = 0"))
sec4_1_2_ratio = tab(sp.hypotheses(mod, "b3 / b1 = 1"))
sec4_1_2_nl = tab(sp.hypotheses(mod, ["b2^2 * exp(b1) = 0", "b1 - (b2 * b3) = 2"]))
print(sp.hypotheses(mod, ["b3 - b1 = 0", "b3 / b1 = 1", "b2^2 * exp(b1) = 0",
                          "b1 - (b2 * b3) = 2"]))

# %% [markdown]
# `difference ~ reference` compares every coefficient with the first;
# `ratio ~ sequential` divides each by the one before it. `sp.hypotheses`
# takes the hypotheses written out.

# %%
ref = sp.hypotheses(mod, ["b2 - b1 = 0", "b3 - b1 = 0"])
seq = sp.hypotheses(mod, ["b2 / b1", "b3 / b2"])
sec4_1_2_ref = tab(ref)
sec4_1_2_seqratio = tab(seq)
print(ref)
print(seq)

# %% [markdown]
# ### 4.1.3 — Multiple comparisons
#
# Holm's adjustment of the three tests that each coefficient is 0. The
# p-values are 0 to machine precision before and after the adjustment, so
# they are shown, not compared.

# %%
h0 = sp.hypotheses(mod, ["b1 = 0", "b2 = 0", "b3 = 0"])
h0["p_holm"] = sp.adjust_pvalues(h0["p_value"].to_numpy(), method="holm")
print(h0)

# %% [markdown]
# ## 4.2 — Equivalence
#
# The difference between the two older groups, `b3 - b2`. The book then
# asks whether it lies within ±0.05 (two one-sided tests); that part is not
# covered (no `equivalence` argument in `sp.hypotheses`).

# %%
sec4_2_diff = tab(sp.hypotheses(mod, "b3 - b2 = 0"))
print(sp.hypotheses(mod, "b3 - b2 = 0"))
