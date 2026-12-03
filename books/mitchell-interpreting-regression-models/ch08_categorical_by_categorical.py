# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 8 — Categorical by categorical interactions
#
# Mitchell (2021), Chapter 8, with StatsPAI: optimism (`opt`) by treatment
# (`treat`) and depression status (`depstat`) in the book's simulated
# 2 x 2, 2 x 3 and 3 x 3 designs. Stata reference run:
# [`stata/ch08.do`](stata/ch08.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.treat##i.depstat` | `C(treat) * C(depstat)` |
# | `margins treat#depstat` | `sp.margins_at(fit, data=df, at={"treat": [...], "depstat": [...]})` |
# | `contrast r.treat@depstat` | `sp.contrast(fit, data=df, variable="treat", subset=df.depstat == k)` for each `k` |
# | `contrast r.treat#r.depstat` | `sp.lincom` of the interaction coefficients |
# | `contrast depstat@treat` (F test) | `sp.test(fit, [...])` |
# | `anova opt treat##depstat` | no StatsPAI `anova`: the model in effect (sum) coding, `C(treat, Sum) * C(depstat, Sum)`, and `sp.test` of each term |

# %%
import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import Fit, lc, lcs, mg, order, test_dict


def opt(name):
    d = ivrm_data.load(f"opt-{name}.dta")
    return d.astype({c: int for c in d.columns if c != "opt"})


def simple(fit, d, var, by):
    """``contrast r.var@by``: reference contrasts of ``var`` within each level of ``by``."""
    rows = [sp.contrast(fit, data=d, variable=var, subset=d[by] == k) for k in sorted(d[by].unique())]
    return mg(pd.concat(rows, ignore_index=True))


def inter(levels_a, levels_b, a="treat", b="depstat"):
    """Names of the treatment-coded interaction terms in Stata's order."""
    return [f"C({a})[T.{i}]:C({b})[T.{j}]" for i in levels_a[1:] for j in levels_b[1:]]


# %% [markdown]
# ## 8.2 A 2 x 2 design
#
# The four cell means, the effect of treatment at each depression status
# (simple effects) and the interaction: the difference between the two
# simple effects.

# %%
d = opt("2by2")
fit = sp.regress("opt ~ C(treat) * C(depstat)", data=d)
sec8_2_ols = order(fit, ["C(treat)[T.2]", "C(depstat)[T.2]", "C(treat)[T.2]:C(depstat)[T.2]"])
sec8_2_cells = mg(sp.margins_at(fit, data=d, at={"treat": [1, 2], "depstat": [1, 2]}))
sec8_2_simple = simple(fit, d, "treat", "depstat")
sec8_2_inter = lc(sp.lincom(fit, "C(treat)[T.2]:C(depstat)[T.2]"))

# %% [markdown]
# ## 8.3 A 2 x 3 design

# %%
d = opt("2by3-ex1")
fit = sp.regress("opt ~ C(treat) * C(depstat)", data=d)
sec8_3_ols = order(fit, ["C(treat)[T.2]", "C(depstat)[T.2]", "C(depstat)[T.3]"] + inter([1, 2], [1, 2, 3]))
sec8_3_cells = mg(sp.margins_at(fit, data=d, at={"treat": [1, 2], "depstat": [1, 2, 3]}))
sec8_3_simple = simple(fit, d, "treat", "depstat")
sec8_3_inter = lcs(fit, inter([1, 2], [1, 2, 3]))
sec8_3_inter_test = test_dict(sp.test(fit, [f"{t} = 0" for t in inter([1, 2], [1, 2, 3])]))

# %% [markdown]
# The simple effect of depression status within the treatment group is a
# 2-degree-of-freedom test, as is the partial interaction comparing mild
# with severe depression.

# %%
sec8_3_dep_at_t2 = test_dict(sp.test(fit, [
    "C(depstat)[T.2] + C(treat)[T.2]:C(depstat)[T.2] = 0",
    "C(depstat)[T.3] + C(treat)[T.2]:C(depstat)[T.3] = 0"]))
sec8_3_partial = lc(sp.lincom(fit, "C(treat)[T.2]:C(depstat)[T.3] - C(treat)[T.2]:C(depstat)[T.2]"))

# %% [markdown]
# The second 2 x 3 example has three treatments and two levels of
# depression.

# %%
d = opt("2by3-ex2")
fit = sp.regress("opt ~ C(treat) * C(depstat)", data=d)
sec8_3_ex2_ols = order(fit, ["C(treat)[T.2]", "C(treat)[T.3]", "C(depstat)[T.2]"] + inter([1, 2, 3], [1, 2]))
sec8_3_ex2_simple = simple(fit, d, "treat", "depstat")
sec8_3_ex2_inter = lcs(fit, inter([1, 2, 3], [1, 2]))

# %% [markdown]
# ## 8.4 A 3 x 3 design

# %%
d = opt("3by3")
fit = sp.regress("opt ~ C(treat) * C(depstat)", data=d)
sec8_4_ols = order(fit, ["C(treat)[T.2]", "C(treat)[T.3]", "C(depstat)[T.2]", "C(depstat)[T.3]"]
                   + inter([1, 2, 3], [1, 2, 3]))
sec8_4_cells = mg(sp.margins_at(fit, data=d, at={"treat": [1, 2, 3], "depstat": [1, 2, 3]}))
sec8_4_simple = simple(fit, d, "treat", "depstat")
sec8_4_inter = lcs(fit, inter([1, 2, 3], [1, 2, 3]))
sec8_4_inter_test = test_dict(sp.test(fit, [f"{t} = 0" for t in inter([1, 2, 3], [1, 2, 3])]))

# %% [markdown]
# The ANOVA table's main-effect tests use effect coding: with sum-to-zero
# coding, the main effect of treatment is the test of its two coefficients.

# %%
fs = sp.regress("opt ~ C(treat, Sum) * C(depstat, Sum)", data=d)
sec8_4_anova_treat = test_dict(sp.test(fs, ["C(treat, Sum)[S.1] = 0", "C(treat, Sum)[S.2] = 0"]))
sec8_4_anova_dep = test_dict(sp.test(fs, ["C(depstat, Sum)[S.1] = 0", "C(depstat, Sum)[S.2] = 0"]))
