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
# # Chapter 9 — Categorical by categorical by categorical interactions
#
# Mitchell (2021), Chapter 9, with StatsPAI: optimism by treatment,
# depression status and season in the book's 2 x 2 x 2, 3 x 2 x 2 and
# 3 x 3 x 4 designs. Stata reference run: [`stata/ch09.do`](stata/ch09.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `i.treat##i.depstat##i.season` | `C(treat) * C(depstat) * C(season)` |
# | `contrast treat#depstat@season` | `sp.lincom` of the coefficients (the simple interaction in each season) |
# | `contrast r.treat@depstat#season` | `sp.contrast(fit, data=df, variable="treat", subset=...)` |
# | `anova opt treat##depstat##season` | the model in sum coding and `sp.test` of each term |

# %%
import itertools

import pandas as pd
import statspai as sp

import ivrm_data
from ivrmfit import lc, lcs, mg, order, test_dict

T, D, S = "C(treat)", "C(depstat)", "C(season)"


def opt(name):
    d = ivrm_data.load(f"opt-{name}.dta")
    return d.astype({c: int for c in d.columns if c != "opt"})


def stata_terms(levels):
    """Coefficient names in Stata's order for i.treat##i.depstat##i.season."""
    lv = {"treat": levels[0], "depstat": levels[1], "season": levels[2]}
    subsets = [()]
    for v in ["treat", "depstat", "season"]:  # Stata: a, b, a#b, c, a#c, b#c, a#b#c
        subsets += [s + (v,) for s in subsets]
    out = []
    for combo in subsets[1:]:
        for ls in itertools.product(*[lv[v][1:] for v in combo]):
            out.append(":".join(f"C({v})[T.{l}]" for v, l in zip(combo, ls)))
    return out


# %% [markdown]
# ## 9.2 A 2 x 2 x 2 design
#
# The eight cell means, the treatment-by-depression interaction in each
# season and the three-way interaction (their difference), and the
# simple effect of treatment in each depression-by-season cell.

# %%
d = opt("2by2by2")
fit = sp.regress("opt ~ C(treat) * C(depstat) * C(season)", data=d)
sec9_2_ols = order(fit, stata_terms([[1, 2]] * 3))
sec9_2_cells = mg(sp.margins_at(fit, data=d, at={"treat": [1, 2], "depstat": [1, 2], "season": [1, 2]}))
TD = f"{T}[T.2]:{D}[T.2]"
TDS = f"{T}[T.2]:{D}[T.2]:{S}[T.2]"
sec9_2_td_by_season = lcs(fit, [TD, f"{TD} + {TDS}"])
sec9_2_three_way = lc(sp.lincom(fit, TDS))
rows = [sp.contrast(fit, data=d, variable="treat", subset=(d.depstat == j) & (d.season == s))
        for j in (1, 2) for s in (1, 2)]
sec9_2_simple = mg(pd.concat(rows, ignore_index=True))

# %% [markdown]
# ## 9.3 A 3 x 2 x 2 design

# %%
d = opt("3by2by2")
fit = sp.regress("opt ~ C(treat) * C(depstat) * C(season)", data=d)
sec9_3_ols = order(fit, stata_terms([[1, 2, 3], [1, 2], [1, 2]]))
three = [f"{T}[T.{t}]:{D}[T.2]:{S}[T.2]" for t in (2, 3)]
sec9_3_three_test = test_dict(sp.test(fit, [f"{x} = 0" for x in three]))
sec9_3_td_by_season = lcs(fit, [f"{T}[T.{t}]:{D}[T.2]" + ("" if s == 1 else f" + {T}[T.{t}]:{D}[T.2]:{S}[T.2]")
                                for s in (1, 2) for t in (2, 3)])
sec9_3_td_test_s2 = test_dict(sp.test(fit, [f"{T}[T.{t}]:{D}[T.2] + {T}[T.{t}]:{D}[T.2]:{S}[T.2] = 0"
                                            for t in (2, 3)]))

# %% [markdown]
# ## 9.4 A 3 x 3 x 4 design: the ANOVA table
#
# Every term of the ANOVA, from the sum-coded model.

# %%
d = opt("3by3by4")
fs = sp.regress("opt ~ C(treat, Sum) * C(depstat, Sum) * C(season, Sum)", data=d)
names = list(fs.params.index)


def term_test(*vs):
    sel = [n for n in names if n != "Intercept"
           and sorted(p.split(",")[0][2:] for p in n.split(":")) == sorted(vs)]
    return test_dict(sp.test(fs, [f"{n} = 0" for n in sel]))


sec9_4_treat = term_test("treat")
sec9_4_depstat = term_test("depstat")
sec9_4_season = term_test("season")
sec9_4_treat_depstat = term_test("treat", "depstat")
sec9_4_treat_season = term_test("treat", "season")
sec9_4_depstat_season = term_test("depstat", "season")
sec9_4_three_way = term_test("treat", "depstat", "season")
