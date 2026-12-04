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
# # Chapter 9 — Assessing Studies Based on Multiple Regression
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): the external
# validity of the class-size study, Massachusetts (Tables 9.1–9.2) against
# California, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch09.do`](stata/ch09.do).
#
# The authors' `gen` statements create float variables; powers of income and
# of the student–teacher ratio are rounded the same way here, which matters
# in the ill-conditioned cubic regressions.
#
# Original code for this chapter: [`ch9.do`](original/ch09/ch9.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import lc, scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
m = read_data("mcas")
m["str"], m["testscr"], m["el_pct"], m["avginc"], m["meal_pct"] = m.tchratio, m.totsc4, m.pctel, m.percap, m.lnch_pct
sec9_1_summ = summ(m, ["testscr", "str", "el_pct", "meal_pct", "avginc"])
m["avginc2"] = f32(m.avginc * m.avginc)
m["avginc3"] = f32(m.avginc2 * m.avginc)
m["loginc"] = f32(np.log(m.avginc))
m["hiel"] = (m.el_pct > 0).astype(float)
m["strxhiel"] = f32(m["str"] * m.hiel)
m["sttr2"] = f32(m["str"] * m["str"])
m["sttr3"] = f32(m.sttr2 * m["str"])

# %% [markdown]
# ## Table 9.2 — Massachusetts test scores

# %%
specs = ["str", "str + el_pct + meal_pct + loginc", "str + el_pct + meal_pct + avginc + avginc2 + avginc3",
         "str + sttr2 + sttr3 + el_pct + meal_pct + avginc + avginc2 + avginc3",
         "str + hiel + strxhiel + meal_pct + avginc + avginc2 + avginc3", "str + meal_pct + avginc + avginc2 + avginc3"]
fits = {}
for k, rhs in enumerate(specs, start=1):
    r = sp.regress(f"testscr ~ {rhs}", data=m, robust="hc1")
    e = r.residuals()
    fits[k] = r
    globals()[f"sec9_2_col{k}"] = r
    globals()[f"sec9_2_col{k}_fit"] = scalars(r2a=r.r2_adj, ser=((e ** 2).sum() / (r.nobs - len(r.params))) ** 0.5)
print(pd.DataFrame({f"({k})": r.params for k, r in fits.items()}).round(4))


def ftest(res, terms):
    t = sp.test(res, terms)
    return scalars(F=t["statistic"], p=t["pvalue"])


sec9_2_col3_t = ftest(fits[3], "avginc2 avginc3")
sec9_2_col4_t1 = ftest(fits[4], "str sttr2 sttr3")
sec9_2_col4_t2 = ftest(fits[4], "sttr2 sttr3")
sec9_2_col4_t3 = ftest(fits[4], "avginc2 avginc3")
sec9_2_col5_t1 = ftest(fits[5], "str strxhiel")
sec9_2_col5_t2 = ftest(fits[5], "avginc2 avginc3")
sec9_2_col5_t3 = ftest(fits[5], "hiel strxhiel")
sec9_2_col6_t = ftest(fits[6], "avginc2 avginc3")

# %% [markdown]
# ## California: the effect of cutting class size from 20 to 18, and 22 to 20
#
# ```stata
# test d1*str + d2*sttr2 + d3*sttr3 = 0
# ```

# %%
ca = read_data("caschool")
sec9_3_summ = summ(ca, ["testscr", "str", "el_pct", "meal_pct", "avginc"])
ca["loginc"] = f32(np.log(ca.avginc))
ca["sttr2"] = f32(ca["str"] * ca["str"])
ca["sttr3"] = f32(ca.sttr2 * ca["str"])
sec9_4_col2 = sp.regress("testscr ~ str + el_pct + meal_pct + loginc", data=ca, robust="hc1")
sec9_4_col7 = sp.regress("testscr ~ str + sttr2 + sttr3 + el_pct + meal_pct + loginc", data=ca, robust="hc1")
for k, (x1, x2) in enumerate([(20, 18), (22, 20)], start=1):
    d1, d2, d3 = x2 - x1, x2 ** 2 - x1 ** 2, x2 ** 3 - x1 ** 3
    expr = f"{d1}*str + {d2}*sttr2 + {d3}*sttr3"
    diff = sp.lincom(sec9_4_col7, expr)
    globals()[f"sec9_5_diff{k}"] = lc(diff)
    globals()[f"sec9_5_diff{k}_t"] = ftest(sec9_4_col7, f"{expr} = 0")
    print(f"STR {x1} -> {x2}: change {diff['estimate']:.3f} (se {diff['se']:.3f})")
