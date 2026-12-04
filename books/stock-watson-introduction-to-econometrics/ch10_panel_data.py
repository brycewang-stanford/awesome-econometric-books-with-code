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
# # Chapter 10 — Regression with Panel Data
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): traffic
# fatalities and the beer tax in 48 states, 1982–1988 (equations 10.2–10.21
# and Table 10.1), with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# `sp.panel(..., method="fe", cluster="state")` is `xtreg, fe vce(cluster state)`;
# the "overall" adjusted R² of Table 10.1 comes from the regression with state
# dummies (`areg`).
#
# Original code for this chapter: [`ch10.do`](original/ch10/ch10.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sw_data import read_data
from swfit import scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
d = read_data("fatality").sort_values(["state", "year"]).reset_index(drop=True)
for y in range(82, 89):
    d[f"y{y}"] = (d.year == 1900 + y).astype(float)
d["da18"] = (d.mlda < 19).astype(float)
d["da19"] = ((d.mlda >= 19) & (d.mlda < 20)).astype(float)
d["da20"] = ((d.mlda >= 20) & (d.mlda < 21)).astype(float)
d["vfrall"] = f32(10000 * d.mrall)
d["incperc"] = f32(d.perinc / 1000)
d["lincperc"] = f32(np.log(d.incperc))
d["vmilespd"] = f32(d.vmiles / 1000)
# jailcom: Stata treats a missing jaild or comserd as larger than any number,
# and the authors set it to missing only when both are missing
s = d.jaild + d.comserd
jailcom = ((s > 0) | s.isna()).astype(float)
d["jailcom"] = jailcom.where(~(d.jaild.isna() & d.comserd.isna()))
sec10_0_summ = summ(d, ["vfrall", "beertax"])

# %% [markdown]
# ## Equations 10.2, 10.3 and 10.8 — Cross sections and the before–after change

# %%
for y in (1982, 1988):
    r = sp.regress("vfrall ~ beertax", data=d[d.year == y], robust="hc1")
    globals()[f"sec10_1_y{y}"] = r
    globals()[f"sec10_1_y{y}_fit"] = scalars(r2a=r.r2_adj)
    print(f"{y}: slope {r.params['beertax']:.3f} ({r.std_errors['beertax']:.3f})")
wide = d.pivot(index="state", columns="year", values=["vfrall", "beertax"])
chg = pd.DataFrame({"dvfrall": f32(wide["vfrall"][1988] - wide["vfrall"][1982]),
                    "dbeertax": f32(wide["beertax"][1988] - wide["beertax"][1982])})
sec10_2_diff = sp.regress("dvfrall ~ dbeertax", data=chg, robust="hc1")
sec10_2_diff_fit = scalars(r2a=sec10_2_diff.r2_adj)
print(sec10_2_diff.summary())

# %% [markdown]
# ## Equations 10.15 and 10.21 — State fixed effects, and year effects

# %%
years = " + ".join(f"y{y}" for y in range(82, 88))
sec10_3_fe = sp.panel(d, "vfrall ~ beertax", entity="state", time="year", method="fe", cluster="state")
sec10_3_twoway = sp.panel(d, f"vfrall ~ beertax + {years}", entity="state", time="year", method="fe",
                          cluster="state")
print(sec10_3_twoway.summary())

# %% [markdown]
# ## Table 10.1

# %%
sec10_4_col1 = sp.regress("vfrall ~ beertax", data=d, robust="hc1")
sec10_4_col1_fit = scalars(r2a=sec10_4_col1.r2_adj)
x4 = f"beertax + da18 + da19 + da20 + jailcom + vmilespd + unrate + lincperc + {years}"
specs = {2: "beertax", 3: f"beertax + {years}", 4: x4,
         5: f"beertax + da18 + da19 + da20 + jailcom + vmilespd + {years}",
         6: f"beertax + mlda + jailcom + vmilespd + unrate + lincperc + {years}",
         7: "beertax + da18 + da19 + da20 + jailcom + vmilespd + unrate + lincperc + y82"}
table = {"(1)": sec10_4_col1.params}
for k, rhs in specs.items():
    dd = d[d.year.isin([1982, 1988])] if k == 7 else d
    m = sp.panel(dd, f"vfrall ~ {rhs}", entity="state", time="year", method="fe", cluster="state")
    globals()[f"sec10_4_col{k}"] = m
    table[f"({k})"] = m.params

    def ftest(terms):
        t = sp.test(m, terms)
        return scalars(F=t["statistic"], p=t["pvalue"], df=t["df"][1])

    if k > 2:
        globals()[f"sec10_4_col{k}_years"] = ftest("y82" if k == 7 else years.replace(" + ", " "))
    if k in (4, 5, 7):
        globals()[f"sec10_4_col{k}_age"] = ftest("da18 da19 da20")
    if k in (4, 6, 7):
        globals()[f"sec10_4_col{k}_econ"] = ftest("unrate lincperc")
    lsdv = sp.regress(f"vfrall ~ {rhs} + C(state)", data=dd)
    globals()[f"sec10_4_col{k}_fit"] = scalars(r2a=lsdv.r2_adj)
print(pd.DataFrame(table).round(3).astype(object).fillna(""))
