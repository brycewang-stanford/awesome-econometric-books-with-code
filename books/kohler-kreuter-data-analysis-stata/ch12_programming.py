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
# # Chapter 12 — Do-files for advanced users and user-written programs
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 12, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata's `foreach` loops are Python `for` loops; the programs are Python
# functions. The results of the chapter's loops (`foreachkkh.do`), the
# solution of its exercise (`crlsat.do`, high and low life satisfaction in
# every wave) and the authors' ado-file `p2` are checked against Stata. The
# Stata reference run is [`stata/ch12.do`](stata/ch12.do).
#
# | Stata | Python / StatsPAI |
# |---|---|
# | `foreach X of varlist wor* { ... }` | `for x in [...]:` |
# | `program p2` | `def p2(fit):` |
#
# **Not covered.** Macros, `program define`, `syntax`, help files and the
# `denscomp` program as such (its density comparison is in Chapter 7);
# the loop of `runiform()` draws in `foreachkkh.do` is random.
#
# Original code for this chapter: [`foreachkkh.do`](original/daus4/foreachkkh.do),
# [`crlsat.do`](original/daus4/crlsat.do), [`p2.ado`](original/daus4/p2.ado),
# [`denscomp.do`](original/daus4/denscomp.do) ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import f32, scalars, summ

# %% [markdown]
# ## `foreach` loops

# %%
data1 = read("data1")
# Stata: foreach X of varlist wor* { tabulate `X' sex }
chi2 = {}
for x in [c for c in data1.columns if c.startswith("wor")]:
    chi2[x] = sp.tab(data1, x, "sex", output="dataframe").attrs["test"]["chi2"]
sec12_1_worry_chi2 = scalars(**chi2)
print(pd.Series(chi2).round(2))

# %%
# Stata: foreach var of varlist ybirth income { summarize; generate `var'_c = `var' - r(mean) }
for var in ["ybirth", "income"]:
    data1[f"{var}_c"] = f32(data1[var] - data1[var].mean())
sec12_1_centred = scalars(**{f"{v}_{s}": getattr(data1[f"{v}_c"], f)() for v in ("ybirth", "income")
                             for s, f in (("sd", "std"), ("min", "min"), ("max", "max"))})
# Stata: parallel lists, equip`i' = eqp* - 1
eqp = [c for c in data1.columns if c.startswith("eqp")]
for i, var in enumerate(eqp, 1):
    data1[f"equip{i}"] = data1[var] - 1
sec12_1_equip = summ(data1, [f"equip{i}" for i in range(1, len(eqp) + 1)])

# %% [markdown]
# ## The chapter's exercise: high/low life satisfaction (crlsat.do)
#
# `progex` holds the life satisfaction of 318 respondents in each wave
# 1984–2020 (`ap6801` ... `bkp_204`); −1 means no answer.

# %%
progex = read("progex")
waves = list(progex.loc[:, "ap6801":"bkp_204"].columns)
lsat = {}
for t, var in enumerate(waves, 1984):
    x = progex[var]
    ok = x > -1
    lsat[t] = (x > x[ok].mean()).astype(float).where(ok)
lsat = pd.DataFrame(lsat)
sec12_2_lsat = scalars(**{f"y{t}": lsat[t].mean() for t in lsat})
sec12_2_lsat_n = scalars(**{f"y{t}": lsat[t].count() for t in lsat})
print(lsat.mean().round(3).to_string())

# %% [markdown]
# ## The ado-file `p2`: Aldrich and Nelson's P²
#
# `p2` computes `e(chi2) / (e(chi2) + e(N))` after `logit`.


# %%
def p2(fit):
    mi = fit.model_info
    return mi["lr_chi2"] / (mi["lr_chi2"] + fit.nobs)


titanic = read("titanic")
fit = sp.logit("survived ~ adult + men + C(Q('class'))", data=titanic)
sec12_3_p2 = scalars(p2=p2(fit))
print(f"Aldrich & Nelson P^2 = {p2(fit):.3f}")
