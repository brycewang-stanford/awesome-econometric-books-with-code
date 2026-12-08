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
# # Chapter 10 — Regression models for categorical dependent variables
#
# Kohler, Kreuter and Haensch, *Data Analysis Using Stata*, 4th edition,
# Chapter 10, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Home ownership in the GSOEP: the linear probability model, logistic
# regression, odds ratios, likelihood-ratio tests, predicted probabilities
# and marginal effects, goodness of fit and classification; then the
# Titanic data with a (fictitious) age, and multinomial and ordered logit.
# The Stata reference run is [`stata/ch10.do`](stata/ch10.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `logit y x` | `sp.logit("y ~ x", data=d)` |
# | `logistic y x` (odds ratios) | `sp.logit(..., odds_ratio=True).model_info["odds_ratio"]` |
# | `lrtest m1 m2` | `sp.lrtest(m1, m2)` |
# | `margins, dydx(*)` / `margins, at(x=(...))` | `sp.margins(m, data=d)` / `sp.margins_at(m, d, at={...})` |
# | `estat gof` / `estat gof, group(10)` | `sp.logit_gof(m)` / `sp.logit_gof(m, groups=10)` |
# | `estat classification`, `lroc` | `sp.estat(m, "classification")`, `model_info["auc"]` |
# | `p2` (the book's ado-file) | `chi2 / (chi2 + N)` from `model_info` |
# | `probit`, `mlogit`, `ologit` | `sp.probit`, `sp.mlogit`, `sp.ologit` |
#
# The binary outcome is `owner` (`renttype == 1`); `east` marks the five
# eastern states (state codes 11–16; Berlin is code 0 and counts as west).
#
# Original code for this chapter: [`p2.ado`](original/daus4/p2.ado),
# [`crtitanic2.do`](original/daus4/crtitanic2.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from daus_data import read
from kkfit import Fit, mg, ordered, scalars

d = read("data1")
d["owner"] = (d["renttype"] == 1).astype(float).where(d["renttype"].notna())
d["age"] = (2020 - d["ybirth"]).astype(float)
d["east"] = d["state"].between(11, 16).astype(float).where(d["state"].notna())
d["hhinc1000"] = d["hhinc"] / 1000

# %% [markdown]
# ## The linear probability model

# %%
sec10_1_lpm = sp.regress("owner ~ age", data=d)
sec10_1_lpm_robust = sp.regress("owner ~ age", data=d, robust="hc1")

# %% [markdown]
# ## Logistic regression

# %%
m1 = sp.logit("owner ~ age", data=d)
sec10_2_logit_age = m1
m = sp.logit("owner ~ age + hhinc1000 + east", data=d)
print(m.summary())
sec10_2_logit = m
mi = m.model_info
# the book's p2.ado: Aldrich and Nelson's P2 = chi2 / (chi2 + N)
sec10_2_fit = scalars(ll=mi["ll"], ll_0=mi["ll_null"], chi2=mi["lr_chi2"], r2_p=mi["pseudo_r2"],
                      p2=mi["lr_chi2"] / (mi["lr_chi2"] + m.nobs))
# Stata: lrtest m1 m2   (both on the same 4,861 observations)
lr = sp.lrtest(m1, m)
sec10_2_lrtest = scalars(chi2=lr.chi2, df=lr.df, p=lr.p_value)

# %%
# Stata: logistic owner age hhinc1000 east
orr = sp.logit("owner ~ age + hhinc1000 + east", data=d, odds_ratio=True).model_info["odds_ratio"]
print(orr)
sec10_2_or = scalars(**{k: v for t in ["age", "hhinc1000", "east"]
                        for k, v in ((t, orr.loc[t, "OR"]), (f"{t}_se", orr.loc[t, "Std. Err."]))})

# %% [markdown]
# ## Predicted probabilities and marginal effects

# %%
# Stata: margins, dydx(*)
sec10_3_ame = mg(sp.margins(m, data=d))
# Stata: margins, at(age = (25(25)75))
t = sp.margins_at(m, d, at={"age": [25, 50, 75]})
print(t)
sec10_3_at = mg(t)
# Stata: margins, dydx(*) atmeans
sec10_3_mem = mg(sp.margins(m, data=d, method="mem"))

# %% [markdown]
# ## Goodness of fit and classification

# %%
g = sp.logit_gof(m)
sec10_4_gof = scalars(chi2=g["statistic"], df=g["df"], patterns=g["n_patterns"])
hl = sp.logit_gof(m, groups=10)
sec10_4_hl = scalars(chi2=hl["statistic"], df=hl["df"], p=hl["pvalue"])
c = sp.estat(m, "classification", print_results=False)
print(c["table"])
sec10_4_class = scalars(sens=100 * c["sensitivity"], spec=100 * c["specificity"],
                        correct=100 * c["correctly_classified"])
sec10_4_lroc = scalars(area=mi["auc"])

# %%
sec10_5_probit = sp.probit("owner ~ age + hhinc1000 + east", data=d)

# %% [markdown]
# ## The Titanic with age
#
# `titanic2` adds a fictitious age to the Titanic data (`crtitanic2.do`).

# %%
t2 = read("titanic2")
sec10_6_titanic = ordered(sp.logit("survived ~ men + age + C(Q('class'))", data=t2), "men", "age", "C(Q")
ti = sp.logit("survived ~ men * age + C(Q('class'))", data=t2)
sec10_6_titanic_inter = ordered(ti, "men", "age", "men:age", "C(Q")
# Stata: margins men, at(age = (10 40 70))
tm = sp.margins_at(ti, t2, at={"age": [10, 40, 70], "men": [0, 1]})
print(tm)
sec10_6_titanic_margins = mg(tm)

# %% [markdown]
# ## Multinomial and ordered logit
#
# Party preference (`pib`: 1 SPD, 2 CDU/CSU, 3 FDP, 4 Greens, 5 Linke, 6
# AfD; SPD the base) and political interest (`polint`, 1 very strong ... 4
# not at all).

# %%
d["men"] = (d["sex"] == 1).astype(float)
pib = d[d["pib"].between(1, 6)]
# base= is an index into the sorted outcome values in StatsPAI 1.47.0: base=0 is SPD (pib == 1),
# Stata's baseoutcome(1). (StatsPAI's main branch adds base_value=1.)
ml = sp.mlogit("pib ~ men + age + yedu", data=pib, base=0)
print(ml.summary())
for k in range(2, 7):
    names = [n for n in ml.params.index if n.startswith(f"[{k}.0]")]
    eq = Fit(ml.params[names], ml.std_errors[names], ml.nobs)
    eq.params.index = eq.std_errors.index = [n.split("]", 1)[1] for n in names]
    globals()[f"sec10_7_mlogit_{k}"] = eq
ol = sp.ologit("polint ~ men + age + yedu", data=d)
print(ol.summary())
slopes = ["men", "age", "yedu"]
sec10_7_ologit = Fit(ol.params[slopes], ol.std_errors[slopes], ol.nobs)
cuts = [n for n in ol.params.index if n not in ("men", "age", "yedu")]
sec10_7_ologit_cut = scalars(**{f"cut{j}": ol.params[c] for j, c in enumerate(cuts, 1)})
