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
# # Chapter 6 — Propensity score subclassification
#
# Guo and Fraser, *Propensity Score Analysis* (2nd ed., 2015), Section 6.5.2:
# subclassification on the propensity score, Crump et al.'s trimming, and a
# Cox model of maltreatment re-reports within each subclass, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Book (Stata) | StatsPAI | Stata 18 reference |
# |---|---|---|
# | `logistic aodserv x…, coef` + `predict ps3` | `sp.logit`, fitted probabilities | `logit` + `predict` |
# | program `nd`: normalized difference (x̄₁ − x̄₀)/√(s₁² + s₀²) | pandas | the program |
# | `tab x aodserv, chi2 row` (program `check_blc`) | `sp.tab` (Pearson χ²) | `tab, chi2` |
# | `collapse (p20) ps3` | `numpy.percentile(method="averaged_inverted_cdf")` (Stata's definition) | `collapse (p20)` |
# | program `overlap` (Crump et al. cutoff search) | the same loop in pandas; `sp.trimming(method="crump")` for comparison | the program |
# | `stset durm, failure(rrpt==1)` + `stcox …, nohr efron` | `sp.cox(..., ties="efron", hazard_ratio=False)` | same |
#
# **Precision.** `predict ps3` stores the score as a float (single
# precision), and the book types the quintiles and trimming bounds as
# constants read from that float variable. The subclasses are therefore
# formed by comparing the score in single precision, as Stata does.
#
# **Not covered.** Section 6.5.3 fits Mplus multi-group structural equation
# models over the five subclasses: `sp.path_analysis` has no multi-group
# option. The R version's MatchIt subclassification (`08_Section6.5.2.Rmd`)
# uses a different algorithm and has no Stata counterpart.
#
# Original code for this chapter:
# [`6-5-2`](original/stata/PSA-Chapter6-text-Section-6-5-2.docx),
# [`6-5-3`](original/stata/PSA-Chapter6-text-Section-6-5-3.doc); R version
# [`08_Section6.5.2.Rmd`](original/r/08_Section6.5.2.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from psa_data import read
from gffit import Fit, scalars, merge, chi2_fit

# %% [markdown]
# ## Propensity score (logistic model 3)

# %%
d = read("ch6/sur_subclass")
PS = ("married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam "
      "chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A sexual provide "
      "supervis other ra cidi cgneed").split()
sec6_5_2_logit = sp.logit("aodserv ~ " + " + ".join(PS), data=d)
d["ps3"] = np.asarray(sec6_5_2_logit.fitted_values()).astype(np.float32)   # predict ps3 (float)
print(d.ps3.describe())

# %% [markdown]
# ## Balance before subclassification
#
# Normalized differences (program `nd`) and χ² tests (program `check_blc`):

# %%
def nd(df, v):
    a, b = df.loc[df.aodserv == 1, v], df.loc[df.aodserv == 0, v]
    return (a.mean() - b.mean()) / np.sqrt(a.var() + b.var())

sec6_5_2_nd = scalars(**{f"nd_{v}": nd(d, v) for v in PS})
BLC = "married educ pov employ open race chdage cgage CRA47A mental arrest PSH17A maltx ra cidi cgneed".split()
sec6_5_2_chi2 = chi2_fit(d, BLC, "aodserv")
print(sec6_5_2_nd, sec6_5_2_chi2, sep="\n\n")

# %% [markdown]
# ## Five subclasses at the quintiles of `ps3`
#
# ```stata
# collapse (p20) ps3_20=ps3
# drop if ps3 > .0121536          // subclass 1, and so on
# ```

# %%
def pctl(x, q):
    return float(np.percentile(np.asarray(x, dtype=np.float64), q, method="averaged_inverted_cdf"))

sec6_5_2_quint = scalars(**{f"p{q}": pctl(d.ps3, q) for q in (20, 40, 60, 80)})
print(sec6_5_2_quint)

def subclasses(df, cuts):
    c = np.float32(cuts)
    x = df.ps3
    bounds = [(-np.inf, c[0]), (c[0], c[1]), (c[1], c[2]), (c[2], c[3]), (c[3], np.inf)]
    return [df[(x > lo) & (x <= hi)] for lo, hi in bounds]

subs = subclasses(d, (.0121536, .0216452, .0440495, .1421116))
sec6_5_2_bal_sub = merge(*[chi2_fit(s, BLC, "aodserv", f"_s{k + 1}") for k, s in enumerate(subs)])
print("N per subclass:", [len(s) for s in subs])

# %% [markdown]
# ## Trimming (Crump et al., 2009)
#
# The authors' program `overlap` searches α = .001, .002, … and stops at the
# first α for which 2·mean(1/(p(1 − p))) over the remaining sample exceeds
# 1/(α(1 − α)); note that it drops the observations outside [α, 1 − α]
# cumulatively as α grows. The sample is then trimmed at [.079, .921].

# %%
def overlap(p):
    p = pd.Series(np.asarray(p, dtype=np.float64))
    for i in np.round(np.arange(1, 101) * 0.001, 3):
        p = p[(p > np.float32(i)) & (p < np.float32(1 - i))]
        part1 = 2 * np.mean(1 / (p * (1 - p)))
        part2 = 1 / (i * (1 - i))
        if part1 > part2:
            return i, part1, part2
    return np.nan, np.nan, np.nan

alpha, part1, part2 = overlap(d.ps3)
t = d[~((d.ps3 < np.float32(.079)) | (d.ps3 > np.float32(.921)))]
sec6_5_2_crump = scalars(cutoff=alpha, part1=part1, part2=part2, n_trim=len(t), deleted=len(d) - len(t))
print(sec6_5_2_crump)
crump = sp.trimming(d, "aodserv", PS, method="crump", ps=d.ps3.astype(float))
print("sp.trimming(method='crump') keeps", int(np.asarray(crump["keep"] if "keep" in crump else crump.iloc[:, -1]).sum()), "observations")

# %% [markdown]
# Quintiles, subclasses and balance in the trimmed sample:

# %%
sec6_5_2_quint_trim = scalars(**{f"p{q}": pctl(t.ps3, q) for q in (20, 40, 60, 80)})
subs_t = subclasses(t, (.1146158, .1902192, .3173275, .5473825))
sec6_5_2_bal_sub_t = merge(*[chi2_fit(s, BLC, "aodserv", f"_s{k + 1}") for k, s in enumerate(subs_t)])
print(sec6_5_2_quint_trim, "N per subclass:", [len(s) for s in subs_t])

# %% [markdown]
# ## Cox model within each trimmed subclass, and the aggregated effect
#
# ```stata
# use sub1_t
# stset durm, failure(rrpt==1)
# stcox aodserv married high bahigh poverty2-poverty5 employ open black hispanic natam ///
#     chdage1-chdage3 CRA47A, nohr efron
# ```
#
# The book combines the five coefficients of `aodserv` into one effect
# (0.37513, hazard ratio 2.647, p = .0575). The weights are the subclass
# shares n_k/N, and the variance Σ (n_k/N)² Var_k.

# %%
COX = ("aodserv married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic "
       "natam chdage1 chdage2 chdage3 CRA47A").split()
cox = dict(duration="durm", event="rrpt", x=COX, ties="efron", hazard_ratio=False)
for k, s in enumerate(subs_t, 1):
    globals()[f"sec6_5_2_cox_s{k}"] = sp.cox(data=s, **cox)
fits = [globals()[f"sec6_5_2_cox_s{k}"] for k in range(1, 6)]
w = np.array([len(s) for s in subs_t]) / len(t)
b = np.array([f.params["aodserv"] for f in fits])
v = np.array([f.std_errors["aodserv"] ** 2 for f in fits])
eff, se = float(w @ b), float(np.sqrt((w ** 2) @ v))
sec6_5_2_cox_agg = scalars(effect=eff, se=se, hr=np.exp(eff), z=eff / se)
sec6_5_2_cox_full = sp.cox(data=d, **cox)
print(sec6_5_2_cox_agg, sec6_5_2_cox_full.params["aodserv"], sep="\n")
