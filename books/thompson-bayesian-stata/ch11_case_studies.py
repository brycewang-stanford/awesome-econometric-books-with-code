# %% [markdown]
# # Chapter 11 — Case studies: cancer of the larynx in Polish men
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 11. Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# Chapter 11's four case studies are WinBUGS models: an age–period–cohort
# (APC) model with random-walk priors for larynx cancer incidence (11a), a
# measurement-error model for creatinine clearance (11b), a two-component
# mixture over 4,360 genes (11c) and a recurrent-event model for asthma
# (11d). StatsPAI has none of these Bayesian models, and the port does not
# run WinBUGS. What it does compare is the classical Poisson analysis the
# first case study starts from (the book uses the user-written `apcfit`):
# rates of larynx cancer in Polish men by age group and period (AP) and
# by age group and birth cohort (AC), each identified without the
# age–period–cohort constraint.
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | Poisson age–period model of the rates | `sp.poisson("cases ~ A2 + ... + P6", exposure="pyrs")` | `poisson cases A2-A9 P2-P6, exposure(pyrs)` |
# | Poisson age–cohort model of the rates | `sp.poisson(..., exposure="pyrs")` | `poisson cases A2-A9 C2-C14, exposure(pyrs)` |
#
# **Not covered.** `apcfit`'s spline APC fit (a user-written command, not
# installed); the Bayesian APC model with random-walk priors (11a); the
# case studies 11b–11d.
#
# Original code for this chapter: [`chapter11a.do`](original/bas/do/chapter11a.do)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

from bas_data import read

lx = read("larynx")
pol = lx[(lx["centre"] == "Poland") & (lx["gender"] == "male")].copy()
for v, pre in [("a", "A"), ("p", "P"), ("c", "C")]:
    for k in sorted(pol[v].unique())[1:]:
        pol[f"{pre}{int(k)}"] = (pol[v] == k).astype(float)
A = [c for c in pol if c.startswith("A") and c[1:].isdigit()]
P = [c for c in pol if c.startswith("P") and c[1:].isdigit()]
C = [c for c in pol if c.startswith("C") and c[1:].isdigit()]
print(len(pol), A, P, C)

# %% [markdown]
# ## Age–period model

# %%
sec11_1_ap = sp.poisson("cases ~ " + " + ".join(A + P), data=pol, exposure="pyrs")
print(sec11_1_ap.summary())

# %% [markdown]
# ## Age–cohort model

# %%
sec11_1_ac = sp.poisson("cases ~ " + " + ".join(A + C), data=pol, exposure="pyrs")
print(sec11_1_ac.summary())
