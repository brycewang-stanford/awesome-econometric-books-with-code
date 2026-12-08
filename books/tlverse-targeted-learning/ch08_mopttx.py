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
# # Chapter 8 — Optimal individualized treatment rules (tmle3mopttx)
#
# van der Laan et al., *Targeted Learning in R* (tlverse handbook),
# Chapter 8, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# | R (tmle3mopttx) | StatsPAI | Stata |
# |---|---|---|
# | `tmle3_mopttx_blip_revere(...)` | none (see below) | none |
# | blip E[Y∣A=1,W] − E[Y∣A=0,W], rule 1(blip > 0), its doubly robust value | `sp.logit`, `sp.policy_value(scores, policy)` | `logit`, `predict`, `summarize` |
#
# StatsPAI has no TMLE for the mean outcome under an estimated optimal rule
# (tmle3mopttx's CV-TMLE with a Super Learner of the blip), for
# resource-constrained rules, for rules over a categorical treatment, or for
# variable importance through optimal rules. Only a parametric sketch of
# the first is computed and checked here (Example 8.1, added, not in the
# book): logit models for Q̄ (with A × W interactions, so that the blip
# varies) and g, the rule "treat when the estimated blip is positive", and
# its augmented-IPW value with `sp.policy_value`.
#
# **Not covered.** Every tmle3mopttx fit of the chapter: the binary-treatment
# rule with its Super Learners, the resource constraint, the categorical
# rules (complex, simple, realistic) and the variable importance.
#
# Original code for this chapter:
# [`08-tmle3mopttx.R`](original/R_code/08-tmle3mopttx.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from tlv_data import read
from tlfit import scalars

d = read("data_bin").astype(float)
for w in ["W1", "W2", "W3"]:
    d[f"A{w}"] = d["A"] * d[w]

# %% [markdown]
# ## Example 8.1 — a parametric optimal rule and its doubly robust value
# Stata: `logit Y A W1 W2 W3 AW1 AW2 AW3`, `predict` at A = 1 and A = 0,
# `logit A W1 W2 W3`, then the same averages.

# %%
fq = sp.logit("Y ~ A + W1 + W2 + W3 + AW1 + AW2 + AW3", data=d)
b = pd.Series(fq.params)
c = next(t for t in b.index if t in ("Intercept", "const", "_cons"))
W = d[["W1", "W2", "W3"]].to_numpy()
lin0 = b[c] + W @ b[["W1", "W2", "W3"]].to_numpy()
lin1 = lin0 + b["A"] + W @ b[["AW1", "AW2", "AW3"]].to_numpy()
Q0, Q1 = 1 / (1 + np.exp(-lin0)), 1 / (1 + np.exp(-lin1))
fg = sp.logit("A ~ W1 + W2 + W3", data=d)
bg = pd.Series(fg.params)
g = 1 / (1 + np.exp(-(bg[c] + W @ bg[["W1", "W2", "W3"]].to_numpy())))
A, Y = d["A"].to_numpy(), d["Y"].to_numpy()
gamma1 = Q1 + A * (Y - Q1) / g
gamma0 = Q0 + (1 - A) * (Y - Q0) / (1 - g)
rule = (Q1 - Q0 > 0).astype(float)
gain = sp.policy_value(gamma1 - gamma0, rule)   # E[Y(rule)] - E[Y(0)]
ex8_1 = scalars(share_treated=rule.mean(), value=gamma0.mean() + gain, gain_vs_none=gain,
                ate=np.mean(gamma1 - gamma0))
ex8_1
