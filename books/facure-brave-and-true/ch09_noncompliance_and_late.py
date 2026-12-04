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
# # Chapter 9 — Non Compliance and LATE
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 9](https://matheusfacure.github.io/python-causality-handbook/09-Non-Compliance-and-LATE.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# A push notification was randomly assigned, but not every assigned phone
# received it. The assignment is an instrument for delivery. As in
# Chapter 8, the book's `IV2SLS` reports HC0 standard errors:
# `robust="hc0"`, Stata's `vce(robust)` with `ivregress` (and `regress,
# vce(robust)` without its n/(n − k) factor).
#
# Original code for this chapter:
# [`09-Non-Compliance-and-LATE.ipynb`](original/causal-inference-for-the-brave-and-true/09-Non-Compliance-and-LATE.ipynb)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp
from fb_data import read
from fbfit import slope

# %%
data = read("app_engagement_push.csv")
print(data.head())

# %% [markdown]
# ```stata
# regress in_app_purchase push_assigned push_delivered, vce(robust)   // HC0
# regress push_delivered push_assigned, vce(robust)                   // first stage
# regress in_app_purchase push_assigned, vce(robust)                  // reduced form
# ivregress 2sls in_app_purchase (push_delivered = push_assigned), vce(robust)
# ```

# %%
ex9_1 = sp.regress("in_app_purchase ~ push_assigned + push_delivered", data=data, robust="hc0")
first_stage = sp.regress("push_delivered ~ push_assigned", data=data, robust="hc0")
# no phone gets the push unless assigned: the constant is zero by construction
ex9_2 = slope(first_stage, "push_assigned")
ex9_3 = sp.regress("in_app_purchase ~ push_assigned", data=data, robust="hc0")
ex9_4 = sp.ivreg("in_app_purchase ~ (push_delivered ~ push_assigned)", data=data, robust="hc0")
print(sp.regtable(ex9_1, first_stage, ex9_3, ex9_4,
                  model_labels=["OLS", "First stage", "Reduced form", "2SLS"]))
print("Wald estimate:", ex9_3.params["push_assigned"] / first_stage.params["push_assigned"])
