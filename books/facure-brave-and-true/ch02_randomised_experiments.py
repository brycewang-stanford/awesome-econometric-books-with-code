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
# # Chapter 2 — Randomised Experiments
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 2](https://matheusfacure.github.io/python-causality-handbook/02-Randomised-Experiments.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch02.do`](stata/ch02.do).
#
# The online-classroom experiment randomised the format of a class
# (face to face, online or blended). The book compares the means of every
# variable by format; a regression on the format dummies gives the same
# comparison with standard errors.
#
# Original code for this chapter:
# [`02-Randomised-Experiments.ipynb`](original/causal-inference-for-the-brave-and-true/02-Randomised-Experiments.ipynb)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import read
from fbfit import scalars

# %%
data = read("online_classroom.csv")
print(data.shape)
print(data.head())

# %% [markdown]
# ## Means by class format
#
# ```stata
# gen class_format = cond(format_ol, "online", cond(format_blended, "blended", "face_to_face"))
# mean gender asian black hawaiian hispanic unknown white format_ol format_blended falsexam, over(class_format)
# ```

# %%
data = data.assign(class_format=np.select(
    [data["format_ol"].astype(bool), data["format_blended"].astype(bool)],
    ["online", "blended"], default="face_to_face"))
means = data.groupby("class_format").mean(numeric_only=True)
print(means)

cols = ["gender", "asian", "black", "hawaiian", "hispanic", "unknown", "white", "falsexam"]
ex2_1 = scalars(**{f"{c}_{g}": means.loc[g, c] for g in ["blended", "face_to_face", "online"]
                   for c in cols})

# %% [markdown]
# ## The difference in means as a regression
#
# ```stata
# regress falsexam format_ol format_blended
# ```

# %%
ex2_2 = sp.regress("falsexam ~ format_ol + format_blended", data=data)
print(ex2_2.summary())
