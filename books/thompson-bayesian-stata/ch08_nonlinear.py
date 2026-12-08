# %% [markdown]
# # Chapter 8 — Using WinBUGS: a nonlinear growth curve
#
# John Thompson, *Bayesian Analysis with Stata* (Stata Press, 2014),
# Chapter 8. Stata reference: [`stata/ch08.do`](stata/ch08.do).
#
# Chapter 8 runs models through WinBUGS/OpenBUGS from Stata (`wbsscript`,
# `wbsrun`, `wbscoda`). The port does not run WinBUGS.
#
# | Book | StatsPAI | Stata 18 reference |
# |---|---|---|
# | broomrape random-effects logit in WinBUGS (Section 8.2) | the same model and priors as Section 7.4 ([`ch07_logistic.py`](ch07_logistic.py)) | — |
# | dugongs growth curve y = α − β γˣ (Section 8.3), the posterior | — (StatsPAI has no Bayesian nonlinear regression) | — |
# | the same curve by least squares (the posterior mode under the book's flat priors) | `sp.nls("Y ~ {a} - {b}*{g}^x")` | `nl (Y = {a} - {b}*{g}^x)` |
#
# **Not covered.** The posterior of the growth curve (priors α, β ~ N(0,
# 10⁶), γ ~ U(0.5, 1), τ ~ gamma(0.001, 0.001)); the jaw-growth model with
# a multivariate normal outcome (Section 8.4); the WinBUGS run controls
# (over-relaxation, CODA files).
#
# Original code for this chapter: [`chapter8.do`](original/bas/do/chapter8.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from bas_data import read
from basfit import scalars

dug = read("dudongs")
print(dug.describe())

# %% [markdown]
# ## Section 8.3 — dugongs: nonlinear least squares
#
# 27 dugongs, length `Y` and age `x`. Starting values a = 1, b = 1,
# g = 0.9 (the book's initial values). Stata:
# `nl (Y = {a} - {b}*{g}^x), initial(a 1 b 1 g 0.9)`. The estimates and
# their standard errors are compared as scalars.

# %%
fit = sp.nls("Y ~ {a} - {b}*{g}^x", data=dug, start={"a": 1, "b": 1, "g": 0.9})
print(fit.summary())
b = pd.Series(fit.params, dtype=float)
se = pd.Series(fit.std_errors, dtype=float)
sec8_3_nls = scalars(**{k: b[k] for k in ["a", "b", "g"]},
                     **{f"se_{k}": se[k] for k in ["a", "b", "g"]})
rss = float(((dug["Y"] - (b["a"] - b["b"] * b["g"] ** dug["x"])) ** 2).sum())
sec8_3_rss = scalars(rss=rss)
print(sec8_3_nls, sec8_3_rss, sep="\n")
