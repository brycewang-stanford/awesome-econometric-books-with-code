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
# # Chapter 10 — Numerical Optimization: Newton–Raphson by hand
#
# Cameron and Trivedi, *Microeconometrics: Methods and Applications*
# (2005), Section 10.2.4 (`mma10p1gradient.do`); Stata reference run
# [`stata/ch10.do`](stata/ch10.do).
#
# The objective is $Q(b) = \bar y e^b - e^{2b}/2$ with $\bar y = 2$, the
# Poisson-like problem of the book's Table 10.1. The gradient is
# $g = (\bar y - e^b)e^b$ and the iteration is $b_{s+1} = b_s + e^{-2b_s} g_s$
# (the inverse of minus the expected Hessian). This is arithmetic, not a
# StatsPAI call; every StatsPAI estimator runs a Newton-type iteration of
# this kind internally.
#
# Original code for this chapter:
# [`mma10p1gradient.do`](original/mma10p1gradient.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from mmafit import scalars

ymean, b = 2.0, 0.0
rows = []
for j in range(1, 7):
    g = (ymean - np.exp(b)) * np.exp(b)
    Q = ymean * np.exp(b) - 0.5 * np.exp(b) ** 2
    globals()[f"sec10_2_iter{j}"] = scalars(b=b, g=g, Q=Q)
    rows.append((j, b, g, Q))
    b = b + np.exp(-2 * b) * g
print(pd.DataFrame(rows, columns=["iteration", "b", "gradient", "Q(b)"]).set_index("iteration"))
print("converges to ln(2) =", np.log(2))
