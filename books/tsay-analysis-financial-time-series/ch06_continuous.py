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
# # Chapter 6 — Continuous-time models and their applications
#
# Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010), Chapter 6,
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Book | StatsPAI | Stata |
# |---|---|---|
# | sample mean and standard deviation of the log returns | `sp.sumstats` | `summarize, detail` |
#
# **The example (Section 6.7, estimation of μ and σ).** Under geometric
# Brownian motion the log returns over intervals of length Δ (in years) are
# i.i.d. N((μ − σ²/2)Δ, σ²Δ). With the sample mean r̄ and standard deviation
# s of the daily log returns of IBM in 1998 (252 trading days,
# `d-ibmy98.txt`) and Δ = 1/252: σ̂ = s/√Δ and μ̂ = r̄/Δ + σ̂²/2 (terms `vol` and `drift`).
#
# **Not covered.** The rest of the chapter is theory (stochastic integrals,
# Itô's lemma, the Black–Scholes formula, jump diffusions); the option
# prices of its examples are closed-form arithmetic, not estimation.
#
# Chapter 6 has no estimation code on the book's page; `kou.f` (Kou's jump
# diffusion) is in [`original/`](original/kou.f)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from af_data import read
from affit import scalars, summ

PARITY_NOTES = {}

# %%
d = read("d-ibmy98")
sec6_7_ibm_moments = summ(d, ["rtn"])
rbar, s = d.rtn.mean(), d.rtn.std()
delta = 1 / 252
sigma = s / np.sqrt(delta)
sec6_7_ibm_gbm = scalars(vol=sigma, drift=rbar / delta + sigma ** 2 / 2)
print(sec6_7_ibm_moments, sec6_7_ibm_gbm, sep="\n\n")
