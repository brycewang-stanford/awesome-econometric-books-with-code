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
# # Chapter 6 — Analytical value-at-risk for options and bonds
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 6, with
# Python. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (book) | Python | Stata |
# |---|---|---|
# | `bs(X, P, r, sigma, T)` (Listing 6.1) | `frffit.bs`, the same formulas with `scipy.stats.norm` | `normal()`, `normalden()` |
#
# StatsPAI has no option-pricing function; the Black–Scholes price and
# Greeks are closed forms.
#
# Original code for this chapter: [`ch06.R`](original/ch06.R)
# ([sources and licence](original/README.md)).

# %%
from frffit import bs, scalars

# %% [markdown]
# ## Listing 6.3 — Black–Scholes price and Greeks
#
# ```r
# f = bs(X = 90, P = 100, r = 0.05, sigma = 0.2, T = 0.5); print(f)
# ```

# %%
f = bs(X=90, P=100, r=0.05, sigma=0.2, T=0.5)
ex6_3 = scalars(**{k: float(v) for k, v in f.items()})
print(ex6_3)
