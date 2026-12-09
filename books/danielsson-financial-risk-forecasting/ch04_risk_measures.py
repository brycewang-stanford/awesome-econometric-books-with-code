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
# # Chapter 4 — Risk measures
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 4, with
# Python. Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | R (book) | Python | Stata |
# |---|---|---|
# | `-qnorm(p)`, `dnorm(qnorm(p))/p` | `scipy.stats.norm` | `invnormal()`, `normalden()` |
#
# VaR and ES of the standard normal at six probabilities. StatsPAI's VaR
# functions (`sp.value_at_risk`) work on a sample of returns; for a given
# distribution the numbers are closed forms.
#
# Original code for this chapter: [`ch04.R`](original/ch04.R)
# ([sources and licence](original/README.md)).

# %%
from scipy.stats import norm
from frffit import scalars

# %% [markdown]
# ## Listing 4.1 — VaR and ES of the standard normal
#
# ```r
# p = c(0.5,0.1,0.05,0.025,0.01,0.001); VaR = -qnorm(p); ES = dnorm(qnorm(p))/p
# ```

# %%
probs = {"50": 0.5, "10": 0.1, "5": 0.05, "2_5": 0.025, "1": 0.01, "0_1": 0.001}
vals = {}
for k, p in probs.items():
    vals[f"var{k}"] = -norm.ppf(p)
    vals[f"es{k}"] = norm.pdf(norm.ppf(p)) / p
ex4_1 = scalars(**vals)
print(ex4_1)
