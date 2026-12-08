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
# # Chapter 19 — Time-varying volatility
#
# Chan, Koop, Poirier and Tobias, *Bayesian Econometric Methods* (2nd ed.,
# 2019), Chapter 19, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch19.do`](stata/ch19.do).
#
# | Book (Matlab) | StatsPAI | Stata |
# |---|---|---|
# | ARCH(4) for NYSE returns, ML anchor for `ARCH.m` | `sp.garch(y, p=0, q=4)` | `arch y, arch(1/4)` |
# | GARCH(1,1), ML anchor for `GARCH.m` | `sp.garch(y, p=1, q=1)` | `arch y, arch(1) garch(1)` |
#
# **How the numbers compare with the book's.** The NYSE returns are the
# book's (`nyse.txt`, in percent). The book samples the ARCH and GARCH
# posteriors by Metropolis–Hastings; Stata's `bayes:` does not support
# `arch`, so the maximum-likelihood fits are compared. Stata is run with
# Newton–Raphson to a tight tolerance and observed-information standard
# errors (`vce(oim)`), StatsPAI's default; both start the variance
# recursion from the mean squared residual.
#
# **Not covered.** The stochastic volatility model of 19.1 (`sp.stochvol`
# runs, but Stata has no counterpart), the UC-SV and SV-in-mean models of
# 19.2 and the Bayesian ARCH/GARCH of 19.4–19.5 (no StatsPAI function).
#
# Original code for this chapter: [`ARCH.m`](original/ch19/code_for_exercise_4/ARCH.m), [`GARCH.m`](original/ch19/code_for_exercise_5/GARCH.m)
# ([all of Chapter 19](original/ch19/); [sources and licence](original/README.md)).

# %%
import statspai as sp
from bem_data import table
from ckfit import Est

y = table("nyse")["y"]


def as_stata(res):
    """Rename to Stata's arch names: y:_cons, ARCH:L<k>.arch, ARCH:L<k>.garch, ARCH:_cons."""
    def nm(t):
        if t == "mu":
            return "y:_cons"
        if t == "omega":
            return "ARCH:_cons"
        kind, k = t.rstrip("]").split("[")
        lag = "L" if k == "1" else f"L{k}"
        return f"ARCH:{lag}." + ("arch" if kind == "alpha" else "garch")
    return Est(res.params.rename(nm), res.std_errors.rename(nm), nobs=len(y))


# %% [markdown]
# ## Exercise 19.4 — ARCH(4) (ML)

# %%
ex19_4_mle = as_stata(sp.garch(y, p=0, q=4))
print(ex19_4_mle)

# %% [markdown]
# ## Exercise 19.5 — GARCH(1,1) (ML)

# %%
ex19_5_mle = as_stata(sp.garch(y, p=1, q=1))
print(ex19_5_mle)
