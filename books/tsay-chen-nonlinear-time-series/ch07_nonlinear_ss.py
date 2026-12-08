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
# # Chapter 7 — Nonlinear state space models: hidden Markov models
#
# Tsay and Chen, *Nonlinear Time Series Analysis* (2018), Chapter 7
# (`rcommands_ch7.txt`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R (book) | StatsPAI | Stata |
# |---|---|---|
# | `dthmm(x, Pi, delta, "norm", pm)` + `BaumWelch` (HiddenMarkov) | `sp.mswitch(x, states=k, model="dr", switch_variance=True)` | `mswitch dr x, states(k) varswitch` |
# | `mmglm1(y, Pi, delta, gaussian, beta, X, sigma)` + `BaumWelch` | `sp.mswitch(y, switch=X, model="dr", switch_variance=True)` | `mswitch dr y, switch(X) varswitch` |
#
# A Gaussian hidden Markov model is a Markov-switching mean (or
# regression) with a switching variance. The states are listed by their
# standard deviation, smallest first, on both sides; each state has its
# mean (`cons_s<k>`) or regression coefficients, then come the standard
# deviations `sd_s<k>`, the transition probabilities `p<i><j>` and the log
# likelihood `ll`.
#
# **How the numbers compare with the book's.**
#
# - Two states for the S&P 500 returns: StatsPAI and Stata reach the same
#   maximum, log likelihood 949.645, higher than the book's 949.064 (its
#   Baum–Welch run stopped at another local maximum, with means -0.0034 and
#   0.0065 and standard deviations 0.0279 and 0.0124). StatsPAI and Stata
#   start the chain from its stationary distribution, as the book does with
#   `nonstat=FALSE`.
# - Three states: `sp.mswitch` reaches log likelihood 961.005, with three
#   transition probabilities on the boundary (the book's 961.04 is from
#   `nonstat=TRUE`, with an estimated initial distribution). Stata's
#   `mswitch` does not converge on this model (it stays "not concave" at
#   960.399 for thousands of iterations), so the three-state fit is shown
#   but not compared.
# - The likelihoods have local maxima: `sp.mswitch` tries several random
#   starting values and keeps the best.
#
# **Not covered.** Viterbi paths and smoothed state probabilities (plots);
# the hidden-Markov examples with simulated data (R's random numbers);
# the four-state model (transition probabilities on the boundary, as for
# three states); the particle filters of Chapter 8 (sequential Monte Carlo, no StatsPAI or
# Stata counterpart).
#
# Original code for this chapter:
# [`rcommands_ch7.txt`](original/rcommands_ch7.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from nts_data import read, sp500
from ntsfit import ms_fit

ret = sp500()["ret"].to_numpy(float)

# %% [markdown]
# ## 7.2 S&P 500 monthly returns: Gaussian HMMs with 2 and 3 states
#
# ```r
# temp <- dthmm(sp, Pi, delta, "norm", pm, nonstat=FALSE)
# out2 <- BaumWelch(temp); logLik(out2)        # 949.0639
# ```

# %%
hmm2 = sp.mswitch(ret, states=2, model="dr", switch_variance=True, starts=10, seed=1)
ex7_2_sp500_hmm2 = ms_fit(hmm2, ["const"])
print(ex7_2_sp500_hmm2)

# %%
hmm3 = sp.mswitch(ret, states=3, model="dr", switch_variance=True, starts=20, seed=1)
hmm3_table = ms_fit(hmm3, ["const"])   # not compared: Stata does not converge
print(hmm3_table)

# %% [markdown]
# ## 7.2 Fama–French regression with hidden Markov states
#
# ```r
# MyModel <- mmglm1(y, Pi, delta, glmfamily, beta, Xdesign, sigma=sd)
# out <- BaumWelch(MyModel, bwcontrol(posdiff=FALSE, maxiter=200))
# ```

# %%
ff = read("FF_example")
ff.columns = [c.lower().replace(".", "_") for c in ff.columns]
X = ["mkt_rf", "smb", "hml", "mom"]
hmmff = sp.mswitch(ff.y.to_numpy(), switch=ff[X].to_numpy(), model="dr", switch_variance=True,
                   starts=5, seed=1)
ex7_2_ff_hmm2 = ms_fit(hmmff, ["z1", "z2", "z3", "z4", "const"])
print(ex7_2_ff_hmm2)
