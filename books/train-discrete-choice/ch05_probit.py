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
# # Chapter 5 — Probit (Exercise 4: mode choice, multinomial probit)
#
# Kenneth Train, *Discrete Choice Methods with Simulation* (2nd ed., 2009),
# Chapter 5, through Train's Exercise 4 as written up in R by Train and
# Croissant (package mlogit), re-run with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI); Stata
# reference: [`stata/ch05.do`](stata/ch05.do).
#
# | R (mlogit) | StatsPAI | Stata |
# |---|---|---|
# | `mlogit(choice ~ cost + time, Mo, probit = TRUE, R = 100, seed = 20)` (GHK) | `sp.mprobit(x=["cost", "time"], base="bus")` (numerical integration) | `cmmprobit chosen cost time, basealternative(bus)` (simulation) |
# | `L1 %*% t(L1)` | `model_info["covariance"]` | `estat covariance` |
# | `fitted(p1, outcome = FALSE)`, `predict(p1, newdata)` | `model_info["probabilities"]`, `.predict(newdata=...)` | `predict` |
#
# The data are `Mode`: 453 commuters choosing among car alone, carpool,
# bus and rail, with the `cost` and `time` of each mode. The model has
# alternative-specific constants (bus is the base) and an unrestricted
# covariance of the error differences.
#
# **Normalisation.** The scale of a probit is fixed by one variance. R's
# mlogit fixes the first element of the Cholesky factor of the
# differenced covariance at 1; StatsPAI and Stata's `cmmprobit` fix the
# variance of the difference of the scale alternative (car) at 2. The
# coefficients therefore differ from the book's by the factor √2 (and by
# R's simulation error: the book shows that seed 21 moves them), and the
# covariance parameters are on another scale.
#
# **How StatsPAI and Stata differ here.** `sp.mprobit` integrates the
# choice probabilities numerically (quadrature; 40 instead of 20 points
# per dimension move the log likelihood by 3e-7); `cmmprobit` simulates
# them, so its estimates carry simulation error. The covariance parameters are weakly
# identified (the book's point in re-running with a second seed), and the
# simulated likelihood is too flat for Stata's convergence criteria: from
# its default start, with 2,000 Hammersley points, `cmmprobit` reaches a
# log likelihood of −348.146 within a few iterations and then only "backs
# up". The reference is that run, stopped after 40 iterations. The cost
# and time coefficients, the shares and the log likelihood agree closely;
# the covariance parameters only roughly (see the notes at the end).
#
# **Not covered:** Exercise 4(b), the same model with seed 21 (it shows R's
# simulation error; `sp.mprobit` does not simulate).
#
# Original code for this chapter: [`e4.mprobit.R`](original/mlogit/inst/doc/e4.mprobit.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from dcm_data import read
from dcfit import scalars, shares, to_long

mode = read("Mode")
mode["id"] = np.arange(1, len(mode) + 1)
Mo = to_long(mode, ["cost", "time"], case="id", choice="choice")
print(Mo.shape)

# %% [markdown]
# ## Exercise 4(a) — multinomial probit with an unrestricted covariance
#
# `cmmprobit chosen cost time, basealternative(bus)`: the cost and time
# coefficients are negative and significant. The covariance parameters
# (`lnl2_2`, `lnl3_3`, `l2_1`, `l3_1`, `l3_2`, the Cholesky factor of the
# differenced covariance as `cmmprobit` names it) have large standard
# errors.

# %%
ex5_1 = sp.mprobit(Mo, y="chosen", x=["cost", "time"], chid="id", alt="alt", base="bus")
print(ex5_1.params, ex5_1.std_errors, sep="\n")
ex5_1_ll = ex5_1.model_info["log_likelihood"]
print(ex5_1_ll)

# %% [markdown]
# The covariance of the error differences (with bus), `L L'`:
# `estat covariance`.

# %%
V = ex5_1.model_info["covariance"]
print(V)
ex5_1_cov = scalars(**{f"v_{r}_{c}": V.loc[r, c] for i, r in enumerate(V.index)
                       for c in V.columns[: i + 1]})

# %% [markdown]
# ## Exercise 4(c) — predicted and actual shares
#
# The mean predicted probabilities and the observed shares: close, but
# unlike a logit with constants a probit does not reproduce them exactly.

# %%
P = ex5_1.model_info["probabilities"]
ex5_3_share = scalars(**P.mean().to_dict())
print(ex5_3_share.params, Mo.groupby("alt")["chosen"].mean(), sep="\n")

# %% [markdown]
# ## Exercise 4(d) — the shares when the car's cost doubles
#
# ```r
# Mo2$cost[Mo2$id2 == 'car'] <- Mo2$cost[Mo2$id2 == 'car'] * 2
# newShares <- apply(predict(p1, newdata = Mo2, shape = "wide"), 2, mean)
# ```
#
# The estimates of 4(a) held, the probabilities on the changed data:
# `.predict(newdata=...)`; Stata: `replace cost = 2*cost if alt == "car"`,
# then `predict` after `cmmprobit`.

# %%
Mo2 = Mo.copy()
Mo2.loc[Mo2["alt"] == "car", "cost"] *= 2
P2 = ex5_1.predict(newdata=Mo2)
ex5_4_share = scalars(**P2.mean().to_dict())
pd.DataFrame({"original": Mo.groupby("alt")["chosen"].mean(), "new": P2.mean(),
              "change %": (100 * (P2.mean() / Mo.groupby("alt")["chosen"].mean() - 1)).round()})

# %%
PARITY_NOTES = {
    "ex5_1": "cmmprobit simulates the probabilities (2,000 Hammersley points) and "
             "did not meet its convergence criteria (40 iterations, the likelihood "
             "only backs up); sp.mprobit integrates them numerically. The weakly "
             "identified covariance parameters carry Stata's simulation error. "
             "Not a StatsPAI difference: the coefficients agree to 6e-2 (cost, time "
             "and the constants to 3e-3), the log likelihoods to 2.5e-5; Stata's "
             "Hessian is singular where it stops (no standard error for lnl3_3), "
             "so its standard errors are not usable (cost .0919 against .1024).",
    "ex5_3_share": "mean predicted probabilities: Stata's simulation error (3e-4).",
    "ex5_4_share": "mean predicted probabilities after the car's cost doubles, at the estimates of ex5_1: Stata's simulation error and its unconverged estimates (1.4e-3).",
    "ex5_1_cov": "the covariance of the error differences, from the covariance "
                 "parameters of ex5_1: Stata's simulation error.",
}
