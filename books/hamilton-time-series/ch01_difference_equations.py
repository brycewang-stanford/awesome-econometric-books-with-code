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
# # Chapter 1 — Difference equations: dynamic multipliers
#
# Hamilton, *Time Series Analysis* (1994), Chapter 1 (Figures 1.1–1.4,
# pp. 4, 5 and 15): the dynamic multipliers ∂y_{t+j}/∂w_t of first- and
# second-order difference equations, as RcompHam94's `p4.R`, `p5.R` and
# `p15.R` compute them by running the recursion on a unit impulse, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch01.do`](stata/ch01.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `y[j] <- phi * y[j-1] + w[j]` with a unit impulse in `w` | `sp.arma_to_ma(ar=phi, lag_max=18)` (the ψ-weights φʲ) | `arima` with the AR coefficients fixed by `constraint`, then `irf` ([`stata/parmaw.ado`](stata/parmaw.ado)) |
# | the same with a permanent change in `w` (p. 5) | cumulated ψ-weights 1 + ψ₁ + … + ψⱼ | cumulated `irf` ψ-weights (`parmaw …, what(cpsi)`) |
# | second order: `y[j] <- phi1 * y[j-1] + phi2 * y[j-2] + w[j]` (p. 15) | `sp.arma_to_ma(ar=[phi1, phi2], lag_max=17)` | `parmaw` |
#
# **The book's numbers.** The recursion of a difference equation with a unit
# impulse at t gives y_{t+j} = ψⱼ, the ψ-weights of the AR polynomial; with a
# unit step from t on it gives their running sum. The R scripts print and
# plot them for j = 0, …, 18; ψ₀ = 1 is not compared. The explosive cases
# φ = ±1.1 have the same ψ-weights φʲ; Stata fits its dummy model with a
# diffuse prior there.
#
# **Not covered.** The plots.
#
# Original code for this chapter:
# [`p4.R`](original/RcompHam94/demo/p4.R),
# [`p5.R`](original/RcompHam94/demo/p5.R),
# [`p15.R`](original/RcompHam94/demo/p15.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from hamfit import vector

# %% [markdown]
# ## First-order difference equations, Figure 1.1 (p. 4)
#
# ```r
# T <- 20
# w <- 1*(1:T == 2)
# phis <- c(.8,-.8,1.1,-1.1)
# for ( j in 2:T ) y[j,] <- phis * y[j-1,] + w[j]
# print( y[2:T,1] )
# ```
#
# Stata: `parmaw ex1_4_phi08, ar(.8) lags(18) what(psi)` and the like

# %%
ex1_4_phi08 = vector("psi", sp.arma_to_ma(ar=0.8, lag_max=18))
ex1_4_phim08 = vector("psi", sp.arma_to_ma(ar=-0.8, lag_max=18))
ex1_4_phi11 = vector("psi", sp.arma_to_ma(ar=1.1, lag_max=18))
ex1_4_phim11 = vector("psi", sp.arma_to_ma(ar=-1.1, lag_max=18))
print(ex1_4_phi08.params.round(4).to_numpy())

# %% [markdown]
# ## A transitory and a permanent change in w, Figure 1.2 (p. 5)
#
# ```r
# phi <- .8
# w <- 1*cbind( 1:T == 6, 1:T >= 6 )
# for ( j in 6:T ) y[j,] <- phi * y[j-1,] + w[j,]
# ```
#
# The transitory change is the impulse of p. 4 (ψⱼ = 0.8ʲ); the permanent
# one adds them up, for j = 1, …, 14.
#
# Stata: `parmaw ex1_5_transitory, ar(.8) lags(14) what(psi)`; `what(cpsi)`

# %%
psi5 = np.asarray(sp.arma_to_ma(ar=0.8, lag_max=14))
ex1_5_transitory = vector("psi", psi5)
ex1_5_permanent = vector("cpsi", 1 + np.cumsum(psi5))
print(ex1_5_permanent.params.round(4).to_numpy())

# %% [markdown]
# ## Second-order difference equations, Figure 1.4 (p. 15)
#
# ```r
# w <- 1*(1:20 == 3)
# phi <- array( c(.6,.2, .5,-.8), c(2,2) )
# for ( j in 3:T ) y[j,] <- apply(X=phi * y[(j-1):(j-2),], MARGIN=2, FUN=sum) + w[j]
# ```
#
# Stata: `parmaw ex1_15_a, ar(.6 .2) lags(17) what(psi)`; `ar(.5 -.8)`

# %%
ex1_15_a = vector("psi", sp.arma_to_ma(ar=[0.6, 0.2], lag_max=17))
ex1_15_b = vector("psi", sp.arma_to_ma(ar=[0.5, -0.8], lag_max=17))
print(ex1_15_a.params.round(4).to_numpy(), ex1_15_b.params.round(4).to_numpy(), sep="\n")
