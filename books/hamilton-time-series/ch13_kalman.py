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
# # Chapter 13 — The Kalman filter
#
# Hamilton, *Time Series Analysis* (1994), Chapter 13: the maximum
# likelihood estimate of a common-factor model of U.S. income and
# consumption growth (pp. 376–381) with its smoothed common factor, and the
# Kalman filter of an MA(1) written in state-space form (pp. 375, 382), as
# RcompHam94's `p376.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch13.do`](stata/ch13.do).
#
# | R (RcompHam94) | StatsPAI | Stata |
# |---|---|---|
# | `kalman(H, R, F, x, A, y, Q, xi.1.0, P.1.0)` [13.2.15]–[13.2.21], [13.4.1] | `sp.kalman_filter(y, F, G, Q, R, A, x0, P0)` | the same recursion in Mata |
# | `optim(par=THETA, fn=objective)` on the Kalman likelihood | `sp.statespace(Y, build, start)` | `sspace (fc L.fc, state noconstant) ... (ygr fc e1, noconstant) ...` |
# | smoother [13.6.11]–[13.6.20] | `fit.filter.smoothed_state` | `predict, states smethod(smooth)` |
#
# **The model.** With ΔlnY and ΔlnC demeaned (1947Q2–1989Q3, T = 170),
# y_it = g_i c_t + s_it + r_i e_it, where the common factor c_t and the two
# idiosyncratic terms s_it are AR(1) states with variances σ²_c, σ²_1, σ²_2,
# and the initial state has the stationary covariance (p. 381). As
# `p376.R` writes it the model has two problems: g_i and σ_c enter only as
# g_i σ_c, so one of them must be fixed, and the maximum of the likelihood
# puts the measurement errors at r_i = 0 (Stata: var(e) = 1.8e-17). So the
# model is compared with σ²_c = 1 and without measurement error, which has
# the same maximum (log likelihood 1127.3963); the maximum of the book's own
# ten-parameter model is compared as a number.
#
# **Scale.** The growth rates are of the order 0.01, so the variances are of
# the order 1e-5. `sp.statespace` reaches the maximum in these units, but
# its numerical Hessian (step 1e-4 · max(|θ|, 1)) steps over zero in the
# variances and the standard errors come out NaN (shown below, not compared:
# a NaN cannot be checked against Stata). Fitted
# to the growth rates in percent (×100), the same model converges and its
# standard errors are right; the estimates and standard errors are then
# converted back (loadings ÷ 100, variances ÷ 10⁴), which is exact.
#
# **Not covered.** The FKF package comparison of `p376.R` (the same filter)
# and the plot of the standardised series and factor.
#
# Original code for this chapter:
# [`p376.R`](original/RcompHam94/demo/p376.R), explained in
# [`p376.H`](original/RcompHam94/doc/p376.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import Fit, scalars, vector

ci = read("coninc")
ygr = np.diff(np.log(ci.GYD82.to_numpy()))
cgr = np.diff(np.log(ci.GC82.to_numpy()))
Y = np.column_stack([ygr - ygr.mean(), cgr - cgr.mean()])
NAMES = ["phic", "phi1", "phi2", "g1", "g2", "var_s1", "var_s2"]


def build(th):
    """sigma2_c = 1, no measurement error; th = (phic, phi1, phi2, g1, g2, var_s1, var_s2)."""
    phic, phi1, phi2, g1, g2, v1, v2 = th
    return {"F": np.diag([phic, phi1, phi2]), "Q": np.diag([1.0, v1, v2]),
            "G": np.array([[g1, 1.0, 0.0], [g2, 0.0, 1.0]]), "R": np.zeros((2, 2))}


# %% [markdown]
# ## Maximum likelihood of the common-factor model (pp. 376–381)
#
# ```r
# THETA <- c("phic"=.9, "phi1"=.9, "phi2"=.9, "g1"=.5, "g2"=.5, "sigc"=.05^.5, "sig11"=.05^.5, "sig22"=.05^.5, ...)
# optimizer.results <- optim(par=THETA, fn=objective, gr=NULL, y=y)
# ```
#
# Stata: `constraint [ygr]e1 = 1`, `[cgr]e2 = 1`, `[/state]var(fc) = 1`;
# `sspace (fc L.fc, state noconstant) (e1 L.e1, state noconstant) (e2 L.e2, state noconstant) (ygr fc e1, noconstant noerror) (cgr fc e2, noconstant noerror), covstate(diagonal) constraints(1 2 3)`

# %%
scale = np.array([1, 1, 1, 100, 100, 1e4, 1e4])
fit = sp.statespace(100 * Y, build, [0.5, -0.2, -0.4, 0.5, 0.5, 0.9, 0.26], param_names=NAMES)
ex13_376_mle = Fit(pd.Series(fit.params.to_numpy() / scale, index=NAMES),
                   pd.Series(fit.se.to_numpy() / scale, index=NAMES), nobs=len(Y))
ex13_376_ll = fit.loglik + Y.size * np.log(100)        # the likelihood of the data in their own units
print(fit.summary())
print(ex13_376_mle, ex13_376_ll)

# %% [markdown]
# The same fit to the growth rates as they are: the estimates agree with
# Stata's to about 1e-6 and the log likelihood is the same, but
# `sp.statespace` reports a Hessian that is not positive definite,
# `Converged: False`, and NaN standard errors (see the notes on StatsPAI).

# %%
raw = sp.statespace(Y, build, [0.5, -0.2, -0.4, 0.005, 0.005, 9e-5, 2.6e-5], param_names=NAMES)
print(raw.summary())

# %% [markdown]
# ## The maximum of the book's ten-parameter model
#
# The book's parametrisation (`p376.R`): Q = diag(σ_c², σ_11², σ_22²),
# R = diag(r_11², r_22²), g₁ and g₂ free, from the book's starting values,
# by Nelder–Mead as `optim` does. Its maximum is that of the model above.


# %%
def build_book(th):
    phic, phi1, phi2, g1, g2, sc, s1, s2, r1, r2 = th
    return {"F": np.diag([phic, phi1, phi2]), "Q": np.diag([sc ** 2, s1 ** 2, s2 ** 2]),
            "G": np.array([[g1, 1.0, 0.0], [g2, 0.0, 1.0]]), "R": np.diag([r1 ** 2, r2 ** 2])}


start = [0.9, 0.9, 0.9, 0.5, 0.5, 0.05 ** 0.5 / 100, 0.05 ** 0.5 / 100, 0.05 ** 0.5 / 100,
         ygr.std(ddof=1), cgr.std(ddof=1)]
book = sp.statespace(Y, build_book, start, method="nelder-mead")
ex13_376_ll_book = book.loglik
print(book.loglik, (book.params.to_numpy()[[3, 4]] * book.params.to_numpy()[5]).round(6))

# %% [markdown]
# ## The smoothed common factor (p. 381)
#
# ```r
# smoothed.data <- kalman(...)$xi.t.T[1,]
# ```
#
# Stata: `predict fcs, states smethod(smooth) equation(fc)`

# %%
ex13_376_smooth = vector("t", fit.filter.smoothed_state[:, 0])
print(np.round(fit.filter.smoothed_state[:8, 0], 4))

# %% [markdown]
# ## The Kalman filter of an MA(1) in state-space form (pp. 375, 382)
#
# y_t = 0.5 + ε_t + 0.8 ε_{t−1}, σ² = 2: the state is (ε_t, ε_{t−1}),
# F = [[0, 0], [1, 0]], Q = diag(2, 0), H′ = (1, 0.8), R = 0, and the
# observations are 1, 0.5, 1.5, 2.5, 3.5. The filtered states ξ̂_{t|t}:
#
# ```r
# myResults <- kalman(params$H, params$R, params$F, params$x, params$A, params$y, params$Q, params$xi.1.0, params$P.1.0)
# print(myResults$xi.t.t)
# ```
#
# Stata has no command that runs a filter with every parameter fixed
# (`sspace` with all parameters constrained stops), so the reference is the
# recursion [13.2.15]–[13.2.21] written in Mata.

# %%
F = np.array([[0.0, 0.0], [1.0, 0.0]])
Q = np.diag([2.0, 0.0])
kf = sp.kalman_filter(np.array([1.0, 0.5, 1.5, 2.5, 3.5]), F=F, G=np.array([1.0, 0.8]), Q=Q, R=0.0, A=0.5,
                      init="stationary")
ex13_382_filter = vector("x", kf.filtered_state.ravel())
ex13_382_ll = kf.loglik
print(kf.filtered_state, kf.loglik)
