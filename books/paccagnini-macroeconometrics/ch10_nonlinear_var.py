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
# # Chapter 10 — Nonlinearities: a threshold VAR against the linear VAR
#
# Paccagnini, *Macroeconometrics*, Chapter 10, the author's
# `Chapter10_empirical_examples_nonlinearities_corrected.py`, Approach 3
# (threshold VAR) and the linear benchmark: GDP growth, inflation and the
# funds rate, 1960Q1–2019Q4, two lags; the threshold variable is GDP growth
# lagged one quarter. Stata reference: [`stata/ch10.do`](stata/ch10.do).
#
# | Book (numpy) | StatsPAI | Stata |
# |---|---|---|
# | OLS VAR(2) | `sp.var(..., lags=2)` | `var ..., lags(1/2)` |
# | TVAR: grid of 100 thresholds between the 15th and 85th percentiles, least squares by regime | the book's grid search (numpy) | the same grid in Mata |
# | `model_ic` (Gaussian log likelihood, $\hat\Sigma = U'U/T$) | from the residuals | Mata |
#
# StatsPAI 1.48.0's `sp.tvar` is `tsDyn::TVAR`: it searches over the observed
# values of the threshold variable, not over the book's 100 equally spaced
# points, so the threshold search here is the book's own code; the
# comparison checks the grid, the regime split and the regime VARs.
#
# **Not ported.** Approach 1 (TVP-VAR with stochastic volatility, 3,000
# Gibbs draws) and Approach 2 (Markov-switching VAR, 5,000 Gibbs draws) are
# Bayesian samplers with no deterministic counterpart; Approach 4 (smooth
# transition VAR) is a nonlinear least-squares fit through a book-specific
# grid and optimiser, with no StatsPAI or Stata command for it; the
# 500-draw bootstrap $p$-value of the sup-LM test and the generalised
# impulse responses (1,000 simulated histories) are random.
#
# Original code for this chapter: [`Chapter_10/`](original/Chapter_10/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from pa_data import fred3
from pafit import scalars, eq_fit

pd.set_option("display.width", 160)
VARS = ["gdp_growth", "inflation", "fedfunds"]
f3 = fred3().dropna().reset_index(drop=True)
d = pd.DataFrame({"q": f3.q, "gdp_growth": 400 * np.log(f3.GDPC1).diff(),
                  "inflation": 400 * np.log(f3.GDPDEF).diff(), "fedfunds": f3.FEDFUNDS}).dropna()
d = d[(d.q >= 0) & (d.q <= 239)].reset_index(drop=True)
Y = d[VARS].to_numpy()
T_raw, N = Y.shape
LAGS = 2
print(T_raw, "quarters")

v = sp.var(d, VARS, lags=LAGS)
for e in VARS:
    globals()[f"ex10_1_var_{e}"] = eq_fit(v, e)

# %% [markdown]
# ## Threshold VAR

# %%
Yt = Y[LAGS:]
Xt = np.column_stack([Y[LAGS - l:T_raw - l] for l in range(1, LAGS + 1)] + [np.ones(T_raw - LAGS)])
T = len(Yt)
ystar = Y[LAGS - 1:T_raw - 1, 0]            # GDP growth at t-1
grid = np.linspace(np.percentile(ystar, 15), np.percentile(ystar, 85), 100)


def ssr(mask, y=Yt):
    B = np.linalg.lstsq(Xt[mask], y[mask], rcond=None)[0]
    r = y[mask] - Xt[mask] @ B
    return (r ** 2).sum(), B, r


sse = np.full(100, np.inf)
for i, tau in enumerate(grid):
    lo = ystar <= tau
    if lo.sum() >= 15 and (~lo).sum() >= 15:
        sse[i] = ssr(lo)[0] + ssr(~lo)[0]
best = int(sse.argmin())
tau = grid[best]
lo = ystar <= tau
_, B1, r1 = ssr(lo)
_, B2, r2 = ssr(~lo)
sse_lin, B_lin, r_lin = ssr(np.ones(T, bool))
lm = (sse_lin - sse[best]) / sse[best] * T


def ic(resid, k):
    S = resid.T @ resid / T
    ll = -T * N / 2 * np.log(2 * np.pi) - T / 2 * np.log(np.linalg.det(S)) - T / 2
    return -2 * ll + 2 * k, -2 * ll + np.log(T) * k


aic_l, bic_l = ic(r_lin, N * (N * LAGS + 1))
aic_t, bic_t = ic(np.vstack([r1, r2]), 2 * N * (N * LAGS + 1))
ex10_2_tvar = scalars(tau=tau, n_low=lo.sum(), grid_lo=grid[0], grid_hi=grid[-1], sse=sse[best], sse_lin=sse_lin,
                      sup_lm=lm, aic_lin=aic_l, bic_lin=bic_l, aic_tvar=aic_t, bic_tvar=bic_t)
for k, (B, tag) in enumerate(((B1, "low"), (B2, "high"))):
    globals()[f"ex10_3_{tag}"] = scalars(**{f"{e}_{j}": B[j, i] for i, e in enumerate(VARS) for j in range(B.shape[0])})
print(f"threshold {tau:.4f}%: {lo.sum()} low-growth and {(~lo).sum()} high-growth quarters; sup-LM {lm:.3f}")
print(pd.DataFrame({"AIC": [aic_l, aic_t], "BIC": [bic_l, bic_t]}, index=["linear VAR", "TVAR"]).round(1))
