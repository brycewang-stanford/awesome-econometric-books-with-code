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
# # Chapter 20 — Full-information maximum likelihood analysis of cointegrated systems
#
# Hamilton, *Time Series Analysis* (1994), Chapter 20: Johansen's test of the
# cointegration rank of Italian and U.S. prices and the lira–dollar rate, the
# estimated cointegrating vector and likelihood-ratio tests of restrictions
# on it (pp. 647–651), as RcompHam94's `p647.R` computes them, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch20.do`](stata/ch20.do).
#
# | R (RcompHam94, urca) | StatsPAI | Stata |
# |---|---|---|
# | auxiliary regressions + `eigen(...)` [20.2.6]–[20.2.9]; `ca.jo(y, type="eigen", ecdet="none", K=12)` | `sp.johansen(d, vars, lags=11, trend="c", test="maxeig")` | `vecrank p ner pstar, lags(12) trend(constant) max` |
# | first eigenvector, normalised on p | `sp.vec(d, vars, lags=11, rank=1, trend="c").beta` | `vec p ner pstar, lags(12) rank(1)` |
# | LR test of β = Dφ, D = [e₁ e₃] (ner excluded) [20.3.8] | `sp.johansen_lrtest(..., beta=D)` | `vec ..., bconstraints()` (`e(chi2_res)`) |
# | LR test of β = (1, −1, −1)′ (PPP) | `sp.johansen_lrtest(..., beta_known=b)` | log likelihood of the restricted VECM, `var D.p D.ner D.pstar, lags(1/11) exog(L.ec)` |
#
# **Lags.** `ca.jo(K=12)` and Stata's `lags(12)` count lags of the levels;
# `sp.johansen`, `sp.vec` and `sp.johansen_lrtest` count lagged
# differences, so they get `lags=11`. With `lags=12` StatsPAI fits a
# different model (one more lagged difference, T = 188).
#
# **The book's numbers.** The data run 1973:2–1989:10 (201 months), each
# series in 100 × log relative to February 1973; T = 189 after the lags. The
# eigenvalues 0.1105, 0.0560, 0.0304 and the statistics
# T log(1 − λ) = −22.12, −10.90, −5.83 are the book's (pp. 649–650).
#
# **Not covered.** The rescaled eigenvector ã₁ = â₁ / (â₁′Σ̂_VV â₁)^½ (a
# normalisation of the same vector) and the product-moment matrices Σ̂_UU,
# Σ̂_VV, Σ̂_UV that `p647.R` prints, which StatsPAI does not return.
#
# Original code for this chapter:
# [`p647.R`](original/RcompHam94/demo/p647.R), explained in
# [`p647.H`](original/RcompHam94/doc/p647.H)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from ham_data import read
from hamfit import Fit, scalars, vector, window

s = window(read("ppp"), 1973 + 1 / 12, 1989 + 9 / 12)
first = s.iloc[0]
d = pd.DataFrame({
    "p": 100 * np.log(s.PZUNEW / first.PZUNEW).to_numpy(),
    "ner": -100 * np.log(s.EXRITL / first.EXRITL).to_numpy(),
    "pstar": 100 * np.log(s.PC6IT / first.PC6IT).to_numpy(),
})
VARS = ["p", "ner", "pstar"]

# %% [markdown]
# ## Johansen's eigenvalues and the maximum-eigenvalue and trace statistics (pp. 647–650)
#
# ```r
# lambda <- eigen(solve(SigmaVV) %*% t(SigmaUV) %*% solve(SigmaUU) %*% SigmaUV)$values
# ca.jo(y, type="eigen", ecdet="none", K=12, spec="transitory")
# ```
#
# Stata: `vecrank p ner pstar, lags(12) trend(constant) max` (`e(lambda)`, `e(max)`, `e(trace)`)

# %%
jmax = sp.johansen(d, VARS, lags=11, trend="c", test="maxeig")
jtrace = sp.johansen(d, VARS, lags=11, trend="c", test="trace")
ex20_647_eig = vector("lambda", jmax.eigenvalues)
ex20_647_max = vector("max", jmax.test_stats, start=0)
ex20_647_trace = vector("trace", jtrace.test_stats, start=0)
ex20_647_T = float(jmax.n_used)
print(jmax.summary())
print(jtrace.summary())

# %% [markdown]
# ## The cointegrating vector normalised on p
#
# ```r
# ahat1.normal <- ahat1 / ahat1[[1]]
# ```
#
# Stata: `vec p ner pstar, lags(12) rank(1)` (`e(beta)`), and its log likelihood

# %%
vec1 = sp.vec(d, VARS, lags=11, rank=1, trend="c")
b = vec1.beta["_ce1"]
ex20_647_beta = scalars(ner=b["ner"], pstar=b["pstar"], ll=vec1.log_likelihood)
print(vec1.beta.T, vec1.log_likelihood)

# %% [markdown]
# ## LR test that the exchange rate does not enter the cointegrating relation, β = Dφ with D = [e₁ e₃]
#
# ```r
# D = cbind(c(1, 0, 0), c(0, 0, 1)); ... LRT <- -T*sum(log(1-lambda[1:h])) + T*sum(log(1-lambda.tilde[1:h]))
# ```
#
# Stata: `constraint 1 [_ce1]p = 1`; `constraint 2 [_ce1]ner = 0`; `vec p ner pstar, lags(12) rank(1) bconstraints(1 2)`

# %%
lr_d = sp.johansen_lrtest(d, VARS, rank=1, lags=11, trend="c", beta=np.array([[1, 0], [0, 0], [0, 1]]))
ex20_647_lr_ner = lr_d.statistic
ex20_647_lr_ner_beta = float(lr_d.beta.loc["pstar", "_ce1"])
print(lr_d.summary())

# %% [markdown]
# ## LR test of purchasing power parity, β = (1, −1, −1)′
#
# ```r
# D = c(1, -1, -1) %o% 1; ... LRT
# ```
#
# Stata's `vec` cannot impose a fully known β (it needs a free
# parameter), so the restricted model is fitted directly: with the error
# correction term ec = p − ner − pstar known, the VECM is a VAR in the
# differences with `L.ec` as an exogenous regressor, and
# LR = 2 (ℓ_unrestricted − ℓ_restricted).

# %%
lr_b = sp.johansen_lrtest(d, VARS, rank=1, lags=11, trend="c", beta_known=np.array([[1.0], [-1.0], [-1.0]]))
ex20_647_lr_ppp = lr_b.statistic
print(lr_b.summary())
