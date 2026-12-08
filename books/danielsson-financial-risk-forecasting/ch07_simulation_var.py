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
# # Chapter 7 — Simulation methods for VaR for options and bonds
#
# Daníelsson, *Financial Risk Forecasting* (Wiley, 2011), Chapter 7, with
# Python. Stata reference: [`stata/ch07.do`](stata/ch07.do).
#
# | R (book) | Python | Stata |
# |---|---|---|
# | `set.seed()`, `rnorm`, `MASS::mvrnorm` | `frf_data.draws()` (NumPy, fixed seeds) | the same draws, read from `<cache>/sim/*.dta` |
# | `bs(...)` (Listing 6.1) | `frffit.bs` | the same formulas with `normal()`, `normalden()` |
# | `sort(...)[p*S]` | `np.sort(...)[p*S - 1]` | `sort`, observation `p*S` |
#
# **The random numbers.** R's draws cannot be reproduced in Python. The
# draws are made once with NumPy (`frf_data.draws`, seeds 12 and 1 as in the
# book, but NumPy's generator) and Stata reads the same numbers, so the two
# sides compute the same simulation and are compared exactly. The book's own
# printed numbers differ from these by simulation noise. StatsPAI has no
# option-pricing or simulation-VaR function; these listings are NumPy.
#
# **Not covered.** Listings 7.1 and 7.3 (a plot and printing random numbers)
# and the density plots of Listings 7.9 and 7.15.
#
# Original code for this chapter: [`ch07.R`](original/ch07.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
from frf_data import draws
from frffit import bs, scalars, vec

# %% [markdown]
# ## Listing 7.5 — Price of a bond from the yield curve
#
# ```r
# yield = c(5.00, 5.69, 6.09, 6.38, 6.61, 6.79, 6.94, 7.07, 7.19, 7.30); T = length(yield)
# r = 0.07; Par = 10; coupon = r * Par; cc = rep(coupon, T); cc[T] = cc[T] + Par
# P = sum(cc/((1+yield/100)^(1:T)))
# ```

# %%
yld = np.array([5.00, 5.69, 6.09, 6.38, 6.61, 6.79, 6.94, 7.07, 7.19, 7.30])
T = len(yld)
cc = np.full(T, 0.07 * 10)
cc[-1] += 10
P = np.sum(cc / (1 + yld / 100) ** np.arange(1, T + 1))
ex7_5_bond = P
print(P)

# %% [markdown]
# ## Listings 7.7–7.9 — Simulated bond prices (S = 8 and S = 50 000)
#
# ```r
# set.seed(12); sigma = 1.5; S = 8; r = rnorm(S, 0, sigma)
# for (i in 1:S) ysim[,i] = yield + r[i]
# for (i in 1:S) SP[i] = sum(cc/((1+ysim[,i]/100)^(1:T))); SP = SP-(mean(SP) - P)
# S = 50000; r = rnorm(S, 0, sigma); ... the same
# ```


# %%
def bond_sim(r):
    ysim = yld[:, None] + r[None, :]
    sp_ = np.sum(cc[:, None] / (1 + ysim / 100) ** np.arange(1, T + 1)[:, None], axis=0)
    return sp_ - (sp_.mean() - P)


SP8 = bond_sim(draws("bond8")["r"].to_numpy())
ex7_9_bond_sim8 = vec("sp", SP8)
SP = bond_sim(draws("bond50000")["r"].to_numpy())
ex7_9_bond_sim = scalars(mean=SP.mean(), sd=SP.std(ddof=1), min=SP.min(), max=SP.max())
print(SP8, ex7_9_bond_sim, sep="\n")

# %% [markdown]
# ## Listings 7.11–7.13 — Black–Scholes price, analytical and simulated
#
# ```r
# P0 = 50; sigma = 0.2; r = 0.05; TT = 0.5; X = 40; f = bs(X = X, P = P0, r = r, sigma = sigma, T = TT)
# set.seed(12); S = 1e6; F = P0*exp(r*TT); ysim = rnorm(S,-0.5*sigma^2*TT,sigma*sqrt(TT))
# F = F*exp(ysim); SP = F-X; SP[SP<0] = 0; fsim = SP*exp(-r*TT); call_sim = mean(fsim)
# ```

# %%
P0, sigma, r, TT, X = 50, 0.2, 0.05, 0.5, 40
ex7_11_bs = scalars(**{k: float(v) for k, v in bs(X=X, P=P0, r=r, sigma=sigma, T=TT).items()})
F = P0 * np.exp(r * TT) * np.exp(draws("bs")["ysim"].to_numpy())
ex7_13_bs_sim = np.mean(np.maximum(F - X, 0) * np.exp(-r * TT))
print(ex7_11_bs, "simulated call:", ex7_13_bs_sim, sep="\n")

# %% [markdown]
# ## Listings 7.17–7.21 — Simulated VaR of a stock, an option and a portfolio
#
# ```r
# set.seed(1); S = 1e7; s2 = 0.01^2; p = 0.01; r = 0.05; P = 100
# ysim = rnorm(S,r/365-0.5*s2,sqrt(s2)); Psim = P*exp(ysim); q = sort(Psim-P); VaR1 = -q[p*S]
# TT = 0.25; X = 100; sigma = sqrt(s2*250); f = bs(X, P, r, sigma, TT)
# fsim = bs(X,Psim,r,sigma,TT-(1/365)); q = sort(fsim$Call-f$Call); VaR2 = -q[p*S]
# X1 = 100; X2 = 110; f1 = bs(X1, P, r, sigma, TT); f2 = bs(X2, P, r, sigma, TT)
# f2sim = bs(X2, Psim, r, sigma, TT-(1/365)); f1sim = bs(X1, Psim, r, sigma, TT-(1/365))
# q = sort(f1sim$Call + f2sim$Put + Psim-f1$Call - f2$Put-P); VaR3 = -q[p*S]
# ```

# %%
S, s2, p, r, P = 10 ** 7, 0.01 ** 2, 0.01, 0.05, 100
k = int(p * S) - 1
Psim = P * np.exp(draws("var")["ysim"].to_numpy())
ex7_17_var = -np.sort(Psim - P)[k]
TT, X = 0.25, 100
sigma = np.sqrt(s2 * 250)
f = bs(X, P, r, sigma, TT)
fsim = bs(X, Psim, r, sigma, TT - 1 / 365)
ex7_19_opt_var = -np.sort(fsim["Call"] - f["Call"])[k]
f1, f2 = bs(100, P, r, sigma, TT), bs(110, P, r, sigma, TT)
f1sim, f2sim = bs(100, Psim, r, sigma, TT - 1 / 365), bs(110, Psim, r, sigma, TT - 1 / 365)
ex7_21_port = -np.sort(f1sim["Call"] + f2sim["Put"] + Psim - f1["Call"] - f2["Put"] - P)[k]
del fsim, f1sim, f2sim
print(ex7_17_var, ex7_19_opt_var, ex7_21_port)

# %% [markdown]
# ## Listings 7.23–7.27 — Two assets, with and without an option
#
# ```r
# set.seed(12); mu = rep(r/365, 2); Sigma = matrix(c(0.01, 0.0005, 0.0005, 0.02),ncol=2)
# y = mvrnorm(S,mu,Sigma); P = c(100, 50); x = rep(1, 2); Port = P %*% x
# Psim = matrix(t(matrix(P,K,S)),ncol=K)*exp(y); PortSim = Psim %*% x
# q = sort(PortSim-Port[1,1]); VaR4 = -q[S*p]
# f = bs(X = P[2], P = P[2], r = r, sigma = sigma, T = TT)
# fsim = bs(X = P[2], P = Psim[,2], r = r, sigma = sigma, T = TT-(1/365))
# q = sort(fsim$Call + Psim[,1] - f$Call - P[1]); VaR5 = -q[p*S]
# ```

# %%
two = draws("two")
P2 = np.array([100.0, 50.0])
Psim2 = P2 * np.exp(two[["y1", "y2"]].to_numpy())
ex7_25_two_asset = -np.sort(Psim2.sum(axis=1) - P2.sum())[k]
f = bs(X=P2[1], P=P2[1], r=r, sigma=sigma, T=TT)
fsim = bs(X=P2[1], P=Psim2[:, 1], r=r, sigma=sigma, T=TT - 1 / 365)
ex7_27_two_asset_opt = -np.sort(fsim["Call"] + Psim2[:, 0] - f["Call"] - P2[0])[k]
print(ex7_25_two_asset, ex7_27_two_asset_opt)
