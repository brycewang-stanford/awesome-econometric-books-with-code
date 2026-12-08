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
# # Chapter 20 — Serial correlation
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 20, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch20.do`](stata/ch20.do).
#
# Greene publishes no code for this chapter. The examples use the
# quarterly U.S. macro data (Table F5.2, 1950I–2000IV) and Bollerslev and
# Ghysels's daily DM/£ returns (F20.1); the ids number the examples of
# this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `estat dwatson`, `estat bgodfrey, lags(4)` | `sp.estat(r, "dwatson")`, `sp.estat(r, "bgodfrey", lags=4)` |
# | `prais y x`, `prais y x, corc twostep` | `sp.prais("y ~ x", data=df, method="prais"/"corc", twostep=...)` |
# | `newey y x, lag(4)` | `sp.regress(..., robust="hac", hac_lags=4, hac_small=True)` |
# | `arch y, arch(1) garch(1)` | `sp.garch(y, vce="oim")` |
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from gr_data import read
from grfit import named, scalars

# %% [markdown]
# ## 20.1 — A consumption function and its residual autocorrelation (Table F5.2)
#
# ln real consumption on ln real disposable income, 204 quarters; the
# Durbin–Watson statistic and the Breusch–Godfrey LM test with 4 lags.
# Stata: `regress lnC lnY`, `estat dwatson`, `estat bgodfrey, lags(4)`.

# %%
macro = read("F5.2")
macro["t"] = np.arange(1, len(macro) + 1)
macro["lnC"] = np.log(macro["REALCONS"])
macro["lnY"] = np.log(macro["REALDPI"])
sec20_1 = sp.regress("lnC ~ lnY", data=macro)
dw = sp.estat(sec20_1, "dwatson", print_results=False)
bg = sp.estat(sec20_1, "bgodfrey", lags=4, print_results=False)
sec20_1_tests = scalars(dw=dw["statistic"], bg4=bg["statistic"])
print(sec20_1_tests)

# %% [markdown]
# ## 20.2 — AR(1) disturbances: Prais–Winsten and Cochrane–Orcutt
#
# ρ from the regression of the residuals on their lag (Stata's default).
# Prais–Winsten is iterated to convergence (ρ = 0.94). Iterated
# Cochrane–Orcutt drives ρ to 1 here and does not converge in Stata, so
# both sides take the two-step version. Stata: `prais lnC lnY`,
# `prais lnC lnY, corc twostep`.

# %%
sec20_2_prais = sp.prais("lnC ~ lnY", data=macro, method="prais", time="t")
sec20_2_corc = sp.prais("lnC ~ lnY", data=macro, method="corc", time="t", twostep=True)
print(sec20_2_prais.params, sec20_2_corc.params, sep="\n\n")

# %% [markdown]
# ## 20.3 — Newey–West standard errors
#
# Bartlett kernel, 4 lags, with the n/(n − K) factor of Stata's `newey`.
# Stata: `newey lnC lnY, lag(4)`.

# %%
sec20_3 = sp.regress("lnC ~ lnY", data=macro, robust="hac", hac_lags=4, hac_small=True)
print(sec20_3.std_errors)

# %% [markdown]
# ## 20.4 — GARCH(1,1) for the DM/£ exchange rate (Table F20.1)
#
# 1,974 daily percentage changes; a constant mean and GARCH(1,1)
# variance, observed-information standard errors. Stata:
# `arch Y, arch(1) garch(1) technique(nr) ...`.

# %%
y = read("F20.1")["Y"].to_numpy()
g = sp.garch(y, vce="oim")
sec20_4 = named(g, {"mu": "Y__cons", "alpha[1]": "ARCH_L.arch", "beta[1]": "ARCH_L.garch",
                    "omega": "ARCH__cons"}, nobs=len(y))
sec20_4_ll = g.log_likelihood
print(g.params, g.std_errors, g.log_likelihood, sep="\n")
