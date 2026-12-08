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
# # Chapter 10 — Systems of regression equations
#
# Greene, *Econometric Analysis* (8th ed., 2018), Chapter 10, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch10.do`](stata/ch10.do).
#
# Greene publishes no code for this chapter. The examples use the
# Grunfeld investment data (Table F10.4) and Klein's Model I (F10.3); the
# ids number the examples of this port, not Greene's.
#
# | Stata | StatsPAI |
# |---|---|
# | `sureg (I1 F1 C1) (I2 F2 C2) ...` | `sp.sureg({"I1": ("I1", ["F1", "C1"]), ...}, data=wide)` |
# | `sureg ..., isure` | `sp.sureg(..., method="iterative")` |
# | `ivregress 2sls C P1 (P W = ...), small` | `sp.ivreg("C ~ P1 + (P + W ~ ...)", data=df)` |
# | `ivregress liml ..., small` | `sp.liml(...)` |
# | `reg3 (C P P1 W) (I P P1 K1) (WP X X1 A), endog(P W X) exog(G T WG)` | `sp.three_sls({...}, data=df, instruments=[...])` |
#
# **Not covered.** Berndt and Wood's translog cost function with its share
# equations (Table F10.2) needs the symmetry restrictions imposed across
# equations; `sp.sureg` takes no cross-equation constraints (Stata:
# `sureg, constraints()`). The Munnell data (F10.1) are used in Chapter 11.
#
# Original code: none for this chapter ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from gr_data import read
from grfit import system

# %% [markdown]
# ## 10.1 — Grunfeld's investment equations by SUR (Table F10.4)
#
# Five firms (General Motors, US Steel, General Electric, Chrysler and
# Westinghouse: firms 1, 2, 3, 4 and 8 of the file), 1935–1954: gross
# investment on the market value of the firm and its capital stock, one
# equation per firm. OLS equation by equation, two-step SUR and iterated
# SUR. Stata: `sureg (I1 F1 C1) (I2 F2 C2) ...`, `sureg ..., isure`.

# %%
gr = read("F10.4")
wide = gr.pivot(index="YEAR", columns="FIRM", values=["I", "F", "C"])
wide.columns = [f"{v}{j}" for v, j in wide.columns]
wide = wide.reset_index()
firms = [1, 2, 3, 4, 8]
eqs = {f"I{j}": (f"I{j}", [f"F{j}", f"C{j}"]) for j in firms}
sec10_1_ols = system(sp.sureg(eqs, wide, method="ols"))
sec10_1_sur = system(sp.sureg(eqs, wide))
sec10_1_isur = system(sp.sureg(eqs, wide, method="iterative"))
print(sec10_1_sur)

# %% [markdown]
# ## 10.2 — Klein's Model I: 2SLS and LIML (Table F10.3)
#
# Consumption C on profits P, lagged profits and the wage bill W = Wp + Wg;
# investment I on P, lagged P and the capital stock K₁; private wages Wp
# on output X, lagged X and a time trend A = year − 1931; 1921–1941.
# Endogenous: P, W, X; instruments: the predetermined variables (lagged
# P, K₁, lagged X, A) and G, T, Wg. Stata: `ivregress 2sls ..., small`,
# `ivregress liml ..., small`.

# %%
kl = read("F10.3").copy()
kl["P1"] = kl["P"].shift(1)
kl["X1"] = kl["X"].shift(1)
kl["W"] = kl["WP"] + kl["WG"]
kl["A"] = kl["YEAR"] - 1931
kl = kl.dropna().reset_index(drop=True)
z = "G + T + WG + A + K1 + X1"
sec10_2_c_2sls = sp.ivreg(f"C ~ P1 + (P + W ~ {z})", data=kl)
sec10_2_i_2sls = sp.ivreg("I ~ P1 + K1 + (P ~ G + T + WG + A + X1)", data=kl)
sec10_2_w_2sls = sp.ivreg("WP ~ X1 + A + (X ~ G + T + WG + K1 + P1)", data=kl)
sec10_2_c_liml = sp.liml(f"C ~ P1 + (P + W ~ {z})", data=kl)
sec10_2_i_liml = sp.liml("I ~ P1 + K1 + (P ~ G + T + WG + A + X1)", data=kl)
sec10_2_w_liml = sp.liml("WP ~ X1 + A + (X ~ G + T + WG + K1 + P1)", data=kl)
print(sp.esttab(sec10_2_c_2sls, sec10_2_i_2sls, sec10_2_w_2sls))

# %% [markdown]
# ## 10.3 — Klein's Model I by three-stage least squares
#
# Stata: `reg3 (C P P1 W) (I P P1 K1) (WP X X1 A), endog(P W X) exog(G T WG)`.

# %%
sec10_3 = system(sp.three_sls(
    {"C": ("C", ["P1"], ["P", "W"]), "I": ("I", ["P1", "K1"], ["P"]), "WP": ("WP", ["X1", "A"], ["X"])},
    kl, instruments=["G", "T", "WG", "A", "P1", "K1", "X1"]))
print(sec10_3)
