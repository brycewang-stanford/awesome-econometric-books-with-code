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
# # Chapter 8 — The data of the applications
#
# Bauwens, Lubrano and Richard, *Bayesian Inference in Dynamic Econometric
# Models* (Oxford University Press, 1999), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# The authors publish only the data of Chapter 8 (no programs): the French
# consumption function of §8.5.1 and the US business-cycle series of
# §8.5.2 (Figure 8.5). This script builds the variables as the readme
# describes them and checks the published annual differences against the
# raw series.
#
# | Readme | StatsPAI / pandas | Stata |
# |---|---|---|
# | log Y = log RD − log PC | `np.log` | `generate` |
# | summaries | `sp.sumstats` | `summarize` |
# | Δ₄ of quarterly series; monthly → quarterly by averaging | `groupby`, `diff(4)` | `collapse (mean)`, `S4.` |
#
# **What Δ₄ means.** The readme says only "annual difference". The
# published IPI column is reproduced (to its 6 printed digits) by
# 100 × (log x_t − log x_{t−4}) of the quarterly averages; the GNP column
# by the same transformation of `usargdp` **one quarter later**: the value
# labelled 1961.1 is the growth from 1960Q2 to 1961Q2, and so on (the GNP
# column is shifted by one quarter in `FIG5C8.DAT`). Both differences are
# recorded below.
#
# **Not covered.** The models of Chapter 8 (dynamic regression, error
# correction and threshold models estimated by the BRP and GAUSS programs
# the authors did not publish): there is no code to translate.
#
# Original material: [`Ch8/Readme.txt`](original/Ch8/Readme.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from bld_data import read
from bldfit import scalars

# %% [markdown]
# ## 8.5.1 — French consumption (1946Q1–1991Q4, RD from 1949Q1)

# %%
fc = read("france_consumption")
fc["logc"] = np.log(fc["c"])
fc["logy"] = np.log(fc["rd"]) - np.log(fc["pc"])
s = fc.dropna(subset=["rd"])
print(sp.sumstats(s[["logc", "logy"]], stats=["n", "mean", "sd", "min", "max"]))
ex8_1 = scalars(**{f"{st}_{v}": getattr(s[v], st)() if st != "sd" else s[v].std()
                   for v in ["logc", "logy"] for st in ["mean", "sd", "min", "max"]}, n=len(s))

# %% [markdown]
# ## 8.5.2 — US GNP and industrial production, Δ₄ (Figure 8.5)

# %%
f5 = read("fig5c8")
g = read("usargdp")
ip = read("usaipi")
d4 = lambda x: 100 * (np.log(x[4:]) - np.log(x[:-4]))
gnp = d4(g["gdp"].to_numpy())                       # 1961Q1 ... 1994Q1 (133)
ipq = ip["ipi"].to_numpy().reshape(-1, 3).mean(axis=1)  # 137 quarters
ipi = d4(ipq)
same = np.abs(gnp - f5["d4_gnp"].to_numpy()).max()
shift = np.abs(gnp[1:] - f5["d4_gnp"].to_numpy()[:-1]).max()
dipi = np.abs(ipi - f5["d4_ipi"].to_numpy()).max()
ex8_2 = scalars(gnp_same=same, gnp_shift=shift, ipi=dipi)
print(f"GNP: max |diff| same quarter {same:.3f}, one quarter later {shift:.2e}; IPI: {dipi:.2e}")
