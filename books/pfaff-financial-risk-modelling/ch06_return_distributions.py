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
# # Chapter 6 — Suitable distributions for returns
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 6 (listings `C6R1`, `C6R2`, `C6R4`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R | StatsPAI / Python | Stata |
# |---|---|---|
# | `mean(yret)`, `sd(yret)` | `sp.sumstats(..., stats=["n", "mean", "sd"])` | `summarize` |
# | `qnorm(p, mean, sd)` | `scipy.stats.norm.ppf` | `invnormal()` |
# | `quantile(yret, p)` (type 7) | `numpy.quantile` (linear) | Mata, type 7 by hand |
# | rolling `qnorm(0.99, mean(x), sd(x))` | pandas `rolling(104)` | Mata loop |
#
# The chapter fits the generalised hyperbolic distribution and its HYP and
# NIG special cases (`ghyp`), and the generalised lambda distribution
# (`lmomco`, `fBasics::gldFit`). Neither StatsPAI nor Stata has these
# distributions, so only the normal and empirical benchmarks the book sets
# beside them are computed here.
#
# **Not covered.** `fit.ghypuv`, `fit.hypuv`, `fit.NIGuv`, `stepAIC.ghyp`,
# the likelihood-ratio tests and the GHD/HYP/NIG VaR and ES (`C6R1`,
# `C6R2`); the shape triangle of HYP fits (`C6R3`); the GLD VaR by
# L-moments (`C6R4`) and the GLD fits of `C6R5`: no StatsPAI function (see
# the notes on StatsPAI). Density, QQ and back-test plots.
#
# Original code for this chapter:
# [`C6R1.R`](original/inst/BookEx/C6R1.R),
# [`C6R2.R`](original/inst/BookEx/C6R2.R),
# [`C6R4.R`](original/inst/BookEx/C6R4.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from frapo_data import read
from pffit import scalars, vector, returnseries

# %% [markdown]
# ## Listing 6.1 — Hewlett-Packard daily returns: the normal benchmark
#
# ```r
# y <- timeSeries(DowJones30[, "HWP"], charvec = as.character(DowJones30[, 1]))
# yret <- na.omit(diff(log(y)) * 100)
# nordens <- dnorm(ef$x, mean = mean(yret), sd = sd(c(yret[, 1])))
# ```

# %%
hwp = read("DowJones30")["HWP"]
yret = pd.DataFrame({"yret": (np.log(hwp).diff() * 100).dropna().to_numpy()})
st = sp.sumstats(yret, vars=["yret"], stats=["n", "mean", "sd"], output="numeric").loc["yret"]
m, s, n = float(st["Mean"]), float(st["Std. Dev."]), int(st["N"])
ex6_1_normal = scalars(N=n, mean=m, sd=s)
print(ex6_1_normal)

# %% [markdown]
# ## Listing 6.2 — VaR and ES for p = 0.001, 0.002, …, 0.05
#
# ```r
# p <- seq(0.001, 0.05, 0.001)
# nor.VaR <- abs(qnorm(p, mean = mean(yret), sd = sd(c(yret[, 1]))))
# emp.VaR <- abs(quantile(x = yret, probs = p))
# nor.ES <- abs(mean(yret) - sd(c(yret[, 1])) * dnorm(qnorm(1 - p)) / p)
# obs.p <- ceiling(p * length(yret))
# emp.ES <- sapply(obs.p, function(x) abs(mean(sort(c(yret))[1:x])))
# ```
#
# Each line is one example with 50 terms `v1` … `v50` (p = 0.001 … 0.05).

# %%
p = 0.001 + np.arange(50) * 0.001          # R's seq(0.001, 0.05, 0.001)
x = np.sort(yret["yret"].to_numpy())
ex6_2_var_nor = vector("v", np.abs(norm.ppf(p, loc=m, scale=s)))
ex6_2_var_emp = vector("v", np.abs(np.quantile(x, p)))
ex6_2_es_nor = vector("v", np.abs(m - s * norm.pdf(norm.ppf(1 - p)) / p))
ex6_2_es_emp = vector("v", [abs(x[:k].mean()) for k in np.ceil(p * n).astype(int)])
print(pd.DataFrame({"p": p, "VaR normal": ex6_2_var_nor.params.to_numpy(),
                    "VaR empirical": ex6_2_var_emp.params.to_numpy(),
                    "ES normal": ex6_2_es_nor.params.to_numpy(),
                    "ES empirical": ex6_2_es_emp.params.to_numpy()}).iloc[[0, 9, 24, 49]].round(4))

# %% [markdown]
# ## Listing 6.4 — QUALCOMM weekly losses: rolling 99% normal VaR
#
# ```r
# L <- -1 * returnseries(SP500[, "QCOM"], method = "discrete", trim = TRUE)
# ep <- 104:length(L); sp <- 1:length(ep)
# for(i in 1:length(sp)){ x <- L[sp[i]:ep[i]]; VaRNor <- qnorm(0.99, mean(x), sd(x)) }
# Res <- cbind(L[105:length(L)], VaR[-nrow(VaR), ])
# ```
#
# 161 windows of 104 weeks: `ex6_4_var_nor` holds the 161 VaR values;
# `ex6_4_backtest` counts the weeks whose loss exceeds the VaR of the
# window that ends the week before (160 weeks).

# %%
L = -returnseries(read("SP500")["QCOM"])
L = L.reset_index(drop=True)
mu_w = L.rolling(104).mean().dropna()
sd_w = L.rolling(104).std().dropna()
var_nor = norm.ppf(0.99, loc=mu_w, scale=sd_w)
ex6_4_var_nor = vector("v", var_nor)
loss_next = L.iloc[104:].to_numpy()
ex6_4_backtest = scalars(windows=len(var_nor), weeks=len(loss_next),
                         exceed=int((loss_next > var_nor[:-1]).sum()))
print(len(L), ex6_4_backtest, pd.Series(var_nor).describe().round(3), sep="\n")
