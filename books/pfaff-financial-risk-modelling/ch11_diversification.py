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
# # Chapter 11 — Diversification reconsidered
#
# Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
# (2nd ed., 2016), Chapter 11 (listings `C11R1`, `C11R3`, `C11R5`), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch11.do`](stata/ch11.do).
#
# | R | StatsPAI / Python | Stata |
# |---|---|---|
# | `cov(R)` | pandas `.cov()` | `correlate, covariance` |
# | `cov(x, RM) / var(RM)` | slope of `sp.regress("x ~ RM")` | Mata `variance()` |
# | `cor(x, RM, method = "kendall")` | `sp.ktau` (tau-b) | `ktau x RM` |
# | `copClayton@iTau`, `@lambdaL` | θ = 2τ/(1 − τ), λ_L = 2^(−1/θ) | the same |
# | FRAPO `dr`, `cr`; PerformanceAnalytics `StdDev`, `ES(method = "gaussian")`, `Return.annualized`, `InformationRatio`, `UpDownRatios` | NumPy, the packages' formulas | Mata |
#
# **The book's portfolio returns.** `C11R5` computes the in-sample
# portfolio returns as `rowSums(RALB * WBeta / 100)`. R multiplies a matrix
# by a vector element by element, recycling the vector down the columns,
# so the weights of the low-β portfolio (and of the tail-dependence one)
# are not applied stock by stock: row *i* of column *j* gets the weight
# number ((j − 1) · 259 + i − 1) mod k + 1. Here the portfolio return is
# the weighted sum it is meant to be, `RALB @ WBeta / 100`, so the standard
# deviation and the Gaussian ES of `ex11_5_risk` differ from what the
# book's code prints. The ratios `dr` and `cr` use the covariance matrix
# and are not affected.
#
# **Not covered.** The global minimum-variance, most-diversified,
# minimum-tail-dependence and equal-risk-contribution portfolios of
# `C11R1` and their risk measures (`C11R2`): FRAPO solves them with
# quadratic programming, which neither StatsPAI nor Stata offers; the
# CVaR-budget portfolios by differential evolution (`C11R6`). Plots
# (`C11R4`).
#
# Original code for this chapter:
# [`C11R1.R`](original/inst/BookEx/C11R1.R),
# [`C11R3.R`](original/inst/BookEx/C11R3.R),
# [`C11R5.R`](original/inst/BookEx/C11R5.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from frapo_data import read
from pffit import scalars, returnseries, locf

_KTAU = ("R reference: the book's own code (r/ch11.R). For stocks S70 and S80 the score of Stata's ktau counts pairs of returns "
         "that differ by about 1e-14 as ties while its tau-b denominator does not, so it gives 0.334546 and 0.153805 "
         "instead of 0.334575 and 0.153835")
PARITY_REF = {"ex11_3_tau": "r", "ex11_3_lambda": "r", "ex11_3_wtd": "r"}
PARITY_NOTES = {
    "ex11_3_tau": _KTAU,
    "ex11_3_lambda": _KTAU + " (lambda_L follows from tau)",
    "ex11_3_wtd": _KTAU + " (the weights follow from lambda_L)",
}

# %% [markdown]
# ## Listing 11.1 — Swiss SPI sector returns: covariance matrix
#
# ```r
# Idx <- interpNA(SPISECTOR[, -1], method = "before")
# R <- returnseries(Idx, method = "discrete", trim = TRUE)
# V <- cov(R)
# ```
#
# `SPISECTOR[, -1]` drops the first column, the SPI itself, and keeps the
# nine sectors; the one missing sector value (BASI, 29 January 2002) is
# filled with the day before. The 45 elements of the lower triangle are
# the terms `c<row>_<col>`.

# %%
idx = locf(read("SPISECTOR").iloc[:, 1:])
R11 = returnseries(idx)
V = R11.cov()
names = list(V.columns)
ex11_1_cov = scalars(**{f"c{names[i]}_{names[j]}": V.iloc[i, j]
                        for j in range(len(names)) for i in range(j, len(names))})
print(len(R11), V.round(3), sep="\n")

# %% [markdown]
# ## Listing 11.3 — S&P 500 stocks: betas, Kendall's tau and lower tail dependence
#
# ```r
# RM <- returnseries(INDTRACK6[1:260, 1], method = "discrete", trim = TRUE)
# RA <- returnseries(INDTRACK6[1:260, -1], method = "discrete", trim = TRUE)
# Beta <- apply(RA, 2, function(x) cov(x, RM) / var(RM))
# Tau <- apply(RA, 2, function(x) cor(x, RM, method = "kendall"))
# ThetaC <- copClayton@iTau(Tau); LambdaL <- copClayton@lambdaL(ThetaC)
# ```
#
# 457 stocks, 259 weekly returns. Two stocks have a (slightly) negative
# tau; the Clayton formulas then give θ < 0 and a λ_L far above 1, exactly
# as the book's code computes them, so those two stocks are never among
# the low tail-dependence picks.

# %%
it = read("INDTRACK6")
RM = returnseries(it.iloc[:260, 0]).rename("RM")
RA = returnseries(it.iloc[:260, 1:])
stocks = list(RA.columns)
dat = RA.assign(RM=RM)
Beta = pd.Series({s: sp.regress(f"{s} ~ RM", data=dat).params["RM"] for s in stocks})
Tau = pd.Series({s: float(sp.ktau(dat, s, "RM").statistic) for s in stocks})
ThetaC = 2 * Tau / (1 - Tau)
LambdaL = 2 ** (-1 / ThetaC)
ex11_3_beta = scalars(**Beta)
ex11_3_tau = scalars(**Tau)
ex11_3_lambda = scalars(**LambdaL)
print(pd.DataFrame({"Beta": Beta, "Tau": Tau, "LambdaL": LambdaL}).describe().round(4))

# %% [markdown]
# Stocks below the median β (and below the median λ_L), weighted by the
# negative log of β (of λ_L) and scaled to 100:
#
# ```r
# IdxBeta <- Beta < median(Beta); WBeta <- -1 * log(abs(Beta[IdxBeta])); WBeta <- WBeta / sum(WBeta) * 100
# IdxTD <- LambdaL < median(LambdaL); WTD <- -1 * log(LambdaL[IdxTD]); WTD <- WTD / sum(WTD) * 100
# Intersection <- sum(names(WTD) %in% names(WBeta)) / length(WBeta) * 100
# ```

# %%
IdxBeta = Beta < Beta.median()
WBeta = -np.log(Beta[IdxBeta].abs())
WBeta = WBeta / WBeta.sum() * 100
IdxTD = LambdaL < LambdaL.median()
WTD = -np.log(LambdaL[IdxTD])
WTD = WTD / WTD.sum() * 100
intersection = WTD.index.isin(WBeta.index).sum() / len(WBeta) * 100
ex11_3_wbeta = scalars(**WBeta)
ex11_3_wtd = scalars(**WTD)
ex11_3_select = scalars(n_beta=len(WBeta), n_td=len(WTD), intersection=intersection,
                        median_beta=Beta.median(), median_lambda=LambdaL.median())
print(ex11_3_select)

# %% [markdown]
# Out of sample, weeks 260–290: the equity lines of the index (starting at
# 100) and of the two portfolios (starting at their weights, which add to
# 100). 31 values each, terms `w1` … `w31`.
#
# ```r
# RMo <- returnseries(INDTRACK6[260:290, 1], method = "discrete", percentage = FALSE) + 1
# RMo[1] <- 100; RMEquity <- cumprod(RMo)
# LBEquity <- RAo[, IdxBeta]; LBEquity[1, ] <- WBeta; LBEquity <- rowSums(apply(LBEquity, 2, cumprod))
# ```

# %%
RMo = returnseries(it.iloc[259:290, 0], percentage=False, trim=False) + 1
RAo = returnseries(it.iloc[259:290, 1:], percentage=False, trim=False) + 1
RMo.iloc[0] = 100
RMEquity = RMo.cumprod().to_numpy()


def equity(weights):
    g = RAo[weights.index].copy()
    g.iloc[0] = weights.to_numpy()
    return g.cumprod().sum(axis=1).to_numpy()


LBEquity, TDEquity = equity(WBeta), equity(WTD)
ex11_3_equity_bm = scalars(**{f"w{j}": v for j, v in enumerate(RMEquity, 1)})
ex11_3_equity_lb = scalars(**{f"w{j}": v for j, v in enumerate(LBEquity, 1)})
ex11_3_equity_td = scalars(**{f"w{j}": v for j, v in enumerate(TDEquity, 1)})
print(pd.DataFrame({"Index": RMEquity, "Low beta": LBEquity, "Low TD": TDEquity}).tail(3).round(3))

# %% [markdown]
# ## Listing 11.5 — key measures of the two portfolios
#
# In sample: the standard deviation and the Gaussian 95% ES of the
# portfolio returns (percent; see the note on the portfolio returns
# above), the diversification ratio `dr` = Σ wᵢσᵢ / √(w'Σw) and the
# concentration ratio `cr` = Σ (wᵢσᵢ)² / (Σ wᵢσᵢ)² (FRAPO).
#
# Out of sample (30 weeks, `scale = 52`): the annualised geometric return
# in percent, the information ratio (difference of the annualised returns
# over the annualised tracking error, PerformanceAnalytics), and the up
# and down capture ratios (mean portfolio return over mean index return
# in the weeks the index rises, falls).

# %%
RAdec = RA / 100


def risk(w):
    X = RAdec[w.index]
    pr = X.to_numpy() @ (w.to_numpy() / 100)
    sd = pr.std(ddof=1)
    es = abs(pr.mean() - sd * norm.pdf(norm.ppf(0.95)) / 0.05)
    S = X.cov().to_numpy()
    wv = w.to_numpy() * np.sqrt(np.diag(S))
    dr = wv.sum() / np.sqrt(w.to_numpy() @ S @ w.to_numpy())
    cr = (wv ** 2).sum() / wv.sum() ** 2
    return sd * 100, es * 100, dr, cr


lb, td = risk(WBeta), risk(WTD)
ex11_5_risk = scalars(lb_sd=lb[0], td_sd=td[0], lb_es95=lb[1], td_es95=td[1],
                      lb_dr=lb[2], td_dr=td[2], lb_cr=lb[3], td_cr=td[3])


def km(equity_line, bm, scale=52):
    ra = equity_line[1:] / equity_line[:-1] - 1
    n = len(ra)
    ann = lambda r: np.prod(1 + r) ** (scale / n) - 1
    ir = (ann(ra) - ann(bm)) / (np.std(ra - bm, ddof=1) * np.sqrt(scale))
    up = ra[bm > 0].mean() / bm[bm > 0].mean()
    dn = ra[bm <= 0].mean() / bm[bm <= 0].mean()
    return ann(ra) * 100, ir, up, dn


bm = RMo.to_numpy()[1:] - 1
klb, ktd = km(LBEquity, bm), km(TDEquity, bm)
ex11_5_km = scalars(lb_return=klb[0], lb_ir=klb[1], lb_up=klb[2], lb_down=klb[3],
                    td_return=ktd[0], td_ir=ktd[1], td_up=ktd[2], td_down=ktd[3])
print(ex11_5_risk, ex11_5_km, sep="\n")
