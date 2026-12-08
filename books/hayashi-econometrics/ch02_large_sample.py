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
# # Chapter 2 — Large-sample theory: is the nominal interest rate the optimal predictor?
#
# Hayashi, *Econometrics* (2000), Section 2.11 (Fama's test of the
# efficiency of the T-bill market, on Mishkin's monthly data) and the two
# empirical exercises of Chapter 2, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | R (hayashir vignette) / Stata | StatsPAI |
# |---|---|
# | `acf()`, `LjungBox()` / `corrgram` | `sp.corrgram(x, lags=12)` |
# | `coeftest(m, vcovHC(m, "HC0"))` / `ivregress 2sls y x, vce(robust)` | `sp.regress(..., robust="hc0")` |
# | `linearHypothesis(m, "x = 1", white.adjust="hc0")` / `test x = 1` | `sp.test(m, "x = 1")` |
# | `estat bgodfrey, lags(p)` | `sp.estat(m, "bgodfrey", lags=p)` |
# | `estat imtest, white` | `sp.estat(m, "white")` |
# | `regress y x [aw=w]` | `sp.regress(..., weights="w")` |
#
# **Inflation.** Hayashi's inflation rate is computed from the CPI,
# $\pi_t = [(P_t/P_{t-1})^{12} - 1] \times 100$, and is paired with the
# T-bill rate of the same row of `MISHKIN.ASC`. With it the real rate over
# January 1953 – July 1971 has mean 0.82 and standard deviation 2.84,
# and the Fama regression gives 1.015 (0.112), as in the book. The
# hayashir vignette uses the approximation $(P_t/P_{t-1} - 1) \times 1200$;
# its regression is kept as `sec2_11_vig`.
#
# Exercise 1 also asks for tests of serial correlation and of
# heteroskedasticity in the Fama regression and for the sample extended to
# 1990. Exercise 2 returns to Nerlove's data: heteroskedasticity in the
# $(\log Q)^2$ model of Chapter 1, a variance function
# $\sigma_i^2 = \alpha + \beta / Q_i$ fitted to the squared residuals, and
# weighted least squares. The hayashir vignette covers neither; the
# specifications here are ours. The time-series plots (Figures 2.3, 2.4)
# are not compared.
#
# Original code for this chapter:
# [`chapter-02.Rmd`](original/vignettes/chapter-02.Rmd)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

from hy_data import read
from hyfit import acf_q, scalars, summ

m = read("mishkin")
m["ym"] = m["year"] * 100 + m["month"]
m["pai"] = ((m["cpi"] / m["cpi"].shift(1)) ** 12 - 1) * 100
m["pai_approx"] = (m["cpi"] / m["cpi"].shift(1) - 1) * 1200
m["rr"] = m["tbill_1"] - m["pai"]
fama = m[(m["ym"] >= 195301) & (m["ym"] <= 197107)].reset_index(drop=True)
len(fama)

# %% [markdown]
# ## Table 2.1 — the real interest rate, January 1953 – July 1971
# Stata: `summarize rr`; `corrgram rr, lags(12)` (autocorrelations and
# Ljung-Box Q)

# %%
sec2_11_summ = summ(fama, ["rr"])
sec2_11_acf = acf_q(fama["rr"], 12)
sec2_11_acf

# %% [markdown]
# ## Is the nominal interest rate the optimal predictor?
# $\pi_t = \beta_1 + \beta_2 TB_t + \varepsilon_t$ with White's
# heteroskedasticity-consistent standard errors (HC0, as in the book), and
# the Wald test of $\beta_2 = 1$.
# Stata: `ivregress 2sls pai tbill_1, vce(robust)` (OLS with HC0), `test tbill_1 = 1`

# %%
sec2_11_fama = sp.regress("pai ~ tbill_1", data=fama, robust="hc0")
print(sec2_11_fama.summary())
sec2_11_wald = sp.test(sec2_11_fama, "tbill_1 = 1")
sec2_11_fama_ols = sp.regress("pai ~ tbill_1", data=fama)
sec2_11_wald

# %% [markdown]
# The vignette's inflation measure, $(P_t/P_{t-1} - 1) \times 1200$.

# %%
sec2_11_vig = sp.regress("pai_approx ~ tbill_1", data=fama, robust="hc0")

# %% [markdown]
# ## Exercise 1 — serial correlation and heteroskedasticity in the Fama regression
# Breusch-Godfrey $nR^2$ tests with 1 and 12 lags (Hayashi's modified
# Box-Pierce test that allows for regressors) and White's test.
# Stata: `estat bgodfrey, lags(1 12)`; `estat imtest, white`

# %%
ex2_1_bg1 = sp.estat(sec2_11_fama_ols, "bgodfrey", lags=1, print_results=False)
ex2_1_bg12 = sp.estat(sec2_11_fama_ols, "bgodfrey", lags=12, print_results=False)
ex2_1_white = sp.estat(sec2_11_fama_ols, "white", print_results=False)
ex2_1_bg1["statistic"], ex2_1_bg12["statistic"], ex2_1_white["statistic"]

# %% [markdown]
# ## Exercise 1 — the sample extended to December 1990
# Across the Fed's change of operating procedure in October 1979.

# %%
long = m[(m["ym"] >= 195301) & (m["ym"] <= 199012)].reset_index(drop=True)
ex2_1_long = sp.regress("pai ~ tbill_1", data=long, robust="hc0")
ex2_1_long_wald = sp.test(ex2_1_long, "tbill_1 = 1")
print(ex2_1_long.summary())

# %% [markdown]
# ## Exercise 2 — heteroskedasticity in Nerlove's data
# The $(\log Q)^2$ cost function of Chapter 1 with robust (HC1) standard
# errors and White's test; the squared residuals regressed on a constant
# and $1/Q$; weighted least squares with weights $1/\hat\sigma_i^2$.
# Stata: `regress ..., vce(robust)`; `estat imtest, white`;
# `regress e2 invq`; `regress ... [aw = 1/s2hat]`

# %%
d = read("nerlove")
d["lq"] = np.log(d["output"])
d["lqsq"] = d["lq"] ** 2
d["ltc_pf"] = np.log(d["total_cost"] / d["price_fuel"])
d["lpl_pf"] = np.log(d["price_labor"] / d["price_fuel"])
d["lpk_pf"] = np.log(d["price_capital"] / d["price_fuel"])
d["invq"] = 1 / d["output"]

nerlove_ols = sp.regress("ltc_pf ~ lq + lqsq + lpl_pf + lpk_pf", data=d)
ex2_2_robust = sp.regress("ltc_pf ~ lq + lqsq + lpl_pf + lpk_pf", data=d, robust="hc1")
ex2_2_white = sp.estat(nerlove_ols, "white", print_results=False)
d["e2"] = nerlove_ols.residuals() ** 2
ex2_2_var = sp.regress("e2 ~ invq", data=d)
d["w"] = 1 / ex2_2_var.fitted_values()
ex2_2_wls = sp.regress("ltc_pf ~ lq + lqsq + lpl_pf + lpk_pf", data=d, weights="w")
print(ex2_2_wls.summary())
