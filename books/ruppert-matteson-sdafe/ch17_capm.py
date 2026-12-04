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
# # Chapter 17 — The capital asset pricing model
#
# Ruppert & Matteson, *SDAFE* 2e, Chapter 17 (`capm.R`), with StatsPAI.
# Stata reference: [`stata/ch17.do`](stata/ch17.do).
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `lm(y ~ x)`, `lm(y ~ x - 1)` | `sp.regress("y ~ x")`, `"y ~ x - 1"` | `regress y x [, noconstant]` |
# | `lm(cbind(...) ~ market)` | one `sp.regress` per stock | one `regress` per stock |
#
# **Not covered.** The security market line plots.
#
# Original code for this chapter: [`capm.R`](original/capm.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from sd_data import frame

# %% [markdown]
# ## Microsoft on the S&P 500, daily excess returns (capm2)

# %%
c = frame("capm2")
n = len(c)
ret = lambda p: p.to_numpy()[1:] / p.to_numpy()[:-1] - 1
rf = c.Close_tbill.to_numpy()[1:] / (100 * 253)
cp = pd.DataFrame({"EX_R_msft": ret(c.Close_msft) - rf, "EX_R_sp500": ret(c.Close_sp500) - rf})
ex17_1_msft = sp.regress("EX_R_msft ~ EX_R_sp500", cp)
ex17_1_msft_noint = sp.regress("EX_R_msft ~ EX_R_sp500 - 1", cp)
ex17_1_msft.summary(), ex17_1_msft_noint.summary()

# %% [markdown]
# ## Seven stocks on the S&P 500, 2004–2006, daily excess returns in percent

# %%
sb = frame("Stock_Bond_2004_to_2006")
stocks = ["GM", "F", "UTX", "CAT", "MRK", "PFE", "IBM"]
riskfree = sb.Three_month_treasury.to_numpy()[1:] / 365
ex = pd.DataFrame({k: 100 * ret(sb[k + "_AC"]) - riskfree for k in stocks})
ex["market"] = 100 * ret(sb.SP_AC) - riskfree
ex17_2_GM, ex17_2_F, ex17_2_UTX, ex17_2_CAT, ex17_2_MRK, ex17_2_PFE, ex17_2_IBM = (
    sp.regress(f"{k} ~ market", ex) for k in stocks)
ex17_2_GM.summary()
