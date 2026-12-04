# %% [markdown]
# # Chapter 24 — The Fama–MacBeth procedure
#
# *Python Guide*, Chapter 24: are the size, value, momentum and market
# factors priced in the 25 value-weighted size/book-to-market portfolios?
# Monthly data, October 1980 – December 2010, in per cent and in excess of
# the risk-free rate. Stata reference: [`stata/ch24.do`](stata/ch24.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress` per portfolio (first stage) | `sp.regress` per portfolio |
# | `regress` per month, then the mean and its standard error (second stage) | `sp.fama_macbeth("ret ~ b_smb + ...", data=long, time="month")` |
#
# The guide's t-ratio is √T × mean / standard deviation of the monthly
# estimates, the Fama–MacBeth t without a correction for autocorrelation:
# `sp.fama_macbeth` with `lags=0`.
#
# Original code for this chapter:
# [`Fama_macbeth.py.py`](original/src/chapter-24-Fama-MacBeth/Fama_macbeth.py.py)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import scalars

# %%
f = bf_data.read_excel("monthlyfactors.xlsx")
p = bf_data.read_excel("vw_sizebm_25groups.xlsx")
for d in (f, p):
    d.index = pd.PeriodIndex(pd.to_datetime(d.pop("month").str.replace("m", "-"), format="%Y-%m"), freq="M")
f = f.loc["1980-10":"2010-12"] * 100
p = p.loc["1980-10":"2010-12"] * 100
p = p.sub(f["rf"], axis=0)
FACT = ["smb", "hml", "umd", "rmrf"]
print(len(f), "months")

# %% [markdown]
# ## First stage: the factor betas of each portfolio

# %%
fx = f[FACT].copy()
betas = {}
for c in p.columns:
    fit = sp.regress(f"y ~ {' + '.join(FACT)}", data=fx.assign(y=p[c]))
    betas[c] = fit.params[FACT]
betas = pd.DataFrame(betas).T
print(betas.round(3))
sec24_1_betas = scalars(**{f"{c}_{k}": betas.loc[c, k] for c in p.columns for k in FACT})

# %% [markdown]
# ## Second stage: monthly cross-sectional regressions

# %%
long = p.stack().rename("ret").reset_index()
long.columns = ["month", "port", "ret"]
long = long.join(betas.add_prefix("b_"), on="port")
long["month"] = long["month"].astype(str)
sec24_2_fmb = sp.fama_macbeth("ret ~ b_smb + b_hml + b_umd + b_rmrf", data=long, time="month")
print(sec24_2_fmb.summary())
lam = sec24_2_fmb.params
print(pd.DataFrame({"Estimates": lam, "t-ratio": sec24_2_fmb.params / sec24_2_fmb.std_errors}).round(4))
