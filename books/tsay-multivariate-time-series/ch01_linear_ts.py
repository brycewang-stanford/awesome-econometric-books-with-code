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
# # Chapter 1 — Multivariate linear time series
#
# Tsay, *Multivariate Time Series Analysis with R and Financial Applications*
# (Wiley, 2014), Chapter 1, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the R session `rcommands_ch1.txt`. Stata reference: [`stata/ch01.do`](stata/ch01.do).
#
# | MTS (R) | StatsPAI / pandas | Stata |
# |---|---|---|
# | `zt=cbind(log(da$gdp),da$rate)`; `diffM(zt)` | `np.log`, `.diff()` | `gen`, `D.` |
# | `MTSplot` | — | — |
#
# The chapter has no estimates: it builds the series of Figures 1.1–1.5 and
# plots them. The data step is checked (means and standard deviations of the
# differenced series, `summarize`).
#
# **Not covered.** The plots (`MTSplot`, Figures 1.1–1.5).
#
# Original code for this chapter: [`rcommands_ch1.txt`](original/rcommands_ch1.txt)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
from mts_data import read
from mtsfit import scalars

da = read("q-gdpunemp")
zt = pd.DataFrame({"lgdp": np.log(da.gdp), "rate": da.rate})
dzt = zt.diff().dropna()
print(da.shape, dzt.shape)

# %% [markdown]
# ## 1.1 — Quarterly U.S. GDP and unemployment rate
#
# ```r
# zt=cbind(log(da$gdp),da$rate); dzt=diffM(zt)
# ```
#
# ```stata
# gen double lgdp = ln(gdp)
# summarize D.lgdp D.rate
# ```

# %%
ex1_1_diff = scalars(**{f"{s}_{c}": getattr(dzt[c], s)() for c in dzt.columns for s in ("mean", "std")},
                     N=len(dzt), corr=dzt.corr().iloc[0, 1])
print(ex1_1_diff)
