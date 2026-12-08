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
# # Chapter 6 — Further considerations: structural breaks and seasonal unit roots
#
# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* (2nd
# ed., 2008), Chapter 6, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI):
# the Zivot–Andrews test for nominal and real US wages (listing 6-2). Stata
# reference: [`stata/ch06.do`](stata/ch06.do).
#
# | R (urca) | StatsPAI | Stata (SSC `zandrews`) |
# |---|---|---|
# | `ur.za(y, model="intercept", lag=7)` | `sp.zivot_andrews(y, model="intercept", lags=7)` | `zandrews y, break(intercept) lagmethod(input) maxlags(7)` |
# | `ur.za(y, model="both", lag=8)` | `sp.zivot_andrews(y, model="both", lags=8)` | `zandrews y, break(both) lagmethod(input) maxlags(8)` |
#
# **The book's numbers.** Same data (log `wg.n` and `wg.r` of the
# Nelson–Plosser data, 1900–1970), same lags and the default trimming of
# 0.15, so the statistics are the book's. The break is reported as a year:
# urca and StatsPAI give the last observation before the break, Stata's
# `zandrews` the observation (and year) where it starts, one later.
#
# **Not covered.** The simulated level shift of listing 6-1 (a figure) and
# the HEGY seasonal unit-root tests of listing 6-3 (`uroot::HEGY.test`):
# StatsPAI has no HEGY test and Stata no built-in one.
#
# Original code for this chapter: [`Rcode-6-1.R`](original/inst/book-ex/Rcode-6-1.R),
# [`Rcode-6-2.R`](original/inst/book-ex/Rcode-6-2.R) and
# [`Rcode-6-3.R`](original/inst/book-ex/Rcode-6-3.R)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import statspai as sp
from urca_data import read
from pffit import scalars

nporg = read("nporg")

# %% [markdown]
# ## 6.2 — Zivot–Andrews tests (listing 6-2)
#
# ```stata
# zandrews lwgn, break(intercept) lagmethod(input) maxlags(7)
# zandrews lwgr, break(both) lagmethod(input) maxlags(8)
# ```

# %%
for tag, col, model, k in [("wgn", "wg.n", "intercept", 7), ("wgr", "wg.r", "both", 8)]:
    w = nporg[["year", col]].dropna().reset_index(drop=True)
    z = sp.zivot_andrews(np.log(w[col].to_numpy()), model=model, lags=k)
    break_year = int(w.year.iloc[z.break_index])          # the first year after the break
    globals()[f"ex6_2_za_{tag}"] = scalars(tmin=z.statistic, break_year=break_year)
    print(z.summary(), f"\nbreak: the level shifts from {break_year}\n")
