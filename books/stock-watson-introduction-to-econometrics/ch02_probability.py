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
# # Chapter 2 — Review of Probability
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.), the two boxes of
# Chapter 2, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch02.do`](stata/ch02.do) runs the authors' replication
# code; [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter:
# [`ch2_4e_cps_earnings_box.do`](original/ch02/ch2_4e_cps_earnings_box.do) and
# [`ch2_4e_djia_box.do`](original/ch02/ch2_4e_djia_box.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm
from sw_data import read_data
from swfit import scalars, summ

# %% [markdown]
# ## Box: The Distribution of Earnings in the United States in 2015
#
# ```stata
# summarize ahe, detail
# summarize ahe if (a_sex==2)&(a_hga==39), detail   // women, high school
# ```

# %%
cps = read_data("cps_ch2")
sec2_1_all = summ(cps, ["ahe"])
sec2_1_all_pct = scalars(p90=np.percentile(cps.ahe.dropna(), 90, method="averaged_inverted_cdf"))
rows = {}
for s in (2, 1):
    for e in (39, 43):
        g = cps[(cps.a_sex == s) & (cps.a_hga == e)]
        globals()[f"sec2_1_sex{s}_edu{e}"] = summ(g, ["ahe"])
        rows[("female" if s == 2 else "male", "high school" if e == 39 else "bachelor's")] = sp.sumstats(
            g, vars=["ahe"], output="numeric", percentile_method="stata",
            stats=["n", "mean", "sd", "p25", "p50", "p75", "p90"]).loc["ahe"]
print(pd.DataFrame(rows).T)

# %% [markdown]
# ## Box: A Bad Day on Wall Street
#
# Daily percentage changes of the Dow Jones Industrial Average, standardized
# with the 1980–2017 mean and variance; the ten least likely days under a
# normal distribution. `gen` creates float variables in Stata, so the changes
# are rounded to float here too.

# %%
djia = read_data("djia_daily").sort_values("date").reset_index(drop=True)
date = pd.to_datetime("1960-01-01") + pd.to_timedelta(djia.date, unit="D")
djia["dpctchg"] = (100 * djia.djia.diff() / djia.djia.shift()).astype("float32").astype(float)
window = djia.dpctchg[(date >= "1980-01-01") & (date <= "2017-09-29")].dropna()
mm, vv = window.mean(), window.var(ddof=1)
sec2_2_moments = scalars(mean=mm, var=vv, N=len(window))
djia["dpctchg_std"] = ((djia.dpctchg - mm) / np.sqrt(vv)).astype("float32").astype(float)
djia["pnorm"] = (2 * norm.cdf(-djia.dpctchg_std.abs())).astype("float32").astype(float)
top = djia.dropna(subset=["pnorm"]).sort_values(["pnorm", "date"]).head(10)
for i, (_, r) in enumerate(top.iterrows(), start=1):
    globals()[f"sec2_2_extreme{i}"] = scalars(date=r.date, chg=r.dpctchg, std=r.dpctchg_std, p=r.pnorm)
print(top.assign(day=date.loc[top.index].dt.date)[["day", "dpctchg", "dpctchg_std", "pnorm"]].to_string(index=False))
