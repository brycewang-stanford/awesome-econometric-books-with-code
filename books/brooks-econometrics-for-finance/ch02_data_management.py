# %% [markdown]
# # Chapter 2 — Data management: summary statistics
#
# Brooks, *Introductory Econometrics for Finance* (4e), with the *Python
# Guide* (Tao and Brooks, 2019), Chapter 2. The guide's Python lessons
# (variables, whitespace, functions) have nothing to estimate; its two
# examples with numbers are below. Stata reference: [`stata/ch02.do`](stata/ch02.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `summarize x, detail` | `sp.sumstats(df, stats=[...], output="numeric")` |
# | `pwcorr x y` | `df.corr()` (pandas) |
#
# Original code for this chapter:
# [`src/chapter-02-data-management/`](original/src/chapter-02-data-management/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import scalars

# %% [markdown]
# ## 2.7 Two fund managers
#
# The guide reads `fund_managers.xlsx`, which is not among the published
# data files; its 13 rows are printed in the guide and typed in here.

# %%
fund = pd.DataFrame({
    "Year": range(2005, 2018),
    "Risky Ricky": [24, 18, 4, -23, -12, 1, 7, 12, -6, -14, -7, 56, 14],
    "Safe Steve": [9, 7, 5, -8, -3, 3, 4, 2, 3, 6, 2, 19, 12],
    "Ricky Ranks": [2, 3, 7, 13, 11, 8, 6, 5, 9, 12, 10, 1, 4],
    "Steve Ranks": [3, 4, 6, 13, 12, 8, 7, 10, 8, 5, 10, 1, 2],
}).astype(float)
STATS = ["n", "mean", "sd", "skewness", "kurtosis", "min", "p25", "p50", "p75", "max"]
fs = sp.sumstats(fund, vars=["Risky Ricky", "Safe Steve"], stats=STATS, output="numeric")
print(fs)


# %% [markdown]
# `sp.sumstats` reports Stata's moment skewness and kurtosis (`summarize,
# detail`). pandas, which the guide uses, reports the bias-adjusted
# skewness and the bias-adjusted *excess* kurtosis; both follow from the
# Stata numbers, as the guide's 1.115 / 0.295 and 2.104 / 1.459 below.

# %%
def adjusted(g1, b2, n):
    """pandas' skew() and kurtosis() from the moment skewness and kurtosis."""
    G1 = g1 * np.sqrt(n * (n - 1)) / (n - 2)
    G2 = (n - 1) / ((n - 2) * (n - 3)) * ((n + 1) * (b2 - 3) + 6)
    return G1, G2


def moments(row):
    n = row["N"]
    g1, g2 = adjusted(row["Skewness"], row["Kurtosis"], n)
    return dict(mean=row["Mean"], sd=row["Std. Dev."], skew=row["Skewness"], kurt=row["Kurtosis"],
                skew_pd=g1, kurt_pd=g2, min=row["Min"], p25=row["P25"], p50=row["Median"],
                p75=row["P75"], max=row["Max"])


sec2_7_ricky = scalars(**moments(fs.loc["Risky Ricky"]))
sec2_7_steve = scalars(**moments(fs.loc["Safe Steve"]))
print(fund[["Risky Ricky", "Safe Steve"]].skew(), fund[["Risky Ricky", "Safe Steve"]].kurtosis())

# %%
corr = fund.corr()
print(corr)
cols = list(fund.columns)
sec2_7_corr = scalars(**{f"r{i + 1}{j + 1}": corr.iloc[i, j]
                         for i in range(len(cols)) for j in range(i)})

# %% [markdown]
# ### Internal rate of return
#
# `np.irr` has left NumPy; the IRR of the cash flows −107, 5, 5, 5, 5, 105
# is the root of the polynomial in 1 / (1 + r). No StatsPAI function is
# involved.

# %%
cash = np.array([-107, 5, 5, 5, 5, 105], dtype=float)
# sum_t c_t x^t = 0 with x = 1 / (1 + r); np.roots wants the highest power first
x = [r.real for r in np.roots(cash[::-1]) if abs(r.imag) < 1e-12 and r.real > 0]
irr = 1 / x[0] - 1
sec2_7_irr = irr
print(f"IRR = {irr:.6f}")

# %% [markdown]
# ## 2.8 Summary statistics for UK house prices

# %%
hp = bf_data.read_excel("UKHP.xls", index_col=0)
hp["dhp"] = bf_data.log_diff(hp["Average House Price"])
hp = hp.rename(columns={"Average House Price": "hp"})
hs = sp.sumstats(hp, vars=["hp", "dhp"], stats=STATS, output="numeric")
print(hs)
sec2_8_hp = scalars(n=hs.loc["hp", "N"], **moments(hs.loc["hp"]))
sec2_8_dhp = scalars(n=hs.loc["dhp", "N"], **moments(hs.loc["dhp"]))
