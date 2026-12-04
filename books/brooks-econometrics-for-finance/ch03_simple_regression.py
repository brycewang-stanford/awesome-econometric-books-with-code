# %% [markdown]
# # Chapter 3 — Simple linear regression: the optimal hedge ratio
#
# *Python Guide*, Chapter 3: the S&P 500 spot index on its futures price,
# in levels and in log returns. Stata reference: [`stata/ch03.do`](stata/ch03.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress spot futures` | `sp.regress("Spot ~ Futures", data=df)` |
#
# Original code for this chapter:
# [`Simple_linear_regression.py`](original/src/chapter-03-simple-linear-regression/Simple_linear_regression.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data

# %%
df = bf_data.read_excel("SandPhedge.xls", index_col=0)
sec3_1_levels = sp.regress("Spot ~ Futures", data=df)
print(sec3_1_levels.summary())

# %%
ret = bf_data.log_diff(df[["Spot", "Futures"]]).rename(
    columns={"Spot": "ret_spot", "Futures": "ret_future"}).dropna()
print(ret.describe())
sec3_2_returns = sp.regress("ret_spot ~ ret_future", data=ret)
print(sec3_2_returns.summary())
