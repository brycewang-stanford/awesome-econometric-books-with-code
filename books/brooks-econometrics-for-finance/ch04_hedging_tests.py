# %% [markdown]
# # Chapter 4 — Hypothesis testing: hedging revisited
#
# *Python Guide*, Chapter 4: is the hedge ratio one? An F test in levels
# and in returns. Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `test futures = 1` | `sp.test(fit, "Futures = 1")` |
#
# Original code for this chapter:
# [`hedging_revisited.py`](original/src/chapter-04-hedging-revisited/hedging_revisited.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data

# %%
df = bf_data.read_excel("SandPhedge.xls", index_col=0)
levels = sp.regress("Spot ~ Futures", data=df)
sec4_1_levels_F = sp.test(levels, "Futures = 1")
print(sec4_1_levels_F)

# %%
ret = bf_data.log_diff(df[["Spot", "Futures"]]).rename(
    columns={"Spot": "ret_spot", "Futures": "ret_future"}).dropna()
returns = sp.regress("ret_spot ~ ret_future", data=ret)
sec4_2_returns_F = sp.test(returns, "ret_future = 1")
print(sec4_2_returns_F)
