# %% [markdown]
# # Chapter 21 — Panel data
#
# *Python Guide*, Chapter 21: do stocks with higher CAPM betas earn higher
# returns? Annual returns and betas of 2,500 firms, 1996–2006 (an
# unbalanced panel), by pooled OLS, fixed effects and random effects.
# Stata reference: [`stata/ch21.do`](stata/ch21.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress return beta` | `sp.regress("ret ~ beta", data=df)` |
# | `xtreg return beta, fe` | `sp.panel(df, "ret ~ beta", entity="firm_ident", time="year", method="fe")` |
# | `xtreg return beta, re` | `sp.panel(df, "ret ~ beta", entity="firm_ident", time="year", method="re")` |
#
# linearmodels' `PooledOLS` in the guide divides the residual sum of
# squares by n rather than n − k; the difference in the pooled standard
# error is a factor √(n / (n − 2)), below 1e-4 here.
#
# Original code for this chapter:
# [`panelex.py.py`](original/src/chapter-21-panel-data/panelex.py.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data
from bffit import scalars

# %%
df = bf_data.read_excel("panelx.xls").rename(columns={"return": "ret"})
print(df[["ret", "beta"]].describe())
sec21_0_describe = scalars(n_ret=df["ret"].count(), mean_ret=df["ret"].mean(), sd_ret=df["ret"].std(),
                           n_beta=df["beta"].count(), mean_beta=df["beta"].mean(), sd_beta=df["beta"].std())
df = df.dropna()

# %%
sec21_1_pooled = sp.regress("ret ~ beta", data=df)
print(sec21_1_pooled.summary())
sec21_2_fe = sp.panel(df, "ret ~ beta", entity="firm_ident", time="year", method="fe")
print(sec21_2_fe.summary())
sec21_3_re = sp.panel(df, "ret ~ beta", entity="firm_ident", time="year", method="re")
print(sec21_3_re.summary())
