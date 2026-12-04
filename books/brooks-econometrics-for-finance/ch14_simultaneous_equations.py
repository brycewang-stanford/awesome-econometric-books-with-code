# %% [markdown]
# # Chapter 14 — Simultaneous equations: two-stage least squares
#
# *Python Guide*, Chapter 14: inflation and S&P 500 returns as jointly
# determined, each estimated by 2SLS with the term spread and the change in
# the credit spread (`rterm`, `dspread`) as instruments. Stata reference:
# [`stata/ch14.do`](stata/ch14.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `ivregress 2sls inflation dprod dcredit dmoney (rsandp = rterm dspread)` | `sp.iv("inflation ~ (rsandp ~ rterm + dspread) + dprod + dcredit + dmoney", data=df, small=False)` |
#
# linearmodels' `cov_type="unadjusted"` in the guide divides the residual
# sum of squares by n, as `ivregress` does without `small`; `small=False`
# asks `sp.iv` for the same.
#
# Original code for this chapter:
# [`sme.py.py`](original/src/chapter-14-simultaneous-equations-modelling/sme.py.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data
from bffit import reorder

# %%
df = bf_data.macro()
inflation_fit = sp.iv("inflation ~ (rsandp ~ rterm + dspread) + dprod + dcredit + dmoney",
                         data=df, small=False)
print(inflation_fit.summary())
sec14_1_inflation = reorder(inflation_fit, ["rsandp", "dprod", "dcredit", "dmoney"])  # Stata's order
rsandp_fit = sp.iv("rsandp ~ (inflation ~ rterm + dspread) + dprod + dcredit + dmoney",
                   data=df, small=False)
print(rsandp_fit.summary())
sec14_2_rsandp = reorder(rsandp_fit, ["inflation", "dprod", "dcredit", "dmoney"])  # Stata's order
