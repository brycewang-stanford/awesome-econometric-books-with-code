# %% [markdown]
# # Chapter 6 — Multiple hypothesis tests
#
# *Python Guide*, Chapter 6: the joint hypothesis that Ford's beta and
# alpha both equal one. Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `test (ersandp = 1) (_cons = 1)` | `sp.test(fit, ["ersandp = 1", "Intercept = 1"])` |
#
# Original code for this chapter:
# [`multi-hypothesis_CAPM.py`](original/src/chapter-06-multiple-hypothesis-tests/multi-hypothesis_CAPM.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data

# %%
df = bf_data.capm()
fit = sp.regress("erford ~ ersandp", data=df)
sec6_1_joint_F = sp.test(fit, ["ersandp = 1", "Intercept = 1"])
print(sec6_1_joint_F)
