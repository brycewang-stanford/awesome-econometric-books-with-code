# %% [markdown]
# # Chapter 7 — Multiple regression using an APT-style model
#
# *Python Guide*, Chapter 7: Microsoft's excess return on the market and
# unexpected changes in macroeconomic variables, a joint F test of four of
# them, and the guide's forward selection. Stata reference:
# [`stata/ch07.do`](stata/ch07.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress ermsoft ersandp dprod ...` | `sp.regress("ermsoft ~ ersandp + dprod + ...", data=df)` |
# | `test dprod dcredit dmoney dspread` | `sp.test(fit, ["dprod = 0", ...])` |
#
# Original code for this chapter:
# [`src/chapter-07-the-APT-and-step-wise-regression/`](original/src/chapter-07-the-APT-and-step-wise-regression/)
# ([sources and licence](original/README.md)).

# %%
import pandas as pd
import statspai as sp

import bf_data

# %%
df = bf_data.macro()
print(df.head())
APT = "ermsoft ~ ersandp + dprod + dcredit + dinflation + dmoney + dspread + rterm"
sec7_1_apt = sp.regress(APT, data=df)
print(sec7_1_apt.summary())
sec7_1_joint_F = sp.test(sec7_1_apt, ["dprod = 0", "dcredit = 0", "dmoney = 0", "dspread = 0"])
print(sec7_1_joint_F)

# %% [markdown]
# ## 7.1 Stepwise regression
#
# The guide's `forward_selected` adds each candidate on its own to the
# regression on `ersandp`, sorts the candidates by the p-value of that
# candidate and keeps every one with p < 0.2, in that order. The guide's
# code hands it every other column of the data frame (the returns
# `rmsoft` and `rsandp` too, which would always enter), but the result it
# prints, `ermsoft ~ ersandp + rterm + dinflation`, is that of the six
# macroeconomic factors; they are the candidates here. `sp.stepwise`
# implements the usual add-and-drop searches, not this one-pass rule, so
# the rule is written out with `sp.regress`.

# %%
data = df.dropna()
CANDIDATES = ["dprod", "dcredit", "dinflation", "dmoney", "dspread", "rterm"]
scores = []
for c in CANDIDATES:
    fit = sp.regress(f"ermsoft ~ ersandp + {c}", data=data)
    scores.append((fit.pvalues[c], c))
scores.sort()
print(pd.DataFrame(scores, columns=["p-value", "candidate"]))
chosen = ["ersandp"] + [c for p, c in scores if p < 0.2]
formula = "ermsoft ~ " + " + ".join(chosen)
print(formula)
sec7_2_candidate_p = pd.Series({c: p for p, c in scores})[CANDIDATES]
from bffit import scalars
sec7_2_candidate_p = scalars(**sec7_2_candidate_p.to_dict())
sec7_2_stepwise = sp.regress(formula, data=data)
print(sec7_2_stepwise.summary())
print("adjusted R2:", sec7_2_stepwise.diagnostics["Adj. R-squared"])
