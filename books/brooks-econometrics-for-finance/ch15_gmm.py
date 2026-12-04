# %% [markdown]
# # Chapter 15 — Estimation by the generalised method of moments
#
# *Python Guide*, Chapter 15: the two equations of Chapter 14 by GMM.
# Stata reference: [`stata/ch15.do`](stata/ch15.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `ivregress gmm ..., wmatrix(unadjusted) vce(robust)` | `sp.iv(..., robust="hc0", small=False)` |
#
# The guide's `IVGMM(..., weight_type="unadjusted")` weights the moments
# by (Z′Z)⁻¹, so the estimates are the 2SLS ones; its `cov_type="robust"`
# is the heteroskedasticity-robust sandwich without a degrees-of-freedom
# correction. Stata's `ivregress gmm, wmatrix(unadjusted) vce(robust)` (Stata's
# default VCE would follow the weight matrix and be unadjusted) is the same estimator, and so is 2SLS with HC0
# standard errors.
#
# Original code for this chapter:
# [`GMM.py`](original/src/chapter-15-the-GMM/GMM.py)
# ([sources and licence](original/README.md)).

# %%
import statspai as sp

import bf_data
from bffit import reorder

# %%
df = bf_data.macro()
inflation_fit = sp.iv("inflation ~ (rsandp ~ rterm + dspread) + dprod + dcredit + dmoney",
                         data=df, robust="hc0", small=False)
print(inflation_fit.summary())
sec15_1_inflation = reorder(inflation_fit, ["rsandp", "dprod", "dcredit", "dmoney"])  # Stata's order
rsandp_fit = sp.iv("rsandp ~ (inflation ~ rterm + dspread) + dprod + dcredit + dmoney",
                       data=df, robust="hc0", small=False)
print(rsandp_fit.summary())
sec15_2_rsandp = reorder(rsandp_fit, ["inflation", "dprod", "dcredit", "dmoney"])  # Stata's order
