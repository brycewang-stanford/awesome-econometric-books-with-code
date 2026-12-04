# %% [markdown]
# # Chapter 22 — Limited dependent variable models
#
# *Python Guide*, Chapter 22: which MSc students fail? A linear probability
# model, logit and probit (robust standard errors) and average marginal
# effects, for 500 students. Stata reference: [`stata/ch22.do`](stata/ch22.do).
#
# | Stata | StatsPAI |
# |---|---|
# | `regress fail age ...` | `sp.regress("Fail ~ Age + ...", data=df)` |
# | `logit fail age ..., vce(robust)` | `sp.logit("Fail ~ Age + ...", data=df, robust="robust")` |
# | `probit fail age ..., vce(robust)` | `sp.probit(..., robust="robust")` |
# | `margins, dydx(*)` | `sp.margins(fit, df)` |
#
# The guide's statsmodels `fit(cov_type="HC1")` for a logit or probit
# scales the sandwich by n / (n − k); Stata's `vce(robust)` and
# `robust="robust"` by n / (n − 1). The guide's standard errors are
# therefore √((n − 1) / (n − k)) = 1.0111 times those below (n = 500,
# k = 12).
#
# Original code for this chapter:
# [`limited_dep.py.py`](original/src/chapter-22-limited-dependent-variable/limited_dep.py.py)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import bf_data
from bffit import Fit

# %%
df = bf_data.read_excel("MSc_fail.xls").rename(columns={"Work Experience": "WorkExperience",
                                                        "PG Degree": "PGDegree"})
X = ["Age", "English", "Female", "WorkExperience", "Agrade", "BelowBGrade", "PGDegree",
     "Year2004", "Year2005", "Year2006", "Year2007"]
F = "Fail ~ " + " + ".join(X)
sec22_1_lpm = sp.regress(F, data=df)
print(sec22_1_lpm.summary())
sec22_2_logit = sp.logit(F, data=df, robust="robust")
print(sec22_2_logit.summary())
sec22_3_probit = sp.probit(F, data=df, robust="robust")
print(sec22_3_probit.summary())


# %% [markdown]
# ## Average marginal effects
#
# statsmodels' `get_margeff()` in the guide averages the derivative over
# the sample and treats every regressor, dummies included, as continuous,
# as `margins, dydx(*)` does without factor notation.

# %%
def ame(fit) -> Fit:
    m = sp.margins(fit, df).set_index("variable").loc[X]
    return Fit(m["dy/dx"], m["se"], nobs=len(df))


sec22_4_probit_ame = ame(sec22_3_probit)
sec22_5_logit_ame = ame(sec22_2_logit)
print(pd.DataFrame({"probit": sec22_4_probit_ame.params, "logit": sec22_5_logit_ame.params}))

# %%
p = sp.probit(F, data=df, robust="robust")
xb = np.column_stack([np.ones(len(df)), df[X].to_numpy(float)]) @ p.params.to_numpy()
from scipy.stats import norm
plt.plot(norm.cdf(xb))
plt.ylabel("Pr(Fail)")
plt.xlabel("student")
plt.show()
