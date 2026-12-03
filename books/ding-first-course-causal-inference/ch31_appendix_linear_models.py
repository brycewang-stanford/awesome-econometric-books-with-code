# %% [markdown]
# # Appendix A2 — Linear and logistic regressions (numbered 31 here)
#
# Peng Ding, *A First Course in Causal Inference* (2024), Appendix A2, redone
# with StatsPAI. The book's R code is
# [`original/chapterA2.R`](original/chapterA2.R); the Stata reference run is
# [`stata/ch31.do`](stata/ch31.do).

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp

from dn_data import data

warnings.filterwarnings("ignore")

# %% [markdown]
# ## The Boston housing data: classical and robust standard errors
#
# `lm(medv ~ ., data = BostonHousing)` (the factor `chas` enters as the dummy
# `chas1`) with the classical standard error and the four EHW variants;
# the book compares the t values.
#
# Stata: `regress medv ...`, `vce(robust)` (HC1), `hc0` after it, `vce(hc2)`, `vce(hc3)`

# %%
boston = data("BostonHousing")
boston["chas1"] = (boston["chas"] == "1").astype(float)
xs = ["crim", "zn", "indus", "chas1", "nox", "rm", "age", "dis", "rad", "tax", "ptratio", "b", "lstat"]
f = "medv ~ " + " + ".join(xs)
sec31_1_ols = sp.regress(f, data=boston)
sec31_1_hc0 = sp.regress(f, data=boston, robust="hc0")
sec31_1_hc1 = sp.regress(f, data=boston, robust="hc1")
sec31_1_hc2 = sp.regress(f, data=boston, robust="hc2")
sec31_1_hc3 = sp.regress(f, data=boston, robust="hc3")
tvalues = pd.DataFrame({k: m.params / m.std_errors for k, m in
                        zip(["ols", "hc0", "hc1", "hc2", "hc3"],
                            [sec31_1_ols, sec31_1_hc0, sec31_1_hc1, sec31_1_hc2, sec31_1_hc3])})
print(tvalues.round(2))

# %% [markdown]
# ## A logistic regression: positive earnings in 1978, NSW data
#
# Stata: `logit re78pos age educ black hisp married nodegr re74 re75 u74 u75 treat`

# %%
lalonde = data("lalonde")
lalonde["re78pos"] = (lalonde["re78"] > 0).astype(float)
sec31_2_logit = sp.logit("re78pos ~ age + educ + black + hisp + married + nodegr + re74 + re75"
                         " + u74 + u75 + treat", data=lalonde)
print(sec31_2_logit.summary())
