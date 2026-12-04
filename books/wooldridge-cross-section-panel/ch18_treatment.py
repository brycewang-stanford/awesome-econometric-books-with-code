# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 18 — Estimating Average Treatment Effects
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch18.do`](stata/ch18.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch18.txt`](original/ch18.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


# %% [markdown]
# ## Example 18.2 — Job training: the propensity score as a control
#
# ```stata
# probit train re74 re75 age agesq nodegree married black hisp
# reg re78 train propensity
# reg re78 train propensity wp        // wp = train*(propensity - mean)
# ```

# %%
jt = read_data("jtrain2")
xp = ["re74", "re75", "age", "agesq", "nodegree", "married", "black", "hisp"]
ex18_2_probit = sp.probit("train ~ " + " + ".join(xp), data=jt)
jt["propensity"] = np.asarray(ex18_2_probit.predict(jt))
ex18_2_psreg = sp.regress("re78 ~ train + propensity", data=jt)
ex18_2_ols = sp.regress("re78 ~ train + " + " + ".join(xp), data=jt)
ex18_2_simple = sp.regress("re78 ~ train", data=jt)
jt["wp"] = jt.train * (jt.propensity - jt.propensity.mean())
ex18_2_inter = sp.regress("re78 ~ train + propensity + wp", data=jt)
print(pd.DataFrame({"simple": ex18_2_simple.params, "pscore": ex18_2_psreg.params}).round(4))

# %% [markdown]
# ## Example 18.3 — Seven years of schooling and fertility
#
# The fitted probit probability as an instrument (Procedure 18.1).
# ```stata
# ivreg children (educ7 = frsthalf) age agesq evermarr urban electric tv
# probit educ7 frsthalf age ... ; predict propensity
# ivreg children (educ7 = propensity) age ... [, robust]
# ```

# %%
fe = read_data("fertil2")
x = "age + agesq + evermarr + urban + electric + tv"
ex18_3_ols = sp.regress(f"children ~ educ7 + {x}", data=fe)
ex18_3_iv = sp.iv(f"children ~ {x} + (educ7 ~ frsthalf)", data=fe, small=True)
ex18_3_probit = sp.probit(f"educ7 ~ frsthalf + {x}", data=fe)
fe["propensity"] = np.asarray(ex18_3_probit.predict(fe))
ex18_3_ivp = sp.iv(f"children ~ {x} + (educ7 ~ propensity)", data=fe, small=True)
ex18_3_ivp_robust = sp.iv(f"children ~ {x} + (educ7 ~ propensity)", data=fe, small=True, robust="hc1")
print(ex18_3_ivp.summary())
