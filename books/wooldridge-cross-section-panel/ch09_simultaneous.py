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
# # Chapter 9 — Simultaneous Equations Models
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch09.do`](stata/ch09.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch09.txt`](original/ch09.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


mroz = read_data("mroz")

# %% [markdown]
# ## Example 9.5 — Labor supply and the wage offer
#
# ```stata
# ivreg2 hours educ age kidslt6 kidsge6 nwifeinc (lwage = exper expersq)
# ivreg2 lwage educ exper expersq (hours = educ age kidslt6 kidsge6 nwifeinc)
# ```
# (`educ` is listed twice in the second command; `ivreg2` drops the duplicate,
# which StatsPAI's formula simply does not repeat.)

# %%
w = mroz[mroz.lwage.notna()]
ex9_5_ols = sp.regress("hours ~ lwage + educ + age + kidslt6 + kidsge6 + nwifeinc", data=mroz)
X1 = "educ + age + kidslt6 + kidsge6 + nwifeinc"
ex9_5_supply = sp.iv(f"hours ~ {X1} + (lwage ~ exper + expersq)", data=mroz, small=False)
ex9_5_supply_sargan = sp.estat(ex9_5_supply, "overid", print_results=False)["statistic"]
ex9_5_rf_hours = sp.regress(f"hours ~ {X1} + exper + expersq", data=w)
ex9_5_rf_hoursF = sp.test(ex9_5_rf_hours, "age kidslt6 kidsge6 nwifeinc")["statistic"]
ex9_5_wage = sp.iv("lwage ~ educ + exper + expersq + (hours ~ age + kidslt6 + kidsge6 + nwifeinc)",
                   data=mroz, small=False)
ex9_5_wage_sargan = sp.estat(ex9_5_wage, "overid", print_results=False)["statistic"]
ex9_5_rf_wage = sp.regress("lwage ~ educ + age + kidslt6 + kidsge6 + nwifeinc + exper + expersq", data=mroz)
ex9_5_rf_wageF = sp.test(ex9_5_rf_wage, "age kidslt6 kidsge6 nwifeinc")["statistic"]
print(ex9_5_supply.summary())

# %% [markdown]
# ## Example 9.6 — A system nonlinear in the endogenous variable

# %%
d = mroz.assign(lwagesq=mroz.lwage ** 2, agesq=mroz.age ** 2, educsq=mroz.educ ** 2,
                nwifeincsq=mroz.nwifeinc ** 2)
ex9_6 = sp.iv(f"hours ~ {X1} + (lwage + lwagesq ~ exper + expersq + agesq + educsq + nwifeincsq)",
              data=d, small=False)
ex9_6_sargan = sp.estat(ex9_6, "overid", print_results=False)["statistic"]
print(ex9_6.summary())
