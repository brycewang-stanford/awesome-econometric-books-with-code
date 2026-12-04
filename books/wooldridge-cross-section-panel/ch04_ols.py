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
# # Chapter 4 — The Single-Equation Linear Model and OLS
#
# Wooldridge, *Econometric Analysis of Cross Section and Panel Data*, re-run
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). The Stata
# code is the UCLA OARC example code, which follows the page and example
# numbers of the first edition; the do-file [`stata/ch04.do`](stata/ch04.do)
# runs it and [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# Original code for this chapter: [`ch04.txt`](original/ch04.txt)
# ([sources and licence](original/README.md)).


# %%
import numpy as np
import pandas as pd
import statspai as sp
from wcs_data import read_data


mroz = read_data("mroz")
mz = mroz[mroz.lwage.notna()].copy()

# %% [markdown]
# ## Example 4.1 — A wage equation for married women
#
# ```stata
# reg lwage exper expersq educ age kidslt6 kidsge6
# test age kidslt6 kidsge6
# reg lwage exper expersq educ age kidslt6 kidsge6, robust
# ```

# %%
f = "lwage ~ exper + expersq + educ + age + kidslt6 + kidsge6"
ex4_1 = sp.regress(f, data=mroz)
print(ex4_1.summary())
ex4_1_f = sp.test(ex4_1, "age kidslt6 kidsge6")["statistic"]
ex4_1_robust = sp.regress(f, data=mroz, robust="hc1")

# %% [markdown]
# ### The LM test, plain and heteroskedasticity-robust
#
# N·R² from regressing the restricted residuals on all regressors; the
# robust form regresses 1 on the products of those residuals with each
# excluded variable partialled out, and LM = N − SSR.

# %%
restr = sp.regress("lwage ~ exper + expersq + educ", data=mz)
mz["res"] = np.asarray(restr.residuals())
aux = sp.regress("res ~ exper + expersq + educ + age + kidslt6 + kidsge6", data=mz)
from scipy.stats import chi2

ex4_1_lm = float(aux.nobs * aux.r2)
ex4_1_lm_p = float(chi2.sf(ex4_1_lm, 3))
for v in ["age", "kidslt6", "kidsge6"]:
    mz[f"r_{v}"] = np.asarray(sp.regress(f"{v} ~ exper + expersq + educ", data=mz).residuals())
    mz[f"p_{v}"] = mz.res * mz[f"r_{v}"]
one = mz.assign(one=1.0)
rr = sp.regress("one ~ -1 + p_age + p_kidslt6 + p_kidsge6", data=one)
ssr = float((np.asarray(rr.residuals()) ** 2).sum())
ex4_1_rlm = float(len(one) - ssr)
ex4_1_rlm_p = float(chi2.sf(ex4_1_rlm, 3))
print(f"LM = {ex4_1_lm:.4f} (p = {ex4_1_lm_p:.3f}), robust LM = {ex4_1_rlm:.4f} (p = {ex4_1_rlm_p:.3f})")

# %% [markdown]
# ## Example 4.3 — Omitted ability: IQ as a proxy variable

# %%
nls = read_data("nls80")
base = "lwage ~ exper + tenure + married + south + urban + black + educ"
ex4_3_noiq = sp.regress(base, data=nls)
ex4_3_iq = sp.regress(base + " + iq", data=nls)
print(pd.DataFrame({"no IQ": ex4_3_noiq.params, "IQ": ex4_3_iq.params}).round(5))

# %% [markdown]
# ## Example 4.4 — A lagged dependent variable as a proxy: job training grants

# %%
j = read_data("jtrain1")
s88 = j[(j.year == 1988) & j.scrap.notna()]
ex4_4_static = sp.regress("lscrap ~ grant", data=s88)
ex4_4_lag = sp.regress("lscrap ~ grant + lscrap_1", data=s88)
print(pd.DataFrame({"static": ex4_4_static.params, "with lag": ex4_4_lag.params}).round(4))

# %% [markdown]
# ## Example 4.5 — Interacting IQ with education

# %%
nls["educ_iq"] = nls.educ * nls.iq
ex4_5 = sp.regress(base + " + iq + educ_iq", data=nls)
ex4_5_f = sp.test(ex4_5, "iq educ_iq")["statistic"]
print(ex4_5.summary())
