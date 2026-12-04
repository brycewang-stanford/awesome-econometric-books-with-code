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
# # Chapter 8 — Restricted Estimation
#
# Hansen, *Econometrics*, Chapter 8: the Mankiw–Romer–Weil (1992) growth
# regression under the restriction that the coefficients on investment,
# population growth and schooling sum to zero. The do-file
# [`stata/ch08.do`](stata/ch08.do) runs the author's `chapter8.do`;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two.
#
# `sp.cnsreg` covers both estimators of the chapter: constrained least
# squares and, with `method="emd"`, efficient minimum distance (which the
# author computes in Mata).
#
# Original code for this chapter: [`chapter8.do`](original/chapter8.do),
# [`chapter8.m`](original/chapter8.m), [`chapter8.R`](original/chapter8.R) and
# the figure programs [`figure8_*.R`](original/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from hansen_data import read_data, f32

mrw = read_data("MRW1992")
mrw["lndY"] = f32(np.log(mrw.Y85) - np.log(mrw.Y60))
mrw["lnY60"] = f32(np.log(mrw.Y60))
mrw["lnI"] = f32(np.log(mrw.invest / 100))
mrw["lnG"] = f32(np.log(mrw.pop_growth / 100 + 0.05))
mrw["lnS"] = f32(np.log(mrw.school / 100))
d = mrw[mrw.N == 1]
f = "lndY ~ lnY60 + lnI + lnG + lnS"

# %%
sec8_10_ols = sp.regress(f, data=d, robust="hc1")
d = d.assign(dIG=f32(d.lnI - d.lnG), dSG=f32(d.lnS - d.lnG))
sec8_10_cls_transformed = sp.regress("lndY ~ lnY60 + dIG + dSG", data=d, robust="hc1")
sec8_10_cnsreg = sp.cnsreg(f, data=d, constraints="lnI + lnG + lnS = 0", vce="robust")
sec8_10_emd = sp.cnsreg(f, data=d, constraints="lnI + lnG + lnS = 0", method="emd")
print(pd.DataFrame({"OLS": sec8_10_ols.params, "CLS": sec8_10_cnsreg.params, "EMD": sec8_10_emd.params}).round(4))
print(pd.DataFrame({"OLS": sec8_10_ols.std_errors, "CLS": sec8_10_cnsreg.std_errors, "EMD": sec8_10_emd.std_errors}).round(4))
print(sec8_10_cnsreg.model_info["constraint_test"])
