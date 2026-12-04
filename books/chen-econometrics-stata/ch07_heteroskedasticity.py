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
# # Chapter 7 — Heteroskedasticity
#
# 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 7: tests for
# heteroskedasticity and feasible weighted least squares on Nerlove's (1963)
# cost function of 145 US electric utilities, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch07.do`](stata/ch07.do) (the author's
# `Chapter_07.do`; `wls_nerlove.do` repeats section 7.6 and is run once).
#
# `sp.estat(fit, "hettest", version="iid", variables=...)` is
# `estat hettest, iid` (fitted values, `rhs` or a variable list);
# `sp.estat(fit, "imtest")` is `estat imtest, white` with Cameron and
# Trivedi's decomposition; `sp.regress(..., weights=w)` is `[aw=w]`.
#
# Original code for this chapter: [`Chapter_07.do`](original/Chapter_07.do)
# and [`wls_nerlove.do`](original/wls_nerlove.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from cq_data import read_data
from cqfit import scalars

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)  # Stata's float storage
d = read_data("nerlove")

# %% [markdown]
# ## 7.5 OLS and the Breusch-Pagan test
#
# ```stata
# reg lntc lnq lnpl lnpk lnpf
# estat hettest, iid
# estat hettest, iid rhs
# estat hettest lnq, iid
# ```
#
# The residual-versus-fitted plots (`rvfplot`, `rvpplot lnq`) are skipped.

# %%
f = "lntc ~ lnq + lnpl + lnpk + lnpf"
sec7_5_ols = sp.regress(f, data=d)
print(sec7_5_ols.summary())


def chi2(res):
    return scalars(chi2=res["statistic"], df=res["df"])


bp = {k: sp.estat(sec7_5_ols, "hettest", version="iid", variables=v, print_results=False)
      for k, v in {"fitted": "fitted", "rhs": "rhs", "lnq": ["lnq"]}.items()}
sec7_5_bp_fitted, sec7_5_bp_rhs, sec7_5_bp_lnq = (chi2(bp[k]) for k in ("fitted", "rhs", "lnq"))
for k, r in bp.items():
    print(f"BP ({k}): {r['statistic_label']} = {r['statistic']:.2f}, p = {r['pvalue']:.2g}")

# %% [markdown]
# ## 7.5 White's test
#
# ```stata
# estat imtest, white
# ```

# %%
sec7_5_white = chi2(sp.estat(sec7_5_ols, "white", print_results=False))
im = sp.estat(sec7_5_ols, "imtest", print_results=False)
sec7_5_imtest = scalars(het=im["statistic"], skew=im["skewness"], kurt=im["kurtosis"], total=im["total"])
print(im["table"])

# %% [markdown]
# ## 7.5–7.6 Feasible WLS
#
# The variance function is estimated by regressing the log squared OLS
# residual on `lnq` (with and without a constant); the weights are the
# inverse of the exponentiated fitted values.
#
# ```stata
# predict e1, residual
# gen e2 = e1^2
# gen lne2 = log(e2)
# reg lne2 lnq
# reg lne2 lnq, noc
# predict lne2f
# gen e2f = exp(lne2f)
# reg lntc lnq lnpl lnpk lnpf [aw=1/e2f]
# reg lntc lnq lnpl lnpk lnpf [aw=1/e2f], r
# ```
#
# `predict` and `gen` store floats in Stata; `f32` repeats that rounding.

# %%
d["e1"] = f32(sec7_5_ols.residuals())
d["e2"] = f32(d.e1 ** 2)
d["lne2"] = f32(np.log(d.e2))
sec7_5_aux = sp.regress("lne2 ~ lnq", data=d)
sec7_5_aux_noc = sp.regress("lne2 ~ lnq - 1", data=d)
d["lne2f"] = f32(sec7_5_aux_noc.predict(d))
d["e2f"] = f32(np.exp(d.lne2f))
d["w"] = 1 / d.e2f
sec7_6_wls = sp.regress(f, data=d, weights="w")
sec7_6_wls_r = sp.regress(f, data=d, weights="w", robust="hc1")
print(sp.regtable(sec7_5_ols, sec7_6_wls, sec7_6_wls_r, model_labels=["OLS", "WLS", "WLS, robust"]))
