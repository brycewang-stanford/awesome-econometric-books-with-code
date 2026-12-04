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
# # Chapter 12 — Instrumental Variables Regression
#
# Stock and Watson, *Introduction to Econometrics* (4th ed.): the price
# elasticity of the demand for cigarettes, using taxes as instruments
# (equations 12.9–12.16 and Table 12.1), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch12.do`](stata/ch12.do).
#
# The authors use Stata's older `ivreg`, whose robust standard errors carry
# the N/(N − K) correction: `sp.iv(..., small=True, robust="hc1")`.
#
# Original code for this chapter: [`ch12.do`](original/ch12/ch12.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import chi2
from sw_data import read_data
from swfit import Fit, scalars, summ

f32 = lambda v: np.asarray(v, float).astype("float32").astype(float)
c = read_data("cig_ch12").sort_values(["state", "year"]).reset_index(drop=True)
c["ravgprs"] = f32(c.avgprs / c.cpi)
c["rtax"] = f32(c.tax / c.cpi)
c["rtaxs"] = f32(c.taxs / c.cpi)
c["rtaxso"] = f32(c.rtaxs - c.rtax)
c["lpackpc"] = f32(np.log(c.packpc))
c["lravgprs"] = f32(np.log(c.ravgprs))
c["perinc"] = f32(c.income / (c["pop"] * c.cpi))
c["lperinc"] = f32(np.log(c.perinc))
c["ltpackpc"] = f32(np.log(c.packpc / c.packpc.shift()))
c["ltavgprs"] = f32(np.log(c.ravgprs / c.ravgprs.shift()))
c["ltperinc"] = f32(np.log(c.perinc / c.perinc.shift()))
c["dtrtax"] = f32(c.rtax - c.rtax.shift())
c["dtrtaxso"] = f32(c.rtaxso - c.rtaxso.shift())
c = c[c.year == 1995].copy()
sec12_0_summ = summ(c, ["packpc", "ravgprs", "rtaxs", "rtaxso"])

# %% [markdown]
# ## Equations 12.9–12.16 — The 1995 cross section

# %%
iv = lambda rhs: sp.iv(rhs, data=c, robust="hc1", small=True)


def order(res, names):
    """Coefficients in Stata's order (instrumented regressor first, constant last)."""
    const = res.params.index[0]
    src = names + [const]
    return Fit(pd.Series(res.params[src].to_numpy(), index=names + ["_cons"]),
               pd.Series(res.std_errors[src].to_numpy(), index=names + ["_cons"]), nobs=int(res.nobs))


sec12_1_first = sp.regress("lravgprs ~ rtaxso", data=c, robust="hc1")
sec12_2_ols = sp.regress("lpackpc ~ lravgprs", data=c, robust="hc1")
sec12_3_iv = order(iv("lpackpc ~ (lravgprs ~ rtaxso)"), ["lravgprs"])
sec12_4_iv_inc = order(iv("lpackpc ~ lperinc + (lravgprs ~ rtaxso)"), ["lravgprs", "lperinc"])
sec12_5_iv_two = order(iv("lpackpc ~ lperinc + (lravgprs ~ rtaxso + rtaxs)"), ["lravgprs", "lperinc"])
print(iv("lpackpc ~ lperinc + (lravgprs ~ rtaxso + rtaxs)").summary())

# %% [markdown]
# ## Table 12.1 — Ten-year differences, 1985–1995

# %%
sec12_6_ols = sp.regress("ltpackpc ~ ltavgprs + ltperinc", data=c, robust="hc1")
zs = {1: ["dtrtaxso"], 2: ["dtrtax"], 3: ["dtrtax", "dtrtaxso"]}
for k, z in zs.items():
    r = iv(f"ltpackpc ~ ltperinc + (ltavgprs ~ {' + '.join(z)})")
    globals()[f"sec12_7_col{k}"] = order(r, ["ltavgprs", "ltperinc"])
    first = sp.regress(f"ltavgprs ~ {' + '.join(z)} + ltperinc", data=c, robust="hc1")
    globals()[f"sec12_7_col{k}_first"] = first
    t = sp.test(first, " ".join(z))
    globals()[f"sec12_7_col{k}_F"] = scalars(F=t["statistic"], p=t["pvalue"])
    print(f"column ({k}): price elasticity {r.params['ltavgprs']:.3f} ({r.std_errors['ltavgprs']:.3f}), "
          f"first-stage F = {t['statistic']:.1f}")

# %% [markdown]
# ### The J test of over-identifying restrictions, by hand
#
# Regress the 2SLS residuals on the instruments and controls (classical
# standard errors) and take J = 2 F, χ²(1).

# %%
r = iv("ltpackpc ~ ltperinc + (ltavgprs ~ dtrtax + dtrtaxso)")
e = c.ltpackpc - (r.params.iloc[0] + r.params["ltavgprs"] * c.ltavgprs + r.params["ltperinc"] * c.ltperinc)
aux = sp.regress("e ~ dtrtaxso + dtrtax + ltperinc", data=c.assign(e=f32(e)))
F = sp.test(aux, "dtrtaxso dtrtax")["statistic"]
sec12_8_overid = scalars(J=2 * F, p=chi2.sf(2 * F, 1))
print(f"J = {2 * F:.3f}, p = {chi2.sf(2 * F, 1):.3f}")
